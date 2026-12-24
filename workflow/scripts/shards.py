#!/usr/bin/env python3
"""Run a campaign as shards, one Slurm job each: `sp stage`, `sp submit`,
`sp stream` and `sp status`.

A shard is a block of `shards.tiles` neighboring tiles, 2 rows high, all measured
in the same bands (`split`), run end to end by `sp run --in-allocation` in one
allocation (workflow/scripts/allocation.py). The exposure chain is per
exposure, so a tile's catalogue does not depend on its shard; exposures
shared by two shards are processed in both, so larger shards waste less.

    sp stage  -c <run config> [--connections 200]
    sp submit -c <run config> [--shards 0,3] [--dry-run]
    sp stream -c <run config>
    sp status -c <run config> [-v]

The run config is the campaign's: its `tile_list`, and `outputs.products_dir`
as the root under which each shard publishes:

    <products_dir>/
      SHARDS.json                         each shard's tiles and bands, fixed when
                                          the first is submitted
      shard_NNN/tiles.txt, run.yaml       written by submit
      shard_NNN/exposures.txt             written by stream's fetches
      shard_NNN/products/, single_epoch/, psf_headers.json, STATUS.json,
               COMPLETE.json, ...          published by the shard's job
      jobs/<job name>.sh, logs/slurm-<id>.out, SUBMITTED.json, status.json

`submit` submits every shard that is not complete, not queued and, for
`retrieve: symlink`, fully staged (`sp stage`); rerun it to pick up the rest.
A failed shard is resubmitted whole. The Gaia stars that a run gets itself, and
that `inputs.gaia` lacks for its shards' tiles and exposures, are fetched first,
since a compute node may not reach the archive.

`stage` fetches the images of all shards (stage_cadc.py). `stream` does the work of
both without holding all images at once, for a survey: see `Stream`.

The shard shape and the Slurm accounts
come from the machine entry's `shards:` block in workflow/config.yaml, which
a run config's own top-level `shards:` overrides key by key:

    tiles            tiles per shard
    per_job          shards side by side in one job (whole-node clusters)
    cpus             cores per shard
    mem_gb           memory per shard; empty asks for the whole node's
    walltime         per job
    accounts         used round-robin, one job each
    sbatch           extra sbatch flags
    tmp_reserve_gb   memory per shard held back for a RAM-disk $SLURM_TMPDIR
    min_free_gb      free node-local disk a shard needs when it starts; on a
                     node with less, the job requeues itself with that node
                     excluded (where Slurm counts cores only, as on Candide)
    jobs             stream: jobs in the queue or running at once
    ahead            stream: shards whose images are on disk, or on their way,
                     before a job is free for them
    images_gb        stream: disk for images
    attempts         stream: failures after which a shard is set aside
    keep_work        also publish shard_NNN/work_keep.tar, everything
                     tile_ngmix and its successors read, to rerun them by hand;
                     a split shard keeps it after its finish job
    keep_dir         write each shard's kept work to <keep_dir>/<shard>.tar
                     instead, linked from shard_NNN/work_keep.tar
    ngmix_job        split each shard in two jobs: the shard's own runs
                     everything before tile_ngmix and keeps its work, and a
                     second job runs tile_ngmix onward from it on a GPU,
                     shaped by the machine's `gpu:` entry (one GPU, its
                     cores and memory shared by per_job shards) with this
                     block's keys over it

With `ngmix_backend: jax` (or its other name, gpu) and no ngmix_job, the whole
campaign of each shard runs in one job shaped by the machine's `gpu:` entry,
under the run's `shards:` (e.g. a whole patch on a whole GPU node).

`submit` sends each shard where it stands: a split shard with a kept work
tree from a successful first job goes to an ngmix job, any other incomplete
shard to a first (or only) job.

`status` reads each shard's published STATUS.json and the queue, and the
cost of every job submitted from `sacct` (allocated core-hours, CPU-hours,
peak RSS), and writes `<products_dir>/status.json`.
"""

import argparse
import collections
import contextlib
import ctypes
import datetime
import fcntl
import json
import math
import os
import shlex
import signal
import subprocess
import sys
import time
from pathlib import Path

import yaml


def resolved(path):
    """``path`` resolved, as a job can open it: Candide's /<disk> links into
    /automnt, which holds a disk only once something has used the link."""
    return Path(str(Path(path).resolve()).removeprefix("/automnt"))


HERE = resolved(__file__).parent
REPO = HERE.parents[1]
SP = REPO / "workflow" / "bin" / "sp"
sys.path.insert(0, str(HERE))
import container  # noqa: E402
import run_config  # noqa: E402
import stage_cadc  # noqa: E402


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def write_json(path, doc):
    tmp = path.with_name(f".{path.name}.tmp")
    tmp.write_text(json.dumps(doc, indent=1) + "\n")
    tmp.replace(path)


def split(tiles, n, bands=None):
    """Blocks of n neighboring tiles, [(tiles, bands)], in the order they run.

    The tiles are walked along strips 2 rows high, by right ascension, back and
    forth: a block is then 2 rows by n/2 tiles, and shares exposures with the next.
    An exposure covers about 2 by 2 tiles, so flatter or taller blocks would
    process more of them twice. A block ends early where the next tile is more than
    1.2 degrees away. `bands` gives the bands of each tile, which the tiles of a block
    share.
    """
    def sky(tile):
        x, y = map(int, tile.split("."))
        dec = y / 2 - 90
        return x / 2 / max(math.cos(math.radians(dec)), 1e-6), dec

    def place(tile):
        (ra, dec), strip = sky(tile), int(tile.split(".")[1]) // 2
        return strip, -ra if strip % 2 else ra, dec

    def apart(a, b):
        (ra, dec), (ra_b, dec_b) = sky(a), sky(b)
        return math.hypot((ra - ra_b) * math.cos(math.radians(dec)), dec - dec_b) > 1.2

    blocks, last = [], {}  # last: {bands: the block that grows}
    for t in sorted(tiles, key=place):
        b = bands and bands[t]
        block = last.get(b)
        if block is None or len(block) == n or apart(block[-1], t):
            block = last[b] = []
            blocks.append((block, b))
        block.append(t)
    return blocks


def split_by_rows(tiles, n):
    """The blocks of a campaign under way that has no SHARDS.json: n tiles after
    one another by (Dec, RA) index."""
    tiles = sorted(tiles, key=lambda t: (int(t.split(".")[1]), int(t.split(".")[0])))
    return [(tiles[i:i + n], None) for i in range(0, len(tiles), n)]


class Campaign:
    """A campaign's shards. With `streaming` it reads the image directory of its own
    that `sp stream` fills, `<outputs.run_dir>/images`, in place of `inputs.tiles` and
    `inputs.exposures`; what those hold is linked there (`inputs.held`). None asks
    whether there is such a directory."""

    def __init__(self, run_cfg, streaming=False):
        self.run_cfg = resolved(run_cfg)
        self.raw = yaml.safe_load(self.run_cfg.read_text()) or {}
        config_yaml = REPO / "workflow" / "config.yaml"
        self.cfg = run_config.load(config_yaml, str(self.run_cfg))
        self.images = Path(self.cfg["outputs"]["run_dir"]) / "images"
        self.streaming = self.images.is_dir() if streaming is None else streaming
        self.held = inputs = self.cfg["inputs"]
        if self.streaming:
            self.raw["inputs"] = {**inputs,
                                  "held": [d for d in (inputs["tiles"], inputs["exposures"])
                                           if Path(d).is_dir()],
                                  "tiles": str(self.images / "tiles"),
                                  "exposures": str(self.images / "exposures")}
            self.cfg = run_config.apply_defaults(run_config.merge(
                yaml.safe_load(config_yaml.read_text()), self.raw))
        self.machine = self.cfg.get("machine") or os.environ.get("SP_PROFILE", "nibi")
        machine = self.cfg.get("machines", {}).get(self.machine) or {}
        self.gpu = machine.get("gpu") or {}
        run = self.cfg.get("shards") or {}
        self.spec = run_config.merge(machine.get("shards") or {}, run)
        if self.cfg.get("ngmix_backend") == "jax" and not self.spec.get("ngmix_job"):
            self.spec = run_config.merge(machine.get("shards") or {}, self.gpu_spec(run))
        self.run = self.cfg["run"]
        self.root = Path(self.cfg["outputs"]["products_dir"])
        self.recorded = True   # in SHARDS.json, once a shard is written
        self.left_out = []     # tiles the archive has in none of the band choices
        blocks = self.blocks(stage_cadc.tile_ids(self.cfg["tile_list"]))
        self.shards = {f"shard_{i:03d}": tiles for i, (tiles, _) in enumerate(blocks)}
        self.bands = {f"shard_{i:03d}": bands for i, (_, bands) in enumerate(blocks)}

    def blocks(self, tiles):
        """[(tiles, bands)] of the shards: those recorded, or of a campaign under
        way, then blocks of the other tiles. The bands are None where the run
        config names one choice. `sp stream` leaves out a tile that the archive
        lacks in every choice; `sp stage` stops at it."""
        record, n = self.root / "SHARDS.json", int(self.spec["tiles"])
        blocks = []
        if record.exists():
            doc = json.loads(record.read_text())
            blocks = [(b["tiles"], b["bands"]) for b in doc["shards"]]
            self.left_out = doc["left_out"]
        elif begun := list(self.root.glob("shard_*/tiles.txt")):
            self.recorded = False
            return split_by_rows(tiles, max(len(stage_cadc.tile_ids(f)) for f in begun))
        placed = {t for block, _ in blocks for t in block}.union(self.left_out)
        new = [t for t in tiles if t not in placed]
        choices = run_config.band_choices(self.cfg)
        if not new or (len(choices) == 1 and not self.streaming):
            return blocks + split(new, n)
        bands = dict.fromkeys(new)
        for choice in choices:
            fetched = run_config.fetched_bands(run_config.with_bands(self.cfg, choice))
            files = {t: stage_cadc.tile_files(t, self.held, fetched, self.catalogues)
                     for t in new if bands[t] is None}
            absent = set(stage_cadc.absent_from_archive(
                {p: url for of in files.values() for p, url in of.items()}, stage_cadc.CERT))
            bands.update((t, choice) for t, of in files.items() if not absent & of.keys())
        if self.streaming:
            self.left_out = self.left_out + [t for t in new if bands[t] is None]
        else:
            bands = {t: choices[0] if b is None else b for t, b in bands.items()}
        return blocks + [(block, b if len(choices) > 1 else None) for block, b in
                         split([t for t in new if bands[t] is not None], n, bands)]

    @property
    def catalogues(self):
        return self.cfg["tile_detection"] == "unions_catalogue"

    def shard_cfg(self, shard):
        """The campaign's config in the shard's bands."""
        bands = self.bands[shard]
        return run_config.with_bands(self.cfg, bands) if bands else self.cfg

    def fetched_bands(self, shard):
        return run_config.fetched_bands(self.shard_cfg(shard))

    def images_on_disk(self):
        """{path: lstat} of the images of `sp stream`, those on their way included."""
        out = {}
        for d in ("tiles", "exposures"):
            for f in os.scandir(self.images / d):
                with contextlib.suppress(FileNotFoundError):  # it has just come whole
                    out[Path(f.path)] = f.stat(follow_symlinks=False)
        return out

    def images_gb(self):
        return round(sum(f.st_size for f in self.images_on_disk().values()) / 1e9, 1)

    def staged(self, shard):
        return stage_cadc.staged(self.shards[shard], self.cfg["inputs"],
                                 self.fetched_bands(shard), self.catalogues)

    def status(self, shard):
        """What the shard's job published last, written whole before COMPLETE.json."""
        f = self.root / shard / "STATUS.json"
        return json.loads(f.read_text()) if f.exists() else {}

    def missing_gaia(self, shards):
        """The tiles and exposures of shards with images on disk whose Gaia stars a
        run reads in `inputs.gaia`, which lacks them."""
        inputs = self.cfg["inputs"]
        if not inputs.get("gaia"):
            return []
        tiles = [t for s in shards for t in self.shards[s]]
        fields = tiles if run_config.fetches_gaia(self.cfg) else []
        # Image simulations are read where they are; `sp stage` names only survey files.
        if (self.cfg.get("retrieve") == "symlink"
                and self.cfg.get("input_type") != "image_sims"
                and run_config.fetches_exposure_gaia(self.cfg)):
            fields = fields + stage_cadc.tile_exposures(tiles, inputs)
        return [f for f in fields if not stage_cadc.gaia_path(f, inputs).is_file()]

    def gpu_spec(self, over):
        """A GPU job's shape: the machine's ``gpu`` entry (one GPU, its cores
        and memory shared by the job's ``per_job`` shards), under ``over``."""
        k = int(over.get("per_job") or 1)
        g = dict(self.gpu)
        for key in ("cpus", "mem_gb"):
            if g.get(key):
                g[key] = int(g[key]) // k
        return run_config.merge(g, over)

    def on_gpu(self, split):
        """Whether the jobs of ``split`` ("", "prep" or "finish") hold a GPU:
        the second job of a split shard, and an unsplit jax shard."""
        return split == "finish" or (
            not split and self.cfg.get("ngmix_backend") == "jax")

    def job_name(self, group):
        return f"sp-{self.run}-" + "+".join(s[len("shard_"):] for s in group)

    def queued(self):
        """{shard: (jobid, state)} for this campaign's queued and running jobs."""
        out = subprocess.run(["squeue", "--me", "-h", "-o", "%j|%i|%T"],
                             capture_output=True, text=True, check=True).stdout
        prefix = f"sp-{self.run}-"
        return {f"shard_{n}": (i, s) for name, i, s in
                (line.split("|") for line in out.splitlines() if line)
                if name.startswith(prefix)
                for n in name[len(prefix):].split("+")}

    def submitted(self):
        f = self.root / "SUBMITTED.json"
        return json.loads(f.read_text()) if f.exists() else []

    def write_shard(self, shard):
        """The shard's tile list and run config: the campaign's, narrowed. What
        it reads is written resolved, since `$run` there is the campaign's."""
        d = self.root / shard
        d.mkdir(parents=True, exist_ok=True)
        if self.recorded:
            write_json(self.root / "SHARDS.json", {
                "shards": [{"tiles": t, "bands": self.bands[s]}
                           for s, t in self.shards.items()],
                "left_out": self.left_out})
        (d / "tiles.txt").write_text("".join(t + "\n" for t in self.shards[shard]))
        shard_cfg = self.shard_cfg(shard)
        cfg = {k: shard_cfg[k] for k in self.raw}
        cfg.update(run=f"{self.run}_{shard}", machine=self.machine,
                   tile_list=str(d / "tiles.txt"), inputs=self.cfg["inputs"])
        cfg["outputs"] = {**(self.raw.get("outputs") or {}), "products_dir": str(d)}
        (d / "run.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
        return d / "run.yaml"

    def kept(self, shard):
        """Whether the shard's first job of a split succeeded and kept its work
        (only a successful first job writes the tar, and only a complete
        second job removes it)."""
        return (self.root / shard / "work_keep.tar").exists()

    def job_script(self, group, split=""):
        """The batch script for one job: its shards side by side, TERM forwarded."""
        k = len(group)
        lines = ["#!/bin/bash",
                 f"# {self.job_name(group)}: written by `sp submit` from {self.run_cfg}",
                 f"export SP_PROFILE={shlex.quote(self.machine)}"
                 f" SP_ALLOC_SHARE={k} SP_SPLIT={split}",
                 # As bin/sp does, before the forks that start several shards.
                 "ulimit -Su hard"]
        if held := stage_cadc.held_dirs(self.cfg["inputs"]):
            # The container follows the links to them.
            lines.append(f"export APPTAINER_BIND={shlex.quote(','.join(held))}")
        if os.environ.get("SP_SNAKEMAKE_ENV"):
            lines.append(f"export SP_SNAKEMAKE_ENV={shlex.quote(os.environ['SP_SNAKEMAKE_ENV'])}")
        if self.machine == "candide":
            lines.append("unset SLURM_TMPDIR")
        # One set of ngmix GPU servers for all of the job's campaigns (a lone
        # campaign's `sp run --in-allocation` starts its own).
        server = (k > 1 and self.on_gpu(split)
                  and self.cfg.get("ngmix_backend") in ("jax", "auto"))
        if server:
            lines += [f'eval "$({SP} serve -c {self.root / group[0] / "run.yaml"} {self.root / "logs"})"',
                      "trap 'kill -TERM $gpu_servers 2>/dev/null; wait' EXIT"]
        if k == 1:
            lines.append(f"exec {SP} run --in-allocation -c {self.root / group[0] / 'run.yaml'}")
        else:
            lines.append("pids=()")
            for s in group:
                lines.append(f"{SP} run --in-allocation -c {self.root / s / 'run.yaml'} "
                             f"> {self.root / s}.out 2>&1 & pids+=($!)")
            lines += ["trap 'kill -TERM \"${pids[@]}\"; wait' TERM INT",
                      "rc=0",
                      'for p in "${pids[@]}"; do wait "$p" || rc=$?; done',
                      "exit $rc"]
        return "\n".join(lines) + "\n"


def fetch_shared(c):
    """Fetch the files all tiles read, and stop if one is missing that only the user
    can put there, before hours of downloads."""
    if lines := stage_cadc.missing_by_hand(c.cfg):
        sys.exit("sp stage: " + "\n  ".join(lines))
    shared = stage_cadc.shared_files(c.cfg)
    stage_cadc.check_shared(shared)
    stage_cadc.stage([], c.cfg["inputs"], shared=shared)


def cmd_stage(c, a):
    if c.cfg.get("retrieve") != "symlink":
        sys.exit("sp stage: stages for `retrieve: symlink`; this run retrieves "
                 f"with {c.cfg.get('retrieve')!r}")
    inputs = c.cfg["inputs"]
    if c.catalogues and str(inputs.get("catalogues", "")).startswith("vos:"):
        sys.exit("sp stage: inputs.catalogues is a vos: URL; set it to a "
                 "directory to stage the catalogues into")
    blocks = [(tiles, c.fetched_bands(s)) for s, tiles in c.shards.items()]
    if not a.one_shard:
        fetch_shared(c)
        stage_cadc.check_archive(blocks, inputs, stage_cadc.CERT, c.catalogues)
    stage_cadc.stage(
        blocks, inputs, connections=a.connections, include_catalogues=c.catalogues,
        gaia=bool(inputs.get("gaia")) and run_config.fetches_gaia(c.cfg),
        exposure_gaia=(bool(inputs.get("gaia"))
                       and run_config.fetches_exposure_gaia(c.cfg)),
        held=stage_cadc.held_dirs(inputs),
        exposure_list=c.root / "exposures.txt" if a.one_shard else None)


def cmd_submit(c, a):
    want = [s for s in c.shards
            if not a.shards or int(s[len("shard_"):]) in {int(x) for x in a.shards.split(",")}]
    queued = c.queued()
    # Image simulations are read where they are; `sp stage` names only survey files.
    symlink = (c.cfg.get("retrieve") == "symlink"
               and c.cfg.get("input_type") != "image_sims")
    todo = []
    for s in want:
        if (c.root / s / "COMPLETE.json").exists():
            continue
        if s in queued:
            print(f"[queued] {s} ({queued[s][0]} {queued[s][1]})")
            continue
        if symlink and not (c.spec.get("ngmix_job") and c.kept(s)) and not c.staged(s):
            print(f"[not staged] {s}")
            continue
        todo.append(s)
    if todo and not a.dry_run and (missing := stage_cadc.missing_inputs(c.cfg)):
        sys.exit("sp submit: nothing submitted.\n  " + "\n  ".join(missing))
    if not a.dry_run:
        stage_cadc.fetch_gaia_stars(
            c.missing_gaia([s for s in todo if not (c.spec.get("ngmix_job") and c.kept(s))]),
            c.cfg["inputs"])
    submit_shards(c, a, todo)


def submit_shards(c, a, shards):
    """Submit each shard to the job it needs next: of a campaign that splits its
    shards in two (`ngmix_job`), those with kept work to the second."""
    log = c.submitted()
    ngmix_job = c.spec.get("ngmix_job")
    finish = [s for s in shards if ngmix_job and c.kept(s)]
    first = [s for s in shards if s not in finish]
    (c.root / "logs").mkdir(parents=True, exist_ok=True)
    (c.root / "jobs").mkdir(parents=True, exist_ok=True)
    if first:
        submit(c, a, log, first, c.spec, "prep" if ngmix_job else "")
    if finish:
        submit(c, a, log, finish, run_config.merge(c.spec, c.gpu_spec(ngmix_job)), "finish")


def submit(c, a, log, todo, spec, split):
    k = int(spec.get("per_job") or 1)
    accounts = spec["accounts"]
    for i in range(0, len(todo), k):
        group = todo[i:i + k]
        # A GPU job asks for one GPU's share of the node whatever the number
        # of shards in it; a CPU job asks per shard.
        n = k if c.on_gpu(split) else len(group)
        name = c.job_name(group)
        account = accounts[sum(j["account"] in accounts for j in log) % len(accounts)]
        cmd = ["sbatch", "--parsable", "-A", account, "-J", name,
               "-t", str(spec["walltime"]), "-n", "1", "-c", str(int(spec["cpus"]) * n),
               "--signal=B:TERM@240", "-o", str(c.root / "logs" / "slurm-%j.out")]
        if spec.get("mem_gb"):
            cmd.append(f"--mem={int(spec['mem_gb']) * n}G")
        if spec.get("min_free_gb"):
            cmd += ["--requeue", "--open-mode=append"]
        cmd += shlex.split(spec.get("sbatch") or "")
        script = c.root / "jobs" / f"{name}.sh"
        if a.dry_run:
            print("[dry-run]", shlex.join(cmd + [str(script)]))
            continue
        for s in group:
            c.write_shard(s)
        script.write_text(c.job_script(group, split))
        # Not the allocation this may run in: its SLURM_TMPDIR is not the job's.
        env = {k: v for k, v in os.environ.items() if not k.startswith("SLURM_")}
        jobid = subprocess.check_output(cmd + [str(script)], text=True, env=env
                                        ).strip().split(";")[0]
        log.append({"jobid": jobid, "shards": group, "account": account,
                    "split": split or None, "submitted_at": now()})
        write_json(c.root / "SUBMITTED.json", log)
        print(f"[submit{' ' + split if split else ''}] {'+'.join(group)} -> {jobid} ({account})")


class Stream:
    """`sp stream`: a campaign whose images are on disk only while it needs them.

    A plain loop on a node with internet repeats three steps until every shard is
    complete or set aside. It submits the shards whose images are on disk, up to
    `jobs` in the queue. It fetches the images of the next shards, up to `ahead` of
    the jobs, each with a process of its own (`sp stage` on the shard's run config),
    two at a time. It deletes the coadds of complete shards, and, when a fetch needs
    the room within `images_gb`, the exposures no shard on disk needs, those unused
    longest first: neighbors share them.

    What is on disk, what is in the queue and which shards have COMPLETE.json are the
    state, so the same command goes on after a stop. The images are in a directory of
    the run's own, where those that `inputs.tiles`, `inputs.exposures` or
    `inputs.compressed` hold are links, so nothing else is ever deleted.
    """

    DEFAULTS = {"jobs": 16, "ahead": 8, "images_gb": 1200, "attempts": 2}
    FETCHES = 2
    # Room made for a shard before its size is known. The coadds of a tile in five
    # bands and its exposures take 7.4 GB at most, 4.2 where a block shares them.
    GB_PER_TILE = 8

    def __init__(self, c):
        self.c = c
        spec = {**self.DEFAULTS, **c.spec}
        self.jobs, self.ahead, self.attempts = (
            int(spec[k]) for k in ("jobs", "ahead", "attempts"))
        self.images_gb = float(spec["images_gb"])
        self.shard_of = {path.name: s for s, tiles in c.shards.items() for t in tiles
                         for path in stage_cadc.tile_files(
                             t, c.cfg["inputs"], c.fetched_bands(s), False)}
        self.done = set()
        self.running = set()   # its job is, or was a pass ago, in the queue
        self.late = set()      # its job has left the queue without COMPLETE.json
        self.fetching = {}     # {shard: process}
        self.failed = collections.Counter()
        self.find_done(c.shards)
        self.ready = {s for s in c.shards if s not in self.done
                      and self.exposures(s) is not None and c.staged(s)
                      and not c.missing_gaia([s])}

    def exposures(self, shard):
        f = self.c.root / shard / "exposures.txt"
        return f.read_text().split() if f.exists() else None

    def find_done(self, shards):
        new = {s for s in shards if (self.c.root / s / "COMPLETE.json").exists()}
        self.done |= new
        return new

    def fail(self, shard, what):
        self.failed[shard] += 1
        print(f"[failed] {shard}: {what}, {self.failed[shard]} of {self.attempts} attempts",
              flush=True)

    def set_aside(self):
        return {s for s, n in self.failed.items() if n >= self.attempts}

    def make_room(self, shard=None):
        """Delete the coadds of complete shards, then what no shard needs until one
        more shard fits. Whether it does."""
        files = self.c.images_on_disk()
        coming = {*self.fetching, *([shard] if shard else [])}
        active = self.running | self.ready | coming
        lists = {s: {p.name for e in self.exposures(s) or ()
                     for p in stage_cadc.exp_paths(e, self.c.cfg["inputs"])} for s in active}
        needed = set().union(*lists.values())
        # What has come of the shards on their way is in the room kept for them.
        theirs = set().union(*(lists[s] for s in coming))
        used = sum(st.st_size for path, st in files.items()
                   if (name := path.name.removeprefix(".part.")) not in theirs
                   and self.shard_of.get(name) not in coming)
        limit = 1e9 * (self.images_gb - self.GB_PER_TILE * sum(
            len(self.c.shards[s]) for s in coming))
        # A fetch that has not said yet which exposures it needs may need any.
        known = all(self.exposures(s) is not None for s in self.fetching)
        for path in sorted(files, key=lambda p: files[p].st_mtime):
            name = path.name.removeprefix(".part.")
            of = self.shard_of.get(name)
            if of in self.done or (used > limit and of not in active
                                   and name not in needed and (of or known)):
                path.unlink()
                used -= files[path].st_size
        return used <= limit

    def step(self):
        """One pass. Whether there is nothing left to do."""
        c = self.c
        queued = c.queued()
        ended = self.find_done(self.running)
        self.running -= ended
        for s in ended:
            lost = c.status(s).get("compressed") is False
            print(f"[done] {s}" + (f", but not all its images were compressed: "
                                   f"{c.root / s / 'logs' / 'compress.log'}" if lost else ""),
                  flush=True)
            for e in self.exposures(s) or ():  # now last used
                for p in stage_cadc.exp_paths(e, c.cfg["inputs"]):
                    os.utime(p, follow_symlinks=False)
        self.late &= self.running
        for s in self.running - queued.keys():
            # The shared disk shows new files late: believe it one pass later.
            if s not in self.late:
                self.late.add(s)
                continue
            self.running.remove(s)
            self.late.remove(s)
            # A stop between a submission and its record leaves none.
            last = next((j for j in reversed(c.submitted()) if s in j["shards"]),
                        {"jobid": "?", "split": None})
            if not (last["split"] == "prep" and c.kept(s)):
                self.fail(s, f"job {last['jobid']} ended without its catalogues")
            self.ready.add(s)
        self.running |= (queued.keys() & c.shards.keys()) - self.done
        self.late -= queued.keys()

        for s, process in list(self.fetching.items()):
            if process.poll() is None:
                continue
            del self.fetching[s]
            if process.returncode == 0:
                self.ready.add(s)
            elif process.returncode == stage_cadc.REFUSED:
                self.fail(s, "the archive refused some of its images")
            else:
                print(f"[retry] the fetch of {s} stopped: see {self.log(s)}", flush=True)
        self.ready -= self.set_aside() | self.running

        for s in [s for s in c.shards if s in self.ready]:
            if len(self.running) >= self.jobs:
                break
            submit_shards(c, argparse.Namespace(dry_run=False), [s])
            self.running.add(s)
            self.ready.remove(s)

        waiting = [s for s in c.shards if s not in
                   self.done | self.running | self.ready | self.set_aside() | set(self.fetching)]
        room = self.make_room()
        for s in waiting:
            if (len(self.fetching) >= self.FETCHES
                    or len(self.ready) + len(self.fetching) >= self.ahead
                    or not (room := self.make_room(s))):
                break
            self.fetch(s)
        active = self.running or self.ready or self.fetching
        if waiting and not active and not room:
            sys.exit(f"sp stream: no shard fits in shards.images_gb: {self.images_gb:.0f}")
        return not (waiting or active)

    def log(self, shard):
        return self.c.root / "logs" / f"fetch-{shard}.log"

    def fetch(self, shard):
        with open(self.log(shard), "a") as log:
            self.fetching[shard] = subprocess.Popen(
                [sys.executable, str(HERE / "shards.py"), "stage",
                 str(self.c.write_shard(shard)), "--one-shard"],
                stdout=log, stderr=subprocess.STDOUT,
                # It ends with this process, however that ends.
                preexec_fn=lambda: ctypes.CDLL(None).prctl(1, signal.SIGTERM))

    def summary(self):
        return (f"[stream] {len(self.done)} of {len(self.c.shards)} shards done, "
                f"{len(self.running)} submitted, {len(self.ready)} waiting, "
                f"{len(self.fetching)} being fetched, {len(self.set_aside())} set aside; "
                f"{self.c.images_gb():.0f} GB of images")

    def run(self):
        said, finished = "", False
        while not finished:
            try:
                finished = self.step()
                if (now_ := self.summary()) != said:
                    print(datetime.datetime.now().strftime("%d %b %H:%M"), now_, flush=True)
                    said = now_
            # Slurm or the shared disk not answering, or no process to be had on a
            # full login node: every step starts again from the disk and the queue.
            except (OSError, subprocess.SubprocessError) as e:
                print(f"[retry] {e}", flush=True)
            if not finished:
                time.sleep(60)
        aside = self.set_aside()
        for path in self.c.images_on_disk():
            if self.shard_of.get(path.name) not in aside:
                path.unlink()
        if aside:
            sys.exit(f"sp stream: set aside after {self.attempts} failures: "
                     f"{', '.join(sorted(aside))}. Their logs are in {self.c.root / 'logs'}. "
                     "Run it again to try them again.")


def cmd_stream(c, a):
    if c.cfg.get("retrieve") != "symlink" or c.cfg.get("input_type", "data") != "data":
        sys.exit("sp stream: runs real sky with `retrieve: symlink`")
    for d in (c.images / "tiles", c.images / "exposures", c.root / "logs"):
        d.mkdir(parents=True, exist_ok=True)
    lock = open(c.images / "lock", "w")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        sys.exit(f"sp stream: another one is running this campaign ({c.images / 'lock'})")
    if c.left_out:
        print("[left out] the archive lacks a band of: " + " ".join(c.left_out), flush=True)
    fetch_shared(c)
    if c.submitted():
        time.sleep(60)  # for the shared disk to show what jobs wrote just now
    Stream(c).run()


def cputime(s):
    days, _, hms = s.rpartition("-")
    parts = [float(x) for x in hms.split(":")]
    while len(parts) < 3:
        parts.insert(0, 0.0)
    return int(days or 0) * 86400 + parts[0] * 3600 + parts[1] * 60 + parts[2]


def rss_gb(s):
    mult = {"K": 1e-6, "M": 1e-3, "G": 1.0, "T": 1e3}
    if not s:
        return 0.0
    return float(s[:-1]) * mult[s[-1]] if s[-1] in mult else float(s) / 1e9


def sacct(jobids):
    """{jobid: state, elapsed_s, cpus, cpu_s, max_rss_gb, node} from sacct."""
    if not jobids:
        return {}
    out = subprocess.run(["sacct", "-n", "-P", "-j", ",".join(jobids), "-o",
                          "JobID,State,ElapsedRaw,AllocCPUS,TotalCPU,MaxRSS,NodeList"],
                         capture_output=True, text=True).stdout
    rows = {}
    for line in out.splitlines():
        jid, state, elapsed, cpus, tcpu, rss, node = line.split("|")
        base, _, step = jid.partition(".")
        r = rows.setdefault(base, {"state": None, "elapsed_s": 0, "cpus": 0,
                                   "cpu_s": 0.0, "max_rss_gb": 0.0})
        if not step:
            r.update(state=state.split()[0], elapsed_s=int(elapsed or 0),
                     cpus=int(cpus or 0), node=node)
        elif step == "batch":
            r.update(cpu_s=cputime(tcpu), max_rss_gb=rss_gb(rss))
    return rows


def cmd_status(c, a):
    log = c.submitted()
    acct = sacct([j["jobid"] for j in log])
    last = {s: j for j in log for s in j["shards"]}
    per_shard, counts = {}, {}
    for s, tiles in c.shards.items():
        d, j = c.root / s, last.get(s)
        st = c.status(s)
        job_state = acct.get(j["jobid"], {}).get("state") if j else None
        if (d / "COMPLETE.json").exists():
            state = "complete"
        elif job_state in ("PENDING", "RUNNING", "REQUEUED"):
            state = job_state.lower() + (f" ({j['split']})" if j.get("split") else "")
        elif c.kept(s) and c.spec.get("ngmix_job"):
            state = "kept (ngmix job next)"
        elif j:
            state = (f"failed ({job_state}, exit {st.get('exit_code', '?')}, "
                     f"{st.get('n_final_tiles', 0)}/{len(tiles)} tiles)")
        elif c.streaming and (d / "exposures.txt").exists() and c.staged(s):
            state = "waiting (images on disk)"
        else:
            state = "unsubmitted"
        counts[state.split()[0]] = counts.get(state.split()[0], 0) + 1
        per_shard[s] = {"tiles": tiles, "state": state, "jobid": j and j["jobid"],
                        "seconds": st.get("seconds"), "head": st.get("head")}
    # Cost: every job that ran, split evenly over its shards.
    jobs = [{**j, **acct[j["jobid"]],
             "core_h": acct[j["jobid"]]["elapsed_s"] * acct[j["jobid"]]["cpus"] / 3600,
             "cpu_h": acct[j["jobid"]]["cpu_s"] / 3600}
            for j in log if acct.get(j["jobid"], {}).get("state") not in (None, "PENDING")]
    done = {s for s, v in per_shard.items() if v["state"] == "complete"}
    n_done = sum(len(c.shards[s]) for s in done)
    ok = [j for j in jobs if set(j["shards"]) <= done and j["state"] == "COMPLETED"]
    per_tile = lambda key: round(sum(j[key] for j in ok) / n_done, 2) if n_done else None
    doc = {"run": c.run, "machine": c.machine, "at": now(),
           "shards": len(c.shards), "tiles": sum(map(len, c.shards.values())),
           "states": counts, "tiles_complete": n_done,
           "core_h_total": round(sum(j["core_h"] for j in jobs), 1),
           "cpu_h_total": round(sum(j["cpu_h"] for j in jobs), 1),
           "core_h_per_tile": per_tile("core_h"), "cpu_h_per_tile": per_tile("cpu_h"),
           "peak_rss_gb_per_tile": round(max((j["max_rss_gb"] / sum(len(c.shards[s]) for s in j["shards"])
                                              for j in jobs), default=0), 1),
           "peak_rss_gb_max": round(max((j["max_rss_gb"] for j in jobs), default=0), 1),
           "shard_shape": c.spec, "per_shard": per_shard, "jobs": jobs}
    if c.streaming:
        doc["images_gb"] = c.images_gb()
        print(f"  {doc['images_gb']} GB of images in {c.images}")
    c.root.mkdir(parents=True, exist_ok=True)
    write_json(c.root / "status.json", doc)
    for s, v in per_shard.items():
        if v["state"] != "complete" or a.verbose:
            print(f"  {s} {v['state']:<12} job {v['jobid']}  {' '.join(v['tiles'])}")
    print(f"[status] {c.run} on {c.machine}: {counts}; {n_done}/{doc['tiles']} tiles "
          f"complete; {doc['core_h_total']} core-h spent, {doc['core_h_per_tile']} "
          f"core-h/tile ({doc['cpu_h_per_tile']} CPU-h/tile), peak RSS "
          f"{doc['peak_rss_gb_max']} GB -> {c.root / 'status.json'}")


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("verb", choices=["stage", "submit", "stream", "status"])
    p.add_argument("run_config")
    p.add_argument("--shards", default="", help="shard numbers, comma-separated (submit)")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--connections", type=int, default=stage_cadc.CONNECTIONS,
                   help="connections to the archive at once (stage)")
    # A shard of `sp stream`, which has looked for its files in the archive.
    p.add_argument("--one-shard", action="store_true", help=argparse.SUPPRESS)
    p.add_argument("-v", "--verbose", action="store_true")
    a = p.parse_args()
    c = Campaign(a.run_config, {"stream": True, "status": None}.get(a.verb, False))
    {"stage": cmd_stage, "submit": cmd_submit, "stream": cmd_stream,
     "status": cmd_status}[a.verb](c, a)


if __name__ == "__main__":
    main()
