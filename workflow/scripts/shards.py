#!/usr/bin/env python3
"""Run a campaign as shards, one or more to a Slurm job: `sp stream`, `sp stage`, `sp status`.

A shard is the tiles whose centers lie in one HEALPix pixel (nested, order 5: 13 tiles, 17
at most), `shard_<pixel>`, as the HATS catalogue is cut, so that every machine cuts a tile
list alike. `sp run` takes it from pixels to catalogues (workflow/scripts/allocation.py).
The exposure chain is per exposure, so a tile's catalogue does not depend on its shard;
exposures shared by two shards are processed in both.

The run config is the campaign's: its `tile_list`, and `outputs.products_dir`
as the root under which each shard publishes:

    <products_dir>/
      queue/<shard>                       its images are on disk
      queue/<shard>.<job>                 a job has it
      shard_NNNNN/tiles.txt, exposures.txt    written by stream; a line of the first is a
                                          tile and its bands
      shard_NNNNN/run.yaml                written by stream, then by the shard's job
      shard_NNNNN/products/, psf_headers.json, STATUS.json,
               COMPLETE.json, ...         published by the shard's job
      jobs/<kind>.yaml, <kind>.sh         what a job of each kind of node runs
      logs/slurm-<id>.out, status.json

`stage` fetches the images of all shards (stage_cadc.py), to keep them. `stream`
runs the campaign without holding all images at once: see `Stream`.

**A job is not a shard's.** It takes the first shard that is ready when it starts, by
renaming its file in `queue`, which only one job can do, and ends at once if there is
none. So jobs for several kinds of node wait in the queue side by side, and a shard goes
where a node comes free first. A job goes on with the next ready shard while it has the
time (`cmd_take`). `nodes:` names the kinds, each with the keys of the run
config that differ there; a kind without any (`gpu:`) is left out.

The shape of the jobs and the Slurm accounts are the `shards:` of workflow/config.yaml,
of its entry for the machine, of the run config and of the kind of node, each over the
last, key by key:

    cpus             cores per job
    mem_gb           memory per job; empty asks for the whole node's
    walltime         per job, which takes shard after shard: several times what one needs
    accounts         the one with the fewest jobs in the queue is used
    sbatch           extra sbatch flags
    each_job         shards a job runs side by side, on equal shares of its cores and memory
    tmp_reserve_gb   memory per shard held back for a RAM-disk $SLURM_TMPDIR
    min_free_gb      stream: free node-local disk a shard needs when it starts; on a
                     node with less, the job requeues itself with that node
                     excluded (where Slurm counts cores only, as on Candide)
    jobs             stream: jobs in the queue or running at once, of each kind
    ahead            stream: shards whose images are on disk, or on their way,
                     before a job takes them
    images_gb        stream: disk for images
    claims           stream: a directory of the archive's vault that several machines share
                     to run one campaign together (claims.py)
    begin            stream: the pixel to begin with, going round the list; empty begins
                     with the first
    publish_exp      also publish the products of each exposure (exp/)

`status` reads each shard's published STATUS.json and the queue, and the
cost of every job that started from `sacct` (allocated core-hours, CPU-hours,
peak RSS), and writes `<products_dir>/status.json`.
"""

import argparse
import collections
import contextlib
import ctypes
import datetime
import fcntl
import getpass
import json
import math
import os
import shlex
import shutil
import signal
import socket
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
import allocation  # noqa: E402
import claims  # noqa: E402
import container  # noqa: E402
import exposure_kinds  # noqa: E402
import gpu_servers  # noqa: E402
import prep_store  # noqa: E402
import run_config  # noqa: E402
import stage_cadc  # noqa: E402
import tile_universe  # noqa: E402


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def write_json(path, doc):
    tmp = path.with_name(f".{path.name}.tmp")
    tmp.write_text(json.dumps(doc, indent=1) + "\n")
    tmp.replace(path)


def cut(tiles):
    """{shard: its tiles}, in the order of the pixels, in which neighbors follow each
    other and share exposures."""
    pixels = {}
    for t in tiles:
        pixels.setdefault(tile_universe.pixel_of(t), []).append(t)
    return {f"shard_{p:05d}": pixels[p] for p in sorted(pixels)}


def write_shard(cfg, shard, root):
    """The run config of one shard: the campaign's, narrowed."""
    d = root / shard
    cfg = {**cfg, "run": f"{cfg['run']}_{shard}", "tile_list": str(d / "tiles.txt"),
           "outputs": {"products_dir": str(d)}}
    (d / "run.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
    return d / "run.yaml"


class Campaign:
    """A campaign's shards. With `streaming` it reads the image directory of its own
    that `sp stream` fills, `<outputs.run_dir>/images`, in place of `inputs.tiles` and
    `inputs.exposures`; what those hold is linked there (`inputs.held`). None asks
    whether there is such a directory."""

    def __init__(self, run_cfg, streaming=False):
        self.run_cfg = resolved(run_cfg)
        self.raw = run_config.read(self.run_cfg)
        config_yaml = REPO / "workflow" / "config.yaml"
        self.cfg = run_config.load(config_yaml, self.raw)
        if bad := run_config.unresolved(self.cfg):
            sys.exit(f"sp: unset or unexpanded for machine={self.cfg.get('machine')!r}: "
                     f"{', '.join(bad)}. Set them in the run config, or pick a machine "
                     "in workflow/config.yaml.")
        # With its shorthands written out, which the configs made from it do not have.
        self.raw = {k: v for k, v in run_config.expand({**self.cfg, **self.raw}).items()
                    if k in self.raw and k in self.cfg}
        self.images = Path(self.cfg["outputs"]["run_dir"]) / "images"
        self.streaming = self.images.is_dir() if streaming is None else streaming
        self.kind = exposure_kinds.get(self.cfg)
        inputs = self.cfg["inputs"]
        if self.streaming and self.kind.name == "tiles":
            self.raw["inputs"] = {**inputs,
                                  "held": [d for d in (*(inputs.get("held") or ()),
                                                       inputs["tiles"], inputs["exposures"])
                                           if Path(d).is_dir()],
                                  "tiles": str(self.images / "tiles"),
                                  "exposures": str(self.images / "exposures")}
            self.cfg = run_config.load(config_yaml, self.raw)
        self.machine = self.cfg["machine"]
        self.spec = self.cfg["shards"]
        self.run = self.cfg["run"]
        self.root = Path(self.cfg["outputs"]["products_dir"])
        if self.kind.name == "tiles":
            self.bands = tile_universe.read_tile_bands(self.cfg["tile_list"])
            self.shards = cut(self.bands)
        else:
            self.bands = {}
            self.shards = self.kind.units(self.cfg)
        self.claims = self.spec.get("claims") and claims.Claims(
            self.spec["claims"], f"{self.machine}.{getpass.getuser()}.{self.run}",
            stage_cadc.CERT)
        # {kind of node: the campaign's config there}
        self.kinds = {kind: run_config.load(config_yaml, run_config.on_node(self.raw, keys))
                      for kind, keys in (self.cfg.get("nodes") or {"cpu": {}}).items()
                      if keys is not None}

    def images_on_disk(self):
        """{path: lstat} of the images of `sp stream`, those on their way included."""
        return self.kind.images_on_disk(self.images)

    def images_gb(self):
        return round(sum(f.st_size for f in self.images_on_disk().values()) / 1e9, 1)

    def status(self, shard):
        """What the shard's job published last, written whole before COMPLETE.json."""
        f = self.root / shard / "STATUS.json"
        return json.loads(f.read_text()) if f.exists() else {}

    def job_name(self, kind):
        return f"sp-{self.run}-{kind}"

    def queued(self):
        """{jobid: (kind, state, account)} of this campaign's queued and running jobs."""
        out = subprocess.run(["squeue", "--me", "-h", "-o", "%i|%T|%a|%j"],
                             capture_output=True, text=True, check=True).stdout
        # Those of a kind that the run config has since left out go on, too.
        kinds = {self.job_name(k): k
                 for k in (f.stem for f in (self.root / "jobs").glob("*.sh"))}
        return {i: (kinds[name], state, account) for i, state, account, name in
                (line.split("|", 3) for line in out.splitlines() if line) if name in kinds}

    def cancel_left_out(self):
        """Cancel the waiting jobs of kinds that the run config has left out."""
        if jobs := [job for job, (kind, state, _) in self.queued().items()
                    if kind not in self.kinds and state == "PENDING"]:
            subprocess.run(["scancel", *jobs], check=True)

    def handed(self, queue_dir="queue"):
        """The shards that a job may take, and {shard: the job that has it}, from one
        listing, in which a shard that is being taken is one or the other."""
        d = self.root / queue_dir
        if not d.is_dir():
            return set(), {}
        names = [f.name for f in d.glob(f"{self.kind.prefix}*")]
        return ({n for n in names if "." not in n},
                dict(n.split(".") for n in names if "." in n))

    def handed_ready(self):
        """Prepared shards waiting for or running their tile stage (`queue_ready/`)."""
        return self.handed("queue_ready")

    def config(self, cfg):
        """`cfg`, one of the campaign's, as a run config: the keys that are its own."""
        own = {*self.raw, *(k for keys in (self.cfg.get("nodes") or {}).values() for k in keys or ())}
        return {k: cfg[k] for k in cfg if k in own - {"nodes"} | {"machine", "inputs", "outputs"}}

    def write_shard(self, shard):
        """The unit's list/metadata and run config, for its fetch and execution."""
        d = self.root / shard
        d.mkdir(parents=True, exist_ok=True)
        if self.kind.name == "tiles":
            (d / "tiles.txt").write_text("".join(
                f"{t} {self.bands[t] or ''}".strip() + "\n" for t in self.shards[shard]))
            return write_shard(self.config(self.cfg), shard, self.root)
        write_json(d / "visit.json", self.shards[shard])
        unit_cfg = {**self.config(self.cfg), "run": f"{self.cfg['run']}_{shard}",
                    "outputs": {"run_dir": str(self.cfg["outputs"]["run_dir"]),
                                "products_dir": str(d)}}
        (d / "run.yaml").write_text(yaml.safe_dump(unit_cfg, sort_keys=False))
        return d / "run.yaml"

    def write_jobs(self):
        """What a job of each kind runs."""
        for d in ("jobs", "queue", "queue_ready", "logs"):
            (self.root / d).mkdir(parents=True, exist_ok=True)
        for kind, cfg in self.kinds.items():
            f = self.root / "jobs" / f"{kind}.yaml"
            f.write_text(yaml.safe_dump(self.config(cfg), sort_keys=False))
            f.with_suffix(".sh").write_text(
                f"#!/bin/bash\n# Written by `sp stream -c {self.run_cfg}`\n"
                f"exec {SP} take -c {f}\n")


def fetch_shared(c):
    """Fetch the image and the files all units read, and stop if one is missing that only
    the user can put there, before hours of downloads."""
    kind = getattr(c, "kind", None) or exposure_kinds.get(c.cfg)
    if not c.cfg.get("container"):
        container.pull()
    if lines := kind.missing_by_hand(c.cfg):
        sys.exit("sp stage: " + "\n  ".join(lines))
    shared = kind.shared_files(c.cfg)
    stage_cadc.check_shared(shared)
    if shared:
        stage_cadc.stage({}, c.cfg["inputs"], shared=shared)


def cmd_stage(c, a):
    kind = getattr(c, "kind", None) or exposure_kinds.get(c.cfg)
    if kind.name != "tiles":
        if not a.one_shard:
            fetch_shared(c)
            for uid, meta in c.shards.items():
                kind.stage_unit(uid, meta, c.images, c.cfg, connections=a.connections)
            return
        meta = json.loads((c.root / "visit.json").read_text())
        kind.stage_unit(c.root.name, meta, c.images, c.cfg, connections=a.connections)
        return
    tiles = [t for shard in c.shards.values() for t in shard]
    if not a.one_shard:
        fetch_shared(c)
    bands = stage_cadc.bands_of(tiles, c.cfg)
    if lost := [t for t in tiles if t not in bands]:
        print(f"[left out] the archive has no r image of: {' '.join(lost)}", flush=True)
        if not a.one_shard or not bands:
            sys.exit(stage_cadc.REFUSED)
    if short := [t for t in tiles if c.bands[t] and not
                 set(run_config.parse_bands(c.bands[t])) & set(run_config.candidate_bands(c.cfg))
                 <= set(bands.get(t, "").split(","))]:
        print("[refused] the archive lacks r or a band that the tile list names: "
              + ", ".join(f"{t} {c.bands[t]}" for t in short), flush=True)
        sys.exit(stage_cadc.REFUSED)
    if not a.one_shard:
        choices = [set(b.split(",")) for b in run_config.band_choices(c.cfg)]
        if few := [f"{t} {b}" for t, b in bands.items()
                   if not c.bands[t] and not any(b_ <= set(b.split(",")) for b_ in choices)]:
            sys.exit("sp stage: the archive lacks a band of these tiles. Name the bands they "
                     "have in the tile list:\n  " + "\n  ".join(few))
    tiles = list(bands)
    if a.one_shard:
        # A tile and its bands, for the shard's job.
        Path(c.cfg["tile_list"]).write_text("".join(f"{t} {bands[t]}\n" for t in tiles))
    stage_inputs = (
        c.cfg["inputs"] if c.cfg["exposure_masking"] == "weightmask"
        else {k: v for k, v in c.cfg["inputs"].items() if k != "flats"}
    )
    stage_cadc.stage(
        {t: run_config.fetched_bands(c.cfg, bands[t]) for t in tiles},
        stage_inputs, connections=a.connections, held=stage_cadc.held_dirs(c.cfg["inputs"]),
        exposure_list=c.root / "exposures.txt" if a.one_shard else None)


def submit(c, kind, queued):
    """Submit a job for one kind of node. Its id and its account."""
    spec = c.kinds[kind]["shards"]
    accounts = [account for *_, account in queued.values()]
    account = min(spec["accounts"], key=accounts.count)
    cmd = ["sbatch", "--parsable", "-A", account, "-J", c.job_name(kind),
           "-t", str(spec["walltime"]), "-n", "1", "-c", str(spec["cpus"]),
           "--signal=B:TERM@240", "-o", str(c.root / "logs" / "slurm-%j.out")]
    if spec.get("mem_gb"):
        cmd.append(f"--mem={spec['mem_gb']}G")
    if spec.get("min_free_gb"):
        cmd += ["--requeue", "--open-mode=append"]
    cmd += shlex.split(spec.get("sbatch") or "")
    # Not the allocation this may run in: its SLURM_TMPDIR is not the job's.
    env = {k: v for k, v in os.environ.items() if not k.startswith("SLURM_")}
    env.setdefault("CLUSTER", c.machine)  # Trillium's sbatch fails without it
    jobid = subprocess.check_output([*cmd, str(c.root / "jobs" / f"{kind}.sh")],
                                    cwd=str(c.root), text=True, env=env).strip().split(";")[0]
    print(f"[submit] {kind} job {jobid} ({account})", flush=True)
    return jobid, account


def take_next(root, job, queue_dir="queue", prefix="shard_"):
    """Rename the first ready unit in ``queue_dir`` for this job, or None."""
    d = root / queue_dir
    if not d.is_dir():
        return None
    for f in sorted(f for f in d.glob(f"{prefix}*") if not f.suffix):
        taken = f.with_name(f"{f.name}.{job}")
        # Another job may be first. A shared disk may also say so of a rename that it
        # did, so what counts is what is there.
        with contextlib.suppress(FileNotFoundError):
            f.rename(taken)
        if taken.exists():
            return f.name
    return None


def take(root, job, n, queue_dir="queue", prefix="shard_"):
    """The first n ready units for this job, with those it had before Slurm started it
    again."""
    d = root / queue_dir
    def had():
        if not d.is_dir():
            return []
        return sorted(f.stem for f in d.glob(f"{prefix}*.{job}")
                      if not (root / f.stem / "COMPLETE.json").exists())
    while len(had()) < n and take_next(root, job, queue_dir, prefix):
        pass
    return had()


def _count_unclaimed(root, queue_dir, prefix="shard_"):
    d = root / queue_dir
    return sum(1 for f in d.glob(f"{prefix}*") if not f.suffix) if d.is_dir() else 0


def _has_tile_kind(root):
    """Whether any configured node kind in this campaign runs `phase: tile`."""
    jobs_dir = root / "jobs"
    if not jobs_dir.is_dir():
        return False
    for f in jobs_dir.glob("*.yaml"):
        try:
            doc = yaml.safe_load(f.read_text()) or {}
        except Exception:
            continue
        if (doc.get("shards") or {}).get("phase") == "tile":
            return True
    return False


def cmd_take(run_cfg):
    """In a job: take the next ready shards and run them, side by side, each on its share of
    the cores. A share whose shard is complete takes the next, while the job has twice the
    time left that its longest shard took and none has failed.

    Supports single-phase (`phase: all`) and two-phase opportunistic scheduling:
    - `prep`: runs exposure prep only into `<run_dir>/prepared_exp` and publishes
      each shard into `queue_ready/`.
    - `tile`: takes prepared shards from `queue_ready/` and runs tile stages only.
    - `auto`: opportunistic CPU mode; preps raw shards while `queue_ready/` is below
      `max_ready`, then runs full shards from `queue/` or drains `queue_ready/`.

    When GPUs are allocated (and `phase != "prep"`), the Apptainer sandbox and the
    persistent `jax-psf` and `ngmix` GPU servers are started once for the whole job
    and shared across all concurrent and subsequent shards.
    """
    raw = run_config.read(run_cfg)
    cfg = run_config.load(REPO / "workflow" / "config.yaml", raw)
    kind = exposure_kinds.get(cfg)
    prefix = kind.prefix
    root, spec = Path(cfg["outputs"]["products_dir"]), cfg["shards"]
    phase = spec.get("phase") or "all"
    max_ready = int(spec["max_ready"]) if spec.get("max_ready") is not None else 4
    prep_store_path = Path(cfg["outputs"]["run_dir"]) / "prepared_exp"
    n, job = int(spec.get("each_job") or 1), os.environ["SLURM_JOB_ID"]
    if spec.get("min_free_gb"):
        allocation.decline_full_node(n * float(spec["min_free_gb"]))

    has_tile_kind = _has_tile_kind(root)

    def pick_next():
        if phase == "all":
            s = take_next(root, job, "queue", prefix)
            return (s, "all", "queue") if s else None
        if phase == "prep":
            s = take_next(root, job, "queue", prefix)
            return (s, "prep", "queue") if s else None
        if phase == "tile":
            s = take_next(root, job, "queue_ready", prefix)
            return (s, "tile", "queue_ready") if s else None
        if phase == "auto":
            ready_n = _count_unclaimed(root, "queue_ready", prefix)
            if ready_n < max_ready:
                if s := take_next(root, job, "queue", prefix):
                    return (s, "prep", "queue")
            if s := take_next(root, job, "queue", prefix):
                return (s, "all", "queue")
            if not has_tile_kind or ready_n > max_ready:
                if s := take_next(root, job, "queue_ready", prefix):
                    return (s, "tile", "queue_ready")
            return None
        sys.exit(f"sp: invalid shards.phase={phase!r}; expected all, prep, tile, or auto")

    # Claim initial units, including any held before Slurm restarted this job.
    initial = []
    if phase in ("all", "prep"):
        initial = [(s, phase, "queue") for s in take(root, job, n, "queue", prefix)]
    elif phase == "tile":
        initial = [(s, "tile", "queue_ready") for s in take(root, job, n, "queue_ready", prefix)]
    elif phase == "auto":
        for qdir, rphase in (("queue_ready", "tile"), ("queue", "prep")):
            d = root / qdir
            if d.is_dir():
                for f in sorted(d.glob(f"{prefix}*.{job}")):
                    if not (root / f.stem / "COMPLETE.json").exists():
                        initial.append((f.stem, rphase, qdir))
        while len(initial) < n and (nxt := pick_next()):
            initial.append(nxt)
    if not initial:
        print(f"sp: no {kind.unit_label[:-1]} is ready", flush=True)
        return 0

    cores = sorted(os.sched_getaffinity(0))
    share = len(cores) // len(initial)
    # The image follows the links to these. A run's memory is the least of its limits.
    env = dict(os.environ, SLURM_MEM_PER_NODE=str(allocation.allocation_mem_mb() // len(initial)))
    if held_binds := ",".join(map(str, stage_cadc.held_dirs(cfg["inputs"]))):
        env["APPTAINER_BIND"] = held_binds

    # Unpack the container sandbox once per Slurm job and share persistent GPU
    # servers across all concurrent and sequential shards in this allocation.
    job_image = None
    job_servers = []
    try:
        if tmpdir := os.environ.get("SLURM_TMPDIR"):
            img_candidate = Path(
                cfg.get("container") or container.CACHE / f"shapepipe-{container.tag()}.sif"
            )
            if img_candidate.is_file():
                job_image = Path(tmpdir) / f"sp-job-{job}-image"
                build_tmp = Path(tmpdir) / f"sp-job-{job}-tmp"
                build_cache = Path(tmpdir) / f"sp-job-{job}-cache"
                shutil.rmtree(job_image, ignore_errors=True)
                build_tmp.mkdir(parents=True, exist_ok=True)
                build_cache.mkdir(parents=True, exist_ok=True)
                try:
                    res = subprocess.run(
                        ["apptainer", "build", "--disable-cache", "--sandbox",
                         str(job_image), str(img_candidate)],
                        cwd=str(build_tmp),
                        env={
                            **env,
                            "TMPDIR": str(build_tmp),
                            "APPTAINER_TMPDIR": str(build_tmp),
                            "APPTAINER_CACHEDIR": str(build_cache),
                            "XDG_CACHE_HOME": str(build_cache),
                        },
                        capture_output=True, text=True,
                    )
                    if res.returncode != 0:
                        sys.stderr.write(res.stdout)
                        sys.stderr.write(res.stderr)
                        res.check_returncode()
                finally:
                    shutil.rmtree(build_tmp, ignore_errors=True)
                    shutil.rmtree(build_cache, ignore_errors=True)
                env["SP_JOB_IMAGE"] = str(job_image)

        if kind.uses_gpu_servers and gpu_servers.gpus() and phase != "prep":
            srv_cfg = dict(cfg)
            srv_cfg["container"] = str(job_image) if job_image else container.image(cfg)
            if allocation.uses_jax_server(srv_cfg):
                psf_procs, psf_socks = gpu_servers.start(srv_cfg, root / "logs")
                job_servers += psf_procs
                env.update(SP_JAX_SERVER=psf_socks, APPTAINERENV_SP_JAX_SERVER=psf_socks)
            if srv_cfg.get("ngmix_backend") == "jax":
                ngmix_procs, socks = gpu_servers.start_ngmix(srv_cfg, root / "logs")
                job_servers += ngmix_procs
                env.update(SP_NGMIX_SERVER=socks, APPTAINERENV_SP_NGMIX_SERVER=socks)

        runs, stopped = {}, []  # {Popen: (unit, run_phase, qdir, cores, began)}
        unit_threads = min(share, int((cfg.get("stream") or {}).get("threads") or share))
        max_failures = 1 if kind.name == "tiles" else max(3, n // 2)

        def stop(*_):
            stopped.append(True)
            for run in runs:
                run.terminate()

        def start(shard, run_phase, qdir, mine):
            if kind.name == "tiles":
                shard_cfg = str(write_shard(raw, shard, root))
                if run_phase == "all" and phase == "all":
                    cmd = ["taskset", "-c", mine, str(SP), "run", "-c", shard_cfg]
                else:
                    cmd = [
                        "taskset", "-c", mine, str(SP), "run",
                        "--phase", run_phase, "--prep-store", str(prep_store_path),
                        "--shard", shard, "-c", shard_cfg,
                    ]
            else:
                unit_cfg = {
                    **raw, "run": f"{raw['run']}_{shard}",
                    "outputs": {"run_dir": str(cfg["outputs"]["run_dir"]),
                                "products_dir": str(root / shard)},
                }
                cfg_path = root / shard / "run.yaml"
                cfg_path.parent.mkdir(parents=True, exist_ok=True)
                cfg_path.write_text(yaml.safe_dump(unit_cfg, sort_keys=False))
                cmd = [
                    "taskset", "-c", mine, sys.executable, str(HERE / "exposure_kinds.py"),
                    "run-unit", str(cfg_path), "--threads", str(unit_threads),
                ]
            runs[subprocess.Popen(cmd, env=env)] = (shard, run_phase, qdir, mine, time.time())

        signal.signal(signal.SIGTERM, stop)
        for i, (shard, run_phase, qdir) in enumerate(initial):
            start(shard, run_phase, qdir, ",".join(map(str, cores[i * share:(i + 1) * share])))
        longest, worst, n_failed = 0, 0, 0
        while runs:
            time.sleep(5)
            for run in [r for r in runs if r.poll() is not None]:
                shard, run_phase, qdir, mine, began = runs.pop(run)
                if run.returncode == 0 and run_phase == "prep":
                    (root / "queue_ready").mkdir(parents=True, exist_ok=True)
                    (root / "queue_ready" / shard).touch()
                    (root / "queue" / f"{shard}.{job}").unlink(missing_ok=True)
                if run.returncode != 0:
                    n_failed += 1
                longest = max(longest, time.time() - began)
                worst = worst or run.returncode
                left = float(os.environ.get("SLURM_JOB_END_TIME", 0)) - time.time()
                if (not stopped and n_failed < max_failures
                        and left > 2 * longest and (nxt := pick_next())):
                    start(*nxt, mine)
        return worst if kind.name == "tiles" else (0 if n_failed < max_failures else worst)
    finally:
        gpu_servers.stop(job_servers)
        if job_image is not None:
            shutil.rmtree(job_image, ignore_errors=True)
        if tmpdir := os.environ.get("SLURM_TMPDIR"):
            shutil.rmtree(Path(tmpdir) / f"sp-jax-cache-{job}", ignore_errors=True)


class Stream:
    """`sp stream`: a campaign whose images are on disk only while it needs them.

    A plain loop on a node with internet repeats three steps until every shard is
    complete or set aside. It keeps jobs waiting for each kind of node, as many as there
    are shards ready and up to `jobs` in the queue. It fetches the images of the next
    shards, up to `ahead` of the jobs, each with a process of its own (`sp stage` on the
    shard's run config), two at a time. It deletes the coadds of complete shards, and,
    when a fetch needs the room within `images_gb`, the exposures no shard on disk needs,
    those unused longest first: neighbors share them.

    What is on disk, what is in the queue and which shards have COMPLETE.json are the
    state, so the same command goes on after a stop, and jobs go on without it. The images
    are in a directory of the run's own, where those that `inputs.tiles`,
    `inputs.exposures` or `inputs.compressed` hold are links, so nothing else is ever
    deleted.

    It goes through the shards in the order of their pixels, from `begin` and round to it.
    With `shards.claims` it fetches only shards that it has claimed, and puts each complete
    shard into its claim. A shard that it sets aside is free for the others. It ends when
    every other shard is done, here or elsewhere.
    """

    FETCHES = 2
    ATTEMPTS = 2
    DELIVERIES = 4
    CLAIMS_S = 3600   # between two readings of the claims
    # Room made for a shard before its size is known. The coadds of a tile in five
    # bands and its exposures take 7.4 GB at most, 4.2 where a block shares them.
    GB_PER_TILE = 8

    def __init__(self, c):
        self.c = c
        self.kind = c.kind
        self.ahead, self.attempts = int(c.spec["ahead"]), self.ATTEMPTS
        self.images_gb = float(c.spec["images_gb"])
        stream_cfg = c.cfg.get("stream") or {}
        self.max_fetches = int(stream_cfg.get("fetches") or self.FETCHES)
        raw_hosts = stream_cfg.get("fetch_hosts") or ()
        self.fetch_hosts = (
            [h.strip() for h in raw_hosts.split(",") if h.strip()]
            if isinstance(raw_hosts, str) else list(raw_hosts)
        )
        self.fetch_host_of = {}  # {unit: host}
        if self.kind.name == "tiles":
            self.shard_of = {path.name: s for s, tiles in c.shards.items() for t in tiles
                             for path in (*stage_cadc.tile_files(t, c.cfg["inputs"], run_config.BANDS),
                                          stage_cadc.r_exposures_path(t, c.cfg["inputs"]))}
        else:
            self.shard_of = {}
        self.claims = c.claims
        self.order = self.kind.order(c.shards, c.spec.get("begin"))
        self.claims_read = 0
        if self.claims:
            self.claims.seen()  # before a job starts on a shard that another machine has
        self.done = set()
        self.taken = {}        # {shard: the job that has it in queue/}
        self.ready = set()
        self.prep_taken = {}   # {shard: the job that has it in queue_ready/}
        self.prep_ready = set()
        self.prep_store = Path(c.cfg["outputs"]["run_dir"]) / "prepared_exp"
        self.two_phase = self.kind.name == "tiles" and any(
            (kcfg["shards"].get("phase") or "all") != "all"
            for kcfg in c.kinds.values()
        )
        self.fetching = {}     # {shard: process}
        self.delivering = {}
        self.failed = collections.Counter()
        self.find_done()

    def unit_of_image(self, path):
        if self.kind.name == "tiles":
            return self.shard_of.get(path.name.removeprefix(".part."))
        return path.parent.name

    def exposures(self, shard):
        if not self.kind.hold_raw_for_tiles:
            return ()
        f = self.c.root / shard / "exposures.txt"
        return f.read_text().split() if f.exists() else None

    def find_done(self):
        new = {s for s in self.c.shards.keys() - self.done
               if self.kind.is_done(self.c.root, s, self.c.shards[s])}
        self.done |= new
        return new

    def fail(self, shard, what):
        self.failed[shard] += 1
        print(f"[failed] {shard}: {what}, {self.failed[shard]} of {self.attempts} attempts",
              flush=True)

    def set_aside(self):
        return {s for s, n in self.failed.items() if n >= self.attempts} - self.done

    def make_room(self, shard=None):
        """Delete raw files of complete units, then unused files until one more unit fits."""
        files = self.c.images_on_disk()
        coming = {*self.fetching, *([shard] if shard else [])}
        active = (
            self.taken.keys() | self.ready
            | self.prep_taken.keys() | self.prep_ready | coming
        )
        if self.kind.hold_raw_for_tiles:
            lists = {s: {p.name for e in self.exposures(s) or ()
                         for p in stage_cadc.exp_paths(e, self.c.cfg["inputs"])} for s in active}
            needed = set().union(*lists.values())
            # A fetch that has not said yet which exposures it needs may need any.
            known = all(self.exposures(s) is not None for s in self.fetching)
            if self.two_phase and self.prep_store.is_dir() and known:
                needed_exp_ids = {e for s in active for e in self.exposures(s) or ()}
                prep_store.prune_unused(self.prep_store, needed_exp_ids, active)
            theirs = set().union(*(lists[s] for s in coming))
        else:
            needed, known, theirs = set(), True, set()
        used = sum(st.st_size for path, st in files.items()
                   if path.name.removeprefix(".part.") not in theirs
                   and self.unit_of_image(path) not in coming)
        limit = 1e9 * (self.images_gb - sum(
            self.kind.work_size_gb(s, self.c.shards[s]) for s in coming))
        for path in sorted(files, key=lambda p: files[p].st_mtime):
            name = path.name.removeprefix(".part.")
            of = self.unit_of_image(path)
            if of in self.done or (used > limit and of not in active
                                   and name not in needed and (of or known)):
                path.unlink(missing_ok=True)
                used -= files[path].st_size
        if not self.kind.hold_raw_for_tiles:
            visits_root = self.c.images / "visits"
            if visits_root.is_dir():
                for u in self.done - active:
                    with contextlib.suppress(OSError):
                        (visits_root / u).rmdir()
        return used <= limit

    def look(self):
        """Read what jobs did since the last pass. {jobid: (kind, state, account)} of those
        in the queue."""
        c, before, before_prep = self.c, self.taken, self.prep_taken
        # In this order: a job that has a shard is in the queue, or was.
        self.ready, self.taken = c.handed()
        self.prep_ready, self.prep_taken = c.handed_ready()
        queued = c.queued()
        # The shared disk shows this machine what a job wrote in a folder minutes late,
        # but at once after a write from here. Refresh shard dirs and both queue dirs
        # before concluding any ended job failed.
        ended = [s for s, job in (*self.taken.items(), *self.prep_taken.items())
                 if job not in queued]
        if ended:
            for d in (*(c.root / s for s in ended), c.root / "queue", c.root / "queue_ready"):
                if d.is_dir():
                    (mine := d / ".look").touch()
                    mine.unlink(missing_ok=True)
            self.ready, self.taken = c.handed()
            self.prep_ready, self.prep_taken = c.handed_ready()
        for s in self.find_done():
            lost = c.status(s).get("compressed") is False
            print(f"[done] {s}" + (f", but not all its images were compressed: "
                                   f"{c.root / s / 'logs' / 'compress.log'}" if lost else ""),
                  flush=True)
            for e in self.exposures(s) or ():  # now last used
                for p in stage_cadc.exp_paths(e, c.cfg["inputs"]):
                    with contextlib.suppress(FileNotFoundError):
                        os.utime(p, follow_symlinks=False)
        for s, job in list(self.taken.items()):
            if s not in before and job in queued:
                print(f"[start] {s} in {queued[job][0]} job {job}", flush=True)
            if s in self.done or s in self.prep_ready or s in self.prep_taken:
                (c.root / "queue" / f"{s}.{job}").unlink(missing_ok=True)
                del self.taken[s]
            elif job not in queued:
                noun = "catalogues" if self.kind.name == "tiles" else "products"
                self.fail(s, f"job {job} ended without its {noun}")
                del self.taken[s]
                was = c.root / "queue" / f"{s}.{job}"
                if s in self.set_aside() or (self.claims and not self.claims.mine(s)):
                    was.unlink(missing_ok=True)
                else:
                    was.rename(c.root / "queue" / s)
                    self.ready.add(s)
        for s, job in list(self.prep_taken.items()):
            if s not in before_prep and job in queued:
                print(f"[start] {s} (tile) in {queued[job][0]} job {job}", flush=True)
            if s in self.done:
                (c.root / "queue_ready" / f"{s}.{job}").unlink(missing_ok=True)
                del self.prep_taken[s]
            elif job not in queued:
                noun = "catalogues" if self.kind.name == "tiles" else "products"
                self.fail(s, f"job {job} ended without its {noun}")
                del self.prep_taken[s]
                was = c.root / "queue_ready" / f"{s}.{job}"
                if s in self.set_aside() or (self.claims and not self.claims.mine(s)):
                    was.unlink(missing_ok=True)
                else:
                    was.rename(c.root / "queue_ready" / s)
                    self.prep_ready.add(s)
        self.drop({s for s in self.ready
                   if s in self.done or s in self.prep_ready or s in self.prep_taken
                   or (self.claims and not self.claims.mine(s))})
        for s in list(self.prep_ready):
            if s in self.done or (self.claims and not self.claims.mine(s)):
                (c.root / "queue_ready" / s).unlink(missing_ok=True)
                self.prep_ready.discard(s)
        return queued

    def drop(self, shards):
        for s in shards:
            (self.c.root / "queue" / s).unlink(missing_ok=True)
        self.ready -= shards

    def step(self):
        """One pass. Whether there is nothing left to do."""
        c = self.c
        queued = self.look()
        for s, process in list(self.fetching.items()):
            if process.poll() is None:
                continue
            del self.fetching[s]
            self.fetch_host_of.pop(s, None)
            if process.returncode == 0:
                (c.root / "queue" / s).touch()
                self.ready.add(s)
            elif process.returncode == stage_cadc.REFUSED:
                self.fail(s, "the archive refused some of its images")
            else:
                print(f"[retry] the fetch of {s} stopped: see {self.log(s)}", flush=True)

        if self.claims:
            self.share()
        active = (
            self.taken.keys() | self.ready
            | self.prep_taken.keys() | self.prep_ready
            | self.fetching.keys()
        )
        elsewhere = {s for s in c.shards if self.claims and self.claims.done(s)}
        waiting = [s for s in self.order
                   if s not in self.done | active | self.set_aside() | elsewhere]
        claimable_waiting = (
            [s for s in waiting if self.claims.mine(s) or self.claims.free(s)]
            if self.claims else waiting
        )
        unprepped_remaining = (
            len(claimable_waiting) + len(self.fetching) + len(self.ready) + len(self.taken)
        )
        has_tile_kind = any(
            (kcfg["shards"].get("phase") or "all") == "tile" for kcfg in c.kinds.values()
        )

        for kind, cfg in c.kinds.items():
            states = [state for k, state, _ in queued.values() if k == kind]
            spec = cfg["shards"]
            phase = spec.get("phase") or "all"
            each = int(spec.get("each_job") or 1)
            if phase == "tile":
                min_ready = int(spec.get("min_ready") or 1)
                watermark = min_ready if unprepped_remaining > 0 else 1
                useful = (
                    max(1, len(self.prep_ready) // max(each, watermark))
                    if len(self.prep_ready) >= watermark else 0
                )
            elif phase == "prep":
                cap = spec.get("max_ready")
                headroom = (
                    max(0, int(cap) - len(self.prep_ready) - len(self.prep_taken))
                    if cap is not None else len(self.ready)
                )
                useful = math.ceil(min(len(self.ready), headroom) / each)
            elif phase == "auto":
                cap = int(spec["max_ready"]) if spec.get("max_ready") is not None else 4
                extra_ready = (
                    max(0, len(self.prep_ready) - cap) if has_tile_kind
                    else len(self.prep_ready)
                )
                useful = math.ceil((len(self.ready) + extra_ready) / each)
            else:
                min_ready = int(spec.get("min_ready") or 1)
                watermark = min_ready if (claimable_waiting or self.fetching) else 1
                useful = (
                    math.ceil(len(self.ready) / each)
                    if len(self.ready) >= watermark else 0
                )
            for _ in range(min(useful - states.count("PENDING"), int(spec["jobs"]) - len(states))):
                job, account = submit(c, kind, queued)
                queued[job] = (kind, "PENDING", account)

        room, checked = True, False
        for s in waiting:
            if (len(self.fetching) >= self.max_fetches
                    or len(self.ready) + len(self.fetching) >= self.ahead):
                break
            if self.claims and not (self.claims.mine(s) or self.claims.free(s)):
                continue  # another machine has it
            checked = True
            if not (room := self.make_room(s)):
                break
            if not self.claims or self.claims.mine(s) or self.claims.take(s):
                self.fetch(s)
        if not checked:
            room = self.make_room()
        if waiting and not (active or self.fetching or room):
            sys.exit(f"sp stream: no {self.kind.unit_label[:-1]} fits in shards.images_gb: {self.images_gb:.0f}")
        return not (waiting or active or self.delivering)

    def share(self):
        """Read the claims once an hour, give up the shards that another machine took
        while this one was not seen and those set aside, and put complete shards into
        theirs."""
        c = self.c
        if time.time() - self.claims_read > self.CLAIMS_S:
            self.claims.seen()
            self.claims_read = time.time()
            if lost := [job for s, job in (*self.taken.items(), *self.prep_taken.items())
                        if not self.claims.mine(s)]:
                subprocess.run(["scancel", *lost], check=True)
        for s in self.set_aside():
            if self.claims.mine(s):
                self.claims.write(self.claims.name(s), claims.GIVEN_UP)
        for s, process in list(self.delivering.items()):
            if process.poll() is not None:
                del self.delivering[s]
                if process.returncode == 0:
                    self.claims.notes[self.claims.name(s)] += " done"
                else:
                    print(f"[retry] the delivery of {s} stopped: see {self.log(s, 'deliver')}",
                          flush=True)
        for s in sorted(s for s in self.done - self.delivering.keys() if not self.claims.done(s)):
            if len(self.delivering) == self.DELIVERIES:
                break
            if self.claims.mine(s) or (self.claims.free(s) and self.claims.take(s)):
                self.delivering[s] = self.start(
                    "deliver", s, "deliver", c.run_cfg, self.claims.name(s))

    def log(self, shard, verb="fetch"):
        return self.c.root / "logs" / f"{verb}-{shard}.log"

    def start(self, verb, shard, *args, host=None):
        cmd = [sys.executable, str(HERE / "shards.py"), *map(str, args)]
        local_name = socket.gethostname().split(".")[0]
        if host and host.split(".")[0] != local_name:
            cmd = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15",
                   "-o", "ServerAliveInterval=30", "-o", "ServerAliveCountMax=3",
                   host, shlex.join(cmd)]
        with open(self.log(shard, verb), "a") as log:
            return subprocess.Popen(
                cmd,
                stdout=log, stderr=subprocess.STDOUT,
                # It ends with this process, however that ends.
                preexec_fn=lambda: ctypes.CDLL(None).prctl(1, signal.SIGTERM))

    def _pick_fetch_host(self):
        if not self.fetch_hosts:
            return None
        busy = collections.Counter(self.fetch_host_of.values())
        return min(self.fetch_hosts, key=lambda h: busy[h])

    def fetch(self, shard):
        host = self._pick_fetch_host()
        if host:
            self.fetch_host_of[shard] = host
        self.fetching[shard] = self.start(
            "fetch", shard, "stage", self.c.write_shard(shard), "--one-shard", host=host)

    def summary(self):
        elsewhere = self.claims and sum(self.claims.done(s) for s in self.c.shards.keys() - self.done)
        running = len(self.taken) + len(self.prep_taken)
        return (f"[stream] {len(self.done)} of {len(self.c.shards)} {self.kind.unit_label} done"
                + (f" and {elsewhere} elsewhere" if self.claims else "")
                + f", {running} running, {len(self.ready)} ready"
                + (f", {len(self.prep_ready)} prepared" if self.two_phase else "")
                + f", {len(self.fetching)} being fetched, {len(self.set_aside())} set aside; "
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
                deadline = time.time() + 60
                while time.time() < deadline:
                    if any(p.poll() is not None
                           for p in (*self.fetching.values(), *self.delivering.values())):
                        break
                    time.sleep(min(2, max(0.0, deadline - time.time())))
        if idle := [job for job, (_, state, _) in self.c.queued().items() if state == "PENDING"]:
            subprocess.run(["scancel", *idle], check=True)
        if self.claims:
            self.claims.leave()
        aside = self.set_aside()
        for path in self.c.images_on_disk():
            if self.unit_of_image(path) not in aside:
                path.unlink(missing_ok=True)
        if not self.kind.hold_raw_for_tiles and (self.c.images / "visits").is_dir():
            for d in list((self.c.images / "visits").iterdir()):
                if d.is_dir() and d.name not in aside:
                    with contextlib.suppress(OSError):
                        d.rmdir()
        if aside:
            sys.exit(f"sp stream: set aside after {self.attempts} failures: "
                     f"{', '.join(sorted(aside))}. Their logs are in {self.c.root / 'logs'}. "
                     "Run it again to try them again.")


def cmd_stream(c, a):
    if c.cfg["input_type"] != "data":
        sys.exit("sp stream: runs real sky; `sp run` runs simulated images")
    for d in (c.images / sub for sub in c.kind.image_subdirs()):
        d.mkdir(parents=True, exist_ok=True)
    lock = open(c.images / "lock", "w")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        sys.exit(f"sp stream: another one is running this campaign ({c.images / 'lock'})")
    if a.leave:
        if jobs := c.queued():
            subprocess.run(["scancel", *jobs], check=True)
        for path in (*c.images_on_disk(), *(c.root / "queue").glob(f"{c.kind.prefix}*"),
                     *(c.root / "queue_ready").glob(f"{c.kind.prefix}*")):
            path.unlink(missing_ok=True)
        if not c.kind.hold_raw_for_tiles:
            shutil.rmtree(c.images / "visits", ignore_errors=True)
        shutil.rmtree(Path(c.cfg["outputs"]["run_dir"]) / "prepared_exp", ignore_errors=True)
        return c.claims and c.claims.leave()
    fetch_shared(c)
    c.write_jobs()
    c.cancel_left_out()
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
    acct = sacct([f.stem.removeprefix("slurm-") for f in (c.root / "logs").glob("slurm-*.out")])
    ready, taken = c.handed()
    prep_ready, prep_taken = c.handed_ready()
    per_shard, counts = {}, collections.Counter()
    for s, meta in c.shards.items():
        st = c.status(s)
        job = prep_taken.get(s) or taken.get(s) or st.get("job")
        if c.kind.is_done(c.root, s, meta):
            state = "complete"
        elif s in prep_taken or s in taken:
            state = "running"
        elif st:
            detail = (f", {st['n_final_tiles']}/{len(meta)} tiles"
                      if c.kind.name == "tiles" else "")
            state = f"failed (exit {st['exit_code']}{detail})"
        elif s in prep_ready:
            state = "prepared"
        else:
            state = "ready" if s in ready else "waiting"
        counts[state.split()[0]] += 1
        entry = {"state": state, "jobid": job,
                 "node": st.get("node"), "cores": st.get("cores"),
                 "seconds": st.get("seconds"), "head": st.get("head")}
        if c.kind.name == "tiles":
            entry["tiles"] = meta
        else:
            entry["visit"] = meta["visit"]
            entry["band"] = meta["band"]
        per_shard[s] = entry
    n_done = sum(c.kind.item_count(c.shards[s]) for s, v in per_shard.items()
                 if v["state"] == "complete")
    n_total = sum(c.kind.item_count(m) for m in c.shards.values())
    jobs = {i: {**j, "core_h": j["elapsed_s"] * j["cpus"] / 3600, "cpu_h": j["cpu_s"] / 3600}
            for i, j in acct.items()}
    ended = [j for j in jobs.values() if j["state"] == "COMPLETED"]
    per_item = lambda key: round(sum(j[key] for j in ended) / n_done, 2) if n_done else None
    item_key = "tile" if c.kind.name == "tiles" else "visit"
    doc = {"run": c.run, "machine": c.machine, "kind": c.kind.name, "at": now(),
           "shards": len(c.shards), c.kind.item_label: n_total,
           "states": counts, f"{c.kind.item_label}_complete": n_done,
           "core_h_total": round(sum(j["core_h"] for j in jobs.values()), 1),
           "cpu_h_total": round(sum(j["cpu_h"] for j in jobs.values()), 1),
           f"core_h_per_{item_key}": per_item("core_h"),
           f"cpu_h_per_{item_key}": per_item("cpu_h"),
           "peak_rss_gb_max": round(max((j["max_rss_gb"] for j in jobs.values()), default=0), 1),
           "per_shard": per_shard, "jobs": jobs}
    if c.streaming:
        doc["images_gb"] = c.images_gb()
        print(f"  {doc['images_gb']} GB of images in {c.images}")
    c.root.mkdir(parents=True, exist_ok=True)
    write_json(c.root / "status.json", doc)
    for s, v in per_shard.items():
        if v["state"] != "complete" or a.verbose:
            label = " ".join(v["tiles"]) if c.kind.name == "tiles" else f"{v['band']} {v['visit']}"
            print(f"  {s} {v['state']:<12} job {v['jobid']}  {label}")
    print(f"[status] {c.run} on {c.machine}: {dict(counts)}; {n_done}/{n_total} {c.kind.item_label} "
          f"complete; {doc['core_h_total']} core-h spent, {doc[f'core_h_per_{item_key}']} "
          f"core-h/{item_key} ({doc[f'cpu_h_per_{item_key}']} CPU-h/{item_key}), peak RSS "
          f"{doc['peak_rss_gb_max']} GB -> {c.root / 'status.json'}")


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("verb", choices=["stage", "stream", "status", "take", "deliver"])
    p.add_argument("run_config")
    p.add_argument("claim", nargs="?", help=argparse.SUPPRESS)  # deliver, for `sp stream`
    p.add_argument("--leave", action="store_true",
                   help="cancel the jobs, delete the images, and give the shards that are not"
                        " done to the other machines of the campaign (stream)")
    p.add_argument("--connections", type=int, default=stage_cadc.CONNECTIONS,
                   help="connections to the archive at once (stage)")
    # A shard of `sp stream`, which has fetched the files all tiles read.
    p.add_argument("--one-shard", action="store_true", help=argparse.SUPPRESS)
    p.add_argument("-v", "--verbose", action="store_true")
    a = p.parse_args()
    if a.verb == "take":
        sys.exit(cmd_take(a.run_config))
    c = Campaign(a.run_config, {"stream": True, "status": None}.get(a.verb, False))
    if a.verb == "deliver":
        return c.claims.deliver(a.claim, c.root / a.claim.partition("-")[0])
    {"stage": cmd_stage, "stream": cmd_stream, "status": cmd_status}[a.verb](c, a)


if __name__ == "__main__":
    main()
