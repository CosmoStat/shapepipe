#!/usr/bin/env python3
"""Run a campaign as shards, one Slurm job each: `sp submit` and `sp status`.

A shard is `shards.tiles` tiles contiguous on the sky (tile ids ordered by
Dec index, then RA index), run end to end by `sp run --in-allocation` in one
allocation (workflow/scripts/allocation.py). The exposure chain is per
exposure, so a tile's catalogue does not depend on its shard; exposures
shared by two shards are processed in both, so larger shards waste less.

    sp submit -c <run config> [--shards 0,3] [--dry-run]
    sp status -c <run config> [-v]

The run config is the campaign's: its `tile_list`, and `outputs.products_dir`
as the root under which each shard publishes:

    <products_dir>/
      shard_NNN/tiles.txt, run.yaml       written by submit
      shard_NNN/products/, single_epoch/, psf_headers.json, STATUS.json,
               COMPLETE.json, ...          published by the shard's job
      jobs/<job name>.sh, logs/slurm-<id>.out, SUBMITTED.json, status.json

`submit` submits every shard that is not complete, not queued and, for
`retrieve: symlink`, fully staged (`sp stage`); rerun it to pick up the rest.
A failed shard is resubmitted whole. The Gaia stars that a run gets itself, and
that `inputs.gaia` lacks for its shards' tiles and exposures, are fetched first,
since a compute node may not reach the archive. The shard shape and the Slurm accounts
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
import datetime
import json
import os
import shlex
import subprocess
import sys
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


def split(tiles, n):
    """{shard_NNN: tiles}: contiguous blocks of n, ordered by (Dec, RA) index."""
    tiles = sorted(tiles, key=lambda t: (int(t.split(".")[1]), int(t.split(".")[0])))
    return {f"shard_{i // n:03d}": tiles[i:i + n] for i in range(0, len(tiles), n)}


class Campaign:
    def __init__(self, run_cfg):
        self.run_cfg = resolved(run_cfg)
        self.raw = yaml.safe_load(self.run_cfg.read_text()) or {}
        self.cfg = run_config.load(REPO / "workflow" / "config.yaml", str(self.run_cfg))
        self.machine = self.cfg.get("machine") or os.environ.get("SP_PROFILE", "nibi")
        machine = self.cfg.get("machines", {}).get(self.machine) or {}
        self.gpu = machine.get("gpu") or {}
        run = self.cfg.get("shards") or {}
        self.spec = run_config.merge(machine.get("shards") or {}, run)
        if self.cfg.get("ngmix_backend") == "jax" and not self.spec.get("ngmix_job"):
            self.spec = run_config.merge(machine.get("shards") or {}, self.gpu_spec(run))
        self.run = self.cfg["run"]
        self.root = Path(self.cfg["outputs"]["products_dir"])
        self.shards = split(stage_cadc.tile_ids(self.cfg["tile_list"]),
                            int(self.spec["tiles"]))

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
        (d / "tiles.txt").write_text("".join(t + "\n" for t in self.shards[shard]))
        cfg = {k: self.cfg[k] for k in self.raw}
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


def cmd_submit(c, a):
    log = c.submitted()
    want = [s for s in c.shards
            if not a.shards or int(s[len("shard_"):]) in {int(x) for x in a.shards.split(",")}]
    queued = c.queued()
    # Image simulations are read where they are; `sp stage` names only survey files.
    symlink = (c.cfg.get("retrieve") == "symlink"
               and c.cfg.get("input_type") != "image_sims")
    include_catalogues = (
        c.cfg["tile_detection"] == "unions_catalogue"
    )
    ngmix_job = c.spec.get("ngmix_job")
    todo = {"": [], "prep": [], "finish": []}
    for s in want:
        if (c.root / s / "COMPLETE.json").exists():
            continue
        if s in queued:
            print(f"[queued] {s} ({queued[s][0]} {queued[s][1]})")
            continue
        if ngmix_job and c.kept(s):
            todo["finish"].append(s)
            continue
        if symlink and not stage_cadc.staged(
            c.shards[s], c.cfg["inputs"], run_config.fetched_bands(c.cfg),
            include_catalogues=include_catalogues,
        ):
            print(f"[not staged] {s}")
            continue
        todo["prep" if ngmix_job else ""].append(s)
    if any(todo.values()) and not a.dry_run and (missing := stage_cadc.missing_inputs(c.cfg)):
        sys.exit("sp submit: nothing submitted.\n  " + "\n  ".join(missing))
    if c.cfg["inputs"].get("gaia") and not a.dry_run:
        tiles = [t for s in todo[""] + todo["prep"] for t in c.shards[s]]
        fields = tiles if run_config.fetches_gaia(c.cfg) else []
        if symlink and run_config.fetches_exposure_gaia(c.cfg):
            fields = fields + stage_cadc.tile_exposures(tiles, c.cfg["inputs"])
        stage_cadc.fetch_gaia_stars(fields, c.cfg["inputs"])

    (c.root / "logs").mkdir(parents=True, exist_ok=True)
    (c.root / "jobs").mkdir(parents=True, exist_ok=True)
    for split, shards in todo.items():
        if not shards:
            continue
        spec = run_config.merge(c.spec, c.gpu_spec(ngmix_job)) if split == "finish" else c.spec
        submit(c, a, log, shards, spec, split)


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
        env = {k: v for k, v in os.environ.items() if k != "SLURM_TMPDIR"}
        jobid = subprocess.check_output(
            cmd + [str(script)], text=True, env=env
        ).strip().split(";")[0]
        log.append({"jobid": jobid, "shards": group, "account": account,
                    "split": split or None, "submitted_at": now()})
        write_json(c.root / "SUBMITTED.json", log)
        print(f"[submit{' ' + split if split else ''}] {'+'.join(group)} -> {jobid} ({account})")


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
        st = json.loads((d / "STATUS.json").read_text()) if (d / "STATUS.json").exists() else {}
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
    p.add_argument("verb", choices=["submit", "status"])
    p.add_argument("run_config")
    p.add_argument("--shards", default="", help="shard numbers, comma-separated (submit)")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("-v", "--verbose", action="store_true")
    a = p.parse_args()
    c = Campaign(a.run_config)
    {"submit": cmd_submit, "status": cmd_status}[a.verb](c, a)


if __name__ == "__main__":
    main()
