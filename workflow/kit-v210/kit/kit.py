"""The v2.1.0-edge run kit: setup, stage, submit, report, collect.

Called through kit/v210, which loads clusters/<name>.env into the environment.
Every path comes from that env file (V210_*) and the stack file; nothing here
knows which cluster it is on.
"""
import argparse
import concurrent.futures
import datetime
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import time
import zipfile
from pathlib import Path

import yaml

E = os.environ
REPO = Path(E["V210_REPO"])
KIT = REPO / "kit"
CLUSTER = E["V210_CLUSTER"]
ROOT = Path(E["V210_ROOT"])
INPUTS = ROOT / "inputs"
ASSETS = ROOT / "assets"


def load_stack(stack):
    return yaml.safe_load((REPO / "stacks" / f"{stack}.yaml").read_text())


def code_dir(stack):
    return ROOT / "code" / stack


def run_dir(stack, patch):
    return ROOT / "runs" / stack / patch


def collected_dir(stack, patch):
    return ROOT / "collected" / stack / patch


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def sha256(path, bufsize=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(bufsize):
            h.update(chunk)
    return h.hexdigest()


def git(*args, cwd=None):
    return subprocess.check_output(["git", *args], cwd=cwd, text=True).strip()


def write_json(path, doc):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp")
    tmp.write_text(json.dumps(doc, indent=1) + "\n")
    tmp.replace(path)


def chgrp(path):
    if E.get("V210_GROUP"):
        subprocess.run(["chgrp", "-R", E["V210_GROUP"], str(path)], stderr=subprocess.DEVNULL)


# --------------------------------------------------------------------------- CADC

def curl(url, dest, attempts=5):
    """Fetch one vault file to dest atomically; reuse a non-empty existing file."""
    if dest.is_file() and dest.stat().st_size > 0:
        return dest.stat().st_size, 0.0
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(f".part.{dest.name}.{os.getpid()}.{threading.get_ident()}")
    for attempt in range(1, attempts + 1):
        t0 = time.time()
        res = subprocess.run(
            ["curl", "-fsSL", "--connect-timeout", "30", "--speed-limit", "15000",
             "--speed-time", "90", "-E", E["V210_CADC_CERT"], "-o", str(part), url],
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        if res.returncode == 0 and part.is_file() and part.stat().st_size > 0:
            os.replace(part, dest)
            return dest.stat().st_size, time.time() - t0
        part.unlink(missing_ok=True)
        err = (res.stderr or "").strip().splitlines()[-1:] or ["?"]
        print(f"[retry {attempt}] {dest.name}: {err[0]}", flush=True)
        time.sleep(3 * attempt)
    raise RuntimeError(f"failed to fetch {url}")


def exposure_ids(tile_fits):
    """Exposure ids (7 digits) from the HISTORY cards of a CFIS tile header."""
    ids = set()
    with open(tile_fits, "rb") as f:
        while True:
            block = f.read(2880)
            if len(block) != 2880:
                raise ValueError(f"truncated FITS header: {tile_fits}")
            for i in range(0, 2880, 80):
                card = block[i:i + 80].decode("ascii", errors="ignore")
                if card.startswith("HISTORY"):
                    ids.update(re.findall(r"\b(\d{7})p\b", card[8:]))
                elif card.startswith("END "):
                    return sorted(ids)


TILE_FILES = [(".fits", "tiles"), (".weight.fits.fz", "tiles"),
              (".cat", "catalogues"), (".seg.fits.fz", "catalogues")]
EXP_FILES = [(".fits.fz", "pitcairn"), (".weight.fits.fz", "weights"), (".flag.fits.fz", "flags")]
CFIS = "https://ws-cadc.canfar.net/vault/files/cfis"


def tile_paths(t):
    return [INPUTS / d / f"CFIS.{t}.r{suf}" for suf, d in TILE_FILES]


def exp_paths(e):
    return [INPUTS / "exposures" / f"{e}p{suf}" for suf, _ in EXP_FILES]


def patch_tiles(patch):
    lines = (REPO / "patches" / patch / "tiles.txt").read_text().split()
    return [t for t in lines if not t.startswith("#")]


# --------------------------------------------------------------------------- setup

def cmd_setup(a):
    """Fetch and verify the stack's assets, check out its code, build extra_site."""
    stack = load_stack(a.stack)
    vault = stack["vault"]
    items = [(stack["container"]["path"], ASSETS / stack["container"]["file"], stack["container"]["sha256"])]
    items += [(w["path"], ASSETS / w["file"], w["sha256"]) for w in stack["wheels"]]
    items += [(f"{stack['masks']['dir']}/{n}", ASSETS / "masks" / n, h) for n, h in stack["masks"]["files"].items()]
    verified = {}
    for rel, dest, want in items:
        stamp = dest.with_name(f".{dest.name}.sha256")
        if not (dest.is_file() and stamp.is_file() and stamp.read_text().strip() == want):
            size, dt = curl(f"{vault}/{rel}", dest)
            got = sha256(dest)
            if got != want:
                dest.rename(dest.with_name(dest.name + ".badhash"))
                raise SystemExit(f"{dest.name}: vault copy has sha256 {got}, stack pins {want}; "
                                 f"tell unions/v2-1-0-run/kit-and-fir")
            stamp.write_text(want + "\n")
            if dt:
                print(f"[asset] {dest.name} {size/1e6:.0f} MB in {dt:.0f}s", flush=True)
        verified[str(dest.relative_to(ROOT))] = want

    cdir = code_dir(a.stack)
    observed = {}
    for name, spec in stack["code"].items():
        d = cdir / name
        if not (d / ".git").exists():
            subprocess.run(["git", "clone", "-q", spec["repo"], str(d)], check=True)
        if git("rev-parse", "HEAD", cwd=d) != spec["commit"]:
            subprocess.run(["git", "fetch", "-q", "origin", spec["commit"]], cwd=d)
            subprocess.run(["git", "checkout", "-q", "--detach", spec["commit"]], cwd=d, check=True)
        observed[name] = {"commit": git("rev-parse", "HEAD", cwd=d),
                          "dirty": bool(git("status", "--porcelain", cwd=d))}

    site = cdir / "extra_site"
    if site.exists():
        shutil.rmtree(site)
    site.mkdir(parents=True)
    for w in stack["wheels"]:
        with zipfile.ZipFile(ASSETS / w["file"]) as z:
            z.extractall(site)
    shutil.copytree(cdir / "metacal" / "metacal", site / "metacal")

    write_json(cdir / "STACK.json", {
        "stack": a.stack, "cluster": CLUSTER, "set_up_at": now(),
        "kit_commit": git("rev-parse", "HEAD", cwd=REPO),
        "stack_file_sha256": sha256(REPO / "stacks" / f"{a.stack}.yaml"),
        "code": observed, "assets_sha256": verified, "config": stack["config"]})
    chgrp(cdir)
    print(f"[setup] {a.stack} ready on {CLUSTER}: {len(verified)} assets verified, code in {cdir}")


# --------------------------------------------------------------------------- stage

def cmd_stage(a):
    """Stage a patch's tiles and their exposures from CADC; resumes from what exists."""
    tiles = patch_tiles(a.patch)
    for p in INPUTS.rglob(".part.*"):
        p.unlink(missing_ok=True)
    subprocess.run(["openssl", "x509", "-in", E["V210_CADC_CERT"], "-noout", "-checkend", "21600"], check=True)
    t0 = time.time()
    by_tile, nbytes, lock = {}, [0], threading.Lock()
    submitted = set()
    with concurrent.futures.ThreadPoolExecutor(int(E.get("V210_STAGE_STREAMS", 8))) as ex:
        futs = {}

        def enqueue(url, dest):
            if dest not in submitted:
                submitted.add(dest)
                futs[ex.submit(curl, url, dest)] = dest

        # Shard by shard, in submit's order: a shard's tiles, then (as each
        # image lands) its exposures, and the next shard's tiles only once
        # this shard's tile files are in, so the first shards can submit early.
        groups = list(shards_of(a.patch).values())
        tile_files = [{p for t in g for p in tile_paths(t)} for g in groups]

        def enqueue_group(k):
            for t in groups[k]:
                for (suf, _), dest in zip(TILE_FILES, tile_paths(t)):
                    enqueue(f"{CFIS}/tiles_DR6/CFIS.{t}.r{suf}", dest)

        k = 0
        enqueue_group(0)
        while futs:
            done, _ = concurrent.futures.wait(list(futs), return_when=concurrent.futures.FIRST_COMPLETED)
            for f in done:
                dest = futs.pop(f)
                size, dt = f.result()
                with lock:
                    nbytes[0] += size if dt else 0
                if dest.parent.name == "tiles" and dest.name.endswith(".r.fits"):
                    t = dest.name[len("CFIS."):-len(".r.fits")]
                    by_tile[t] = exposure_ids(dest)
                    for e in by_tile[t]:
                        for (suf, remote), edest in zip(EXP_FILES, exp_paths(e)):
                            enqueue(f"{CFIS}/{remote}/{e}p{suf}", edest)
            while k + 1 < len(groups) and not tile_files[k] & set(futs.values()):
                k += 1
                enqueue_group(k)
            print(f"[stage] {a.patch} shard {k + 1}/{len(groups)}: {len(submitted) - len(futs)}/{len(submitted)} files, "
                  f"{nbytes[0]/1e9:.1f} GB new, {time.time()-t0:.0f}s", flush=True)
    exps = sorted({e for v in by_tile.values() for e in v})
    write_json(REPO / "patches" / a.patch / "exposures.json", {t: by_tile[t] for t in sorted(by_tile)})
    chgrp(INPUTS)
    print(f"[stage] {a.patch} complete: {len(tiles)} tiles, {len(exps)} exposures, "
          f"{nbytes[0]/1e9:.1f} GB fetched in {time.time()-t0:.0f}s")


# --------------------------------------------------------------------------- shards

def shards_of(patch):
    """Contiguous shards: tiles ordered by (Dec index, RA index), V210_SHARD_TILES each."""
    tiles = sorted(patch_tiles(patch), key=lambda t: (int(t.split(".")[1]), int(t.split(".")[0])))
    n = int(E["V210_SHARD_TILES"])
    return {f"shard_{i // n:03d}": tiles[i:i + n] for i in range(0, len(tiles), n)}


def shard_exposures(tiles):
    """Exposures of the shard's tiles, or None if any tile header is not staged."""
    exps = set()
    for t in tiles:
        p = tile_paths(t)[0]
        if not p.is_file():
            return None
        exps.update(exposure_ids(p))
    return sorted(exps)


def inputs_ready(tiles):
    exps = shard_exposures(tiles)
    if exps is None:
        return False
    return all(p.is_file() for t in tiles for p in tile_paths(t)) and \
        all(p.is_file() for e in exps for p in exp_paths(e))


def queued_jobs():
    """{job name: (jobid, state)} for this user's queued and running jobs."""
    out = subprocess.run(["squeue", "--me", "-h", "-o", "%j|%i|%T"], capture_output=True, text=True).stdout
    return {n: (i, s) for n, i, s in (l.split("|") for l in out.split("\n") if l)}


def job_name(stack, patch, shards):
    return f"v210-{stack}-{patch}-{'+'.join(s[len('shard_'):] for s in shards)}"


def cmd_submit(a):
    rdir = run_dir(a.stack, a.patch)
    (rdir / "logs").mkdir(parents=True, exist_ok=True)
    shards = shards_of(a.patch)
    want = [s for s in shards if not a.shards or s in a.shards.split(",")]
    queued = queued_jobs()
    queued_shards = {s for n in queued if n.startswith(f"v210-{a.stack}-{a.patch}-")
                     for s in (f"shard_{x}" for x in n.rsplit("-", 1)[1].split("+"))}
    todo = []
    for s in want:
        sdir = rdir / s
        if (sdir / "COMPLETE.json").exists():
            continue
        if s in queued_shards:
            print(f"[queued] {s}")
            continue
        if not inputs_ready(shards[s]):
            print(f"[not staged] {s}")
            continue
        sdir.mkdir(parents=True, exist_ok=True)
        (sdir / "tiles.txt").write_text("".join(t + "\n" for t in shards[s]))
        todo.append(s)

    k = int(E["V210_SHARDS_PER_JOB"])
    accounts = E["V210_ACCOUNTS"].split(",")
    record = rdir / "SUBMITTED.json"
    log = json.loads(record.read_text()) if record.exists() else []
    for i in range(0, len(todo), k):
        group = todo[i:i + k]
        acct = accounts[len(log) % len(accounts)]
        cmd = ["sbatch", "--parsable", "-A", acct, "-J", job_name(a.stack, a.patch, group),
               "-t", E["V210_WALLTIME"], "-n", "1", "-c", str(int(E["V210_SHARD_CPUS"]) * len(group)),
               "--signal=B:TERM@180", "-o", str(rdir / "logs" / "slurm-%j.out")]
        if E.get("V210_SHARD_MEM_GB"):
            cmd.append(f"--mem={int(E['V210_SHARD_MEM_GB']) * len(group)}G")
        cmd += E.get("V210_SBATCH_EXTRA", "").split()
        cmd += [str(KIT / "run_job.sh"), a.stack, a.patch, *group]
        if a.dry_run:
            print("[dry-run]", " ".join(cmd))
            continue
        jid = subprocess.check_output(cmd, text=True).strip().split(";")[0]
        log.append({"jobid": jid, "shards": group, "account": acct, "submitted_at": now()})
        print(f"[submit] {'+'.join(group)} -> {jid} ({acct})")
    if not a.dry_run:
        write_json(record, log)
    chgrp(rdir)


def cmd_localize(a):
    """Inside a job: copy one shard's tiles and exposures to node-local disk."""
    tiles = Path(a.tiles).read_text().split()
    dest = Path(a.dest)
    exps = shard_exposures(tiles)
    pairs = [(p, dest / p.parent.name / p.name) for t in tiles for p in tile_paths(t)]
    pairs += [(p, dest / "exposures" / p.name) for e in exps for p in exp_paths(e)]
    for _, d in pairs:
        d.parent.mkdir(parents=True, exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(8) as ex:
        list(ex.map(lambda pr: shutil.copy2(*pr), pairs))
    (dest / "exposures.txt").write_text("".join(e + "\n" for e in exps))
    print(f"[localize] {len(tiles)} tiles + {len(exps)} exposures ({len(pairs)} files) -> {dest}", flush=True)


# --------------------------------------------------------------------------- report

def sacct(jobids):
    if not jobids:
        return {}
    out = subprocess.run(["sacct", "-n", "-P", "-j", ",".join(jobids), "-o",
                          "JobID,State,ElapsedRaw,AllocCPUS,TotalCPU,MaxRSS,NodeList"],
                         capture_output=True, text=True).stdout
    rows = {}
    for line in out.split("\n"):
        if not line:
            continue
        jid, state, el, cpus, tcpu, rss, node = line.split("|")
        base, _, step = jid.partition(".")
        r = rows.setdefault(base, {"state": None, "elapsed_s": 0, "cpus": 0, "cpu_s": 0.0, "max_rss_gb": 0.0})
        if not step:
            r.update(state=state.split()[0], elapsed_s=int(el or 0), cpus=int(cpus or 0), node=node)
        if step == "batch":
            r["cpu_s"] = cputime(tcpu)
            r["max_rss_gb"] = rss_gb(rss)
    return rows


def cputime(s):
    days, _, hms = s.rpartition("-")
    parts = [float(x) for x in hms.split(":")]
    while len(parts) < 3:
        parts.insert(0, 0.0)
    return int(days or 0) * 86400 + parts[0] * 3600 + parts[1] * 60 + parts[2]


def rss_gb(s):
    if not s:
        return 0.0
    mult = {"K": 1e-6, "M": 1e-3, "G": 1.0, "T": 1e3}
    return float(s[:-1]) * mult[s[-1]] if s[-1] in mult else float(s) / 1e9


def cmd_report(a):
    rdir = run_dir(a.stack, a.patch)
    shards = shards_of(a.patch)
    log = json.loads((rdir / "SUBMITTED.json").read_text()) if (rdir / "SUBMITTED.json").exists() else []
    acct = sacct([j["jobid"] for j in log])
    last = {}
    for j in log:
        for s in j["shards"]:
            last[s] = j
    per_shard, states = {}, {}
    for s, tiles in shards.items():
        sdir = rdir / s
        j = last.get(s)
        st = json.loads((sdir / "STATUS.json").read_text()) if (sdir / "STATUS.json").exists() else {}
        if (sdir / "COMPLETE.json").exists():
            state = "complete"
        elif j and acct.get(j["jobid"], {}).get("state") in ("PENDING", "RUNNING", "REQUEUED"):
            state = acct[j["jobid"]]["state"].lower()
        elif j:
            state = f"failed ({acct.get(j['jobid'], {}).get('state', '?')}, exit {st.get('exit_code', '?')}, "\
                    f"{st.get('n_final_tiles', 0)}/{len(tiles)} tiles)"
        else:
            state = "not submitted"
        states[state.split()[0]] = states.get(state.split()[0], 0) + 1
        per_shard[s] = {"tiles": tiles, "state": state, "jobid": j and j["jobid"], "wall_s": st.get("seconds")}
    # Cost: every job submitted for this patch, split evenly over the shards it ran.
    jobs = []
    for j in log:
        r = acct.get(j["jobid"], {})
        if r.get("state") in (None, "PENDING"):
            continue
        jobs.append({"jobid": j["jobid"], "shards": j["shards"], "account": j["account"], **r,
                     "core_h": r["elapsed_s"] * r["cpus"] / 3600, "cpu_h": r["cpu_s"] / 3600})
    done = [s for s, v in per_shard.items() if v["state"] == "complete"]
    n_done_tiles = sum(len(shards[s]) for s in done)
    ok_jobs = [j for j in jobs if all(s in done for s in j["shards"])]
    core_h_ok = sum(j["core_h"] for j in ok_jobs)
    doc = {
        "stack": a.stack, "patch": a.patch, "cluster": CLUSTER, "at": now(),
        "shards": len(shards), "tiles": sum(map(len, shards.values())), "states": states,
        "tiles_complete": n_done_tiles,
        "core_h_total": round(sum(j["core_h"] for j in jobs), 1),
        "cpu_h_total": round(sum(j["cpu_h"] for j in jobs), 1),
        "core_h_per_tile_complete": round(core_h_ok / n_done_tiles, 2) if n_done_tiles else None,
        "cpu_h_per_tile_complete": round(sum(j["cpu_h"] for j in ok_jobs) / n_done_tiles, 2) if n_done_tiles else None,
        "peak_rss_gb_max": round(max((j["max_rss_gb"] for j in jobs), default=0), 1),
        "shard_shape": {k: E.get(f"V210_{k.upper()}") for k in
                        ("shard_tiles", "shards_per_job", "shard_cpus", "shard_mem_gb", "walltime")},
        "per_shard": per_shard, "jobs": jobs,
    }
    out = REPO / "results" / a.stack / a.patch / f"cost-{CLUSTER}.json"
    write_json(out, doc)
    for s, v in per_shard.items():
        if v["state"] != "complete" or a.verbose:
            print(f"  {s} {v['state']:<12} job {v['jobid']}  {' '.join(v['tiles'])}")
    print(f"[report] {a.stack}/{a.patch} on {CLUSTER}: {states}; {n_done_tiles}/{doc['tiles']} tiles complete; "
          f"{doc['core_h_total']} core-h spent, {doc['core_h_per_tile_complete']} core-h/tile "
          f"({doc['cpu_h_per_tile_complete']} CPU-h/tile), peak RSS {doc['peak_rss_gb_max']} GB -> {out}")


# --------------------------------------------------------------------------- collect

COLLECT = ["products/tiles/*/*/final_cat-*.hdf5", "products/full_starcat_*.hdf5",
           "single_epoch/*.fits", "psf_headers.json", "STACK.json", "STATUS.json", "tiles.txt"]


def cmd_collect(a):
    """Copy the compact products of complete shards to collected/<stack>/<patch>/ with checksums."""
    rdir, cdir = run_dir(a.stack, a.patch), collected_dir(a.stack, a.patch)
    shards = shards_of(a.patch)
    complete = [s for s in shards if (rdir / s / "COMPLETE.json").exists()]
    sums = cdir / "MANIFEST.sha256"
    old = {}
    if sums.exists():
        for line in sums.read_text().splitlines():
            h, rel = line.split("  ", 1)
            old[rel] = h
    files, lines = [], []
    for s in complete:
        for pat in COLLECT:
            for src in sorted((rdir / s).glob(pat)):
                rel = src.relative_to(rdir)
                dest = cdir / rel
                dest.parent.mkdir(parents=True, exist_ok=True)
                fresh = dest.exists() and dest.stat().st_size == src.stat().st_size \
                    and dest.stat().st_mtime == src.stat().st_mtime
                if not fresh:
                    shutil.copy2(src, dest)
                files.append(rel)
                h = old.get(str(rel)) if fresh else None
                lines.append(f"{h or sha256(dest)}  {rel}")
    sums.write_text("".join(l + "\n" for l in lines))
    missing = [t for s in shards if s not in complete for t in shards[s]]
    write_json(cdir / "manifest.json", {
        "stack": a.stack, "patch": a.patch, "cluster": CLUSTER, "collected_at": now(),
        "stack_record": json.loads((code_dir(a.stack) / "STACK.json").read_text()),
        "shards_complete": complete, "tiles_missing": missing,
        "tiles_complete": sum(len(shards[s]) for s in complete),
        "files": len(files), "bytes": sum((cdir / r).stat().st_size for r in files)})
    chgrp(cdir)
    gb = sum((cdir / r).stat().st_size for r in files) / 1e9
    print(f"[collect] {a.stack}/{a.patch}: {len(complete)}/{len(shards)} shards, {len(files)} files, "
          f"{gb:.1f} GB -> {cdir}" + (f"; {len(missing)} tiles not complete" if missing else ""))


# --------------------------------------------------------------------------- main

def main():
    p = argparse.ArgumentParser(prog="kit/v210 <cluster>")
    p.add_argument("--stack", default=E.get("V210_STACK", "stack-1"))
    sub = p.add_subparsers(dest="verb", required=True)
    sub.add_parser("setup")
    for verb in ("stage", "report", "collect"):
        q = sub.add_parser(verb)
        q.add_argument("patch")
        if verb == "report":
            q.add_argument("-v", "--verbose", action="store_true")
    q = sub.add_parser("submit")
    q.add_argument("patch")
    q.add_argument("--shards", default="", help="comma-separated shard names (default: all)")
    q.add_argument("--dry-run", action="store_true")
    q = sub.add_parser("localize")
    q.add_argument("tiles")
    q.add_argument("dest")
    a = p.parse_args()
    {"setup": cmd_setup, "stage": cmd_stage, "submit": cmd_submit, "report": cmd_report,
     "collect": cmd_collect, "localize": cmd_localize}[a.verb](a)


if __name__ == "__main__":
    main()
