#!/usr/bin/env python3
"""Run one campaign inside the Slurm allocation it is called from.

`sp run -c <run config>` lands here. Everything Snakemake
reads and writes lives on the node's local disk (`$SLURM_TMPDIR`), the
campaign runs under Snakemake's local executor with the allocation's cores
and memory, and the compact products are published once, at the end, to the
run config's `outputs.products_dir`:

    <products_dir>/
      products/           the campaign's products, minus the per-exposure
                          trees (exp/)
      psf_headers.json    the PSFEx header summary per exposure-CCD
      psf_gate.json       the multi-epoch PSF gate's thresholds (from the tile
                          config that ran) and every CCD it declines, with why
      logs/sp.log         the run's own log
      logs/sp-JOB.log     the same, of each attempt that left a tile without its
                          catalogue
      logs/compress.log   with `inputs.compressed`, of the images compressed
      STATUS.json         exit code, seconds, cores, memory, node, job, the peak of
                          its node-local disk (GB, tile stores elsewhere left out),
                          the code snapshot and the image
      COMPLETE.json       STATUS.json again, written last and only when every
                          tile has a final catalogue
      MANIFEST.sha256     every published file

Why node-local: many jobs reading one SIF through squashfuse livelock, so the image is
unpacked onto the node, and the intermediate files, 100 times the products, stay
off the shared disk.

The code runs from a copy made when the job starts, so that editing the checkout
does not reach it. Snakemake is called twice (workflow/Snakefile says why), the
second time with any further arguments of `sp run`, such as `--until tile_photometry`.
With `clean: false` the work stays on the node's disk, to look at.

A run starts clean, and nothing resumes inside it: a failed one starts again. A TERM
(Slurm sends one before the walltime when the job asks with --signal) stops
Snakemake and publishes what exists, with `partial: true` and exit code 143. The
published files of an earlier attempt are removed when a new one starts, all but
its log, logs/sp-JOB.log.

Cores and memory come from the allocation: the cpuset, and the tightest
cgroup memory limit above this process. The machine entry's
`shards.tmp_reserve_gb` is held back from the memory budget where `$SLURM_TMPDIR` is a
RAM disk.

Where the PSF fit or Tractor may use a GPU and the job has some, one JAX server
per GPU starts before Snakemake and stops before publishing (gpu_servers.py), and
one for ngmix under ``ngmix_backend: jax``.
"""

import contextlib
import hashlib
import json
import os
import re
import shlex
import shutil
import signal
import socket
import subprocess
import sys
import tarfile
import time
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import container  # noqa: E402
import gpu_servers  # noqa: E402
import build_index  # noqa: E402
import prep_store  # noqa: E402
import run_config  # noqa: E402
import run_report  # noqa: E402
import stage_cadc  # noqa: E402
import tile_universe  # noqa: E402

def fits_psf(cfg):
    """Whether the run fits its PSF to stars, rather than reading a simulation's."""
    return cfg["psf_model"] == "fitted"


def uses_jax_server(cfg):
    """Whether a stage sends its work to the JAX server where the job has a GPU: the PSF
    fit, and Tractor with the photo-z."""
    return fits_psf(cfg) or bool(cfg["photometry"].get("bands"))


def compress_images(cfg, tiles, env, log):
    """Start writing compressed copies of the tiles' images to `inputs.compressed`,
    on cores the campaign leaves idle. None if there is nothing to copy.

    `tiles` may be `{tile: bands_or_None}` or a sequence of tile IDs. An image
    that is a link is elsewhere on disk, and not copied. Losing a copy costs a
    later run a download, less than the campaign costs, so it does not fail the
    campaign: STATUS.json says whether all came (`compressed`).
    """
    inputs = cfg["inputs"]
    folder = inputs.get("compressed")
    if not folder:
        return None
    phot_on = bool(cfg["photometry"].get("bands"))
    items = (tiles.items() if isinstance(tiles, dict)
             else ((t, None) for t in tiles))
    images = [
        p for t, tb in items for p in stage_cadc.tile_files(
            t, inputs,
            run_config.fetched_bands(cfg, tb) if (phot_on and tb is not None)
            else run_config.fetched_bands(cfg),
        )
    ]
    images += [p for e in stage_cadc.tile_exposures(tiles, inputs)
               for p in stage_cadc.exp_paths(e, inputs)]
    images = [str(p) for p in images if not p.is_symlink()]
    if not images:
        return None
    binds = ",".join(map(str, (HERE, folder, inputs["tiles"], inputs["exposures"])))
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "w") as out:
        return subprocess.Popen(
            ["nice", "-n", "19", "apptainer", "exec", *container.apptainer_args(cfg), "--bind", binds,
             cfg["container"], "python", str(HERE / "compress_images.py"), folder, *images],
            env=env, stdout=out, stderr=subprocess.STDOUT)


def choose_bands(cfg, tiles):
    """Resolve `photometry.bands` choices (`z/z2`) for tiles without per-tile bands.

    When `tiles` is `{tile: bands_or_None}` and every tile names its own bands
    in `tiles.txt`, each tile's bands are validated and `cfg` is returned as is
    so mixed-band blocks keep every tile's bands. Bare tiles fall back to the
    first choice in `band_choices(cfg)` whose images they all have on disk.
    """
    if isinstance(tiles, dict):
        if cfg["photometry"].get("bands"):
            for tile, spec in tiles.items():
                if spec is not None:
                    run_config.parse_bands(spec)
        bare = [t for t, spec in tiles.items() if spec is None]
        if not bare:
            return cfg
        tiles = bare
    choices = run_config.band_choices(cfg)
    if len(choices) == 1:
        return cfg
    for bands in choices:
        one = run_config.with_bands(cfg, bands)
        if all(path.is_file() for t in tiles for path in stage_cadc.tile_files(
                t, cfg["inputs"], run_config.fetched_bands(one))):
            return one
    sys.exit(f"sp: photometry.bands: {cfg['photometry']['bands']}, but in none of these bands "
             f"does {cfg['inputs']['tiles']} have the images of every tile")


# Snakemake's packing budget, as a fraction of the allocation's memory.
MEM_FRACTION = 0.88
PSF_HEADER_KEYS = ("POLDEG1", "ACCEPTED", "CHI2", "PSF_FWHM", "PSFREG_P",
                   "JPSF_CNG", "JPSF_FLG", "JPSF_BFT", "JPSF_SG1", "JPSF_ST",
                   "JPSF_LA", "JPSF_CM", "JPSF_NCV", "JPSF_SCT",
                   "JPSF_TZ2", "JPSF_DU1", "JPSF_DU2",
                   "JPSF_TPS", "JPSF_RBL", "JPSF_RVD",
                   "JPSF_G1", "JPSF_G2",
                   "JPSF_NTR", "JPSF_NGL", "JPSF_2P",
                   "RSV_N", "RSV_DG", "RSV_DT", "RSV_OK")
PUBLISHED = ("products", "psf_headers.json", "psf_gate.json", "logs/sp.log",
             "STATUS.json", "COMPLETE.json", "MANIFEST.sha256")

def allocation_mem_mb():
    """The tightest cgroup memory limit above this process, in MB."""
    limits = []
    try:
        rel = next(l.split(":", 2)[2].strip() for l in open("/proc/self/cgroup")
                   if l.startswith("0::"))
        p = Path("/sys/fs/cgroup" + rel)
        while p != p.parent:
            f = p / "memory.max"
            if f.exists() and f.read_text().strip() not in ("", "max"):
                limits.append(int(f.read_text()) // 2**20)
            p = p.parent
    except (OSError, StopIteration, ValueError):
        pass
    if os.environ.get("SLURM_MEM_PER_NODE"):
        limits.append(int(os.environ["SLURM_MEM_PER_NODE"]))
    if not limits:
        sys.exit("sp: could not read this allocation's memory limit")
    return min(limits)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1 << 22):
            h.update(chunk)
    return h.hexdigest()


def fits_cards(f):
    """One FITS header from a file object, as {keyword: value}."""
    cards = {}
    while True:
        block = f.read(2880)
        if len(block) != 2880:
            raise ValueError("truncated FITS header")
        for i in range(0, 2880, 80):
            card = block[i:i + 80].decode("ascii", errors="replace")
            key = card[:8].strip()
            if key == "END":
                return cards
            if card[8:10] != "= ":
                continue
            raw = card[10:].strip()
            if raw.startswith("'"):
                end = raw.find("'", 1)
                while end != -1 and raw[end + 1:end + 2] == "'":
                    end = raw.find("'", end + 2)
                cards[key] = raw[1:end].replace("''", "'").rstrip()
                continue
            raw = raw.split("/", 1)[0].strip()
            if raw in ("T", "F"):
                cards[key] = raw == "T"
                continue
            try:
                cards[key] = int(raw)
            except ValueError:
                try:
                    cards[key] = float(raw.replace("D", "E"))
                except ValueError:
                    cards[key] = raw


def psf_headers(products):
    """PSFEx header summary per exposure-CCD, from the persisted PSF tars."""
    meta = {}
    for tar in sorted(products.glob("exp/*/*/psf/*.tar")):
        with tarfile.open(tar) as t:
            for m in t.getmembers():
                if not m.name.endswith(".psf"):
                    continue
                parts = Path(m.name).stem.split("-")
                key = f"{parts[-2]}-{parts[-1]}"
                if key in meta:
                    continue
                f = t.extractfile(m)
                fits_cards(f)                        # primary HDU, no data
                hdr = fits_cards(f)
                meta[key] = {k: hdr[k] for k in PSF_HEADER_KEYS if k in hdr}
    return dict(sorted(meta.items()))


def psf_gate(headers, tile_ini):
    """The CCDs psfex_interp's multi-epoch gate declines, and its thresholds.

    A CCD is declined for too few accepted stars, a high chi2, or a failed
    reserve-star verdict (get_psf with reserve_verdict=True).
    """
    ini = tile_ini.read_text()
    star = float(re.search(r"^STAR_THRESH\s*=\s*(\S+)", ini, re.M).group(1))
    chi2 = float(re.search(r"^CHI2_THRESH\s*=\s*(\S+)", ini, re.M).group(1))

    def verdict(h):
        if h.get("ACCEPTED", 0) < star:
            return "not_enough_stars"
        if h.get("CHI2", 0) > chi2:
            return "bad_chi2"
        if h.get("RSV_OK", True) is False:
            return "bad_reserve"
        return "ok"

    gates = {k: verdict(h) for k, h in headers.items()}
    return {"thresholds": {"STAR_THRESH": star, "CHI2_THRESH": chi2},
            "declined": {k: v for k, v in gates.items() if v != "ok"},
            "n_ccds": len(gates)}


def copy_tree(src, dest, exclude=()):
    for p in sorted(src.rglob("*")):
        rel = p.relative_to(src)
        if rel.parts[0] in exclude or not p.is_file():
            continue
        (dest / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, dest / rel)


def write_whole(path, text):
    """Write a file that others see complete or not at all."""
    part = path.with_name(f".part.{path.name}")
    part.write_text(text)
    os.replace(part, path)


def publish(local, dest, status, with_exp=False):
    """Copy the compact products to dest, then STATUS, COMPLETE, the manifest.
    `with_exp` copies the per-exposure trees too."""
    products = local / "products"
    if products.is_dir():
        copy_tree(
            products,
            dest / "products",
            exclude=() if with_exp else ("exp",),
        )
        headers = psf_headers(products)
        if headers:
            (dest / "psf_headers.json").write_text(json.dumps(headers, indent=1) + "\n")
            ini = REPO / "workflow" / "config" / "cfis" / "config_tile_PiViVi_fitted.ini"
            (dest / "psf_gate.json").write_text(
                json.dumps(psf_gate(headers, ini), indent=1) + "\n")
    (dest / "logs").mkdir(parents=True, exist_ok=True)
    if (local / "sp.log").exists():
        shutil.copy2(local / "sp.log", dest / "logs" / "sp.log")
    status["n_final_tiles"] = len(list(dest.glob("products/tiles/*/*/final_cat-*.hdf5")))
    verdict = json.dumps(status, indent=1) + "\n"
    write_whole(dest / "STATUS.json", verdict)
    complete = (status["exit_code"] == 0 and not status["partial"]
                and status["n_final_tiles"] == status["n_tiles"])
    files = sorted(p for name in PUBLISHED[:-2] for p in
                   ([dest / name] if (dest / name).is_file() else (dest / name).rglob("*"))
                   if p.is_file())
    (dest / "MANIFEST.sha256").write_text(
        "".join(f"{sha256(p)}  {p.relative_to(dest)}\n" for p in files))
    if complete:
        write_whole(dest / "COMPLETE.json", verdict)
    else:  # the next attempt removes sp.log
        shutil.copy2(local / "sp.log", dest / "logs" / f"sp-{status['job']}.log")
    return complete


def copy_code(local):
    """The code this run uses, on the node, with the commit it is of."""
    code = local / "code"
    for d in ("workflow", "src"):
        shutil.copytree(REPO / d, code / d, ignore=shutil.ignore_patterns("__pycache__"))

    def git(*args):
        p = subprocess.run(["git", "--no-optional-locks", "-C", REPO, *args],
                           capture_output=True, text=True)
        return p.stdout.strip() if p.returncode == 0 else None

    changed = git("status", "--porcelain")
    (code / "snapshot.json").write_text(json.dumps({
        "source": str(REPO), "taken_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "head": git("rev-parse", "HEAD"), "branch": git("rev-parse", "--abbrev-ref", "HEAD"),
        "dirty": bool(changed), "dirty_files": changed.splitlines() if changed else [],
    }, indent=2) + "\n")
    return code


def disk_gb(root):
    """Disk taken by a tree that changes meanwhile, space its files hold beyond
    their ends included."""
    used = 0
    for folder, _, files in os.walk(root):
        for name in files:
            with contextlib.suppress(FileNotFoundError):
                used += os.lstat(f"{folder}/{name}").st_blocks * 512
    return round(used / 1e9, 1)


def run_snakemake(local, env, cmd, status):
    """One call of Snakemake, which a TERM or INT to this process stops."""
    with open(local / "sp.log", "a") as log:
        proc = subprocess.Popen(cmd, env=env, stdout=log, stderr=subprocess.STDOUT,
                                start_new_session=True)

    def stop(signum, _frame):
        print(f"sp: caught signal {signum}; stopping the campaign and publishing "
              "what exists", flush=True)
        status["partial"] = True
        with contextlib.suppress(ProcessLookupError):  # it may have ended
            os.killpg(proc.pid, signal.SIGTERM)

    signal.signal(signal.SIGTERM, stop)
    signal.signal(signal.SIGINT, stop)
    stopped_at, looked = None, 0
    while (rc := proc.poll()) is None:
        if time.time() - looked > 60:
            looked = time.time()
            status["peak_disk_gb"] = max(status.get("peak_disk_gb", 0), disk_gb(local))
        if status["partial"]:
            stopped_at = stopped_at or time.time()
            if time.time() - stopped_at > 60:
                with contextlib.suppress(ProcessLookupError):
                    os.killpg(proc.pid, signal.SIGKILL)
        time.sleep(2)
    return 143 if status["partial"] else rc


def decline_full_node(need_gb):
    """Requeue this job on another node if this one's local disk is too full.

    For a cluster whose Slurm counts cores only (Candide), where jobs that
    each fill much of a node's disk can land on one node and kill each other.
    The node joins the job's excluded nodes, so the job restarts elsewhere.
    Slurm changes that list for a pending job only, which this one is once
    requeued: hence the order, with the TERM of the requeue ignored meanwhile.
    """
    Path(os.environ["SLURM_TMPDIR"]).mkdir(parents=True, exist_ok=True)
    free_gb = shutil.disk_usage(os.environ["SLURM_TMPDIR"]).free / 1e9
    if free_gb >= need_gb:
        return
    job, node = os.environ["SLURM_JOB_ID"], os.environ["SLURMD_NODENAME"]
    print(f"sp: {node} has {free_gb:.0f} GB free in {os.environ['SLURM_TMPDIR']}, under "
          f"the {need_gb:.0f} GB of shards.min_free_gb: requeueing job {job} without it",
          flush=True)
    info = subprocess.check_output(["scontrol", "show", "job", job], text=True)
    excluded = re.search(r"ExcNodeList=(\S+)", info).group(1)
    signal.signal(signal.SIGTERM, signal.SIG_IGN)
    subprocess.run(["scontrol", "requeue", job], check=True)
    subprocess.run(["scontrol", "update", f"JobId={job}", "ExcNodeList="
                    + (node if excluded == "(null)" else f"{excluded},{node}")],
                   check=True)
    sys.exit(1)


def _parse_allocation_args(argv):
    """Extract optional two-phase flags before forwarding remaining args to Snakemake."""
    phase = "all"
    store = None
    shard = None
    extra = []
    i = 0
    while i < len(argv):
        tok = argv[i]
        if tok == "--phase" and i + 1 < len(argv):
            phase = argv[i + 1]
            i += 2
        elif tok == "--prep-store" and i + 1 < len(argv):
            store = Path(argv[i + 1])
            i += 2
        elif tok == "--shard" and i + 1 < len(argv):
            shard = argv[i + 1]
            i += 2
        else:
            extra.append(tok)
            i += 1
    if phase not in ("all", "prep", "tile"):
        sys.exit(f"sp: invalid --phase {phase!r}; expected all, prep, or tile")
    return phase, store, shard, extra


def main():
    run_cfg = Path(sys.argv[1]).resolve()
    phase, prep_store_path, shard_name, extra = _parse_allocation_args(sys.argv[2:])
    if not (os.environ.get("SLURM_JOB_ID") and os.environ.get("SLURM_TMPDIR")):
        sys.exit("sp: `sp run` runs everything on this machine; call it inside a "
                 "Slurm allocation (an sbatch script, or salloc), never on a login node")
    raw = run_config.read(run_cfg)
    cfg = run_config.load(REPO / "workflow" / "config.yaml", raw)
    machine = cfg["machine"]
    shards = cfg["shards"]
    dest = Path(cfg["outputs"]["products_dir"])
    shard_name = shard_name or dest.name
    tile_bands = tile_universe.read_tile_bands(cfg["tile_list"])
    tiles = list(tile_bands)
    cfg = choose_bands(cfg, tile_bands)
    image = container.image(cfg)

    os.makedirs(os.environ["SLURM_TMPDIR"], exist_ok=True)
    cores = len(os.sched_getaffinity(0))
    mem_mb = int(allocation_mem_mb() * MEM_FRACTION) \
        - int(shards.get("tmp_reserve_gb", 0)) * 1024

    local = Path(os.environ["SLURM_TMPDIR"]) / f"sp-{cfg['run']}-{phase}"
    shutil.rmtree(local, ignore_errors=True)
    local.mkdir(parents=True)
    for d in ("tmp", "cache", "state"):
        (local / d).mkdir()
    if phase != "prep":
        for name in PUBLISHED:
            p = dest / name
            shutil.rmtree(p) if p.is_dir() else p.unlink(missing_ok=True)
    dest.mkdir(parents=True, exist_ok=True)
    if folder := cfg["inputs"].get("compressed"):
        Path(folder).mkdir(parents=True, exist_ok=True)  # containers bind it

    # The run config, with every path it writes moved onto the node.
    work, index = local / "work", local / "products" / "index" / "run_index.sqlite"
    raw = {k: cfg[k] for k in raw if k in cfg}
    raw["photometry"] = cfg["photometry"]
    raw["outputs"] = {"run_dir": str(work), "products_dir": str(local / "products")}
    code = copy_code(local)

    env = dict(os.environ,
               TMPDIR=str(local / "tmp"), APPTAINER_TMPDIR=str(local / "tmp"),
               APPTAINERENV_TMPDIR=str(local / "tmp"),
               APPTAINER_CACHEDIR=str(local / "cache"),
               XDG_CACHE_HOME=str(local / "cache"),
               APPTAINERENV_XDG_CACHE_HOME=str(local / "cache"),
               SP_RUN_CONFIG=str(local / "run.yaml"))
    # Reuse a job-level unpacked sandbox if cmd_take prepared one; else unpack locally.
    job_image = os.environ.get("SP_JOB_IMAGE", "").strip()
    if job_image and Path(job_image).is_dir():
        raw["container"] = cfg["container"] = job_image
    else:
        raw["container"] = cfg["container"] = image
        if not Path(image).is_dir():
            raw["container"] = cfg["container"] = str(local / "image")
            subprocess.run(["apptainer", "build", "--sandbox", cfg["container"], image],
                           env=env, check=True, stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL)
    (local / "run.yaml").write_text(yaml.safe_dump(raw, sort_keys=False))
    compressing = (
        compress_images(cfg, tile_bands, env, dest / "logs" / "compress.log")
        if phase != "tile" else None
    )

    # Start per-shard GPU servers only when running tile stages and cmd_take did
    # not already start persistent job-level servers.
    own_servers = []
    if phase != "prep" and gpu_servers.gpus():
        if not os.environ.get("SP_JAX_SERVER") and uses_jax_server(cfg):
            psf_procs, psf_socks = gpu_servers.start(cfg, dest / "logs")
            own_servers += psf_procs
            env.update(SP_JAX_SERVER=psf_socks, APPTAINERENV_SP_JAX_SERVER=psf_socks)
        if not os.environ.get("SP_NGMIX_SERVER") and cfg.get("ngmix_backend") == "jax":
            ngmix_procs, socks = gpu_servers.start_ngmix(cfg, dest / "logs")
            own_servers += ngmix_procs
            env.update(SP_NGMIX_SERVER=socks, APPTAINERENV_SP_NGMIX_SERVER=socks)

    status = {"run": cfg["run"], "phase": phase, "exit_code": None, "partial": False,
              "n_tiles": len(tiles), "cores": cores, "mem_mb": mem_mb,
              **{k: json.loads((code / "snapshot.json").read_text())[k] for k in ("head", "dirty")},
              "node": socket.gethostname().split(".")[0],
              "job": os.environ["SLURM_JOB_ID"], "machine": machine,
              "image": image, "image_revision": container.image_revision(image)}
    binds = [str(local), *filter(
        lambda d: d and os.path.isdir(d),
        (cfg["inputs"]["tiles"], cfg["inputs"]["exposures"], cfg["inputs"].get("flats")),
    )]
    args = container.apptainer_args(cfg, code / "src") + [a for d in binds for a in ("--bind", d)]
    snakemake = ["snakemake", "--snakefile", str(code / "workflow" / "Snakefile"),
                 "--directory", str(local / "state"), "--cores", str(cores),
                 "--profile", "none",   # not the user's own, SNAKEMAKE_PROFILE
                 "--resources", f"mem_mb={mem_mb}", "--retries", "2", "--keep-going",
                 "--rerun-triggers", "mtime", "--show-failed-logs", "--printshellcmds",
                 "--software-deployment-method", "apptainer",
                 "--apptainer-args", shlex.join(args)]
    print(f"sp: in allocation {status['job']} on {status['node']} (phase={phase}): "
          f"{cores} cores, {mem_mb} MB, {len(tiles)} tiles, node-local root {local}",
          flush=True)
    start = time.time()
    io_workers = min(8, max(1, cores))

    if phase == "prep":
        rc = run_snakemake(local, env, [*snakemake, "prepare_all_tiles"], status)
        if rc == 0:
            build_index.build(tiles, work, index)
            exps = build_index.campaign_exposures(index)
            if prep_store_path:
                restored = prep_store.restore_exposures(
                    prep_store_path, local, exps, full=False, max_workers=io_workers
                )
                if restored:
                    print(f"sp: reused {len(restored)}/{len(exps)} prepared exposures "
                          f"from {prep_store_path}", flush=True)
            rc = run_snakemake(local, env, [*snakemake, "prep_exposures", *extra], status)
            if rc == 0 and prep_store_path:
                saved = prep_store.save_exposures(
                    prep_store_path, local, exps, max_workers=io_workers
                )
                prep_store.save_shard_meta(prep_store_path, local, shard_name)
                print(f"sp: archived {saved} new exposure(s) ({len(exps)} total) -> "
                      f"{prep_store_path}", flush=True)
        if compressing:
            signal.signal(signal.SIGTERM, lambda *_: compressing.terminate())
            if rc:
                compressing.terminate()
            compressing.wait()
        signal.signal(signal.SIGTERM, signal.SIG_IGN)
        (dest / "logs").mkdir(parents=True, exist_ok=True)
        if (local / "sp.log").exists():
            shutil.copy2(local / "sp.log", dest / "logs" / "sp-prep.log")
        elapsed = round(time.time() - start)
        if cfg["clean"]:
            shutil.rmtree(local, ignore_errors=True)
        print(f"sp: {cfg['run']} prep exit {rc} in {elapsed} s -> {prep_store_path}",
              flush=True)
        sys.exit(rc)

    if phase == "tile" and prep_store_path and prep_store.restore_shard_meta(
        prep_store_path, local, shard_name
    ) and index.is_file():
        t_stage = time.time()
        exps = build_index.campaign_exposures(index)
        restored = prep_store.restore_exposures(
            prep_store_path, local, exps, full=True, max_workers=io_workers
        )
        # Keep merged exposure products newer than per-exposure manifests.
        ts = time.time()
        for p in (local / "products").glob("*"):
            if p.is_file():
                os.utime(p, (ts, ts))
        print(f"sp: staged {len(restored)}/{len(exps)} prepared exposures in "
              f"{time.time() - t_stage:.1f} s", flush=True)
        rc = 0
    else:
        rc = run_snakemake(local, env, [*snakemake, "prepare_all_tiles"], status)
        if rc == 0:
            build_index.build(tiles, work, index)
            if prep_store_path:
                exps = build_index.campaign_exposures(index)
                restored = prep_store.restore_exposures(
                    prep_store_path, local, exps, full=True, max_workers=io_workers
                )
                if restored:
                    print(f"sp: reused {len(restored)}/{len(exps)} prepared exposures "
                          f"from {prep_store_path}", flush=True)

    if rc == 0:
        rc = run_snakemake(local, env, [*snakemake, "all", *extra], status)
        with open(local / "sp.log", "a") as log, contextlib.redirect_stdout(log):
            run_report.report(cfg, work, index)
    if compressing:  # the images may be deleted once the shard is complete
        # Near the walltime the catalogues matter more.
        signal.signal(signal.SIGTERM, lambda *_: compressing.terminate())
        if rc:
            compressing.terminate()
        status["compressed"] = compressing.wait() == 0
    signal.signal(signal.SIGTERM, signal.SIG_IGN)
    status.update(exit_code=rc, seconds=round(time.time() - start))
    gpu_servers.stop(own_servers)
    complete = publish(local, dest, status, with_exp=bool(shards.get("publish_exp")))
    if cfg["clean"]:
        shutil.rmtree(local, ignore_errors=True)
    print(f"sp: {cfg['run']} exit {rc} in {status['seconds']} s; "
          f"{status['n_final_tiles']}/{len(tiles)} final catalogues; "
          f"{'complete' if complete else 'incomplete'} -> {dest}", flush=True)
    sys.exit(rc or int(not complete))


if __name__ == "__main__":
    main()
