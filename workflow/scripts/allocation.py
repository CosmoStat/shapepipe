#!/usr/bin/env python3
"""Run one campaign inside the Slurm allocation it is called from.

`sp run --in-allocation -c <run config>` lands here. Everything Snakemake
reads and writes lives on the node's local disk (`$SLURM_TMPDIR`), the
campaign runs under Snakemake's local executor with the allocation's cores
and memory, and the compact products are published once, at the end, to the
run config's `outputs.products_dir`:

    <products_dir>/
      products/           the campaign's products, minus the per-exposure
                          trees (exp/) and the single-epoch refits
      single_epoch/       ngmix's single-epoch refit tables, one per chunk
      psf_headers.json    the PSFEx header summary per exposure-CCD
      psf_gate.json       the multi-epoch PSF gate's thresholds (from the tile
                          config that ran) and every CCD it declines, with why
      logs/sp.log         the run's own log
      logs/compress.log   with `inputs.compressed`, of the images compressed
      STATUS.json         exit code, seconds, cores, memory, node, job, the peak of
                          its node-local disk (GB, tile stores elsewhere left out),
                          the code snapshot, the image and the ngmix engine
      COMPLETE.json       STATUS.json again, written last and only when every
                          tile has a final catalogue
      MANIFEST.sha256     every published file
      work_keep.tar       the node-local root minus the image, the Snakemake
                          state and, unless ngmix detects on each image and
                          so reads the exposures, their split images:
                          everything tile_ngmix and its successors read. Written when
                          `shards.keep_work` is set, and by the prep half of
                          a split shard (below). With `shards.keep_dir` the
                          tar is written to <keep_dir>/<shard>.tar and
                          work_keep.tar is a symlink to it, so kept work can
                          live on a filesystem other than the products'

Why node-local: Lustre stores whole-second mtimes, which trip Snakemake's
clock-skew check when products land on it (CosmoStat/shapepipe#971); many
jobs reading one SIF through squashfuse livelock, so the image is unpacked
onto the node; and a whole-node cluster bills the node either way.

The unit of retry is the campaign: it starts clean, and nothing resumes
inside it. A TERM (Slurm sends one before the walltime when the job asks
with --signal) stops Snakemake and publishes what exists, with
`partial: true` and exit code 143. The published files of an earlier attempt
are removed when a new one starts.

Cores and memory come from the allocation: the cpuset, and the tightest
cgroup memory limit above this process. SP_ALLOC_SHARE=k gives this run 1/k
of both, for k campaigns side by side in one job (`sp submit` on whole-node
clusters). The machine entry's `shards.tmp_reserve_gb` is held back from the
memory budget per campaign where `$SLURM_TMPDIR` is a RAM disk. With
`shards.min_free_gb`, a job that starts on a node with less free local disk
than that per campaign requeues itself with the node excluded. A run config,
or the machine's entry, may name a `tile_store_root` on another disk: the
postage stamps of ten star-rich tiles do not fit in the RAM beside 26 exposures.

With ``ngmix_backend: jax`` the campaign's ngmix runs on the allocation's
GPUs: one server per GPU starts before Snakemake and stops before
publishing, and the tile_ngmix jobs feed it (gpu_servers.py). A job of several campaigns
starts the servers once and names them in SP_NGMIX_SERVER, and its campaigns
use those. With ``ngmix_backend: auto`` a job with GPUs does the same, and a
job without them runs the numba engine on its CPUs, which computes the same
numbers; STATUS.json records the engine that ran. Where the pixel PSF fit or
Tractor runs and the job has GPUs, one JAX server per GPU does that work too.

A split shard (`shards.ngmix_job`, see shards.py) runs in two jobs, named by
SP_SPLIT. `prep` runs everything but tile_ngmix and its successors
(`--omit-from tile_ngmix`) and publishes work_keep.tar. `finish` unpacks that
tar into its own node-local root and runs the rest: Snakemake finds every
upstream output present, with its mtime kept by tar, and its metadata left
behind, so it reruns nothing upstream though the root's path has changed.
The finished shard publishes as an unsplit one would, and drops the tar.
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
SP = REPO / "workflow" / "bin" / "sp"
sys.path.insert(0, str(HERE))
import container  # noqa: E402
import gpu_servers  # noqa: E402
import run_config  # noqa: E402
import stage_cadc  # noqa: E402

NGMIX_MEM_MB = {"jax": 4000, "numba": 2000}
# More with HSC z (hsc_z_dir): each ngmix process reads the tile's z coadd,
# and peaks at 2.5 GB on the numba engine, against 1.3 GB without.
HSC_Z_MEM_MB = 1500


def uses_pixel_psf(cfg):
    """Whether any pass of the campaign fits a pixel PSF without PSFEx."""
    return ((cfg.get("psf_model") or "psfex") == "psfex"
            and any((spec.get("psfex_reg_prior") or cfg.get("psfex_reg_prior"))
                    in run_config.PIXEL_PSF_PRIORS
                    for spec in cfg.get("star_split_passes") or [{}]))


def psf_uses_server(cfg):
    """Whether a pass of the campaign fits the pixel PSF on a GPU if there is
    one: psfex_reg_runner sends each exposure to the JAX server."""
    return cfg.get("psf_backend") != "cpu" and uses_pixel_psf(cfg)


def container_args(cfg):
    """The profile's and the run's arguments of `apptainer exec`, with any configured
    ``pythonpath``."""
    profile = container.profile_apptainer_args(cfg.get("machine"))
    args = [t for i, t in enumerate(profile)
            if not t.startswith("PYTHONPATH=")
            and not (t == "--env" and profile[i + 1:i + 2]
                     and profile[i + 1].startswith("PYTHONPATH="))]
    extra_path = cfg.get("pythonpath") or ""
    if extra_path:
        args += ["--env", f"PYTHONPATH={extra_path}"]
    return args + shlex.split(cfg.get("apptainer_args") or "")


def compress_images(cfg, tiles, sandbox, env, log):
    """Start writing compressed copies of the tiles' images to `inputs.compressed`,
    on cores the campaign leaves idle. None if there is nothing to copy.

    An image that is a link is elsewhere on disk, and not copied. Losing a copy costs
    a later run a download, less than the campaign costs, so it does not fail the
    campaign: STATUS.json says whether all came (`compressed`).
    """
    inputs = cfg["inputs"]
    folder = inputs.get("compressed")
    if not folder:
        return None
    images = [p for t in tiles for p in stage_cadc.tile_files(
        t, inputs, run_config.fetched_bands(cfg), False)]
    images += [p for e in stage_cadc.tile_exposures(tiles, inputs)
               for p in stage_cadc.exp_paths(e, inputs)]
    images = [str(p) for p in images if not p.is_symlink()]
    if not images:
        return None
    binds = ",".join(map(str, (HERE, folder, inputs["tiles"], inputs["exposures"])))
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "w") as out:
        return subprocess.Popen(
            ["nice", "-n", "19", "apptainer", "exec", *container_args(cfg), "--bind", binds,
             sandbox, "python", str(HERE / "compress_images.py"), folder, *images],
            env=env, stdout=out, stderr=subprocess.STDOUT)


def check_jax(cfg, sandbox, env):
    """Verify that JAX imports inside ``sandbox``, exiting with the pull command if
    it does not."""
    res = subprocess.run(
        ["apptainer", "exec", *container_args(cfg), "--env", "JAX_PLATFORMS=cpu", sandbox,
         "python", "-c", "import jax"],
        env=env, capture_output=True, text=True,
    )
    if res.returncode != 0:
        detail = (res.stderr or res.stdout).strip().splitlines()
        tail = f"\n  {detail[-1]}" if detail else ""
        sys.exit(
            f"sp: the pixel PSF fit needs JAX, but `import jax` failed in "
            f"{sandbox} (image: {cfg.get('container') or 'cached'}):{tail}\n"
            "  Pull an image with JAX (`sp container pull --tag "
            "docker://ghcr.io/cosmostat/shapepipe:edge`), set `pythonpath:` "
            "to a JAX directory, or use `psfex_reg_prior: fp_global`."
        )


def tractor_uses_server(cfg):
    """Whether tractor_runner sends its tiles to the JAX server if there is
    one, photo-z included when frostz is fused with it."""
    return bool(cfg["tractor_photometry"]) and (
        cfg["tractor"].get("backend") or "auto") != "cpu"


def aperture_threads(cfg, cores):
    """Threads for ``tile_aperture`` inside an allocation of ``cores`` CPUs.

    Four coadd bands and five-shear photo-z scale cleanly to 4 threads,
    shrinking the final tile's end-of-shard tail. Returns ``None`` when
    aperture photometry is disabled or the allocation has fewer than 8 cores.
    """
    ap_cfg = cfg.get("aperture_photometry")
    if not (isinstance(ap_cfg, dict) and ap_cfg and cores >= 8):
        return None
    return max(int(ap_cfg.get("n_workers", 1)), min(4, cores))


def packing_args(pass_cfg, cores, has_jax_gpu, tr_wants_gpu=False):
    """Build Snakemake thread and resource packing flags for one allocation."""
    psf_backend = str(pass_cfg.get("psf_backend") or "auto").strip().lower()
    pixel_psf = (
        (pass_cfg.get("psf_model") or "psfex") == "psfex"
        and pass_cfg.get("psfex_reg_prior") in run_config.PIXEL_PSF_PRIORS
    )
    standalone_psf_gpu = has_jax_gpu and psf_backend != "cpu" and pixel_psf
    # Keep exp_psf at 2 threads when PSF fits run on CPU; widen to 4 when the
    # persistent GPU server runs the PSF fit.
    exp_psf_threads = min(4, cores) if standalone_psf_gpu else 2
    # The pixel PSF solves all stars of an exposure together; budget 12 GB per
    # attempt for it and keep 8 GB for per-CCD PSFEx fits.
    exp_psf_mem_mb = 12000 if pixel_psf else 8000
    set_threads = [f"exp_psf={exp_psf_threads}"]
    if has_jax_gpu and tr_wants_gpu:
        # GPU Tractor/frostz executes inside the persistent server; reserve
        # 2 CPU threads for concurrent band loading without locking the node.
        set_threads.append("tile_tractor=2")
    ngmix_mem_mb = NGMIX_MEM_MB.get(pass_cfg.get("ngmix_backend"), 14000)
    if pass_cfg.get("hsc_z_dir"):
        ngmix_mem_mb += HSC_Z_MEM_MB
    return [
        "--set-threads",
        *set_threads,
        "--set-resources",
        f"exp_psf:mem_mb={exp_psf_mem_mb}*attempt",
        f"tile_ngmix:mem_mb={ngmix_mem_mb}*attempt",
    ]
# Snakemake's packing budget, as a fraction of the allocation's memory.
MEM_FRACTION = 0.88
PSF_HEADER_KEYS = ("POLDEG1", "ACCEPTED", "CHI2", "PSF_FWHM", "FPEB_DEG",
                   "FPEB_NL", "FPEB_NQ", "FPEB_W1", "FPEB_W2", "FPEB_NCC",
                   "REG_MODE", "REG_LAM", "REG_FP", "PSFREG_P",
                   "PSFSPLIT", "SFTRNONY",
                   "JPSF_CNG", "JPSF_FLG", "JPSF_BFT", "JPSF_SG1", "JPSF_ST",
                   "JPSF_LA", "JPSF_CM", "JPSF_NCV", "JPSF_TZ2", "JPSF_DU1", "JPSF_DU2",
                   "JPSF_TPS", "JPSF_RBL", "JPSF_RVD",
                   "RSV_N", "RSV_DG", "RSV_DT", "RSV_OK")
PUBLISHED = ("products", "single_epoch", "psf_headers.json", "psf_gate.json", "logs/sp.log",
             "STATUS.json", "COMPLETE.json", "MANIFEST.sha256")
# Left out of work_keep.tar: rebuilt by every job.
KEEP_EXCLUDE = ("./image", "./tmp", "./cache", "./state")
# Left out too unless ngmix detects on each image: the split exposure images,
# ~9 GB per exposure, which nothing else reads from tile_ngmix on.
KEEP_EXCLUDE_EXPOSURES = "./work/exp/*/*/output"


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
        sys.exit("sp: --in-allocation could not read this allocation's memory limit")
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


def psf_gate(headers, tile_ini, star_thresh=None):
    """The CCDs psfex_interp's multi-epoch gate declines, and its thresholds.

    A CCD is declined for too few accepted stars, a high chi2, or a failed
    reserve-star verdict (get_psf with reserve_verdict=True).
    """
    ini = tile_ini.read_text()
    if star_thresh is not None and str(star_thresh).strip():
        star = float(star_thresh)
    else:
        raw_star = re.search(r"^STAR_THRESH\s*=\s*(\S+)", ini, re.M).group(1)
        m_def = re.match(r"^\$\{[^:}]+:-([^}]+)\}$", raw_star)
        star = float(m_def.group(1) if m_def else raw_star)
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


def drop_keep(dest):
    """Delete dest's work_keep.tar, and the tar in keep_dir it may link to."""
    keep = dest / "work_keep.tar"
    if keep.is_symlink():
        keep.resolve().unlink(missing_ok=True)
    keep.unlink(missing_ok=True)


def publish(local, dest, status, star_thresh=None, with_exp=False):
    """Copy the compact products to dest, then STATUS, COMPLETE, the manifest.
    `with_exp` copies the per-exposure trees too."""
    products = local / "products"
    if products.is_dir():
        copy_tree(
            products,
            dest / "products",
            exclude=("single_epoch",) if with_exp else ("exp", "single_epoch"),
        )
        if (products / "single_epoch").is_dir():
            copy_tree(products / "single_epoch", dest / "single_epoch")
        headers = psf_headers(products)
        if headers:
            (dest / "psf_headers.json").write_text(json.dumps(headers, indent=1) + "\n")
            ini = REPO / "workflow" / "config" / "cfis" / "config_tile_PiViVi_psfex.ini"
            (dest / "psf_gate.json").write_text(
                json.dumps(psf_gate(headers, ini, star_thresh=star_thresh), indent=1) + "\n")
    (dest / "logs").mkdir(parents=True, exist_ok=True)
    if (local / "sp.log").exists():
        shutil.copy2(local / "sp.log", dest / "logs" / "sp.log")
    status["n_final_tiles"] = len(list(dest.glob("products/tiles/*/*/final_cat-*.hdf5")))
    status["n_single_epoch_files"] = len(list(dest.glob("single_epoch/*.fits")))
    (dest / "STATUS.json").write_text(json.dumps(status, indent=1) + "\n")
    complete = (status["exit_code"] == 0 and not status["partial"]
                and status["n_final_tiles"] == status["n_tiles"])
    files = sorted(p for name in PUBLISHED[:-2] for p in
                   ([dest / name] if (dest / name).is_file() else (dest / name).rglob("*"))
                   if p.is_file())
    (dest / "MANIFEST.sha256").write_text(
        "".join(f"{sha256(p)}  {p.relative_to(dest)}\n" for p in files))
    if complete:
        shutil.copy2(dest / "STATUS.json", dest / "COMPLETE.json")
    return complete


def tile_store_root(cfg, local, split):
    """Where the campaign's tile stores go: the resolved `tile_store_root`, else
    the campaign's node-local root. A split run carries its stores between jobs
    in work_keep.tar, so they stay under ``local``."""
    if split or not cfg.get("tile_store_root"):
        return local / "tile-store"
    return Path(cfg["tile_store_root"])


def local_tag(local):
    """tile.smk's LOCAL_TAG for the campaign's run dir under ``local``."""
    return hashlib.sha1(str(local / "work").encode()).hexdigest()[:8]


def own_stores(store_root, local):
    """This campaign's stores under ``store_root``, which others may share."""
    return list(store_root.glob(f"sp-*{local_tag(local)}-*"))


def _reset_local_for_psf_pass(local, store_root):
    """Clear only PSF, galaxy-PSF interp, ngmix and merge outputs inside ``local``.

    Preserves the unpacked container image, split/weightmask exposures,
    exposure SExtractor + mask_query outputs, tile detection/headers/forest,
    galaxy vignette stores (``vignetmaker_runner``), and Numba JIT cache so a
    subsequent star-split pass runs only PSF fitting + galaxy PSF interpolation
    + ngmix/make_cat on the exact same galaxy stamps.
    """
    for exp_dir in (local / "work" / "exp").glob("*/*"):
        for rel in ("manifests/exp_psf.json", "logs/exp_psf.json",
                    "exp_psf.benchmark.tsv"):
            (exp_dir / rel).unlink(missing_ok=True)
        sx_psf = exp_dir / "output" / "run_sp_exp_SxSePsf"
        for sub in ("setools_runner", "star_colour_runner", "psfex_runner",
                    "psfex_reg_runner", "psfex_interp_runner", "logs", "tmp"):
            shutil.rmtree(sx_psf / sub, ignore_errors=True)
    for pexp in (local / "products" / "exp").glob("*/*"):
        for sub in ("psf", "maps"):
            shutil.rmtree(pexp / sub, ignore_errors=True)
        for rel in ("manifests/exp_persist.json", "manifests/exp_maps.json"):
            (pexp / rel).unlink(missing_ok=True)
    for tdir in (local / "work" / "tiles").glob("*/*"):
        for folder in ("manifests", "logs"):
            d = tdir / folder
            if d.is_dir():
                for pat in ("tile_vignets.json", "tile_ngmix_*.json",
                            "tile_ngmix_*.benchmark.tsv",
                            "tile_genshear_*.json",
                            "tile_genshear_*.benchmark.tsv",
                            "tile_merge_cats.json", "tile_make_cat.json"):
                    for p in d.glob(pat):
                        p.unlink(missing_ok=True)
        out = tdir / "output"
        if out.is_dir():
            for pat in ("run_sp_tile_ngmix_*", "run_sp_tile_genshear_*",
                        "run_sp_tile_Ms*", "run_sp_tile_merge_sep_cats*", "run_sp_tile_Mc*"):
                for p in out.glob(pat):
                    shutil.rmtree(p, ignore_errors=True)
        mods = tdir / "logs" / "modules"
        if mods.is_dir():
            for pat in ("run_sp_tile_PiViVi", "run_sp_tile_ngmix_*", "run_sp_tile_genshear_*"):
                for p in mods.glob(pat):
                    shutil.rmtree(p, ignore_errors=True)
    for store in own_stores(store_root, local):
        pv = store / "output" / "run_sp_tile_PiViVi"
        for sub in ("psfex_interp_runner", "logs", "tmp"):
            shutil.rmtree(pv / sub, ignore_errors=True)
        (store / "ngmix_ranges.json").unlink(missing_ok=True)
        os.utime(store)
    products = local / "products"
    for sub in ("tiles", "single_epoch"):
        shutil.rmtree(products / sub, ignore_errors=True)
    for pat in ("full_starcat_*.hdf5", "final_cat_*.hdf5",
                "npoint_*.hsp", "ntaken_*.hsp", "nexp_*.hsp", "nflagged_*.hsp"):
        for p in products.glob(pat):
            p.unlink(missing_ok=True)
    (products / "index" / "run_report.json").unlink(missing_ok=True)
    shutil.rmtree(local / "state", ignore_errors=True)
    (local / "state").mkdir(parents=True, exist_ok=True)


def disk_gb(root):
    """Disk taken by a tree that changes meanwhile, space its files hold beyond
    their ends included."""
    used = 0
    for folder, _, files in os.walk(root):
        for name in files:
            with contextlib.suppress(FileNotFoundError):
                used += os.lstat(f"{folder}/{name}").st_blocks * 512
    return round(used / 1e9, 1)


def _run_snakemake_pass(local, env, cmd, status, compressing=None):
    """Run one Snakemake invocation inside ``local`` with signal forwarding, then wait
    for the images being compressed: they may be deleted once the campaign is complete."""
    start = time.time()
    with open(local / "sp.log", "w") as log:
        proc = subprocess.Popen(cmd, env=env, stdout=log, stderr=subprocess.STDOUT,
                                start_new_session=True)

    def stop(signum, _frame):
        print(f"sp: caught signal {signum}; stopping the campaign and publishing "
              "what exists", flush=True)
        status["partial"] = True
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
                os.killpg(proc.pid, signal.SIGKILL)
        time.sleep(2)
    if status["partial"]:
        rc = 143
    if compressing:
        # Near the walltime the catalogues matter more.
        signal.signal(signal.SIGTERM, lambda *_: compressing.terminate())
        if rc:
            compressing.terminate()
        status["compressed"] = compressing.wait() == 0
    signal.signal(signal.SIGTERM, signal.SIG_IGN)
    snapshot = local / "state" / "code" / "snapshot.json"
    code = json.loads(snapshot.read_text()) if snapshot.exists() else {}
    status.update(exit_code=rc, seconds=round(time.time() - start),
                  head=code.get("head"), dirty=code.get("dirty"))
    return rc


def decline_full_node(need_gb):
    """Requeue this job on another node if this one's local disk is too full.

    For a cluster whose Slurm counts cores only (Candide), where jobs that
    each fill much of a node's disk can land on one node and kill each other.
    The node joins the job's excluded nodes, so the job restarts elsewhere.
    Slurm changes that list for a pending job only, which this one is once
    requeued: hence the order, with the TERM of the requeue ignored meanwhile.
    """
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


def main():
    run_cfg = Path(sys.argv[1]).resolve()
    extra = sys.argv[2:]
    if not (os.environ.get("SLURM_JOB_ID") and os.environ.get("SLURM_TMPDIR")):
        sys.exit("sp: --in-allocation runs every job on this machine; call it inside a "
                 "Slurm allocation (an sbatch script, or salloc), never on a login node")
    raw = yaml.safe_load(run_cfg.read_text()) or {}
    cfg = run_config.load(REPO / "workflow" / "config.yaml", str(run_cfg))
    if cfg.get("ngmix_backend") == "auto":
        cfg["ngmix_backend"] = raw["ngmix_backend"] = (
            "jax" if gpu_servers.gpus() else "numba")
    machine = cfg.get("machine") or os.environ.get("SP_PROFILE", "nibi")
    os.environ.setdefault("SP_PROFILE", machine)
    entry = cfg.get("machines", {}).get(machine) or {}
    # Shaped as `sp submit` shaped the job (shards.Campaign): a GPU job takes the
    # machine's gpu entry over its shards entry, under the run's shards (a whole
    # jax campaign) or under ngmix_job (a split finish).
    run_shards = cfg.get("shards") or {}
    shards = run_config.merge(entry.get("shards") or {}, run_shards)
    split = os.environ.get("SP_SPLIT", "")
    nj = shards.get("ngmix_job")
    gpu = run_config.merge(entry.get("shards") or {}, entry.get("gpu") or {})
    if split == "finish":
        shards = run_config.merge(run_config.merge(shards, entry.get("gpu") or {}),
                                  nj if isinstance(nj, dict) else {})
    elif cfg.get("ngmix_backend") == "jax" and not nj:
        shards = run_config.merge(gpu, run_shards)
    dest = Path(cfg["outputs"]["products_dir"])
    tiles = stage_cadc.tile_ids(cfg["tile_list"])

    share = int(os.environ.get("SP_ALLOC_SHARE", "1"))
    if shards.get("min_free_gb"):
        decline_full_node(float(shards["min_free_gb"]) * share)
    cores = len(os.sched_getaffinity(0)) // share
    mem_mb = int(allocation_mem_mb() / share * MEM_FRACTION) \
        - int(shards.get("tmp_reserve_gb", 0)) * 1024

    local = Path(os.environ["SLURM_TMPDIR"]) / f"sp-{cfg['run']}"
    shutil.rmtree(local, ignore_errors=True)
    local.mkdir(parents=True)
    if split == "finish":
        subprocess.run(["tar", "-xf", str(dest / "work_keep.tar"), "-C", str(local)],
                       check=True)
        # Tile stores are named sp-<hash of the run dir>-<tile> (tile.smk's
        # LOCAL_TAG), and the run dir is now under this job's root. tar restores
        # each store's mtime from the prep, and tile_local() removes stores older
        # than a day, so each is touched as it is renamed.
        tag = local_tag(local)
        for d in (local / "tile-store").glob("sp-*-*"):
            store = d.with_name(f"sp-{tag}-{d.name.split('-', 2)[2]}")
            d.rename(store)
            os.utime(store)
    for d in ("tmp", "cache", "state"):
        (local / d).mkdir()
    for name in PUBLISHED:
        p = dest / name
        shutil.rmtree(p) if p.is_dir() else p.unlink(missing_ok=True)
    if split != "finish":
        drop_keep(dest)
    dest.mkdir(parents=True, exist_ok=True)
    if folder := cfg["inputs"].get("compressed"):
        Path(folder).mkdir(parents=True, exist_ok=True)  # containers bind it

    # The campaign as launched, with every path it writes moved onto the node.
    raw["outputs"] = {**(raw.get("outputs") or {}),
                      "run_dir": str(local / "work"),
                      "products_dir": str(local / "products"),
                      "index_db": str(local / "products" / "index" / "run_index.sqlite")}
    store_root = tile_store_root(cfg, local, split)
    raw["tile_store_root"] = str(store_root)
    if (ap_threads := aperture_threads(cfg, cores)) is not None:
        raw["aperture_photometry"] = {**cfg["aperture_photometry"], "n_workers": ap_threads}
        cfg["aperture_photometry"]["n_workers"] = ap_threads
    (local / "run.yaml").write_text(yaml.safe_dump(raw, sort_keys=False))

    env = dict(os.environ,
               TMPDIR=str(local / "tmp"), APPTAINER_TMPDIR=str(local / "tmp"),
               APPTAINERENV_TMPDIR=str(local / "tmp"),
               APPTAINER_CACHEDIR=str(local / "cache"),
               XDG_CACHE_HOME=str(local / "cache"),
               APPTAINERENV_XDG_CACHE_HOME=str(local / "cache"),
               SP_STATE_DIR=str(local / "state"), SP_ALLOCATION_ROOT=str(local),
               SP_MISSING_THRESHOLD="0")
    image, kind = container.resolve_image(cfg.get("container"))
    if kind == "none":
        sys.exit("sp: no container image resolved (see `sp container status`)")
    if Path(image).is_dir():
        env["SP_SANDBOX"] = image
    else:
        env["SP_SANDBOX"] = str(local / "image")
        subprocess.run(["apptainer", "build", "--sandbox", env["SP_SANDBOX"], image],
                       env=env, check=True, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL)
    os.environ["SP_SANDBOX"] = env["SP_SANDBOX"]
    if split != "finish" and uses_pixel_psf(cfg):
        check_jax(cfg, env["SP_SANDBOX"], env)
    compressing = compress_images(
        cfg, tiles, env["SP_SANDBOX"], env, dest / "logs" / "compress.log")

    passes = raw.pop("star_split_passes", None)
    needs_jax_gpu = (
        split != "finish"
        and not (os.environ.get("SP_JAX_SERVER") or os.environ.get("SP_JAX_PSF_SERVER"))
        and gpu_servers.gpus()
        and (psf_uses_server(cfg) or tractor_uses_server(cfg))
    )
    has_jax_gpu = needs_jax_gpu or bool(
        os.environ.get("SP_JAX_SERVER") or os.environ.get("SP_JAX_PSF_SERVER")
    )

    def _packing_args(pass_cfg):
        return packing_args(
            pass_cfg, cores, has_jax_gpu,
            tr_wants_gpu=tractor_uses_server(cfg)
        )
    psf_servers = []
    if needs_jax_gpu:
        psf_servers, psf_socks = gpu_servers.start_psf(cfg, dest / "logs")
        env.update(
            SP_JAX_SERVER=psf_socks,
            APPTAINERENV_SP_JAX_SERVER=psf_socks,
            SP_JAX_PSF_SERVER=psf_socks,
            APPTAINERENV_SP_JAX_PSF_SERVER=psf_socks,
        )

    if passes:
        servers = []
        if (cfg.get("ngmix_backend") == "jax" and split != "prep"
                and not os.environ.get("SP_NGMIX_SERVER") and gpu_servers.gpus()):
            servers, socks = gpu_servers.start(cfg, dest / "logs")
            env.update(SP_NGMIX_SERVER=socks, APPTAINERENV_SP_NGMIX_SERVER=socks)
        timings = {}
        overall_rc = 0
        for idx, spec in enumerate(passes):
            pname = spec["name"]
            pdest = dest / pname
            for name in PUBLISHED:
                p = pdest / name
                shutil.rmtree(p) if p.is_dir() else p.unlink(missing_ok=True)
            pdest.mkdir(parents=True, exist_ok=True)
            if idx > 0:
                _reset_local_for_psf_pass(local, store_root)
            pass_raw = dict(raw)
            pass_raw["clean"] = False
            pass_raw["clean_tiles"] = False
            pass_raw["keep_tile_local"] = idx < len(passes) - 1
            pass_raw["psf_reuse_prep"] = idx > 0
            for k in ("psf_star_split", "psf_star_split_mode", "psf_star_field_eps",
                      "psf_star_thresh", "psfex_reg_star_thresh"):
                if k in spec:
                    pass_raw[k] = spec[k]
                else:
                    pass_raw.pop(k, None)
            for k in ("psfex_reg_prior", "psfex_reg_static_template", "bpz_dir", "bpz_table"):
                if k in spec:
                    pass_raw[k] = spec[k]
            (local / "run.yaml").write_text(yaml.safe_dump(pass_raw, sort_keys=False))
            pstatus = {
                "run": cfg["run"], "pass": pname, "split": split or None,
                "psf_star_split": pass_raw.get("psf_star_split", ""),
                "psf_star_split_mode": pass_raw.get("psf_star_split_mode", "sky"),
                "psf_star_field_eps": pass_raw.get("psf_star_field_eps", 1),
                "psf_reuse_prep": pass_raw["psf_reuse_prep"],
                "exit_code": None, "partial": False,
                "n_tiles": len(tiles), "cores": cores, "mem_mb": mem_mb,
                "node": socket.gethostname().split(".")[0],
                "job": os.environ["SLURM_JOB_ID"], "machine": machine,
                "image": image, "image_revision": container.image_revision(image),
                "ngmix_backend": cfg.get("ngmix_backend") or "stock",
            }
            cmd = [str(SP), "run", "-c", str(local / "run.yaml"),
                   "--executor", "local", "--cores", str(cores), "--local-cores", str(cores),
                   "--resources", f"mem_mb={mem_mb}", *_packing_args({**cfg, **spec}),
                   *extra]
            print(f"sp: pass {pname} ({idx + 1}/{len(passes)}, reuse_prep={pass_raw['psf_reuse_prep']}) "
                  f"in allocation {pstatus['job']} on {pstatus['node']}: {cores} cores, "
                  f"{mem_mb} MB, {len(tiles)} tiles, node-local root {local}", flush=True)
            rc = _run_snakemake_pass(local, env, cmd, pstatus, compressing)
            complete = publish(local, pdest, pstatus,
                               star_thresh=pass_raw.get("psf_star_thresh"),
                               with_exp=bool(shards.get("publish_exp")))
            timings[pname] = {
                "seconds": pstatus["seconds"], "exit_code": rc,
                "complete": complete, "n_final_tiles": pstatus["n_final_tiles"],
                "psf_reuse_prep": pass_raw["psf_reuse_prep"],
                "ngmix_backend": pstatus["ngmix_backend"],
            }
            print(f"sp: pass {pname} exit {rc} in {pstatus['seconds']} s; "
                  f"{pstatus['n_final_tiles']}/{len(tiles)} final catalogues; "
                  f"{'complete' if complete else 'incomplete'} -> {pdest}", flush=True)
            if rc != 0 or not complete:
                overall_rc = rc or 1
                break
        gpu_servers.stop(servers)
        gpu_servers.stop(psf_servers)
        (dest / "PASS_TIMINGS.json").write_text(json.dumps(timings, indent=1) + "\n")
        for root in (*own_stores(store_root, local), local):
            shutil.rmtree(root, ignore_errors=True)
        sys.exit(overall_rc)

    if split == "prep":
        extra = ["--omit-from", "tile_ngmix", *extra]
    servers = []
    if (cfg.get("ngmix_backend") == "jax" and split != "prep"
            and not os.environ.get("SP_NGMIX_SERVER") and gpu_servers.gpus()):
        servers, socks = gpu_servers.start(cfg, dest / "logs")
        env.update(SP_NGMIX_SERVER=socks, APPTAINERENV_SP_NGMIX_SERVER=socks)
    status = {"run": cfg["run"], "split": split or None, "exit_code": None, "partial": False,
              "n_tiles": len(tiles), "cores": cores, "mem_mb": mem_mb,
              "node": socket.gethostname().split(".")[0],
              "job": os.environ["SLURM_JOB_ID"], "machine": machine,
              "image": image, "image_revision": container.image_revision(image),
              "ngmix_backend": cfg.get("ngmix_backend") or "stock"}
    cmd = [str(SP), "run", "-c", str(local / "run.yaml"),
           "--executor", "local", "--cores", str(cores), "--local-cores", str(cores),
           "--resources", f"mem_mb={mem_mb}", *_packing_args(cfg),
           *extra]
    print(f"sp: in allocation {status['job']} on {status['node']}: {cores} cores, "
          f"{mem_mb} MB, {len(tiles)} tiles, node-local root {local}", flush=True)
    rc = _run_snakemake_pass(local, env, cmd, status, compressing)
    gpu_servers.stop(servers)
    gpu_servers.stop(psf_servers)
    complete = publish(local, dest, status, star_thresh=cfg.get("psf_star_thresh"),
                       with_exp=bool(shards.get("publish_exp")))
    if (split == "prep" and rc == 0) or (shards.get("keep_work") and not split):
        tar = Path(shards["keep_dir"]) / f"{dest.name}.tar" if shards.get("keep_dir") \
            else dest / "work_keep.tar"
        tar.parent.mkdir(parents=True, exist_ok=True)
        exclude = KEEP_EXCLUDE if cfg["per_image_detection"] \
            else (*KEEP_EXCLUDE, KEEP_EXCLUDE_EXPOSURES)
        subprocess.run(["tar", "--format=posix", "-cf", str(tar), "-C", str(local),
                        *(f"--exclude={x}" for x in exclude), "."], check=True)
        if tar.parent != dest:
            (dest / "work_keep.tar").symlink_to(tar)
    if split == "finish" and complete and not shards.get("keep_work"):
        drop_keep(dest)
    for root in (*own_stores(store_root, local), local):
        shutil.rmtree(root, ignore_errors=True)
    print(f"sp: {cfg['run']} exit {rc} in {status['seconds']} s; "
          f"{status['n_final_tiles']}/{len(tiles)} final catalogues; "
          f"{'complete' if complete else 'incomplete'} -> {dest}", flush=True)
    sys.exit(rc)


if __name__ == "__main__":
    main()
