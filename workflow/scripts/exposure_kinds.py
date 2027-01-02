#!/usr/bin/env python3
"""Registry of streamable exposure/work-unit kinds for `sp stream`, `sp stage`, and `sp take`.

Every kind implements the same contract so `shards.py` runs one loop for fetching
(`stage_cadc.fetch`), queuing (`queue/`), multi-machine sharing (`claims.py`),
disk reclamation (`make_room`), Slurm job execution (`cmd_take`), and status reporting:

- `tiles` (default): HEALPix shards of UNIONS tiles, their coadds, and shared
  MegaCam exposures (`hold_raw_for_tiles = True`).
- `subaru_visit`: individual Subaru HSC visits (`g` or `z`), staged into
  `<run_dir>/images/visits/<unit>/`, fitted via `python -m shapepipe.utilities.hsc_visit`
  into `<visit>.npz` + `<visit>_stars.npz`, with raw chips deleted immediately once
  both files are written (`hold_raw_for_tiles = False`).
"""

import argparse
import array
import ast
import asyncio
import contextlib
import datetime
import json
import os
import re
import shutil
import socket
import ssl
import struct
import subprocess
import sys
import time
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import container  # noqa: E402
import run_config  # noqa: E402
import stage_cadc  # noqa: E402
import tile_universe  # noqa: E402

SUBARU_BAND_FOLDERS = {
    "g": ("whigs/indiv_images",),
    "z": (
        "wishes_1/SEF/NEP",
        "wishes_1/SEF/Others",
        "wishes_1/SEF_202309",
        "wishes_1/SEF_202505",
        "wishes_1/SEF_202604",
    ),
}
SUBARU_N_CHIPS = 104
SUBARU_PROBE_CHIPS = (50, 51, 49, 42, 60)
SUBARU_VISIT_GB = 4.0
_CORR_RE = re.compile(r"^CORR-(\d{7})-(\d{3})\.fits$")
_ABSENT_REASON = "the archive does not have it"


def _now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def _write_json(path, doc):
    tmp = path.with_name(f".{path.name}.tmp")
    tmp.write_text(json.dumps(doc, indent=1) + "\n")
    tmp.replace(path)


def _link_or_symlink(src, dst):
    """Link ``src`` at ``dst`` atomically, preferring a hard link and falling back
    to a relative symlink across filesystems."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(f".{dst.name}.tmp.{os.getpid()}")
    tmp.unlink(missing_ok=True)
    try:
        os.link(src, tmp)
    except OSError:
        tmp.symlink_to(os.path.relpath(src, dst.parent))
    os.replace(tmp, dst)


def _git_head(repo=REPO):
    res = subprocess.run(
        ["git", "-C", str(repo), "rev-parse", "HEAD"],
        capture_output=True, text=True, check=False,
    )
    return res.stdout.strip() if res.returncode == 0 else ""


def parse_visit_line(line):
    """Parse one line of a visit list: ``<visit> [<folder>]``.

    Accepts bare integers (``261150``), zero-padded integers (``0261150``), or
    ``visit_0261150`` tokens, optionally followed by a vault folder path.
    """
    text = line.split("#", 1)[0].strip()
    if not text:
        return None
    parts = text.split()
    tok = parts[0].removeprefix("visit_")
    if not tok.isdigit():
        raise ValueError(f"invalid visit id in visit_list: {line!r}")
    folder = parts[1] if len(parts) > 1 and "/" in parts[1] else None
    return int(tok), folder


def _read_npz_int_array(path, key="visit"):
    """Read a 1-D integer array ``key`` from a ``.npz`` archive using stdlib only."""
    with zipfile.ZipFile(path) as zf:
        raw = zf.read(f"{key}.npy")
    if not raw.startswith(b"\x93NUMPY"):
        raise ValueError(f"{path}: {key}.npy is not a NumPy .npy member")
    major = raw[6]
    if major == 1:
        hlen = struct.unpack_from("<H", raw, 8)[0]
        offset = 10 + hlen
    elif major in (2, 3):
        hlen = struct.unpack_from("<I", raw, 8)[0]
        offset = 12 + hlen
    else:
        raise ValueError(f"{path}: unsupported .npy version {major}")
    header = ast.literal_eval(raw[10 if major == 1 else 12:offset].decode("latin1").strip())
    descr = header["descr"]
    byteorder, kind, size = descr[0], descr[1], int(descr[2:])
    codes = {("i", 2): "h", ("i", 4): "i", ("i", 8): "q", ("u", 2): "H", ("u", 4): "I", ("u", 8): "Q"}
    code = codes.get((kind, size))
    if code is None:
        raise ValueError(f"{path}: unsupported integer dtype {descr!r} for {key}")
    vals = array.array(code)
    vals.frombytes(raw[offset:])
    if (byteorder == ">" and sys.byteorder == "little") or (
        byteorder == "<" and sys.byteorder == "big"
    ):
        vals.byteswap()
    return set(vals)


def load_visit_allowlist(path):
    """Load a set of allowed integer visit IDs from a text visit list or a
    coadd chipmap ``.npz`` archive (``visit`` array)."""
    path = Path(path)
    if path.suffix.lower() == ".npz":
        return _read_npz_int_array(path, "visit")
    allowed = set()
    for line in path.read_text().splitlines():
        parsed = parse_visit_line(line)
        if parsed is not None:
            allowed.add(parsed[0])
    return allowed


def discover_subaru_visits(
    band, folders=None, cert=stage_cadc.CERT, min_chips=1, allowed_visits=None
):
    """List Subaru visits present in CADC vault folders for ``band``.

    Returns sorted ``[(visit_int, folder, n_chips)]``. When a visit appears in
    more than one folder (for example ``wishes_1/SEF/NEP`` and ``Others``), the
    folder with the most science chips (< 104) wins. When ``allowed_visits`` is
    given, only visits in that set are kept (e.g. to drop non-UNIONS equatorial
    HSC-SSP visits).
    """
    folders = tuple(folders or SUBARU_BAND_FOLDERS[band])
    allowed = None if allowed_visits is None else set(allowed_visits)
    stage_cadc.check_certificate(cert)
    best = {}  # {visit: (n_chips, folder)}
    for folder in folders:
        counts = {}
        for name in stage_cadc.archive_names(folder, cert):
            m = _CORR_RE.match(name)
            if m and int(m.group(2)) < SUBARU_N_CHIPS:
                v = int(m.group(1))
                if allowed is not None and v not in allowed:
                    continue
                counts[v] = counts.get(v, 0) + 1
        for v, n in counts.items():
            if n >= min_chips and (v not in best or n > best[v][0]):
                best[v] = (n, folder)
    return [(v, best[v][1], best[v][0]) for v in sorted(best)]


def write_visit_list(path, rows):
    """Write discovered ``[(visit, folder, n_chips)]`` atomically to ``path``."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    tmp.write_text(
        "# visit folder n_chips\n"
        + "".join(f"{v:07d} {folder} {n}\n" for v, folder, n in rows)
    )
    os.replace(tmp, path)


async def _probe_subaru_folder(visit, folders, cert):
    """Return the first vault folder holding ``CORR-<visit>-<chip>.fits``, or None
    when every folder answers 404. Raises ``OSError`` on repeated transient failures."""
    context = ssl.create_default_context()
    if stage_cadc.VAULT.startswith("https://"):
        context.load_cert_chain(cert)
    transient = None
    for folder in folders:
        for chip in SUBARU_PROBE_CHIPS:
            url = f"{stage_cadc.VAULT}/{folder}/CORR-{visit:07d}-{chip:03d}.fits"
            for attempt in range(3):
                try:
                    _, writer, *_ = await stage_cadc._open(url, context, 0, 2880)
                    writer.close()
                    return folder
                except stage_cadc.Refused:
                    break
                except (OSError, EOFError, asyncio.TimeoutError) as e:
                    transient = e
                    await asyncio.sleep(2 * (attempt + 1))
    if transient is not None:
        raise transient
    return None


def resolve_subaru_folder(visit, folders, cert=stage_cadc.CERT):
    """Find which vault folder holds ``visit``: instant when only one folder exists."""
    folders = tuple(folders)
    if len(folders) == 1:
        return folders[0]
    return asyncio.run(_probe_subaru_folder(visit, folders, cert))


class ExposureKind:
    """Base contract for one streamable kind of exposure or work unit."""

    name = ""
    prefix = ""
    unit_label = "units"
    item_label = "units"
    hold_raw_for_tiles = True
    uses_gpu_servers = False

    def units(self, cfg):
        raise NotImplementedError

    def order(self, units, begin):
        raise NotImplementedError

    def shared_files(self, cfg):
        raise NotImplementedError

    def missing_by_hand(self, cfg):
        raise NotImplementedError

    def image_subdirs(self):
        raise NotImplementedError

    def images_on_disk(self, images_dir):
        raise NotImplementedError

    def work_size_gb(self, unit_id, unit_meta):
        raise NotImplementedError

    def products(self, root, unit_id, unit_meta):
        raise NotImplementedError

    def is_done(self, root, unit_id, unit_meta=None):
        return (root / unit_id / "COMPLETE.json").exists()

    def item_count(self, unit_meta):
        return 1


class TilesKind(ExposureKind):
    """HEALPix shards of UNIONS tiles with coadds and shared MegaCam exposures."""

    name = "tiles"
    prefix = "shard_"
    unit_label = "shards"
    item_label = "tiles"
    hold_raw_for_tiles = True
    uses_gpu_servers = True
    GB_PER_TILE = 8.0

    def units(self, cfg):
        bands = tile_universe.read_tile_bands(cfg["tile_list"])
        pixels = {}
        for t in bands:
            pixels.setdefault(tile_universe.pixel_of(t), []).append(t)
        return {f"shard_{p:05d}": pixels[p] for p in sorted(pixels)}

    def order(self, units, begin):
        start = f"shard_{int(begin or 0):05d}"
        return sorted(units, key=lambda s: s < start)

    def shared_files(self, cfg):
        return stage_cadc.shared_files(cfg)

    def missing_by_hand(self, cfg):
        return stage_cadc.missing_by_hand(cfg)

    def image_subdirs(self):
        return ("tiles", "exposures")

    def images_on_disk(self, images_dir):
        out = {}
        for d in self.image_subdirs():
            sub = images_dir / d
            if not sub.is_dir():
                continue
            for f in os.scandir(sub):
                with contextlib.suppress(FileNotFoundError):
                    out[Path(f.path)] = f.stat(follow_symlinks=False)
        return out

    def work_size_gb(self, unit_id, unit_meta):
        return self.GB_PER_TILE * len(unit_meta)

    def products(self, root, unit_id, unit_meta):
        return [root / unit_id / "COMPLETE.json"]

    def item_count(self, unit_meta):
        return len(unit_meta)


class SubaruVisitKind(ExposureKind):
    """Subaru HSC single visits (`g` or `z`): fetch chips -> fit tael PSF -> delete chips."""

    name = "subaru_visit"
    prefix = "visit_"
    unit_label = "visits"
    item_label = "visits"
    hold_raw_for_tiles = False
    uses_gpu_servers = False

    def band(self, cfg):
        band = (cfg.get("stream") or {}).get("band")
        if band not in SUBARU_BAND_FOLDERS:
            sys.exit(f"sp: stream.band must be one of {tuple(SUBARU_BAND_FOLDERS)}, got {band!r}")
        return band

    def folders(self, cfg):
        raw = (cfg.get("stream") or {}).get("folders")
        if not raw:
            return SUBARU_BAND_FOLDERS[self.band(cfg)]
        return tuple(raw.split(",") if isinstance(raw, str) else raw)

    def gaia_path(self, cfg):
        return cfg.get("gaia_binary_cat") or str(
            Path(cfg["inputs"]["aux"]) / run_config.GAIA_DR4
        )

    def units(self, cfg):
        out_dir = Path(cfg["outputs"]["products_dir"])
        visit_json = out_dir / "visit.json"
        if visit_json.is_file():
            meta = json.loads(visit_json.read_text())
            return {out_dir.name: meta}
        stream_cfg = cfg.get("stream") or {}
        vlist = stream_cfg.get("visit_list")
        if not vlist:
            return {}
        band = self.band(cfg)
        folders = self.folders(cfg)
        footprint = stream_cfg.get("footprint")
        allowed = load_visit_allowlist(footprint) if footprint else None
        if str(vlist) == "archive":
            cached = out_dir / f"visits_{band}.txt"
            if not cached.is_file():
                rows = discover_subaru_visits(band, folders, allowed_visits=allowed)
                write_visit_list(cached, rows)
            vlist = cached
        out = {}
        default_folder = folders[0] if len(folders) == 1 else None
        for line in Path(vlist).read_text().splitlines():
            parsed = parse_visit_line(line)
            if parsed is None:
                continue
            visit, folder = parsed
            if allowed is not None and visit not in allowed:
                continue
            uid = f"visit_{visit:07d}"
            out[uid] = {"visit": visit, "band": band, "folder": folder or default_folder}
        return dict(sorted(out.items()))

    def order(self, units, begin):
        start = f"visit_{int(begin or 0):07d}"
        return sorted(units, key=lambda s: s < start)

    def shared_files(self, cfg):
        aux = Path(cfg["inputs"]["aux"])
        gaia = self.gaia_path(cfg)
        if gaia == str(aux / run_config.GAIA_DR4):
            return [stage_cadc.SharedFile(aux / run_config.GAIA_DR4, *stage_cadc.GAIA_DR4)]
        return []

    def missing_by_hand(self, cfg):
        gaia = self.gaia_path(cfg)
        fetched = {str(f.dest) for f in self.shared_files(cfg)}
        if gaia and gaia not in fetched and not Path(gaia).is_file():
            return [f"gaia_binary_cat: {gaia} does not exist."]
        return []

    def image_subdirs(self):
        return ("visits",)

    def chips_dir(self, images_dir, unit_id):
        return images_dir / "visits" / unit_id

    def images_on_disk(self, images_dir):
        out = {}
        visits_root = images_dir / "visits"
        if not visits_root.is_dir():
            return out
        for entry in os.scandir(visits_root):
            if not entry.is_dir():
                continue
            with contextlib.suppress(FileNotFoundError):
                for f in os.scandir(entry.path):
                    with contextlib.suppress(FileNotFoundError):
                        out[Path(f.path)] = f.stat(follow_symlinks=False)
        return out

    def work_size_gb(self, unit_id, unit_meta):
        return SUBARU_VISIT_GB

    def products(self, root, unit_id, unit_meta):
        visit = unit_meta["visit"]
        return [
            root / unit_id / f"{visit}_stars.npz",
            root / unit_id / f"{visit}.npz",
            root / unit_id / "COMPLETE.json",
        ]

    def fetch_list(self, unit_id, unit_meta, images_dir, cfg, cert=stage_cadc.CERT):
        """Build ``{local_chip_path: vault_url}`` for all 104 science chips of a visit."""
        visit = int(unit_meta["visit"])
        folder = unit_meta.get("folder") or resolve_subaru_folder(visit, self.folders(cfg), cert)
        if not folder:
            return {}
        dest_dir = self.chips_dir(images_dir, unit_id)
        return {
            dest_dir / f"CORR-{visit:07d}-{chip:03d}.fits":
                f"{stage_cadc.VAULT}/{folder}/CORR-{visit:07d}-{chip:03d}.fits"
            for chip in range(SUBARU_N_CHIPS)
        }

    def stage_unit(self, unit_id, unit_meta, images_dir, cfg, cert=stage_cadc.CERT,
                   connections=stage_cadc.CONNECTIONS):
        """Fetch all available science chips of one Subaru visit into ``images/visits/<unit>``.

        Absent archive chips (HTTP 404, e.g. chip 9, and chips 21/33 on later visits)
        are allowed; any non-404 error or zero fetched chips fails with ``REFUSED``.
        """
        stage_cadc.check_certificate(cert)
        files = self.fetch_list(unit_id, unit_meta, images_dir, cfg, cert)
        if not files:
            print(f"[refused] {unit_id}: not found in {self.folders(cfg)}", flush=True)
            sys.exit(stage_cadc.REFUSED)
        held = stage_cadc.held_dirs(cfg.get("inputs") or {})
        for dest in files:
            if not dest.is_file():
                source = next((p for d in held if (p := Path(d) / dest.name).is_file()), None)
                if source:
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    with contextlib.suppress(FileExistsError):
                        dest.symlink_to(source)
        refused = stage_cadc.fetch(files, cert, connections, skip_hdu=3)
        fatal = {p: r for p, r in refused.items() if r != _ABSENT_REASON}
        present = [p for p in files if p.is_file()]
        if fatal or not present:
            detail = ", ".join(f"{p.name}: {r}" for p, r in sorted(fatal.items())) or "no chips fetched"
            print(f"sp stage: {unit_id} failed: {detail}", file=sys.stderr)
            sys.exit(stage_cadc.REFUSED)
        print(
            f"[stage] complete: {unit_id} ({unit_meta['band']}): "
            f"{len(present)} chips ({len(refused)} absent in archive)",
            flush=True,
        )

    def run_unit(self, unit_cfg_path, threads=None):
        """Run ``python -m shapepipe.utilities.hsc_visit`` for one visit inside the container.

        Writes ``<visit>_stars.npz``, ``<visit>.npz``, flat links under
        ``<campaign_root>/{psf,stars}/``, ``STATUS.json``, and ``COMPLETE.json`` last.
        """
        unit_cfg = run_config.load(REPO / "workflow" / "config.yaml", unit_cfg_path)
        out_dir = Path(unit_cfg["outputs"]["products_dir"])
        campaign_root = out_dir.parent
        meta = json.loads((out_dir / "visit.json").read_text())
        visit, band, unit_id = int(meta["visit"]), meta["band"], out_dir.name
        images_dir = Path(unit_cfg["outputs"]["run_dir"]) / "images"
        chips_dir = self.chips_dir(images_dir, unit_id)
        gaia = Path(self.gaia_path(unit_cfg))
        out_psf = out_dir / f"{visit}.npz"
        out_stars = out_dir / f"{visit}_stars.npz"
        n_threads = int(
            threads
            or (unit_cfg.get("stream") or {}).get("threads")
            or len(os.sched_getaffinity(0))
        )
        img = os.environ.get("SP_JOB_IMAGE") or container.image(unit_cfg)
        tmp_base = Path(os.environ.get("SLURM_TMPDIR") or "/tmp")
        slot_tmp = tmp_base / f"sp-visit-{os.getpid()}-{unit_id}"
        jax_cache = tmp_base / f"sp-jax-cache-{os.environ.get('SLURM_JOB_ID', os.getpid())}"
        slot_tmp.mkdir(parents=True, exist_ok=True)
        jax_cache.mkdir(parents=True, exist_ok=True)
        extra_binds = ",".join(dict.fromkeys(str(p) for p in (
            REPO / "src", slot_tmp, jax_cache, chips_dir, out_dir, gaia.parent,
        )))
        cmd = [
            "apptainer", "exec",
            *container.apptainer_args(unit_cfg),
            "--bind", extra_binds,
            "--env", f"TMPDIR={slot_tmp}",
            "--env", f"MPLCONFIGDIR={slot_tmp}",
            "--env", f"NUMBA_CACHE_DIR={slot_tmp}",
            "--env", f"XDG_CACHE_HOME={slot_tmp}",
            "--env", f"XDG_CONFIG_HOME={slot_tmp}",
            "--env", f"ASTROPY_CACHE_DIR={slot_tmp}",
            "--env", f"JAX_COMPILATION_CACHE_DIR={jax_cache}",
            "--env", f"SP_JAX_CACHE_DIR={jax_cache}",
            "--env", "JAX_PLATFORMS=cpu",
            "--env", "OPENBLAS_NUM_THREADS=1",
            "--env", "MKL_NUM_THREADS=1",
            "--env", "NUMBA_NUM_THREADS=1",
            "--env", "PYTHONUNBUFFERED=1",
            "--env", "PYTHONNOUSERSITE=1",
            "--env", "HDF5_USE_FILE_LOCKING=FALSE",
            img,
            "python3", "-m", "shapepipe.utilities.hsc_visit",
            "--band", band,
            "--visit", str(visit),
            "--chips-dir", str(chips_dir),
            "--gaia", str(gaia),
            "--out-psf", str(out_psf),
            "--out-stars", str(out_stars),
            "--threads", str(n_threads),
        ]
        log_dir = out_dir / "logs"
        log_dir.mkdir(parents=True, exist_ok=True)
        log_path = log_dir / f"visit-{os.environ.get('SLURM_JOB_ID', os.getpid())}.log"
        run_env = {
            **os.environ,
            "TMPDIR": str(slot_tmp),
            "APPTAINER_TMPDIR": str(slot_tmp),
            "APPTAINER_CACHEDIR": str(slot_tmp),
            "XDG_CACHE_HOME": str(slot_tmp),
        }
        t0 = time.time()
        try:
            with open(log_path, "w") as log:
                res = subprocess.run(
                    cmd, cwd=str(slot_tmp), env=run_env,
                    stdout=log, stderr=subprocess.STDOUT,
                )
        finally:
            shutil.rmtree(slot_tmp, ignore_errors=True)
        elapsed = round(time.time() - t0, 2)
        ok = (
            res.returncode == 0
            and out_psf.is_file() and out_psf.stat().st_size > 0
            and out_stars.is_file() and out_stars.stat().st_size > 0
        )
        status = {
            "unit": unit_id,
            "visit": visit,
            "band": band,
            "exit_code": res.returncode if ok else (res.returncode or 1),
            "seconds": elapsed,
            "cores": n_threads,
            "node": os.environ.get("SLURMD_NODENAME") or socket.gethostname(),
            "job": os.environ.get("SLURM_JOB_ID"),
            "head": _git_head(),
            "psf_bytes": out_psf.stat().st_size if out_psf.is_file() else 0,
            "stars_bytes": out_stars.stat().st_size if out_stars.is_file() else 0,
            "at": _now(),
        }
        _write_json(out_dir / "STATUS.json", status)
        if ok:
            _link_or_symlink(out_psf, campaign_root / "psf" / out_psf.name)
            _link_or_symlink(out_stars, campaign_root / "stars" / out_stars.name)
            _write_json(out_dir / "COMPLETE.json", status)
            return 0
        return status["exit_code"]


REGISTRY = {
    TilesKind.name: TilesKind(),
    SubaruVisitKind.name: SubaruVisitKind(),
}


def get(cfg):
    """Return the registered ``ExposureKind`` for a resolved run config."""
    name = (cfg.get("stream") or {}).get("kind") or TilesKind.name
    if name not in REGISTRY:
        sys.exit(
            f"sp: unknown stream.kind={name!r}; expected one of {', '.join(sorted(REGISTRY))}"
        )
    return REGISTRY[name]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = p.add_subparsers(dest="verb", required=True)

    p_list = sub.add_parser("list-visits", help="Discover Subaru visits from CADC vault")
    p_list.add_argument("--band", required=True, choices=sorted(SUBARU_BAND_FOLDERS))
    p_list.add_argument("--out", required=True, type=Path)
    p_list.add_argument("--folders", default=None, help="Comma-separated vault folders")
    p_list.add_argument("--min-chips", type=int, default=1)
    p_list.add_argument(
        "--footprint", default=None, type=Path,
        help="UNIONS footprint visit list (.txt) or coadd chipmap (.npz) to filter archive visits",
    )

    p_run = sub.add_parser("run-unit", help="Run one non-tile stream unit inside the container")
    p_run.add_argument("unit_config")
    p_run.add_argument("--threads", type=int, default=None)

    a = p.parse_args(argv)
    if a.verb == "list-visits":
        folders = a.folders.split(",") if a.folders else None
        if a.footprint is not None:
            allowed = load_visit_allowlist(a.footprint)
            all_rows = discover_subaru_visits(a.band, folders, min_chips=a.min_chips)
            rows = [r for r in all_rows if r[0] in allowed]
            dropped = len(all_rows) - len(rows)
            missing = len(allowed - {r[0] for r in rows})
            write_visit_list(a.out, rows)
            print(
                f"[list-visits] {a.band}: {len(rows)} visits -> {a.out} "
                f"(dropped {dropped} outside footprint; {missing} footprint visits absent from archive)",
                flush=True,
            )
        else:
            rows = discover_subaru_visits(a.band, folders, min_chips=a.min_chips)
            write_visit_list(a.out, rows)
            print(f"[list-visits] {a.band}: {len(rows)} visits -> {a.out}", flush=True)
        return 0
    if a.verb == "run-unit":
        cfg = run_config.load(REPO / "workflow" / "config.yaml", a.unit_config)
        kind = get(cfg)
        if not hasattr(kind, "run_unit"):
            sys.exit(f"sp: stream.kind={kind.name!r} does not use run-unit")
        return kind.run_unit(a.unit_config, threads=a.threads)
    return 2


if __name__ == "__main__":
    sys.exit(main())
