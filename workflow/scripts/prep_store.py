#!/usr/bin/env python3
"""Shared prepared-exposure store for two-phase CPU->GPU campaigns.

When a campaign decouples CPU-only exposure preparation (`phase: prep` or `auto`)
from GPU tile compute (`phase: tile`), each prepared exposure is archived once
under `<run_dir>/prepared_exp/exp/<prefix>/<exp>.tar.<ext>` so neighboring shards
reuse shared exposures without recomputing `exp_split`, `exp_weightmask`, or
`exp_psf`, and GPU jobs unpack only the ready exposures straight onto
`$SLURM_TMPDIR` and run tiles immediately.
"""

from concurrent.futures import ThreadPoolExecutor
import os
import shutil
import subprocess
import time
from pathlib import Path

_EXTS = (".tar.zst", ".tar.lz4", ".tar")

# Exposure subdirectories read by downstream tile rules and run_report.
_EXP_REL_DIRS = (
    "manifests",
    "logs",
    "output/run_sp_exp_Sp/split_exp_runner/output",
    "output/run_sp_exp_Wm/weightmask_runner/output",
    "output/run_sp_exp_SxSePsf/detection_runner/output",
    "output/run_sp_exp_SxSePsf/psfex_runner/output",
    "output/run_sp_exp_SxSePsf/psfex_reg_runner/output",
)


def _compressor():
    """Select the fastest available host archive compressor."""
    if shutil.which("zstd"):
        return ".tar.zst", ["zstd", "-1", "-T2", "-q"], ["zstd", "-d", "-T2", "-q"]
    if shutil.which("lz4"):
        return ".tar.lz4", ["lz4", "-1", "-q"], ["lz4", "-d", "-q"]
    return ".tar", None, None


def find_exp_archive(store: Path, exp: str) -> Path | None:
    """Return an existing prepared archive for ``exp``, or None."""
    d = store / "exp" / exp[:2]
    for ext in _EXTS:
        p = d / f"{exp}{ext}"
        if p.is_file():
            return p
    return None


def _pack_one(store: Path, local: Path, exp: str) -> bool:
    """Atomically archive one exposure's outputs into ``store`` if not present."""
    if find_exp_archive(store, exp) is not None:
        return False
    ext, comp, _ = _compressor()
    dest_dir = store / "exp" / exp[:2]
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest = dest_dir / f"{exp}{ext}"
    part = dest_dir / f".part.{exp}.{os.getpid()}{ext}"

    sh = exp[:2]
    rels = []
    for sub in _EXP_REL_DIRS:
        rel = Path("work/exp") / sh / exp / sub
        if (local / rel).exists():
            rels.append(str(rel))
    prod_rel = Path("products/exp") / sh / exp
    if (local / prod_rel).exists():
        rels.append(str(prod_rel))
    if not rels:
        raise FileNotFoundError(f"prep_store: no prepared files for exposure {exp} in {local}")

    try:
        if comp is None:
            subprocess.run(
                ["tar", "-cf", str(part), "-C", str(local), *rels],
                check=True,
            )
        else:
            with open(part, "wb") as out:
                tar = subprocess.Popen(
                    ["tar", "-cf", "-", "-C", str(local), *rels],
                    stdout=subprocess.PIPE,
                )
                enc = subprocess.Popen(comp, stdin=tar.stdout, stdout=out)
                tar.stdout.close()
                rc_enc = enc.wait()
                rc_tar = tar.wait()
                if rc_tar != 0 or rc_enc != 0:
                    raise subprocess.CalledProcessError(rc_tar or rc_enc, comp)
        os.replace(part, dest)
    except BaseException:
        part.unlink(missing_ok=True)
        raise
    return True


def _unpack_one(archive: Path, local: Path, exp: str, full: bool) -> None:
    """Extract one exposure archive into ``local`` (full tree or metadata-only)."""
    name = archive.name
    if name.endswith(".tar.zst"):
        decomp = ["zstd", "-d", "-T2", "-q"]
    elif name.endswith(".tar.lz4"):
        decomp = ["lz4", "-d", "-q"]
    else:
        decomp = None

    sh = exp[:2]
    members = [] if full else [
        f"work/exp/{sh}/{exp}/manifests",
        f"work/exp/{sh}/{exp}/logs",
        f"products/exp/{sh}/{exp}",
    ]
    tar_cmd = ["tar", "-xf", "-" if decomp else str(archive), "-C", str(local), *members]
    if decomp is None:
        subprocess.run(tar_cmd, check=True)
    else:
        with open(archive, "rb") as src:
            dec = subprocess.Popen(decomp, stdin=src, stdout=subprocess.PIPE)
            tar = subprocess.Popen(tar_cmd, stdin=dec.stdout)
            dec.stdout.close()
            rc_tar = tar.wait()
            rc_dec = dec.wait()
            if rc_dec != 0 or rc_tar != 0:
                raise subprocess.CalledProcessError(rc_dec or rc_tar, tar_cmd)


def touch_exp_mtimes(local: Path, exps: list[str], t_base: float | None = None) -> float:
    """Ensure causal non-decreasing mtimes across restored exposure manifests."""
    t0 = (time.time() - 10.0) if t_base is None else t_base
    order = (
        ("work", "manifests/exp_get_images.json"),
        ("work", "manifests/exp_split.json"),
        ("work", "manifests/exp_weightmask.json"),
        ("work", "manifests/exp_psf.json"),
        ("products", "manifests/exp_persist.json"),
        ("products", "manifests/exp_maps.json"),
        ("products", "maps/maps-{exp}.hsp"),
    )
    for exp in exps:
        sh = exp[:2]
        for step, (root_name, rel_tpl) in enumerate(order):
            p = local / root_name / "exp" / sh / exp / rel_tpl.format(exp=exp)
            if p.exists():
                ts = t0 + step * 0.1
                os.utime(p, (ts, ts))
    return t0 + len(order) * 0.1


def save_exposures(store: Path, local: Path, exps: list[str], max_workers: int = 8) -> int:
    """Archive all newly prepared exposures of ``exps`` into ``store`` in parallel."""
    missing = [e for e in exps if find_exp_archive(store, e) is None]
    if not missing:
        return 0
    workers = min(max(1, max_workers), len(missing))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(lambda e: _pack_one(store, local, e), missing))
    return sum(results)


def restore_exposures(
    store: Path, local: Path, exps: list[str], *, full: bool = True, max_workers: int = 8
) -> list[str]:
    """Unpack every exposure of ``exps`` available in ``store`` into ``local``.

    Returns the list of restored exposure IDs.
    """
    avail = [(e, p) for e in exps if (p := find_exp_archive(store, e)) is not None]
    if not avail:
        return []
    workers = min(max(1, max_workers), len(avail))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(lambda ep: _unpack_one(ep[1], local, ep[0], full), avail))
    restored = [e for e, _ in avail]
    touch_exp_mtimes(local, restored)
    return restored


def save_shard_meta(store: Path, local: Path, shard: str) -> Path:
    """Atomically save a shard's Pass-1 manifests, index, starcat, and exposure maps."""
    shards_dir = store / "shards"
    shards_dir.mkdir(parents=True, exist_ok=True)
    dest = shards_dir / shard
    part = shards_dir / f".part.{shard}.{os.getpid()}"
    shutil.rmtree(part, ignore_errors=True)
    part.mkdir(parents=True)

    def _copy(rel: Path):
        src = local / rel
        if not src.exists():
            return
        dst = part / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        if src.is_dir():
            shutil.copytree(src, dst)
        else:
            shutil.copy2(src, dst)

    # Tile Pass-1 outputs (exp_numbers + tile_find_exposures manifest/log).
    tiles_root = local / "work" / "tiles"
    if tiles_root.is_dir():
        for p in tiles_root.glob("*/*"):
            rel = p.relative_to(local)
            _copy(rel / "output" / "run_sp_tile_Fe")
            _copy(rel / "manifests" / "tile_find_exposures.json")
            _copy(rel / "logs" / "tile_find_exposures.json")

    _copy(Path("products/index/run_index.sqlite"))
    for p in (local / "products").glob("*"):
        if p.is_file():
            _copy(p.relative_to(local))

    shutil.rmtree(dest, ignore_errors=True)
    os.replace(part, dest)
    return dest


def restore_shard_meta(store: Path, local: Path, shard: str) -> bool:
    """Restore a shard's Pass-1 metadata and merged exposure products into ``local``."""
    src = store / "shards" / shard
    if not src.is_dir():
        return False
    for p in src.rglob("*"):
        if p.is_file():
            dst = local / p.relative_to(src)
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(p, dst)
    # Keep merged campaign-level exposure products newer than per-exposure maps.
    ts = time.time() - 1.0
    for p in (local / "products").glob("*"):
        if p.is_file():
            os.utime(p, (ts, ts))
    return True


def prune_unused(store: Path, needed_exps: set[str], active_shards: set[str]) -> None:
    """Delete prepared archives and shard metadata no longer needed by any active shard."""
    exp_root = store / "exp"
    if exp_root.is_dir():
        for prefix_dir in exp_root.iterdir():
            if not prefix_dir.is_dir():
                continue
            for p in prefix_dir.iterdir():
                if not p.is_file():
                    continue
                if p.name.startswith(".part."):
                    parts = p.name.split(".", 3)
                    exp_id = parts[2] if len(parts) > 2 else ""
                elif p.name.startswith("."):
                    continue
                else:
                    exp_id = p.name.split(".", 1)[0]
                if exp_id and exp_id not in needed_exps:
                    p.unlink(missing_ok=True)
    shards_root = store / "shards"
    if shards_root.is_dir():
        for p in shards_root.iterdir():
            if p.name.startswith(".part."):
                parts = p.name.split(".", 3)
                shard_id = parts[2] if len(parts) > 2 else ""
            elif p.name.startswith("."):
                continue
            else:
                shard_id = p.name
            if shard_id and shard_id not in active_shards:
                shutil.rmtree(p, ignore_errors=True)
