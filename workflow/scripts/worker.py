#!/usr/bin/env python3
"""Pull-worker execution model for ShapePipe (`sp work`).

Generic CPU or GPU workers of any core count and duration pull ready units from
one shared campaign directory using atomic POSIX claim files (write-temp +
hard-link, safe on NFSv3/v4 and Lustre, no daemon, no shared-filesystem SQLite
locking, works on offline compute nodes).

Single source of truth
----------------------
Every stage's inputs, outputs, environment variables, INI rewrites, and
completeness verdicts remain defined once in ``workflow/Snakefile`` and
``workflow/rules/*.smk``.  ``worker.py`` never restates stage commands; each
claimed unit invokes Snakemake locally on ``$SLURM_TMPDIR`` with
``SP_PHASE=passthrough`` and ``--allowed-rules`` pinned to that unit's rules.

Units of work and two-tier state
--------------------------------
  1. ``exp_prep:<exp>``       exp_get_images -> exp_split -> [exp_weightmask]
                              -> exp_psf -> [exp_persist -> exp_maps].
                              Durable PSF/maps publish straight to products_dir;
                              minimal pixel planes publish atomically to
                              run_dir/exp_cache/ and stay warm locally until all
                              consuming tiles finalize.
  2. ``tile_detect:<tile>``   tile prepare + forest + merge_headers + detect.
                              Publishes sexcat, segmentation, and WCS headers to
                              run_dir/tiles/.
  3. ``tile_tractor:<tile>``  multi-band Tractor photometry (+ fused or separate
                              frostz).  Publishes durable Parquets straight to
                              products_dir and syncs stage dirs to run_dir/tiles/.
  4. ``tile_vignets:<tile>``  PSF interpolation + postage stamps + ngmix chunk
                              split on $SLURM_TMPDIR/tile-store.  Stays purely
                              node-local when CPU-only; stages stamps to
                              run_dir/stamps/ only when GPU workers serve ngmix.
  5. ``tile_ngmix:<t>:<k>``   one single-core CPU Numba chunk (or whole-tile GPU
                              feeder via gpu_servers.py).  Publishes ~3 MB chunk
                              dir + manifest durably to run_dir/tiles/.
  6. ``tile_finalize:<tile>`` tile_merge_cats -> tile_make_cat.  Publishes
                              durable final_cat-<tile>.hdf5 + tile_make_cat.json
                              straight to products_dir, deletes tile
                              intermediates, and reclaims finished exp_cache
                              entries.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import errno
import hashlib
import json
import os
import re
import resource
import shutil
import signal
import socket
import sqlite3
import subprocess
import sys
import threading
import time
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import yaml

HERE = Path(__file__).resolve().parent
WORKFLOW_DIR = HERE.parent
REPO = WORKFLOW_DIR.parent
sys.path.insert(0, str(HERE))

import allocation as _alloc  # noqa: E402
import build_index  # noqa: E402
import container as _container  # noqa: E402
import gpu_servers  # noqa: E402
import run_config  # noqa: E402

SCHEMA_VERSION = 2

# Default per-unit resource claims on CPU (measured on Candide EPYC 9335 and
# Alliance Fir/Nibi).  Threads stay capped to claimed cores.
UNIT_SPECS: dict[str, tuple[int, float]] = {
    "exp_prep": (4, 6.0),
    "tile_detect": (2, 8.0),
    "tile_tractor": (8, 16.0),
    "tile_vignets": (4, 16.0),
    "tile_ngmix": (1, 1.5),
    "tile_finalize": (4, 8.0),
}

# Lower number = higher scheduling priority (drain finished tiles first).
UNIT_PRIORITY: dict[str, int] = {
    "tile_finalize": 0,
    "tile_ngmix": 1,
    "tile_vignets": 2,
    "tile_tractor": 3,
    "tile_detect": 4,
    "exp_prep": 5,
}

# Rules each unit is allowed to execute inside workflow/Snakefile.
UNIT_RULES: dict[str, tuple[str, ...]] = {
    "exp_prep": (
        "exp_get_images",
        "exp_split",
        "exp_weightmask",
        "exp_psf",
        "exp_persist",
        "exp_maps",
    ),
    "tile_detect": (
        "tile_get_images",
        "tile_uncompress",
        "tile_find_exposures",
        "tile_exp_forest",
        "tile_merge_headers",
        "tile_gaia_stars",
        "tile_get_catalogue",
        "tile_detect",
    ),
    "tile_tractor": ("tile_tractor", "tile_frostz"),
    "tile_vignets": ("tile_exp_forest", "tile_vignets"),
    "tile_ngmix": ("tile_ngmix", "tile_genshear"),
    "tile_finalize": ("tile_merge_cats", "tile_make_cat"),
    "campaign_finalize": ("star_cat_merge", "exposure_maps", "final_cat_merge"),
}

# Default exposure-cache and active-tile soft bounds.
DEFAULT_SOFT_EXP_CAP = 36
DEFAULT_MAX_ACTIVE_TILES = 16
DEFAULT_STALE_SECONDS = 180.0
DEFAULT_HEARTBEAT_SECONDS = 20.0
DEFAULT_POLL_SECONDS = 1.5
MAX_TASK_RETRIES = 2


# ---------------------------------------------------------------------------
# Filesystem & atomic POSIX primitives
# ---------------------------------------------------------------------------


def read_tiles(path: str | Path) -> list[str]:
    """Read deduplicated tile IDs from ``path`` (stdlib-only, no numpy on host)."""
    seen: set[str] = set()
    tiles: list[str] = []
    for raw in Path(path).read_text().splitlines():
        line = raw.split("#", 1)[0].strip()
        if line and line not in seen:
            seen.add(line)
            tiles.append(line)
    return tiles


def now_iso() -> str:
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def atomic_write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f".{path.name}.{os.getpid()}.{threading.get_ident()}.tmp"
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    os.replace(tmp, path)


def safe_read_json(path: Path) -> Any | None:
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return None


def atomic_create_exclusive(path: Path, payload: bytes) -> bool:
    """Atomically create ``path`` containing ``payload`` iff it does not exist.

    Uses write-temp + ``os.link`` + ``os.unlink`` so concurrent readers on
    NFSv3/v4 or Lustre never observe a half-written 0-byte claim file.  Falls
    back to ``O_CREAT | O_EXCL`` only on filesystems without hard links.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f".{path.name}.{os.getpid()}.{threading.get_ident()}.tmp"
    try:
        tmp.write_bytes(payload)
        try:
            os.link(tmp, path)
            return True
        except FileExistsError:
            return False
        except OSError as exc:
            if exc.errno not in (errno.EPERM, errno.EXDEV, errno.ENOTSUP, errno.EOPNOTSUPP):
                raise
    finally:
        tmp.unlink(missing_ok=True)

    # Hard-link fallback for exotic filesystems.
    try:
        fd = os.open(str(path), os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
    except FileExistsError:
        return False
    with os.fdopen(fd, "wb") as handle:
        handle.write(payload)
    return True


def copy_file_atomic(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.parent / f".{dst.name}.{os.getpid()}.{threading.get_ident()}.tmp"
    try:
        shutil.copy2(src, tmp)
        os.replace(tmp, dst)
    except Exception:
        tmp.unlink(missing_ok=True)
        raise


def publish_dir_atomic(
    src: Path,
    dst: Path,
    *,
    ignore=None,
    replace_existing: bool = False,
) -> None:
    """Publish directory ``src`` to ``dst`` via temp dir + atomic rename."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and not replace_existing:
        return
    tmp = dst.parent / f".{dst.name}.{os.getpid()}.{threading.get_ident()}.tmp"
    shutil.rmtree(tmp, ignore_errors=True)
    try:
        shutil.copytree(src, tmp, symlinks=True, ignore=ignore)
        if replace_existing and dst.exists():
            old = dst.parent / f".{dst.name}.{os.getpid()}.{threading.get_ident()}.old"
            shutil.rmtree(old, ignore_errors=True)
            try:
                os.rename(dst, old)
            except FileNotFoundError:
                old = None
            try:
                os.rename(tmp, dst)
            except OSError:
                if old is not None and old.exists() and not dst.exists():
                    os.rename(old, dst)
                raise
            finally:
                if old is not None:
                    shutil.rmtree(old, ignore_errors=True)
        else:
            try:
                os.rename(tmp, dst)
            except OSError as exc:
                if exc.errno in (errno.ENOTEMPTY, errno.EEXIST) and dst.exists():
                    shutil.rmtree(tmp, ignore_errors=True)
                    return
                raise
    except Exception:
        shutil.rmtree(tmp, ignore_errors=True)
        raise


def copy_tree_into(src: Path, dst: Path, *, ignore=None) -> None:
    """Copy files from ``src`` into ``dst`` without removing unrelated siblings."""
    if not src.exists():
        return
    dst.mkdir(parents=True, exist_ok=True)
    for root, dirs, files in os.walk(src):
        rel = Path(root).relative_to(src)
        if ignore is not None:
            ignored = set(ignore(root, dirs + files))
            dirs[:] = [d for d in dirs if d not in ignored]
            files = [f for f in files if f not in ignored]
        target_dir = dst / rel
        target_dir.mkdir(parents=True, exist_ok=True)
        for fname in files:
            sfile = Path(root) / fname
            dfile = target_dir / fname
            if sfile.is_symlink():
                if dfile.is_symlink() or dfile.exists():
                    dfile.unlink()
                dfile.symlink_to(os.readlink(sfile))
            elif not dfile.exists():
                copy_file_atomic(sfile, dfile)


def flag(value: Any, default: bool = False) -> bool:
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        return value.strip().lower() in ("1", "true", "yes", "on")
    return bool(value)


def normalize_monotonic_mtimes(paths: list[Path]) -> None:
    """Ensure existing paths have non-decreasing mtimes along a stage chain."""
    prev = 0.0
    for p in paths:
        if not p.exists():
            continue
        st = p.stat()
        mtime = st.st_mtime
        if mtime < prev:
            new_t = prev + 0.01
            os.utime(p, (new_t, new_t))
            prev = new_t
        else:
            prev = mtime


# ---------------------------------------------------------------------------
# Wavefront tile ordering & campaign graph
# ---------------------------------------------------------------------------


def wavefront_tile_order(
    tiles: list[str], tile_to_exps: dict[str, list[str]]
) -> list[str]:
    """Order tiles to minimize live exposure cutwidth (greedy frontier).

    Starts from the tile with the fewest exposures, then repeatedly picks the
    unvisited tile adding the fewest unseen exposures (breaking ties by most
    shared already-open exposures, then smallest exposure count).
    """
    if len(tiles) <= 1:
        return list(tiles)
    exp_sets = {t: set(tile_to_exps.get(t, ())) for t in tiles}
    remaining = set(tiles)
    first = min(tiles, key=lambda t: (len(exp_sets[t]), t))
    order = [first]
    remaining.remove(first)
    opened = set(exp_sets[first])
    while remaining:
        nxt = min(
            remaining,
            key=lambda t: (
                len(exp_sets[t] - opened),
                -len(exp_sets[t] & opened),
                len(exp_sets[t]),
                t,
            ),
        )
        order.append(nxt)
        remaining.remove(nxt)
        opened |= exp_sets[nxt]
    return order


def choose_ngmix_chunks(cfg: dict[str, Any], worker_cpus: int) -> int:
    """Pick a stable campaign chunk count that saturates CPU workers.

    Honors an explicit ``ngmix_chunks`` in the user's run config when provided
    (otherwise scales with worker width, bounded to [12, 32] on CPU Numba so
    both a single tile and multi-tile campaigns saturate cores with <4% JIT
    overhead).
    """
    explicit = cfg.get("_explicit_ngmix_chunks")
    if explicit is not None:
        return max(1, int(explicit))
    backend = str(cfg.get("ngmix_backend") or "stock").strip().lower()
    if backend == "jax":
        return int(cfg.get("ngmix_chunks") or 8)
    return max(12, min(32, max(12, int(worker_cpus))))


@dataclass
class CampaignGraph:
    """Static tile <-> exposure dependency graph plus deadlock-free wavefront."""

    tiles: list[str]
    tile_to_exps: dict[str, list[str]]
    exp_names: dict[str, str]
    ngmix_chunks: int
    exp_to_tiles: dict[str, list[str]] = field(init=False)
    tile_rank: dict[str, int] = field(init=False)

    def __post_init__(self) -> None:
        self.tiles = wavefront_tile_order(self.tiles, self.tile_to_exps)
        self.tile_rank = {t: i for i, t in enumerate(self.tiles)}
        e2t: dict[str, list[str]] = {}
        for t in self.tiles:
            for e in self.tile_to_exps.get(t, ()):
                e2t.setdefault(e, []).append(t)
        self.exp_to_tiles = e2t

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": SCHEMA_VERSION,
            "tiles": self.tiles,
            "tile_to_exps": self.tile_to_exps,
            "exp_names": self.exp_names,
            "ngmix_chunks": self.ngmix_chunks,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> CampaignGraph:
        return cls(
            tiles=list(data["tiles"]),
            tile_to_exps={k: list(v) for k, v in data["tile_to_exps"].items()},
            exp_names=dict(data["exp_names"]),
            ngmix_chunks=int(data["ngmix_chunks"]),
        )

    @classmethod
    def from_index_db(
        cls, tiles: list[str], index_db: Path, ngmix_chunks: int
    ) -> CampaignGraph:
        con = sqlite3.connect(index_db, timeout=60)
        try:
            exp_names = dict(con.execute("SELECT exp_id, name FROM exposures"))
            tile_to_exps: dict[str, list[str]] = {}
            for t, e in con.execute(
                "SELECT tile_id, exp_id FROM tile_exposures ORDER BY rowid"
            ):
                tile_to_exps.setdefault(t, []).append(e)
        finally:
            con.close()
        ready = [t for t in tiles if tile_to_exps.get(t)]
        filtered = {t: tile_to_exps[t] for t in ready}
        used_exps = {e for exps in filtered.values() for e in exps}
        return cls(
            tiles=ready,
            tile_to_exps=filtered,
            exp_names={e: exp_names[e] for e in used_exps if e in exp_names},
            ngmix_chunks=ngmix_chunks,
        )

    def admitted_window(
        self,
        done_tiles: set[str],
        started_tiles: set[str],
        done_exps: set[str],
        claimed_exps: set[str],
        *,
        soft_exp_cap: int = DEFAULT_SOFT_EXP_CAP,
        max_active_tiles: int = DEFAULT_MAX_ACTIVE_TILES,
    ) -> tuple[list[str], set[str]]:
        """Deadlock-free wavefront admission.

        Every already-started unfinished tile is always admitted together with
        ALL of its exposures so no tile in flight can ever starve.  New tiles
        are admitted in wavefront order while the live exposure footprint stays
        within ``soft_exp_cap`` and active tiles stay within ``max_active_tiles``
        (always admitting at least one unfinished tile when any remain).
        """
        admitted: list[str] = []
        admitted_set: set[str] = set()
        admitted_exps: set[str] = set()

        # Live exposures already occupying cache for unfinished tiles.
        live_cached: set[str] = set()
        for e, consumers in self.exp_to_tiles.items():
            if (e in done_exps or e in claimed_exps) and any(
                t not in done_tiles for t in consumers
            ):
                live_cached.add(e)

        # 1. Always keep every started unfinished tile and all its exposures.
        for t in self.tiles:
            if t not in done_tiles and t in started_tiles:
                admitted.append(t)
                admitted_set.add(t)
                admitted_exps.update(self.tile_to_exps.get(t, ()))

        # 2. Admit new tiles in wavefront order within soft bounds.
        for t in self.tiles:
            if t in done_tiles or t in admitted_set:
                continue
            if len(admitted) >= max(1, max_active_tiles):
                break
            texps = set(self.tile_to_exps.get(t, ()))
            projected = live_cached | admitted_exps | texps
            if len(admitted) == 0 or len(projected) <= max(1, soft_exp_cap):
                admitted.append(t)
                admitted_set.add(t)
                admitted_exps |= texps

        return admitted, admitted_exps


# ---------------------------------------------------------------------------
# Shared POSIX queue store (claims, done, failures, heartbeats, telemetry)
# ---------------------------------------------------------------------------


def task_filename(task_id: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "__", task_id) + ".json"


class QueueStore:
    """Shared-filesystem state under ``<run_dir>/queue/`` (NFS/Lustre safe)."""

    def __init__(self, queue_dir: Path, stale_seconds: float = DEFAULT_STALE_SECONDS):
        self.root = queue_dir
        self.claims_dir = queue_dir / "claims"
        self.done_dir = queue_dir / "done"
        self.failed_dir = queue_dir / "failed"
        self.workers_dir = queue_dir / "workers"
        self.owners_dir = queue_dir / "owners"
        self.telemetry_path = queue_dir / "telemetry.jsonl"
        self.stale_seconds = stale_seconds
        for d in (
            self.root,
            self.claims_dir,
            self.done_dir,
            self.failed_dir,
            self.workers_dir,
            self.owners_dir,
        ):
            d.mkdir(parents=True, exist_ok=True)

    # --- heartbeats ---------------------------------------------------------

    def write_heartbeat(self, worker_id: str, info: dict[str, Any]) -> None:
        payload = {**info, "worker_id": worker_id, "ts": time.time(), "at": now_iso()}
        atomic_write_json(self.workers_dir / f"{worker_id}.json", payload)

    def remove_heartbeat(self, worker_id: str) -> None:
        (self.workers_dir / f"{worker_id}.json").unlink(missing_ok=True)

    def live_workers(self) -> dict[str, dict[str, Any]]:
        now = time.time()
        live: dict[str, dict[str, Any]] = {}
        for p in self.workers_dir.glob("*.json"):
            data = safe_read_json(p)
            if not isinstance(data, dict):
                continue
            ts = float(data.get("ts") or 0.0)
            if now - ts <= self.stale_seconds:
                live[data.get("worker_id") or p.stem] = data
        return live

    def active_gpu_stages(self) -> set[str]:
        stages: set[str] = set()
        for info in self.live_workers().values():
            if int(info.get("gpus") or 0) > 0:
                stages.update(info.get("gpu_stages") or ())
        return stages

    # --- scans --------------------------------------------------------------

    def _scan_dir(self, directory: Path) -> dict[str, dict[str, Any]]:
        out: dict[str, dict[str, Any]] = {}
        for p in directory.glob("*.json"):
            if p.name.startswith("."):
                continue
            data = safe_read_json(p)
            if isinstance(data, dict) and "task_id" in data:
                out[data["task_id"]] = data
        return out

    def scan_done(self) -> set[str]:
        return set(self._scan_dir(self.done_dir))

    def scan_claims(self) -> dict[str, dict[str, Any]]:
        return self._scan_dir(self.claims_dir)

    def scan_failures(self) -> dict[str, dict[str, Any]]:
        return self._scan_dir(self.failed_dir)

    def scan_owners(self) -> dict[str, str]:
        """Return ``{tile: worker_id}`` for live soft tile owners."""
        owners: dict[str, str] = {}
        for p in self.owners_dir.glob("*.json"):
            if p.name.startswith("."):
                continue
            data = safe_read_json(p)
            if isinstance(data, dict) and "tile" in data and "worker_id" in data:
                owners[str(data["tile"])] = str(data["worker_id"])
        return owners

    def set_tile_owner(self, tile: str, worker_id: str) -> None:
        atomic_write_json(
            self.owners_dir / task_filename(tile),
            {
                "tile": tile,
                "worker_id": worker_id,
                "host": socket.gethostname(),
                "pid": os.getpid(),
                "ts": time.time(),
            },
        )

    def release_tile_owner(self, tile: str, worker_id: str | None = None) -> None:
        p = self.owners_dir / task_filename(tile)
        if worker_id is not None:
            data = safe_read_json(p)
            if isinstance(data, dict) and data.get("worker_id") != worker_id:
                return
        p.unlink(missing_ok=True)

    # --- atomic claim / release / done / fail -------------------------------

    def try_claim(
        self, task_id: str, worker_id: str, extra: dict[str, Any] | None = None
    ) -> bool:
        done_path = self.done_dir / task_filename(task_id)
        if done_path.exists():
            return False
        claim_path = self.claims_dir / task_filename(task_id)
        payload = json.dumps(
            {
                "task_id": task_id,
                "worker_id": worker_id,
                "host": socket.gethostname(),
                "pid": os.getpid(),
                "ts": time.time(),
                "at": now_iso(),
                **(extra or {}),
            },
            sort_keys=True,
        ).encode()
        return atomic_create_exclusive(claim_path, payload)

    def release_claim(self, task_id: str, worker_id: str | None = None) -> None:
        claim_path = self.claims_dir / task_filename(task_id)
        if worker_id is not None:
            data = safe_read_json(claim_path)
            if isinstance(data, dict) and data.get("worker_id") != worker_id:
                return
        claim_path.unlink(missing_ok=True)

    def mark_done(
        self, task_id: str, worker_id: str, meta: dict[str, Any] | None = None
    ) -> None:
        atomic_write_json(
            self.done_dir / task_filename(task_id),
            {
                "task_id": task_id,
                "worker_id": worker_id,
                "ts": time.time(),
                "at": now_iso(),
                **(meta or {}),
            },
        )
        self.release_claim(task_id, worker_id)

    def mark_failed(self, task_id: str, worker_id: str, error: str) -> int:
        fail_path = self.failed_dir / task_filename(task_id)
        prev = safe_read_json(fail_path) or {}
        attempts = int(prev.get("attempts") or 0) + 1
        atomic_write_json(
            fail_path,
            {
                "task_id": task_id,
                "worker_id": worker_id,
                "attempts": attempts,
                "error": error[-2000:],
                "ts": time.time(),
                "at": now_iso(),
            },
        )
        self.release_claim(task_id, worker_id)
        return attempts

    # --- short-lived atomic lock (used by prepare and race-free reaping) ----

    def acquire_lock(self, name: str, worker_id: str, stale_s: float = 30.0) -> bool:
        lock_path = self.root / f"{name}.lock"
        payload = json.dumps(
            {
                "lock": name,
                "worker_id": worker_id,
                "host": socket.gethostname(),
                "pid": os.getpid(),
                "ts": time.time(),
            }
        ).encode()
        if atomic_create_exclusive(lock_path, payload):
            return True
        data = safe_read_json(lock_path)
        if isinstance(data, dict) and self._is_owner_dead(data, stale_s):
            lock_path.unlink(missing_ok=True)
            return atomic_create_exclusive(lock_path, payload)
        return False

    def release_lock(self, name: str, worker_id: str) -> None:
        lock_path = self.root / f"{name}.lock"
        data = safe_read_json(lock_path)
        if isinstance(data, dict) and data.get("worker_id") == worker_id:
            lock_path.unlink(missing_ok=True)

    # --- stale reaping (race-free under reap.lock) --------------------------

    def _is_owner_dead(
        self, record: dict[str, Any], stale_s: float | None = None
    ) -> bool:
        limit = self.stale_seconds if stale_s is None else stale_s
        now = time.time()
        wid = record.get("worker_id")
        hb = safe_read_json(self.workers_dir / f"{wid}.json") if wid else None
        if isinstance(hb, dict):
            hb_ts = float(hb.get("ts") or 0.0)
            if hb.get("host") == socket.gethostname():
                pid = int(hb.get("pid") or 0)
                if pid > 0 and not _pid_alive(pid):
                    return True
            return (now - hb_ts) > limit
        # No heartbeat file: check same-host PID and record timestamp.
        if record.get("host") == socket.gethostname():
            pid = int(record.get("pid") or 0)
            if pid > 0 and not _pid_alive(pid):
                return True
        ts = float(record.get("ts") or 0.0)
        return (now - ts) > limit

    def reap_stale(self, worker_id: str) -> list[str]:
        if not self.acquire_lock("reap", worker_id, stale_s=15.0):
            return []
        reaped: list[str] = []
        try:
            for p in list(self.claims_dir.glob("*.json")):
                if p.name.startswith("."):
                    continue
                data = safe_read_json(p)
                if not isinstance(data, dict):
                    continue
                if self._is_owner_dead(data):
                    p.unlink(missing_ok=True)
                    reaped.append(str(data.get("task_id") or p.stem))
            # Release soft tile owners belonging to dead workers.
            for p in list(self.owners_dir.glob("*.json")):
                if p.name.startswith("."):
                    continue
                data = safe_read_json(p)
                if isinstance(data, dict) and self._is_owner_dead(data):
                    p.unlink(missing_ok=True)
            # Prune stale heartbeat files.
            now = time.time()
            for p in list(self.workers_dir.glob("*.json")):
                data = safe_read_json(p)
                if not isinstance(data, dict):
                    continue
                if (now - float(data.get("ts") or 0.0)) > self.stale_seconds * 2:
                    p.unlink(missing_ok=True)
        finally:
            self.release_lock("reap", worker_id)
        return reaped

    def append_telemetry(self, record: dict[str, Any]) -> None:
        line = json.dumps(record, sort_keys=True) + "\n"
        with open(self.telemetry_path, "a") as fh:
            fh.write(line)


def _pid_alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
        return True
    except ProcessLookupError:
        return False
    except PermissionError:
        return True


# ---------------------------------------------------------------------------
# Pure ready-task planner (easy to unit-test independently)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ReadyTask:
    task_id: str
    kind: str
    key: str
    chunk: int | None
    priority: int
    sort_key: tuple[Any, ...]
    cpus: int
    mem_gb: float
    wants_gpu: bool = False


def plan_ready_tasks(
    graph: CampaignGraph,
    done: set[str],
    claimed: set[str],
    failures: dict[str, dict[str, Any]],
    *,
    has_tractor: bool,
    has_frostz_separate: bool,
    worker_cpus: int,
    worker_gpus: int,
    gpu_stages: set[str],
    active_gpu_stages: set[str],
    local_exps: set[str],
    local_tiles_vignets: set[str],
    worker_id: str = "",
    tile_owners: dict[str, str] | None = None,
    soft_exp_cap: int = DEFAULT_SOFT_EXP_CAP,
    max_active_tiles: int = DEFAULT_MAX_ACTIVE_TILES,
    tractor_cpus: int = 8,
    max_retries: int = MAX_TASK_RETRIES,
) -> list[ReadyTask]:
    """Return ready tasks in deterministic scheduling priority order."""

    def blocked_by_fail(tid: str) -> bool:
        return int((failures.get(tid) or {}).get("attempts") or 0) >= max_retries

    done_tiles = {
        t for t in graph.tiles if f"tile_finalize:{t}" in done
    }
    done_exps = {
        e for e in graph.exp_to_tiles if f"exp_prep:{e}" in done
    }
    claimed_exps = {
        e for e in graph.exp_to_tiles if f"exp_prep:{e}" in claimed
    }

    started_tiles: set[str] = set()
    for t in graph.tiles:
        if t in done_tiles:
            continue
        prefixes = (
            f"tile_detect:{t}",
            f"tile_tractor:{t}",
            f"tile_vignets:{t}",
            f"tile_finalize:{t}",
        )
        if any(p in done or p in claimed for p in prefixes) or any(
            f"tile_ngmix:{t}:{k}" in done or f"tile_ngmix:{t}:{k}" in claimed
            for k in range(1, graph.ngmix_chunks + 1)
        ):
            started_tiles.add(t)

    admitted_tiles, admitted_exps = graph.admitted_window(
        done_tiles,
        started_tiles,
        done_exps,
        claimed_exps,
        soft_exp_cap=soft_exp_cap,
        max_active_tiles=max_active_tiles,
    )

    ready: list[ReadyTask] = []
    need_phot = has_tractor or has_frostz_separate

    def _spec(kind: str) -> tuple[int, float]:
        c, m = UNIT_SPECS[kind]
        if kind == "tile_tractor":
            c = max(1, min(int(tractor_cpus), int(worker_cpus)))
        else:
            c = max(1, min(c, int(worker_cpus)))
        return c, m

    # 1. Tile stages for admitted tiles
    for rank, t in enumerate(admitted_tiles):
        if t in done_tiles:
            continue
        texps = graph.tile_to_exps.get(t, ())
        exps_ready = all(e in done_exps for e in texps)
        det_id = f"tile_detect:{t}"
        tr_id = f"tile_tractor:{t}"
        vig_id = f"tile_vignets:{t}"
        fin_id = f"tile_finalize:{t}"
        det_done = det_id in done
        tr_done = (not need_phot) or (tr_id in done)
        vig_done = vig_id in done
        all_chunks = [f"tile_ngmix:{t}:{k}" for k in range(1, graph.ngmix_chunks + 1)]
        chunks_done = all(cid in done for cid in all_chunks)
        owner = (tile_owners or {}).get(t)
        owned_elsewhere = bool(owner and worker_id and owner != worker_id)

        # tile_finalize
        if (
            vig_done
            and chunks_done
            and tr_done
            and not owned_elsewhere
            and fin_id not in done
            and fin_id not in claimed
            and not blocked_by_fail(fin_id)
        ):
            c, m = _spec("tile_finalize")
            hot = 0 if t in local_tiles_vignets else 1
            ready.append(
                ReadyTask(fin_id, "tile_finalize", t, None, UNIT_PRIORITY["tile_finalize"], (0, hot, rank, t), c, m)
            )
            continue

        # tile_ngmix chunks
        if vig_done and tr_done and not owned_elsewhere:
            hot = 0 if t in local_tiles_vignets else 1
            ngmix_on_gpu = "tile_ngmix" in gpu_stages and worker_gpus > 0
            # Spillover: if GPU workers actively serve tile_ngmix and this is a
            # CPU-only worker, let GPU workers consume ngmix unless no other work
            # exists (handled via lower priority rather than hard starvation).
            gpu_defer = 1 if ("tile_ngmix" in active_gpu_stages and not ngmix_on_gpu) else 0
            c, m = (min(2, worker_cpus), 4.0) if ngmix_on_gpu else _spec("tile_ngmix")
            for k, cid in enumerate(all_chunks, start=1):
                if cid in done or cid in claimed or blocked_by_fail(cid):
                    continue
                ready.append(
                    ReadyTask(
                        cid,
                        "tile_ngmix",
                        t,
                        k,
                        UNIT_PRIORITY["tile_ngmix"] + (3 if gpu_defer else 0),
                        (1 + (3 if gpu_defer else 0), hot, rank, k),
                        c,
                        m,
                        wants_gpu=ngmix_on_gpu,
                    )
                )

        # tile_vignets
        if det_done and tr_done and not vig_done and vig_id not in claimed and not blocked_by_fail(vig_id):
            c, m = _spec("tile_vignets")
            missing_local = sum(1 for e in texps if e not in local_exps)
            ready.append(
                ReadyTask(vig_id, "tile_vignets", t, None, UNIT_PRIORITY["tile_vignets"], (2, missing_local, rank, t), c, m)
            )

        # tile_tractor
        if need_phot and det_done and tr_id not in done and tr_id not in claimed and not blocked_by_fail(tr_id):
            tr_gpu = "tile_tractor" in gpu_stages and worker_gpus > 0
            gpu_defer = 1 if ("tile_tractor" in active_gpu_stages and not tr_gpu) else 0
            c, m = (min(2, worker_cpus), 16.0) if tr_gpu else _spec("tile_tractor")
            ready.append(
                ReadyTask(
                    tr_id,
                    "tile_tractor",
                    t,
                    None,
                    UNIT_PRIORITY["tile_tractor"] + (2 if gpu_defer else 0),
                    (3 + (2 if gpu_defer else 0), rank, t),
                    c,
                    m,
                    wants_gpu=tr_gpu,
                )
            )

        # tile_detect
        if exps_ready and not det_done and det_id not in claimed and not blocked_by_fail(det_id):
            c, m = _spec("tile_detect")
            missing_local = sum(1 for e in texps if e not in local_exps)
            ready.append(
                ReadyTask(det_id, "tile_detect", t, None, UNIT_PRIORITY["tile_detect"], (4, missing_local, rank, t), c, m)
            )

    # 2. Exposures needed by admitted tiles, prioritized by earliest consuming tile
    c_exp, m_exp = _spec("exp_prep")
    exp_gpu = "exp_prep" in gpu_stages and worker_gpus > 0
    for e in sorted(admitted_exps):
        eid = f"exp_prep:{e}"
        if e in done_exps or eid in claimed or blocked_by_fail(eid):
            continue
        unfinished_ranks = [
            graph.tile_rank[t]
            for t in graph.exp_to_tiles.get(e, ())
            if t not in done_tiles
        ]
        earliest = min(unfinished_ranks) if unfinished_ranks else 10**9
        remaining_for_earliest = sum(
            1
            for oe in graph.tile_to_exps.get(graph.tiles[earliest], ())
            if oe not in done_exps
        ) if unfinished_ranks else 10**9
        ready.append(
            ReadyTask(
                eid,
                "exp_prep",
                e,
                None,
                UNIT_PRIORITY["exp_prep"],
                (5, earliest, remaining_for_earliest, -len(unfinished_ranks), e),
                c_exp,
                m_exp,
                wants_gpu=exp_gpu,
            )
        )

    ready.sort(key=lambda r: r.sort_key)
    return ready


# ---------------------------------------------------------------------------
# Snakemake single-source-of-truth runner
# ---------------------------------------------------------------------------


def allocation_mem_gb(override_gb: float | None = None) -> float:
    if override_gb is not None and override_gb > 0:
        return float(override_gb)
    try:
        return round(_alloc.allocation_mem_mb() / 1024.0, 2)
    except SystemExit:
        pass
    try:
        with open("/proc/meminfo") as fh:
            for line in fh:
                if line.startswith("MemTotal:"):
                    return round(int(line.split()[1]) / (1024.0 * 1024.0) * 0.85, 2)
    except OSError:
        pass
    return 64.0


def allocation_cpus(override: int | None = None) -> int:
    if override is not None and override > 0:
        return int(override)
    for key in ("SLURM_CPUS_PER_TASK", "SLURM_CPUS_ON_NODE"):
        val = os.environ.get(key)
        if val and val.isdigit():
            return int(val)
    try:
        return len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        return os.cpu_count() or 1


def prepare_code_snapshot(
    dest: Path,
    profile: str,
    cfg: dict[str, Any],
    *,
    local_root: Path,
    tile_store: Path,
    gpu_env: dict[str, str] | None = None,
    use_nv: bool = False,
) -> Path:
    """Create a local code snapshot and patched profile config for Snakemake."""
    if not (dest / "workflow" / "Snakefile").is_file():
        dest.mkdir(parents=True, exist_ok=True)
        for sub in ("workflow", "src", "scripts", "profiles"):
            src = REPO / sub
            dst = dest / sub
            if dst.exists():
                shutil.rmtree(dst)
            shutil.copytree(
                src,
                dst,
                symlinks=False,
                ignore=shutil.ignore_patterns("__pycache__", "*.egg-info", "*.pyc"),
            )

    profile_name = f"{profile}-gpu" if use_nv else profile
    prof_dir = dest / "profiles" / profile_name
    prof_dir.mkdir(parents=True, exist_ok=True)
    src_prof = REPO / "profiles" / profile / "config.yaml"
    text = src_prof.read_text()

    # Patch PYTHONPATH -> snapshot/src + optional cfg['pythonpath'].
    extra_py = str(cfg.get("pythonpath") or "").strip()
    py_path = ":".join(p for p in (str(dest / "src"), extra_py) if p)
    text, n = re.subn(
        r"(--env PYTHONPATH=)\S+",
        lambda m: m.group(1) + py_path,
        text,
        count=1,
    )
    if not n:
        raise RuntimeError(f"Profile {src_prof} has no --env PYTHONPATH= entry")

    # Append cfg apptainer_args, thread caps, local/input binds, and GPU env.
    extra_parts: list[str] = []
    if cfg.get("apptainer_args"):
        extra_parts.append(str(cfg["apptainer_args"]).strip())
    for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "NUMBA_NUM_THREADS"):
        if f"--env {k}=" not in text and f"--env {k}=" not in " ".join(extra_parts):
            extra_parts.append(f"--env {k}=1")
    if use_nv and "--nv" not in text and "--nv" not in " ".join(extra_parts):
        extra_parts.append("--nv")
    for k, v in (gpu_env or {}).items():
        extra_parts.append(f"--env {k}={v}")

    binds = [str(local_root)]
    for key in ("tiles", "exposures", "masks", "catalogues"):
        val = (cfg.get("inputs") or {}).get(key)
        if val and os.path.isdir(str(val)):
            binds.append(str(val))
    for key in ("run_dir", "products_dir"):
        val = (cfg.get("outputs") or {}).get(key)
        if val:
            Path(str(val)).mkdir(parents=True, exist_ok=True)
            binds.append(str(val))
    for b in dict.fromkeys(binds):
        extra_parts.append(f"--bind {b}")

    if extra_parts:
        joined = " " + " ".join(extra_parts)
        text, _ = re.subn(
            r'(apptainer-args:\s*"[^"]*)"',
            lambda m: m.group(1) + joined + '"',
            text,
            count=1,
        )

    tile_store.mkdir(parents=True, exist_ok=True)
    bind_ts = f"--bind {tile_store}:/local/scratch"
    text, n_ts = re.subn(
        r'--bind \S+:/local/scratch(?=[\s"])',
        lambda _: bind_ts,
        text,
        count=1,
    )
    if not n_ts:
        text, _ = re.subn(
            r'(apptainer-args:\s*"[^"]*)"',
            lambda m: m.group(1) + " " + bind_ts + '"',
            text,
            count=1,
        )

    (prof_dir / "config.yaml").write_text(text)
    snap_json = dest / "snapshot.json"
    if not snap_json.is_file():
        head = "unknown"
        dirty = False
        try:
            head = subprocess.check_output(
                ["git", "-C", str(REPO), "rev-parse", "HEAD"], text=True
            ).strip()
            dirty = bool(
                subprocess.check_output(
                    ["git", "-C", str(REPO), "status", "--porcelain"], text=True
                ).strip()
            )
        except Exception:
            pass
        atomic_write_json(snap_json, {"head": head, "dirty": dirty, "created_at": now_iso()})
    return prof_dir


def unpack_image_sandbox(image_path: str, sandbox_dir: Path) -> Path:
    """Unpack a SIF once onto node-local disk (or reuse an existing sandbox)."""
    src = Path(image_path)
    if src.is_dir():
        return src
    if sandbox_dir.is_dir() and (sandbox_dir / "usr").exists():
        return sandbox_dir
    shutil.rmtree(sandbox_dir, ignore_errors=True)
    apptainer = shutil.which("apptainer") or shutil.which("singularity")
    if not apptainer:
        return src
    subprocess.run(
        [apptainer, "build", "--sandbox", str(sandbox_dir), str(src)],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    return sandbox_dir


def run_process_measured(
    cmd: list[str],
    *,
    env: dict[str, str],
    log_path: Path,
    cpu_ids: tuple[int, ...] | None = None,
    stop_event: threading.Event | None = None,
) -> tuple[int, float, float, float]:
    """Run ``cmd``, returning ``(returncode, wall_s, child_cpu_s, maxrss_gb)``."""
    log_path.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()

    def _pin() -> None:
        if cpu_ids and hasattr(os, "sched_setaffinity"):
            try:
                os.sched_setaffinity(0, set(cpu_ids))
            except OSError:
                pass

    with open(log_path, "wb") as log_fh:
        proc = subprocess.Popen(
            cmd,
            env=env,
            stdout=log_fh,
            stderr=subprocess.STDOUT,
            start_new_session=True,
            preexec_fn=_pin if cpu_ids else None,
        )
        while True:
            pid, status, rusage = os.wait4(proc.pid, os.WNOHANG)
            if pid != 0:
                break
            if stop_event is not None and stop_event.is_set():
                try:
                    os.killpg(proc.pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass
            time.sleep(0.25)
    wall_s = time.monotonic() - t0
    if os.WIFEXITED(status):
        rc = os.WEXITSTATUS(status)
    elif os.WIFSIGNALED(status):
        rc = 128 + os.WTERMSIG(status)
    else:
        rc = 1
    cpu_s = float(rusage.ru_utime + rusage.ru_stime)
    # On Linux ru_maxrss is KiB.
    maxrss_gb = float(rusage.ru_maxrss) / (1024.0 * 1024.0)
    return rc, wall_s, cpu_s, maxrss_gb


class SnakemakeUnitRunner:
    """Executes one claimed unit via ``workflow/Snakefile`` (single source of truth)."""

    def __init__(
        self,
        *,
        snapshot: Path,
        profile_cpu: Path,
        profile_gpu: Path | None,
        unit_cfg_cpu: Path,
        unit_cfg_gpu: Path | None,
        machine: str,
        local_root: Path,
        snakemake_bin: str,
    ):
        self.snapshot = snapshot
        self.snakefile = snapshot / "workflow" / "Snakefile"
        self.profile_cpu = profile_cpu
        self.profile_gpu = profile_gpu
        self.unit_cfg_cpu = unit_cfg_cpu
        self.unit_cfg_gpu = unit_cfg_gpu
        self.machine = machine
        self.local_root = local_root
        self.snakemake_bin = snakemake_bin

    def run_targets(
        self,
        unit_id: str,
        targets: list[str],
        *,
        phase: str = "passthrough",
        allowed_rules: tuple[str, ...] | None = None,
        cores: int = 1,
        mem_gb: float = 8.0,
        set_threads: dict[str, int] | None = None,
        use_gpu: bool = False,
        config_override: Path | None = None,
        cpu_ids: tuple[int, ...] | None = None,
        stop_event: threading.Event | None = None,
    ) -> tuple[int, float, float, float, Path]:
        safe_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", unit_id)
        smk_dir = self.local_root / "smk" / f"{safe_id}.{threading.get_ident()}"
        smk_dir.mkdir(parents=True, exist_ok=True)
        log_path = self.local_root / "logs" / f"{safe_id}.log"

        cfg_path = config_override or (
            self.unit_cfg_gpu if (use_gpu and self.unit_cfg_gpu) else self.unit_cfg_cpu
        )
        prof_dir = self.profile_gpu if (use_gpu and self.profile_gpu) else self.profile_cpu

        cmd = [
            self.snakemake_bin,
            "--snakefile",
            str(self.snakefile),
            "--profile",
            str(prof_dir),
            "--executor",
            "local",
            "--directory",
            str(smk_dir),
            "--nolock",
            "--notemp",
            "--no-hooks",
            "--rerun-triggers",
            "mtime",
            "--cores",
            str(max(1, int(cores))),
            "--local-cores",
            str(max(1, int(cores))),
            "--resources",
            f"mem_mb={max(2000, int(mem_gb * 1024))}",
        ]
        if allowed_rules:
            cmd += ["--allowed-rules", *allowed_rules]
        if set_threads:
            cmd += ["--set-threads", *(f"{r}={max(1, int(t))}" for r, t in set_threads.items())]
        cmd += targets

        env = dict(os.environ)
        env["SP_PHASE"] = phase
        env["SP_RUN_CONFIG"] = str(cfg_path)
        env["SP_PROFILE"] = self.machine
        tmp_dir = str(self.local_root / "tmp")
        env["TMPDIR"] = tmp_dir
        env["APPTAINER_TMPDIR"] = tmp_dir
        env["APPTAINERENV_TMPDIR"] = tmp_dir
        env["XDG_CACHE_HOME"] = str(self.local_root / "cache")
        (self.local_root / "tmp").mkdir(parents=True, exist_ok=True)
        (self.local_root / "cache").mkdir(parents=True, exist_ok=True)

        rc, wall_s, cpu_s, maxrss_gb = run_process_measured(
            cmd, env=env, log_path=log_path, cpu_ids=cpu_ids, stop_event=stop_event
        )
        shutil.rmtree(smk_dir, ignore_errors=True)
        return rc, wall_s, cpu_s, maxrss_gb, log_path


# ---------------------------------------------------------------------------
# PullWorker: shared queue + two-tier node-local/shared staging + slot pool
# ---------------------------------------------------------------------------


class PullWorker:
    """Generic CPU/GPU pull worker executing ShapePipe units from ``queue/``."""

    def __init__(
        self,
        config_path: Path,
        *,
        cpus: int | None = None,
        mem_gb: float | None = None,
        gpus: int | None = None,
        local_root: Path | None = None,
        soft_exp_cap: int = DEFAULT_SOFT_EXP_CAP,
        max_active_tiles: int = DEFAULT_MAX_ACTIVE_TILES,
        stale_seconds: float = DEFAULT_STALE_SECONDS,
        poll_seconds: float = DEFAULT_POLL_SECONDS,
        gpu_idle_exit: float | None = None,
        stage_stamps: bool = False,
        runner: SnakemakeUnitRunner | None = None,
        worker_id: str | None = None,
    ):
        self.config_path = config_path.resolve()
        self.raw_cfg = yaml.safe_load(self.config_path.read_text()) or {}
        self.cfg = run_config.load(
            WORKFLOW_DIR / "config.yaml", self.config_path
        )
        self.machine = str(
            self.cfg.get("machine") or os.environ.get("SP_PROFILE") or "nibi"
        )
        self.cfg["machine"] = self.machine
        run_config.apply_defaults(self.cfg)
        if "ngmix_chunks" in self.raw_cfg:
            self.cfg["_explicit_ngmix_chunks"] = int(self.raw_cfg["ngmix_chunks"])

        self.cpus = allocation_cpus(cpus)
        self.mem_gb = allocation_mem_gb(mem_gb)
        self.gpus = int(gpus) if gpus is not None else len(gpu_servers.gpus())
        self.soft_exp_cap = soft_exp_cap
        self.max_active_tiles = max_active_tiles
        self.poll_seconds = poll_seconds
        self.gpu_idle_exit = gpu_idle_exit
        self.stage_stamps = stage_stamps

        outputs = self.cfg["outputs"]
        self.shared_run_dir = Path(outputs["run_dir"])
        self.shared_products_dir = Path(outputs.get("products_dir") or outputs["run_dir"])
        self.shared_index_db = Path(outputs["index_db"])
        self.shared_exp_cache = self.shared_run_dir / "exp_cache"
        self.shared_tiles_dir = self.shared_run_dir / "tiles"
        self.shared_stamps_dir = self.shared_run_dir / "stamps"
        self.queue = QueueStore(self.shared_run_dir / "queue", stale_seconds=stale_seconds)

        job_tag = os.environ.get("SLURM_JOB_ID") or str(os.getpid())
        self.worker_id = worker_id or f"{socket.gethostname()}-{job_tag}-{os.getpid()}"

        if local_root is not None:
            self.local_root = Path(local_root)
        else:
            base = (
                os.environ.get("SLURM_TMPDIR")
                or os.environ.get("TMPDIR")
                or "/tmp"
            )
            self.local_root = Path(base) / f"sp-work-{self.worker_id}"
        self.local_work = self.local_root / "work"
        self.local_products = self.local_root / "products"
        self.local_tile_store = self.local_root / "tile-store"
        self.local_index_db = self.local_root / "index.sqlite"
        self.local_tag = hashlib.sha1(str(self.local_work).encode()).hexdigest()[:8] + "-"

        # Feature flags read straight from resolved run_config.
        self.has_tractor = flag(self.cfg.get("tractor_photometry"), False)
        self.has_frostz = flag(self.cfg.get("frostz_photoz"), False)
        self.frostz_fused = self.has_frostz and flag(
            (self.cfg.get("frostz") or {}).get("fused_with_tractor"), False
        )
        self.has_frostz_separate = self.has_frostz and not self.frostz_fused
        self.exposure_masking = str(self.cfg.get("exposure_masking") or "survey")
        self.psf_model = str(self.cfg.get("psf_model") or "psfex")
        self.persists_psf = self.psf_model == "psfex"
        self.tractor_cpus = int((self.cfg.get("tractor") or {}).get("n_workers") or 8)
        self.shape_estimator = str(self.cfg.get("shape_estimator") or "metacal").lower()

        self.gpu_stages: set[str] = set()
        if self.gpus > 0:
            ng_be = str(self.cfg.get("ngmix_backend") or "stock").lower()
            if ng_be in ("jax", "auto"):
                self.gpu_stages.add("tile_ngmix")
            tr_be = str((self.cfg.get("tractor") or {}).get("backend") or "auto").lower()
            if self.has_tractor and tr_be not in ("cpu", "numpy"):
                self.gpu_stages.add("tile_tractor")
            psf_be = str(self.cfg.get("psf_backend") or "auto").lower()
            if psf_be != "cpu" and str(self.cfg.get("psfex_reg_prior") or "") in (
                "stack5", "rung2_nonaffine", "jax_nonaffine", "jax_nonaffine_chromatic",
                "jax_nonaffine_shared_optics", "stack5_shared_optics",
            ):
                self.gpu_stages.add("exp_prep")

        self.runner = runner
        self._gpu_procs: list[Any] = []
        self._stop = threading.Event()
        self._lock = threading.Lock()
        self._stage_locks: dict[str, threading.Lock] = {}
        self._local_exps: set[str] = set()
        self._local_tiles_vignets: set[str] = set()
        self.graph: CampaignGraph | None = None

    def _get_lock(self, key: str) -> threading.Lock:
        with self._lock:
            lk = self._stage_locks.get(key)
            if lk is None:
                lk = threading.Lock()
                self._stage_locks[key] = lk
            return lk

    # --- path helpers matching workflow/Snakefile ---------------------------

    def _exp_local(self, exp: str) -> Path:
        return self.local_work / "exp" / exp[:2] / exp

    def _exp_prod_local(self, exp: str) -> Path:
        return self.local_products / "exp" / exp[:2] / exp

    def _exp_prod_shared(self, exp: str) -> Path:
        return self.shared_products_dir / "exp" / exp[:2] / exp

    def _exp_cache_dir(self, exp: str) -> Path:
        return self.shared_exp_cache / exp[:2] / exp

    def _tile_local(self, tile: str) -> Path:
        return self.local_work / "tiles" / tile[:2] / tile

    def _tile_prod_local(self, tile: str) -> Path:
        return self.local_products / "tiles" / tile[:2] / tile

    def _tile_prod_shared(self, tile: str) -> Path:
        return self.shared_products_dir / "tiles" / tile[:2] / tile

    def _tile_shared(self, tile: str) -> Path:
        return self.shared_tiles_dir / tile[:2] / tile

    def _tile_stamps_local(self, tile: str) -> Path:
        return self.local_tile_store / f"sp-{self.local_tag}{tile}"

    def _tile_stamps_shared(self, tile: str) -> Path:
        return self.shared_stamps_dir / tile[:2] / tile

    # --- bootstrap (sandbox, snapshot, campaign prepare & index) ------------

    def _write_unit_config(
        self,
        dest: Path,
        *,
        ngmix_chunks: int,
        image: Path,
        gpu_mode: bool,
        use_shared_products: bool = False,
    ) -> Path:
        raw = dict(self.raw_cfg)
        raw["machine"] = self.machine
        raw["container"] = str(image)
        raw["ngmix_chunks"] = int(ngmix_chunks)
        raw["clean"] = False
        raw["clean_tiles"] = False
        raw["tile_store_root"] = str(self.local_tile_store)
        outputs = dict(raw.get("outputs") or {})
        outputs["run_dir"] = str(self.local_work)
        outputs["products_dir"] = str(
            self.shared_products_dir if use_shared_products else self.local_products
        )
        outputs["index_db"] = str(self.local_index_db)
        raw["outputs"] = outputs
        if str(raw.get("ngmix_backend") or "").lower() == "auto":
            raw["ngmix_backend"] = "jax" if gpu_mode else "numba"
        if "tractor" in raw and isinstance(raw["tractor"], dict):
            tr = dict(raw["tractor"])
            if str(tr.get("backend") or "").lower() == "auto":
                tr["backend"] = "gpu" if gpu_mode else "cpu"
            raw["tractor"] = tr
        if "frostz" in raw and isinstance(raw["frostz"], dict):
            fz = dict(raw["frostz"])
            if str(fz.get("backend") or "").lower() == "auto":
                fz["backend"] = "gpu" if gpu_mode else "cpu"
            raw["frostz"] = fz
        dest.write_text(yaml.safe_dump(raw, sort_keys=False))
        return dest

    def _init_runner(self, ngmix_chunks: int) -> None:
        if self.runner is not None:
            return
        for d in (self.local_root, self.local_work, self.local_products, self.local_tile_store):
            d.mkdir(parents=True, exist_ok=True)
        img_str, _kind = _container.resolve_image(self.cfg.get("container"))
        sandbox = unpack_image_sandbox(img_str, self.local_root / "image")

        # Seed local Numba cache from shared campaign cache if available.
        shared_nb = self.shared_run_dir / ".numba-cache"
        local_nb = self.local_work / ".numba-cache"
        if shared_nb.is_dir() and not local_nb.exists():
            copy_tree_into(shared_nb, local_nb)

        snapshot = self.local_root / "code"
        prof_cpu = prepare_code_snapshot(
            snapshot,
            self.machine,
            self.cfg,
            local_root=self.local_root,
            tile_store=self.local_tile_store,
        )
        cfg_cpu = self._write_unit_config(
            self.local_root / "unit_config_cpu.yaml",
            ngmix_chunks=ngmix_chunks,
            image=sandbox,
            gpu_mode=False,
        )

        prof_gpu: Path | None = None
        cfg_gpu: Path | None = None
        if self.gpus > 0 and self.gpu_stages:
            gpu_env: dict[str, str] = {}
            log_dir = self.local_root / "gpu_logs"
            log_dir.mkdir(parents=True, exist_ok=True)
            os.environ["SP_SANDBOX"] = str(sandbox)
            if "tile_ngmix" in self.gpu_stages:
                procs, socks = gpu_servers.start(self.cfg, log_dir)
                self._gpu_procs.extend(procs)
                gpu_env["SP_NGMIX_SERVER"] = socks
            if "tile_tractor" in self.gpu_stages or "exp_prep" in self.gpu_stages:
                procs, jax_socks = gpu_servers.start_psf(self.cfg, log_dir)
                self._gpu_procs.extend(procs)
                gpu_env["SP_JAX_SERVER"] = jax_socks
            prof_gpu = prepare_code_snapshot(
                snapshot,
                self.machine,
                self.cfg,
                local_root=self.local_root,
                tile_store=self.local_tile_store,
                gpu_env=gpu_env,
                use_nv=True,
            )
            cfg_gpu = self._write_unit_config(
                self.local_root / "unit_config_gpu.yaml",
                ngmix_chunks=ngmix_chunks,
                image=sandbox,
                gpu_mode=True,
            )

        smk_bin = shutil.which("snakemake")
        if not smk_bin:
            raise RuntimeError("sp work: snakemake not found on PATH")
        self.runner = SnakemakeUnitRunner(
            snapshot=snapshot,
            profile_cpu=prof_cpu,
            profile_gpu=prof_gpu,
            unit_cfg_cpu=cfg_cpu,
            unit_cfg_gpu=cfg_gpu,
            machine=self.machine,
            local_root=self.local_root,
            snakemake_bin=smk_bin,
        )
        self._sandbox = sandbox

    def prepare_campaign(self) -> CampaignGraph:
        """Build or load ``queue/campaign.json`` and ``queue/index.sqlite``."""
        camp_path = self.queue.root / "campaign.json"
        q_index = self.queue.root / "index.sqlite"
        tiles = read_tiles(self.cfg["tile_list"])
        chunks = choose_ngmix_chunks(self.cfg, self.cpus)

        # Fast path: campaign already prepared.
        existing = safe_read_json(camp_path)
        if isinstance(existing, dict) and q_index.is_file() and set(existing.get("tiles", ())) == set(tiles):
            graph = CampaignGraph.from_dict(existing)
            self._init_runner(graph.ngmix_chunks)
            copy_file_atomic(q_index, self.local_index_db)
            self.graph = graph
            return graph

        # Otherwise coordinate prepare under POSIX lock.
        self._init_runner(chunks)
        assert self.runner is not None
        while True:
            existing = safe_read_json(camp_path)
            if isinstance(existing, dict) and q_index.is_file() and set(existing.get("tiles", ())) == set(tiles):
                graph = CampaignGraph.from_dict(existing)
                copy_file_atomic(q_index, self.local_index_db)
                self.graph = graph
                return graph

            if self.queue.acquire_lock("prepare", self.worker_id, stale_s=300.0):
                try:
                    # If shared_index_db already exists with all tiles, reuse it.
                    if self.shared_index_db.is_file():
                        g_try = CampaignGraph.from_index_db(tiles, self.shared_index_db, chunks)
                        if set(g_try.tiles) == set(tiles):
                            copy_file_atomic(self.shared_index_db, q_index)
                            copy_file_atomic(q_index, self.local_index_db)
                            atomic_write_json(camp_path, g_try.to_dict())
                            self.graph = g_try
                            return g_try

                    rc, wall_s, cpu_s, rss, log_p = self.runner.run_targets(
                        "campaign_prepare",
                        ["prepare_all_tiles"],
                        phase="prepare",
                        cores=self.cpus,
                        mem_gb=self.mem_gb,
                        stop_event=self._stop,
                    )
                    if rc != 0:
                        tail = log_p.read_text(errors="replace")[-1500:]
                        raise RuntimeError(f"prepare_all_tiles failed (rc={rc}):\n{tail}")

                    build_index.build(
                        tiles,
                        self.local_work,
                        self.local_index_db,
                        missing_threshold=float(os.environ.get("SP_MISSING_THRESHOLD", "0.0")),
                    )
                    # Publish tile_find_exposures (tiny) for every tile.
                    for t in tiles:
                        fe_src = self._tile_local(t) / "output" / "run_sp_tile_Fe"
                        fe_man = self._tile_local(t) / "manifests" / "tile_find_exposures.json"
                        if fe_src.is_dir():
                            publish_dir_atomic(fe_src, self._tile_shared(t) / "output" / "run_sp_tile_Fe")
                        if fe_man.is_file():
                            copy_file_atomic(fe_man, self._tile_shared(t) / "manifests" / "tile_find_exposures.json")

                    self.shared_index_db.parent.mkdir(parents=True, exist_ok=True)
                    copy_file_atomic(self.local_index_db, self.shared_index_db)
                    copy_file_atomic(self.local_index_db, q_index)
                    graph = CampaignGraph.from_index_db(tiles, self.local_index_db, chunks)
                    atomic_write_json(camp_path, graph.to_dict())
                    self.queue.append_telemetry(
                        {
                            "task_id": "campaign_prepare",
                            "kind": "campaign_prepare",
                            "worker_id": self.worker_id,
                            "wall_s": round(wall_s, 2),
                            "cpu_s": round(cpu_s, 2),
                            "maxrss_gb": round(rss, 2),
                            "n_tiles": len(graph.tiles),
                            "n_exps": len(graph.exp_to_tiles),
                            "at": now_iso(),
                        }
                    )
                    self.graph = graph
                    return graph
                finally:
                    self.queue.release_lock("prepare", self.worker_id)
            time.sleep(self.poll_seconds)

    # --- two-tier staging helpers -------------------------------------------

    def _exp_cache_ignore(self, directory: str, names: list[str]) -> set[str]:
        """Exclude raw MEFs and unneeded weight/flag duplicates from exp_cache."""
        p = Path(directory)
        ignored: set[str] = set()
        if p.name == "output" and "run_sp_exp_Gie" in names:
            ignored.add("run_sp_exp_Gie")
        if (
            self.exposure_masking == "weightmask"
            and p.name == "output"
            and p.parent.name == "split_exp_runner"
        ):
            for n in names:
                if n.startswith(("weight-", "flag-")):
                    ignored.add(n)
        return ignored

    def _ensure_local_exp(self, exp: str) -> float:
        t0 = time.monotonic()
        with self._get_lock(f"exp:{exp}"):
            dst = self._exp_local(exp)
            if (dst / "manifests" / "exp_psf.json").is_file():
                self._local_exps.add(exp)
                return 0.0
            src = self._exp_cache_dir(exp)
            if not src.is_dir():
                raise FileNotFoundError(f"Missing shared exp_cache for {exp}: {src}")
            publish_dir_atomic(src, dst)
            self._local_exps.add(exp)
        return time.monotonic() - t0

    def _ensure_local_tile_stage(self, tile: str, *, need_chunks: bool = False) -> float:
        t0 = time.monotonic()
        with self._get_lock(f"tile_sync:{tile}"):
            src = self._tile_shared(tile)
            dst = self._tile_local(tile)
            if src.is_dir():
                def _ignore(d: str, names: list[str]) -> set[str]:
                    p = Path(d)
                    out: set[str] = {"exp_forest"}
                    if not need_chunks and p.name == "output":
                        out.update(
                            n for n in names
                            if n.startswith(("run_sp_tile_ngmix_", "run_sp_tile_genshear_"))
                        )
                    return out

                copy_tree_into(src, dst, ignore=_ignore)
                wpsf_src = src / "exp_forest" / "exposures_without_psf.json"
                wpsf_dst = dst / "exp_forest" / "exposures_without_psf.json"
                if wpsf_src.is_file() and not wpsf_dst.exists():
                    copy_file_atomic(wpsf_src, wpsf_dst)
        return time.monotonic() - t0

    def _ensure_local_vignets(self, tile: str) -> float:
        """Ensure node-local vignette store exists (pull from stamps/ or rebuild)."""
        t0 = time.monotonic()
        with self._get_lock(f"vignets:{tile}"):
            store = self._tile_stamps_local(tile)
            vdir = store / "output" / "run_sp_tile_PiViVi" / "vignetmaker_runner" / "output"
            if vdir.is_dir() and (store / "ngmix_ranges.json").is_file():
                self._local_tiles_vignets.add(tile)
                return 0.0
            shared_stamps = self._tile_stamps_shared(tile)
            if shared_stamps.is_dir():
                publish_dir_atomic(shared_stamps, store, replace_existing=True)
                self._local_tiles_vignets.add(tile)
                return time.monotonic() - t0

            # CPU-only kill-resume fallback: regenerate local vignette store once
            # from cached exposures + tile_detect + tile_tractor (deterministic
            # ngmix_ranges.json, so completed chunks align byte-for-byte).
            assert self.graph is not None and self.runner is not None
            for e in self.graph.tile_to_exps.get(tile, ()):
                self._ensure_local_exp(e)
            self._ensure_local_tile_stage(tile, need_chunks=False)
            tlocal = self._tile_local(tile)
            (tlocal / "manifests" / "tile_vignets.json").unlink(missing_ok=True)
            shutil.rmtree(tlocal / "exp_forest", ignore_errors=True)
            vig_manifest = str(tlocal / "manifests" / "tile_vignets.json")
            c_vig = min(UNIT_SPECS["tile_vignets"][0], self.cpus)
            rc, _, _, _, log_p = self.runner.run_targets(
                f"rebuild_vignets:{tile}",
                [vig_manifest],
                allowed_rules=UNIT_RULES["tile_vignets"],
                cores=c_vig,
                mem_gb=UNIT_SPECS["tile_vignets"][1],
                set_threads={"tile_vignets": c_vig},
                stop_event=self._stop,
            )
            if rc != 0:
                tail = log_p.read_text(errors="replace")[-1200:]
                raise RuntimeError(f"rebuild tile_vignets:{tile} failed (rc={rc}):\n{tail}")
            self._local_tiles_vignets.add(tile)
        return time.monotonic() - t0

    def _reconcile_durable_products(self) -> None:
        """Mark already-published durable products done on resume."""
        assert self.graph is not None
        done = self.queue.scan_done()
        for t in self.graph.tiles:
            fin_id = f"tile_finalize:{t}"
            if fin_id not in done and (self._tile_prod_shared(t) / f"final_cat-{t}.hdf5").is_file():
                self.queue.mark_done(fin_id, self.worker_id, {"reconciled": True})

    def _reclaim_finished_exposures(self, done_tiles: set[str]) -> None:
        assert self.graph is not None
        for e, consumers in self.graph.exp_to_tiles.items():
            if all(t in done_tiles for t in consumers):
                shutil.rmtree(self._exp_cache_dir(e), ignore_errors=True)
                shutil.rmtree(self._exp_local(e), ignore_errors=True)
                self._local_exps.discard(e)

    # --- unit executors (all delegate to SnakemakeUnitRunner) ---------------

    def _execute_task(
        self, task: ReadyTask, cpu_ids: tuple[int, ...] | None = None
    ) -> tuple[float, float, float, float, float, float]:
        """Run one claimed unit and publish its outputs.

        Returns ``(wall_s, cpu_s, copy_s, maxrss_gb, t_start, t_end)``.
        """
        assert self.runner is not None and self.graph is not None
        t_start = time.time()
        copy_s = 0.0

        if task.kind == "exp_prep":
            exp = task.key
            elocal = self._exp_local(exp)
            eprod = self._exp_prod_local(exp)
            targets = [str(elocal / "manifests" / "exp_psf.json")]
            rules = ["exp_get_images", "exp_split", "exp_psf"]
            set_t = {"exp_split": 1, "exp_psf": task.cpus}
            if self.exposure_masking == "weightmask":
                rules.insert(2, "exp_weightmask")
                set_t["exp_weightmask"] = task.cpus
            if self.persists_psf:
                targets += [
                    str(eprod / "manifests" / "exp_persist.json"),
                    str(eprod / "manifests" / "exp_maps.json"),
                ]
                rules += ["exp_persist", "exp_maps"]
            rc, wall_s, cpu_s, rss, log_p = self.runner.run_targets(
                task.task_id,
                targets,
                allowed_rules=tuple(rules),
                cores=task.cpus,
                mem_gb=task.mem_gb,
                set_threads=set_t,
                use_gpu=task.wants_gpu,
                cpu_ids=cpu_ids,
                stop_event=self._stop,
            )
            if rc != 0:
                raise RuntimeError(log_p.read_text(errors="replace")[-1500:])
            tc = time.monotonic()
            if self.persists_psf and eprod.is_dir():
                publish_dir_atomic(eprod, self._exp_prod_shared(exp), replace_existing=True)
            publish_dir_atomic(elocal, self._exp_cache_dir(exp), ignore=self._exp_cache_ignore)
            self._local_exps.add(exp)
            copy_s += time.monotonic() - tc
            return wall_s, cpu_s, copy_s, rss, t_start, time.time()

        if task.kind == "tile_detect":
            tile = task.key
            for e in self.graph.tile_to_exps.get(tile, ()):
                copy_s += self._ensure_local_exp(e)
            copy_s += self._ensure_local_tile_stage(tile, need_chunks=False)
            tlocal = self._tile_local(tile)
            targets = [str(tlocal / "manifests" / "tile_detect.json")]
            det_rules = [
                "tile_get_images",
                "tile_uncompress",
                "tile_find_exposures",
                "tile_exp_forest",
                "tile_merge_headers",
                "tile_detect",
            ]
            if str(self.cfg.get("tile_detection") or "") == "unions_catalogue":
                det_rules.append("tile_get_catalogue")
            if (
                flag(self.cfg.get("native_detection_cols"), False)
                and not self.cfg.get("gaia_star_cat")
                and str(self.cfg.get("input_type") or "data") == "data"
            ):
                det_rules.append("tile_gaia_stars")
            rc, wall_s, cpu_s, rss, log_p = self.runner.run_targets(
                task.task_id,
                targets,
                allowed_rules=tuple(det_rules),
                cores=task.cpus,
                mem_gb=task.mem_gb,
                set_threads={"tile_merge_headers": 1, "tile_detect": task.cpus},
                cpu_ids=cpu_ids,
                stop_event=self._stop,
            )
            if rc != 0:
                raise RuntimeError(log_p.read_text(errors="replace")[-1500:])
            tc = time.monotonic()
            tshared = self._tile_shared(tile)
            for sub in ("run_sp_tile_Fe", "run_sp_tile_Mh_exp", "run_sp_tile_Sx"):
                sdir = tlocal / "output" / sub
                if sdir.is_dir():
                    publish_dir_atomic(sdir, tshared / "output" / sub, replace_existing=True)
            for mname in ("tile_find_exposures.json", "tile_merge_headers.json", "tile_detect.json"):
                mf = tlocal / "manifests" / mname
                if mf.is_file():
                    copy_file_atomic(mf, tshared / "manifests" / mname)
            for aux in ("gaia_stars.npz", "exp_forest/exposures_without_psf.json"):
                af = tlocal / aux
                if af.is_file():
                    copy_file_atomic(af, tshared / aux)
            copy_s += time.monotonic() - tc
            return wall_s, cpu_s, copy_s, rss, t_start, time.time()

        if task.kind == "tile_tractor":
            tile = task.key
            copy_s += self._ensure_local_tile_stage(tile, need_chunks=False)
            tlocal = self._tile_local(tile)
            tprod = self._tile_prod_local(tile)
            targets = [
                str(tlocal / "manifests" / "tile_tractor.json"),
                str(tprod / f"tractor_phot-{tile}.parquet"),
            ]
            if self.has_frostz_separate:
                targets += [
                    str(tlocal / "manifests" / "tile_frostz.json"),
                    str(tprod / f"frostz_sed-{tile}.parquet"),
                ]
            tr_rules = ["tile_tractor"]
            set_t = {"tile_tractor": task.cpus}
            if self.has_frostz_separate:
                tr_rules.append("tile_frostz")
                set_t["tile_frostz"] = task.cpus
            rc, wall_s, cpu_s, rss, log_p = self.runner.run_targets(
                task.task_id,
                targets,
                allowed_rules=tuple(tr_rules),
                cores=task.cpus,
                mem_gb=task.mem_gb,
                set_threads=set_t,
                use_gpu=task.wants_gpu,
                cpu_ids=cpu_ids,
                stop_event=self._stop,
            )
            if rc != 0:
                raise RuntimeError(log_p.read_text(errors="replace")[-1500:])
            tc = time.monotonic()
            # Publish durable Parquets straight to shared products_dir.
            tprod_shared = self._tile_prod_shared(tile)
            for pq_name in (f"tractor_phot-{tile}.parquet", f"frostz_sed-{tile}.parquet"):
                pq = tprod / pq_name
                if pq.is_file():
                    copy_file_atomic(pq, tprod_shared / pq_name)
            # Sync work outputs/manifests so any worker can run tile_vignets/make_cat.
            tshared = self._tile_shared(tile)
            for sub in ("run_sp_tile_Tr", "run_sp_tile_Frostz"):
                sdir = tlocal / "output" / sub
                if sdir.is_dir():
                    publish_dir_atomic(sdir, tshared / "output" / sub, replace_existing=True)
            for mname in ("tile_tractor.json", "tile_frostz.json"):
                mf = tlocal / "manifests" / mname
                if mf.is_file():
                    copy_file_atomic(mf, tshared / "manifests" / mname)
            copy_s += time.monotonic() - tc
            return wall_s, cpu_s, copy_s, rss, t_start, time.time()

        if task.kind == "tile_vignets":
            tile = task.key
            for e in self.graph.tile_to_exps.get(tile, ()):
                copy_s += self._ensure_local_exp(e)
            copy_s += self._ensure_local_tile_stage(tile, need_chunks=False)
            tlocal = self._tile_local(tile)
            normalize_monotonic_mtimes(
                [
                    tlocal / "manifests" / "tile_find_exposures.json",
                    tlocal / "manifests" / "tile_merge_headers.json",
                    tlocal / "manifests" / "tile_detect.json",
                    tlocal / "manifests" / "tile_tractor.json",
                    tlocal / "manifests" / "tile_frostz.json",
                ]
            )
            targets = [str(tlocal / "manifests" / "tile_vignets.json")]
            rc, wall_s, cpu_s, rss, log_p = self.runner.run_targets(
                task.task_id,
                targets,
                allowed_rules=UNIT_RULES["tile_vignets"],
                cores=task.cpus,
                mem_gb=task.mem_gb,
                set_threads={"tile_vignets": task.cpus},
                cpu_ids=cpu_ids,
                stop_event=self._stop,
            )
            if rc != 0:
                raise RuntimeError(log_p.read_text(errors="replace")[-1500:])
            tc = time.monotonic()
            tshared = self._tile_shared(tile)
            copy_file_atomic(
                tlocal / "manifests" / "tile_vignets.json",
                tshared / "manifests" / "tile_vignets.json",
            )
            wpsf = tlocal / "exp_forest" / "exposures_without_psf.json"
            if wpsf.is_file():
                copy_file_atomic(wpsf, tshared / "exp_forest" / "exposures_without_psf.json")
            self._local_tiles_vignets.add(tile)
            if self.stage_stamps or ("tile_ngmix" in self.queue.active_gpu_stages()):
                publish_dir_atomic(
                    self._tile_stamps_local(tile),
                    self._tile_stamps_shared(tile),
                    replace_existing=True,
                )
            else:
                # Keep CPU shape chunks pinned to this worker while it is alive
                # so sibling CPU workers never duplicate tile_vignets.
                self.queue.set_tile_owner(tile, self.worker_id)
            copy_s += time.monotonic() - tc
            return wall_s, cpu_s, copy_s, rss, t_start, time.time()

        if task.kind == "tile_ngmix":
            tile = task.key
            k = int(task.chunk or 1)
            copy_s += self._ensure_local_tile_stage(tile, need_chunks=False)
            copy_s += self._ensure_local_vignets(tile)
            tlocal = self._tile_local(tile)
            normalize_monotonic_mtimes(
                [
                    tlocal / "manifests" / "tile_detect.json",
                    tlocal / "manifests" / "tile_vignets.json",
                ]
            )
            targets: list[str] = []
            ng_rules: list[str] = []
            ng_threads: dict[str, int] = {}
            if self.shape_estimator in ("metacal", "both"):
                targets.append(str(tlocal / "manifests" / f"tile_ngmix_{k}.json"))
                ng_rules.append("tile_ngmix")
                ng_threads["tile_ngmix"] = 1
            if self.shape_estimator in ("genshear", "both"):
                targets.append(str(tlocal / "manifests" / f"tile_genshear_{k}.json"))
                ng_rules.append("tile_genshear")
                ng_threads["tile_genshear"] = 1
            rc, wall_s, cpu_s, rss, log_p = self.runner.run_targets(
                task.task_id,
                targets,
                allowed_rules=tuple(ng_rules),
                cores=task.cpus,
                mem_gb=task.mem_gb,
                set_threads=ng_threads,
                use_gpu=task.wants_gpu,
                cpu_ids=cpu_ids,
                stop_event=self._stop,
            )
            if rc != 0:
                raise RuntimeError(log_p.read_text(errors="replace")[-1500:])
            tc = time.monotonic()
            tshared = self._tile_shared(tile)
            if self.shape_estimator in ("metacal", "both"):
                cdir = f"run_sp_tile_ngmix_Ng{k}u"
                publish_dir_atomic(
                    tlocal / "output" / cdir,
                    tshared / "output" / cdir,
                    replace_existing=True,
                )
                copy_file_atomic(
                    tlocal / "manifests" / f"tile_ngmix_{k}.json",
                    tshared / "manifests" / f"tile_ngmix_{k}.json",
                )
            if self.shape_estimator in ("genshear", "both"):
                gdir = f"run_sp_tile_genshear_Gs{k}u"
                publish_dir_atomic(
                    tlocal / "output" / gdir,
                    tshared / "output" / gdir,
                    replace_existing=True,
                )
                copy_file_atomic(
                    tlocal / "manifests" / f"tile_genshear_{k}.json",
                    tshared / "manifests" / f"tile_genshear_{k}.json",
                )
            # Persist single_epoch outputs if written.
            se_local = self.local_products / "single_epoch"
            if se_local.is_dir():
                copy_tree_into(se_local, self.shared_products_dir / "single_epoch")
            # Warm shared numba cache once.
            local_nb = self.local_work / ".numba-cache"
            shared_nb = self.shared_run_dir / ".numba-cache"
            if local_nb.is_dir() and not shared_nb.exists():
                publish_dir_atomic(local_nb, shared_nb)
            copy_s += time.monotonic() - tc
            return wall_s, cpu_s, copy_s, rss, t_start, time.time()

        if task.kind == "tile_finalize":
            tile = task.key
            copy_s += self._ensure_local_tile_stage(tile, need_chunks=True)
            copy_s += self._ensure_local_vignets(tile)
            tlocal = self._tile_local(tile)
            tprod = self._tile_prod_local(tile)
            chain = [
                tlocal / "manifests" / "tile_detect.json",
                tlocal / "manifests" / "tile_tractor.json",
                tlocal / "manifests" / "tile_frostz.json",
                tlocal / "manifests" / "tile_vignets.json",
            ]
            for k in range(1, self.graph.ngmix_chunks + 1):
                chain.append(tlocal / "manifests" / f"tile_ngmix_{k}.json")
                chain.append(tlocal / "output" / f"run_sp_tile_ngmix_Ng{k}u")
                chain.append(tlocal / "manifests" / f"tile_genshear_{k}.json")
            normalize_monotonic_mtimes(chain)
            targets = [
                str(tprod / f"final_cat-{tile}.hdf5"),
                str(tprod / "tile_make_cat.json"),
            ]
            rc, wall_s, cpu_s, rss, log_p = self.runner.run_targets(
                task.task_id,
                targets,
                allowed_rules=UNIT_RULES["tile_finalize"],
                cores=task.cpus,
                mem_gb=task.mem_gb,
                set_threads={"tile_merge_cats": task.cpus, "tile_make_cat": task.cpus},
                cpu_ids=cpu_ids,
                stop_event=self._stop,
            )
            if rc != 0:
                raise RuntimeError(log_p.read_text(errors="replace")[-1500:])
            tc = time.monotonic()
            tprod_shared = self._tile_prod_shared(tile)
            copy_file_atomic(
                tprod / f"final_cat-{tile}.hdf5",
                tprod_shared / f"final_cat-{tile}.hdf5",
            )
            copy_file_atomic(
                tprod / "tile_make_cat.json",
                tprod_shared / "tile_make_cat.json",
            )
            # Clean local & shared tile intermediates immediately.
            shutil.rmtree(tlocal, ignore_errors=True)
            shutil.rmtree(self._tile_stamps_local(tile), ignore_errors=True)
            shutil.rmtree(self._tile_shared(tile), ignore_errors=True)
            shutil.rmtree(self._tile_stamps_shared(tile), ignore_errors=True)
            self._local_tiles_vignets.discard(tile)
            self.queue.release_tile_owner(tile)
            copy_s += time.monotonic() - tc
            return wall_s, cpu_s, copy_s, rss, t_start, time.time()

        raise ValueError(f"Unknown task kind: {task.kind}")

    def _run_campaign_finalize(self) -> None:
        """Merge campaign-wide catalogues/maps once all tiles are finalized."""
        assert self.graph is not None and self.runner is not None
        fin_id = "campaign_finalize:all"
        if fin_id in self.queue.scan_done():
            return
        if not self.queue.try_claim(fin_id, self.worker_id):
            return
        try:
            campaign = str(self.cfg["run"])
            targets: list[str] = []
            if flag(self.cfg.get("merge_final_cat"), True):
                targets.append(str(self.shared_products_dir / f"final_cat_{campaign}.hdf5"))
            if self.persists_psf and flag(self.cfg.get("merge_star_cat"), True):
                targets.append(str(self.shared_products_dir / f"full_starcat_{campaign}.hdf5"))
            if self.persists_psf and flag(self.cfg.get("merge_exposure_maps"), True):
                targets += [
                    str(self.shared_products_dir / f"{m}_{campaign}.hsp")
                    for m in ("npoint", "ntaken", "nexp", "nflagged")
                ]
            wall_s, cpu_s, rss = 0.0, 0.0, 0.0
            if targets and hasattr(self, "_sandbox"):
                merge_cfg = self._write_unit_config(
                    self.local_root / "unit_config_merge.yaml",
                    ngmix_chunks=self.graph.ngmix_chunks,
                    image=self._sandbox,
                    gpu_mode=False,
                    use_shared_products=True,
                )
                rc, wall_s, cpu_s, rss, log_p = self.runner.run_targets(
                    fin_id,
                    targets,
                    allowed_rules=UNIT_RULES["campaign_finalize"],
                    cores=min(4, self.cpus),
                    mem_gb=min(16.0, self.mem_gb),
                    config_override=merge_cfg,
                    stop_event=self._stop,
                )
                if rc != 0:
                    raise RuntimeError(log_p.read_text(errors="replace")[-1500:])
            # Emit PSF header summary and gate verdicts via allocation.py.
            if self.persists_psf:
                headers = _alloc.psf_headers(self.shared_products_dir)
                atomic_write_json(self.shared_products_dir / "psf_headers.json", headers)
                tile_ini = (
                    WORKFLOW_DIR
                    / "config"
                    / ("cfis_image_sims" if self.cfg.get("input_type") == "image_sims" else "cfis")
                    / f"config_tile_PiViVi_{self.psf_model}.ini"
                )
                if tile_ini.is_file():
                    gate = _alloc.psf_gate(headers, tile_ini, self.cfg.get("psf_star_thresh"))
                    atomic_write_json(self.shared_products_dir / "psf_gate.json", gate)
            self.queue.mark_done(fin_id, self.worker_id, {"wall_s": round(wall_s, 2)})
            self.queue.append_telemetry(
                {
                    "task_id": fin_id,
                    "kind": "campaign_finalize",
                    "worker_id": self.worker_id,
                    "wall_s": round(wall_s, 2),
                    "cpu_s": round(cpu_s, 2),
                    "maxrss_gb": round(rss, 2),
                    "at": now_iso(),
                }
            )
        except Exception as exc:
            self.queue.mark_failed(fin_id, self.worker_id, str(exc))
            raise

    # --- main pull loop -----------------------------------------------------

    def run(self) -> int:
        # Install graceful shutdown handlers (only valid on main thread).
        if threading.current_thread() is threading.main_thread():
            def _handle_stop(signum: int, _frame: Any) -> None:
                print(f"[sp work] received signal {signum}; draining active units", flush=True)
                self._stop.set()

            signal.signal(signal.SIGTERM, _handle_stop)
            signal.signal(signal.SIGINT, _handle_stop)

        graph = self.prepare_campaign()
        self._reconcile_durable_products()
        last_hb = 0.0
        last_reap = 0.0
        idle_since: float | None = None

        free_cpus = self.cpus
        free_mem = self.mem_gb
        free_gpus = self.gpus
        avail_core_ids: list[int] = []
        if hasattr(os, "sched_getaffinity"):
            try:
                host_cores = sorted(os.sched_getaffinity(0))
                if len(host_cores) >= self.cpus:
                    avail_core_ids = host_cores[: self.cpus]
            except OSError:
                pass
        in_flight: dict[concurrent.futures.Future, tuple[ReadyTask, tuple[int, ...]]] = {}

        def _hb(force: bool = False) -> None:
            nonlocal last_hb
            now = time.monotonic()
            if force or (now - last_hb) >= DEFAULT_HEARTBEAT_SECONDS:
                self.queue.write_heartbeat(
                    self.worker_id,
                    {
                        "host": socket.gethostname(),
                        "pid": os.getpid(),
                        "cpus": self.cpus,
                        "mem_gb": self.mem_gb,
                        "gpus": self.gpus,
                        "gpu_stages": sorted(self.gpu_stages),
                        "active_tasks": [t.task_id for t, _ in in_flight.values()],
                    },
                )
                last_hb = now

        _hb(force=True)
        exit_code = 0

        try:
            with concurrent.futures.ThreadPoolExecutor(
                max_workers=max(4, self.cpus)
            ) as pool:
                while True:
                    _hb()
                    now = time.monotonic()
                    if (now - last_reap) >= 30.0:
                        reaped = self.queue.reap_stale(self.worker_id)
                        if reaped:
                            print(f"[sp work] reaped {len(reaped)} stale claim(s)", flush=True)
                        last_reap = now

                    # Collect finished futures.
                    done_futs = [f for f in list(in_flight) if f.done()]
                    for fut in done_futs:
                        task, pinned = in_flight.pop(fut)
                        free_cpus += task.cpus
                        if pinned:
                            avail_core_ids.extend(pinned)
                            avail_core_ids.sort()
                        free_mem += task.mem_gb
                        if task.wants_gpu:
                            free_gpus += 1
                        try:
                            wall_s, cpu_s, copy_s, rss, t_start, t_end = fut.result()
                            self.queue.mark_done(
                                task.task_id,
                                self.worker_id,
                                {
                                    "wall_s": round(wall_s, 2),
                                    "cpu_s": round(cpu_s, 2),
                                    "copy_s": round(copy_s, 2),
                                    "maxrss_gb": round(rss, 2),
                                },
                            )
                            self.queue.append_telemetry(
                                {
                                    "task_id": task.task_id,
                                    "kind": task.kind,
                                    "key": task.key,
                                    "chunk": task.chunk,
                                    "worker_id": self.worker_id,
                                    "host": socket.gethostname(),
                                    "cpus": task.cpus,
                                    "gpu": task.wants_gpu,
                                    "t_start": round(t_start, 3),
                                    "t_end": round(t_end, 3),
                                    "wall_s": round(wall_s, 2),
                                    "cpu_s": round(cpu_s, 2),
                                    "copy_s": round(copy_s, 2),
                                    "maxrss_gb": round(rss, 2),
                                    "at": now_iso(),
                                }
                            )
                            print(
                                f"[sp work] done {task.task_id} "
                                f"wall={wall_s:.1f}s cpu={cpu_s:.1f}s "
                                f"copy={copy_s:.1f}s rss={rss:.2f}GB",
                                flush=True,
                            )
                            if task.kind == "tile_finalize":
                                d_now = self.queue.scan_done()
                                done_tiles = {
                                    t for t in graph.tiles if f"tile_finalize:{t}" in d_now
                                }
                                self._reclaim_finished_exposures(done_tiles)
                        except Exception as exc:
                            attempts = self.queue.mark_failed(
                                task.task_id, self.worker_id, str(exc)
                            )
                            print(
                                f"[sp work] FAIL {task.task_id} (attempt {attempts}): "
                                f"{str(exc)[-300:]}",
                                file=sys.stderr,
                                flush=True,
                            )

                    if self._stop.is_set():
                        if not in_flight:
                            exit_code = 143
                            break
                        time.sleep(0.5)
                        continue

                    done_set = self.queue.scan_done()
                    done_tiles = {
                        t for t in graph.tiles if f"tile_finalize:{t}" in done_set
                    }
                    if len(done_tiles) == len(graph.tiles):
                        if not in_flight:
                            self._reclaim_finished_exposures(done_tiles)
                            self._run_campaign_finalize()
                            break
                        time.sleep(0.5)
                        continue

                    claims = set(self.queue.scan_claims())
                    failures = self.queue.scan_failures()
                    tile_owners = self.queue.scan_owners()
                    candidates = plan_ready_tasks(
                        graph,
                        done_set,
                        claims,
                        failures,
                        has_tractor=self.has_tractor,
                        has_frostz_separate=self.has_frostz_separate,
                        worker_cpus=self.cpus,
                        worker_gpus=self.gpus,
                        gpu_stages=self.gpu_stages,
                        active_gpu_stages=self.queue.active_gpu_stages(),
                        local_exps=set(self._local_exps),
                        local_tiles_vignets=set(self._local_tiles_vignets),
                        worker_id=self.worker_id,
                        tile_owners=tile_owners,
                        soft_exp_cap=self.soft_exp_cap,
                        max_active_tiles=self.max_active_tiles,
                        tractor_cpus=self.tractor_cpus,
                    )

                    launched = 0
                    for cand in candidates:
                        if cand.cpus > free_cpus:
                            continue
                        if cand.mem_gb > free_mem and in_flight:
                            continue
                        if cand.wants_gpu and free_gpus <= 0:
                            continue
                        if not self.queue.try_claim(
                            cand.task_id,
                            self.worker_id,
                            {"kind": cand.kind, "cpus": cand.cpus, "gpu": cand.wants_gpu},
                        ):
                            continue
                        free_cpus -= cand.cpus
                        pinned: tuple[int, ...] = ()
                        if len(avail_core_ids) >= cand.cpus:
                            pinned = tuple(avail_core_ids[: cand.cpus])
                            del avail_core_ids[: cand.cpus]
                        free_mem -= cand.mem_gb
                        if cand.wants_gpu:
                            free_gpus -= 1
                        fut = pool.submit(self._execute_task, cand, pinned or None)
                        in_flight[fut] = (cand, pinned)
                        launched += 1
                        idle_since = None
                        print(
                            f"[sp work] start {cand.task_id} "
                            f"({cand.cpus}c{' +gpu' if cand.wants_gpu else ''}, "
                            f"free={free_cpus}c)",
                            flush=True,
                        )

                    if not in_flight and launched == 0:
                        if not candidates and not claims:
                            # Nothing ready and nothing claimed -> permanently failed.
                            print(
                                f"[sp work] no claimable tasks left "
                                f"({len(done_tiles)}/{len(graph.tiles)} tiles done, "
                                f"{len(failures)} failed)",
                                file=sys.stderr,
                                flush=True,
                            )
                            exit_code = 1
                            break
                        if self.gpu_idle_exit is not None and self.gpus > 0:
                            if idle_since is None:
                                idle_since = time.monotonic()
                            elif (time.monotonic() - idle_since) >= self.gpu_idle_exit:
                                print(
                                    f"[sp work] GPU idle for {self.gpu_idle_exit:.0f}s; exiting cleanly",
                                    flush=True,
                                )
                                break
                    time.sleep(self.poll_seconds if launched == 0 else 0.2)
        finally:
            for task, _ in list(in_flight.values()):
                self.queue.release_claim(task.task_id, self.worker_id)
            for t in list(self._local_tiles_vignets):
                self.queue.release_tile_owner(t, self.worker_id)
            self.queue.remove_heartbeat(self.worker_id)
            if self._gpu_procs:
                gpu_servers.stop(self._gpu_procs)
            shutil.rmtree(self.local_root, ignore_errors=True)

        return exit_code


# ---------------------------------------------------------------------------
# CLI: dry-run & status views
# ---------------------------------------------------------------------------


def print_status(worker: PullWorker) -> int:
    camp = safe_read_json(worker.queue.root / "campaign.json")
    if not isinstance(camp, dict):
        print(f"No campaign state yet at {worker.queue.root}")
        return 0
    graph = CampaignGraph.from_dict(camp)
    done = worker.queue.scan_done()
    claims = worker.queue.scan_claims()
    fails = worker.queue.scan_failures()
    workers = worker.queue.live_workers()

    n_tiles = len(graph.tiles)
    n_exps = len(graph.exp_to_tiles)
    done_tiles = sum(1 for t in graph.tiles if f"tile_finalize:{t}" in done)
    done_exps = sum(1 for e in graph.exp_to_tiles if f"exp_prep:{e}" in done)
    print(f"Campaign: {worker.cfg['run']} ({n_tiles} tiles, {n_exps} unique exposures, "
          f"{graph.ngmix_chunks} ngmix chunks/tile)")
    print(f"Progress: tiles {done_tiles}/{n_tiles}, exposures {done_exps}/{n_exps}, "
          f"active claims {len(claims)}, failures {len(fails)}, live workers {len(workers)}")
    if worker.queue.telemetry_path.is_file():
        by_kind: dict[str, list[dict[str, Any]]] = {}
        total_cpu = 0.0
        total_copy = 0.0
        for line in worker.queue.telemetry_path.read_text().splitlines():
            rec = json.loads(line)
            by_kind.setdefault(rec["kind"], []).append(rec)
            total_cpu += float(rec.get("cpu_s") or 0.0)
            total_copy += float(rec.get("copy_s") or 0.0)
        print(f"Totals: {total_cpu / 3600.0:.2f} CPU-h measured, copy overhead {total_copy:.1f}s")
        for kind, recs in sorted(by_kind.items()):
            walls = sorted(float(r.get("wall_s") or 0.0) for r in recs)
            med = walls[len(walls) // 2]
            cpu_sum = sum(float(r.get("cpu_s") or 0.0) for r in recs)
            max_rss = max(float(r.get("maxrss_gb") or 0.0) for r in recs)
            print(f"  {kind:18s} n={len(recs):4d}  med_wall={med:6.1f}s  "
                  f"cpu={cpu_sum / 3600.0:5.2f}h  peak_rss={max_rss:5.2f}GB")
    return 0


def print_dry_run(worker: PullWorker) -> int:
    tiles = read_tiles(worker.cfg["tile_list"])
    chunks = choose_ngmix_chunks(worker.cfg, worker.cpus)
    camp_path = worker.queue.root / "campaign.json"
    existing = safe_read_json(camp_path)
    if isinstance(existing, dict) and set(existing.get("tiles", ())) == set(tiles):
        graph = CampaignGraph.from_dict(existing)
    elif worker.shared_index_db.is_file():
        graph = CampaignGraph.from_index_db(tiles, worker.shared_index_db, chunks)
    else:
        print(
            f"[sp work --dry-run] {worker.cfg['run']}: {len(tiles)} tiles, "
            f"{chunks} ngmix chunks/tile, worker={worker.cpus}c/{worker.mem_gb:.0f}GB"
            f"{f'/{worker.gpus}gpu' if worker.gpus else ''} "
            f"(index not yet built at {worker.shared_index_db})"
        )
        return 0
    admitted, admitted_exps = graph.admitted_window(
        set(), set(), set(), set(),
        soft_exp_cap=worker.soft_exp_cap,
        max_active_tiles=worker.max_active_tiles,
    )
    pairs = sum(len(v) for v in graph.tile_to_exps.values())
    print(
        f"[sp work --dry-run] {worker.cfg['run']}: {len(graph.tiles)} tiles, "
        f"{len(graph.exp_to_tiles)} unique exposures ({pairs} tile-exp pairs, "
        f"{pairs / max(1, len(graph.exp_to_tiles)):.2f}x sharing), "
        f"{graph.ngmix_chunks} ngmix chunks/tile"
    )
    print(
        f"  worker: {worker.cpus}c, {worker.mem_gb:.1f}GB, {worker.gpus} GPU(s) "
        f"(gpu_stages={sorted(worker.gpu_stages)})"
    )
    print(f"  wavefront order (first 10): {', '.join(graph.tiles[:10])}")
    print(f"  initial window: {len(admitted)} tile(s), {len(admitted_exps)} exposure(s)")
    return 0


def main(argv: list[str] | None = None) -> int:
    # Raise soft RLIMIT_NPROC if below hard limit (Candide defaults to 1,280).
    try:
        soft, hard = resource.getrlimit(resource.RLIMIT_NPROC)
        if soft < hard:
            resource.setrlimit(resource.RLIMIT_NPROC, (hard, hard))
    except (OSError, ValueError):
        pass

    p = argparse.ArgumentParser(
        prog="sp work",
        description="Run a generic ShapePipe pull worker against a shared campaign queue.",
    )
    p.add_argument("-c", "--config", required=True, type=Path, help="Run config YAML")
    p.add_argument("--cores", "--cpus", dest="cpus", type=int, default=None)
    p.add_argument("--mem-gb", type=float, default=None)
    p.add_argument("--gpus", type=int, default=None)
    p.add_argument("--local-root", type=Path, default=None)
    p.add_argument("--soft-exp-cap", type=int, default=DEFAULT_SOFT_EXP_CAP)
    p.add_argument("--max-active-tiles", type=int, default=DEFAULT_MAX_ACTIVE_TILES)
    p.add_argument("--stale-seconds", type=float, default=DEFAULT_STALE_SECONDS)
    p.add_argument("--poll-seconds", type=float, default=DEFAULT_POLL_SECONDS)
    p.add_argument("--gpu-idle-exit", type=float, default=None)
    p.add_argument("--stage-stamps", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--status", action="store_true")
    args = p.parse_args(argv)

    worker = PullWorker(
        args.config,
        cpus=args.cpus,
        mem_gb=args.mem_gb,
        gpus=args.gpus,
        local_root=args.local_root,
        soft_exp_cap=args.soft_exp_cap,
        max_active_tiles=args.max_active_tiles,
        stale_seconds=args.stale_seconds,
        poll_seconds=args.poll_seconds,
        gpu_idle_exit=args.gpu_idle_exit,
        stage_stamps=args.stage_stamps,
    )
    if args.status:
        return print_status(worker)
    if args.dry_run:
        return print_dry_run(worker)
    return worker.run()


if __name__ == "__main__":
    raise SystemExit(main())
