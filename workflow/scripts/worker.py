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

# Default per-unit CPU resource claims (measured on Candide EPYC 9335 and
# Alliance Fir/Nibi).  tile_ngmix memory adapts to ngmix_backend via allocation.py.
UNIT_SPECS: dict[str, tuple[int, float]] = {
    "exp_prep": (4, 6.0),
    "tile_detect": (2, 8.0),
    "tile_tractor": (8, 16.0),
    "tile_vignets": (4, 16.0),
    "tile_ngmix": (1, 1.5),
    "tile_finalize": (4, 8.0),
}

UNIT_PRIORITY: dict[str, int] = {
    "tile_finalize": 0,
    "tile_ngmix": 1,
    "tile_vignets": 2,
    "tile_tractor": 3,
    "tile_detect": 4,
    "exp_prep": 5,
}

DEFAULT_SOFT_EXP_CAP = 36
DEFAULT_MAX_ACTIVE_TILES = 16
DEFAULT_STALE_SECONDS = 180.0
DEFAULT_HEARTBEAT_SECONDS = 20.0
DEFAULT_POLL_SECONDS = 1.5
MAX_TASK_RETRIES = 2

# Runners inside run_sp_exp_SxSePsf never read by downstream tile stages.
_EXP_PSF_CACHE_SKIP_DIRS = frozenset(
    {
        "mask_query_runner",
        "setools_runner",
        "star_colour_runner",
        "psfex_reg_runner",
        "psfex_interp_runner",
        "logs",
        "tmp",
    }
)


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
    try:
        tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
        os.replace(tmp, path)
    except Exception:
        tmp.unlink(missing_ok=True)
        raise


def safe_read_json(path: Path) -> Any | None:
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return None


def atomic_create_exclusive(path: Path, payload: bytes) -> bool:
    """Atomically create ``path`` containing ``payload`` iff it does not exist.

    Uses write-temp + ``os.link`` + ``os.unlink`` so concurrent readers on
    NFSv3/v4 or Lustre never see a 0-byte claim file.  Checks ``st_nlink == 2``
    on ``FileExistsError`` to handle lost NFSv4 LINK replies cleanly.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f".{path.name}.{os.getpid()}.{threading.get_ident()}.tmp"
    try:
        tmp.write_bytes(payload)
        try:
            os.link(tmp, path)
            return True
        except FileExistsError:
            try:
                return tmp.stat().st_nlink >= 2
            except OSError:
                return False
        except OSError as exc:
            if exc.errno not in (errno.EPERM, errno.EXDEV, errno.ENOTSUP, errno.EOPNOTSUPP):
                raise
    finally:
        tmp.unlink(missing_ok=True)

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


def rmtree_atomic(path: Path) -> None:
    """Move ``path`` to a hidden sibling before removing so readers never see partial deletes."""
    if not path.exists():
        return
    trash = path.parent / f".reclaim.{path.name}.{os.getpid()}.{threading.get_ident()}"
    try:
        os.rename(path, trash)
        target = trash
    except OSError:
        target = path
    shutil.rmtree(target, ignore_errors=True)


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
    """Copy non-hidden files from ``src`` into ``dst``, ignoring transient ``.tmp`` siblings."""
    if not src.exists():
        return
    dst.mkdir(parents=True, exist_ok=True)
    for root, dirs, files in os.walk(src):
        rel = Path(root).relative_to(src)
        # Always skip hidden temporary directories/files published concurrently by sibling workers.
        dirs[:] = [d for d in dirs if not d.startswith(".")]
        files = [f for f in files if not f.startswith(".")]
        if ignore is not None:
            ignored = set(ignore(root, dirs + files))
            dirs[:] = [d for d in dirs if d not in ignored]
            files = [f for f in files if f not in ignored]
        target_dir = dst / rel
        target_dir.mkdir(parents=True, exist_ok=True)
        for fname in files:
            sfile = Path(root) / fname
            dfile = target_dir / fname
            try:
                if sfile.is_symlink():
                    if dfile.is_symlink() or dfile.exists():
                        dfile.unlink(missing_ok=True)
                    dfile.symlink_to(os.readlink(sfile))
                elif not dfile.exists():
                    copy_file_atomic(sfile, dfile)
            except FileNotFoundError:
                continue


def flag(value: Any, default: bool = False) -> bool:
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        return value.strip().lower() in ("1", "true", "yes", "on")
    return bool(value)


def normalize_monotonic_mtimes(paths: list[Path]) -> None:
    """Ensure existing paths have non-decreasing mtimes for cross-worker finalize."""
    prev = 0.0
    for p in paths:
        if not p.exists():
            continue
        mtime = p.stat().st_mtime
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
    """Order tiles greedily by minimum live exposure cutwidth."""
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
    """Pick the campaign chunk count once during prepare."""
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
    requested_tiles: list[str] = field(default_factory=list)
    exp_to_tiles: dict[str, list[str]] = field(init=False)
    tile_rank: dict[str, int] = field(init=False)

    def __post_init__(self) -> None:
        self.tiles = wavefront_tile_order(self.tiles, self.tile_to_exps)
        if not self.requested_tiles:
            self.requested_tiles = list(self.tiles)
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
            "requested_tiles": self.requested_tiles,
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
            requested_tiles=list(data.get("requested_tiles") or data["tiles"]),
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
            requested_tiles=list(tiles),
        )

    def admitted_window(
        self,
        done_tiles: set[str],
        started_tiles: set[str],
        done_exps: set[str],
        claimed_exps: set[str],
        *,
        failed_tiles: set[str] | None = None,
        soft_exp_cap: int = DEFAULT_SOFT_EXP_CAP,
        max_active_tiles: int = DEFAULT_MAX_ACTIVE_TILES,
    ) -> tuple[list[str], set[str]]:
        """Deadlock-free wavefront admission that drops permanently failed tiles."""
        terminal = done_tiles | (failed_tiles or set())
        admitted: list[str] = []
        admitted_set: set[str] = set()
        admitted_exps: set[str] = set()

        live_cached: set[str] = set()
        for e, consumers in self.exp_to_tiles.items():
            if (e in done_exps or e in claimed_exps) and any(
                t not in terminal for t in consumers
            ):
                live_cached.add(e)

        # 1. Always keep every started non-terminal tile and all of its exposures.
        for t in self.tiles:
            if t not in terminal and t in started_tiles:
                admitted.append(t)
                admitted_set.add(t)
                admitted_exps.update(self.tile_to_exps.get(t, ()))

        # 2. Admit new non-terminal tiles in wavefront order within soft bounds.
        for t in self.tiles:
            if t in terminal or t in admitted_set:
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
# Shared POSIX queue store (bijective filenames, O(1) scans, race-free locks)
# ---------------------------------------------------------------------------


def task_filename(task_id: str) -> str:
    """Bijective filename for ``task_id`` (``:`` <-> ``__``)."""
    return task_id.replace(":", "__") + ".json"


def task_id_from_filename(fname: str) -> str | None:
    if fname.startswith(".") or not fname.endswith(".json"):
        return None
    return fname[:-5].replace("__", ":")


class QueueStore:
    """Shared-filesystem state under ``<run_dir>/queue/`` (NFS/Lustre safe)."""

    def __init__(self, queue_dir: Path, stale_seconds: float = DEFAULT_STALE_SECONDS):
        self.root = queue_dir
        self.claims_dir = queue_dir / "claims"
        self.done_dir = queue_dir / "done"
        self.failed_dir = queue_dir / "failed"
        self.failed_logs_dir = queue_dir / "failed_logs"
        self.workers_dir = queue_dir / "workers"
        self.owners_dir = queue_dir / "owners"
        self.telemetry_path = queue_dir / "telemetry.jsonl"
        self.stale_seconds = stale_seconds
        for d in (
            self.root,
            self.claims_dir,
            self.done_dir,
            self.failed_dir,
            self.failed_logs_dir,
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
            if p.name.startswith("."):
                continue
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

    # --- O(1) directory-listing scans (no per-file opens on hot path) -------

    def _list_task_ids(self, directory: Path) -> set[str]:
        out: set[str] = set()
        try:
            for entry in os.scandir(directory):
                tid = task_id_from_filename(entry.name)
                if tid is not None:
                    out.add(tid)
        except FileNotFoundError:
            pass
        return out

    def scan_done(self) -> set[str]:
        return self._list_task_ids(self.done_dir)

    def scan_active_claims(self, done_set: set[str] | None = None) -> set[str]:
        """Return currently active claims (excluding claims kept for done tasks)."""
        done = self.scan_done() if done_set is None else done_set
        return self._list_task_ids(self.claims_dir) - done

    def scan_failures(self) -> dict[str, dict[str, Any]]:
        out: dict[str, dict[str, Any]] = {}
        for p in self.failed_dir.glob("*.json"):
            if p.name.startswith("."):
                continue
            data = safe_read_json(p)
            if isinstance(data, dict) and "task_id" in data:
                out[data["task_id"]] = data
        return out

    def clear_failures(self) -> int:
        n = 0
        for p in list(self.failed_dir.glob("*.json")):
            p.unlink(missing_ok=True)
            n += 1
        return n

    def scan_owners(self) -> dict[str, str]:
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
        """Atomically claim ``task_id``.

        Claims of finished tasks stay in place alongside ``done/<task>.json`` so
        ``try_claim`` never races with ``mark_done``; only preemption, failure,
        or stale-reaping unlinks an unfinished claim.
        """
        if (self.done_dir / task_filename(task_id)).exists():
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
        if (self.done_dir / task_filename(task_id)).exists():
            return
        claim_path = self.claims_dir / task_filename(task_id)
        if worker_id is not None:
            data = safe_read_json(claim_path)
            if isinstance(data, dict) and data.get("worker_id") != worker_id:
                return
        claim_path.unlink(missing_ok=True)

    def mark_done(
        self, task_id: str, worker_id: str, meta: dict[str, Any] | None = None
    ) -> None:
        """Write durable ``done`` marker and keep the claim file as a permanent guard."""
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

    def clear_task_state(self, task_id: str) -> None:
        """Clear both done marker and claim file (used when rescheduling lost local stamps)."""
        (self.done_dir / task_filename(task_id)).unlink(missing_ok=True)
        (self.claims_dir / task_filename(task_id)).unlink(missing_ok=True)

    def mark_failed(
        self, task_id: str, worker_id: str, error: str, log_path: Path | None = None
    ) -> int:
        fail_path = self.failed_dir / task_filename(task_id)
        prev = safe_read_json(fail_path) or {}
        attempts = int(prev.get("attempts") or 0) + 1
        saved_log = ""
        if log_path is not None and log_path.is_file():
            dst = self.failed_logs_dir / f"{task_filename(task_id)[:-5]}.attempt{attempts}.log"
            try:
                copy_file_atomic(log_path, dst)
                saved_log = str(dst)
            except OSError:
                pass
        atomic_write_json(
            fail_path,
            {
                "task_id": task_id,
                "worker_id": worker_id,
                "attempts": attempts,
                "error": error[-2000:],
                "log": saved_log,
                "ts": time.time(),
                "at": now_iso(),
            },
        )
        self.release_claim(task_id, worker_id)
        return attempts

    # --- race-free short-lived atomic lock (rename-before-unlink takeover) --

    def acquire_lock(self, name: str, worker_id: str, stale_s: float = 120.0) -> bool:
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
            stale_sig = (data.get("worker_id"), data.get("ts"))
            # Atomic rename-away takeover; verify we removed the stale lock, not a fresh holder.
            stale_dst = self.root / f".{name}.stale.{os.getpid()}.{threading.get_ident()}"
            try:
                os.rename(lock_path, stale_dst)
            except FileNotFoundError:
                return False
            except OSError:
                return False
            moved = safe_read_json(stale_dst)
            if isinstance(moved, dict) and (moved.get("worker_id"), moved.get("ts")) != stale_sig:
                # A live worker won the lock before our rename; restore it safely.
                try:
                    if not lock_path.exists():
                        os.link(stale_dst, lock_path)
                except OSError:
                    pass
                stale_dst.unlink(missing_ok=True)
                return False
            stale_dst.unlink(missing_ok=True)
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
        if record.get("host") == socket.gethostname():
            pid = int(record.get("pid") or 0)
            if pid > 0 and not _pid_alive(pid):
                return True
        ts = float(record.get("ts") or 0.0)
        return (now - ts) > limit

    def reap_stale(
        self,
        worker_id: str,
        *,
        shared_tiles_dir: Path | None = None,
        shared_stamps_dir: Path | None = None,
    ) -> tuple[list[str], list[str]]:
        """Reap dead claims and dead CPU tile owners.

        Returns ``(reaped_claims, reset_vignet_tiles)``.  When a CPU tile owner
        dies before ``tile_finalize`` and stamps were not staged to shared disk,
        resets ``tile_vignets:<tile>`` so a surviving worker reschedules it with
        its full 4-core / 16 GB budget while keeping all finished ngmix chunks.
        """
        lock_stale = max(60.0, self.stale_seconds)
        if not self.acquire_lock("reap", worker_id, stale_s=lock_stale):
            return [], []
        reaped: list[str] = []
        reset_vignets: list[str] = []
        try:
            done_set = self.scan_done()
            for p in list(self.claims_dir.glob("*.json")):
                tid = task_id_from_filename(p.name)
                if tid is None or tid in done_set:
                    continue
                data = safe_read_json(p)
                if not isinstance(data, dict):
                    continue
                if self._is_owner_dead(data):
                    p.unlink(missing_ok=True)
                    reaped.append(tid)

            # Reap dead CPU tile owners AND any unfinished tile whose tile_vignets
            # finished without staged stamps or a live owner (e.g. after preemption).
            live_owners: set[str] = set()
            for p in list(self.owners_dir.glob("*.json")):
                if p.name.startswith("."):
                    continue
                data = safe_read_json(p)
                if not isinstance(data, dict):
                    continue
                tile = str(data.get("tile") or "")
                if self._is_owner_dead(data):
                    p.unlink(missing_ok=True)
                elif tile:
                    live_owners.add(tile)

            for tid in list(done_set):
                if not tid.startswith("tile_vignets:"):
                    continue
                tile = tid.split(":", 1)[1]
                if f"tile_finalize:{tile}" in done_set or tile in live_owners:
                    continue
                has_staged = bool(
                    shared_stamps_dir is not None
                    and (shared_stamps_dir / tile[:2] / tile).is_dir()
                )
                if not has_staged:
                    self.clear_task_state(tid)
                    if shared_tiles_dir is not None:
                        (
                            shared_tiles_dir
                            / tile[:2]
                            / tile
                            / "manifests"
                            / "tile_vignets.json"
                        ).unlink(missing_ok=True)
                    reset_vignets.append(tile)

            now = time.time()
            for p in list(self.workers_dir.glob("*.json")):
                if p.name.startswith("."):
                    continue
                data = safe_read_json(p)
                if isinstance(data, dict) and (now - float(data.get("ts") or 0.0)) > self.stale_seconds * 2:
                    p.unlink(missing_ok=True)
        finally:
            self.release_lock("reap", worker_id)
        return reaped, reset_vignets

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


def compute_failed_sets(
    graph: CampaignGraph,
    failures: dict[str, dict[str, Any]],
    max_retries: int = MAX_TASK_RETRIES,
) -> tuple[set[str], set[str]]:
    """Return ``(failed_exps, failed_tiles)`` for tasks that exhausted retries."""
    perm = {
        tid
        for tid, rec in failures.items()
        if int((rec or {}).get("attempts") or 0) >= max_retries
    }
    failed_exps = {
        e for e in graph.exp_to_tiles if f"exp_prep:{e}" in perm
    }
    failed_tiles: set[str] = set()
    for t in graph.tiles:
        if any(e in failed_exps for e in graph.tile_to_exps.get(t, ())):
            failed_tiles.add(t)
            continue
        if any(
            f"{st}:{t}" in perm
            for st in ("tile_detect", "tile_tractor", "tile_vignets", "tile_finalize")
        ) or any(
            f"tile_ngmix:{t}:{k}" in perm for k in range(1, graph.ngmix_chunks + 1)
        ):
            failed_tiles.add(t)
    return failed_exps, failed_tiles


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
    ngmix_backend: str = "numba",
    ngmix_mem_gb: float | None = None,
    soft_exp_cap: int = DEFAULT_SOFT_EXP_CAP,
    max_active_tiles: int = DEFAULT_MAX_ACTIVE_TILES,
    tractor_cpus: int = 8,
    max_retries: int = MAX_TASK_RETRIES,
) -> list[ReadyTask]:
    """Return ready tasks in deterministic scheduling priority order."""

    def blocked_by_fail(tid: str) -> bool:
        return int((failures.get(tid) or {}).get("attempts") or 0) >= max_retries

    done_tiles = {t for t in graph.tiles if f"tile_finalize:{t}" in done}
    failed_exps, failed_tiles = compute_failed_sets(graph, failures, max_retries)
    terminal_tiles = done_tiles | failed_tiles
    done_exps = {e for e in graph.exp_to_tiles if f"exp_prep:{e}" in done}
    claimed_exps = {e for e in graph.exp_to_tiles if f"exp_prep:{e}" in claimed}

    started_tiles: set[str] = set()
    for t in graph.tiles:
        if t in terminal_tiles:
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
        failed_tiles=failed_tiles,
        soft_exp_cap=soft_exp_cap,
        max_active_tiles=max_active_tiles,
    )

    ready: list[ReadyTask] = []
    need_phot = has_tractor or has_frostz_separate
    default_ng_mem = (
        ngmix_mem_gb
        if ngmix_mem_gb is not None
        else float(_alloc.NGMIX_MEM_MB.get(ngmix_backend, 14000)) / 1024.0
    )

    def _spec(kind: str) -> tuple[int, float]:
        c, m = UNIT_SPECS[kind]
        if kind == "tile_tractor":
            c = max(1, min(int(tractor_cpus), int(worker_cpus)))
        elif kind == "tile_ngmix":
            c = 1
            m = default_ng_mem
        else:
            c = max(1, min(c, int(worker_cpus)))
        return c, m

    for rank, t in enumerate(admitted_tiles):
        if t in terminal_tiles:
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

        # tile_ngmix chunks (skip on CPU-only workers if ngmix_backend is strictly 'jax')
        if vig_done and tr_done and not owned_elsewhere:
            ngmix_on_gpu = "tile_ngmix" in gpu_stages and worker_gpus > 0
            if ngmix_backend == "jax" and not ngmix_on_gpu:
                pass
            else:
                hot = 0 if t in local_tiles_vignets else 1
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
        if exps_ready and det_done and tr_done and not vig_done and vig_id not in claimed and not blocked_by_fail(vig_id):
            c, m = _spec("tile_vignets")
            missing_local = sum(1 for e in texps if e not in local_exps)
            ready.append(
                ReadyTask(vig_id, "tile_vignets", t, None, UNIT_PRIORITY["tile_vignets"], (2, missing_local, rank, t), c, m)
            )

        # tile_tractor (and/or separate frostz)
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

    c_exp, m_exp = _spec("exp_prep")
    exp_gpu = "exp_prep" in gpu_stages and worker_gpus > 0
    for e in sorted(admitted_exps):
        eid = f"exp_prep:{e}"
        if e in done_exps or e in failed_exps or eid in claimed or blocked_by_fail(eid):
            continue
        unfinished_ranks = [
            graph.tile_rank[t]
            for t in graph.exp_to_tiles.get(e, ())
            if t not in terminal_tiles
        ]
        earliest = min(unfinished_ranks) if unfinished_ranks else 10**9
        remaining_for_earliest = (
            sum(
                1
                for oe in graph.tile_to_exps.get(graph.tiles[earliest], ())
                if oe not in done_exps
            )
            if unfinished_ranks
            else 10**9
        )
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


def allocation_mem_gb(
    cfg: dict[str, Any] | None = None,
    override_gb: float | None = None,
    *,
    gpus: int = 0,
) -> float:
    """Usable memory budget, matching ``allocation.py``'s 88% cap and tmp_reserve_gb."""
    if override_gb is not None and override_gb > 0:
        raw_gb = float(override_gb)
    else:
        raw_gb = 64.0
        try:
            raw_gb = _alloc.allocation_mem_mb() / 1024.0
        except SystemExit:
            try:
                with open("/proc/meminfo") as fh:
                    for line in fh:
                        if line.startswith("MemTotal:"):
                            raw_gb = int(line.split()[1]) / (1024.0 * 1024.0)
                            break
            except OSError:
                pass
    c = cfg or {}
    machine = str(c.get("machine") or "")
    entry = (c.get("machines") or {}).get(machine) or {}
    base_shards = dict(entry.get("shards") or {})
    if gpus > 0:
        base_shards = run_config.merge(base_shards, entry.get("gpu") or {})
    shards = run_config.merge(base_shards, c.get("shards") or {})
    tmp_reserve = float(shards.get("tmp_reserve_gb") or 0.0)
    usable = max(8.0, raw_gb * float(_alloc.MEM_FRACTION) - tmp_reserve)
    return round(usable, 2)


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


def unpack_image_sandbox(image_path: str, sandbox_dir: Path, tmp_dir: Path) -> Path:
    """Unpack a SIF once onto node-local disk using local temp space."""
    src = Path(image_path)
    if src.is_dir():
        return src
    if sandbox_dir.is_dir() and (sandbox_dir / "usr").exists():
        return sandbox_dir
    shutil.rmtree(sandbox_dir, ignore_errors=True)
    apptainer = shutil.which("apptainer") or shutil.which("singularity")
    if not apptainer:
        return src
    tmp_dir.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, TMPDIR=str(tmp_dir), APPTAINER_TMPDIR=str(tmp_dir))
    subprocess.run(
        [apptainer, "build", "--sandbox", str(sandbox_dir), str(src)],
        check=True,
        env=env,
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
            "--directory",
            str(smk_dir),
            *targets,
            "--executor",
            "local",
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


class UnitExecutionError(RuntimeError):
    """Carries the failing unit log path so it can be archived before cleanup."""

    def __init__(self, message: str, log_path: Path | None = None):
        super().__init__(message)
        self.log_path = log_path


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
        retry_failed: bool = False,
        runner: SnakemakeUnitRunner | None = None,
        worker_id: str | None = None,
    ):
        self.config_path = config_path.resolve()
        self.raw_cfg = yaml.safe_load(self.config_path.read_text()) or {}
        self.cfg = run_config.load(WORKFLOW_DIR / "config.yaml", self.config_path)
        self.machine = str(
            self.cfg.get("machine") or os.environ.get("SP_PROFILE") or "nibi"
        )
        self.cfg["machine"] = self.machine
        run_config.apply_defaults(self.cfg)
        if "ngmix_chunks" in self.raw_cfg:
            self.cfg["_explicit_ngmix_chunks"] = int(self.raw_cfg["ngmix_chunks"])

        self.cpus = allocation_cpus(cpus)
        self.gpus = int(gpus) if gpus is not None else len(gpu_servers.gpus())
        self.mem_gb = allocation_mem_gb(self.cfg, mem_gb, gpus=self.gpus)
        self.soft_exp_cap = soft_exp_cap
        self.max_active_tiles = max_active_tiles
        self.poll_seconds = poll_seconds
        self.gpu_idle_exit = gpu_idle_exit
        self.stage_stamps = stage_stamps
        self.retry_failed = retry_failed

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
            base = os.environ.get("SLURM_TMPDIR") or os.environ.get("TMPDIR") or "/tmp"
            self.local_root = Path(base) / f"sp-work-{self.worker_id}"
        self.local_work = self.local_root / "work"
        self.local_products = self.local_root / "products"
        self.local_tile_store = self.local_root / "tile-store"
        self.local_index_db = self.local_root / "index.sqlite"
        self.local_tag = hashlib.sha1(str(self.local_work).encode()).hexdigest()[:8] + "-"

        # Feature flags matching workflow/Snakefile defaults exactly.
        self.has_tractor = flag(self.cfg.get("tractor_photometry"), False)
        self.has_frostz = flag(self.cfg.get("frostz_photoz"), False)
        self.frostz_fused = (
            self.has_frostz
            and self.has_tractor
            and flag((self.cfg.get("frostz") or {}).get("fused_with_tractor"), True)
        )
        self.has_frostz_separate = self.has_frostz and not self.frostz_fused
        self.exposure_masking = str(self.cfg.get("exposure_masking") or "survey")
        self.psf_model = str(self.cfg.get("psf_model") or "psfex")
        self.persists_psf = self.psf_model == "psfex"
        self.tractor_cpus = int((self.cfg.get("tractor") or {}).get("n_workers") or 8)
        self.shape_estimator = str(self.cfg.get("shape_estimator") or "metacal").lower()
        self.ngmix_backend = str(self.cfg.get("ngmix_backend") or "stock").lower()
        eff_ngmix_be = (
            ("jax" if self.gpus > 0 else "numba")
            if self.ngmix_backend == "auto"
            else self.ngmix_backend
        )
        self.ngmix_mem_gb = float(_alloc.NGMIX_MEM_MB.get(eff_ngmix_be, 14000)) / 1024.0

        self.gpu_stages: set[str] = set()
        if self.gpus > 0:
            if self.ngmix_backend in ("jax", "auto"):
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
        self._sandbox: Path | None = None
        self._snapshot: Path | None = None
        self._prof_cpu: Path | None = None
        self._gpu_procs: list[Any] = []
        self._stop = threading.Event()
        self._hb_stop = threading.Event()
        self._lock = threading.Lock()
        self._stage_locks: dict[str, threading.Lock] = {}
        self._exp_publish_sem = threading.Semaphore(2)
        self._local_exps: set[str] = set()
        self._local_tiles_vignets: set[str] = set()
        self._active_task_ids: list[str] = []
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

    def _ensure_base_env(self) -> tuple[Path, Path, Path, str]:
        """Unpack container sandbox and build local code snapshot (chunk-independent)."""
        if self._sandbox is not None and self._snapshot is not None and self._prof_cpu is not None:
            smk_bin = shutil.which("snakemake") or ""
            return self._sandbox, self._snapshot, self._prof_cpu, smk_bin
        for d in (self.local_root, self.local_work, self.local_products, self.local_tile_store):
            d.mkdir(parents=True, exist_ok=True)
        img_str, _kind = _container.resolve_image(self.cfg.get("container"))
        sandbox = unpack_image_sandbox(img_str, self.local_root / "image", self.local_root / "tmp")
        os.environ["SP_SANDBOX"] = str(sandbox)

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
        smk_bin = shutil.which("snakemake")
        if not smk_bin:
            raise RuntimeError("sp work: snakemake not found on PATH")
        self._sandbox = sandbox
        self._snapshot = snapshot
        self._prof_cpu = prof_cpu
        return sandbox, snapshot, prof_cpu, smk_bin

    def _init_runner_for_graph(self, ngmix_chunks: int) -> None:
        """Write unit configs pinned to the campaign's authoritative ``ngmix_chunks``."""
        if self.runner is not None:
            return
        sandbox, snapshot, prof_cpu, smk_bin = self._ensure_base_env()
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

    def prepare_campaign(self) -> CampaignGraph:
        """Build or load ``queue/campaign.json`` BEFORE writing unit configs.

        Refuses a changed ``tile_list`` against an existing campaign so
        reclaimed exposures and chunk partitions never drift.
        """
        camp_path = self.queue.root / "campaign.json"
        q_index = self.queue.root / "index.sqlite"
        tiles = read_tiles(self.cfg["tile_list"])

        def _load_existing() -> CampaignGraph | None:
            existing = safe_read_json(camp_path)
            if not isinstance(existing, dict) or not q_index.is_file():
                return None
            existing_req = existing.get("requested_tiles") or existing.get("tiles", ())
            if set(existing_req) != set(tiles):
                raise ValueError(
                    f"tile_list changed for existing campaign at {camp_path}: "
                    f"existing has {len(existing_req)} tiles, "
                    f"config has {len(tiles)}. Use a fresh run_dir for a new tile set."
                )
            return CampaignGraph.from_dict(existing)

        def _publish_and_load_campaign(candidate: CampaignGraph) -> CampaignGraph:
            payload = (json.dumps(candidate.to_dict(), indent=2) + "\n").encode()
            atomic_create_exclusive(camp_path, payload)
            loaded = _load_existing()
            assert loaded is not None
            return loaded

        graph = _load_existing()
        if graph is not None:
            self._init_runner_for_graph(graph.ngmix_chunks)
            self.local_index_db.parent.mkdir(parents=True, exist_ok=True)
            copy_file_atomic(q_index, self.local_index_db)
            self.graph = graph
            return graph

        while True:
            graph = _load_existing()
            if graph is not None:
                self._init_runner_for_graph(graph.ngmix_chunks)
                self.local_index_db.parent.mkdir(parents=True, exist_ok=True)
                copy_file_atomic(q_index, self.local_index_db)
                self.graph = graph
                return graph

            if self.queue.acquire_lock("prepare", self.worker_id, stale_s=max(300.0, self.queue.stale_seconds * 2)):
                try:
                    graph = _load_existing()
                    if graph is not None:
                        self._init_runner_for_graph(graph.ngmix_chunks)
                        copy_file_atomic(q_index, self.local_index_db)
                        self.graph = graph
                        return graph

                    chunks = choose_ngmix_chunks(self.cfg, self.cpus)
                    if self.shared_index_db.is_file():
                        con = sqlite3.connect(self.shared_index_db, timeout=60)
                        try:
                            tbls = {
                                r[0]
                                for r in con.execute(
                                    "SELECT name FROM sqlite_master WHERE type='table'"
                                )
                            }
                            if "tiles" in tbls:
                                indexed = {r[0] for r in con.execute("SELECT tile_id FROM tiles")}
                            else:
                                indexed = {
                                    r[0]
                                    for r in con.execute(
                                        "SELECT DISTINCT tile_id FROM tile_exposures"
                                    )
                                }
                        finally:
                            con.close()
                        if set(tiles).issubset(indexed):
                            g_try = CampaignGraph.from_index_db(tiles, self.shared_index_db, chunks)
                            copy_file_atomic(self.shared_index_db, q_index)
                            g_final = _publish_and_load_campaign(g_try)
                            self._init_runner_for_graph(g_final.ngmix_chunks)
                            self.local_index_db.parent.mkdir(parents=True, exist_ok=True)
                            copy_file_atomic(q_index, self.local_index_db)
                            self.graph = g_final
                            return g_final

                    # Run prepare_all_tiles using an injected runner (tests) or a prepare-only Snakemake runner.
                    if self.runner is not None:
                        prep_runner = self.runner
                        prep_cfg = None
                    else:
                        sandbox, snapshot, prof_cpu, smk_bin = self._ensure_base_env()
                        prep_cfg = self._write_unit_config(
                            self.local_root / "prepare_config.yaml",
                            ngmix_chunks=chunks,
                            image=sandbox,
                            gpu_mode=False,
                        )
                        prep_runner = SnakemakeUnitRunner(
                            snapshot=snapshot,
                            profile_cpu=prof_cpu,
                            profile_gpu=None,
                            unit_cfg_cpu=prep_cfg,
                            unit_cfg_gpu=None,
                            machine=self.machine,
                            local_root=self.local_root,
                            snakemake_bin=smk_bin,
                        )
                    rc, wall_s, cpu_s, rss, log_p = prep_runner.run_targets(
                        "campaign_prepare",
                        ["prepare_all_tiles"],
                        phase="prepare",
                        cores=self.cpus,
                        mem_gb=self.mem_gb,
                        config_override=prep_cfg,
                        stop_event=self._stop,
                    )
                    if rc != 0:
                        tail = log_p.read_text(errors="replace")[-1500:]
                        raise UnitExecutionError(f"prepare_all_tiles failed (rc={rc}):\n{tail}", log_p)

                    build_index.build(
                        tiles,
                        self.local_work,
                        self.local_index_db,
                        missing_threshold=float(os.environ.get("SP_MISSING_THRESHOLD", "0.0")),
                    )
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
                    graph = _publish_and_load_campaign(
                        CampaignGraph.from_index_db(tiles, self.local_index_db, chunks)
                    )
                    self._init_runner_for_graph(graph.ngmix_chunks)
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
        """Keep only files read by downstream tile stages (cuts NFS file count ~70%)."""
        p = Path(directory)
        ignored: set[str] = {n for n in names if n.startswith(".")}
        if p.name == "output" and "run_sp_exp_Gie" in names:
            ignored.add("run_sp_exp_Gie")
        if p.name == "run_sp_exp_SxSePsf":
            ignored.update(n for n in names if n in _EXP_PSF_CACHE_SKIP_DIRS)
        if p.name == "output" and p.parent.name == "sextractor_runner":
            ignored.update(n for n in names if not n.startswith("background"))
        if (
            self.exposure_masking == "weightmask"
            and p.name == "output"
            and p.parent.name == "split_exp_runner"
        ):
            ignored.update(n for n in names if n.startswith(("weight-", "flag-")))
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
                    out: set[str] = {"exp_forest", "exposures_without_psf.json"}
                    if not need_chunks and p.name == "output":
                        out.update(
                            n for n in names
                            if n.startswith(("run_sp_tile_ngmix_", "run_sp_tile_genshear_"))
                        )
                    return out

                copy_tree_into(src, dst, ignore=_ignore)
        return time.monotonic() - t0

    def _ensure_local_stamps(self, tile: str) -> float:
        """Ensure node-local stamp store exists (already local on owner, else pull staged)."""
        t0 = time.monotonic()
        with self._get_lock(f"stamps:{tile}"):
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
            raise FileNotFoundError(
                f"Local vignette store missing for {tile} and no staged stamps at {shared_stamps}"
            )

    def _reconcile_durable_products(self) -> None:
        assert self.graph is not None
        done = self.queue.scan_done()
        for t in self.graph.tiles:
            fin_id = f"tile_finalize:{t}"
            if fin_id not in done and (self._tile_prod_shared(t) / f"final_cat-{t}.hdf5").is_file():
                self.queue.mark_done(fin_id, self.worker_id, {"reconciled": True})

    def _reclaim_finished_exposures(
        self, done_tiles: set[str], failed_tiles: set[str] | None = None
    ) -> None:
        assert self.graph is not None
        failed = failed_tiles or set()
        terminal = done_tiles | failed
        for e, consumers in self.graph.exp_to_tiles.items():
            if all(t in terminal for t in consumers):
                if any(t in failed for t in consumers):
                    # Clear done/claim before deleting cache so --retry-failed rebuilds it.
                    eid = f"exp_prep:{e}"
                    (self.queue.done_dir / task_filename(eid)).unlink(missing_ok=True)
                    (self.queue.claims_dir / task_filename(eid)).unlink(missing_ok=True)
                rmtree_atomic(self._exp_cache_dir(e))
                rmtree_atomic(self._exp_local(e))
                self._local_exps.discard(e)

    def _relocate_exp_product_manifests(self, eprod: Path) -> None:
        """Rewrite worker-local products_dir prefixes in exp manifests to shared_products_dir."""
        man_dir = eprod / "manifests"
        if not man_dir.is_dir():
            return
        local_prefix = str(self.local_products)
        shared_prefix = str(self.shared_products_dir)
        if local_prefix == shared_prefix:
            return
        for mf in man_dir.glob("*.json"):
            data = safe_read_json(mf)
            if not isinstance(data, dict):
                continue
            changed = False
            for key in ("tar", "fragment"):
                val = data.get(key)
                if isinstance(val, str) and (
                    val == local_prefix or val.startswith(local_prefix + os.sep)
                ):
                    data[key] = shared_prefix + val[len(local_prefix):]
                    changed = True
            if changed:
                atomic_write_json(mf, data)

    # --- unit executors (all delegate to SnakemakeUnitRunner) ---------------

    def _execute_task(
        self, task: ReadyTask, cpu_ids: tuple[int, ...] | None = None
    ) -> tuple[float, float, float, float, float, float]:
        assert self.runner is not None and self.graph is not None
        t_start = time.time()
        copy_s = 0.0

        if task.kind == "exp_prep":
            exp = task.key
            elocal = self._exp_local(exp)
            eprod = self._exp_prod_local(exp)
            targets = [str(elocal / "manifests" / "exp_psf.json")]
            rules = ["exp_get_images", "exp_split", "exp_psf"]
            set_t = {"exp_split": task.cpus, "exp_psf": task.cpus}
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
                raise UnitExecutionError(log_p.read_text(errors="replace")[-1500:], log_p)
            tc = time.monotonic()
            with self._exp_publish_sem:
                if self.persists_psf and eprod.is_dir():
                    self._relocate_exp_product_manifests(eprod)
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
            shutil.rmtree(tlocal / "exp_forest", ignore_errors=True)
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
                raise UnitExecutionError(log_p.read_text(errors="replace")[-1500:], log_p)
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
            gaia_f = tlocal / "gaia_stars.npz"
            if gaia_f.is_file():
                copy_file_atomic(gaia_f, tshared / "gaia_stars.npz")
            wpsf = tlocal / "exp_forest" / "exposures_without_psf.json"
            if wpsf.is_file():
                copy_file_atomic(wpsf, tshared / "exposures_without_psf.json")
            copy_s += time.monotonic() - tc
            return wall_s, cpu_s, copy_s, rss, t_start, time.time()

        if task.kind == "tile_tractor":
            tile = task.key
            copy_s += self._ensure_local_tile_stage(tile, need_chunks=False)
            tlocal = self._tile_local(tile)
            tprod = self._tile_prod_local(tile)

            # If this tile detected on another worker, regenerate local r image/weight
            # (~3 s) so Tractor always reads run_sp_tile_Git/Uz locally.
            if self.has_tractor and not (tlocal / "manifests" / "tile_uncompress.json").is_file():
                rc_u, _, _, _, log_u = self.runner.run_targets(
                    f"tile_uz:{tile}",
                    [str(tlocal / "manifests" / "tile_uncompress.json")],
                    allowed_rules=("tile_get_images", "tile_uncompress"),
                    cores=1,
                    mem_gb=4.0,
                    cpu_ids=cpu_ids[:1] if cpu_ids else None,
                    stop_event=self._stop,
                )
                if rc_u != 0:
                    raise UnitExecutionError(log_u.read_text(errors="replace")[-1500:], log_u)

            targets: list[str] = []
            tr_rules: list[str] = []
            set_t: dict[str, int] = {}
            if self.has_tractor:
                (tlocal / "manifests" / "tile_tractor.json").unlink(missing_ok=True)
                targets += [
                    str(tlocal / "manifests" / "tile_tractor.json"),
                    str(tprod / f"tractor_phot-{tile}.parquet"),
                ]
                tr_rules.append("tile_tractor")
                set_t["tile_tractor"] = task.cpus
            if self.has_frostz_separate:
                (tlocal / "manifests" / "tile_frostz.json").unlink(missing_ok=True)
                targets += [
                    str(tlocal / "manifests" / "tile_frostz.json"),
                    str(tprod / f"frostz_sed-{tile}.parquet"),
                ]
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
                raise UnitExecutionError(log_p.read_text(errors="replace")[-1500:], log_p)
            tc = time.monotonic()
            tprod_shared = self._tile_prod_shared(tile)
            for pq_name in (f"tractor_phot-{tile}.parquet", f"frostz_sed-{tile}.parquet"):
                pq = tprod / pq_name
                if pq.is_file():
                    copy_file_atomic(pq, tprod_shared / pq_name)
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
            # Always rebuild exp_forest against this worker's $SLURM_TMPDIR/work/exp/
            # and clear any stale manifest left by a killed attempt.
            shutil.rmtree(tlocal / "exp_forest", ignore_errors=True)
            (tlocal / "manifests" / "tile_vignets.json").unlink(missing_ok=True)
            targets = [str(tlocal / "manifests" / "tile_vignets.json")]
            rc, wall_s, cpu_s, rss, log_p = self.runner.run_targets(
                task.task_id,
                targets,
                allowed_rules=("tile_exp_forest", "tile_vignets"),
                cores=task.cpus,
                mem_gb=task.mem_gb,
                set_threads={"tile_vignets": task.cpus},
                cpu_ids=cpu_ids,
                stop_event=self._stop,
            )
            if rc != 0:
                raise UnitExecutionError(log_p.read_text(errors="replace")[-1500:], log_p)
            tc = time.monotonic()
            tshared = self._tile_shared(tile)
            copy_file_atomic(
                tlocal / "manifests" / "tile_vignets.json",
                tshared / "manifests" / "tile_vignets.json",
            )
            wpsf = tlocal / "exp_forest" / "exposures_without_psf.json"
            if wpsf.is_file():
                copy_file_atomic(wpsf, tshared / "exposures_without_psf.json")
            self._local_tiles_vignets.add(tile)
            must_stage = (
                self.stage_stamps
                or ("tile_ngmix" in self.queue.active_gpu_stages())
                or (self.ngmix_backend == "jax" and self.gpus == 0)
            )
            if must_stage:
                publish_dir_atomic(
                    self._tile_stamps_local(tile),
                    self._tile_stamps_shared(tile),
                    replace_existing=True,
                )
            else:
                self.queue.set_tile_owner(tile, self.worker_id)
            copy_s += time.monotonic() - tc
            return wall_s, cpu_s, copy_s, rss, t_start, time.time()

        if task.kind == "tile_ngmix":
            tile = task.key
            k = int(task.chunk or 1)
            copy_s += self._ensure_local_tile_stage(tile, need_chunks=False)
            copy_s += self._ensure_local_stamps(tile)
            tlocal = self._tile_local(tile)
            targets = []
            ng_rules: list[str] = []
            ng_threads: dict[str, int] = {}
            if self.shape_estimator in ("metacal", "both"):
                # Clear stale manifest/dir so a retry after an interrupted publish always runs.
                (tlocal / "manifests" / f"tile_ngmix_{k}.json").unlink(missing_ok=True)
                shutil.rmtree(tlocal / "output" / f"run_sp_tile_ngmix_Ng{k}u", ignore_errors=True)
                targets.append(str(tlocal / "manifests" / f"tile_ngmix_{k}.json"))
                ng_rules.append("tile_ngmix")
                ng_threads["tile_ngmix"] = 1
            if self.shape_estimator in ("genshear", "both"):
                (tlocal / "manifests" / f"tile_genshear_{k}.json").unlink(missing_ok=True)
                shutil.rmtree(tlocal / "output" / f"run_sp_tile_genshear_Gs{k}u", ignore_errors=True)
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
                raise UnitExecutionError(log_p.read_text(errors="replace")[-1500:], log_p)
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
            se_local = self.local_products / "single_epoch"
            if se_local.is_dir():
                copy_tree_into(se_local, self.shared_products_dir / "single_epoch")
            local_nb = self.local_work / ".numba-cache"
            shared_nb = self.shared_run_dir / ".numba-cache"
            if local_nb.is_dir() and not shared_nb.exists():
                try:
                    publish_dir_atomic(local_nb, shared_nb)
                except OSError:
                    pass
            copy_s += time.monotonic() - tc
            return wall_s, cpu_s, copy_s, rss, t_start, time.time()

        if task.kind == "tile_finalize":
            tile = task.key
            copy_s += self._ensure_local_tile_stage(tile, need_chunks=True)
            copy_s += self._ensure_local_stamps(tile)
            tlocal = self._tile_local(tile)
            tprod = self._tile_prod_local(tile)
            # Restore exposures_without_psf.json for completeness.py if exp_forest wasn't built locally.
            wpsf_shared = self._tile_shared(tile) / "exposures_without_psf.json"
            wpsf_local = tlocal / "exp_forest" / "exposures_without_psf.json"
            if wpsf_shared.is_file() and not wpsf_local.is_file():
                copy_file_atomic(wpsf_shared, wpsf_local)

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
                allowed_rules=("tile_merge_cats", "tile_make_cat"),
                cores=task.cpus,
                mem_gb=task.mem_gb,
                set_threads={"tile_merge_cats": task.cpus, "tile_make_cat": task.cpus},
                cpu_ids=cpu_ids,
                stop_event=self._stop,
            )
            if rc != 0:
                raise UnitExecutionError(log_p.read_text(errors="replace")[-1500:], log_p)
            tc = time.monotonic()
            tprod_shared = self._tile_prod_shared(tile)
            # Strict crash-safe order: stats first, final_cat second, mark_done third, cleanup last!
            copy_file_atomic(
                tprod / "tile_make_cat.json",
                tprod_shared / "tile_make_cat.json",
            )
            copy_file_atomic(
                tprod / f"final_cat-{tile}.hdf5",
                tprod_shared / f"final_cat-{tile}.hdf5",
            )
            self.queue.mark_done(
                task.task_id,
                self.worker_id,
                {
                    "wall_s": round(wall_s, 2),
                    "cpu_s": round(cpu_s, 2),
                    "maxrss_gb": round(rss, 2),
                },
            )
            rmtree_atomic(tlocal)
            rmtree_atomic(self._tile_stamps_local(tile))
            rmtree_atomic(self._tile_shared(tile))
            rmtree_atomic(self._tile_stamps_shared(tile))
            self._local_tiles_vignets.discard(tile)
            self.queue.release_tile_owner(tile)
            copy_s += time.monotonic() - tc
            return wall_s, cpu_s, copy_s, rss, t_start, time.time()

        raise ValueError(f"Unknown task kind: {task.kind}")

    def _run_campaign_finalize(self) -> bool:
        assert self.graph is not None and self.runner is not None
        fin_id = "campaign_finalize:all"
        if fin_id in self.queue.scan_done():
            return True
        if not self.queue.try_claim(fin_id, self.worker_id):
            return True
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
            if targets and self._sandbox is not None:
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
                    allowed_rules=("star_cat_merge", "exposure_maps", "final_cat_merge"),
                    cores=min(4, self.cpus),
                    mem_gb=min(16.0, self.mem_gb),
                    config_override=merge_cfg,
                    stop_event=self._stop,
                )
                if rc != 0:
                    raise UnitExecutionError(log_p.read_text(errors="replace")[-1500:], log_p)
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
            return True
        except Exception as exc:
            if self._stop.is_set():
                self.queue.release_claim(fin_id, self.worker_id)
                return False
            else:
                self.queue.mark_failed(
                    fin_id, self.worker_id, str(exc), getattr(exc, "log_path", None)
                )
                raise

    # --- background heartbeat thread ----------------------------------------

    def _start_heartbeat_thread(self) -> threading.Thread:
        def _loop() -> None:
            while not self._hb_stop.is_set():
                try:
                    self.queue.write_heartbeat(
                        self.worker_id,
                        {
                            "host": socket.gethostname(),
                            "pid": os.getpid(),
                            "cpus": self.cpus,
                            "mem_gb": self.mem_gb,
                            "gpus": self.gpus,
                            "gpu_stages": sorted(self.gpu_stages),
                            "active_tasks": list(self._active_task_ids),
                        },
                    )
                except OSError:
                    pass
                self._hb_stop.wait(DEFAULT_HEARTBEAT_SECONDS)

        th = threading.Thread(target=_loop, name="sp-heartbeat", daemon=True)
        th.start()
        return th

    # --- main pull loop -----------------------------------------------------

    def run(self) -> int:
        if threading.current_thread() is threading.main_thread():
            def _handle_stop(signum: int, _frame: Any) -> None:
                print(f"[sp work] received signal {signum}; draining active units", flush=True)
                self._stop.set()

            signal.signal(signal.SIGTERM, _handle_stop)
            signal.signal(signal.SIGINT, _handle_stop)

        if self.retry_failed:
            n_clr = self.queue.clear_failures()
            if n_clr:
                print(f"[sp work] cleared {n_clr} prior failure record(s)", flush=True)

        # Start background heartbeat BEFORE prepare_campaign so long prepares never expire.
        hb_thread = self._start_heartbeat_thread()
        exit_code = 0
        in_flight: dict[concurrent.futures.Future, tuple[ReadyTask, tuple[int, ...]]] = {}

        try:
            graph = self.prepare_campaign()
            self._reconcile_durable_products()
            last_reap = 0.0
            last_reconcile = time.monotonic()
            idle_since: float | None = None
            empty_polls = 0

            free_cpus = self.cpus
            free_mem = self.mem_gb
            free_gpus = self.gpus
            avail_core_ids: list[int] = []
            if hasattr(os, "sched_getaffinity"):
                try:
                    host_cores = sorted(os.sched_getaffinity(0))
                    if len(host_cores) == self.cpus:
                        avail_core_ids = host_cores
                except OSError:
                    pass

            with concurrent.futures.ThreadPoolExecutor(
                max_workers=max(4, self.cpus)
            ) as pool:
                while True:
                    now = time.monotonic()
                    if (now - last_reap) >= 30.0:
                        reaped, reset_vig = self.queue.reap_stale(
                            self.worker_id,
                            shared_tiles_dir=self.shared_tiles_dir,
                            shared_stamps_dir=self.shared_stamps_dir,
                        )
                        if reaped or reset_vig:
                            print(
                                f"[sp work] reaped {len(reaped)} stale claim(s), "
                                f"reset {len(reset_vig)} orphaned tile_vignets",
                                flush=True,
                            )
                        last_reap = now
                    if (now - last_reconcile) >= 60.0:
                        self._reconcile_durable_products()
                        last_reconcile = now

                    done_futs = [f for f in list(in_flight) if f.done()]
                    for fut in done_futs:
                        task, pinned = in_flight.pop(fut)
                        self._active_task_ids = [t.task_id for t, _ in in_flight.values()]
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
                                _, f_tiles = compute_failed_sets(graph, self.queue.scan_failures())
                                done_now = {
                                    t for t in graph.tiles if f"tile_finalize:{t}" in d_now
                                }
                                self._reclaim_finished_exposures(done_now, f_tiles)
                        except Exception as exc:
                            if self._stop.is_set():
                                # Graceful preemption: release claim without counting a failure.
                                self.queue.release_claim(task.task_id, self.worker_id)
                                print(
                                    f"[sp work] released {task.task_id} on preemption",
                                    flush=True,
                                )
                            else:
                                attempts = self.queue.mark_failed(
                                    task.task_id,
                                    self.worker_id,
                                    str(exc),
                                    getattr(exc, "log_path", None),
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
                        time.sleep(0.3)
                        continue

                    done_set = self.queue.scan_done()
                    failures = self.queue.scan_failures()
                    _, failed_tiles = compute_failed_sets(graph, failures)
                    done_tiles = {
                        t for t in graph.tiles if f"tile_finalize:{t}" in done_set
                    }
                    if len(done_tiles | failed_tiles) == len(graph.tiles):
                        if not in_flight:
                            self._reclaim_finished_exposures(done_tiles, failed_tiles)
                            if not failed_tiles:
                                ok = self._run_campaign_finalize()
                                exit_code = 143 if (not ok or self._stop.is_set()) else 0
                            else:
                                print(
                                    f"[sp work] campaign finished with {len(failed_tiles)} "
                                    f"failed tile(s): {sorted(failed_tiles)[:10]}",
                                    file=sys.stderr,
                                    flush=True,
                                )
                                exit_code = 1
                            break
                        time.sleep(0.3)
                        continue

                    claims = self.queue.scan_active_claims(done_set)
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
                        ngmix_backend=self.ngmix_backend,
                        ngmix_mem_gb=self.ngmix_mem_gb,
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
                        self._active_task_ids = [t.task_id for t, _ in in_flight.values()]
                        launched += 1
                        idle_since = None
                        empty_polls = 0
                        print(
                            f"[sp work] start {cand.task_id} "
                            f"({cand.cpus}c{' +gpu' if cand.wants_gpu else ''}, "
                            f"free={free_cpus}c)",
                            flush=True,
                        )

                    if not in_flight and launched == 0:
                        if not candidates and not claims and not tile_owners:
                            empty_polls += 1
                            if empty_polls >= 3:
                                print(
                                    f"[sp work] no claimable tasks left "
                                    f"({len(done_tiles)}/{len(graph.tiles)} tiles done, "
                                    f"{len(failures)} failures)",
                                    file=sys.stderr,
                                    flush=True,
                                )
                                exit_code = 1
                                break
                        else:
                            empty_polls = 0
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
            self._hb_stop.set()
            hb_thread.join(timeout=2.0)
            for task, _ in list(in_flight.values()):
                self.queue.release_claim(task.task_id, self.worker_id)
            for t in list(self._local_tiles_vignets):
                self.queue.release_tile_owner(t, self.worker_id)
                if (
                    f"tile_finalize:{t}" not in self.queue.scan_done()
                    and not self._tile_stamps_shared(t).is_dir()
                ):
                    self.queue.clear_task_state(f"tile_vignets:{t}")
                    (self._tile_shared(t) / "manifests" / "tile_vignets.json").unlink(
                        missing_ok=True
                    )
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
    claims = worker.queue.scan_active_claims(done)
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
    # Raise soft RLIMIT_NPROC if it differs from hard (handles -1 / RLIM_INFINITY).
    try:
        soft, hard = resource.getrlimit(resource.RLIMIT_NPROC)
        if soft != hard:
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
    p.add_argument("--worker-id", type=str, default=None)
    p.add_argument("--soft-exp-cap", type=int, default=DEFAULT_SOFT_EXP_CAP)
    p.add_argument("--max-active-tiles", type=int, default=DEFAULT_MAX_ACTIVE_TILES)
    p.add_argument("--stale-seconds", type=float, default=DEFAULT_STALE_SECONDS)
    p.add_argument("--poll-seconds", type=float, default=DEFAULT_POLL_SECONDS)
    p.add_argument("--gpu-idle-exit", type=float, default=None)
    p.add_argument("--stage-stamps", action="store_true")
    p.add_argument("--retry-failed", action="store_true")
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
        retry_failed=args.retry_failed,
        worker_id=args.worker_id,
    )
    if args.status:
        return print_status(worker)
    if args.dry_run:
        return print_dry_run(worker)
    return worker.run()


if __name__ == "__main__":
    raise SystemExit(main())
