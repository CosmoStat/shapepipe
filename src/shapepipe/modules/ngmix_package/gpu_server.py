"""GPU SERVER.

One process per GPU that runs the metacal and fits of every ngmix process on
the node, for ``NGMIX_BACKEND = jax`` with ``SP_NGMIX_SERVER`` set (one
socket, or several colon-separated, one per GPU, which feeders take in turn).

The ngmix processes stay the CPU feeders: each reads its stamps, builds the
observations and writes its catalogue as for any backend, and sends each
epoch-count bucket of objects here, packed to that bucket's epoch count
(:func:`shapepipe.modules.ngmix_package.batches.pack`) and named with the
program to run (``jax_backend.PROGRAMS``). Large array payloads travel through
memory-mapped files in the socket's directory (``/dev/shm`` on Slurm) so only
small descriptors cross the Unix socket.

For per-image detection, ``metacal_keep`` keeps each request's metacalibrated
images and weights resident on the server (in GPU VRAM up to a safety ceiling,
spilling to host RAM beyond it) and returns only the compact PSF/sigma metadata
plus a handle ID. The follow-up ``fit_rows_resident`` gathers each row's
images and weights directly from those handles on the device using bit-packed
neighbour masks, eliminating both large ``/dev/shm`` round-trips and PCIe
copies.

Batch assembly (``prep_loop``), GPU dispatch (``device_loop``), and host result
scattering (``result_loop`` + ``scatter_pool``) run as an asynchronous 3-stage
pipeline so host copies and ``/dev/shm`` I/O overlap with GPU execution.

    python -m shapepipe.modules.ngmix_package.gpu_server SOCKET STATS \
        [--batch-size 512]
"""

import argparse
import collections
from concurrent.futures import Future, ThreadPoolExecutor
import json
import mmap
import os
import queue
import shutil
import signal
import sys
import tempfile
import threading
import time
import traceback
from multiprocessing.connection import Client, Listener

import numpy as np

from shapepipe.modules.ngmix_package.batches import lanes

# How long a partly filled batch waits for more objects of its bucket:
# short when the GPU is idle so it never stalls, longer while the GPU is
# already crunching a batch so incoming feeders coalesce into full lanes.
LINGER_S = 0.04
LINGER_BUSY_S = 0.25

# Maximum GPU VRAM held by resident metacal_keep handles before spilling new
# handles to host RAM (default 12 GiB; override with SP_NGMIX_RESIDENT_GB).
DEFAULT_RESIDENT_GB = 12.0

_UNPACK_CACHE = {}


def _unlink(path):
    if path:
        try:
            os.unlink(path)
        except OSError:
            pass


def _put_shm(directory, arrays):
    """Write a dict of arrays into one contiguous file in ``directory``."""
    contigs = [(k, np.ascontiguousarray(v)) for k, v in arrays.items()]
    spec, total = [], 0
    for k, a in contigs:
        spec.append((k, a.shape, a.dtype.str, total, a.nbytes))
        total += a.nbytes
    fd, path = tempfile.mkstemp(prefix="sp-shm-", dir=directory)
    try:
        if total:
            os.posix_fallocate(fd, 0, total)
            mm = mmap.mmap(fd, total)
            try:
                for (_, a), (_, shape, _, off, nb) in zip(contigs, spec):
                    if nb:
                        view = np.ndarray(shape, dtype=a.dtype, buffer=mm, offset=off)
                        np.copyto(view, a)
                        del view
            finally:
                mm.close()
    except BaseException:
        os.close(fd)
        _unlink(path)
        raise
    os.close(fd)
    return path, spec, total


def _alloc_shm(directory, n_items, sample_out):
    """Allocate a writable mmap file for ``n_items`` matching ``sample_out``."""
    spec, total = [], 0
    for k, v in sample_out.items():
        shape = (n_items,) + v.shape[1:]
        dt = np.dtype(v.dtype)
        nb = int(np.prod(shape)) * dt.itemsize
        spec.append((k, shape, dt.str, total, nb))
        total += nb
    fd, path = tempfile.mkstemp(prefix="sp-shm-", dir=directory)
    mm = None
    try:
        if total:
            os.posix_fallocate(fd, 0, total)
            mm = mmap.mmap(fd, total)
        arrays = {
            k: (np.ndarray(shape, dtype=np.dtype(dt), buffer=mm, offset=off)
                if nb else np.empty(shape, dtype=np.dtype(dt)))
            for k, shape, dt, off, nb in spec
        }
    except BaseException:
        if mm is not None:
            mm.close()
        os.close(fd)
        _unlink(path)
        raise
    return (path, spec, total), fd, mm, arrays


def _open_shm(path, spec, total):
    """Open a read-only mmap view of a shared-memory array pack."""
    fd = os.open(path, os.O_RDONLY)
    mm = None
    try:
        if total:
            mm = mmap.mmap(fd, total, prot=mmap.PROT_READ)
        arrays = {
            k: (np.ndarray(shape, dtype=np.dtype(dt), buffer=mm, offset=off)
                if nb else np.empty(shape, dtype=np.dtype(dt)))
            for k, shape, dt, off, nb in spec
        }
    except BaseException:
        if mm is not None:
            mm.close()
        os.close(fd)
        raise
    return fd, mm, arrays


def _take_shm(path, spec, total):
    """Copy arrays out of a shared-memory pack and unlink the backing file."""
    fd = mm = None
    views = None
    try:
        fd, mm, views = _open_shm(path, spec, total)
        out = {k: np.array(v, copy=True) for k, v in views.items()}
    finally:
        views = None
        if mm is not None:
            mm.close()
        if fd is not None:
            os.close(fd)
        _unlink(path)
    return out


def _get_apply_mask_fn(n):
    """Cached JIT kernel unpacking bit-packed masks and zeroing masked weights."""
    fn = _UNPACK_CACHE.get(n)
    if fn is None:
        import jax
        import jax.numpy as jnp

        shifts = jnp.arange(7, -1, -1, dtype=jnp.uint8)
        npix = n * n

        @jax.jit
        def _apply(weights, mask_bits):
            b, e = mask_bits.shape[:2]
            bits = ((mask_bits[..., None] >> shifts) & jnp.uint8(1)).reshape(b, e, -1)
            masked = bits[..., :npix].reshape(b, e, n, n) != 0
            return jnp.where(masked, 0.0, weights)

        _UNPACK_CACHE[n] = fn = _apply
    return fn


def _get_scatter_gather_fn(n):
    """Cached JIT kernel gathering a fixed-size slice from one resident handle into a batch."""
    key = ("scatter", n)
    fn = _UNPACK_CACHE.get(key)
    if fn is None:
        import jax

        @jax.jit
        def _scatter(images, weights, mims, mwts, dst_idx, obj_idx, shear_type, epoch_idx):
            oi = obj_idx[:, None]
            st = shear_type[:, None]
            images = images.at[dst_idx].set(mims[oi, st, epoch_idx], mode="drop")
            weights = weights.at[dst_idx].set(mwts[oi, epoch_idx], mode="drop")
            return images, weights

        _UNPACK_CACHE[key] = fn = _scatter
    return fn


def _gather_pad_size(count, batch):
    """Canonical gather slice length to prevent per-count XLA recompilation."""
    if batch <= 32:
        return batch
    for p in (32, 64, 128, 256, 512, 1024):
        if p >= count:
            return min(p, batch)
    return batch


def _get_gather_single_fn(n):
    """Cached JIT kernel gathering images & masked weights from one resident handle."""
    key = ("single", n)
    fn = _UNPACK_CACHE.get(key)
    if fn is None:
        import jax
        import jax.numpy as jnp

        shifts = jnp.arange(7, -1, -1, dtype=jnp.uint8)
        npix = n * n

        @jax.jit
        def _gather(mims, mwts, obj_idx, shear_type, epoch_idx, mask_bits):
            b, e = epoch_idx.shape
            oi = obj_idx[:, None]
            st = shear_type[:, None]
            images = mims[oi, st, epoch_idx]
            weights = mwts[oi, epoch_idx]
            bits = ((mask_bits[..., None] >> shifts) & jnp.uint8(1)).reshape(b, e, -1)
            masked = bits[..., :npix].reshape(b, e, n, n) != 0
            return images, jnp.where(masked, 0.0, weights)

        _UNPACK_CACHE[key] = fn = _gather
    return fn


class Request:
    """One feeder's bucket of objects, and its results as they arrive."""

    def __init__(self, conn, send_lock, client_handles, rid, engine, in_shm, cen_sigmas):
        self.conn, self.send_lock, self.rid = conn, send_lock, rid
        self.client_handles = client_handles
        self.engine = engine
        self.in_shm = in_shm
        self.in_fd = self.in_mm = self.arrays = None
        self.cen_sigmas = cen_sigmas
        self.n = len(cen_sigmas)
        self.taken = 0
        self.in_copied = 0
        self.in_lock = threading.Lock()
        self.done = 0
        self.out = self.out_meta = self.out_fd = self.out_mm = None
        self.out_lock = threading.Lock()
        self.res_slices = []
        self.res_received = 0
        self.hid = None

    def open_in(self):
        if self.arrays is None:
            self.in_fd, self.in_mm, self.arrays = _open_shm(*self.in_shm)
        return self.arrays

    def close_in(self):
        self.arrays = self.cen_sigmas = None
        if self.in_mm is not None:
            self.in_mm.close()
            self.in_mm = None
        if self.in_fd is not None:
            os.close(self.in_fd)
            self.in_fd = None
        if self.in_shm is not None:
            _unlink(self.in_shm[0])
            self.in_shm = None

    def close_out(self, unlink=False):
        self.out = None
        if self.out_mm is not None:
            self.out_mm.close()
            self.out_mm = None
        if self.out_fd is not None:
            os.close(self.out_fd)
            self.out_fd = None
        if unlink and self.out_meta is not None:
            _unlink(self.out_meta[0])
            self.out_meta = None


class Server:
    def __init__(self, path, stats_path, batch_size):
        self.path, self.stats_path = path, stats_path
        self.shm_dir = os.path.abspath(path) + ".shm"
        os.makedirs(self.shm_dir, exist_ok=True)
        self.engines = {}
        self.batch = batch_size
        self.cond = threading.Condition()
        self.queues = collections.defaultdict(collections.deque)
        self.ready_q = queue.Queue(maxsize=3)
        self.inflight = queue.Queue(maxsize=4)
        self.scatter_pool = ThreadPoolExecutor(max_workers=4)
        self._in_serve = False
        self._scatter_error = None
        self._prep_started = False
        self._prep_lock = threading.Lock()
        self._res_lock = threading.Lock()
        self.resident = {}  # hid -> (mims, mwts, nbytes, on_device)
        self._next_hid = 1
        self._resident_gpu_bytes = 0
        self._max_resident_gpu_bytes = int(
            float(os.environ.get("SP_NGMIX_RESIDENT_GB", DEFAULT_RESIDENT_GB)) * 1024**3
        )
        self.stats = {"objects": 0, "padded": 0, "batches": 0, "requests": 0,
                      "clients": 0, "busy_s": 0.0, "compile_s": 0.0,
                      "compiled": 0, "by_program": {}, "start": time.time()}
        self._seen_keys = set()

    def _release_handles(self, hids):
        with self._res_lock:
            for hid in hids:
                entry = self.resident.pop(hid, None)
                if entry is not None and entry[3]:
                    self._resident_gpu_bytes = max(0, self._resident_gpu_bytes - entry[2])

    # Feeders -----------------------------------------------------------------

    def accept(self, listener):
        while True:
            conn = listener.accept()
            threading.Thread(target=self.client, args=(conn,), daemon=True).start()

    def client(self, conn):
        from shapepipe.modules.ngmix_package.jax_backend import JaxEngine

        send_lock = threading.Lock()
        client_handles = set()
        try:
            conn.recv()
            with self.cond:
                if "default" not in self.engines:
                    self.engines["default"] = JaxEngine(batch_size=self.batch)
                engine = self.engines["default"]
                self.stats["clients"] += 1
            while True:
                msg = conn.recv()
                if len(msg) == 2 and msg[0] == "release":
                    hids = [int(h) for h in msg[1]]
                    client_handles.difference_update(hids)
                    self._release_handles(hids)
                    continue
                rid, bucket, in_shm, cen_sigmas = msg
                req = Request(
                    conn, send_lock, client_handles, rid, engine, in_shm, cen_sigmas
                )
                with self.cond:
                    self.queues[(id(engine), bucket)].append(req)
                    self.stats["requests"] += 1
                    self.cond.notify()
        except (EOFError, OSError):
            pass
        finally:
            if client_handles:
                self._release_handles(list(client_handles))
                client_handles.clear()
            with send_lock:
                conn.close()

    # Batch assembly (host prep overlapped with GPU execution) ----------------

    def pending(self, key):
        return sum(r.n - r.taken for r in self.queues[key])

    def next_batch(self):
        """The bucket closest to a full batch, up to one batch of it."""
        with self.cond:
            deadline = None
            while True:
                sizes = {k: self.pending(k) for k in self.queues}
                sizes = {k: v for k, v in sizes.items() if v}
                if sizes:
                    key = max(sizes, key=lambda k: sizes[k] / lanes(self.batch, k[1][2]))
                    batch = lanes(self.batch, key[1][2])
                    if sizes[key] >= batch:
                        break
                    linger = (
                        LINGER_BUSY_S
                        if (self.ready_q.qsize() > 0 or self.inflight.qsize() > 0)
                        else LINGER_S
                    )
                    now = time.monotonic()
                    if deadline is None:
                        deadline = now + linger
                    else:
                        deadline = min(deadline, now + linger)
                    rem = deadline - now
                    if rem <= 0.0 or not self.cond.wait(rem):
                        break
                else:
                    deadline = None
                    self.cond.wait()
            pieces, room = [], batch
            q = self.queues[key]
            while room and q:
                req = q[0]
                take = min(room, req.n - req.taken)
                pieces.append((req, req.taken, take))
                req.taken += take
                room -= take
                if req.taken == req.n:
                    q.popleft()
            return key, pieces

    def _assemble_batch(self, bucket, pieces):
        program, _n_e, n = bucket[:3]
        filled, batch = sum(p[2] for p in pieces), lanes(self.batch, n)
        first_arrays = pieces[0][0].open_in()
        if program == "fit_rows_resident":
            packed = {}
            for k in first_arrays:
                parts = [req.open_in()[k][s:s + c] for req, s, c in pieces]
                if filled < batch:
                    if k == "mask_bits":
                        pad = np.full(
                            (batch - filled,) + parts[0].shape[1:], 0xFF, dtype=np.uint8
                        )
                    else:
                        pad = np.repeat(parts[0][:1], batch - filled, axis=0)
                    parts.append(pad)
                packed[k] = np.concatenate(parts, axis=0)
            cs = np.ones(batch)
            cs[:filled] = np.concatenate(
                [req.cen_sigmas[s:s + c] for req, s, c in pieces]
            )
            for req, _, c in pieces:
                with req.in_lock:
                    req.in_copied += c
                    if req.in_copied == req.n:
                        req.close_in()
            # Snapshot resident handles while they are live so concurrent client
            # cleanup never frees arrays referenced by an in-flight batch.
            uniq_hids = np.unique(packed["hid"])
            with self._res_lock:
                res_refs = {int(h): self.resident.get(int(h)) for h in uniq_hids}
            return packed, cs, filled, batch, res_refs

        arrays = []
        for k in first_arrays:
            parts = [req.open_in()[k][s:s + c] for req, s, c in pieces]
            if filled < batch:
                pad = np.repeat(parts[0][:1], batch - filled, axis=0)
                if k == "weight":
                    pad = np.zeros_like(pad)
                parts.append(pad)
            arrays.append(np.concatenate(parts, axis=0))
        cs = np.ones(batch)
        cs[:filled] = np.concatenate(
            [req.cen_sigmas[s:s + c] for req, s, c in pieces]
        )
        for req, _, c in pieces:
            with req.in_lock:
                req.in_copied += c
                if req.in_copied == req.n:
                    req.close_in()
        return arrays, cs, filled, batch, None

    def prep_loop(self):
        while True:
            (_, bucket), pieces = self.next_batch()
            assembled = self._assemble_batch(bucket, pieces)
            self.ready_q.put((bucket, pieces, assembled))

    def _ensure_prep_threads(self, restart=False):
        with self._prep_lock:
            if self._prep_started:
                return
            self._prep_started = True
            target = self.or_restart if restart else self.prep_loop
            args = (self.prep_loop,) if restart else ()
            threading.Thread(target=target, args=args, daemon=True).start()

    # Device ------------------------------------------------------------------

    def _gather_resident_batch(self, packed, res_refs, n):
        import jax.numpy as jnp

        hids = packed["hid"]
        obj_idx = packed["obj_idx"]
        shear_type = packed["shear_type"]
        epoch_idx = packed["epoch_idx"]
        mask_bits = packed["mask_bits"]
        uniq = list(res_refs.keys())
        live = [h for h in uniq if res_refs[h] is not None]
        if not live:
            return None, None

        if len(uniq) == 1:
            mims, mwts, _, on_dev = res_refs[live[0]]
            if on_dev:
                return _get_gather_single_fn(n)(
                    mims, mwts,
                    jnp.asarray(obj_idx), jnp.asarray(shear_type),
                    jnp.asarray(epoch_idx), jnp.asarray(mask_bits),
                )
            images = jnp.asarray(mims[obj_idx[:, None], shear_type[:, None], epoch_idx])
            weights = jnp.asarray(mwts[obj_idx[:, None], epoch_idx])
            return images, _get_apply_mask_fn(n)(weights, jnp.asarray(mask_bits))

        # Multi-handle batch (pooling across tiles/chunks/buckets): gather each
        # live handle using canonical padded slice lengths into fixed-shape batch
        # buffers. Rows whose client disconnected and released its handle remain
        # zero-weighted so surviving clients in the same batch still finish.
        batch, n_e = epoch_idx.shape
        first = res_refs[live[0]]
        if all(res_refs[h][3] for h in live):
            scatter_fn = _get_scatter_gather_fn(n)
            images = jnp.zeros((batch, n_e, n, n), dtype=first[0].dtype)
            weights = jnp.zeros((batch, n_e, n, n), dtype=first[1].dtype)
            for h in live:
                mims, mwts, _, _ = res_refs[h]
                sel = np.flatnonzero(hids == h)
                p = _gather_pad_size(len(sel), batch)
                dst = np.full(p, batch, dtype=np.int32)
                dst[:len(sel)] = sel
                oi = np.zeros(p, dtype=np.int32)
                oi[:len(sel)] = obj_idx[sel]
                st = np.zeros(p, dtype=np.int32)
                st[:len(sel)] = shear_type[sel]
                ei = np.zeros((p, n_e), dtype=np.int32)
                ei[:len(sel)] = epoch_idx[sel]
                images, weights = scatter_fn(
                    images, weights, mims, mwts,
                    jnp.asarray(dst), jnp.asarray(oi), jnp.asarray(st), jnp.asarray(ei),
                )
            return images, _get_apply_mask_fn(n)(weights, jnp.asarray(mask_bits))

        im_host = np.zeros((batch, n_e, n, n), dtype=first[0].dtype)
        wt_host = np.zeros((batch, n_e, n, n), dtype=first[1].dtype)
        for h in live:
            mims, mwts, _, on_dev = res_refs[h]
            sel = np.flatnonzero(hids == h)
            oi = obj_idx[sel, None]
            st = shear_type[sel, None]
            ei = epoch_idx[sel]
            if on_dev:
                im_host[sel] = np.asarray(mims[jnp.asarray(oi), jnp.asarray(st), jnp.asarray(ei)])
                wt_host[sel] = np.asarray(mwts[jnp.asarray(oi), jnp.asarray(ei)])
            else:
                im_host[sel] = mims[oi, st, ei]
                wt_host[sel] = mwts[oi, ei]
        return jnp.asarray(im_host), _get_apply_mask_fn(n)(
            jnp.asarray(wt_host), jnp.asarray(mask_bits)
        )

    def device_loop(self):
        self._ensure_prep_threads()
        while True:
            bucket, pieces, (payload, cs, filled, batch, res_refs) = self.ready_q.get()
            program, _n_e, n = bucket[:3]
            n_bands = bucket[3] if len(bucket) > 3 else 1
            engine = pieces[0][0].engine
            t0 = time.time()
            if program == "fit_rows_resident":
                images, weights = self._gather_resident_batch(payload, res_refs, n)
                if images is None:
                    # A feeder disconnected and freed its handle while queued;
                    # drop dead slices cleanly without crashing the server.
                    continue
                comp_key = (id(engine), ("fit_rows", bucket[1], n, n_bands), batch)
                is_first = comp_key not in self._seen_keys
                self._seen_keys.add(comp_key)
                out = engine._fn(n, "fit_rows", n_bands)(
                    images, weights, payload["jac"], payload["offset"],
                    payload["psf_irr"], payload["band"], cs,
                )
            else:
                jax_prog = "metacal" if program == "metacal_keep" else program
                comp_key = (id(engine), (jax_prog, bucket[1], n, n_bands), batch)
                is_first = comp_key not in self._seen_keys
                self._seen_keys.add(comp_key)
                out = engine._fn(n, jax_prog, n_bands)(*payload, cs)
            self.inflight.put((t0, out, pieces, program, filled, batch - filled, is_first))
            self.stats["objects"] += filled
            self.stats["padded"] += batch - filled
            self.stats["batches"] += 1

    def _scatter_piece(self, req, s, c, out_host, off):
        meta_to_send = None
        hid_to_send = None
        with req.out_lock:
            try:
                if req.out is None:
                    req.out_meta, req.out_fd, req.out_mm, req.out = _alloc_shm(
                        self.shm_dir, req.n, out_host
                    )
                for k, v in out_host.items():
                    req.out[k][s:s + c] = v[off:off + c]
                req.done += c
                if req.done == req.n:
                    meta_to_send = req.out_meta
                    hid_to_send = req.hid
                    req.close_out(unlink=False)
            except BaseException:
                req.close_out(unlink=True)
                raise
        if meta_to_send is not None:
            payload = (meta_to_send, hid_to_send) if hid_to_send is not None else meta_to_send
            try:
                with req.send_lock:
                    req.conn.send((req.rid, payload))
            except OSError:
                _unlink(meta_to_send[0])
                if hid_to_send is not None:
                    self._release_handles([hid_to_send])

    def _finalize_resident(self, req):
        import jax.numpy as jnp

        slices = sorted(req.res_slices, key=lambda x: x[0])
        req.res_slices.clear()
        if len(slices) == 1:
            mims, mwts, on_dev = slices[0][1], slices[0][2], slices[0][3]
        else:
            on_dev = all(x[3] for x in slices)
            if on_dev:
                mims = jnp.concatenate([x[1] for x in slices], axis=0)
                mwts = jnp.concatenate([x[2] for x in slices], axis=0)
            else:
                mims = np.concatenate([np.asarray(x[1]) for x in slices], axis=0)
                mwts = np.concatenate([np.asarray(x[2]) for x in slices], axis=0)
        if on_dev:
            # Pad axis 0 to a multiple of self.batch so device gather compiles
            # once per canonical slab size instead of per request length.
            n_obj = int(mims.shape[0])
            cap = max(self.batch, ((n_obj + self.batch - 1) // self.batch) * self.batch)
            if n_obj < cap:
                pad_n = cap - n_obj
                mims = jnp.pad(mims, ((0, pad_n), (0, 0), (0, 0), (0, 0), (0, 0)))
                mwts = jnp.pad(mwts, ((0, pad_n), (0, 0), (0, 0), (0, 0)))
        nbytes = int(mims.nbytes + mwts.nbytes)
        with self._res_lock:
            if on_dev and self._resident_gpu_bytes + nbytes > self._max_resident_gpu_bytes:
                mims = np.asarray(mims)
                mwts = np.asarray(mwts)
                on_dev = False
            hid = self._next_hid
            self._next_hid += 1
            self.resident[hid] = (mims, mwts, nbytes, on_dev)
            if on_dev:
                self._resident_gpu_bytes += nbytes
        req.client_handles.add(hid)
        return hid

    def result_loop(self):
        import jax

        last = time.time()
        while True:
            t0, out, pieces, program, filled, padded, is_first = self.inflight.get()
            if program == "metacal_keep":
                meta_dev = {k: v for k, v in out.items() if k not in ("images", "weights")}
                out_host = jax.device_get(meta_dev)
                im_dev, wt_dev = out["images"], out["weights"]
            else:
                out_host = jax.device_get(out)
                im_dev = wt_dev = None
            now = time.time()
            # Device time: from the later of dispatch and the previous batch's
            # end, so overlapping batches are not counted twice.
            dt = now - max(t0, last)
            self.stats["busy_s"] += dt
            ps = self.stats["by_program"].setdefault(
                program, {"objects": 0, "padded": 0, "batches": 0, "busy_s": 0.0, "compile_s": 0.0}
            )
            ps["objects"] += filled
            ps["padded"] += padded
            ps["batches"] += 1
            ps["busy_s"] += dt
            if is_first:
                self.stats["compile_s"] += dt
                self.stats["compiled"] += 1
                ps["compile_s"] += dt
            last = now

            off = 0
            for req, s, c in pieces:
                if program == "metacal_keep":
                    im_sl = im_dev[off:off + c]
                    wt_sl = wt_dev[off:off + c]
                    sl_bytes = int(im_sl.nbytes + wt_sl.nbytes)
                    with self._res_lock:
                        keep_on_dev = (
                            self._resident_gpu_bytes + sl_bytes <= self._max_resident_gpu_bytes
                        )
                    if not keep_on_dev:
                        im_sl = np.asarray(im_sl)
                        wt_sl = np.asarray(wt_sl)
                    req.res_slices.append((s, im_sl, wt_sl, keep_on_dev))
                    req.res_received += c
                    if req.res_received == req.n:
                        req.hid = self._finalize_resident(req)
                self.scatter_pool.submit(
                    self._scatter_task, req, s, c, out_host, off
                )
                off += c

    def _restart_process(self, exc):
        """Log a fatal worker exception and replace the server process."""
        traceback.print_exception(type(exc), exc, exc.__traceback__)
        print("gpu_server: worker thread failed; restarting", flush=True)
        sys.stderr.flush()
        os.execv(sys.executable, [
            sys.executable, "-m", "shapepipe.modules.ngmix_package.gpu_server",
            *sys.argv[1:]])

    def _scatter_task(self, req, s, c, out_host, off):
        """Write one result slice on the scatter pool, restarting on fatal errors."""
        try:
            self._scatter_piece(req, s, c, out_host, off)
        except Exception as exc:
            self._scatter_error = exc
            if self._in_serve:
                self._restart_process(exc)
            raise

    def or_restart(self, loop):
        """Run a device thread; replace the process with a new server if it fails."""
        try:
            loop()
        except Exception as exc:
            self._restart_process(exc)

    def write_stats(self):
        s = dict(self.stats, wall_s=time.time() - self.stats["start"])
        s["busy_fraction"] = s["busy_s"] / s["wall_s"] if s["wall_s"] else 0.0
        tmp = self.stats_path + ".tmp"
        with open(tmp, "w") as f:
            json.dump(s, f, indent=1)
        os.replace(tmp, self.stats_path)

    def serve(self):
        self._in_serve = True
        if os.path.exists(self.path):
            os.unlink(self.path)
        shutil.rmtree(self.shm_dir, ignore_errors=True)
        os.makedirs(self.shm_dir, exist_ok=True)
        listener = Listener(self.path, family="AF_UNIX")
        self._ensure_prep_threads(restart=True)
        for target, args in ((self.accept, (listener,)),
                             (self.or_restart, (self.device_loop,)),
                             (self.or_restart, (self.result_loop,))):
            threading.Thread(target=target, args=args, daemon=True).start()
        stop = threading.Event()
        for sig in (signal.SIGTERM, signal.SIGINT):
            signal.signal(sig, lambda *_: stop.set())
        try:
            while not stop.wait(60):
                self.write_stats()
            self.write_stats()
        finally:
            self.scatter_pool.shutdown(wait=False)
            listener.close()
            for p in (self.path, self.path + ".turn"):
                _unlink(p)
            shutil.rmtree(self.shm_dir, ignore_errors=True)


class ServerClient:
    """Thread-safe multiplexed feeder connection to the GPU server (see :class:`Server`)."""

    def __init__(self, path):
        # Several servers (one per GPU), colon-separated: take them in turn,
        # counted by appending a byte to a file beside the first socket.
        paths = path.split(":")
        if len(paths) > 1:
            fd = os.open(paths[0] + ".turn", os.O_WRONLY | os.O_CREAT | os.O_APPEND)
            os.write(fd, b".")
            path = paths[(os.fstat(fd).st_size - 1) % len(paths)]
            os.close(fd)
        self.shm_dir = os.path.abspath(path) + ".shm"
        # The server may still be starting when the first feeders do.
        for wait in range(120):
            try:
                self.conn = Client(path, family="AF_UNIX")
                break
            except (FileNotFoundError, ConnectionRefusedError):
                time.sleep(1)
        else:
            self.conn = Client(path, family="AF_UNIX")
        self.conn.send({})
        self._rid = 0
        self._send_lock = threading.Lock()
        self._pend_lock = threading.Lock()
        self._pending = {}
        self._closed_err = None
        threading.Thread(target=self._reader, daemon=True).start()

    def _reader(self):
        try:
            while True:
                rid, payload = self.conn.recv()
                with self._pend_lock:
                    fut = self._pending.pop(rid, None)
                if fut is not None and not fut.done():
                    fut.set_result(payload)
        except BaseException as exc:
            with self._pend_lock:
                self._closed_err = exc
                pending = list(self._pending.values())
                self._pending.clear()
            for fut in pending:
                if not fut.done():
                    fut.set_exception(exc)

    def release(self, handles):
        """Release GPU-resident handles created by ``metacal_keep``."""
        if not handles:
            return
        with self._send_lock:
            try:
                self.conn.send(("release", list(handles)))
            except OSError:
                pass

    def run(self, buckets):
        """Fit packed buckets: mapping or iterable of ``(key, (arrays, cs))`` -> ``{key: out}``."""
        items = buckets.items() if hasattr(buckets, "items") else buckets
        sent = {}
        in_paths = []
        try:
            for key, (arrays, cs) in items:
                in_shm = _put_shm(self.shm_dir, arrays)
                in_paths.append(in_shm[0])
                fut = Future()
                with self._pend_lock:
                    if self._closed_err is not None:
                        raise self._closed_err
                    self._rid += 1
                    rid = self._rid
                    self._pending[rid] = fut
                sent[key] = fut
                with self._send_lock:
                    self.conn.send((rid, key, in_shm, cs))
            out = {}
            for key, fut in sent.items():
                payload = fut.result()
                if key[0] == "metacal_keep":
                    out_meta, hid = payload
                    out[key] = (_take_shm(*out_meta), hid)
                else:
                    out[key] = _take_shm(*payload)
            return out
        except BaseException:
            for p in in_paths:
                _unlink(p)
            raise


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("socket")
    p.add_argument("stats")
    p.add_argument("--batch-size", type=int, default=512)
    a = p.parse_args()
    # Import jax_backend first so XLA_PYTHON_CLIENT_PREALLOCATE=false and
    # jax_enable_x64 are configured before JAX initialises the CUDA backend.
    import shapepipe.modules.ngmix_package.jax_backend  # noqa: F401
    import jax
    if jax.default_backend() != "gpu":
        raise SystemExit(f"gpu_server: JAX has no GPU (backend {jax.default_backend()!r})")
    Server(a.socket, a.stats, a.batch_size).serve()


if __name__ == "__main__":
    main()
