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
small descriptors cross the Unix socket. The server holds one compiled program
per (program, epoch bucket, stamp size, n_bands), compiled once for the life
of the job, and fills fixed-size batches from whatever the feeders have sent,
across chunks and tiles, prioritising the bucket closest to a full batch.
Results go back to each request when its last object is done.

The fits are lane-independent (converged lanes freeze, see ``jax_fitter``), so
an object's result does not depend on the batch it lands in.

    python -m shapepipe.modules.ngmix_package.gpu_server SOCKET STATS \
        [--batch-size 512]

Each feeder names its metacal settings when it connects, and the server keeps
one engine per setting. It writes STATS (JSON: objects, padding, batches,
compile and device-busy seconds, per-program breakdown, and wall seconds)
every minute and on exit. It exits at once when JAX sees no GPU, so the job's
feeders fail instead of fitting on the CPU. When the device fails mid-run
(CUDA leaves the process unusable after a hardware error), the server restarts
itself on the same socket: connected feeders see their connection close and
fail, and their retries connect to the new server.
"""

import argparse
import collections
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

# How long a partly filled batch waits for more objects of its bucket while
# nothing else is full.
LINGER_S = 0.10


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


class Request:
    """One feeder's bucket of objects, and its results as they arrive."""

    def __init__(self, conn, send_lock, rid, engine, in_shm, cen_sigmas):
        self.conn, self.send_lock, self.rid = conn, send_lock, rid
        self.engine = engine
        self.in_shm = in_shm
        self.in_fd = self.in_mm = self.arrays = None
        self.cen_sigmas = cen_sigmas
        self.n = len(cen_sigmas)
        self.taken = 0
        self.done = 0
        self.out = self.out_meta = self.out_fd = self.out_mm = None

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
        self.inflight = queue.Queue(maxsize=2)
        self.stats = {"objects": 0, "padded": 0, "batches": 0, "requests": 0,
                      "clients": 0, "busy_s": 0.0, "compile_s": 0.0,
                      "compiled": 0, "by_program": {}, "start": time.time()}
        self._seen_keys = set()

    # Feeders -----------------------------------------------------------------

    def accept(self, listener):
        while True:
            conn = listener.accept()
            threading.Thread(target=self.client, args=(conn,), daemon=True).start()

    def client(self, conn):
        from shapepipe.modules.ngmix_package.jax_backend import JaxEngine

        send_lock = threading.Lock()
        try:
            settings = conn.recv()
            with self.cond:
                key = tuple(sorted(settings.items()))
                if key not in self.engines:
                    self.engines[key] = JaxEngine(batch_size=self.batch, **settings)
                engine = self.engines[key]
                self.stats["clients"] += 1
            while True:
                rid, bucket, in_shm, cen_sigmas = conn.recv()
                req = Request(conn, send_lock, rid, engine, in_shm, cen_sigmas)
                with self.cond:
                    self.queues[(id(engine), bucket)].append(req)
                    self.stats["requests"] += 1
                    self.cond.notify()
        except (EOFError, OSError):
            pass
        finally:
            with send_lock:
                conn.close()

    # Device ------------------------------------------------------------------

    def pending(self, key):
        return sum(r.n - r.taken for r in self.queues[key])

    def next_batch(self):
        """The bucket closest to a full batch, up to one batch of it."""
        with self.cond:
            while True:
                sizes = {k: self.pending(k) for k in self.queues}
                sizes = {k: v for k, v in sizes.items() if v}
                if sizes:
                    key = max(sizes, key=lambda k: sizes[k] / lanes(self.batch, k[1][2]))
                    batch = lanes(self.batch, key[1][2])
                    if sizes[key] >= batch or not self.cond.wait(LINGER_S):
                        break
                else:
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

    def device_loop(self):
        while True:
            (_, bucket), pieces = self.next_batch()
            program, n_e, n = bucket[:3]
            n_bands = bucket[3] if len(bucket) > 3 else 1
            filled, batch = sum(p[2] for p in pieces), lanes(self.batch, n)
            first_arrays = pieces[0][0].open_in()
            arrays = []
            for k in first_arrays:
                parts = [req.open_in()[k][s:s + c] for req, s, c in pieces]
                if filled < batch:
                    pad = np.repeat(parts[0][:1], batch - filled, axis=0)
                    if k == "weight":
                        pad = np.zeros_like(pad)
                    parts.append(pad)
                arrays.append(np.concatenate(parts))
            cs = np.ones(batch)
            cs[:filled] = np.concatenate(
                [req.cen_sigmas[s:s + c] for req, s, c in pieces])
            # Release input shared memory once a request's last slice is copied
            for req, _, _ in pieces:
                if req.taken == req.n:
                    req.close_in()
            t0 = time.time()
            comp_key = (id(pieces[0][0].engine), bucket, batch)
            is_first = comp_key not in self._seen_keys
            self._seen_keys.add(comp_key)
            out = pieces[0][0].engine._fn(n, program, n_bands)(*arrays, cs)
            self.inflight.put((t0, out, pieces, program, filled, batch - filled, is_first))
            self.stats["objects"] += filled
            self.stats["padded"] += batch - filled
            self.stats["batches"] += 1

    def result_loop(self):
        import jax

        last = time.time()
        while True:
            t0, out, pieces, program, filled, padded, is_first = self.inflight.get()
            out = jax.device_get(out)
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
                if req.out is None:
                    req.out_meta, req.out_fd, req.out_mm, req.out = _alloc_shm(
                        self.shm_dir, req.n, out
                    )
                for k, v in out.items():
                    req.out[k][s:s + c] = v[off:off + c]
                off += c
                req.done += c
                if req.done == req.n:
                    meta = req.out_meta
                    req.close_out(unlink=False)
                    try:
                        with req.send_lock:
                            req.conn.send((req.rid, meta))
                    except OSError:  # the feeder died; nobody reads this
                        _unlink(meta[0])

    def or_restart(self, loop):
        """Run a device thread; replace the process with a new server if it fails."""
        try:
            loop()
        except Exception:
            traceback.print_exc()
            print("gpu_server: device thread failed; restarting", flush=True)
            sys.stderr.flush()
            os.execv(sys.executable, [
                sys.executable, "-m", "shapepipe.modules.ngmix_package.gpu_server",
                *sys.argv[1:]])

    def write_stats(self):
        s = dict(self.stats, wall_s=time.time() - self.stats["start"])
        s["busy_fraction"] = s["busy_s"] / s["wall_s"] if s["wall_s"] else 0.0
        tmp = self.stats_path + ".tmp"
        with open(tmp, "w") as f:
            json.dump(s, f, indent=1)
        os.replace(tmp, self.stats_path)

    def serve(self):
        if os.path.exists(self.path):
            os.unlink(self.path)
        shutil.rmtree(self.shm_dir, ignore_errors=True)
        os.makedirs(self.shm_dir, exist_ok=True)
        listener = Listener(self.path, family="AF_UNIX")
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
            listener.close()
            for p in (self.path, self.path + ".turn"):
                _unlink(p)
            shutil.rmtree(self.shm_dir, ignore_errors=True)


class ServerClient:
    """A feeder's connection to the GPU server (see :class:`Server`)."""

    def __init__(self, path, metacal_noise, metacal_psf, metacal_psf_min_fwhm=0.0):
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
        self.conn.send({"metacal_noise": metacal_noise,
                        "metacal_psf": metacal_psf,
                        "metacal_psf_min_fwhm": float(metacal_psf_min_fwhm)})
        self._rid = 0

    def run(self, buckets):
        """Fit packed buckets: mapping or iterable of ``(key, (arrays, cs))`` -> ``{key: out}``."""
        items = buckets.items() if hasattr(buckets, "items") else buckets
        sent = {}
        in_paths = []
        try:
            for key, (arrays, cs) in items:
                self._rid += 1
                sent[self._rid] = key
                in_shm = _put_shm(self.shm_dir, arrays)
                in_paths.append(in_shm[0])
                self.conn.send((self._rid, key, in_shm, cs))
            out = {}
            while len(out) < len(sent):
                rid, out_meta = self.conn.recv()
                out[sent[rid]] = _take_shm(*out_meta)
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
