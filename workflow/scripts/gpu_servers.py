#!/usr/bin/env python3
"""The GPU servers of an allocation: for the PSF fit and Tractor, and for ngmix.

One JAX server per GPU the allocation holds (CUDA_VISIBLE_DEVICES) does the PSF
fits and the Tractor (with photo-z) tiles of a campaign in one CUDA context
(src/shapepipe/modules/jax_psf_package/gpu_server.py). SP_JAX_SERVER names every
server's socket, colon-separated. Sockets live in /dev/shm, which every container
shares. Each server's statistics and log go to the given logs directory, as
<name>-server-<job>-<i>.json and .log. With ``ngmix_backend: jax`` one more per GPU
(src/shapepipe/modules/ngmix_package/gpu_server.py, SP_NGMIX_SERVER) fits every ngmix
process's objects in batches, and the tile_ngmix jobs only feed it. `sp run` starts them
before Snakemake and stops them before publishing.
"""

import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import container  # noqa: E402



# Run inside each GPU server container before importing the server module so
# every JAX server (jax-psf, Tractor, frostz, ngmix) publishes persistent cache
# entries atomically via temp file + os.replace across GPUs, shards, and nodes.
_ATOMIC_CACHE_BOOTSTRAP = (
    "import os, runpy, sys, uuid\n"
    "try:\n"
    "    from jax._src.lru_cache import LRUCache, _CACHE_SUFFIX\n"
    "    if not getattr(LRUCache.put, '_sp_atomic', False):\n"
    "        _orig = LRUCache.put\n"
    "        def _put(self, key, value):\n"
    "            if self.eviction_enabled:\n"
    "                return _orig(self, key, value)\n"
    "            if not key:\n"
    "                raise ValueError('key cannot be empty')\n"
    "            p = self.path / f'{key}{_CACHE_SUFFIX}'\n"
    "            if p.exists():\n"
    "                return\n"
    "            t = self.path / f'.{key}.{os.getpid()}.{uuid.uuid4().hex}{_CACHE_SUFFIX}.tmp'\n"
    "            try:\n"
    "                t.write_bytes(value)\n"
    "                os.replace(t, p)\n"
    "            finally:\n"
    "                t.unlink(missing_ok=True)\n"
    "        _put._sp_atomic = True\n"
    "        LRUCache.put = _put\n"
    "except ImportError:\n"
    "    pass\n"
    "mod = sys.argv[1]\n"
    "sys.argv = sys.argv[1:]\n"
    "runpy.run_module(mod, run_name='__main__')\n"
)


def gpus():
    """The GPU ids Slurm gave this allocation."""
    return [g for g in os.environ.get("CUDA_VISIBLE_DEVICES", "").split(",") if g]


def _launch(cfg, logs, name, module):
    """Start ``module`` once per GPU and return when all of them listen.

    The sockets are this process's own: campaigns side by side in one job each
    start their servers, and a server unlinks its socket when it starts and
    when it stops. Returns (processes, sockets joined by colons)."""
    image = cfg["container"]
    logs = Path(logs).resolve()
    logs.mkdir(parents=True, exist_ok=True)
    # Persist compiled XLA GPU kernels across shards of one campaign (or one
    # standalone run) so neither jax-psf nor ngmix recompiles on every job.
    cache_root = (
        logs.parent.parent
        if logs.name == "logs" and logs.parent.name.startswith("shard_")
        else logs.parent
    )
    jax_cache = cache_root / ".jax-gpu-cache"
    jax_cache.mkdir(parents=True, exist_ok=True)
    args = [*container.apptainer_args(cfg), "--nv",
            "--bind", str(jax_cache),
            "--env", "XLA_PYTHON_CLIENT_PREALLOCATE=false",
            "--env", "SP_NGMIX_SERVER=",
            "--env", f"JAX_COMPILATION_CACHE_DIR={jax_cache}",
            "--env", f"SP_JAX_CACHE_DIR={jax_cache}",
            "--env", "JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS=1.0"]
    job = os.environ.get("SLURM_JOB_ID", "local")
    procs, socks = [], []
    for i, gpu in enumerate(gpus()):
        # /dev/shm is the node's own, and every container Apptainer starts sees it.
        sock = f"/dev/shm/sp-{name}-{job}-{os.getpid()}-{i}.sock"
        cmd = ["apptainer", "exec", "--env", f"CUDA_VISIBLE_DEVICES={gpu}", *args, image,
               "python", "-c", _ATOMIC_CACHE_BOOTSTRAP, module, sock,
               str(logs / f"{name}-server-{job}-{i}.json")]
        with open(logs / f"{name}-server-{job}-{i}.log", "w") as log:
            proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT,
                                    start_new_session=True)
            proc._sp_sock = sock
            procs.append(proc)
        socks.append(sock)
    # Feeders start as soon as Snakemake does and give up on a socket that is
    # missing for two minutes; a server reading its image from slow shared
    # storage can take longer to import JAX, so return only once all listen.
    t0 = time.time()
    while not all(os.path.exists(s) for s in socks):
        for p, s in zip(procs, socks):
            if p.poll() is not None and not os.path.exists(s):
                sys.exit(f"gpu_servers: the server for {s} exited ({p.returncode}) "
                         f"before listening; see {logs}/{name}-server-{job}-*.log")
        time.sleep(1)
    print(f"gpu_servers: {len(socks)} {name} server(s) listening after "
          f"{time.time() - t0:.0f} s", file=sys.stderr, flush=True)
    return procs, ":".join(socks)


def start(cfg, logs):
    """Start one JAX server per GPU for the PSF fit and Tractor.

    Returns (processes, SP_JAX_SERVER value)."""
    return _launch(cfg, logs, "jax-psf",
                   "shapepipe.modules.jax_psf_package.gpu_server")


def start_ngmix(cfg, logs):
    """Start one ngmix server per GPU.

    Returns (processes, SP_NGMIX_SERVER value)."""
    return _launch(cfg, logs, "ngmix", "shapepipe.modules.ngmix_package.gpu_server")


def stop(procs):
    """TERM every server (each writes its statistics on the way out) and wait."""
    for p in procs:
        p.terminate()
    for p in procs:
        p.wait()
        sock = getattr(p, "_sp_sock", None)
        if sock:
            shutil.rmtree(sock + ".shm", ignore_errors=True)
