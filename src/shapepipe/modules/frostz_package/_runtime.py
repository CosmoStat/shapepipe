"""Runtime helpers for GPU detection and bounded-thread JAX CPU startup."""

from __future__ import annotations

import ctypes
import functools
import glob
import os
import random


def _claimed_cores() -> int:
    """Cores this process may keep busy."""
    env = os.environ.get("FROSTZ_THREADS") or os.environ.get("SP_THREADS")
    if env:
        return int(env)
    if hasattr(os, "sched_getaffinity"):
        return len(os.sched_getaffinity(0))
    return os.cpu_count() or 1


def jax_gpu_visible() -> bool:
    """Whether a GPU may be visible to JAX, without starting XLA's client.

    Checks ``JAX_PLATFORMS``, ``CUDA_VISIBLE_DEVICES`` (required in Slurm GPU
    jobs), ``/dev/nvidia[0-9]*``, and ``libcuda.so.1`` (absent in ``apptainer
    --cleanenv`` without ``--nv`` even on GPU-equipped nodes).
    """
    platforms = (os.environ.get("JAX_PLATFORMS") or "").strip().lower()
    if platforms:
        return any(p.strip() in ("gpu", "cuda") for p in platforms.split(","))
    cuda = os.environ.get("CUDA_VISIBLE_DEVICES")
    if cuda is not None:
        val = cuda.strip().lower()
        if not val or val == "nodevfiles" or val.startswith("-"):
            return False
    elif os.environ.get("SLURM_JOB_ID"):
        return False
    if not glob.glob("/dev/nvidia[0-9]*"):
        return False
    try:
        ctypes.CDLL("libcuda.so.1")
    except OSError:
        return False
    return True


@functools.cache
def start_jax_on_cpu(width: int | None = None) -> None:
    """Start JAX's CPU client with thread pools sized to ``width`` cores."""
    os.environ.setdefault("XLA_FLAGS", "--xla_cpu_multi_thread_eigen=false")
    import jax

    if not hasattr(os, "sched_getaffinity"):
        cpu = jax.devices("cpu")[0]
        jax.jit(lambda x: x + 1)(jax.device_put(0.0, cpu)).block_until_ready()
        return

    cores = os.sched_getaffinity(0)
    few = random.Random().sample(
        sorted(cores), min(width or _claimed_cores(), len(cores))
    )
    os.sched_setaffinity(0, few)
    try:
        cpu = jax.devices("cpu")[0]
        jax.jit(lambda x: x + 1)(jax.device_put(0.0, cpu)).block_until_ready()
    finally:
        if os.path.isdir("/proc/self/task"):
            for thread in os.listdir("/proc/self/task"):
                try:
                    os.sched_setaffinity(int(thread), cores)
                except OSError:
                    pass
