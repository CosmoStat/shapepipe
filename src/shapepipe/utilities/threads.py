"""THREADS.

How many cores a pipeline step may keep busy, and JAX held to that many threads.

"""

import ctypes
import functools
import glob
import os
import random


def claimed():
    """The cores this step may keep busy.

    ``$SP_THREADS``, which the workflow's rules set to the threads they declare;
    without it, every core the process may run on.
    """
    return int(os.environ.get("SP_THREADS") or len(os.sched_getaffinity(0)))


def jax_gpu_visible():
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
def start_jax_on_cpu(width=None):
    """Start JAX's CPU client with thread pools for ``width`` cores.

    XLA opens about five threads for every core the process may run on, however
    few it is asked to use, and no option of its own narrows that. So the
    process runs on ``width`` cores (default :func:`claimed`) while the client
    starts, and on all of its cores afterwards. A client that is already running
    keeps its pools. Compiling a large function later adds one idle thread per
    core and up to 16 of LLVM's.
    """
    os.environ.setdefault("XLA_FLAGS", "--xla_cpu_multi_thread_eigen=false")
    import jax

    cores = os.sched_getaffinity(0)
    # Any cores but the same ones for every process that starts now.
    few = random.Random().sample(sorted(cores), min(width or claimed(), len(cores)))
    os.sched_setaffinity(0, few)
    try:
        cpu = jax.devices("cpu")[0]
        jax.jit(lambda x: x + 1)(jax.device_put(0.0, cpu)).block_until_ready()
    finally:
        for thread in os.listdir("/proc/self/task"):
            try:
                os.sched_setaffinity(int(thread), cores)
            except OSError:
                pass
