"""THREADS.

How many cores a pipeline step may keep busy, and JAX held to that many threads.

"""

import functools
import os
import random


def claimed():
    """The cores this step may keep busy.

    ``$SP_THREADS``, which the workflow's rules set to the threads they declare;
    without it, every core the process may run on.
    """
    return int(os.environ.get("SP_THREADS") or len(os.sched_getaffinity(0)))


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
