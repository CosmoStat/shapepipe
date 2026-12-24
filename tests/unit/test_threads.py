"""A step opens the threads it declares, whatever node it runs on."""

import os
import subprocess
import sys

import pytest

from shapepipe.utilities import threads


def test_a_step_claims_what_its_rule_declares(monkeypatch):
    monkeypatch.setenv("SP_THREADS", "3")
    assert threads.claimed() == 3
    monkeypatch.delenv("SP_THREADS")
    assert threads.claimed() == len(os.sched_getaffinity(0))


def test_jax_gpu_visible_distinguishes_cpu_slurm_jobs(monkeypatch):
    for key in ("JAX_PLATFORMS", "CUDA_VISIBLE_DEVICES", "SLURM_JOB_ID"):
        monkeypatch.delenv(key, raising=False)
    monkeypatch.setattr(threads.glob, "glob", lambda _pat: ["/dev/nvidia1"])
    monkeypatch.setattr(threads.ctypes, "CDLL", lambda _name: object())
    assert threads.jax_gpu_visible() is True

    monkeypatch.setenv("SLURM_JOB_ID", "12345")
    assert threads.jax_gpu_visible() is False

    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "1")
    assert threads.jax_gpu_visible() is True

    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "-1")
    assert threads.jax_gpu_visible() is False

    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "NoDevFiles")
    assert threads.jax_gpu_visible() is False

    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "0")
    monkeypatch.setenv("JAX_PLATFORMS", "CPU")
    assert threads.jax_gpu_visible() is False

    monkeypatch.setenv("JAX_PLATFORMS", "cuda")
    assert threads.jax_gpu_visible() is True

    monkeypatch.delenv("JAX_PLATFORMS")
    monkeypatch.delenv("SLURM_JOB_ID")
    monkeypatch.delenv("CUDA_VISIBLE_DEVICES")

    def no_libcuda(_name):
        raise OSError("not found")

    monkeypatch.setattr(threads.ctypes, "CDLL", no_libcuda)
    assert threads.jax_gpu_visible() is False

    monkeypatch.setattr(threads.ctypes, "CDLL", lambda _name: object())
    monkeypatch.setattr(threads.glob, "glob", lambda _pat: [])
    assert threads.jax_gpu_visible() is False

    from shapepipe.modules.psfex_interp_package import detect_kernel

    assert detect_kernel._has_jax_gpu() is False


def test_external_masks_are_queried_on_the_claimed_threads(monkeypatch):
    from shapepipe.modules.make_cat_package import make_cat

    widths = []

    class Pool(make_cat.ThreadPoolExecutor):
        def __init__(self, max_workers):
            widths.append(max_workers)
            super().__init__(max_workers)

    class Log:
        def info(self, _):
            pass

    monkeypatch.setattr(make_cat, "ThreadPoolExecutor", Pool)
    monkeypatch.setattr(make_cat.mask_query, "query_map", lambda path, ra, dec: path)
    for claimed in (3, 1):
        monkeypatch.setenv("SP_THREADS", str(claimed))
        cat = {"XWIN_WORLD": [0.0], "YWIN_WORLD": [0.0]}
        make_cat.save_mask_ext_data(cat, {str(k): k for k in range(5)}, Log())
        assert [cat[f"MASK_{k}"] for k in range(5)] == list(range(5))
    assert widths == [3]


START = """
import os, sys
from shapepipe.utilities import threads
threads.start_jax_on_cpu(1)
import jax.numpy as jnp
assert float(jnp.ones(8).sum()) == 8
tasks = os.listdir("/proc/self/task")
print(len(tasks), {len(os.sched_getaffinity(int(t))) for t in tasks})
"""


@pytest.mark.skipif(len(os.sched_getaffinity(0)) < 2, reason="needs two cores")
def test_jax_opens_threads_for_the_claimed_cores_only(tmp_path):
    """XLA opens 14 threads on two cores by default, and more on more. The 8 it
    opens here may still run on every core."""
    pytest.importorskip("jax")
    proc = subprocess.run(
        [sys.executable, "-c", START],
        capture_output=True,
        text=True,
        env={**os.environ, "JAX_PLATFORMS": "cpu", "SP_THREADS": "2"},
    )
    assert proc.returncode == 0, proc.stderr
    count, cores = proc.stdout.split(" ", 1)
    assert int(count) <= 10
    assert cores.strip() == str({len(os.sched_getaffinity(0))})
