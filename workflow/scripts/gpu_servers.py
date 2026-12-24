#!/usr/bin/env python3
"""The GPU servers of an allocation: ngmix's, for ``ngmix_backend: jax``, and
JAX's, for the pixel PSF fit and Tractor.

ngmix: one server per GPU the allocation holds (CUDA_VISIBLE_DEVICES), each a
long-lived process that compiles the batched metacal programs once and fits
every ngmix process's objects in fixed batches across chunks and tiles
(src/shapepipe/modules/ngmix_package/gpu_server.py). The tile_ngmix jobs stay
CPU feeders: SP_NGMIX_SERVER names every server's socket, colon-separated,
and each feeder takes the next one in turn. JAX: one server per GPU does the
PSF fits and the Tractor (with fused photo-z) tiles of a campaign in one CUDA
context (src/shapepipe/modules/jax_psf_package/gpu_server.py), named by
SP_JAX_SERVER. Sockets live in /dev/shm, which every container shares. Each
server's statistics, its log, and every GPU's utilisation every 5 s go to the
given logs directory:

    gpu-server-<job>-<i>.json|.log, jax-psf-server-<job>-<i>.json|.log,
    gpu-util-<job>.csv

`sp run --in-allocation` starts them before Snakemake and stops them before
publishing. A job of several campaigns side by side (`sp submit`) starts the
ngmix servers once for all of its campaigns:

    eval "$(sp serve -c run.yaml LOGS)"   # exports SP_NGMIX_SERVER, sets $gpu_servers
    trap 'kill -TERM $gpu_servers' EXIT

The run config's ``ngmix_gpu_batch`` (default 512, the measured optimum on an
H100) sets the batch size.
"""

import os
import shlex
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import container  # noqa: E402
import run_config  # noqa: E402

REPO = Path(__file__).resolve().parents[2]


def gpus():
    """The GPU ids Slurm gave this allocation."""
    return [g for g in os.environ.get("CUDA_VISIBLE_DEVICES", "").split(",") if g]


def _launch(cfg, logs, name, module, extra=()):
    """Start ``module`` once per GPU and return when all of them listen.

    The sockets are this process's own: campaigns side by side in one job each
    start their servers, and a server unlinks its socket when it starts and
    when it stops. Returns (processes, sockets joined by colons)."""
    image = os.environ.get("SP_SANDBOX") or container.resolve_image(cfg.get("container"))[0]
    profile = container.profile_apptainer_args(cfg.get("machine"))
    args = [t for i, t in enumerate(profile)
            if not t.startswith("PYTHONPATH=")
            and not (t == "--env" and profile[i + 1:i + 2] and
                     profile[i + 1].startswith("PYTHONPATH="))]
    path = ":".join(p for p in (str(REPO / "src"), cfg.get("pythonpath")) if p)
    args += ["--nv", "--env", f"PYTHONPATH={path}",
             "--env", "XLA_PYTHON_CLIENT_PREALLOCATE=false",
             "--env", "SP_NGMIX_SERVER=",
             *shlex.split(cfg.get("apptainer_args") or "")]
    logs = Path(logs)
    logs.mkdir(parents=True, exist_ok=True)
    job = os.environ.get("SLURM_JOB_ID", "local")
    procs, socks = [], []
    for i, gpu in enumerate(gpus()):
        # /dev/shm is node-local, shared by every container Apptainer starts,
        # and rebound by no profile (Nibi's binds a tile store over
        # /local/scratch, which hides $SLURM_TMPDIR's real path).
        sock = f"/dev/shm/sp-{name}-{job}-{os.getpid()}-{i}.sock"
        cmd = ["apptainer", "exec", "--env", f"CUDA_VISIBLE_DEVICES={gpu}", *args, image,
               "python", "-m", module, sock,
               str(logs / f"{name}-server-{job}-{i}.json"), *extra]
        with open(logs / f"{name}-server-{job}-{i}.log", "w") as log:
            procs.append(subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT,
                                          start_new_session=True))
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
    """Start one ngmix server per GPU and a utilisation monitor.

    Returns (processes, SP_NGMIX_SERVER value)."""
    procs, socks = _launch(
        cfg, logs, "gpu", "shapepipe.modules.ngmix_package.gpu_server",
        ["--batch-size", str(cfg.get("ngmix_gpu_batch") or 512)])
    job = os.environ.get("SLURM_JOB_ID", "local")
    with open(Path(logs) / f"gpu-util-{job}.csv", "w") as out:
        procs.append(subprocess.Popen(
            ["nvidia-smi", "--query-gpu=timestamp,index,utilization.gpu,memory.used",
             "--format=csv,noheader", "-l", "5"], stdout=out, start_new_session=True))
    return procs, socks


def start_psf(cfg, logs):
    """Start one JAX server per GPU for the pixel PSF fit and Tractor.

    Returns (processes, SP_JAX_SERVER value)."""
    return _launch(cfg, logs, "jax-psf",
                   "shapepipe.modules.jax_psf_package.gpu_server")


def stop(procs):
    """TERM every server (each writes its statistics on the way out) and wait."""
    for p in procs:
        p.terminate()
    for p in procs:
        p.wait()


def main():
    run_cfg, logs = sys.argv[1], sys.argv[2]
    cfg = run_config.load(REPO / "workflow" / "config.yaml", run_cfg)
    procs, socks = start(cfg, logs)
    print(f"export SP_NGMIX_SERVER={socks} APPTAINERENV_SP_NGMIX_SERVER={socks}; "
          f"gpu_servers='{' '.join(str(p.pid) for p in procs)}'")


if __name__ == "__main__":
    main()
