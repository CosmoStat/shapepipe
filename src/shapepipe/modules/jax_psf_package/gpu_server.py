"""PERSISTENT GPU SERVER FOR STANDALONE JAX PIXEL PSF (RUNG 2 / STACK-5).

Keeps JAX + XLA kernels warm on one GPU across every exposure of a shard or
campaign, eliminating per-process CUDA initialization and XLA recompilation
(~0.9-1.1 s/exposure warm on H100).

Listens on a filesystem Unix domain socket (``/dev/shm/sp-jaxpsf-...sock``),
which works cleanly inside offline ``unshare -n`` network namespaces.
"""

from __future__ import annotations

import argparse
import json
import os
import signal
import socket
import sys
import time
import traceback
from pathlib import Path


def submit_to_server(sock_path: str, payload: dict, timeout: float = 600.0) -> dict:
    """Send one exposure fit request to a running ``jax_psf_package.gpu_server``."""
    raw = (json.dumps(payload) + "\n").encode("utf-8")
    with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as conn:
        conn.settimeout(timeout)
        conn.connect(sock_path)
        conn.sendall(raw)
        conn.shutdown(socket.SHUT_WR)
        chunks = []
        while True:
            buf = conn.recv(65536)
            if not buf:
                break
            chunks.append(buf)
    resp = json.loads(b"".join(chunks).decode("utf-8"))
    if not resp.get("ok"):
        raise RuntimeError(
            f"jax_psf gpu_server failed on request: {resp.get('error', 'unknown')}\n"
            + resp.get("traceback", "")
        )
    return resp["summary"]


def _choose_socket(env_val: str) -> str:
    socks = [s for s in env_val.split(":") if s]
    return socks[os.getpid() % len(socks)]


def serve(sock_path: str, stats_path: str):
    """Run the single-GPU exposure PSF server until SIGTERM/SIGINT."""
    os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
    import jax

    from shapepipe.modules.jax_psf_package.pipeline import (
        run_standalone_rung2_exposure,
    )

    devices = [str(d) for d in jax.devices()]
    print(f"jax_psf gpu_server: starting on {sock_path} with devices={devices}", flush=True)

    sock_file = Path(sock_path)
    sock_file.unlink(missing_ok=True)
    srv = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
    srv.bind(sock_path)
    os.chmod(sock_path, 0o600)
    srv.listen(128)
    srv.settimeout(1.0)

    stopping = False

    def _stop(_sig, _frame):
        nonlocal stopping
        stopping = True

    signal.signal(signal.SIGTERM, _stop)
    signal.signal(signal.SIGINT, _stop)

    stats = {
        "devices": devices,
        "started_at": time.time(),
        "exposures": 0,
        "errors": 0,
        "total_fit_s": 0.0,
        "per_exposure_s": [],
    }

    try:
        while not stopping:
            try:
                conn, _ = srv.accept()
            except socket.timeout:
                continue
            with conn:
                chunks = []
                while True:
                    buf = conn.recv(65536)
                    if not buf:
                        break
                    chunks.append(buf)
                if not chunks:
                    continue
                t0 = time.time()
                try:
                    req = json.loads(b"".join(chunks).decode("utf-8"))
                    summary = run_standalone_rung2_exposure(
                        train_paths=req["train_paths"],
                        reserve_paths=req.get("reserve_paths") or [],
                        out_psf_dir=req["out_psf_dir"],
                        prior_mode=req.get("prior_mode", "stack5"),
                        bpz_dir=req.get("bpz_dir", ""),
                        star_split_half=req.get("star_split_half", ""),
                        chromatic_mode=req.get("chromatic_mode"),
                        optics_prior_path=req.get("optics_prior_path"),
                    )
                    dt = time.time() - t0
                    stats["exposures"] += 1
                    stats["total_fit_s"] += dt
                    stats["per_exposure_s"].append(round(dt, 3))
                    resp = {"ok": True, "summary": summary}
                except Exception as exc:
                    stats["errors"] += 1
                    resp = {
                        "ok": False,
                        "error": str(exc),
                        "traceback": traceback.format_exc(),
                    }
                try:
                    conn.sendall((json.dumps(resp) + "\n").encode("utf-8"))
                except OSError:
                    pass
    finally:
        srv.close()
        sock_file.unlink(missing_ok=True)
        stats["stopped_at"] = time.time()
        if stats_path:
            Path(stats_path).parent.mkdir(parents=True, exist_ok=True)
            Path(stats_path).write_text(json.dumps(stats, indent=1) + "\n")
        print(
            f"jax_psf gpu_server: stopped after {stats['exposures']} exposures "
            f"({stats['total_fit_s']:.1f} s total, {stats['errors']} errors)",
            flush=True,
        )


def main():
    p = argparse.ArgumentParser(description="Persistent GPU server for standalone JAX pixel PSF")
    p.add_argument("socket", help="Unix domain socket path")
    p.add_argument("stats", help="JSON stats output path")
    args = p.parse_args()
    serve(args.socket, args.stats)


if __name__ == "__main__":
    main()
