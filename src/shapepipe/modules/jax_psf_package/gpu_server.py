"""PERSISTENT GPU SERVER FOR THE PIXEL PSF FIT, TRACTOR SCENES, AND FROSTZ.

Keeps JAX + XLA kernels warm inside one shared CUDA context on one GPU across
every exposure and tile of a shard or campaign, eliminating per-process CUDA
initialization, XLA recompilation, and duplicate CUDA contexts across:
- ``op="psf"`` (default): Stage 1 standalone 40-CCD ``rung2_nonaffine`` PSF
- ``op="tractor_backend"``: resolve and validate the server's Tractor device
- ``op="tractor_scenes"``: pure-GPU batch fit of pre-cut Tractor scene stamps
  transferred via ``/dev/shm`` memory-mapped packs (so band loading, sky
  subtraction, PSF stacking, stamp cutting, and Gaia calibration run in
  parallel on the callers' CPU threads without blocking the GPU server)
- ``op="tractor"``: full-tile Tractor wrapper (compatibility entry point)
- ``op="frostz"``: batched ``frostz`` photo-z via ``/dev/shm`` memory-mapped
  packs or ``.npz`` files

Each request carries its stage's backend: ``gpu`` fails where JAX sees no GPU,
and ``auto`` then runs on the CPU, as they do without a server.

Listens on a filesystem Unix domain socket (``/dev/shm/sp-jax-...sock``),
which works cleanly inside offline ``unshare -n`` network namespaces.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import signal
import socket
import threading
import time
import traceback
from pathlib import Path

from shapepipe.modules.ngmix_package.gpu_server import _put_shm, _take_shm, _unlink


def shm_dir_for(sock_path: str) -> str:
    """Shared-memory staging directory paired with ``sock_path``."""
    base = "/dev/shm" if os.path.isdir("/dev/shm") else os.path.dirname(os.path.abspath(sock_path))
    d = os.path.join(base, f".{os.path.basename(sock_path)}.shm")
    os.makedirs(d, exist_ok=True)
    return d


def submit_to_server(sock_path: str, payload: dict) -> dict:
    """Send one request to a running ``jax_psf_package.gpu_server`` and wait for
    its answer, however long the requests before it take. A server that dies
    closes the connection, which raises here."""
    raw = (json.dumps(payload) + "\n").encode("utf-8")
    with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as conn:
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


def _dispatch_request(req: dict) -> dict:
    """Execute one RPC request in-process."""
    op = str(req.get("op", "psf")).strip().lower()
    if op == "psf":
        from shapepipe.modules.jax_psf_package.pipeline import (
            run_standalone_rung2_exposure,
        )

        return run_standalone_rung2_exposure(
            train_paths=req["train_paths"],
            reserve_paths=req["reserve_paths"],
            out_psf_dir=req["out_psf_dir"],
            prior_mode=req["prior_mode"],
            gaia_cat=req["gaia_cat"],
            backend=req["backend"],
        )
    if op == "tractor_backend":
        from shapepipe.modules.tractor_package.tractor import _select_backend

        _, eng_name, jax_dev = _select_backend(req.get("backend", "auto"))
        return {"backend": eng_name, "platform": jax_dev.platform}
    if op == "tractor_scenes":
        from shapepipe.modules.tractor_package.tractor import _select_backend

        eng, eng_name, jax_dev = _select_backend(req.get("backend", "auto"))
        arrays = _take_shm(*req["in_shm"])
        out = eng.fit_scenes(device=jax_dev, **arrays, **req["kwargs"])
        out_shm = _put_shm(req["shm_dir"], out)
        return {"out_shm": list(out_shm), "backend": eng_name}
    if op == "tractor":
        from shapepipe.modules.tractor_package import TractorPhotometry

        inst = TractorPhotometry(
            det_cat_path=req["det_cat_path"],
            tile_id=req["tile_id"],
            band_dirs=req["band_dirs"],
            output_path=req["output_path"],
            bands=req["bands"],
            weightless_bands=req["weightless_bands"],
            dust_map_path=req.get("dust_map_path"),
            dust_scale=float(req.get("dust_scale", 1.0)),
            backend=req["backend"],
            sky=bool(req.get("sky", False)),
            sky_refit_sigma=req.get("sky_refit_sigma"),
            n_workers=int(req.get("n_workers", 1)),
            frostz_bundle_path=req.get("frostz_bundle_path"),
            frostz_output_path=req.get("frostz_output_path"),
            frostz_backend=req.get("frostz_backend"),
            frostz_flux_mode=req.get("frostz_flux_mode", "shape_weighted"),
            frostz_min_bands=int(req.get("frostz_min_bands", 2)),
            sp_run=req.get("sp_run"),
            prepared_dir=req.get("prepared_dir"),
            unfitted_map=req.get("unfitted_map"),
            r_psf_path=req.get("r_psf_path"),
            gaia_cat=req.get("gaia_cat"),
            gaia_zp_cat=req.get("gaia_zp_cat"),
        )
        return inst.process()
    if op == "frostz":
        import numpy as np
        from shapepipe.modules.frostz_package.frostz import load_bundle

        bundle = load_bundle(req["bundle_path"])
        prev = os.environ.get("SP_IN_JAX_SERVER")
        os.environ["SP_IN_JAX_SERVER"] = "1"
        try:
            if "in_shm" in req:
                data = _take_shm(*req["in_shm"])
                res = bundle.fit(
                    data["flux"],
                    data["err"],
                    data["ok"],
                    data["mag"],
                    seed=int(req.get("seed", 0)),
                    n_workers=int(req.get("n_workers", 1)),
                    backend=req.get("backend", "auto"),
                    min_bands=int(req.get("min_bands", 2)),
                )
                out_shm = _put_shm(req["shm_dir"], res)
                return {
                    "out_shm": list(out_shm),
                    "n_rows": int(len(data["flux"])),
                    "backend": req.get("backend", "auto"),
                }
            with np.load(req["input_path"]) as data:
                flux, err, mag = data["flux"], data["err"], data["mag"]
            z_phot = np.stack([
                bundle.fit(
                    flux[t],
                    err[t],
                    np.isfinite(flux[t]),
                    mag[t],
                    n_workers=int(req.get("n_workers", 1)),
                    backend=req.get("backend", "auto"),
                )["Z_PHOT"]
                for t in range(len(flux))
            ])
            np.save(req["output_path"], z_phot)
            return {
                "n_types": int(len(flux)),
                "n_rows": int(flux.shape[1]),
                "backend": req.get("backend", "auto"),
            }
        finally:
            if prev is None:
                os.environ.pop("SP_IN_JAX_SERVER", None)
            else:
                os.environ["SP_IN_JAX_SERVER"] = prev
    raise ValueError(f"Unknown jax gpu_server op: {op!r}")


def serve(sock_path: str, stats_path: str):
    """Run the single-GPU multi-op JAX server until SIGTERM/SIGINT."""
    os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
    os.environ["SP_IN_JAX_SERVER"] = "1"
    import jax

    from shapepipe.utilities import jax_cache

    jax.config.update("jax_enable_x64", True)
    jax.config.update("jax_default_matmul_precision", "highest")
    jax_cache.use()

    devices = [str(d) for d in jax.devices()]
    print(f"jax gpu_server: starting on {sock_path} with devices={devices}", flush=True)
    if jax.default_backend() != "gpu":
        print("jax gpu_server: WARNING: JAX sees no GPU (is the CUDA plugin on the "
              "PYTHONPATH?); backend auto runs on the CPU and gpu fails", flush=True)

    sock_file = Path(sock_path)
    sock_file.unlink(missing_ok=True)
    shm_dir = shm_dir_for(sock_path)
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
        "requests": 0,
        "by_op": {},
        "errors": 0,
        "total_fit_s": 0.0,
        "per_exposure_s": [],
    }
    gpu_lock = threading.Lock()
    stats_lock = threading.Lock()

    def _handle_conn(conn):
        with conn:
            chunks = []
            while True:
                buf = conn.recv(65536)
                if not buf:
                    break
                chunks.append(buf)
            if not chunks:
                return
            try:
                req = json.loads(b"".join(chunks).decode("utf-8"))
                op = str(req.get("op", "psf")).strip().lower()
                with gpu_lock:
                    t0 = time.time()
                    summary = _dispatch_request(req)
                    dt = time.time() - t0
                with stats_lock:
                    stats["requests"] += 1
                    stats["total_fit_s"] += dt
                    op_stat = stats["by_op"].setdefault(
                        op, {"count": 0, "total_s": 0.0, "times_s": []}
                    )
                    op_stat["count"] += 1
                    op_stat["total_s"] = round(op_stat["total_s"] + dt, 3)
                    op_stat["times_s"].append(round(dt, 3))
                    if op == "psf":
                        stats["exposures"] += 1
                        stats["per_exposure_s"].append(round(dt, 3))
                resp = {"ok": True, "summary": summary}
            except Exception as exc:
                with stats_lock:
                    stats["errors"] += 1
                resp = {
                    "ok": False,
                    "error": str(exc),
                    "traceback": traceback.format_exc(),
                }
            try:
                conn.sendall((json.dumps(resp) + "\n").encode("utf-8"))
            except OSError:
                if resp.get("ok") and isinstance(resp["summary"], dict) and "out_shm" in resp["summary"]:
                    _unlink(resp["summary"]["out_shm"][0])

    workers = []
    try:
        while not stopping:
            try:
                conn, _ = srv.accept()
            except socket.timeout:
                continue
            t = threading.Thread(target=_handle_conn, args=(conn,), daemon=True)
            t.start()
            workers = [w for w in workers if w.is_alive()]
            workers.append(t)
        for w in workers:
            w.join(timeout=30)
    finally:
        srv.close()
        sock_file.unlink(missing_ok=True)
        shutil.rmtree(shm_dir, ignore_errors=True)
        stats["stopped_at"] = time.time()
        if stats_path:
            Path(stats_path).parent.mkdir(parents=True, exist_ok=True)
            Path(stats_path).write_text(json.dumps(stats, indent=1) + "\n")
        print(
            f"jax gpu_server: stopped after {stats['requests']} requests "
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
