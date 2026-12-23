"""PERSISTENT MULTI-OP GPU SERVER FOR SHAPEPIPE JAX STAGES 1-4.

Keeps JAX + XLA kernels warm inside one shared CUDA context on one GPU across
every exposure and tile of a shard or campaign, eliminating per-process CUDA
initialization, XLA recompilation, and duplicate CUDA contexts across:
- ``op="psf"`` (default): Stage 1 standalone 40-CCD ``rung2_nonaffine`` PSF
- ``op="detect_map"``: Stage 2 GPU FFT coadd PSF matched-filter detection map
- ``op="tractor"``: Stage 3 multi-band Tractor photometry (plus optional fused
  Stage 4 ``frostz`` photo-z and chromatic moments in memory!)
- ``op="frostz"``: standalone Stage 4 GPU ``frostz`` photo-z + chromatic moments

Listens on a filesystem Unix domain socket (``/dev/shm/sp-jax-...sock``),
which works cleanly inside offline ``unshare -n`` network namespaces.
"""

from __future__ import annotations

import argparse
import json
import os
import signal
import socket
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


def _dispatch_request(req: dict) -> dict:
    """Execute one RPC request (psf, detect_map, tractor, or frostz) in-process."""
    op = str(req.get("op", "psf")).strip().lower()
    if op == "psf":
        from shapepipe.modules.jax_psf_package.pipeline import (
            run_standalone_rung2_exposure,
        )

        return run_standalone_rung2_exposure(
            train_paths=req["train_paths"],
            reserve_paths=req.get("reserve_paths") or [],
            out_psf_dir=req["out_psf_dir"],
            prior_mode=req.get("prior_mode", "stack5"),
            bpz_dir=req.get("bpz_dir", ""),
            gaia_cat=req.get("gaia_cat", ""),
            own_star_cat=req.get("own_star_cat", ""),
            star_split_half=req.get("star_split_half", ""),
            chromatic_mode=req.get("chromatic_mode"),
            optics_prior_path=req.get("optics_prior_path"),
        )
    if op == "tractor":
        from shapepipe.modules.tractor_package import TractorPhotometry

        inst = TractorPhotometry(
            det_cat_path=req["det_cat_path"],
            tile_id=req["tile_id"],
            band_dirs=req["band_dirs"],
            output_path=req["output_path"],
            bands=req.get("bands", ("u", "g", "r", "i", "z", "z2")),
            dust_map_path=req.get("dust_map_path"),
            dust_scale=float(req.get("dust_scale", 1.0)),
            backend=req.get("backend", "gpu"),
            n_iter=int(req.get("n_iter", 12)),
            sky=bool(req.get("sky", False)),
            sky_refit_sigma=req.get("sky_refit_sigma"),
            ncell=int(req.get("ncell", 5)),
            min_psf_stars=int(req.get("min_psf_stars", 12)),
            n_workers=int(req.get("n_workers", 1)),
            frostz_bundle_path=req.get("frostz_bundle_path"),
            frostz_output_path=req.get("frostz_output_path"),
            frostz_backend=req.get("frostz_backend"),
            frostz_flux_mode=req.get("frostz_flux_mode", "shape_weighted"),
            frostz_min_bands=int(req.get("frostz_min_bands", 2)),
            sp_run=req.get("sp_run"),
        )
        return inst.process()
    if op == "frostz":
        from shapepipe.modules.frostz_package.frostz import FrostzPhotoz

        res = FrostzPhotoz(
            req["phot_path"],
            req["bundle_path"],
            req["output_path"],
            n_workers=int(req.get("n_workers", 1)),
            backend=req.get("backend", "gpu"),
            flux_mode=req.get("flux_mode", "shape_weighted"),
            min_bands=int(req.get("min_bands", 2)),
        ).process()
        return {
            "status": "ok",
            "n_objects": int(len(res["NBAND"])),
            "n_chrom_valid": int(res["CHROM_VALID"].sum()),
            "output_path": str(req["output_path"]),
        }
    if op == "detect_map":
        import numpy as np
        from astropy.io import fits
        from astropy.wcs import WCS

        from shapepipe.modules.psfex_interp_package import counter_filter as cf
        from shapepipe.modules.psfex_interp_package import detect_kernel as dk
        from shapepipe.pipeline.exp_utils import get_exp_output_dirs

        with open(req["exp_numbers"]) as f:
            exp_ids = [ln.strip() for ln in f if ln.strip()]
        psf_dirs = get_exp_output_dirs(
            req["exp_dir"], req["exp_numbers"], "psfex_runner"
        )
        ccds = dk.collect_ccds(
            req["headers"],
            exp_ids,
            psf_dirs,
            req.get("pattern", "star_split_ratio_80"),
        )
        hdr = fits.getheader(req["image"], 0)
        if "NAXIS1" not in hdr or hdr.get("NAXIS", 0) == 0:
            hdr = fits.getheader(req["image"], 1)
        size = int(req.get("size", 15))
        grid = dk.coadd_psf_grid(
            WCS(hdr),
            (int(hdr["NAXIS2"]), int(hdr["NAXIS1"])),
            ccds,
            n_grid=int(req.get("grid", 16)),
            size=max(25, size + 10),
            default_colour=float(req.get("default_colour", 1.1)),
        )
        kind = req.get("kind", "coadd_psf_map")
        ker, summ = dk.make_kernel(grid, kind, size)
        dk.write_conv(req["conv"], ker)
        if req.get("counter_conv"):
            valid = grid["n_exp"] > 0
            mean_psf = (
                grid["psf"][valid].mean(axis=0) if np.any(valid) else None
            )
            if mean_psf is not None and mean_psf.sum() > 0:
                mean_psf = mean_psf / mean_psf.sum()
            cker, kinfo = cf.counter_kernel(
                mean_psf,
                size=size,
                strength=float(req.get("counter_strength", 0.6)),
            )
            dk.write_conv(req["counter_conv"], cker)
            if req.get("counter_summary"):
                dk.write_summary(
                    req["counter_summary"],
                    {
                        "n_points": int(valid.sum()),
                        "n_ccd_models": int(grid["n_ccd_models"]),
                        "n_ccd_regularized": int(grid["n_ccd_regularized"]),
                        "mean_psf": summ["mean_psf"],
                        "spread": summ["spread"],
                        "kernel": kinfo,
                    },
                )
        if kind == "coadd_psf_map":
            img = np.asarray(fits.getdata(req["image"]), dtype=np.float32)
            wt = np.asarray(fits.getdata(req["weight"]), dtype=np.float32)
            img[wt <= 0] = 0.0
            del wt
            det = dk.detection_image(
                img, None, grid, size=size, backend="gpu", inplace=True
            )
            del img
            fits.PrimaryHDU(det, header=hdr).writeto(
                req["det_out"], overwrite=True
            )
            summ["det_out"] = req["det_out"]
        if req.get("summary"):
            dk.write_summary(req["summary"], summ)
        return {"n_points": summ["n_points"], "backend": "gpu"}
    raise ValueError(f"Unknown jax gpu_server op: {op!r}")


def serve(sock_path: str, stats_path: str):
    """Run the single-GPU multi-op JAX server until SIGTERM/SIGINT."""
    os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
    import jax

    jax.config.update("jax_enable_x64", True)
    jax.config.update("jax_default_matmul_precision", "highest")
    if os.environ.get("SP_JAX_CACHE_DIR"):
        jax.config.update(
            "jax_compilation_cache_dir",
            os.environ["SP_JAX_CACHE_DIR"],
        )
        jax.config.update("jax_persistent_cache_min_compile_time_secs", 1.0)

    devices = [str(d) for d in jax.devices()]
    print(f"jax gpu_server: starting on {sock_path} with devices={devices}", flush=True)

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
        "requests": 0,
        "by_op": {},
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
                    op = str(req.get("op", "psf")).strip().lower()
                    summary = _dispatch_request(req)
                    dt = time.time() - t0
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
