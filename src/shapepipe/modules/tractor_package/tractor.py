"""HIGH-LEVEL MULTI-BAND TRACTOR PHOTOMETRY ORCHESTRATOR.

Coordinates tile loading, uniform empirical PSF construction across all bands,
streaming scene fitting on GPU (JAX) or CPU (JAX CPU / pure NumPy fallback),
optional high-``SKYSIG`` stray-light refitting, star zero-point calibration,
and contract-compliant Parquet output.

"""

from __future__ import annotations

import logging
import multiprocessing
import os
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path
from typing import Any, Iterable

import numpy as np
from astropy.io import fits

from shapepipe.utilities import threads

from . import calibration, cpu_backend, scenes, tile
from .constants import (
    BAND_ZP,
    BANDS,
    FLAG_BOUND_HIT,
    FLAG_NEIGHBOURS_DROPPED,
    FLAG_NOT_FITTED,
    MAX_FRACMASKED,
    NPSF,
    OBJECT_ID_OFFSET,
    PIX_SCALE,
)

LOGGER = logging.getLogger(__name__)


def _select_backend(backend: str):
    """Resolve ``backend`` in ``{'auto', 'gpu', 'cpu', 'jax', 'numpy'}``.

    Returns ``(engine_module, label, jax_device_or_None)``.
    """
    mode = backend.lower().strip()
    if mode == "numpy":
        return cpu_backend, "numpy", None
    if mode == "gpu":
        from . import jax_backend

        gpus = [d for d in jax_backend.jax.devices() if d.platform == "gpu"]
        if not gpus:
            raise RuntimeError(
                "Tractor backend='gpu' requested, but no JAX GPU device is visible"
            )
        return jax_backend, "jax_gpu", gpus[0]
    if mode == "cpu":
        try:
            from . import jax_backend

            threads.start_jax_on_cpu()
            cpus = jax_backend.jax.devices("cpu")
            return jax_backend, "jax_cpu", cpus[0]
        except Exception:
            return cpu_backend, "numpy", None
    if mode == "jax":
        from . import jax_backend

        dev = jax_backend.jax.devices()[0]
        return jax_backend, f"jax_{dev.platform}", dev
    if mode == "auto":
        try:
            from . import jax_backend

            if jax_backend.jax.config.jax_platforms == "cpu":
                threads.start_jax_on_cpu()
            gpus = [d for d in jax_backend.jax.devices() if d.platform == "gpu"]
            if gpus:
                return jax_backend, "jax_gpu", gpus[0]
            dev = jax_backend.jax.devices()[0]
            return jax_backend, f"jax_{dev.platform}", dev
        except ImportError:
            return cpu_backend, "numpy", None
    raise ValueError(
        f"Unknown Tractor backend {backend!r}; expected auto, gpu, cpu, jax, or numpy"
    )


def load_detection_catalogue(
    det_cat_path: str | Path,
    tile_id: str | float | tuple[int, int],
) -> dict[str, np.ndarray]:
    """Load target catalogue from FITS-LDAC ``sexcat``, Parquet, or ``.npz``.

    Reads ``XWIN_WORLD``, ``YWIN_WORLD``, ``MAG_AUTO``, ``FLUX_RADIUS``,
    ``FLAGS``, and optional ``OBJECT_ID``, ``NUMBER``, ``BLEND_ID``,
    ``STAR_FLAG``, and ``EXTINCTION_b``. When ``OBJECT_ID`` is absent,
    generates native ``10**12 + TILE_ID * 10**6 + NUMBER`` per Rule 2 of the
    self-contained ShapePipe contract.

    Parameters
    ----------
    det_cat_path : path-like
        Path to ``sexcat-XXX-YYY.fits``, ``.parquet``, or ``.npz`` catalogue.
    tile_id : str, float, or tuple of (int, int)
        UNIONS tile identifier.

    Returns
    -------
    dict of str to numpy.ndarray
        Standardized catalogue arrays aligned 1-to-1 with input rows.

    """
    path = Path(det_cat_path)
    raw: dict[str, np.ndarray] = {}
    if path.suffix == ".npz":
        with np.load(path, allow_pickle=False) as data:
            raw = {k: np.asarray(data[k]) for k in data.files}
    elif path.suffix == ".parquet":
        import pyarrow.parquet as pq

        tbl = pq.read_table(path)
        raw = {name: tbl[name].to_numpy() for name in tbl.column_names}
    else:
        with fits.open(path, memmap=False) as hdul:
            hdu = None
            for cand in hdul:
                if (
                    cand.data is not None
                    and hasattr(cand.data, "dtype")
                    and cand.data.dtype.names is not None
                    and "XWIN_WORLD" in cand.data.dtype.names
                ):
                    hdu = cand
                    break
            if hdu is None:
                raise ValueError(
                    f"No LDAC/table HDU with XWIN_WORLD found in {path}"
                )
            for name in hdu.data.dtype.names:
                if name in ("VIGNET", "SEG_VIGNET"):
                    continue
                raw[name] = np.asarray(hdu.data[name])

    n_obj = len(raw["XWIN_WORLD"])
    xxx, yyy = tile.parse_tile_id(tile_id)
    tid_int = xxx * 1000 + yyy
    if "OBJECT_ID" in raw:
        object_id = np.asarray(raw["OBJECT_ID"], dtype=np.int64)
    elif "NUMBER" in raw:
        object_id = (
            OBJECT_ID_OFFSET
            + tid_int * 10**6
            + np.asarray(raw["NUMBER"], dtype=np.int64)
        )
    else:
        object_id = (
            OBJECT_ID_OFFSET
            + tid_int * 10**6
            + np.arange(1, n_obj + 1, dtype=np.int64)
        )

    out: dict[str, np.ndarray] = {
        "OBJECT_ID": object_id,
        "XWIN_WORLD": np.asarray(raw["XWIN_WORLD"], dtype=np.float64),
        "YWIN_WORLD": np.asarray(raw["YWIN_WORLD"], dtype=np.float64),
        "MAG_AUTO": np.asarray(raw["MAG_AUTO"], dtype=np.float64),
        "FLUX_RADIUS": np.asarray(raw["FLUX_RADIUS"], dtype=np.float64),
        "FLAGS": np.asarray(
            raw.get("FLAGS", np.zeros(n_obj, dtype=np.int32)),
            dtype=np.int32,
        ),
    }
    if "BLEND_ID" in raw:
        out["BLEND_ID"] = np.asarray(raw["BLEND_ID"], dtype=np.int64)
    if "STAR_FLAG" in raw:
        out["STAR_FLAG"] = np.asarray(raw["STAR_FLAG"], dtype=bool)
    for b in BANDS:
        ekey = f"EXTINCTION_{b}"
        if ekey in raw:
            out[ekey] = np.asarray(raw[ekey], dtype=np.float32)
    return out


def worker_shape(cores):
    """The processes that share ``cores``, and how many cores each gets.

    From 16 cores on, eight processes of several cores: one more process costs
    3 GB and compiles every fit again.
    """
    width = max(1, cores // 8)
    return cores // width, width


def _start_worker(width):
    """Give a worker process JAX on the CPU, ``width`` cores wide."""
    os.environ["JAX_PLATFORMS"] = "cpu"
    from . import jax_backend  # noqa: F401 (configures JAX before it starts)

    threads.start_jax_on_cpu(width)


def _fit_bucket_chunk_worker(args):
    """JAX-CPU worker fitting one slice of a bucket."""
    from . import jax_backend

    (
        data,
        ivar,
        psf,
        psf_idx,
        x0,
        y0,
        theta0,
        active,
        free,
        sig_w,
        n_iter,
        sky,
        chunk,
        sig_floor,
    ) = args
    stamp_s = data.shape[-1]
    fft_n = jax_backend.fft_size(stamp_s)
    psf_k = jax_backend.precompute_psf_k(psf, fft_n)
    fit_out = jax_backend.fit_scenes(
        data,
        ivar,
        psf_k,
        psf_idx,
        x0,
        y0,
        theta0,
        np.zeros_like(active),
        active,
        free=free,
        n_iter=n_iter,
        chunk=chunk,
        sky=sky,
        sig_w=sig_w,
        sig_floor=sig_floor,
    )
    return fit_out


def fit_tile_arrays(
    img: np.ndarray,
    ivar: np.ndarray,
    psf: np.ndarray,
    cells: np.ndarray,
    x: np.ndarray,
    y: np.ndarray,
    rmag: np.ndarray,
    flux_radius: np.ndarray,
    fr_star: float,
    noise_corr: np.ndarray,
    targets: np.ndarray | None = None,
    blend_id: np.ndarray | None = None,
    backend: str = "auto",
    n_iter: int = 12,
    sky: bool = False,
    sky_refit_sigma: float | None = None,
    n_workers: int = 1,
    budget: float | None = None,
    sig_floor: float | None = None,
) -> tuple[dict[str, np.ndarray], list[dict[str, Any]], str]:
    """Run multi-band Tractor + GAaP photometry on calibrated tile arrays.

    Streams chunks directly from the unpadded ``(B, H, W)`` tile arrays so
    host RAM stays bounded while saturating H100 GPUs (or sharding across
    CPU worker processes when ``n_workers > 1``).

    Parameters
    ----------
    img, ivar : numpy.ndarray
        Calibrated tile stacks of shape ``(B, H, W)`` float32.
    psf : numpy.ndarray
        Empirical pixel PSF stack of shape ``(C, B, P, P)`` float32.
    cells : numpy.ndarray
        PSF cell index per catalogue object, shape ``(N_cat,)``.
    x, y : numpy.ndarray
        0-indexed pixel positions of all catalogue objects.
    rmag, flux_radius : numpy.ndarray
        Detection-band magnitude and ``FLUX_RADIUS`` [pix].
    fr_star : float
        Modal stellar ``FLUX_RADIUS`` [pix] for initial intrinsic size guess.
    noise_corr : numpy.ndarray
        Per-band 5x5 pixel noise correlation factor ``(B,)`` (used to restore
        per-pixel ``rchisq`` by ``noise_corr**2``).
    targets : numpy.ndarray, optional
        Indices of catalogue rows to fit; defaults to interior finite rows.
    blend_id : numpy.ndarray, optional
        Connected-component blend IDs prioritising co-blended neighbours.
    backend : {'auto', 'jax', 'numpy'}, optional
        Compute backend, default ``'auto'``.
    n_iter : int, optional
        Number of Levenberg-Marquardt iterations, default ``12``.
    sky : bool, optional
        Fit a free constant stamp sky jointly during LM, default ``False``.
    sky_refit_sigma : float or None, optional
        When ``sky=False``, refit targets whose ``max_b |SKYSIG_b|`` exceeds
        this threshold with ``sky=True``. Default ``None`` (flag only).
    n_workers : int, optional
        Cores that JAX-CPU worker processes share when running on CPU
        (ignored on GPU), default ``1``.
    budget : float or None, optional
        Memory budget in bytes per batch for :func:`jax_backend.chunk_for`.

    Returns
    -------
    tuple
        ``(raw_fit_dict, timing_list, backend_label)``.

    """
    n_bands, height, width = img.shape
    n_cat = len(x)
    rm_clean = np.where(np.isfinite(rmag), rmag, 26.0)
    fr_clean = np.clip(np.nan_to_num(flux_radius, nan=2.0), 0.5, 40.0)
    re0 = np.sqrt(np.maximum(fr_clean**2 - fr_star**2, 0.4**2))
    s_sizes = scenes.stamp_size(rm_clean, fr_clean)

    # Dynamic minimum PSF-matching floor across all loaded bands so
    # shape-weighted Fourier deconvolution stays strictly damped.
    if sig_floor is None or sig_floor <= 0.0:
        band_sig_med = []
        for bi in range(n_bands):
            fwhms = [
                tile.psf_fwhm_pix(psf[ci, bi])
                for ci in range(psf.shape[0])
            ]
            fwhms = [f for f in fwhms if np.isfinite(f) and f > 0.0]
            if fwhms:
                band_sig_med.append(float(np.median(fwhms)) / 2.35482005)
        sig_psf_max = max(band_sig_med) if band_sig_med else (0.7 / PIX_SCALE)
        sw_sig_floor = float(max(1.15 * sig_psf_max, 0.5 / PIX_SCALE))
    else:
        sw_sig_floor = float(sig_floor)

    if targets is None:
        inside = (
            np.isfinite(x)
            & np.isfinite(y)
            & (x > 5.0)
            & (x < width - 5.0)
            & (y > 5.0)
            & (y < height - 5.0)
            & np.isfinite(rmag)
        )
        tgt = np.flatnonzero(inside)
    else:
        tgt = np.asarray(targets, dtype=np.int64)

    out: dict[str, np.ndarray] = {
        "flux": np.full((n_cat, n_bands), np.nan, dtype=np.float32),
        "ferr": np.full((n_cat, n_bands), np.nan, dtype=np.float32),
        "ferr_tot": np.full((n_cat, n_bands), np.nan, dtype=np.float32),
        "ferr_iso": np.full((n_cat, n_bands), np.nan, dtype=np.float32),
        "psf_flux": np.full((n_cat, n_bands), np.nan, dtype=np.float32),
        "psf_ferr": np.full((n_cat, n_bands), np.nan, dtype=np.float32),
        "gaap": np.full((n_cat, n_bands), np.nan, dtype=np.float32),
        "gaap_err": np.full((n_cat, n_bands), np.nan, dtype=np.float32),
        "sw": np.full((n_cat, n_bands), np.nan, dtype=np.float32),
        "sw_err": np.full((n_cat, n_bands), np.nan, dtype=np.float32),
        "rchisq": np.full((n_cat, n_bands), np.nan, dtype=np.float32),
        "fracflux": np.full((n_cat, n_bands), np.nan, dtype=np.float32),
        "fracmasked": np.full((n_cat, n_bands), np.nan, dtype=np.float32),
        "skysig": np.full((n_cat, n_bands), np.nan, dtype=np.float32),
        "npix": np.zeros((n_cat, n_bands), dtype=np.int32),
        "ok": np.zeros((n_cat, n_bands), dtype=bool),
        "re_arcsec": np.full(n_cat, np.nan, dtype=np.float32),
        "sersic_n": np.full(n_cat, np.nan, dtype=np.float32),
        "g1": np.full(n_cat, np.nan, dtype=np.float32),
        "g2": np.full(n_cat, np.nan, dtype=np.float32),
        "dchi2_psf": np.full(n_cat, np.nan, dtype=np.float32),
        "flags": np.full(n_cat, FLAG_NOT_FITTED, dtype=np.int32),
        "stamp_s": np.zeros(n_cat, dtype=np.int32),
        "k_cap": np.zeros(n_cat, dtype=np.int32),
        "n_acc": np.zeros(n_cat, dtype=np.int32),
    }

    buckets = scenes.plan_scenes(
        x,
        y,
        rm_clean,
        s_sizes,
        targets=tgt,
        blend_id=blend_id,
        re_pix=fr_clean,
    )
    eng, eng_name, jax_dev = _select_backend(backend)
    use_mp = (
        n_workers > 1
        and eng_name == "jax_cpu"
    )
    n_workers, width = worker_shape(n_workers)
    if use_mp:
        eng_name = f"jax_cpu_mp{n_workers}"

    psf_k_cache: dict[int, Any] = {}
    timing: list[dict[str, Any]] = []
    seen_buckets: set[tuple[int, int]] = set()
    refit_records: list[tuple[scenes.SceneBucket, np.ndarray]] = []
    pool = (
        ProcessPoolExecutor(
            max_workers=n_workers,
            mp_context=multiprocessing.get_context("spawn"),
            initializer=_start_worker,
            initargs=(width,),
        )
        if use_mp
        else None
    )

    def _get_psfk(stamp_s: int):
        if stamp_s not in psf_k_cache:
            fft_n = eng.fft_size(stamp_s)
            pk = eng.precompute_psf_k(psf, fft_n)
            if jax_dev is not None:
                pk = eng.jax.device_put(pk, jax_dev)
            psf_k_cache[stamp_s] = pk
        return psf_k_cache[stamp_s]

    def _store(idx, res, gf, ge, bucket: scenes.SceneBucket, dropped_sub):
        out["flux"][idx] = res["flux"]
        out["ferr"][idx] = 1.0 / np.sqrt(
            np.maximum(res["flux_ivar"], 1e-30)
        )
        out["ferr_tot"][idx] = np.sqrt(
            np.maximum(res["flux_var_tot"], 1e-30)
        )
        out["ferr_iso"][idx] = 1.0 / np.sqrt(
            np.maximum(res["flux_ivar_iso"], 1e-30)
        )
        out["psf_flux"][idx] = res["psf_flux"]
        out["psf_ferr"][idx] = 1.0 / np.sqrt(
            np.maximum(res["psf_flux_ivar"], 1e-30)
        )
        out["gaap"][idx] = gf
        out["gaap_err"][idx] = ge
        out["sw"][idx] = res["sw_flux"]
        out["sw_err"][idx] = np.sqrt(np.maximum(res["sw_var"], 0.0))
        out["rchisq"][idx] = res["rchisq"]
        out["fracflux"][idx] = res["fracflux"]
        out["fracmasked"][idx] = res["fracmasked"]
        out["skysig"][idx] = res["skysig"]
        out["npix"][idx] = res["npix"]

        th_t = res["theta"][:, 0]
        out["re_arcsec"][idx] = np.exp(th_t[:, 2]) * PIX_SCALE
        out["sersic_n"][idx] = th_t[:, 3]
        out["g1"][idx] = th_t[:, 4]
        out["g2"][idx] = th_t[:, 5]
        out["dchi2_psf"][idx] = np.sum(
            res["psf_chi2"] - res["chi2b"], axis=1
        )
        out["stamp_s"][idx] = bucket.S
        out["k_cap"][idx] = bucket.K
        out["n_acc"][idx] = res["n_acc"]

        flg = np.zeros(len(idx), dtype=np.int32)
        flg |= np.where(dropped_sub, FLAG_NEIGHBOURS_DROPPED, 0)
        flg |= np.where(res["bound_hit"], FLAG_BOUND_HIT, 0)
        any_valid = np.any(
            (res["npix"] > 0) & np.isfinite(res["flux"]), axis=1
        )
        flg |= np.where(~any_valid, FLAG_NOT_FITTED, 0)
        out["flags"][idx] = flg

    try:
        for bucket in buckets:
            n_b = len(bucket.idx)
            t_start = time.perf_counter()
            sig_w_all = np.minimum(
                np.sqrt(
                    (fr_clean[bucket.idx] / 1.1774) ** 2
                    + (0.7 / PIX_SCALE) ** 2
                ),
                bucket.S / 6.0,
            ).astype(np.float32)

            if pool is not None and n_b >= n_workers:
                chunk_mp = eng.chunk_for(
                    bucket.S, bucket.K, n_bands, budget=budget or 4.0e8
                )
                splits = np.array_split(np.arange(n_b), n_workers)
                tasks = []
                for sp in splits:
                    d_sub, v_sub = scenes.extract_chunk_stamps(
                        img, ivar, bucket.corner[sp], bucket.S
                    )
                    th0_sub = scenes.start_params(bucket.nbr[sp], re0)
                    tasks.append(
                        (
                            d_sub,
                            v_sub,
                            psf,
                            cells[bucket.idx[sp]],
                            bucket.x0[sp],
                            bucket.y0[sp],
                            th0_sub,
                            bucket.active[sp],
                            bucket.free[sp],
                            sig_w_all[sp],
                            n_iter,
                            sky,
                            chunk_mp,
                            sw_sig_floor,
                        )
                    )
                parts = list(pool.map(_fit_bucket_chunk_worker, tasks))
                for sp, part in zip(splits, parts):
                    gf = part.pop("gaap")
                    ge = part.pop("gaap_err")
                    _store(
                        bucket.idx[sp],
                        part,
                        gf,
                        ge,
                        bucket,
                        bucket.dropped[sp],
                    )
                sec = time.perf_counter() - t_start
                key = (bucket.S, bucket.K)
                timing.append(
                    {
                        "S": bucket.S,
                        "K": bucket.K,
                        "N": int(n_b),
                        "sec": float(sec),
                        "compiled": key not in seen_buckets,
                    }
                )
                seen_buckets.add(key)
                if (not sky) and (sky_refit_sigma is not None):
                    ss = out["skysig"][bucket.idx]
                    flagged_local = np.flatnonzero(
                        np.any(np.abs(ss) > float(sky_refit_sigma), axis=1)
                    )
                    if len(flagged_local) > 0:
                        refit_records.append((bucket, flagged_local))
                continue

            psf_k = _get_psfk(bucket.S)
            if eng_name.startswith("jax"):
                chunk_sz = eng.chunk_for(
                    bucket.S, bucket.K, n_bands, budget=budget
                )
                host_step = max(chunk_sz * 4, 256)
            else:
                chunk_sz = None
                host_step = 256

            for offset in range(0, n_b, host_step):
                sl = slice(offset, min(offset + host_step, n_b))
                idx_sub = bucket.idx[sl]
                d_sub, v_sub = scenes.extract_chunk_stamps(
                    img, ivar, bucket.corner[sl], bucket.S
                )
                th0_sub = scenes.start_params(bucket.nbr[sl], re0)
                if eng_name.startswith("jax"):
                    res = eng.fit_scenes(
                        d_sub,
                        v_sub,
                        psf_k,
                        cells[idx_sub],
                        bucket.x0[sl],
                        bucket.y0[sl],
                        th0_sub,
                        np.zeros_like(bucket.active[sl]),
                        bucket.active[sl],
                        free=bucket.free[sl],
                        n_iter=n_iter,
                        chunk=chunk_sz,
                        sky=sky,
                        sig_w=sig_w_all[sl],
                        device=jax_dev,
                        sig_floor=sw_sig_floor,
                    )
                    gf = res.pop("gaap")
                    ge = res.pop("gaap_err")
                else:
                    res = eng.fit_scenes(
                        d_sub,
                        v_sub,
                        psf_k,
                        cells[idx_sub],
                        bucket.x0[sl],
                        bucket.y0[sl],
                        th0_sub,
                        np.zeros_like(bucket.active[sl]),
                        bucket.active[sl],
                        free=bucket.free[sl],
                        n_iter=n_iter,
                        chunk=chunk_sz,
                        sky=sky,
                        sig_floor=sw_sig_floor,
                    )
                    gf, ge = eng.gaap_photometry(
                        d_sub,
                        v_sub,
                        psf_k,
                        cells[idx_sub],
                        bucket.x0[sl, 0],
                        bucket.y0[sl, 0],
                        sig_w_all[sl],
                    )
                _store(idx_sub, res, gf, ge, bucket, bucket.dropped[sl])

            sec = time.perf_counter() - t_start
            key = (bucket.S, bucket.K)
            timing.append(
                {
                    "S": bucket.S,
                    "K": bucket.K,
                    "N": int(n_b),
                    "sec": float(sec),
                    "compiled": key not in seen_buckets,
                }
            )
            seen_buckets.add(key)

            if (not sky) and (sky_refit_sigma is not None):
                ss = out["skysig"][bucket.idx]
                flagged_local = np.flatnonzero(
                    np.any(np.abs(ss) > float(sky_refit_sigma), axis=1)
                )
                if len(flagged_local) > 0:
                    refit_records.append((bucket, flagged_local))

        # Optional second pass with sky=True only for SKYSIG-flagged targets.
        for bucket, loc in refit_records:
            idx_sub = bucket.idx[loc]
            if pool is not None and len(loc) >= n_workers:
                chunk_mp = eng.chunk_for(
                    bucket.S, bucket.K, n_bands, budget=budget or 4.0e8
                )
                splits = np.array_split(loc, n_workers)
                tasks = []
                for sp in splits:
                    d_sub, v_sub = scenes.extract_chunk_stamps(
                        img, ivar, bucket.corner[sp], bucket.S
                    )
                    th0_sub = scenes.start_params(bucket.nbr[sp], re0)
                    sig_w_sp = np.minimum(
                        np.sqrt(
                            (fr_clean[bucket.idx[sp]] / 1.1774) ** 2
                            + (0.7 / PIX_SCALE) ** 2
                        ),
                        bucket.S / 6.0,
                    ).astype(np.float32)
                    tasks.append(
                        (
                            d_sub,
                            v_sub,
                            psf,
                            cells[bucket.idx[sp]],
                            bucket.x0[sp],
                            bucket.y0[sp],
                            th0_sub,
                            bucket.active[sp],
                            bucket.free[sp],
                            sig_w_sp,
                            n_iter,
                            True,
                            chunk_mp,
                            sw_sig_floor,
                        )
                    )
                parts = list(pool.map(_fit_bucket_chunk_worker, tasks))
                for sp, part in zip(splits, parts):
                    part.pop("gaap", None)
                    part.pop("gaap_err", None)
                    sp_idx = bucket.idx[sp]
                    _store(
                        sp_idx,
                        part,
                        out["gaap"][sp_idx],
                        out["gaap_err"][sp_idx],
                        bucket,
                        bucket.dropped[sp],
                    )
                continue

            psf_k = _get_psfk(bucket.S)
            d_sub, v_sub = scenes.extract_chunk_stamps(
                img, ivar, bucket.corner[loc], bucket.S
            )
            th0_sub = scenes.start_params(bucket.nbr[loc], re0)
            chunk_sz = (
                eng.chunk_for(bucket.S, bucket.K, n_bands, budget=budget)
                if eng_name.startswith("jax")
                else None
            )
            fit_kwargs = dict(
                free=bucket.free[loc],
                n_iter=n_iter,
                chunk=chunk_sz,
                sky=True,
                sig_floor=sw_sig_floor,
            )
            if eng_name.startswith("jax"):
                sig_w_loc = np.minimum(
                    np.sqrt(
                        (fr_clean[idx_sub] / 1.1774) ** 2
                        + (0.7 / PIX_SCALE) ** 2
                    ),
                    bucket.S / 6.0,
                ).astype(np.float32)
                fit_kwargs["sig_w"] = sig_w_loc
                fit_kwargs["device"] = jax_dev
            res = eng.fit_scenes(
                d_sub,
                v_sub,
                psf_k,
                cells[idx_sub],
                bucket.x0[loc],
                bucket.y0[loc],
                th0_sub,
                np.zeros_like(bucket.active[loc]),
                bucket.active[loc],
                **fit_kwargs,
            )
            res.pop("gaap", None)
            res.pop("gaap_err", None)
            _store(
                idx_sub,
                res,
                out["gaap"][idx_sub],
                out["gaap_err"][idx_sub],
                bucket,
                bucket.dropped[loc],
            )
    finally:
        if pool is not None:
            pool.shutdown(wait=True)

    corr2 = np.asarray(noise_corr, dtype=np.float32) ** 2
    out["rchisq"] *= corr2[None, :]

    ok_mask = (
        (out["fracmasked"] <= MAX_FRACMASKED)
        & np.isfinite(out["flux"])
        & np.isfinite(out["ferr"])
        & ((out["flags"] & FLAG_NOT_FITTED)[:, None] == 0)
    )
    out["ok"] = ok_mask
    for k in (
        "flux",
        "ferr",
        "ferr_tot",
        "ferr_iso",
        "gaap",
        "gaap_err",
        "sw",
        "sw_err",
        "rchisq",
        "fracflux",
        "fracmasked",
        "skysig",
    ):
        out[k] = np.where(ok_mask, out[k], np.nan).astype(np.float32)

    out["sw_sig_floor_arcsec"] = np.float32(sw_sig_floor * PIX_SCALE)
    return out, timing, eng_name


class TractorPhotometry:
    """Multi-band forward-model Tractor photometry stage for one UNIONS tile.

    Parameters
    ----------
    det_cat_path : path-like
        Path to ``det_cat`` (``sexcat-*.fits``, ``.parquet``, or ``.npz``).
    tile_id : str, float, or tuple of (int, int)
        UNIONS tile identifier.
    band_dirs : iterable of path-like
        Directories searched for multi-band tile FITS images and weights.
    output_path : path-like
        Output Parquet path (``tractor_phot-XXX-YYY.parquet``).
    bands : iterable of str, optional
        Bands to measure, default ``BANDS`` (``u, g, r, i, z, z2``). Each must
        have an image and a weight.
    weightless_bands : iterable of str, optional
        Bands without weights, whose noise is estimated from the sky.
    dust_map_path : path-like or None, optional
        HEALPix FITS dust map for ``E(B-V)`` lookup (e.g. ``sfd_ebv.fits``).
    dust_scale : float, optional
        Multiplicative dust-map recalibration factor, default ``1.0``.
    backend : {'auto', 'jax', 'numpy'}, optional
        Fitting backend, default ``'auto'``.
    n_iter : int, optional
        Levenberg-Marquardt iterations per scene, default ``12``.
    sky : bool, optional
        Jointly fit a constant stamp sky in every band, default ``False``.
    sky_refit_sigma : float or None, optional
        Optional ``|SKYSIG_b|`` threshold triggering a ``sky=True`` refit.
    ncell : int, optional
        Spatial PSF cell grid per tile side, default ``5``.
    min_psf_stars : int, optional
        Minimum stars for a cell-specific PSF, default ``12``.
    n_workers : int, optional
        Cores that JAX CPU worker processes share, default ``1``.
    max_targets : int, optional
        Optional cap on fitted targets (random subsample for smoke tests).
    w_log : logging.Logger, optional
        Logger instance.

    """

    def __init__(
        self,
        det_cat_path: str | Path,
        tile_id: str | float | tuple[int, int],
        band_dirs: Iterable[str | Path],
        output_path: str | Path,
        bands: Iterable[str] = BANDS,
        weightless_bands: Iterable[str] = (),
        dust_map_path: str | Path | None = None,
        dust_scale: float = 1.0,
        backend: str = "auto",
        n_iter: int = 12,
        sky: bool = False,
        sky_refit_sigma: float | None = None,
        ncell: int = 5,
        min_psf_stars: int = 12,
        n_workers: int = 1,
        max_targets: int = 0,
        frostz_bundle_path: str | Path | None = None,
        frostz_output_path: str | Path | None = None,
        frostz_backend: str | None = None,
        frostz_flux_mode: str = "shape_weighted",
        frostz_min_bands: int = 2,
        sp_run: str | Path | None = None,
        w_log: logging.Logger | None = None,
    ):
        self.det_cat_path = Path(det_cat_path)
        self.tile_id = tile_id
        self.band_dirs = [Path(d) for d in band_dirs if d]
        self.output_path = Path(output_path)
        self.bands = tuple(bands)
        self.weightless_bands = tuple(weightless_bands)
        self.sp_run = (
            Path(sp_run)
            if sp_run
            else (
                Path(os.environ["SP_RUN"])
                if os.environ.get("SP_RUN", "").strip()
                else None
            )
        )
        self.dust_map_path = (
            None if not dust_map_path else Path(dust_map_path)
        )
        self.dust_scale = float(dust_scale)
        self.backend = backend
        self.n_iter = int(n_iter)
        self.sky = bool(sky)
        self.sky_refit_sigma = sky_refit_sigma
        self.ncell = int(ncell)
        self.min_psf_stars = int(min_psf_stars)
        self.n_workers = int(n_workers)
        self.max_targets = int(max_targets)
        self.frostz_bundle_path = (
            None if not frostz_bundle_path else Path(frostz_bundle_path)
        )
        self.frostz_output_path = (
            None if not frostz_output_path else Path(frostz_output_path)
        )
        self.frostz_backend = frostz_backend
        self.frostz_flux_mode = str(frostz_flux_mode or "shape_weighted")
        self.frostz_min_bands = int(frostz_min_bands)
        self.w_log = LOGGER if w_log is None else w_log

    def process(
        self,
        psf_override: dict[str, np.ndarray] | None = None,
        zpcorr_override: dict[str, float] | None = None,
    ) -> dict[str, Any]:
        """Run tile calibration, PSF stacking, Tractor fit, and Parquet I/O.

        When ``frostz_bundle_path`` is configured, also runs Stage 4 ``frostz``
        directly on the in-memory photometry columns (eliminating the Parquet
        round-trip and second process/JAX cold-start) and writes
        ``frostz_sed-XXX-YYY.parquet``.

        Returns
        -------
        dict
            Summary dictionary with timings, band diagnostics, and output path.

        """
        t_all = time.perf_counter()
        cat = load_detection_catalogue(self.det_cat_path, self.tile_id)
        ra = cat["XWIN_WORLD"]
        dec = cat["YWIN_WORLD"]
        n_cat = len(ra)

        # Every band is located before any is read (a missing one raises), and
        # one contiguous (B, H, W) stack allocated after the first is loaded.
        for b in self.bands:
            tile.find_band_files(
                self.tile_id, b, self.band_dirs, sp_run=self.sp_run,
                weightless=self.weightless_bands,
            )
        bands_loaded: list[str] = list(self.bands)
        psfs: list[np.ndarray] = []
        band_info: dict[str, dict[str, Any]] = {}

        def _load_and_prep(band_name: str):
            loaded = tile.load_band_image(
                self.tile_id, band_name, self.band_dirs, sp_run=self.sp_run,
                weightless=self.weightless_bands,
            )
            img_b, iv_b, hdr_b, good_b = loaded
            img_c, iv_c, inf = tile.calibrate_band(
                img_b, iv_b, good_b, inplace=True
            )
            del good_b
            return band_name, img_c, iv_c, hdr_b, inf

        def _build_psf_for_band(b, img_c, iv_c, inf):
            if psf_override is not None and b in psf_override:
                psf_b = np.asarray(psf_override[b], dtype=np.float32)
                fw = np.array(
                    [tile.psf_fwhm_pix(p) * PIX_SCALE for p in psf_b]
                )
                inf["psf_source"] = "override"
                inf["psf_wing_corr"] = 1.0
            elif not np.any(stars):
                psf_b = np.zeros((self.ncell**2, NPSF, NPSF), np.float32)
                fw = np.array([np.nan])
                inf["psf_source"] = "none"
            else:
                psf_b, nst, fw = tile.build_empirical_psf(
                    img_c,
                    iv_c,
                    x_pix[stars],
                    y_pix[stars],
                    ncell=self.ncell,
                    min_stars=self.min_psf_stars,
                )
                inf["psf_source"] = "empirical_stack"
                inf["psf_stars"] = int(nst.sum())
                inf["psf_cells_own"] = int((nst >= self.min_psf_stars).sum())
                inf["psf_wing_corr"] = tile.psf_wing_correction(
                    img_c, iv_c, x_pix[stars], y_pix[stars]
                )
            inf["psf_fwhm_med"] = float(np.median(fw))
            inf["coverage"] = float((iv_c > 0.0).mean())
            return psf_b

        n_avail = len(bands_loaded)
        # Load band 0 first to determine tile dimensions and WCS grid, then
        # allocate the contiguous stacks and fill remaining bands concurrently
        # in place without holding a duplicate copy of every band in host RAM.
        first = _load_and_prep(bands_loaded[0])
        _, img0, iv0, hdr0, inf0 = first
        height, width = img0.shape
        img_stack = np.empty((n_avail, height, width), dtype=np.float32)
        ivar_stack = np.empty((n_avail, height, width), dtype=np.float32)
        img_stack[0] = img0
        ivar_stack[0] = iv0
        band_info[bands_loaded[0]] = inf0
        del first, img0, iv0

        def _load_into_slot(slot: int):
            bn = bands_loaded[slot]
            item = _load_and_prep(bn)
            _, ic, ivc, hdr_b, infb = item
            if not tile.same_grid(hdr0, hdr_b):
                raise ValueError(
                    f"Band {bn} WCS grid differs from {bands_loaded[0]}"
                )
            img_stack[slot] = ic
            ivar_stack[slot] = ivc
            del ic, ivc
            return bn, infb

        n_io_workers = min(4, n_avail)
        if n_avail > 1:
            with ThreadPoolExecutor(
                max_workers=min(n_io_workers, n_avail - 1)
            ) as pool:
                for bn, infb in pool.map(_load_into_slot, range(1, n_avail)):
                    band_info[bn] = infb

        x_pix, y_pix = tile.pixel_xy(hdr0, ra, dec)
        stars, fr_star = tile.select_stars(
            cat["MAG_AUTO"],
            cat["FLUX_RADIUS"],
            cat["FLAGS"],
            star_flag=cat.get("STAR_FLAG"),
        )

        def _psf_slot(slot: int):
            bn = bands_loaded[slot]
            return _build_psf_for_band(
                bn, img_stack[slot], ivar_stack[slot], band_info[bn]
            )

        if n_io_workers > 1:
            with ThreadPoolExecutor(max_workers=n_io_workers) as pool:
                psfs = list(pool.map(_psf_slot, range(n_avail)))
        else:
            psfs = [_psf_slot(0)]

        psf_stack = np.stack(psfs, axis=1)
        del psfs
        load_sec = time.perf_counter() - t_all

        if self.dust_map_path is not None:
            ebv = tile.lookup_ebv(
                ra, dec, self.dust_map_path, scale=self.dust_scale
            )
            ext_dict = tile.extinction_per_band(ebv, BANDS)
            dust_source = f"{self.dust_map_path.name}*{self.dust_scale}"
        elif any(f"EXTINCTION_{b}" in cat for b in BANDS):
            zeros = np.zeros(n_cat, dtype=np.float32)
            ext_dict = {
                b: cat.get(f"EXTINCTION_{b}", zeros)
                for b in BANDS
            }
            dust_source = "catalogue"
        else:
            ext_dict = {b: np.zeros(n_cat, dtype=np.float32) for b in BANDS}
            dust_source = "none"

        height, width = img_stack.shape[1:]
        inside = (
            np.isfinite(x_pix)
            & np.isfinite(y_pix)
            & (x_pix > 5.0)
            & (x_pix < width - 5.0)
            & (y_pix > 5.0)
            & (y_pix < height - 5.0)
            & np.isfinite(cat["MAG_AUTO"])
        )
        if psf_override is None and not np.any(stars):
            # No star gives the tile a PSF: its objects stay unfitted.
            inside[:] = False
        targets = np.flatnonzero(inside)
        if self.max_targets > 0 and len(targets) > self.max_targets:
            rng = np.random.default_rng(0)
            targets = np.sort(
                rng.choice(targets, size=self.max_targets, replace=False)
            )

        cells = tile.cell_index(
            x_pix, y_pix, (height, width), ncell=self.ncell
        )
        noise_corr = np.array(
            [float(band_info[b]["noise_corr"]) for b in bands_loaded],
            dtype=np.float32,
        )

        t_fit = time.perf_counter()
        raw_fit, timing, eng_name = fit_tile_arrays(
            img=img_stack,
            ivar=ivar_stack,
            psf=psf_stack,
            cells=cells,
            x=x_pix,
            y=y_pix,
            rmag=cat["MAG_AUTO"],
            flux_radius=cat["FLUX_RADIUS"],
            fr_star=fr_star,
            noise_corr=noise_corr,
            targets=targets,
            blend_id=cat.get("BLEND_ID"),
            backend=self.backend,
            n_iter=self.n_iter,
            sky=self.sky,
            sky_refit_sigma=self.sky_refit_sigma,
            n_workers=self.n_workers,
        )
        fit_sec = time.perf_counter() - t_fit

        zpcorr = {
            b: float(band_info[b].get("psf_wing_corr", 1.0))
            if b in band_info
            else 1.0
            for b in BANDS
        }
        if zpcorr_override:
            zpcorr.update({k: float(v) for k, v in zpcorr_override.items()})

        columns = calibration.build_photometry_columns(
            object_id=cat["OBJECT_ID"],
            bands_present=bands_loaded,
            raw_fit=raw_fit,
            extinction=ext_dict,
            zpcorr=zpcorr,
        )

        metadata: dict[str, Any] = {
            "tile": tile.tile_name_dot(self.tile_id),
            "bands_present": bands_loaded,
            "band_zp": {b: BAND_ZP[b] for b in BANDS},
            "dust_source": dust_source,
            "backend": eng_name,
            "n_cat": int(n_cat),
            "n_fit": int(len(targets)),
            "n_psf_stars_sel": int(np.sum(stars)),
            "fr_star_pix": float(fr_star),
            "sky": self.sky,
            "sky_refit_sigma": self.sky_refit_sigma,
            "sw_sig_floor_arcsec": float(
                raw_fit.get("sw_sig_floor_arcsec", np.nan)
            ),
            "load_sec": float(load_sec),
            "fit_sec": float(fit_sec),
            "total_sec": float(time.perf_counter() - t_all),
            "band_info": band_info,
            "timing": timing,
        }
        for b in BANDS:
            metadata[f"ZPCORR_{b}"] = float(zpcorr[b])

        calibration.write_tractor_parquet(
            self.output_path, columns, metadata=metadata
        )

        # Optional Stage 3 -> Stage 4 in-memory fusion (zero Parquet round-trip
        # and zero second JAX/CUDA cold-start).
        if self.frostz_bundle_path is not None:
            from shapepipe.modules.frostz_package.frostz import load_bundle

            t_fz = time.perf_counter()
            if self.frostz_output_path is not None:
                fz_out = self.frostz_output_path
            else:
                tdash = tile.tile_name_dash(self.tile_id)
                fz_out = self.output_path.parent / f"frostz_sed-{tdash}.parquet"
            fz_be = self.frostz_backend
            if not fz_be:
                fz_be = "gpu" if eng_name == "jax_gpu" else "cpu"
            fz_res = load_bundle(self.frostz_bundle_path).fit_catalogue(
                columns,
                output_path=fz_out,
                n_workers=self.n_workers,
                backend=fz_be,
                flux_mode=self.frostz_flux_mode,
                min_bands=self.frostz_min_bands,
            )
            fz_sec = time.perf_counter() - t_fz
            metadata["frostz_sec"] = float(fz_sec)
            metadata["frostz_backend"] = str(fz_be)
            metadata["frostz_output"] = str(fz_out)
            metadata["frostz_n_valid"] = int(fz_res["CHROM_VALID"].sum())
            metadata["total_sec"] = float(time.perf_counter() - t_all)

        self.w_log.info(
            "tractor: tile %s (%s) fitted %d/%d objects in %.2fs (%s) -> %s",
            metadata["tile"],
            ",".join(bands_loaded),
            len(targets),
            n_cat,
            fit_sec,
            eng_name,
            self.output_path,
        )
        return metadata
