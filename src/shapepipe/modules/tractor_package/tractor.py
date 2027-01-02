"""HIGH-LEVEL MULTI-BAND TRACTOR PHOTOMETRY ORCHESTRATOR.

Coordinates tile loading, uniform empirical PSF construction across all bands,
streaming scene fitting on GPU or CPU,
optional high-``SKYSIG`` stray-light refitting, star zero-point calibration,
and contract-compliant Parquet output.

"""

from __future__ import annotations

import contextlib
import logging
import multiprocessing
import os
import pickle
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path
from typing import Any, Iterable

import numpy as np
from astropy.io import fits

from shapepipe.utilities import threads
from shapepipe.utilities.mask_query import flag_positions
from shapepipe.utilities.stellar_locus import local_star_size

from . import calibration, gaia_zp, scenes, tile
from .constants import (
    BAND_ZP,
    BANDS,
    EXT_COEFF,
    FLAG_BOUND_HIT,
    FLAG_NEIGHBOURS_DROPPED,
    FLAG_NOT_CONVERGED,
    FLAG_NOT_FITTED,
    MAX_FRACMASKED,
    MODEL_ERR_FRAC,
    NPAR,
    NPSF,
    OBJECT_ID_OFFSET,
    PIX_SCALE,
)

LOGGER = logging.getLogger(__name__)
# Least sigma of the Gaussian aperture of the colors, ``FLUX_SW`` [arcsec].
SW_FLOOR_ARCSEC: float = 0.6


def _chunk_for(stamp_s: int, n_src: int, n_bands: int, budget: float | None, platform: str) -> int:
    """Pure-NumPy mirror of ``jax_backend.chunk_for`` so server clients never import JAX."""
    if budget is None:
        if platform != "gpu":
            return 1
        budget = float(os.environ.get("SP_TRACTOR_BUDGET", 1.6e10))
    fft_n = 2 * int(stamp_s)
    per_scene = n_src * (NPAR + 1) * n_bands * fft_n * (fft_n // 2 + 1) * 8 * 5
    exp_val = np.clip(np.floor(np.log2(max(budget / per_scene, 1.0))), 3, 10)
    return int(2**exp_val)


def _room_for(chunk: int) -> int:
    return chunk * max(256 // chunk, 4)


_REMOTE_SCENE_ARRAY_KEYS = (
    "data", "ivar", "psf", "x0", "y0", "theta0", "point", "active", "free",
    "start", "sig_w", "model_err",
)


def _select_backend(backend: str, cpu_threads: int | None = None):
    """Resolve ``backend`` in ``{'auto', 'gpu', 'cpu', 'jax'}``.

    Returns ``(engine_module, label, jax_device)``.
    """
    mode = backend.lower().strip()
    if mode not in ("auto", "gpu", "cpu", "jax"):
        raise ValueError(
            f"Unknown Tractor backend {backend!r}; expected auto, gpu, cpu, or jax"
        )
    from . import jax_backend

    if mode == "cpu":
        threads.start_jax_on_cpu(cpu_threads)
        devices = jax_backend.jax.devices("cpu")
    else:
        if not threads.jax_gpu_visible():
            threads.start_jax_on_cpu(cpu_threads)
        devices = jax_backend.jax.devices()
        gpus = [d for d in devices if d.platform == "gpu"]
        if mode == "gpu" and not gpus:
            raise RuntimeError(
                "Tractor backend='gpu' requested, but no JAX GPU device is visible"
            )
        devices = gpus or devices
    return jax_backend, f"jax_{devices[0].platform}", devices[0]


def catalogue_from_dict(
    raw: dict[str, np.ndarray],
    tile_id: str | float | tuple[int, int],
) -> dict[str, np.ndarray]:
    """Normalize raw detection-catalogue arrays to Tractor's standard schema."""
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
    if "GAIA_STAR" in raw:
        out["GAIA_STAR"] = np.asarray(raw["GAIA_STAR"], dtype=bool)
    if "MASK_NATIVE" in raw:
        out["MASK_NATIVE"] = np.asarray(raw["MASK_NATIVE"], dtype=np.int32)
    if "SNR_WIN" in raw:
        out["SNR_WIN"] = np.asarray(raw["SNR_WIN"], dtype=np.float64)
    for b in BANDS:
        ekey = f"EXTINCTION_{b}"
        if ekey in raw:
            out[ekey] = np.asarray(raw[ekey], dtype=np.float32)
    return out


def load_detection_catalogue(
    det_cat_path: str | Path,
    tile_id: str | float | tuple[int, int],
) -> dict[str, np.ndarray]:
    """Load target catalogue from FITS-LDAC ``sexcat``, Parquet, or ``.npz``.

    Reads ``XWIN_WORLD``, ``YWIN_WORLD``, ``MAG_AUTO``, ``FLUX_RADIUS``,
    ``FLAGS``, and optional ``OBJECT_ID``, ``NUMBER``, ``BLEND_ID``,
    ``STAR_FLAG``, ``GAIA_STAR``, ``SNR_WIN``, and ``EXTINCTION_b``. When ``OBJECT_ID`` is
    absent, generates native ``10**12 + TILE_ID * 10**6 + NUMBER`` per Rule 2
    of the self-contained ShapePipe contract.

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

    return catalogue_from_dict(raw, tile_id)


def _start_worker():
    """Make this process a single-threaded JAX-CPU worker."""
    os.environ["JAX_PLATFORMS"] = "cpu"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMBA_NUM_THREADS"] = "1"
    threads.start_jax_on_cpu(1)


def _fit_in_worker(arguments):
    """Fit some scenes of one bucket in a worker."""
    from . import jax_backend

    return jax_backend.fit_scenes(**arguments)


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
    n_iter: int | None = None,
    sky: bool = False,
    sky_refit_sigma: float | None = None,
    n_workers: int = 1,
    budget: float | None = None,
    sig_floor: float | None = None,
    model_err: float = MODEL_ERR_FRAC,
    flags: np.ndarray | None = None,
    point: np.ndarray | None = None,
    pix_scale: float = PIX_SCALE,
) -> tuple[dict[str, np.ndarray], str]:
    """Run multi-band Tractor + GAaP photometry on calibrated tile arrays.

    Streams chunks directly from the unpadded ``(B, H, W)`` tile arrays so
    host RAM stays bounded while saturating H100 GPUs (or sharding across
    single-threaded CPU workers when ``n_workers > 1``).

    Parameters
    ----------
    img, ivar : numpy.ndarray
        Calibrated tile stacks of shape ``(B, H, W)`` float32.
    psf : numpy.ndarray
        The tile's pixel PSFs, ``(n_psf, P, P)`` float32.
    cells : numpy.ndarray
        Which of them each catalogue object has in each band, ``(N_cat, B)``.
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
    backend : {'auto', 'gpu', 'cpu', 'jax'}, optional
        Compute backend, default ``'auto'``.
    n_iter : int, optional
        Most Levenberg-Marquardt steps of one scene, default
        ``jax_backend.MAX_STEPS``; a scene stops when it has converged.
    sky : bool, optional
        Fit a free constant stamp sky jointly during LM, default ``False``.
    sky_refit_sigma : float or None, optional
        When ``sky=False``, refit targets whose ``max_b |SKYSIG_b|`` exceeds
        this threshold with ``sky=True``, every flux of theirs included save
        the GAaP fluxes of objects the sky would leave below -3 sigma.
        Default ``None`` (flag only).
    n_workers : int, optional
        Number of single-threaded JAX-CPU worker processes when running on CPU
        (ignored on GPU), default ``1``.
    budget : float or None, optional
        Memory budget in bytes per batch for :func:`jax_backend.chunk_for`.
    point : numpy.ndarray of bool, optional
        Catalogue rows whose own fit is that of a point source, whatever their size.

    Returns
    -------
    tuple
        ``(raw_fit_dict, backend_label)``.

    """
    n_bands, height, width = img.shape
    n_cat = len(x)
    rm_clean = np.where(np.isfinite(rmag), rmag, 26.0)
    fr_clean = np.clip(np.nan_to_num(flux_radius, nan=2.0), 0.5, 40.0)
    re0 = np.sqrt(np.maximum(fr_clean**2 - fr_star**2, 0.4**2))
    s_sizes = scenes.stamp_size(rm_clean, fr_clean)
    clean_flags = (
        np.ones(n_cat, dtype=bool)
        if flags is None
        else (np.asarray(flags) == 0)
    )
    star_size = local_star_size(
        fr_clean,
        x,
        y,
        clean_flags
        & np.isfinite(flux_radius)
        & (rm_clean > 18.0)
        & (rm_clean < 20.5),
        fr_star,
    )
    if point is None:
        point = np.zeros(n_cat, dtype=bool)
    b_factors = np.where(
        point, 1, scenes.bin_factor(rm_clean, fr_clean, fr_star=star_size)
    )
    # A star is its PSF, known better than any galaxy's profile: an error that
    # grows with the light would leave its flux to the wings of the PSF.
    model_errs = np.where(
        point | (fr_clean < 1.15 * star_size), 0.0, model_err
    )

    # The color aperture is wider than every band's PSF, so that no band's
    # noise and PSF errors are blown up to match it.
    if sig_floor is None or sig_floor <= 0.0:
        band_sig_med = []
        for bi in range(n_bands):
            fwhms = [tile.psf_fwhm_pix(p) for p in psf[np.unique(cells[:, bi])]]
            fwhms = [f for f in fwhms if np.isfinite(f) and f > 0.0]
            if fwhms:
                band_sig_med.append(float(np.median(fwhms)) / 2.35482005)
        sig_psf_max = max(band_sig_med) if band_sig_med else (0.7 / pix_scale)
        sw_sig_floor = float(max(1.15 * sig_psf_max, SW_FLOOR_ARCSEC / pix_scale))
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
        "n_steps": np.zeros(n_cat, dtype=np.int32),
    }

    buckets = scenes.plan_scenes(
        x,
        y,
        rm_clean,
        s_sizes,
        targets=tgt,
        blend_id=blend_id,
        re_pix=fr_clean,
        bin_factors=b_factors,
    )
    jax_srv = os.environ.get("SP_JAX_SERVER", "").strip()
    use_server = (
        bool(jax_srv)
        and os.environ.get("SP_IN_JAX_SERVER") != "1"
        and str(backend or "auto").strip().lower() in ("auto", "gpu", "jax")
    )
    if use_server:
        from shapepipe.modules.jax_psf_package import gpu_server

        srv_sock = gpu_server._choose_socket(jax_srv)
        srv_shm_dir = gpu_server.shm_dir_for(srv_sock)
        info = gpu_server.submit_to_server(
            srv_sock, {"op": "tractor_backend", "backend": backend}
        )
        eng, eng_name, jax_dev = None, info["backend"], None
        platform = info["platform"]
        use_mp = False
        max_steps = 40
    else:
        eng, eng_name, jax_dev = _select_backend(
            backend, cpu_threads=1 if n_workers > 1 else None
        )
        platform = jax_dev.platform
        use_mp = n_workers > 1 and eng_name == "jax_cpu"
        if use_mp:
            eng_name = f"jax_cpu_mp{n_workers}"
        max_steps = eng.MAX_STEPS

    theta0 = [
        scenes.start_params(bucket.nbr, re0 / bucket.bin)
        for bucket in buckets
    ]
    fitted = [theta.copy() for theta in theta0]

    def _chunk(bucket):
        if use_server:
            return _chunk_for(bucket.S, bucket.K, n_bands, budget, platform)
        return eng.chunk_for(
            bucket.S, bucket.K, n_bands, budget=budget,
            platform=platform,
        )

    def _arguments(b, part, sky):
        bucket = buckets[b]
        idx = bucket.idx[part]
        m = bucket.bin
        data, iv = scenes.extract_chunk_stamps(
            img, ivar, bucket.corner[part], bucket.S, bin_factor=m
        )
        sig_w = np.minimum(
            np.sqrt(
                (fr_clean[idx] / m / 1.1774) ** 2
                + (0.7 / (pix_scale * m)) ** 2
            ),
            bucket.S / 6.0,
        )
        return dict(
            data=data,
            ivar=iv,
            psf=psf[cells[idx]],
            bin_factor=int(m),
            x0=bucket.x0[part],
            y0=bucket.y0[part],
            theta0=theta0[b][part],
            # Only as the target: in a neighbour's fit a point would leave the
            # star's halo to the galaxy.
            point=point[bucket.nbr[part]] & (np.arange(bucket.K) == 0),
            active=bucket.active[part],
            free=bucket.free[part],
            start=fitted[b][part],
            n_iter=int(max_steps if n_iter is None else n_iter),
            chunk=_chunk(bucket),
            sky=bool(sky),
            sig_w=sig_w.astype(np.float32),
            sig_floor=float(sw_sig_floor / m),
            model_err=model_errs[idx],
            pix_scale=float(pix_scale),
        )

    def _fit_remote_arguments(arguments):
        from shapepipe.modules.jax_psf_package import gpu_server
        from shapepipe.modules.ngmix_package.gpu_server import _put_shm, _take_shm, _unlink

        arrs = {k: arguments[k] for k in _REMOTE_SCENE_ARRAY_KEYS}
        kwargs = {k: v for k, v in arguments.items() if k not in _REMOTE_SCENE_ARRAY_KEYS}
        in_shm = _put_shm(srv_shm_dir, arrs)
        try:
            resp = gpu_server.submit_to_server(
                srv_sock,
                {
                    "op": "tractor_scenes",
                    "backend": backend,
                    "in_shm": list(in_shm),
                    "shm_dir": srv_shm_dir,
                    "kwargs": kwargs,
                },
            )
        except BaseException:
            _unlink(in_shm[0])
            raise
        return _take_shm(*resp["out_shm"])

    def _fit(rows, sky, store):
        """Fit ``rows[b]`` of each bucket ``b`` and ``store`` the results.

        A second fit starts from the shapes the first one found.
        """
        parts = []
        for b, loc in enumerate(rows):
            if use_mp:
                # Several parts a worker, since some scenes take far more steps.
                size = max(len(loc) // (4 * n_workers), 1)
            else:
                size = _room_for(_chunk(buckets[b]))
            parts += [(b, loc[i : i + size]) for i in range(0, len(loc), size)]
        # The slowest scenes first, so that no worker is left with them.
        parts.sort(key=lambda p: -(buckets[p[0]].S ** 2) * buckets[p[0]].K)
        if use_mp and len(parts) > 1:
            # Dispatch one part per distinct (S, K) bucket first so workers
            # populate distinct XLA cache entries in parallel instead of
            # queueing behind one bucket's compile lock on a cold run.
            first_per_bucket = []
            rest = []
            seen_sk = set()
            for p in parts:
                sk = (buckets[p[0]].S, buckets[p[0]].K)
                if sk not in seen_sk:
                    seen_sk.add(sk)
                    first_per_bucket.append(p)
                else:
                    rest.append(p)
            parts = first_per_bucket + rest

        if use_mp:
            def _fit_part(p):
                return pool.submit(_fit_in_worker, _arguments(*p, sky)).result()

            results = feeders.map(_fit_part, parts)
            for (b, part), res in zip(parts, results):
                bucket = buckets[b]
                store(bucket.idx[part], res, bucket, bucket.dropped[part])
                fitted[b][part] = res["theta"]
        elif parts:
            # Prefetch the next part's CPU stamp extraction while the GPU fits the current part.
            with ThreadPoolExecutor(max_workers=1) as prep_pool:
                nxt = prep_pool.submit(_arguments, *parts[0], sky)
                for idx_p, (b, part) in enumerate(parts):
                    arguments = nxt.result()
                    if idx_p + 1 < len(parts):
                        nxt = prep_pool.submit(_arguments, *parts[idx_p + 1], sky)
                    res = (
                        _fit_remote_arguments(arguments)
                        if use_server
                        else eng.fit_scenes(device=jax_dev, **arguments)
                    )
                    bucket = buckets[b]
                    store(bucket.idx[part], res, bucket, bucket.dropped[part])
                    fitted[b][part] = res["theta"]

    def _store(idx, res, bucket: scenes.SceneBucket, dropped_sub):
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
        out["gaap"][idx] = res["gaap"]
        out["gaap_err"][idx] = res["gaap_err"]
        out["sw"][idx] = res["sw_flux"]
        out["sw_err"][idx] = np.sqrt(np.maximum(res["sw_var"], 0.0))
        out["rchisq"][idx] = res["rchisq"]
        out["fracflux"][idx] = res["fracflux"]
        out["fracmasked"][idx] = res["fracmasked"]
        out["skysig"][idx] = res["skysig"]
        out["npix"][idx] = res["npix"]

        th_t = res["theta"][:, 0]
        out["re_arcsec"][idx] = np.where(
            point[idx], 0.0, np.exp(th_t[:, 2]) * pix_scale * bucket.bin
        )
        out["sersic_n"][idx] = th_t[:, 3]
        out["g1"][idx] = th_t[:, 4]
        out["g2"][idx] = th_t[:, 5]
        out["dchi2_psf"][idx] = np.sum(
            res["psf_chi2"] - res["chi2b"], axis=1
        )
        out["stamp_s"][idx] = bucket.S
        out["k_cap"][idx] = bucket.K
        out["n_steps"][idx] = res["n_steps"]

        flg = np.zeros(len(idx), dtype=np.int32)
        flg |= np.where(dropped_sub, FLAG_NEIGHBOURS_DROPPED, 0)
        flg |= np.where(res["bound_hit"], FLAG_BOUND_HIT, 0)
        flg |= np.where(res["converged"], 0, FLAG_NOT_CONVERGED)
        any_valid = np.any(
            (res["npix"] > 0) & np.isfinite(res["flux"]), axis=1
        )
        flg |= np.where(~any_valid, FLAG_NOT_FITTED, 0)
        out["flags"][idx] = flg

    def _store_refit(idx, res, bucket: scenes.SceneBucket, dropped_sub):
        # A sky that trades off against an extended model is far above the
        # light on the stamp. It shows as a significantly negative GAaP flux;
        # such an object keeps the first fit without a sky, in every column
        # and band so that its fluxes, errors, colours and shape stay on one
        # footing.
        oversubtracted = np.any(
            (res["fracmasked"] <= MAX_FRACMASKED)
            & (res["gaap"] < -3.0 * res["gaap_err"]),
            axis=1,
        )
        keep = ~oversubtracted
        if np.any(keep):
            _store(
                idx[keep],
                {k: v[keep] for k, v in res.items()},
                bucket,
                dropped_sub[keep],
            )

    pool = feeders = None
    with contextlib.ExitStack() as stack:
        if use_mp:
            pool = stack.enter_context(ProcessPoolExecutor(
                n_workers,
                mp_context=multiprocessing.get_context("spawn"),
                initializer=_start_worker,
            ))
            feeders = stack.enter_context(ThreadPoolExecutor(n_workers + 1))
        _fit([np.arange(len(bucket.idx)) for bucket in buckets], sky, _store)
        # Optional second pass with sky=True only for SKYSIG-flagged targets.
        if (not sky) and (sky_refit_sigma is not None):
            _fit(
                [
                    np.flatnonzero(np.any(
                        np.abs(out["skysig"][bucket.idx]) > sky_refit_sigma,
                        axis=1,
                    ))
                    for bucket in buckets
                ],
                True,
                _store_refit,
            )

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

    out["sw_sig_floor_arcsec"] = np.float32(sw_sig_floor * pix_scale)
    return out, eng_name


def prepare_hsc(
    cat: dict[str, np.ndarray],
    tile_id: str | float | tuple[int, int],
    band: str,
    hsc_dir: str | Path,
    prepared_dir: str | Path,
    headers_path: str | Path | None = None,
    gaia_cat: str | Path | None = None,
    visit_psfs: str | Path | None = None,
) -> Path:
    """Mask what the bright stars of ``gaia_cat`` trail along the chips' columns of
    the tile's Subaru coadd in ``band``, z or g, align it to its bright resolved
    galaxies, measure the light its PSF lacks on its stars, and write it to
    ``prepared_dir``. Visits with a file in the folder ``visit_psfs`` take their PSF
    from there (:class:`~shapepipe.utilities.hsc.HscCoaddPsf`).

    Returns ``hsc_<band>.pkl``, which :meth:`HscCoadd.load_prepared` opens. A tile
    without a coadd, or with one that can't be aligned, has the reason there.
    """
    from shapepipe.modules.detection_package.native_detection import load_gaia_stars
    from shapepipe.utilities.hsc import (
        TRAIL_GMAX, HscCoadd, TooFewMatches, galaxy_astrometric_offset, missing_light,
    )

    pkl = Path(prepared_dir) / f"hsc_{band}.pkl"
    paths = [Path(hsc_dir) / name for name in tile.band_filenames(tile_id, band)]
    path = next(filter(Path.exists, paths), None)
    # Bright, unflagged and resolved: FLUX_RADIUS above 1.3 times the stellar
    # locus, the peak of bright objects' FLUX_RADIUS.
    bright = (cat["FLAGS"] == 0) & (cat["SNR_WIN"] > 50)
    radius = cat["FLUX_RADIUS"]
    counts, edges = np.histogram(radius[bright], bins=np.arange(0.5, 6.0, 0.05))
    locus = edges[np.argmax(counts)] + 0.025
    ref = bright & (radius > 1.3 * locus)
    star = bright & (cat["SNR_WIN"] > 500) & (np.abs(radius / locus - 1) < 0.1)
    try:
        if path is None:
            raise TooFewMatches(f"no Subaru {band} coadd in {hsc_dir}.")
        coadd = HscCoadd(path, visit_psfs=visit_psfs) if visit_psfs else HscCoadd(path)
        if gaia_cat and len(ref):
            ra_star, dec_star, g_mag = load_gaia_stars(
                str(gaia_cat), cat["XWIN_WORLD"], cat["YWIN_WORLD"]
            )
            bright_star = g_mag < TRAIL_GMAX
            coadd.mask_star_trails(ra_star[bright_star], dec_star[bright_star])
        coadd.mask_misplaced_chips(band=band)
        ra_ref, dec_ref = cat["XWIN_WORLD"][ref], cat["YWIN_WORLD"][ref]
        shift = 0.0, 0.0
        if headers_path is not None and len(ra_ref):
            from shapepipe.utilities.wcs_refine import wcs_repair_shift

            da_mas, dd_mas = wcs_repair_shift(ra_ref, dec_ref, headers_path)
            shift = np.median(da_mas) / 1e3, np.median(dd_mas) / 1e3
            ra_ref = (ra_ref - da_mas / (3.6e6 * np.cos(np.deg2rad(dec_ref)))) % 360.0
            dec_ref = dec_ref - dd_mas / 3.6e6
        offset = galaxy_astrometric_offset(coadd, ra_ref, dec_ref)
        coadd.r_offset = offset.dra_arcsec - shift[0], offset.ddec_arcsec - shift[1]
        coadd.missing_light = missing_light(
            coadd, cat["XWIN_WORLD"][star], cat["YWIN_WORLD"][star],
            cat["XWIN_WORLD"], cat["YWIN_WORLD"],
        )
    except TooFewMatches as err:
        pkl.write_bytes(pickle.dumps(str(err)))
    else:
        coadd.save_prepared(pkl, offset)
    return pkl


def save_r_psf(path: str | Path, r_psf: dict[str, Any]) -> Path:
    """Write a tile's exposure-summed r coadd PSF bundle to an ``.npz`` file."""
    out = Path(path)
    np.savez(
        out,
        psf=np.asarray(r_psf["psf"], dtype=np.float32),
        index=np.asarray(r_psf["index"], dtype=np.int32),
        wing_scale=np.asarray(r_psf["wing_scale"], dtype=np.float32),
    )
    return out


def load_r_psf(path: str | Path) -> dict[str, np.ndarray]:
    """Load a tile's exposure-summed r coadd PSF bundle written by :func:`save_r_psf`."""
    with np.load(path, allow_pickle=False) as data:
        return {
            "psf": np.asarray(data["psf"], dtype=np.float32),
            "index": np.asarray(data["index"], dtype=np.int32),
            "wing_scale": np.asarray(data["wing_scale"], dtype=np.float32),
        }


def save_bands(prepared_dir, header, bands, cells):
    """Write the calibrated bands that the photometry of each metacalibrated
    image reads (:mod:`shapepipe.modules.aperture_photometry_package`).

    ``bands`` maps a band to its image, inverse variance, PSF stamps and wing
    correction, ``cells`` to the map of the stamps (:func:`.tile.cell_index`).
    The planes go to ``<band>_image.npy`` and ``<band>_ivar.npy`` [counts,
    counts^-2], the rest to ``bands.pkl``.
    """
    psf, wings = {}, {}
    for band, (image, ivar, psf[band], wings[band]) in bands.items():
        np.save(Path(prepared_dir) / f"{band}_image.npy", image)
        np.save(Path(prepared_dir) / f"{band}_ivar.npy", ivar)
    Path(prepared_dir, "bands.pkl").write_bytes(
        pickle.dumps({
            "header": header, "psf": psf, "wings": wings,
            "cells": {band: cells[band] for band in psf},
        })
    )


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
    backend : {'auto', 'gpu', 'cpu', 'jax'}, optional
        Fitting backend, default ``'auto'``.
    sky : bool, optional
        Jointly fit a constant stamp sky in every band, default ``False``.
    sky_refit_sigma : float or None, optional
        Optional ``|SKYSIG_b|`` threshold triggering a ``sky=True`` refit.
    n_workers : int, optional
        Single-threaded CPU workers when running on JAX CPU, default ``1``.
    max_targets : int, optional
        Optional cap on fitted targets (random subsample for smoke tests).
    cat : dict, optional
        The detection catalogue, read from ``det_cat_path`` unless given.
    preloaded : dict, optional
        ``(image, inverse variance, header)`` of bands already in memory.
    prepared_dir : path-like, optional
        Where :func:`prepare_hsc` wrote Subaru's bands, each of whose planes are
        that band's when it is the coadd that ``band_dirs`` holds, and where
        :func:`save_bands` writes every band but r.
    unfitted_map : path-like, optional
        Healsparse map of sky that no catalogue uses: objects inside it get no
        fit of their own, and stay neighbors in the fits of others.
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
        sky: bool = False,
        sky_refit_sigma: float | None = None,
        n_workers: int = 1,
        max_targets: int = 0,
        frostz_bundle_path: str | Path | None = None,
        frostz_output_path: str | Path | None = None,
        frostz_backend: str | None = None,
        frostz_flux_mode: str = "shape_weighted",
        frostz_min_bands: int = 2,
        sp_run: str | Path | None = None,
        cat: dict[str, np.ndarray] | None = None,
        preloaded: dict[str, tuple[np.ndarray, np.ndarray | None, fits.Header]] | None = None,
        prepared_dir: str | Path | None = None,
        unfitted_map: str | Path | None = None,
        r_psf: dict[str, Any] | None = None,
        r_psf_path: str | Path | None = None,
        gaia_cat: str | Path | None = None,
        gaia_zp_cat: str | Path | None = None,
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
        self.cat = cat
        self.preloaded = dict(preloaded) if preloaded else {}
        self.prepared_dir = Path(prepared_dir) if prepared_dir else None
        self.unfitted_map = unfitted_map
        self.r_psf = r_psf
        self.r_psf_path = None if not r_psf_path else Path(r_psf_path)
        self.gaia_cat = None if not gaia_cat else str(gaia_cat)
        self.gaia_zp_cat = None if not gaia_zp_cat else str(gaia_zp_cat)
        self.dust_map_path = (
            None if not dust_map_path else Path(dust_map_path)
        )
        self.dust_scale = float(dust_scale)
        self.backend = backend
        self.sky = bool(sky)
        self.sky_refit_sigma = sky_refit_sigma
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
        cat = (
            self.cat
            if self.cat is not None
            else load_detection_catalogue(self.det_cat_path, self.tile_id)
        )
        ra = cat["XWIN_WORLD"]
        dec = cat["YWIN_WORLD"]
        n_cat = len(ra)

        # Every non-preloaded band is located before any is read (a missing one
        # raises), and one contiguous (B, H, W) stack allocated after the first.
        files = {
            b: tile.find_band_files(
                self.tile_id, b, self.band_dirs, sp_run=self.sp_run,
                weightless=self.weightless_bands,
            )[0]
            for b in self.bands if b not in self.preloaded
        }
        coadds = {}
        if self.prepared_dir:
            from shapepipe.utilities.hsc import HscCoadd, TooFewMatches

            for pkl in sorted(self.prepared_dir.glob("hsc_*.pkl")):
                band = pkl.stem.removeprefix("hsc_")
                try:
                    coadd = HscCoadd.load_prepared(pkl)
                except TooFewMatches:
                    continue
                if band in files and os.path.samefile(coadd.path, files[band]):
                    coadds[band] = coadd
                else:
                    self.w_log.warning(
                        "tractor: prepared %s not stamped with %s (%s)",
                        pkl,
                        tile.LONE_MASK_PLANE,
                        f"{band} not in photometry.bands"
                        if band not in self.bands
                        else f"{band} preloaded"
                        if band not in files
                        else f"file {files[band]} differs from {coadd.path}",
                    )
        bands_loaded: list[str] = list(self.bands)
        psfs: list[np.ndarray] = []
        band_info: dict[str, dict[str, Any]] = {}

        # Read band 0's header alone to establish the tile WCS grid, pixel scale,
        # and object-free sky mask so every band loads and calibrates in parallel.
        b0 = bands_loaded[0]
        if b0 in self.preloaded:
            raw_im0, _, hdr0 = self.preloaded[b0]
            height, width = raw_im0.shape
        elif b0 in coadds:
            hdr0 = coadds[b0].wcs_header.copy()
            height, width = coadds[b0].image.shape
        else:
            hdr0, (height, width) = tile.read_band_header(
                self.tile_id, b0, self.band_dirs, sp_run=self.sp_run,
                weightless=self.weightless_bands,
            )

        # Drop any secondary band whose WCS grid differs from band 0 (such as
        # a shifted archive coadd) with a loud warning rather than aborting the
        # tile.
        valid_bands = [b0]
        for bn in bands_loaded[1:]:
            if bn in self.preloaded:
                hdr_b = self.preloaded[bn][2]
            elif bn in coadds:
                hdr_b = coadds[bn].wcs_header
            else:
                hdr_b, _ = tile.read_band_header(
                    self.tile_id, bn, self.band_dirs, sp_run=self.sp_run,
                    weightless=self.weightless_bands,
                )
            if not tile.same_grid(hdr0, hdr_b):
                self.w_log.warning(
                    "tractor: tile %s band %s WCS grid differs from %s "
                    "(CRVAL=%s,%s vs %s,%s; NAXIS=%s,%s vs %s,%s); dropping %s",
                    tile.tile_name_dot(self.tile_id),
                    bn,
                    b0,
                    hdr_b.get("CRVAL1"),
                    hdr_b.get("CRVAL2"),
                    hdr0.get("CRVAL1"),
                    hdr0.get("CRVAL2"),
                    hdr_b.get("NAXIS1"),
                    hdr_b.get("NAXIS2"),
                    hdr0.get("NAXIS1"),
                    hdr0.get("NAXIS2"),
                    bn,
                )
                band_info[bn] = {"dropped": "wcs_mismatch"}
                if bn in coadds:
                    coadds.pop(bn)
                    if self.prepared_dir:
                        (self.prepared_dir / f"hsc_{bn}.pkl").write_bytes(
                            pickle.dumps(
                                f"band {bn} WCS grid differs from {b0}"
                            )
                        )
                continue
            valid_bands.append(bn)
        bands_loaded = valid_bands
        pix_scale = tile.pixel_scale_arcsec(hdr0)
        x_pix, y_pix = tile.pixel_xy(hdr0, ra, dec)
        clear = tile.clear_of_objects(
            (height, width), x_pix, y_pix, cat["MAG_AUTO"], cat["FLUX_RADIUS"]
        )
        star_sky = None
        if self.gaia_cat and len(ra):
            from shapepipe.modules.detection_package.native_detection import (
                load_gaia_stars,
            )

            sra, sdec, sg = load_gaia_stars(self.gaia_cat, ra, dec)
            keep_s = np.isfinite(sg) & (sg <= tile.STAR_SKY_GMAX)
            sx, sy = tile.pixel_xy(hdr0, sra[keep_s], sdec[keep_s])
            star_sky = (
                tile.clear_of_galaxies(
                    (height, width), x_pix, y_pix, cat["MAG_AUTO"], cat["FLUX_RADIUS"], sx, sy
                ),
                sx,
                sy,
                sg[keep_s],
            )

        r_psf = (
            self.r_psf
            if self.r_psf is not None
            else (load_r_psf(self.r_psf_path) if self.r_psf_path is not None else None)
        )

        # The PSF stamps of Subaru's coadds, and for each band where they hold.
        hsc_psf: dict[str, np.ndarray] = {}
        psf_cells = {b: tile.STAR_PSF_CELLS for b in self.bands}

        def psf_index(b):
            """Which of band ``b``'s PSFs each object has."""
            if band_info[b]["psf_source"] == "exposure_psf":
                return r_psf["index"]
            return tile.cell_index(x_pix, y_pix, (height, width), psf_cells[b])

        def _build_psf_for_band(b, img_c, iv_c, inf):
            if psf_override is not None and b in psf_override:
                psf_b = np.asarray(psf_override[b], dtype=np.float32)
                fw = np.array(
                    [tile.psf_fwhm_pix(p) * pix_scale for p in psf_b]
                )
                inf["psf_source"] = "override"
                inf["psf_wing_corr"] = 1.0
            elif b == "r" and r_psf is not None:
                psf_b = np.asarray(r_psf["psf"], dtype=np.float32)
                fw = np.array(
                    [tile.psf_fwhm_pix(p) * pix_scale for p in psf_b]
                )
                idx_r = np.asarray(r_psf["index"], dtype=np.int32)
                ws_r = np.asarray(r_psf["wing_scale"], dtype=np.float32)
                inf["psf_source"] = "exposure_psf"
                inf["psf_groups"] = int(len(psf_b))
                inf["psf_wing_corr"] = 1.0
                inf["psf_wing_factor_med"] = (
                    float(np.median(ws_r[idx_r])) if len(idx_r) else 1.0
                )
                if np.any(stars):
                    inf["psf_flux_scatter"] = tile.psf_star_scatter(
                        img_c, iv_c, x_pix[stars], y_pix[stars], psf_b, idx_r[stars]
                    )
            elif b in hsc_psf and np.any(stars):
                psf_b = hsc_psf[b]
                fw = np.array([tile.psf_fwhm_pix(p) * pix_scale for p in psf_b])
                inf["psf_source"] = "visits"
                inf["psf_groups"] = len(psf_b)
                inf["psf_flux_scatter"] = tile.psf_star_scatter(
                    img_c, iv_c, x_pix[stars], y_pix[stars], psf_b, psf_index(b)[stars]
                )
                inf["psf_wing_corr"] = tile.psf_wing_correction(
                    img_c, iv_c, x_pix[stars], y_pix[stars]
                )
            elif not np.any(stars):
                psf_b = np.zeros((tile.PSF_CELLS**2, NPSF, NPSF), np.float32)
                psf_cells[b] = tile.STAR_PSF_CELLS
                fw = np.array([np.nan])
                inf["psf_source"] = "none"
            else:
                try:
                    psf_b, x_used, _, scatter = tile.nearest_star_psfs(
                        img_c, iv_c, x_pix[stars], y_pix[stars]
                    )
                except tile.NoCleanStars:
                    inf["psf_source"] = "none"
                    inf["psf_fwhm_med"] = float("nan")
                    inf["coverage"] = float((iv_c > 0.0).mean())
                    return None
                fw = np.array(
                    [tile.psf_fwhm_pix(p) * pix_scale for p in psf_b]
                )
                inf["psf_source"] = "empirical_stack"
                inf["psf_stars"] = len(x_used)
                inf["psf_flux_scatter"] = scatter
                inf["psf_wing_corr"] = tile.psf_wing_correction(
                    img_c, iv_c, x_pix[stars], y_pix[stars]
                )
            inf["psf_fwhm_med"] = float(np.median(fw))
            inf["coverage"] = float((iv_c > 0.0).mean())
            return psf_b

        n_avail = len(bands_loaded)
        img_stack = np.empty((n_avail, height, width), dtype=np.float32)
        ivar_stack = np.empty((n_avail, height, width), dtype=np.float32)
        # A star whose core the r coadd has lost is known by its wings alone. Where
        # more than MAX_FRACMASKED of its light is masked, some G < 16 in r, that
        # band has no flux.
        point = np.zeros(n_cat, dtype=bool)

        def _load_into_slot(slot: int):
            bn = bands_loaded[slot]
            if bn in self.preloaded:
                raw_im, raw_iv, hdr_b = self.preloaded[bn]
                img_b, iv_b, good_b = tile.prepare_band_arrays(raw_im, raw_iv)
            elif bn in coadds:
                coadd = coadds[bn]
                hdr_b = coadd.wcs_header.copy()
                img_b, iv_b, good_b = tile.hsc_phot_from_raw(
                    coadd.image, coadd.mask, coadd.variance, coadd.mask_bits
                )
            else:
                img_b, iv_b, hdr_b, good_b = tile.load_band_image(
                    self.tile_id, bn, self.band_dirs, sp_run=self.sp_run,
                    weightless=self.weightless_bands,
                )
            if bn in tile.SATURATED:
                lost = tile.mask_saturated(img_b, iv_b, good_b, bn, x_pix, y_pix)
                if bn == "r":
                    point[:] = lost & cat.get("GAIA_STAR", False)
            ic, ivc, infb = tile.calibrate_band(
                img_b, iv_b, good_b, inplace=True, clear=clear
            )
            if star_sky is not None:
                clear_gal, sx, sy, sg = star_sky
                ic = tile.subtract_star_radial_sky(
                    ic, good_b, clear_gal, sx, sy, sg, inplace=True,
                    pix_scale=pix_scale,
                )
            if bn in coadds:
                # The shape fit cuts its stamps from the same clean image.
                coadds[bn].write_prepared_image(ic, good_b)
                if coadds[bn].has_psf and bn not in (psf_override or {}):
                    hsc_psf[bn], psf_cells[bn] = coadds[bn].psf_map(NPSF)
            ic[~good_b] = 0.0
            del good_b
            img_stack[slot] = ic
            ivar_stack[slot] = ivc
            del ic, ivc
            return bn, infb

        n_io_workers = min(n_avail, max(1, threads.claimed()))
        if n_avail > 1 and n_io_workers > 1:
            with ThreadPoolExecutor(max_workers=n_io_workers) as pool:
                for bn, infb in pool.map(_load_into_slot, range(n_avail)):
                    band_info[bn] = infb
        else:
            for slot in range(n_avail):
                bn, infb = _load_into_slot(slot)
                band_info[bn] = infb

        del star_sky
        prepared_bands = tuple(coadds)
        del coadds
        lone_masks = tile.lone_light_masks(
            dict(zip(bands_loaded, zip(img_stack, ivar_stack))),
            n_workers=n_io_workers,
        )

        def _finish_slot(slot: int):
            """The colours' own sky; the shape fit keeps the image written above."""
            bn = bands_loaded[slot]
            if bn in lone_masks:
                tile.apply_lone_light_mask(
                    lone_masks[bn], ivar_stack[slot], img=img_stack[slot]
                )
            tile.subtract_local_sky(img_stack[slot], ivar_stack[slot], clear)

        with ThreadPoolExecutor(max_workers=n_io_workers) as pool:
            list(pool.map(_finish_slot, range(n_avail)))
        del clear
        if prepared_bands:
            from shapepipe.utilities.hsc import HscCoadd

            for band in prepared_bands:
                pkl = self.prepared_dir / f"hsc_{band}.pkl"
                if band in lone_masks:
                    HscCoadd.add_prepared_mask_plane(
                        pkl,
                        tile.LONE_MASK_PLANE,
                        lone_masks[band],
                        cell=tile.LONE_CELL,
                    )
                else:
                    self.w_log.warning(
                        "tractor: prepared %s not stamped with %s (r band absent)",
                        pkl,
                        tile.LONE_MASK_PLANE,
                    )

        stars, fr_star = tile.select_stars(
            cat["MAG_AUTO"],
            cat["FLUX_RADIUS"],
            cat["FLAGS"],
            x_pix,
            y_pix,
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
            psfs = [_psf_slot(slot) for slot in range(n_avail)]

        keep = [slot for slot, p in enumerate(psfs) if p is not None]
        if len(keep) < len(bands_loaded):
            dropped = [
                bands_loaded[s]
                for s in range(len(bands_loaded))
                if psfs[s] is None
            ]
            self.w_log.warning(
                "tractor: tile %s has no clean PSF stars in %s; dropping %s",
                tile.tile_name_dot(self.tile_id),
                ",".join(dropped),
                "them" if len(dropped) > 1 else "it",
            )
            if keep:
                bands_loaded = [bands_loaded[s] for s in keep]
                img_stack = img_stack[keep]
                ivar_stack = ivar_stack[keep]
                psfs = [psfs[s] for s in keep]
            else:
                psfs = [
                    np.zeros((tile.PSF_CELLS**2, NPSF, NPSF), np.float32)
                    for _ in bands_loaded
                ]

        if self.prepared_dir:
            save_bands(self.prepared_dir, hdr0, {
                b: (image, ivar, psf, band_info[b]["psf_wing_corr"])
                for b, image, ivar, psf
                in zip(bands_loaded, img_stack, ivar_stack, psfs)
                if b != "r" and band_info[b]["psf_source"] != "none"
            }, psf_cells)
        psf_stack = np.concatenate(psfs)
        starts = np.cumsum([0, *(len(p) for p in psfs[:-1])])
        cells = np.stack([
            start + psf_index(bn) for start, bn in zip(starts, bands_loaded)
        ], axis=1).astype(np.int32)
        r_wing_scale = (
            r_psf["wing_scale"][r_psf["index"]]
            if "r" in bands_loaded and band_info["r"]["psf_source"] == "exposure_psf"
            else None
        )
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
        if self.unfitted_map:
            inside &= flag_positions([str(self.unfitted_map)], ra, dec, w_log=self.w_log) == 0
        no_psf = psf_override is None and (
            not keep
            or any(band_info[b].get("psf_source") == "none" for b in bands_loaded)
        )
        if no_psf:
            # No star gives the tile a PSF: its objects stay unfitted.
            inside[:] = False
        targets = np.flatnonzero(inside)
        if self.max_targets > 0 and len(targets) > self.max_targets:
            rng = np.random.default_rng(0)
            targets = np.sort(
                rng.choice(targets, size=self.max_targets, replace=False)
            )

        noise_corr = np.array(
            [float(band_info[b]["noise_corr"]) for b in bands_loaded],
            dtype=np.float32,
        )

        t_fit = time.perf_counter()
        raw_fit, eng_name = fit_tile_arrays(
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
            sky=self.sky,
            sky_refit_sigma=self.sky_refit_sigma,
            n_workers=self.n_workers,
            flags=cat["FLAGS"],
            point=point,
            pix_scale=pix_scale,
        )
        fit_sec = time.perf_counter() - t_fit

        if r_wing_scale is not None and "r" in bands_loaded:
            ri = bands_loaded.index("r")
            for key in (
                "flux",
                "ferr",
                "ferr_tot",
                "ferr_iso",
                "psf_flux",
                "psf_ferr",
                "gaap",
                "gaap_err",
                "sw",
                "sw_err",
            ):
                raw_fit[key][:, ri] *= r_wing_scale

        zpcorr = {
            b: float(band_info[b].get("psf_wing_corr", 1.0))
            if b in band_info
            else 1.0
            for b in BANDS
        }
        bands_measured = [] if no_psf else bands_loaded
        gaia_zp_info: dict[str, dict[str, float | int]] = {}
        if bands_measured and self.gaia_zp_cat and "sw" in raw_fit:
            star_sel = (
                np.asarray(cat.get("STAR_FLAG", np.zeros(n_cat, dtype=bool)), dtype=bool)
                & ((cat["FLAGS"] & 4) == 0)
                & ((raw_fit["flags"] & (1 | 8)) == 0)
            )
            if "MASK_NATIVE" in cat:
                star_sel = star_sel & ((cat["MASK_NATIVE"] & (1 | 2 | 8)) == 0)
            fl_by_b, er_by_b, ok_by_b = {}, {}, {}
            for bi, bn in enumerate(bands_measured):
                fac = calibration.counts_to_ujy_factor(bn, ext_dict[bn], zpcorr=zpcorr[bn])
                fl_by_b[bn] = raw_fit["sw"][:, bi] * fac
                er_by_b[bn] = raw_fit["sw_err"][:, bi] * fac
                ok_by_b[bn] = (
                    (raw_fit["fracmasked"][:, bi] < 0.2)
                    & (raw_fit["fracflux"][:, bi] < 0.2)
                )
            ebv_arr = np.asarray(ext_dict["r"], dtype=np.float64) / EXT_COEFF["r"]
            gaia_fac, gaia_zp_info = gaia_zp.calibrate_gaia_zeropoints(
                ra, dec, fl_by_b, er_by_b, ok_by_b, star_sel, ebv_arr,
                gaia_cat=self.gaia_zp_cat,
            )
            for bn, fac in gaia_fac.items():
                zpcorr[bn] *= fac
            if gaia_zp_info:
                shifts_s = " ".join(
                    f"{bn}={gaia_zp_info[bn]['d_mag']:+.4f}({gaia_zp_info[bn]['n_stars']})"
                    for bn in BANDS if bn in gaia_zp_info and bn != "r"
                )
                self.w_log.info("Gaia DR4 tile zero points [mag]: %s", shifts_s)

        # The fit's errors are those of the pixels' noise. Add what the PSF
        # leaves in the tile's stars; the apertures behind the colours feel it
        # less the larger the galaxy, by the PSF's width over the image's.
        # Without PSF stars there is no fit, and an override has no scatter.
        scatter, fwhm = np.array([
            (band_info[b].get("psf_flux_scatter", 0.0), band_info[b]["psf_fwhm_med"])
            for b in bands_loaded
        ]).T
        sigma = raw_fit["re_arcsec"][:, None] / 1.1774
        in_aperture = scatter / np.hypot(1.0, sigma / (fwhm / 2.3548))
        for err, flux, share in (
            ("ferr_tot", "flux", scatter),
            ("sw_err", "sw", in_aperture),
            ("gaap_err", "gaap", in_aperture),
        ):
            raw_fit[err] = np.hypot(raw_fit[err], share * raw_fit[flux])

        if zpcorr_override:
            zpcorr.update({k: float(v) for k, v in zpcorr_override.items()})
        columns = calibration.build_photometry_columns(
            object_id=cat["OBJECT_ID"],
            bands_present=bands_measured,
            raw_fit=raw_fit,
            extinction=ext_dict,
            zpcorr=zpcorr,
        )

        metadata: dict[str, Any] = {
            "tile": tile.tile_name_dot(self.tile_id),
            "pix_scale_arcsec": float(pix_scale),
            "bands_present": bands_measured,
            "band_zp": {b: BAND_ZP[b] for b in BANDS},
            "dust_source": dust_source,
            "backend": eng_name,
            "n_cat": int(n_cat),
            "n_fit": int(len(targets)),
            "n_psf_stars_sel": 0 if no_psf else int(np.sum(stars)),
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
            "gaia_zp": gaia_zp_info,
        }
        for b in BANDS:
            metadata[f"ZPCORR_{b}"] = float(zpcorr[b])

        from shapepipe.modules.make_cat_package.make_cat import code_provenance

        prov = code_provenance()
        metadata.update(prov)
        calibration.write_tractor_parquet(
            self.output_path, columns, metadata=metadata
        )

        # Optional Stage 3 -> Stage 4 in-memory fusion (zero Parquet round-trip
        # and zero second JAX/CUDA cold-start).
        if self.frostz_bundle_path is not None:
            from shapepipe.modules.frostz_package import load_bundle
            from tael.colour_term import (
                galaxy_ur_spectral_moments,
            )

            t_fz = time.perf_counter()
            if self.frostz_output_path is not None:
                fz_out = self.frostz_output_path
            else:
                tdash = tile.tile_name_dash(self.tile_id)
                fz_out = self.output_path.parent / f"frostz_sed-{tdash}.parquet"
            fz_be = self.frostz_backend
            if not fz_be:
                fz_be = "gpu" if eng_name == "jax_gpu" else "cpu"
            mr_raw = np.asarray(cat["MAG_AUTO"], dtype=np.float64)
            ok_mr = np.isfinite(mr_raw) & (mr_raw > 0.0) & (mr_raw < 50.0)
            mag_r_dered = np.where(
                ok_mr,
                mr_raw - np.asarray(ext_dict["r"], dtype=np.float64),
                mr_raw,
            )
            fz_res = load_bundle(self.frostz_bundle_path).fit_catalogue(
                columns,
                output_path=fz_out,
                n_workers=self.n_workers,
                backend=fz_be,
                flux_mode=self.frostz_flux_mode,
                min_bands=self.frostz_min_bands,
                mag_r_dered=mag_r_dered,
                metadata=prov or None,
                ur_moments_fn=galaxy_ur_spectral_moments,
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
