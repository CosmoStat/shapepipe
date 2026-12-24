"""HIGH-LEVEL MULTI-BAND TRACTOR PHOTOMETRY ORCHESTRATOR.

Coordinates tile loading, uniform empirical PSF construction across all bands,
streaming scene fitting on GPU or CPU,
optional high-``SKYSIG`` stray-light refitting, star zero-point calibration,
and contract-compliant Parquet output.

"""

from __future__ import annotations

import contextlib
import functools
import logging
import multiprocessing
import os
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path
from typing import Any, Iterable

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

from shapepipe.utilities import threads

from . import calibration, scenes, tile
from .constants import (
    BAND_ZP,
    BANDS,
    FLAG_BOUND_HIT,
    FLAG_NEIGHBOURS_DROPPED,
    FLAG_NOT_CONVERGED,
    FLAG_NOT_FITTED,
    MAX_FRACMASKED,
    NPSF,
    OBJECT_ID_OFFSET,
    PIX_SCALE,
)

LOGGER = logging.getLogger(__name__)

# Most scenes whose stamps are cut at once without worker processes.
MAX_PART = 4096

# The second look at what the fit leaves: how significant a further source has to
# be, and how many pixels from the source beside it.
FURTHER_SIGMA = 5.0
FURTHER_DISTANCE = 2.5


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


def _start_worker(psf):
    """Make this process a single-threaded JAX-CPU worker with the tile's PSFs."""
    global _worker_psf_k
    os.environ["JAX_PLATFORMS"] = "cpu"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMBA_NUM_THREADS"] = "1"
    from . import jax_backend

    threads.start_jax_on_cpu(1)
    _worker_psf_k = functools.cache(
        lambda stamp_s: jax_backend.precompute_psf_k(
            psf, jax_backend.fft_size(stamp_s)
        )
    )


def _fit_in_worker(arguments):
    """Fit some scenes of one bucket in a worker."""
    from . import jax_backend

    return jax_backend.fit_scenes(
        psf_k=_worker_psf_k(arguments["data"].shape[-1]), **arguments
    )


def _further_sources(further, flux, ferr):
    """Which of the peaks left beside each source to fit as sources themselves.

    ``further`` is what :func:`jax_backend.fit_scenes` returns, with positions on
    the tile, one row per source; ``flux`` and ``ferr`` are those sources' own.
    Returns the rows, and how many magnitudes fainter than its row's source each
    peak is, in the band where it stands out most. Of two peaks within 2 pixels,
    found from two sides, the more significant one counts.
    """
    n_bands = flux.shape[1]
    sigma, distance = further[:, 2], further[:, 3]
    rows = np.flatnonzero((sigma > FURTHER_SIGMA) & (distance >= FURTHER_DISTANCE))
    rows = rows[np.argsort(-sigma[rows])]
    if len(rows):
        twins = cKDTree(further[rows, :2]).query_pairs(2.0, output_type="ndarray")
        rows = np.delete(rows, np.unique(twins.max(axis=1, initial=0)))
    peak, error = further[rows, 4:4 + n_bands], further[rows, 4 + n_bands:]
    band = np.argmax(peak / error, axis=1)[:, None]
    ratio = np.take_along_axis(peak, band, 1) / np.maximum(
        np.take_along_axis(flux[rows], band, 1),
        np.take_along_axis(ferr[rows], band, 1),
    )
    return rows, -2.5 * np.log10(np.clip(ratio[:, 0], 1e-4, 1.0))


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
    look_again: bool = False,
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
    look_again : bool, optional
        Look for further sources in what the fits leave, and fit again, with
        them, every source that has one on its stamp, default ``False``.

    Returns
    -------
    tuple
        ``(raw_fit_dict, backend_label)``. The arrays have a row per catalogue
        object, then one per further source; ``beside`` gives the row that each
        of those was found beside, -1 for the catalogue's.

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
        "x": np.full(n_cat, np.nan),
        "y": np.full(n_cat, np.nan),
        "dchi2_psf": np.full(n_cat, np.nan, dtype=np.float32),
        "further": np.full((n_cat, 4 + 2 * n_bands), np.nan, dtype=np.float32),
        "beside": np.full(n_cat, -1, dtype=np.int64),
        "flags": np.full(n_cat, FLAG_NOT_FITTED, dtype=np.int32),
        "stamp_s": np.zeros(n_cat, dtype=np.int32),
        "k_cap": np.zeros(n_cat, dtype=np.int32),
        "n_steps": np.zeros(n_cat, dtype=np.int32),
    }

    eng, eng_name, jax_dev = _select_backend(
        backend, cpu_threads=1 if n_workers > 1 else None
    )
    use_mp = (
        n_workers > 1
        and eng_name == "jax_cpu"
    )
    if use_mp:
        eng_name = f"jax_cpu_mp{n_workers}"

    @functools.cache
    def psf_k(stamp_s):
        with eng.jax.default_device(jax_dev):
            return eng.precompute_psf_k(psf, eng.fft_size(stamp_s))

    def _arguments(b, part, sky):
        bucket = buckets[b]
        idx = bucket.idx[part]
        data, iv = scenes.extract_chunk_stamps(
            img, ivar, bucket.corner[part], bucket.S
        )
        sig_w = np.minimum(
            np.sqrt((fr_clean[idx] / 1.1774) ** 2 + (0.7 / PIX_SCALE) ** 2),
            bucket.S / 6.0,
        )
        return dict(
            data=data,
            ivar=iv,
            psf_index=cells[idx],
            x0=bucket.x0[part],
            y0=bucket.y0[part],
            theta0=theta0[b][part],
            point=np.zeros_like(bucket.active[part]),
            active=bucket.active[part],
            free=bucket.free[part],
            start=fitted[b][part],
            n_iter=eng.MAX_STEPS if n_iter is None else n_iter,
            chunk=eng.chunk_for(
                bucket.S, bucket.K, n_bands, budget=budget,
                platform=jax_dev.platform,
            ),
            sky=sky,
            sig_w=sig_w.astype(np.float32),
            sig_floor=sw_sig_floor,
        )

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
                size = MAX_PART
            parts += [(b, loc[i : i + size]) for i in range(0, len(loc), size)]
        # The slowest scenes first, so that no worker is left with them.
        parts.sort(key=lambda p: -(buckets[p[0]].S ** 2) * buckets[p[0]].K)

        def _fit_part(p):
            arguments = _arguments(*p, sky)
            if use_mp:
                return pool.submit(_fit_in_worker, arguments).result()
            return eng.fit_scenes(
                psf_k=psf_k(buckets[p[0]].S), device=jax_dev, **arguments
            )

        # A thread for each part in flight: no more stamps are cut than that.
        results = feeders.map(_fit_part, parts) if use_mp else map(_fit_part, parts)
        for (b, part), res in zip(parts, results):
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
        out["re_arcsec"][idx] = np.exp(th_t[:, 2]) * PIX_SCALE
        out["sersic_n"][idx] = th_t[:, 3]
        out["g1"][idx] = th_t[:, 4]
        out["g2"][idx] = th_t[:, 5]
        out["x"][idx] = x[idx] + th_t[:, 0]
        out["y"][idx] = y[idx] + th_t[:, 1]
        out["further"][idx] = res["further"]
        out["further"][idx, 0] += np.round(x[idx]) - bucket.S // 2
        out["further"][idx, 1] += np.round(y[idx]) - bucket.S // 2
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
        # such an object keeps the fluxes measured without a sky, in every
        # band so that its colours stay on one footing.
        oversubtracted = np.any(
            (res["fracmasked"] <= MAX_FRACMASKED)
            & (res["gaap"] < -3.0 * res["gaap_err"]),
            axis=1,
        )
        res["gaap"] = np.where(
            oversubtracted[:, None], out["gaap"][idx], res["gaap"]
        )
        _store(idx, res, bucket, dropped_sub)

    pool = feeders = None
    with contextlib.ExitStack() as stack:
        if use_mp:
            pool = stack.enter_context(ProcessPoolExecutor(
                n_workers,
                mp_context=multiprocessing.get_context("spawn"),
                initializer=_start_worker,
                initargs=(psf,),
            ))
            feeders = stack.enter_context(ThreadPoolExecutor(n_workers + 1))
        for second in (False, True) if look_again else (False,):
            if second:
                rows, fainter = _further_sources(
                    out["further"], out["flux"], out["ferr"]
                )
                if not len(rows):
                    break
                place = out["further"][rows, :2]
                near, _ = cKDTree(place).query(np.c_[x, y][tgt], p=np.inf)
                tgt = np.r_[
                    tgt[near < out["stamp_s"][tgt] / 2],
                    len(x) + np.arange(len(rows)),
                ]
                x, y = np.r_[x, place[:, 0]], np.r_[y, place[:, 1]]
                cells = np.r_[cells, cells[rows]]
                rm_clean = np.r_[rm_clean, rm_clean[rows] + fainter]
                fr_clean = np.r_[fr_clean, np.full(len(rows), 1.1 * fr_star)]
                re0 = np.sqrt(np.maximum(fr_clean**2 - fr_star**2, 0.4**2))
                s_sizes = scenes.stamp_size(rm_clean, fr_clean)
                if blend_id is not None:
                    blend_id = np.r_[blend_id, blend_id[rows]]
                for key, column in out.items():
                    out[key] = np.concatenate([column, column[rows]])
                out["beside"][-len(rows):] = rows
            buckets = scenes.plan_scenes(
                x, y, rm_clean, s_sizes, targets=tgt, blend_id=blend_id,
                re_pix=fr_clean,
            )
            theta0 = [scenes.start_params(bucket.nbr, re0) for bucket in buckets]
            fitted = [theta.copy() for theta in theta0]
            _fit([np.arange(len(bucket.idx)) for bucket in buckets], sky, _store)
            # Again, with a sky, the sources whose sky is not zero.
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

    out["sw_sig_floor_arcsec"] = np.float32(sw_sig_floor * PIX_SCALE)
    return out, eng_name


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
    look_again : bool, optional
        Look for further sources in what the fits leave (:func:`fit_tile_arrays`).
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
        sky: bool = False,
        sky_refit_sigma: float | None = None,
        n_workers: int = 1,
        look_again: bool = False,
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
        self.sky = bool(sky)
        self.sky_refit_sigma = sky_refit_sigma
        self.n_workers = int(n_workers)
        self.look_again = bool(look_again)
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
        grid: dict[str, np.ndarray] = {}

        def _load_and_prep(band_name: str):
            loaded = tile.load_band_image(
                self.tile_id, band_name, self.band_dirs, sp_run=self.sp_run,
                weightless=self.weightless_bands,
            )
            img_b, iv_b, hdr_b, good_b = loaded
            if not grid:  # the first band sets the grid of all
                x, y = tile.pixel_xy(hdr_b, ra, dec)
                grid.update(x=x, y=y, clear=tile.clear_of_objects(
                    img_b.shape, x, y, cat["MAG_AUTO"], cat["FLUX_RADIUS"]
                ))
            img_c, iv_c, inf = tile.calibrate_band(
                img_b, iv_b, good_b, inplace=True, clear=grid["clear"]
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
                psf_b = np.zeros((tile.PSF_CELLS**2, NPSF, NPSF), np.float32)
                fw = np.array([np.nan])
                inf["psf_source"] = "none"
            else:
                psf_b, x_used, _, scatter = tile.nearest_star_psfs(
                    img_c, iv_c, x_pix[stars], y_pix[stars]
                )
                fw = np.array(
                    [tile.psf_fwhm_pix(p) * PIX_SCALE for p in psf_b]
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

        n_io_workers = min(4, n_avail, threads.claimed())
        if n_avail > 1 and n_io_workers > 1:
            with ThreadPoolExecutor(
                max_workers=min(n_io_workers, n_avail - 1)
            ) as pool:
                for bn, infb in pool.map(_load_into_slot, range(1, n_avail)):
                    band_info[bn] = infb
        else:
            for slot in range(1, n_avail):
                bn, infb = _load_into_slot(slot)
                band_info[bn] = infb

        x_pix, y_pix = grid["x"], grid["y"]
        del grid["clear"]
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
            x_pix, y_pix, (height, width)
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
            look_again=self.look_again,
            blend_id=cat.get("BLEND_ID"),
            backend=self.backend,
            sky=self.sky,
            sky_refit_sigma=self.sky_refit_sigma,
            n_workers=self.n_workers,
        )
        fit_sec = time.perf_counter() - t_fit
        # The further sources take their light from the catalogue's objects.
        n_further = len(raw_fit["flags"]) - n_cat
        raw_fit = {
            k: v[:n_cat] if np.ndim(v) else v for k, v in raw_fit.items()
        }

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
            "n_further": int(n_further),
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
