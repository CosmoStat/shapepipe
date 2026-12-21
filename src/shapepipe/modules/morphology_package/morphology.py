"""TILE MORPHOLOGY.

Runs the morphology fits of :mod:`.fit` over one tile's detections and writes
one HDF5 row per detection.

"""

from __future__ import annotations

import json
import logging
import os
import time

import h5py
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from joblib.externals.loky import ProcessPoolExecutor

from shapepipe.modules.tractor_package import scenes, tile
from shapepipe.modules.tractor_package.constants import BAND_ZP, PIX_SCALE
from shapepipe.modules.tractor_package.tractor import load_detection_catalogue

from .constants import (
    FLAG_GROWTH_CURVE,
    FLAG_NEIGHBOURS_DROPPED,
    FLAG_NOT_CONVERGED,
    FLAG_NOT_FITTED,
    FLAG_SERSIC_BOUND,
    FLAG_SHAPE_BOUND,
    FLUX_FRACTIONS,
    MODELS,
    N_SHAPE,
    SCHEMA,
    SYS_FRAC,
)

LOGGER = logging.getLogger(__name__)

# r_e of an exponential disc in units of its scale length.
_RE_PER_SCALE = 1.67835
# Scenes per device call and per host step.
_HOST_CHUNKS = 4


def classify(chi2, chi2_null, npix, sys_frac=SYS_FRAC):
    """Choose the simplest model that describes each object.

    The step from one model to a more complex one must lower chi2 by the BIC
    penalty, ``ln(npix)`` per extra parameter, and by ``sys_frac`` of the
    point-source detection chi2, whichever is larger.

    Parameters
    ----------
    chi2 : numpy.ndarray
        chi2 of each model in :data:`MODELS` order, ``(N, 5)``
    chi2_null : numpy.ndarray
        chi2 without the target, ``(N,)``
    npix : numpy.ndarray
        Unmasked pixels, ``(N,)``
    sys_frac : float, optional
        Fractional chi2 floor

    Returns
    -------
    numpy.ndarray
        Index into :data:`MODELS`, ``(N,)``

    """
    chi2 = np.asarray(chi2, dtype=np.float64)
    log_n = np.log(np.maximum(npix, 2.0))
    floor = sys_frac * np.maximum(chi2_null - chi2[:, 0], 0.0)

    def better(new, old):
        """Whether each object's model ``new`` is worth replacing ``old``."""
        n_shape = np.asarray(N_SHAPE)
        extra = n_shape[new] - n_shape[old]
        rows = np.arange(len(chi2))
        return chi2[rows, old] - chi2[rows, new] > np.maximum(
            extra * log_n, floor
        )

    n_obj = len(chi2)
    psf, rex, ser = (np.full(n_obj, MODELS.index(m))
                     for m in ("PSF", "REX", "SER"))
    # EXP and DEV have the same number of parameters.
    fixed = np.where(chi2[:, 2] <= chi2[:, 3], 2, 3)
    extended = np.where(better(fixed, rex), fixed, rex)
    # An object can be a galaxy because of its shape alone, so PSF is tested
    # against every extended model.
    is_psf = ~(better(rex, psf) | better(fixed, psf) | better(ser, psf))
    best = np.where(better(ser, extended), ser, extended)
    return np.where(is_psf, psf, best)


def sky_position_angle(wcs, x, y, g1, g2):
    """Major-axis position angle, degrees East of North in [0, 180).

    Parameters
    ----------
    wcs : astropy.wcs.WCS
        Tile WCS
    x, y : numpy.ndarray
        0-indexed pixel positions
    g1, g2 : numpy.ndarray
        Ellipticity in the pixel frame

    Returns
    -------
    numpy.ndarray
        Position angle per object

    """
    phi = 0.5 * np.arctan2(g2, g1)
    ra0, dec0 = wcs.all_pix2world(x, y, 0)
    ra1, dec1 = wcs.all_pix2world(x + np.cos(phi), y + np.sin(phi), 0)
    dra = (ra1 - ra0 + 180.0) % 360.0 - 180.0
    east = dra * np.cos(np.deg2rad(dec0))
    # float32 rounding can turn a tiny negative angle into 180 exactly.
    pa = np.rad2deg(np.arctan2(east, dec1 - dec0)) % 180.0
    return np.where(pa.astype(np.float32) >= 180.0, 0.0, pa)


def half_light_radius(psf):
    """Half-light radius [pix] of a centred stamp from its growth curve."""
    c = (psf.shape[-1] - 1) / 2.0
    yy, xx = np.mgrid[0:psf.shape[-1], 0:psf.shape[-1]]
    r = np.hypot(xx - c, yy - c).ravel()
    order = np.argsort(r)
    curve = np.cumsum(psf.ravel()[order])
    return float(np.interp(0.5 * curve[-1], curve, r[order]))


def load_psf_grid(path):
    """Read a coadd-PSF lattice evaluated from the exposure PSF models.

    The file is the output of ``psfex_interp_package.detect_kernel``'s
    ``coadd_psf_grid`` saved with :func:`numpy.savez`: tile positions ``x``,
    ``y`` (0-indexed) and unit-sum ``psf (n, size, size)`` on the tile's pixel
    grid, NaN where no exposure covers the point.

    Parameters
    ----------
    path : path-like
        ``.npz`` file

    Returns
    -------
    tuple of numpy.ndarray
        ``(x, y, psf)`` of the covered lattice points

    """
    with np.load(path) as grid:
        psf = np.asarray(grid["psf"], dtype=np.float32)
        ok = np.isfinite(psf).all(axis=(1, 2))
        if not ok.any():
            raise ValueError(f"No usable PSF in {path}")
        return np.asarray(grid["x"])[ok], np.asarray(grid["y"])[ok], psf[ok]


def _fit_chunk(task):
    """Fit one batch of same-size scenes: neighbours' shapes, then models."""
    from shapepipe.modules.tractor_package import jax_backend

    from . import fit

    data, ivar, psf, psf_index, x0, y0, theta0, active, flux_auto, n_iter = (
        task
    )
    stamp_s = data.shape[-1]
    psf_k = jax_backend.precompute_psf_k(psf, jax_backend.fft_size(stamp_s))
    if active.shape[1] > 1:
        theta = jax_backend.fit_scenes(
            data[:, None], ivar[:, None], psf_k[:, None], psf_index, x0, y0,
            theta0, np.zeros_like(active), active,
        )["theta"]
    else:
        theta = theta0
    fwhm = 2.0 * np.array([half_light_radius(p) for p in psf])
    return fit.fit_targets(
        data, ivar, psf_k, psf_index, _RE_PER_SCALE * fwhm / 16.0, x0, y0,
        theta, active, flux_auto, FLUX_FRACTIONS, n_iter=n_iter,
    )


def _init_worker():
    """One XLA thread per worker process."""
    os.environ["JAX_PLATFORMS"] = "cpu"
    os.environ["XLA_FLAGS"] = (
        "--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
    )


def fit_arrays(img, ivar, psf, psf_index, x, y, mag_auto, flux_radius,
               fr_star, blend_id=None, n_iter=15, n_workers=1):
    """Measure morphology of every detection on a calibrated tile image.

    Parameters
    ----------
    img, ivar : numpy.ndarray
        Background-subtracted image and inverse variance ``(H, W)``
    psf : numpy.ndarray
        PSF stamps ``(C, P, P)``
    psf_index : numpy.ndarray
        Row of ``psf`` for each object
    x, y : numpy.ndarray
        0-indexed positions
    mag_auto, flux_radius : numpy.ndarray
        Detection magnitude and half-light radius [pix]
    fr_star : float
        Stellar ``FLUX_RADIUS`` [pix]
    blend_id : numpy.ndarray, optional
        Detection blend groups
    n_iter : int, optional
        Iterations per model
    n_workers : int, optional
        CPU worker processes; 1 fits in this process, on a GPU if JAX has one

    Returns
    -------
    dict of str to numpy.ndarray
        Raw fit results, one row per object, plus ``fitted`` and ``dropped``

    """
    n_obj = len(x)
    mag = np.where(np.isfinite(mag_auto), mag_auto, 26.0)
    radius = np.clip(np.nan_to_num(flux_radius, nan=2.0), 0.5, 40.0)
    re0 = np.sqrt(np.maximum(radius**2 - fr_star**2, 0.4**2))
    flux_auto = 10.0 ** (0.4 * (BAND_ZP["r"] - mag))
    height, width = img.shape
    targets = np.flatnonzero(
        np.isfinite(mag_auto)
        & (x > 5.0) & (x < width - 5.0) & (y > 5.0) & (y < height - 5.0)
    )
    buckets = scenes.plan_scenes(
        x, y, mag, scenes.stamp_size(mag, radius), targets=targets,
        blend_id=blend_id, re_pix=radius,
    )

    def tasks():
        from shapepipe.modules.tractor_package import jax_backend

        for b in buckets:
            size = _HOST_CHUNKS * jax_backend.chunk_for(b.S, max(b.K, 8), 1)
            if n_workers > 1:
                size = min(size, 256)
            for lo in range(0, len(b.idx), size):
                sl = slice(lo, lo + size)
                data, iv = scenes.extract_chunk_stamps(
                    img[None], ivar[None], b.corner[sl], b.S
                )
                idx = b.idx[sl]
                yield idx, b.dropped[sl], (
                    data[:, 0], iv[:, 0], psf, psf_index[idx], b.x0[sl],
                    b.y0[sl], scenes.start_params(b.nbr[sl], re0),
                    b.active[sl], flux_auto[idx], n_iter,
                )

    out = {"fitted": np.zeros(n_obj, dtype=bool),
           "dropped": np.zeros(n_obj, dtype=bool)}

    def store(idx, dropped, res):
        out["fitted"][idx] = True
        out["dropped"][idx] = dropped
        for key, val in res.items():
            if key not in out:
                out[key] = np.full((n_obj,) + val.shape[1:], np.nan)
            out[key][idx] = val

    if n_workers > 1:
        # ShapePipe calls this from a loky worker, where a plain "spawn" pool
        # cannot start: its children do not know the start method they inherit.
        with ProcessPoolExecutor(n_workers, initializer=_init_worker) as pool:
            jobs = [(i, d, pool.submit(_fit_chunk, t)) for i, d, t in tasks()]
            for idx, dropped, job in jobs:
                store(idx, dropped, job.result())
    else:
        for idx, dropped, task in tasks():
            store(idx, dropped, _fit_chunk(task))
    return out


def build_columns(raw, object_id, number, wcs, x, y, noise_corr):
    """Turn raw fits into the output columns of :data:`SCHEMA`.

    Parameters
    ----------
    raw : dict
        Output of :func:`fit_arrays`
    object_id, number : numpy.ndarray
        Detection identifiers
    wcs : astropy.wcs.WCS
        Tile WCS
    x, y : numpy.ndarray
        0-indexed positions
    noise_corr : float
        Pixel-noise correlation factor folded into the inverse variance by
        ``calibrate_band``; its square restores the per-pixel chi2

    Returns
    -------
    dict of str to numpy.ndarray
        Output columns

    """
    n_obj = len(object_id)
    cols = {
        name: np.full(n_obj, np.nan, dtype) if dtype.startswith("f")
        else np.zeros(n_obj, dtype)
        for name, dtype in SCHEMA.items()
    }
    cols["OBJECT_ID"][:] = object_id
    cols["NUMBER"][:] = number
    cols["MORPH_FLAGS"][:] = FLAG_NOT_FITTED
    if "chi2" not in raw:
        return cols
    ok = raw["fitted"] & np.isfinite(raw["chi2"]).all(axis=1) & (
        raw["flux"] > 0.0
    )
    r = {k: v[ok] for k, v in raw.items()}
    if not ok.any():
        return cols

    kind = classify(r["chi2"], r["chi2_null"], r["npix"])
    g = np.hypot(r["g1"], r["g2"])
    ba = (1.0 - g) / (1.0 + g)
    chi2 = r["chi2"]
    radii = r["radii"]
    values = {
        "MORPH_TYPE": np.array(MODELS, dtype="S3")[kind],
        "SERSIC_N": r["n"],
        "SERSIC_N_ERR": r["n_err"],
        "FRACDEV": r["fracdev"],
        "FRACDEV_ERR": r["fracdev_err"],
        # The fit's r_e is the circularised radius; the major-axis one is
        # Legacy Surveys' SHAPE_R.
        "MORPH_RE_ARCSEC": np.exp(r["logre"]) * PIX_SCALE / np.sqrt(ba),
        "MORPH_BA": ba,
        "MORPH_PA": sky_position_angle(wcs, x[ok], y[ok], r["g1"], r["g2"]),
        "MORPH_DELTA_CHI2_DEV_EXP": chi2[:, 3] - chi2[:, 2],
        "MORPH_DELTA_CHI2_PSF": chi2[:, 0] - chi2[:, 1:].min(axis=1),
        "MORPH_RCHISQ": r["rchisq"] * noise_corr**2,
        "MORPH_FLAGS": (
            FLAG_NEIGHBOURS_DROPPED * r["dropped"].astype(bool)
            + FLAG_SHAPE_BOUND * r["shape_bound"].astype(bool)
            + FLAG_SERSIC_BOUND * r["n_bound"].astype(bool)
            + FLAG_GROWTH_CURVE * ~np.isfinite(radii).all(axis=1)
            + FLAG_NOT_CONVERGED * (r["gain"] > 0.1)
        ),
        "CONC_82": radii[:, 2] / radii[:, 0],
        "CONC_95": radii[:, 3] / radii[:, 1],
        "MORPH_SPREAD_MODEL": r["spread"],
        "MORPH_SPREADERR_MODEL": r["spread_err"],
    }
    for i, frac in enumerate(FLUX_FRACTIONS):
        values[f"FLUX_RADIUS_{round(100 * frac)}"] = radii[:, i]
    for name, val in values.items():
        cols[name][ok] = val
    return cols


def write_catalogue(path, columns, metadata):
    """Write one HDF5 dataset per column, as ``make_cat`` does.

    The run metadata is a JSON string in the file's ``morphology`` attribute.
    """
    with h5py.File(path, "w", track_order=True) as cat:
        for name, values in columns.items():
            cat.create_dataset(name, data=values, compression="lzf")
        cat.attrs["morphology"] = json.dumps(metadata)


def read_catalogue(path):
    """Read :func:`write_catalogue` output as a dict of arrays."""
    with h5py.File(path, "r") as cat:
        return {name: cat[name][()] for name in SCHEMA}


def load_tile_image(image_path, weight_path):
    """Read the tile image and weight.

    Parameters
    ----------
    image_path, weight_path : path-like
        FITS files; the image data may sit in either of the first two HDUs

    Returns
    -------
    tuple
        Image, raw inverse variance, header and good-pixel mask

    """
    with fits.open(image_path, memmap=False) as hdul:
        hdu = hdul[0] if hdul[0].data is not None else hdul[1]
        header = hdu.header.copy()
        img = np.asarray(hdu.data, dtype=np.float32)
    ivar = tile.read_weight_map(weight_path)
    good = np.isfinite(img) & (img != 0.0)
    img = np.where(good, img, 0.0).astype(np.float32)
    ok = good & np.isfinite(ivar) & (ivar > 0.0)
    return img, np.where(ok, ivar, 0.0).astype(np.float32), header, good


def measure_tile(det_cat_path, image_path, weight_path, tile_id, output_path,
                 psf_grid_path=None, n_cell=5, min_psf_stars=12, n_iter=15,
                 n_workers=1, w_log=LOGGER):
    """Measure one tile and write its morphology catalogue.

    Parameters
    ----------
    det_cat_path : path-like
        Detection catalogue
    image_path, weight_path : path-like
        The r-band tile and weight the detections were made on
    tile_id : str
        Tile number, dotted or dashed
    output_path : path-like
        Output file
    psf_grid_path : path-like, optional
        Coadd PSF lattice from the exposure PSF models
        (:func:`load_psf_grid`); by default the PSF is stacked from the
        tile's own stars
    n_cell : int, optional
        PSF cells per tile side for the star stack
    min_psf_stars : int, optional
        Stars a cell needs for its own stack
    n_iter : int, optional
        Iterations per model
    n_workers : int, optional
        CPU worker processes, see :func:`fit_arrays`
    w_log : logging.Logger, optional
        Logger

    Returns
    -------
    dict
        Run metadata, also stored in the file

    """
    t0 = time.perf_counter()
    cat = load_detection_catalogue(det_cat_path, tile_id)
    raw_img, raw_ivar, header, good = load_tile_image(image_path, weight_path)
    x, y = tile.pixel_xy(header, cat["XWIN_WORLD"], cat["YWIN_WORLD"])
    img, ivar, info = tile.calibrate_band(raw_img, raw_ivar, good)
    stars, fr_star = tile.select_stars(
        cat["MAG_AUTO"], cat["FLUX_RADIUS"], cat["FLAGS"],
        star_flag=cat.get("STAR_FLAG"),
    )
    if psf_grid_path:
        gx, gy, psf = load_psf_grid(psf_grid_path)
        from scipy.spatial import cKDTree

        psf_index = cKDTree(np.c_[gx, gy]).query(
            np.c_[np.nan_to_num(x), np.nan_to_num(y)]
        )[1]
    else:
        psf, _, _ = tile.build_empirical_psf(
            img, ivar, x[stars], y[stars], ncell=n_cell,
            min_stars=min_psf_stars,
        )
        psf_index = tile.cell_index(x, y, img.shape, ncell=n_cell)
    t1 = time.perf_counter()

    raw = fit_arrays(
        img, ivar, psf, psf_index, x, y, cat["MAG_AUTO"], cat["FLUX_RADIUS"],
        fr_star, blend_id=cat.get("BLEND_ID"), n_iter=n_iter,
        n_workers=n_workers,
    )
    t2 = time.perf_counter()
    # Both ID conventions end in the detection NUMBER.
    number = cat["OBJECT_ID"] % 10**6
    columns = build_columns(
        raw, cat["OBJECT_ID"], number, WCS(header), x, y, info["noise_corr"]
    )
    metadata = {
        "tile": tile.tile_name_dot(tile_id),
        "psf": str(psf_grid_path) if psf_grid_path else "tile star stack",
        "n_psf_stars": int(np.sum(stars)),
        "psf_fwhm_arcsec": float(
            np.median([tile.psf_fwhm_pix(p) for p in psf]) * PIX_SCALE
        ),
        "noise_corr": float(info["noise_corr"]),
        "sys_frac": SYS_FRAC,
        "n_iter": n_iter,
        "n_obj": len(x),
        "n_fit": int((columns["MORPH_FLAGS"] & FLAG_NOT_FITTED == 0).sum()),
        "load_sec": t1 - t0,
        "fit_sec": t2 - t1,
    }
    write_catalogue(output_path, columns, metadata)
    w_log.info(
        "morphology: tile %s, %d of %d objects in %.1f s (load %.1f s)",
        metadata["tile"], metadata["n_fit"], len(x), t2 - t1, t1 - t0,
    )
    return metadata
