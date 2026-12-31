"""MULTI-BAND TILE I/O, CALIBRATION, EMPIRICAL PSF, AND DUST LOOKUP.

Loads UNIONS multi-band coadds on the shared 10,000 x 10,000 TAN grid
(``u, g, r, i, z, z2``), verifies pixel-grid alignment, subtracts a smooth
mesh background, rescales inverse variance to measured correlated sky noise,
stacks an empirical pixel PSF per tile cell from the nearest stars at their
r-band positions, across all
bands uniformly, and queries HEALPix Galactic dust maps for ``E(B-V)``.

"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
import threading
import uuid
from collections.abc import Iterable, Mapping
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from scipy.ndimage import (
    binary_closing, gaussian_filter, label, maximum_filter, median_filter,
)
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

from shapepipe.utilities.hsc import wishes_z_names
from shapepipe.utilities.stellar_locus import local_star_size

from .constants import BANDS, EXT_COEFF, NPSF, PIX_SCALE

# The PSF map of a coadd (:func:`nearest_star_psfs`): cells per side; the star
# whose distance is the sigma of the Gaussian that weighs a cell's stars; the share
# of its flux by which one star's image differs from another's beyond the noise.
PSF_CELLS: int = 16
PSF_NEAR: int = 6
PSF_STAR_SPREAD: float = 0.01
PSF_STARS: int = 12
PSF_SNR: float = 30.0
# Which of these PSFs each cell has (:func:`cell_index`).
STAR_PSF_CELLS: np.ndarray = np.arange(PSF_CELLS**2, dtype=np.int32).reshape(PSF_CELLS, -1)

# Light that one band alone sees (:func:`lone_light_masks`): the bands it is
# looked for in, the other-telescope reference bands checked for each, the
# side of a cell [pixels], the smallest seed patch [cells] (140 square
# arcsec), the excess ratio for growing confirmed seeds across foreground
# objects, and the LSST mask plane stamped into prepared Subaru planes.
# The patches in u are its uneven sky: without u there, the photo-z are no
# better.
LONE_BANDS: tuple[str, ...] = ("g", "i", "z", "z2")
LONE_REFS: dict[str, tuple[str, ...]] = {
    "g": ("r",),
    "i": ("r", "z"),
    "z": ("r", "i", "z2"),
    "z2": ("r", "z"),
}
LONE_CELL: int = 10
LONE_AREA: int = 40
LONE_GROW_RATIO: float = 4.0
LONE_MASK_PLANE: str = "LONE_LIGHT"

# Counts above which a pixel no longer follows the light (:func:`mask_saturated`).
# The cores of bright stars level off at 7,400 to 11,300 in the r coadds of 30
# tiles, well below their headers' SATURATE. Pan-STARRS's coadds with RESAMPT1
# LANCZOS3 fill saturated pixels with 2e5 to 6e6 and ring around them, down to
# -1e6, within SATURATED_MARGIN pixels along each axis; those with BILINEAR level
# off at one value each, from 1.6e4 in i and 2.8e4 in z, and hold that value, with a
# weight, wherever no chip exposed the sky: up to 99% of a tile at the southern
# border. Such a coadd's level is its largest value. Where more than LEVEL_AREA of
# the image holds it, pixels above LEVEL_SHARE of it are lost too, which takes in
# the mean of an exposed and an unexposed image.
# Subaru's mask planes have a bit for saturated pixels, and u saturates only for
# stars brighter than G = 12.5.
# @sc [decision:detection.saturation_level]
SATURATED: dict[str, float] = {"r": 5500.0, "i": 5e4, "z2": 1.2e5}
SATURATED_MARGIN: dict[str, int] = {"r": 0, "i": 5, "z2": 5}
LEVEL_SHARE: dict[str, float] = {"r": 1.0, "i": 0.4, "z2": 0.4}
LEVEL_AREA: float = 1e-4

HSC_BAD_PLANES: tuple[str, ...] = (
    "BAD",
    "SAT",
    "NO_DATA",
    "CR",
    "UNMASKEDNAN",
    "SUSPECT",
    "STAR_TRAIL",
)

DEFAULT_FUNPACK: str = (
    "/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/"
    "Compiler/gcccore/cfitsio/4.5.0/bin/funpack"
)


def parse_tile_id(tile: str | float | tuple[int, int]) -> tuple[int, int]:
    """Parse a UNIONS tile identifier into ``(xxx, yyy)`` integer indices.

    Parameters
    ----------
    tile : str, float, or tuple of (int, int)
        Tile specification such as ``"261.285"``, ``"261-285"``,
        ``"-261-285"``, ``261.285``, or ``(261, 285)``.

    Returns
    -------
    tuple of (int, int)
        ``(xxx, yyy)`` zero-padded tile coordinates.

    """
    if isinstance(tile, tuple) and len(tile) == 2:
        return int(tile[0]), int(tile[1])
    if isinstance(tile, (int, float, np.floating, np.integer)):
        val = float(tile)
        xxx = int(val)
        yyy = int(round((val - xxx) * 1000.0))
        return xxx, yyy
    text = str(tile).strip().lstrip("-")
    sep = "." if "." in text else "-"
    parts = text.split(sep)
    if len(parts) != 2:
        raise ValueError(f"Unrecognised UNIONS tile identifier: {tile!r}")
    return int(parts[0]), int(parts[1])


def tile_name_dot(tile: str | float | tuple[int, int]) -> str:
    """Format a tile identifier as ``XXX.YYY``."""
    xxx, yyy = parse_tile_id(tile)
    return f"{xxx:03d}.{yyy:03d}"


def tile_name_dash(tile: str | float | tuple[int, int]) -> str:
    """Format a tile identifier as ``XXX-YYY``."""
    xxx, yyy = parse_tile_id(tile)
    return f"{xxx:03d}-{yyy:03d}"


def band_filenames(
    tile: str | float | tuple[int, int],
    band: str,
) -> list[str]:
    """Return candidate FITS filenames for ``band`` on ``tile``.

    Parameters
    ----------
    tile : str, float, or tuple of (int, int)
        UNIONS tile identifier.
    band : str
        One of ``u, g, r, i, z, z2``.

    Returns
    -------
    list of str
        Ordered candidate image filenames matching the UNIONS archive layout.

    """
    xxx, yyy = parse_tile_id(tile)
    tdot = f"{xxx:03d}.{yyy:03d}"
    candidates: dict[str, list[str]] = {
        "u": [f"CFIS.{tdot}.u.fits"],
        "r": [f"CFIS.{tdot}.r.fits"],
        "g": [
            f"calexp-CFIS_{xxx}_{yyy}.fits",
            f"calexp-CFIS_{xxx:03d}_{yyy:03d}.fits",
        ],
        "i": [f"PSS.DR4gold.{tdot}.i.fits"],
        "z": wishes_z_names(xxx, yyy),
        "z2": [f"PSS.DR4gold.{tdot}.z.fits"],
    }
    if band not in candidates:
        raise ValueError(f"Unknown band {band!r}; expected one of {BANDS}")
    return candidates[band]


def _band_candidates(tile, band, search_dirs, sp_run=None):
    """Return ``(images, weights, kind)``: where one band of a tile may be, in
    the order :func:`find_band_files` looks."""
    names = band_filenames(tile, band)
    kind = "hsc" if band in ("g", "z") else "megapipe"
    dirs = [Path(d) for d in search_dirs if d]
    images = [d / name for d in dirs for name in names]
    weights = [
        d / (name.removesuffix(".fits") + suffix)
        for name in names
        for d in dirs
        for suffix in (".weight.fits", ".wt.fits", ".weight.fits.fz")
    ]
    if band == "r":
        run_root = (
            sp_run if sp_run is not None else os.environ.get("SP_RUN", "")
        )
        if str(run_root).strip():
            root = Path(str(run_root).strip())
            out = root / "output"
            tdash = tile_name_dash(tile)
            images.insert(
                0,
                out / "run_sp_tile_Git/get_images_runner/output"
                / f"CFIS_image-{tdash}.fits",
            )
            weights.insert(
                0,
                out / "run_sp_tile_Uz/uncompress_fits_runner/output"
                / f"CFIS_weight-{tdash}.fits",
            )
            images.insert(0, root / "prepared" / f"coadd_r-{tdash}.fits")
            weights.insert(0, root / "prepared" / f"coadd_r_weight-{tdash}.fits")
    return images, weights, kind


def find_band_files(
    tile: str | float | tuple[int, int],
    band: str,
    search_dirs: Iterable[str | Path],
    sp_run: str | Path | None = None,
    weightless: Iterable[str] = (),
) -> tuple[Path, Path | None, str]:
    """Locate the image and weight file for one band of a tile.

    Parameters
    ----------
    tile : str, float, or tuple of (int, int)
        UNIONS tile identifier.
    band : str
        One of ``u, g, r, i, z, z2``.
    search_dirs : iterable of path-like
        Directories searched in order.
    sp_run : path-like, optional
        The tile's work directory, default ``$SP_RUN``: its r image and
        weight, the ones detection ran on, come before ``search_dirs``.
    weightless : iterable of str, optional
        Bands whose images come without weights; their noise is estimated
        from the sky.

    Returns
    -------
    tuple of (Path, Path or None, str)
        ``(image_path, weight_path, kind)`` where ``kind`` is ``'hsc'`` for
        ``g`` and ``z`` calexps, which hold their own variance, and
        ``'megapipe'`` otherwise. The weight is ``None`` for an ``'hsc'`` or
        ``weightless`` band.

    Raises
    ------
    FileNotFoundError
        If the band has no image, or no weight and is not ``weightless``: a
        tile measured in fewer bands than its neighbours, or with errors
        estimated otherwise, would change its photo-z and PSF colours
        unnoticed.

    """
    images, weights, kind = _band_candidates(tile, band, search_dirs, sp_run)
    image = next((p for p in images if p.exists()), None)
    if image is None:
        raise FileNotFoundError(
            f"tile {tile_name_dot(tile)} has no {band}-band image; tried "
            + ", ".join(map(str, images))
            + ". To measure fewer bands, list fewer (photometry.bands)."
        )
    if kind == "hsc" or band in weightless:
        return image, None, kind
    weight = next((p for p in weights if p.exists()), None)
    if weight is None:
        raise FileNotFoundError(
            f"tile {tile_name_dot(tile)} has no {band}-band weight for {image};"
            f" tried {', '.join(map(str, weights))}. For a band that comes"
            " without weights, list it in tractor.weightless_bands."
        )
    return image, weight, kind


def read_weight_map(weight_path: Path | str) -> np.ndarray:
    """Read a weight map FITS or ``.fits.fz`` file as float32.

    Some MegaPipe ``.weight.fits.fz`` files use float tile compression that
    astropy refuses (``Invalid TFORM2``); those are unpacked via ``funpack``
    into ``$SLURM_TMPDIR`` (or system temp) and cleaned up immediately.

    Parameters
    ----------
    weight_path : path-like
        Path to weight FITS or rice/float-compressed ``.fz`` file.

    Returns
    -------
    numpy.ndarray
        2D float32 weight array.

    """
    wpath = Path(weight_path)
    try:
        with fits.open(wpath, memmap=False) as hdul:
            hdu = hdul[0] if hdul[0].data is not None else hdul[1]
            return np.asarray(hdu.data, dtype=np.float32)
    except (RuntimeError, OSError, ValueError):
        funpack = shutil.which("funpack") or DEFAULT_FUNPACK
        if not Path(funpack).exists():
            raise RuntimeError(
                f"Cannot read compressed weight {wpath} with astropy and "
                f"funpack was not found at {funpack}"
            )
        tmp_root = Path(os.environ.get("SLURM_TMPDIR", tempfile.gettempdir()))
        stem = wpath.name[:-3] if wpath.name.endswith(".fz") else wpath.name
        tmp_path = tmp_root / f"{stem}.{os.getpid()}.{uuid.uuid4().hex[:8]}"
        subprocess.run(
            [funpack, "-O", str(tmp_path), str(wpath)],
            check=True,
        )
        try:
            with fits.open(tmp_path, memmap=False) as hdul:
                hdu = hdul[0] if hdul[0].data is not None else hdul[1]
                return np.asarray(hdu.data, dtype=np.float32)
        finally:
            if tmp_path.exists():
                tmp_path.unlink()


def prepare_band_arrays(
    img: np.ndarray,
    ivar: np.ndarray | None,
) -> tuple[np.ndarray, np.ndarray | None, np.ndarray]:
    """Sanitize raw coadd image and inverse-variance arrays and return ``good``."""
    img_f = np.asarray(img, dtype=np.float32)
    if ivar is not None:
        iv_f = np.asarray(ivar, dtype=np.float32).copy()
        iv_f[~np.isfinite(iv_f) | (iv_f < 0.0)] = 0.0
    else:
        iv_f = None
    good = np.isfinite(img_f) & (img_f != 0.0)
    if iv_f is not None:
        good &= iv_f > 0.0
    img_out = np.where(good, img_f, 0.0).astype(np.float32)
    if iv_f is not None:
        iv_f = np.where(good, iv_f, 0.0).astype(np.float32)
    return img_out, iv_f, good


def hsc_phot_from_raw(
    raw_im: np.ndarray,
    raw_mk: np.ndarray,
    raw_vr: np.ndarray,
    mask_bits: dict[str, int],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build photometry ``(img, ivar, good)`` from raw HSC HDU 1-3 planes."""
    bad = np.zeros(raw_mk.shape, dtype=bool)
    for plane in HSC_BAD_PLANES:
        bit = mask_bits.get(plane)
        if bit is not None:
            bad |= (raw_mk & (1 << int(bit))) != 0
    iv = np.where(
        np.isfinite(raw_vr) & (raw_vr > 0.0) & (~bad) & np.isfinite(raw_im),
        1.0 / np.maximum(raw_vr, 1e-30),
        0.0,
    ).astype(np.float32)
    img_out, iv_out, good = prepare_band_arrays(raw_im, iv)
    assert iv_out is not None
    return img_out, iv_out, good


def load_band_image(
    tile: str | float | tuple[int, int],
    band: str,
    search_dirs: Iterable[str | Path],
    sp_run: str | Path | None = None,
    weightless: Iterable[str] = (),
) -> tuple[np.ndarray, np.ndarray | None, fits.Header, np.ndarray]:
    """Load one band's image, raw inverse variance, header, and good mask.

    Parameters
    ----------
    tile : str, float, or tuple of (int, int)
        UNIONS tile identifier.
    band : str
        Band name in ``BANDS``.
    search_dirs : iterable of path-like
        Directories searched for tile FITS files.

    Returns
    -------
    tuple
        ``(img, ivar, header, good)``.

    """
    img_path, weight_path, kind = find_band_files(
        tile, band, search_dirs, sp_run=sp_run, weightless=weightless
    )
    with fits.open(img_path, memmap=False) as hdul:
        if kind == "hsc":
            hdr = hdul[1].header.copy()
            mask_bits = {
                k[3:]: int(v)
                for k, v in hdul[2].header.items()
                if k.startswith("MP_")
            }
            img, iv, good = hsc_phot_from_raw(
                np.asarray(hdul[1].data, dtype=np.float32),
                hdul[2].data,
                np.asarray(hdul[3].data, dtype=np.float32),
                mask_bits,
            )
            return img, iv, hdr, good
        idx = 0 if hdul[0].data is not None else 1
        hdr = hdul[idx].header.copy()
        raw_im = np.asarray(hdul[idx].data, dtype=np.float32)
    iv = read_weight_map(weight_path) if weight_path is not None else None
    img, iv, good = prepare_band_arrays(raw_im, iv)
    return img, iv, hdr, good


def read_band_header(
    tile: str | float | tuple[int, int],
    band: str,
    search_dirs: Iterable[str | Path],
    sp_run: str | Path | None = None,
    weightless: Iterable[str] = (),
) -> tuple[fits.Header, tuple[int, int]]:
    """Read only the science FITS header and ``(height, width)`` for one band."""
    img_path, _, kind = find_band_files(
        tile, band, search_dirs, sp_run=sp_run, weightless=weightless
    )
    with fits.open(img_path, memmap=False) as hdul:
        if kind == "hsc":
            hdu = hdul[1]
        else:
            hdu = hdul[0] if hdul[0].header.get("NAXIS", 0) >= 2 else hdul[1]
        hdr = hdu.header.copy()
        shape = (
            int(hdr.get("ZNAXIS2", hdr["NAXIS2"])),
            int(hdr.get("ZNAXIS1", hdr["NAXIS1"])),
        )
    return hdr, shape


def pixel_scale_arcsec(hdr: fits.Header) -> float:
    """Return the coadd's geometric-mean pixel scale [arcsec / pix] from its WCS.

    Falls back to :data:`PIX_SCALE` when ``hdr`` carries no celestial WCS scale.
    """
    try:
        wcs = WCS(hdr, naxis=2)
        if not wcs.has_celestial:
            return float(PIX_SCALE)
        scales = proj_plane_pixel_scales(wcs) * 3600.0
    except Exception:
        return float(PIX_SCALE)
    geom = float(np.sqrt(scales[0] * scales[1]))
    if not np.isfinite(geom) or geom <= 0.0:
        return float(PIX_SCALE)
    return geom


def same_grid(hdr0: fits.Header, hdr1: fits.Header) -> bool:
    """Return True if two FITS headers share the exact same TAN pixel grid."""
    for key in ("NAXIS1", "NAXIS2"):
        if int(hdr0[key]) != int(hdr1[key]):
            return False
    w0 = WCS(hdr0, naxis=2)
    w1 = WCS(hdr1, naxis=2)
    for a0, a1 in (
        (w0.wcs.crpix, w1.wcs.crpix),
        (w0.wcs.crval, w1.wcs.crval),
        (w0.pixel_scale_matrix, w1.pixel_scale_matrix),
    ):
        if not np.allclose(a0, a1, rtol=1e-6, atol=1e-12):
            return False
    return True


def pixel_xy(
    hdr: fits.Header,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Project sky coordinates ``(ra, dec)`` to 0-indexed pixel coordinates."""
    wcs = WCS(hdr, naxis=2)
    x_pix, y_pix = wcs.all_world2pix(ra_deg, dec_deg, 0)
    return np.asarray(x_pix, dtype=np.float64), np.asarray(
        y_pix, dtype=np.float64
    )


_MESH_STATS_NUMBA = None
_BLOCK_SUM_NUMBA = None
_MESH_STATS_LOCK = threading.Lock()


def _get_block_sum_numba():
    """Compile (once, thread-safely) the nogil Numba kernel for 5x5 block stats."""
    global _BLOCK_SUM_NUMBA
    if _BLOCK_SUM_NUMBA is not None:
        return _BLOCK_SUM_NUMBA
    with _MESH_STATS_LOCK:
        if _BLOCK_SUM_NUMBA is not None:
            return _BLOCK_SUM_NUMBA
        from numba import njit

        use_cache = bool(
            os.environ.get("NUMBA_CACHE_DIR")
            or os.access(os.path.dirname(os.path.abspath(__file__)), os.W_OK)
        )

        @njit(nogil=True, cache=use_cache)
        def _block_sum_kernel(img, sky, nblock):
            ny = img.shape[0] // nblock
            nx = img.shape[1] // nblock
            blk = np.empty((ny, nx), dtype=np.float32)
            gblk = np.empty((ny, nx), dtype=np.bool_)
            for iy in range(ny):
                y0 = iy * nblock
                for ix in range(nx):
                    x0 = ix * nblock
                    acc = np.float32(0.0)
                    ok = True
                    for dy in range(nblock):
                        r = y0 + dy
                        for dx in range(nblock):
                            c = x0 + dx
                            acc += np.float32(img[r, c])
                            if not sky[r, c]:
                                ok = False
                    blk[iy, ix] = acc
                    gblk[iy, ix] = ok
            return blk, gblk

        _block_sum_kernel(
            np.zeros((5, 5), dtype=np.float32),
            np.ones((5, 5), dtype=np.bool_),
            5,
        )
        _BLOCK_SUM_NUMBA = _block_sum_kernel
        return _BLOCK_SUM_NUMBA


def _get_mesh_stats_numba():
    """Compile (once, thread-safely) the nogil Numba kernel for :func:`mesh_stats`."""
    global _MESH_STATS_NUMBA
    if _MESH_STATS_NUMBA is not None:
        return _MESH_STATS_NUMBA
    with _MESH_STATS_LOCK:
        if _MESH_STATS_NUMBA is not None:
            return _MESH_STATS_NUMBA
        from numba import njit

        use_cache = bool(
            os.environ.get("NUMBA_CACHE_DIR")
            or os.access(os.path.dirname(os.path.abspath(__file__)), os.W_OK)
        )

        @njit(nogil=True, cache=use_cache)
        def _mesh_stats_kernel(img, good, c_eff, step, nsig, iters):
            height, width = img.shape
            ny = height // c_eff
            nx = width // c_eff
            c_sub = c_eff // step
            n_cell_pix = c_sub * c_sub
            min_pix = 0.2 * n_cell_pix

            med = np.full((ny, nx), np.nan, dtype=np.float64)
            sig = np.full((ny, nx), np.nan, dtype=np.float64)
            buf = np.empty(n_cell_pix, dtype=np.float64)
            dev = np.empty(n_cell_pix, dtype=np.float64)

            for iy in range(ny):
                y0 = iy * c_eff
                for ix in range(nx):
                    x0 = ix * c_eff
                    k = 0
                    for dy in range(c_sub):
                        r = y0 + dy * step
                        for dx in range(c_sub):
                            c = x0 + dx * step
                            if good[r, c]:
                                v = float(img[r, c])
                                if np.isfinite(v):
                                    buf[k] = v
                                    k += 1
                    if k == 0:
                        continue
                    m = np.median(buf[:k])
                    for j in range(k):
                        dev[j] = abs(buf[j] - m)
                    s = 1.4826 * np.median(dev[:k])
                    for _ in range(iters):
                        lim = nsig * s
                        kn = 0
                        for j in range(k):
                            v = buf[j]
                            if abs(v - m) < lim:
                                buf[kn] = v
                                kn += 1
                        k = kn
                        if k == 0:
                            m = np.nan
                            s = np.nan
                            break
                        m = np.median(buf[:k])
                        for j in range(k):
                            dev[j] = abs(buf[j] - m)
                        s = 1.4826 * np.median(dev[:k])
                    if k >= min_pix:
                        med[iy, ix] = m
                        sig[iy, ix] = s
            return med, sig

        # Pre-compile float32 and float64 specializations under the lock so
        # concurrent ThreadPoolExecutor callers never race Numba's compiler.
        dummy_g = np.ones((4, 4), dtype=np.bool_)
        _mesh_stats_kernel(np.zeros((4, 4), dtype=np.float32), dummy_g, 2, 1, 3.0, 1)
        _mesh_stats_kernel(np.zeros((4, 4), dtype=np.float64), dummy_g, 2, 1, 3.0, 1)
        _MESH_STATS_NUMBA = _mesh_stats_kernel
        return _MESH_STATS_NUMBA


def mesh_stats(
    img: np.ndarray,
    good: np.ndarray,
    cell: int = 200,
    nsig: float = 3.0,
    iters: int = 3,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute sigma-clipped median and MAD sigma on a coarse cell mesh."""
    height, width = img.shape
    c_eff = min(cell, height, width)
    step = 2 if c_eff >= 100 else 1

    kernel = _get_mesh_stats_numba()
    return kernel(
        np.ascontiguousarray(img),
        np.ascontiguousarray(good, dtype=np.bool_),
        int(c_eff),
        int(step),
        float(nsig),
        int(iters),
    )


def _upsample_bilinear(
    grid: np.ndarray, out_shape: tuple[int, int]
) -> np.ndarray:
    """Fast separable float32 bilinear upsampling from a coarse mesh."""
    gh, gw = grid.shape
    oh, ow = out_shape
    gy = np.linspace(0.0, gh - 1, oh, dtype=np.float32)
    gx = np.linspace(0.0, gw - 1, ow, dtype=np.float32)
    y0 = np.floor(gy).astype(np.int32)
    x0 = np.floor(gx).astype(np.int32)
    y1 = np.minimum(y0 + 1, gh - 1)
    x1 = np.minimum(x0 + 1, gw - 1)
    fy = (gy - y0)[:, None]
    fx = (gx - x0)[None, :]
    g32 = np.asarray(grid, dtype=np.float32)
    rows = g32[y0] * (1.0 - fy) + g32[y1] * fy
    return (rows[:, x0] * (1.0 - fx) + rows[:, x1] * fx).astype(np.float32)


def _fill_nan(arr: np.ndarray) -> np.ndarray:
    """Fill NaN entries with the finite median (or zero if all NaN)."""
    out = arr.copy()
    bad = ~np.isfinite(out)
    if bad.all():
        return np.zeros_like(out)
    out[bad] = np.nanmedian(out)
    return out


def clear_of_objects(
    shape: tuple[int, int],
    x: np.ndarray,
    y: np.ndarray,
    mag: np.ndarray,
    flux_radius: np.ndarray,
) -> np.ndarray:
    """Pixels without the light of catalogued objects, where the sky is measured.

    Leaves out a disk of five ``FLUX_RADIUS`` around every object, 5 pixels
    more for each magnitude brighter than 22, and at most 80 pixels.
    """
    height, width = shape
    size = np.nan_to_num(5.0 * flux_radius, nan=10.0)
    size += 5.0 * np.nan_to_num(np.clip(22.0 - mag, 0.0, None))
    size = np.clip(size, 5.0, 80.0)
    clear = np.ones(shape, dtype=bool)
    near = (x > -80.0) & (x < width + 80.0) & (y > -80.0) & (y < height + 80.0)
    for x0, y0, r in zip(x[near], y[near], size[near]):
        rows = slice(max(int(y0 - r), 0), max(int(y0 + r) + 2, 0))
        cols = slice(max(int(x0 - r), 0), max(int(x0 + r) + 2, 0))
        box = clear[rows, cols]
        yy, xx = np.ogrid[: box.shape[0], : box.shape[1]]
        box &= (xx + cols.start - x0) ** 2 + (yy + rows.start - y0) ** 2 > r**2
    return clear


# Bright-star radial halo and moat subtraction (:func:`subtract_star_radial_sky`).
STAR_SKY_GMAX: float = 18.0
STAR_SKY_ANNULI_ARCSEC: np.ndarray = np.array(
    [
        4.4, 5.8, 7.6, 10.0, 13.0, 17.0, 22.0, 28.0, 36.0,
        46.0, 60.0, 80.0, 105.0, 135.0, 180.0,
    ],
    dtype=np.float64,
)


def clear_of_galaxies(
    shape: tuple[int, int],
    x: np.ndarray,
    y: np.ndarray,
    mag: np.ndarray,
    flux_radius: np.ndarray,
    star_x: np.ndarray,
    star_y: np.ndarray,
) -> np.ndarray:
    """Pixels free of catalogued galaxies while keeping bright-star halos unmasked."""
    if len(star_x) and len(x):
        dist, _ = cKDTree(np.column_stack([star_x, star_y])).query(
            np.column_stack([x, y])
        )
        keep = dist > 12.0
    else:
        keep = np.ones(len(x), dtype=bool)
    return clear_of_objects(shape, x[keep], y[keep], mag[keep], flux_radius[keep])


def _upsample_cell_centers(
    grid: np.ndarray, out_shape: tuple[int, int], stride: int
) -> np.ndarray:
    """Separable float32 bilinear upsampling from ``stride x stride`` cell centers."""
    gh, gw = grid.shape
    oh, ow = out_shape
    gy = np.clip((np.arange(oh, dtype=np.float32) + 0.5) / stride - 0.5, 0.0, gh - 1)
    gx = np.clip((np.arange(ow, dtype=np.float32) + 0.5) / stride - 0.5, 0.0, gw - 1)
    y0 = np.floor(gy).astype(np.int32)
    x0 = np.floor(gx).astype(np.int32)
    y1 = np.minimum(y0 + 1, gh - 1)
    x1 = np.minimum(x0 + 1, gw - 1)
    fy = (gy - y0)[:, None]
    fx = (gx - x0)[None, :]
    g32 = np.asarray(grid, dtype=np.float32)
    rows = g32[y0] * (1.0 - fy) + g32[y1] * fy
    return (rows[:, x0] * (1.0 - fx) + rows[:, x1] * fx).astype(np.float32)


def _block_masked_mean(
    img: np.ndarray, mask: np.ndarray, stride: int, min_pix: int = 5
) -> tuple[np.ndarray, np.ndarray]:
    """Return the masked ``stride x stride`` block mean and cell validity mask."""
    height, width = img.shape
    hc, wc = height // stride, width // stride
    hh, ww = hc * stride, wc * stride
    m = mask[:hh, :ww].reshape(hc, stride, wc, stride)
    cnt = m.sum(axis=(1, 3), dtype=np.int16)
    vals = np.where(m, img[:hh, :ww].reshape(hc, stride, wc, stride), 0.0)
    tot = vals.sum(axis=(1, 3), dtype=np.float32)
    ok = cnt >= min_pix
    mean = np.zeros((hc, wc), dtype=np.float32)
    mean[ok] = tot[ok] / cnt[ok]
    return mean, ok


def star_radial_sky_model(
    img: np.ndarray,
    good: np.ndarray,
    clear_gal: np.ndarray,
    sx: np.ndarray,
    sy: np.ndarray,
    sg: np.ndarray,
    stride: int = 3,
    pix_scale: float = PIX_SCALE,
) -> np.ndarray:
    """Azimuthal-median radial halo and sky-moat model around bright Gaia stars.

    Measures each star's radial profile brightest-to-faintest on a ``stride x stride``
    masked block-averaged grid (0.56 arcsec/cell for ``stride=3``), anchored to its
    local outer reference ring ``[r_outer, 1.25 * r_outer]`` so field-sky gradients
    and mesh fluctuations are untouched. Tapers linearly to zero between 5.2 and
    4.4 arcsec so pixels inside Tractor's 41x41 PSF stamp (r <= 3.81 arcsec) stay
    exact zero after bilinear upsampling.

    Every cell of a ring counts in its median, because all galaxies around the star
    share that median's noise: from 800 cells it is 0.1 to 0.2 of their flux errors.
    """
    from shapepipe.modules.detection_package.native_detection import (
        gaia_star_body_radius,
    )

    height, width = img.shape
    sx = np.asarray(sx, dtype=np.float64)
    sy = np.asarray(sy, dtype=np.float64)
    sg = np.asarray(sg, dtype=np.float64)
    bright = np.isfinite(sg) & (sg <= STAR_SKY_GMAX)
    if not np.any(bright):
        return np.zeros((height, width), dtype=np.float32)
    sx, sy, sg = sx[bright], sy[bright], sg[bright]

    r_body = np.asarray(gaia_star_body_radius(sg), dtype=np.float64)
    r_max_arc = np.where(
        sg >= 16.8,
        36.0,
        np.where(
            sg >= 15.5,
            60.0,
            np.where(
                sg >= 14.0,
                80.0,
                np.where(sg >= 12.0, 135.0, 180.0),
            ),
        ),
    )
    r_max_px = r_max_arc / pix_scale
    on_tile = (
        (sx > -r_max_px)
        & (sx < width + r_max_px)
        & (sy > -r_max_px)
        & (sy < height + r_max_px)
    )
    idx = np.flatnonzero(on_tile)
    if len(idx) == 0:
        return np.zeros((height, width), dtype=np.float32)
    idx = idx[np.argsort(sg[idx])]

    gal_free = good & clear_gal
    work_c, gal_empty_c = _block_masked_mean(img, gal_free, stride=stride, min_pix=5)
    hc, wc = work_c.shape
    hh, ww = hc * stride, wc * stride
    good_c = good[:hh, :ww].reshape(hc, stride, wc, stride).any(axis=(1, 3))
    inv_s = 1.0 / stride

    star_core_c = np.ones((hc, wc), dtype=bool)
    core_rad_c = np.maximum(r_body, 5.0) / (pix_scale * stride)
    for si in idx:
        x0c = (sx[si] + 0.5) * inv_s - 0.5
        y0c = (sy[si] + 0.5) * inv_s - 0.5
        rc = core_rad_c[si]
        r0, r1 = max(int(y0c - rc), 0), min(int(y0c + rc) + 2, hc)
        c0, c1 = max(int(x0c - rc), 0), min(int(x0c + rc) + 2, wc)
        if r0 < r1 and c0 < c1:
            yy, xx = np.ogrid[r0:r1, c0:c1]
            star_core_c[r0:r1, c0:c1] &= (xx - x0c) ** 2 + (yy - y0c) ** 2 > rc * rc

    base_empty_c = gal_empty_c & star_core_c
    model_c = np.zeros((hc, wc), dtype=np.float32)

    edges_c_all = STAR_SKY_ANNULI_ARCSEC / (pix_scale * stride)
    r_mid_c_all = np.sqrt(edges_c_all[:-1] * edges_c_all[1:])
    log_rmid_all = np.log(r_mid_c_all)
    n_ann_all = len(edges_c_all) - 1
    r_taper_in_c = 4.4 / (pix_scale * stride)
    r_taper_out_c = 5.2 / (pix_scale * stride)

    for si in idx:
        x0c = float((sx[si] + 0.5) * inv_s - 0.5)
        y0c = float((sy[si] + 0.5) * inv_s - 0.5)
        rmax_c = float(r_max_px[si] * inv_s)
        rc_self_c = float(core_rad_c[si])

        n_use = int(np.searchsorted(edges_c_all, rmax_c + 1e-3, side="right")) - 1
        n_use = min(max(n_use, 4), n_ann_all)
        e_c = edges_c_all[: n_use + 1]
        r_outer_c = float(e_c[-1])
        r_ref_out_c = r_outer_c * 1.25

        ir = int(np.ceil(r_ref_out_c))
        x_lo, x_hi = max(int(round(x0c)) - ir, 0), min(int(round(x0c)) + ir + 1, wc)
        y_lo, y_hi = max(int(round(y0c)) - ir, 0), min(int(round(y0c)) + ir + 1, hc)
        if x_lo >= x_hi or y_lo >= y_hi:
            continue

        yy, xx = np.ogrid[y_lo:y_hi, x_lo:x_hi]
        rr2 = (xx - x0c) ** 2 + (yy - y0c) ** 2
        in_disk = (rr2 >= r_taper_in_c * r_taper_in_c) & (rr2 < r_outer_c * r_outer_c)
        if not in_disk.any():
            continue

        rr = np.sqrt(rr2, dtype=np.float32)
        sub_g = good_c[y_lo:y_hi, x_lo:x_hi]
        sub_base = base_empty_c[y_lo:y_hi, x_lo:x_hi]
        sub_work = work_c[y_lo:y_hi, x_lo:x_hi]

        in_ref = sub_base & (rr >= r_outer_c) & (rr < r_ref_out_c)
        if in_ref.sum() < 30:
            continue
        b_loc = float(np.median(sub_work[in_ref]))

        sub_empty = (
            sub_base
            | (gal_empty_c[y_lo:y_hi, x_lo:x_hi] & (rr <= rc_self_c + 1.0))
        ) & in_disk
        e_vals = sub_work[sub_empty]
        e_rr = rr[sub_empty]
        if len(e_vals) < 60:
            continue

        rbin = np.searchsorted(e_c, e_rr, side="right") - 1
        prof = np.full(n_use, np.nan, dtype=np.float64)
        for bi in range(n_use):
            ring = e_vals[rbin == bi]
            if len(ring) >= 15:
                prof[bi] = float(np.median(ring)) - b_loc

        ok_b = np.isfinite(prof)
        if ok_b.sum() < 3:
            continue

        log_r_pts = np.append(log_rmid_all[:n_use][ok_b], np.log(r_outer_c))
        val_pts = np.append(prof[ok_b], 0.0)

        rr_in = rr[in_disk]
        lr = np.log(np.maximum(rr_in, r_mid_c_all[:n_use][ok_b][0]))
        pred = np.interp(lr, log_r_pts, val_pts, left=val_pts[0], right=0.0).astype(np.float32)
        taper = np.clip(
            (rr_in - r_taper_in_c) / (r_taper_out_c - r_taper_in_c), 0.0, 1.0
        ).astype(np.float32)
        pred = np.where(sub_g[in_disk], pred * taper, 0.0)

        sub_work[in_disk] -= pred
        model_c[y_lo:y_hi, x_lo:x_hi][in_disk] += pred

    return _upsample_cell_centers(model_c, (height, width), stride=stride)


def subtract_star_radial_sky(
    img: np.ndarray,
    good: np.ndarray,
    clear_gal: np.ndarray,
    sx: np.ndarray,
    sy: np.ndarray,
    sg: np.ndarray,
    stride: int = 3,
    inplace: bool = False,
    pix_scale: float = PIX_SCALE,
) -> np.ndarray:
    """Subtract azimuthal-median radial halos and sky moats around bright Gaia stars,
    measured on the pixels ``good``, from every pixel."""
    sg_arr = np.asarray(sg, dtype=np.float64)
    if not np.any(np.isfinite(sg_arr) & (sg_arr <= STAR_SKY_GMAX)):
        return img if inplace else img.copy()
    model_full = star_radial_sky_model(
        img, good, clear_gal, sx, sy, sg, stride=stride, pix_scale=pix_scale
    )
    if inplace and img.dtype == np.float32:
        img -= model_full
        return img
    return (img - model_full).astype(np.float32)


# The sky around each place (:func:`subtract_local_sky`): the Gaussian it is
# averaged over [pixels], and the share of clear pixels under it below which it fades.
LOCAL_SKY_SIGMA: float = 45.0
LOCAL_SKY_MIN_SEEN: float = 0.2


def subtract_local_sky(
    img: np.ndarray,
    ivar: np.ndarray,
    clear: np.ndarray,
    sigma: float = LOCAL_SKY_SIGMA,
    stride: int = 4,
) -> None:
    """Take the mean light of the clear pixels around each place off, in place.

    The sky of a coadd varies within a cell of :func:`calibrate_band`'s mesh,
    and two overlapping tiles place their cells differently. The mean weighs
    the pixels of ``clear`` within four times their noise by a Gaussian of
    ``sigma`` pixels and all alike: ``ivar`` of a coadd whose variance holds
    the pixels' own light is larger where they are dark. Pixels without data
    (``ivar`` zero) stay as they are.
    """
    height, width = (side // stride for side in img.shape)

    def around(a):
        a = a[: height * stride, : width * stride]
        a = a.reshape(height, stride, width, stride).mean(axis=(1, 3), dtype=np.float32)
        return gaussian_filter(a, sigma / stride, mode="constant", truncate=3.0)

    data = ivar > 0.0
    seen = data & clear & (img * img * ivar < 16.0)
    light = around(np.where(seen, img, np.float32(0.0)))
    sky = light / np.maximum(around(seen), LOCAL_SKY_MIN_SEEN)
    np.subtract(img, _upsample_cell_centers(sky, img.shape, stride), out=img, where=data)


def calibrate_band(
    img: np.ndarray,
    ivar: np.ndarray | None,
    good: np.ndarray,
    cell: int = 200,
    inplace: bool = False,
    clear: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, dict[str, float | str]]:
    """Subtract smooth mesh background from every pixel and rescale inverse variance.

    Rescales the inverse variance to the measured sky noise including the
    5x5-block pixel correlation left by coadd resampling, so PSF-scale flux
    errors are accurately calibrated.

    Parameters
    ----------
    img : numpy.ndarray
        2D float32 coadd image.
    ivar : numpy.ndarray or None
        2D float32 relative/raw weight map, or ``None`` if unavailable.
    good : numpy.ndarray
        2D boolean mask of the pixels that the background and the noise are
        measured on.
    cell : int, optional
        Mesh cell size in pixels, default is ``200``.
    inplace : bool, optional
        When ``True`` and inputs are float32, subtract background and rescale
        ``ivar`` in place to avoid duplicating full-tile arrays in host RAM.
    clear : numpy.ndarray, optional
        Pixels that show sky (:func:`clear_of_objects`): the background and
        the noise are measured on these. On all pixels, the clipped median
        takes the light of faint galaxies for sky.

    Returns
    -------
    tuple
        ``(img_sub, ivar_cal, info_dict)``.

    """
    sky = good if clear is None else good & clear
    med, sig = mesh_stats(img, sky, cell=cell)
    bkg = median_filter(_fill_nan(med), size=3)
    bkg_full = _upsample_bilinear(bkg, img.shape)
    if inplace and img.dtype == np.float32:
        img -= bkg_full
        img_sub = img
    else:
        img_sub = (img - bkg_full).astype(np.float32)
    del bkg_full
    info: dict[str, float | str] = {
        "bkg_med": float(np.nanmedian(med)),
        "sky_sigma": float(np.nanmedian(sig)),
    }

    nblock = 5
    blk, gblk = _get_block_sum_numba()(
        np.ascontiguousarray(img_sub, dtype=np.float32),
        np.ascontiguousarray(sky, dtype=np.bool_),
        nblock,
    )
    _, sb = mesh_stats(blk, gblk, cell=max(cell // nblock, 8))
    ratio = sb / (nblock * sig[: sb.shape[0], : sb.shape[1]])
    corr = float(np.nanmedian(ratio))
    if not np.isfinite(corr) or corr <= 0.0:
        corr = 1.0
    info["noise_corr"] = corr

    if ivar is None:
        sig_smooth = median_filter(_fill_nan(sig), size=3)
        sig_map = _upsample_bilinear(sig_smooth, img.shape)
        iv_cal = np.where(
            good,
            1.0 / np.maximum(sig_map * corr, 1e-12) ** 2,
            0.0,
        ).astype(np.float32)
        info["ivar"] = "cell_noise"
    else:
        wm, _ = mesh_stats(
            ivar,
            ivar > 0.0,
            cell=cell,
            nsig=10.0,
            iters=0,
        )
        scale = float(np.nanmedian(1.0 / (sig**2 * wm)) / (corr**2))
        if not np.isfinite(scale) or scale <= 0.0:
            scale = 1.0
        if inplace and ivar.dtype == np.float32:
            ivar *= np.float32(scale)
            iv_cal = ivar
        else:
            iv_cal = (ivar * scale).astype(np.float32)
        info["ivar"] = "weight_map"
        info["ivar_scale"] = scale
    return img_sub, iv_cal, info


def smooth_light(img: np.ndarray, ivar: np.ndarray) -> np.ndarray:
    """A calibrated band in cells of ``LONE_CELL`` pixels, over its own scatter.

    Smoothed by one cell; NaN where more than half of a cell has no data.
    """
    n = LONE_CELL
    rows, cols = (side // n for side in img.shape)

    def cells(a):
        a = a[: rows * n, : cols * n].reshape(rows, n, cols, n)
        return a.mean(axis=(1, 3), dtype=np.float64)

    seen = cells(ivar > 0.0)
    has = seen > 0.5
    light = np.where(has, cells(img * (ivar > 0.0)) / np.maximum(seen, 0.5), 0.0)
    weight = gaussian_filter(has.astype(float), 1.0)
    light = np.where(has, gaussian_filter(light, 1.0) / np.maximum(weight, 0.1), np.nan)
    scatter = 1.4826 * np.nanmedian(np.abs(light - np.nanmedian(light)))
    return light / max(scatter, 1e-30)


def lone_light_mask(
    light: np.ndarray,
    refs: Iterable[np.ndarray],
) -> np.ndarray:
    """Cell-level mask of light that one band sees and its references lack.

    Seeds require ``light > 3.0`` and every seen reference band ``< 1.5``
    (the primary reference must be finite) over at least ``LONE_AREA``
    connected cells. Confirmed seeds grow into adjacent cells where
    ``light > 3.0`` and ``light > LONE_GROW_RATIO * max(ref, 0)`` across all
    seen references, then close small holes left by foreground objects.

    @sc [decision:shape_measurement.hsc_z_band]
    """
    seed_ok = np.isfinite(light) & (light > 3.0)
    grow_ok = seed_ok.copy()
    for k, ref in enumerate(refs):
        fin = np.isfinite(ref)
        low = ref < 1.5
        dom = light > LONE_GROW_RATIO * np.maximum(ref, 0.0)
        if k == 0:
            seed_ok &= low
            grow_ok &= fin & (low | dom)
        else:
            seed_ok &= (~fin) | low
            grow_ok &= (~fin) | low | dom
    pieces, _ = label(seed_ok, np.ones((3, 3)))
    area = np.bincount(pieces.ravel())
    area[0] = 0
    seed = (area >= LONE_AREA)[pieces]
    if not seed.any():
        return seed
    grown, _ = label(grow_ok | seed, np.ones((3, 3)))
    keep = np.zeros(grown.max() + 1, dtype=bool)
    keep[np.unique(grown[seed])] = True
    keep[0] = False
    patch = keep[grown]
    return patch | binary_closing(patch, iterations=3)


def lone_light_masks(
    bands: Mapping[str, tuple[np.ndarray, np.ndarray]],
    n_workers: int = 1,
) -> dict[str, np.ndarray]:
    """Cell-resolution lone-light masks for every band in ``LONE_BANDS`` present.

    Takes calibrated ``{band: (img, ivar)}`` on a shared tile grid and returns
    ``{band: bool_mask}`` at ``(H // LONE_CELL, W // LONE_CELL)`` resolution,
    or ``{}`` when ``"r"`` is absent.
    """
    if "r" not in bands:
        return {}
    need = [b for b in bands if b == "r" or b in LONE_BANDS]
    if len(need) > 1 and n_workers > 1:
        with ThreadPoolExecutor(max_workers=min(n_workers, len(need))) as pool:
            lights = dict(
                zip(need, pool.map(lambda b: smooth_light(*bands[b]), need))
            )
    else:
        lights = {b: smooth_light(*bands[b]) for b in need}
    out: dict[str, np.ndarray] = {}
    for b in LONE_BANDS:
        if b not in lights:
            continue
        refs = [lights[rb] for rb in LONE_REFS[b] if rb in lights]
        if refs:
            out[b] = lone_light_mask(lights[b], refs)
    return out


def apply_lone_light_mask(
    patch: np.ndarray,
    ivar: np.ndarray,
    img: np.ndarray | None = None,
) -> None:
    """Zero ``ivar`` (and ``img``, when passed) in place on masked cells."""
    if not patch.any():
        return
    rows, cols = (LONE_CELL * side for side in patch.shape)
    mask = patch.repeat(LONE_CELL, 0).repeat(LONE_CELL, 1)
    ivar[:rows, :cols][mask] = 0.0
    if img is not None:
        img[:rows, :cols][mask] = 0.0


def mask_saturated(img, ivar, good, band, x, y) -> np.ndarray:
    """Take a band's saturated pixels, and the margin around them, out of ``good``
    and of ``ivar``, where the band has one, in place.

    Returns which of the positions have one within a pixel of their centre.
    """
    top = img.max()
    held = np.mean(img > 0.95 * top) > LEVEL_AREA
    over = img > (min(SATURATED[band], LEVEL_SHARE[band] * top) if held else SATURATED[band])
    bad = maximum_filter(over, 2 * SATURATED_MARGIN[band] + 1)
    good[bad] = False
    if ivar is not None:
        ivar[bad] = 0.0
    height, width = img.shape
    ix = np.clip(np.nan_to_num(np.round(x)), 1, width - 2).astype(int)
    iy = np.clip(np.nan_to_num(np.round(y)), 1, height - 2).astype(int)
    return np.any(
        [over[iy + j, ix + i] for j in (-1, 0, 1) for i in (-1, 0, 1)], axis=0
    )


def select_stars(
    mag_auto: np.ndarray,
    flux_radius: np.ndarray,
    flags: np.ndarray,
    x: np.ndarray,
    y: np.ndarray,
    star_flag: np.ndarray | None = None,
    rlo: float = 18.0,
    rhi: float = 21.5,
) -> tuple[np.ndarray, float]:
    """Select clean unsaturated PSF stars and estimate stellar ``FLUX_RADIUS``.

    Uses ``STAR_FLAG`` from ``det_cat`` directly when available (while still
    enforcing bright unsaturated bounds and measuring the modal stellar
    ``FLUX_RADIUS``); otherwise locates the stellar locus from ``FLUX_RADIUS``
    and ``MAG_AUTO``.

    Parameters
    ----------
    mag_auto : numpy.ndarray
        ``MAG_AUTO`` in the detection (r) band.
    flux_radius : numpy.ndarray
        ``FLUX_RADIUS`` in pixels.
    flags : numpy.ndarray
        SExtractor ``FLAGS``.
    x, y : numpy.ndarray
        Pixel positions.
    star_flag : numpy.ndarray or None, optional
        Boolean ``STAR_FLAG`` column from ``det_cat``.
    rlo, rhi : float, optional
        Magnitude range for unsaturated PSF stars, default ``(18.0, 21.5)``.

    Returns
    -------
    tuple of (numpy.ndarray, float)
        Boolean star selection mask and stellar ``FLUX_RADIUS`` mode [pix].

    """
    fr = np.asarray(flux_radius, dtype=np.float64)
    mag = np.asarray(mag_auto, dtype=np.float64)
    flg = np.asarray(flags, dtype=np.int64)
    base = (
        (flg == 0)
        & (mag > rlo)
        & (mag < rhi)
        & np.isfinite(fr)
        & (fr > 0.5)
        & (fr < 6.0)
    )
    if star_flag is not None:
        sf = np.asarray(star_flag, dtype=bool)
        sel = base & sf
        if np.sum(sel) >= 10:
            return sel, float(np.nanmedian(fr[sel]))

    bright = base & (mag < 20.5)
    sample = fr[bright] if np.sum(bright) >= 10 else fr[base]
    if len(sample) == 0:
        return np.zeros(len(fr), dtype=bool), 2.0
    hist, edges = np.histogram(sample, bins=np.arange(1.0, 4.0, 0.02))
    idx_peak = int(np.argmax(np.convolve(hist, np.ones(5), "same")))
    mode = float(edges[idx_peak] + 0.01)
    local = local_star_size(fr, x, y, bright, mode)
    return base & (np.abs(fr - local) < 0.12), mode


def _fourier_shift_stamps(
    stamps: np.ndarray,
    dx: np.ndarray,
    dy: np.ndarray,
) -> np.ndarray:
    """Shift a stack of stamps ``(N, P, P)`` by ``(dx, dy)`` via FFT phase."""
    p_size = stamps.shape[-1]
    ky = 2.0 * np.pi * np.fft.fftfreq(p_size)[None, :, None]
    kx = 2.0 * np.pi * np.fft.rfftfreq(p_size)[None, None, :]
    phase = np.exp(-1j * (kx * dx[:, None, None] + ky * dy[:, None, None]))
    return np.fft.irfft2(np.fft.rfft2(stamps) * phase, s=(p_size, p_size))


def psf_fwhm_pix(psf: np.ndarray) -> float:
    """Measure azimuthally averaged FWHM [pix] of a centred PSF stamp."""
    p_size = psf.shape[0]
    yy, xx = np.mgrid[:p_size, :p_size] - (p_size - 1) / 2.0
    rad = np.hypot(xx, yy).ravel()
    order = np.argsort(rad)
    rad, val = rad[order], psf.ravel()[order]
    rbins = np.arange(0.0, p_size // 2, 0.5)
    prof = np.array(
        [
            val[(rad >= a) & (rad < a + 0.5)].mean()
            if ((rad >= a) & (rad < a + 0.5)).any()
            else np.nan
            for a in rbins
        ]
    )
    finite = np.isfinite(prof)
    if not finite.any():
        return 3.5
    prof = np.interp(rbins, rbins[finite], prof[finite])
    half = prof[0] * 0.5
    below = np.flatnonzero(prof < half)
    if len(below) == 0 or below[0] == 0:
        return float(2.0 * rbins[-1])
    j = int(below[0])
    denom = max(float(prof[j - 1] - prof[j]), 1e-12)
    frac = 0.5 * (prof[j - 1] - half) / denom
    return float(2.0 * (rbins[j - 1] + 0.25 + frac))


def star_stamps(
    img: np.ndarray,
    ivar: np.ndarray,
    x_star: np.ndarray,
    y_star: np.ndarray,
    psf_size: int = NPSF,
    r_norm: float = 12.0,
    r_sky: tuple[float, float] = (32.0, 40.0),
    return_clipped: bool = False,
    return_indices: bool = False,
) -> tuple[np.ndarray, ...]:
    """Cut out stars, centred and of unit flux.

    Stars are shifted so their r-band catalogue coordinates land on the stamp
    centre ``(psf_size - 1) / 2``. Each star's local sky pedestal is estimated
    in an outer annulus ``r_sky`` (default ``32-40 px``, 5.9-7.4 arcsec,
    outside broad Moffat PSF wings) when the image is large enough, falling
    back to the stamp perimeter on small cutouts. Using this identical
    estimator in all six bands (r included) absorbs any band-to-band
    astrometric offset into the PSF.

    Parameters
    ----------
    img, ivar : numpy.ndarray
        Calibrated 2D image and inverse-variance map.
    x_star, y_star : numpy.ndarray
        0-indexed r-band pixel positions of selected PSF stars.
    psf_size : int, optional
        Odd PSF stamp side in pixels, default ``41``.
    r_norm : float, optional
        Per-star relative normalization radius in pixels, default ``12.0``.
    r_sky : tuple of (float, float), optional
        Inner and outer radii in pixels for per-star sky subtraction,
        default ``(32.0, 40.0)``.
    return_clipped : bool, optional
        If ``True``, append a boolean mask of stars whose core inverse
        variance dropped relative to their outer ring (cosmic-ray clipped
        cores in sky-weight coadds), default ``False``.

    Returns
    -------
    tuple of numpy.ndarray
        ``(stamps, x, y, snr)`` (or ``(stamps, x, y, snr, clipped)`` when
        ``return_clipped=True``) of the stars that have every pixel, a finite
        sky ring, and a positive flux; ``snr`` is that of the flux within
        ``r_norm``.

    """
    height, width = img.shape
    half = psf_size // 2 + 2
    outer_half = int(np.ceil(r_sky[1]))
    use_outer = (
        outer_half > half
        and min(height, width) >= 2 * (outer_half + 4) + 1
    )
    cut_half = outer_half if use_outer else half

    xs_in = np.asarray(x_star, dtype=np.float64)
    ys_in = np.asarray(y_star, dtype=np.float64)
    finite = np.isfinite(xs_in) & np.isfinite(ys_in)
    idx_in = np.flatnonzero(finite)
    xs_in, ys_in = xs_in[finite], ys_in[finite]
    ix = np.round(xs_in).astype(int)
    iy = np.round(ys_in).astype(int)
    ok = (
        (ix > cut_half)
        & (ix < width - cut_half - 1)
        & (iy > cut_half)
        & (iy < height - cut_half - 1)
    )
    idx_ok = idx_in[ok]
    ix, iy = ix[ok], iy[ok]
    xs, ys = xs_in[ok], ys_in[ok]
    if len(ix) == 0:
        empty = np.empty((0, psf_size, psf_size), dtype=np.float64)
        e1 = np.empty(0, dtype=np.float64)
        out_empty: list[np.ndarray] = [empty, e1, e1, e1]
        if return_clipped:
            out_empty.append(np.empty(0, dtype=bool))
        if return_indices:
            out_empty.append(np.empty(0, dtype=np.int64))
        return tuple(out_empty)

    offsets = np.arange(-cut_half, cut_half + 1)
    big_stamps = img[
        iy[:, None, None] + offsets[None, :, None],
        ix[:, None, None] + offsets[None, None, :],
    ].astype(np.float64)
    big_ivar = ivar[
        iy[:, None, None] + offsets[None, :, None],
        ix[:, None, None] + offsets[None, None, :],
    ].astype(np.float64)
    big_good = big_ivar > 0.0

    yy_b, xx_b = np.mgrid[-cut_half : cut_half + 1, -cut_half : cut_half + 1]
    rr_b = np.hypot(xx_b, yy_b)
    if use_outer:
        ring = (rr_b > r_sky[0]) & (rr_b <= r_sky[1])
    else:
        ring = rr_b > half - 2
    # Clip outliers (neighbor stars in crowded fields) symmetrically from the
    # sky ring so Gaussian sky noise remains unbiased in low-SNR bands.
    ring_vals = np.where(ring[None] & big_good, big_stamps, np.nan).reshape(
        len(big_stamps), -1
    )
    has_ring = np.isfinite(ring_vals).any(axis=1)
    bkg = np.full(len(big_stamps), np.nan, dtype=np.float64)
    if has_ring.any():
        rv = ring_vals[has_ring]
        for _ in range(3):
            med = np.nanmedian(rv, axis=1, keepdims=True)
            sd = 1.4826 * np.nanmedian(np.abs(rv - med), axis=1, keepdims=True)
            rv = np.where(
                np.abs(rv - med) < 2.5 * np.maximum(sd, 1e-12),
                rv,
                np.nan,
            )
        bkg[has_ring] = np.nanmedian(rv, axis=1)
    pad = cut_half - half
    if pad > 0:
        stamps = big_stamps[:, pad:-pad, pad:-pad]
        good_v = big_good[:, pad:-pad, pad:-pad]
        ivar_v = big_ivar[:, pad:-pad, pad:-pad]
        rr = rr_b[pad:-pad, pad:-pad]
    else:
        stamps = big_stamps
        good_v = big_good
        ivar_v = big_ivar
        rr = rr_b

    stamps = stamps - np.nan_to_num(bkg)[:, None, None]
    stamps = _fourier_shift_stamps(
        np.nan_to_num(stamps),
        ix - xs,
        iy - ys,
    )[:, 2:-2, 2:-2]
    rr_crop = rr[2:-2, 2:-2]

    flux = (stamps * (rr_crop < r_norm)).sum(axis=(1, 2))
    clean = good_v.all(axis=(1, 2)) & np.isfinite(bkg) & (flux > 0.0)
    snr = flux[clean] * np.sqrt(
        ivar[iy[clean], ix[clean]] / (rr_crop < r_norm).sum()
    )
    # In sky-weight coadds (CFIS r, u), bright unclipped stars have flat weight
    # across their core while stars whose core was cosmic-ray masked in a sharp
    # exposure lose weight at the center. In Poisson-variance coadds (g, i, z),
    # bright stars have low core-to-ring weight ratios due to source Poisson
    # noise; checking the brightest quartile avoids false triggers from faint
    # stars and leaves Poisson coadds unflagged.
    cr_clipped = np.zeros(len(snr), dtype=bool)
    if len(snr) > PSF_STARS and rr.max() > 16.0:
        iv_c = ivar_v[clean]
        w_min = iv_c[:, rr <= 2.0].min(axis=1)
        w_out = np.median(iv_c[:, (rr > 14.0) & (rr <= 20.0)], axis=1)
        w_rat = w_min / w_out
        bright_q = snr >= np.percentile(snr, 75)
        if np.percentile(w_rat[bright_q], 90) > 0.95:
            cr_clipped = w_rat <= 0.85

    stamps = stamps[clean] / flux[clean, None, None]
    out_res: list[np.ndarray] = [stamps, xs[clean], ys[clean], snr]
    if return_clipped:
        out_res.append(cr_clipped)
    if return_indices:
        out_res.append(idx_ok[clean])
    return tuple(out_res)


def without_own_motion(stamps: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Shift each star of :func:`star_stamps` to where its neighbours lie.

    A star moves between the exposures of r, which give its position, and those
    of another band; stacked at their r positions, stars make the PSF too wide.
    The median offset of the ``PSF_STARS`` stars nearest to it stays in the PSF.
    """
    model = np.median(stamps, axis=0)
    grad_y, grad_x = np.gradient(model)
    basis = np.stack([model, -grad_x, -grad_y]).reshape(3, -1).T
    flux, *slope = np.linalg.lstsq(
        basis, stamps.reshape(len(stamps), -1).T, rcond=None
    )[0]
    offset = np.stack(slope, axis=1) / flux[:, None]
    at = np.column_stack([x, y])
    _, near = cKDTree(at).query(at, np.arange(1, min(PSF_STARS, len(x)) + 1))
    return _fourier_shift_stamps(
        stamps, *(np.median(offset[near], axis=1) - offset).T
    )


def stack_stars(stamps: np.ndarray, weight: np.ndarray) -> np.ndarray:
    """Clipped weighted mean of :func:`star_stamps`, of unit sum within the stamp."""
    size = stamps.shape[-1]
    rr = np.hypot(*(np.indices((size, size)) - size // 2))
    med = np.median(stamps, axis=0)
    sd = 1.4826 * np.median(np.abs(stamps - med), axis=0) + 1e-12
    wt = weight[:, None, None] * (np.abs(stamps - med) < 3.0 * sd)
    out = (stamps * wt).sum(axis=0) / np.maximum(wt.sum(axis=0), 1e-30)
    out = np.where(rr < size // 2 + 0.5, out, 0.0)
    return out / np.sum(out)


def typical_stars(stamps: np.ndarray) -> np.ndarray:
    """Which stamps do not stand out from the median of all."""
    dev = np.abs(stamps - np.median(stamps, axis=0)).sum(axis=(1, 2))
    dev_med = np.median(dev)
    dev_mad = 1.4826 * np.median(np.abs(dev - dev_med))
    return dev < dev_med + 3.0 * max(dev_mad, 1e-6)


class NoCleanStars(ValueError):
    """No clean star lies on a band's covered pixels to measure its PSF."""


def nearest_star_psfs(
    img: np.ndarray,
    ivar: np.ndarray,
    x_star: np.ndarray,
    y_star: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """PSF of each cell of a coadd, the positions of the stars used, and how
    well the PSF gives their fluxes.

    Each of ``PSF_CELLS`` x ``PSF_CELLS`` cells (:func:`cell_index`) has the
    mean of the stars whose light in the band is above ``PSF_SNR``, or of the
    tile's brightest where fewer than ``PSF_STARS`` are, weighed by their noise
    and by a Gaussian around the cell's middle, as wide as the ``PSF_NEAR``-th
    nearest star is away.

    Parameters
    ----------
    img, ivar, x_star, y_star
        As for :func:`star_stamps`.

    Returns
    -------
    tuple of numpy.ndarray
        ``(psf, x, y, scatter)`` with ``psf`` shaped
        ``(PSF_CELLS**2, NPSF, NPSF)``; ``scatter`` is the relative scatter,
        beyond the noise, of the flux that each star's cell PSF fits to it over
        the flux in the aperture of :func:`star_stamps`.

    """
    stamps, x, y, snr, clipped = star_stamps(
        img, ivar, x_star, y_star, return_clipped=True
    )
    if len(stamps) == 0:
        raise NoCleanStars("No clean stars available to construct empirical PSF")
    bright = snr >= min(PSF_SNR, *np.sort(snr)[-PSF_STARS:])
    stamps, x, y, snr, clipped = (
        stamps[bright],
        x[bright],
        y[bright],
        snr[bright],
        clipped[bright],
    )
    stamps = without_own_motion(stamps, x, y)
    row, col = np.indices((PSF_CELLS, PSF_CELLS)).reshape(2, -1) + 0.5
    middles = np.column_stack([col, row]) * img.shape[::-1] / PSF_CELLS
    pool = np.flatnonzero(~clipped) if (~clipped).sum() >= PSF_STARS else np.arange(len(x))
    dist = cdist(middles, np.column_stack([x, y])[pool])
    nth = min(PSF_NEAR, len(pool)) - 1
    reach = np.partition(dist, nth, axis=1)[:, nth]
    psf = np.empty((len(middles), *stamps.shape[1:]), dtype=np.float32)
    for cell, (apart, scale) in enumerate(zip(dist, reach)):
        near = apart < 3.0 * scale
        own = stamps[pool[near]]
        weight = np.exp(-0.5 * (apart[near] / scale) ** 2) / (
            snr[pool[near]] ** -2.0 + PSF_STAR_SPREAD**2
        )
        typical = typical_stars(own)
        psf[cell] = stack_stars(own[typical], weight[typical])

    use = snr >= min(100.0, *np.sort(snr)[-PSF_STARS:])
    if (use & ~clipped).sum() >= PSF_STARS:
        use = use & ~clipped
    own = psf[cell_index(x[use], y[use], img.shape)]
    ratio = (stamps[use] * own).sum(axis=(1, 2)) / (own**2).sum(axis=(1, 2))
    spread = 1.4826 * np.median(np.abs(ratio / np.median(ratio) - 1.0))
    noise = np.median(1.0 / snr[use])
    return psf, x, y, float(np.sqrt(max(spread**2 - noise**2, 0.0)))


def psf_star_scatter(
    img: np.ndarray,
    ivar: np.ndarray,
    x_star: np.ndarray,
    y_star: np.ndarray,
    psf: np.ndarray,
    star_psf_index: np.ndarray,
) -> float:
    """Excess relative PSF-flux scatter of bright unclipped stars against ``psf``.

    Uses the same estimator as :func:`nearest_star_psfs`, indexed by each
    star's own PSF stamp ``psf[star_psf_index]``. Returns ``0.0`` if no clean
    stars lie on covered pixels.
    """
    stamps, _, _, snr, clipped, kept = star_stamps(
        img, ivar, x_star, y_star, return_clipped=True, return_indices=True
    )
    if len(stamps) == 0:
        return 0.0
    use = snr >= min(100.0, *np.sort(snr)[-PSF_STARS:])
    if (use & ~clipped).sum() >= PSF_STARS:
        use = use & ~clipped
    own = np.asarray(
        psf[np.asarray(star_psf_index, dtype=np.int64)[kept[use]]],
        dtype=np.float64,
    )
    # Match star_stamps' r_norm=12 aperture normalization so seeing variation
    # in f(<12 px) across the tile does not masquerade as PSF error.
    half = own.shape[-1] // 2
    yy, xx = np.mgrid[-half : half + 1, -half : half + 1]
    in_norm = np.hypot(xx, yy) < 12.0
    own_norm = own[:, in_norm].sum(axis=1)
    own = own / np.maximum(own_norm[:, None, None], 1e-30)
    ratio = (stamps[use] * own).sum(axis=(1, 2)) / np.maximum(
        (own**2).sum(axis=(1, 2)), 1e-30
    )
    med = float(np.median(ratio))
    if not np.isfinite(med) or med <= 0.0:
        return 0.0
    spread = 1.4826 * np.median(np.abs(ratio / med - 1.0))
    noise = np.median(1.0 / snr[use])
    return float(np.sqrt(max(spread**2 - noise**2, 0.0)))


def psf_wing_correction(
    img: np.ndarray,
    ivar: np.ndarray,
    x_star: np.ndarray,
    y_star: np.ndarray,
    psf_size: int = NPSF,
    r_wing: float = 35.0,
    r_sky: tuple[float, float] = (36.0, 43.0),
) -> float:
    """Measure self-contained PSF wing factor outside the truncated PSF stamp.

    Median-stacks clean tile stars in ``(2*half + 1)^2`` cutouts to measure
    the flux fraction lying between ``r = psf_size // 2 + 0.5`` (20.5 px) and
    ``r_wing`` (35 px = 6.5 arcsec) relative to outer sky ``r_sky``. Restores
    seeing-independent total AB fluxes across heterogeneous UNIONS cameras
    without external photometric catalogues.

    Parameters
    ----------
    img, ivar : numpy.ndarray
        Calibrated 2D image and inverse-variance map.
    x_star, y_star : numpy.ndarray
        0-indexed pixel positions of selected PSF stars.
    psf_size : int, optional
        Odd PSF stamp side in pixels, default ``41``.
    r_wing : float, optional
        Outer total-flux integration radius in pixels, default ``35.0``.
    r_sky : tuple of (float, float), optional
        Outer sky annulus in pixels, default ``(36.0, 43.0)``.

    Returns
    -------
    float
        Multiplicative aperture correction clamped to ``[1.0, 1.15]``.

    """
    height, width = img.shape
    half = int(np.ceil(r_sky[1]))
    if min(height, width) < 2 * (half + 4) + 1:
        return 1.0

    yy, xx = np.mgrid[-half : half + 1, -half : half + 1]
    rr = np.hypot(xx, yy)
    ann = (rr > r_sky[0]) & (rr <= r_sky[1])
    ap_core = rr < (psf_size // 2 + 0.5)
    ap_wing = rr <= r_wing
    ap_norm = rr <= 12.0

    ix = np.round(x_star).astype(int)
    iy = np.round(y_star).astype(int)
    ok = (
        (ix > half + 1)
        & (ix < width - half - 2)
        & (iy > half + 1)
        & (iy < height - half - 2)
    )
    stamps = []
    for x0, y0 in zip(ix[ok], iy[ok]):
        sub = img[
            y0 - half : y0 + half + 1, x0 - half : x0 + half + 1
        ].astype(np.float64)
        w = ivar[y0 - half : y0 + half + 1, x0 - half : x0 + half + 1]
        if (w <= 0.0).mean() > 0.05:
            continue
        sky = float(np.median(sub[ann]))
        if not np.isfinite(sky):
            continue
        sub = sub - sky
        fnorm = float(sub[ap_norm].sum())
        peak = float(sub[half, half])
        if not np.isfinite(fnorm) or fnorm <= 0.0 or peak <= 0.0:
            continue
        if np.percentile(sub[rr > 12.0], 98) > 0.15 * peak:
            continue
        stamps.append(sub / fnorm)

    if len(stamps) < 10:
        return 1.0

    stack = np.median(np.asarray(stamps, dtype=np.float32), axis=0)
    stack = stack - float(np.median(stack[ann]))
    f_core = float(stack[ap_core].sum())
    f_wing = float(stack[ap_wing].sum())
    if not np.isfinite(f_core) or f_core <= 0.0 or not np.isfinite(f_wing):
        return 1.0
    return float(np.clip(f_wing / f_core, 1.0, 1.15))


def cell_index(
    x_pix: np.ndarray,
    y_pix: np.ndarray,
    shape: tuple[int, int],
    cells: np.ndarray = STAR_PSF_CELLS,
) -> np.ndarray:
    """What ``cells``, a map over an image of ``shape``, holds at each ``(x, y)``."""
    row, col = (
        np.clip((at / side * n).astype(int), 0, n - 1)
        for at, side, n in zip((y_pix, x_pix), shape, cells.shape)
    )
    return cells[row, col]


def lookup_ebv(
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    dust_map_path: str | Path,
    scale: float = 1.0,
) -> np.ndarray:
    """Query a HEALPix FITS dust map for ``E(B-V)`` at ``(ra, dec)``.

    Uses ``hpgeom`` (with ``healpy`` fallback) and bilinear interpolation,
    transforming ICRS to Galactic coordinates automatically when the FITS
    header declares ``COORDSYS = 'G'``. Memory-maps the FITS file and reads
    only the queried pixels before converting to ``float64``.

    Parameters
    ----------
    ra_deg, dec_deg : numpy.ndarray
        ICRS sky coordinates in degrees.
    dust_map_path : path-like
        Path to a HEALPix FITS map (e.g. ``sfd_ebv.fits``).
    scale : float, optional
        Multiplicative recalibration factor (e.g. ``1.0`` or ``0.86``),
        default is ``1.0``.

    Returns
    -------
    numpy.ndarray
        ``scale * E(B-V)`` array (float32) aligned with ``ra_deg``.

    """
    ra = np.asarray(ra_deg, dtype=np.float64)
    dec = np.asarray(dec_deg, dtype=np.float64)
    if ra.size == 0:
        return np.empty(ra.shape, dtype=np.float32)

    with fits.open(dust_map_path, memmap=True) as hdul:
        hdu = hdul[1] if hdul[0].data is None else hdul[0]
        hdr = hdu.header
        nside = int(hdr["NSIDE"])
        nest = (
            str(hdr.get("ORDERING") or "RING")
            .strip()
            .upper()
            .startswith("NEST")
        )
        coordsys = str(hdr.get("COORDSYS") or "G").strip().upper()
        if coordsys.startswith("G"):
            coord = SkyCoord(ra=ra, dec=dec, unit="deg", frame="icrs")
            lon = coord.galactic.l.deg
            lat = coord.galactic.b.deg
        else:
            lon, lat = ra, dec

        try:
            import hpgeom

            pix, weights = hpgeom.get_interpolation_weights(
                nside,
                lon,
                lat,
                nest=nest,
                lonlat=True,
            )
            if hdu.data.dtype.names:
                col_name = hdu.data.dtype.names[0]
                col = hdu.columns[0]
                if col.bscale is None and col.bzero is None and col.null is None:
                    raw = np.ndarray.view(hdu.data, np.ndarray)[col_name]
                else:
                    raw = hdu.data[col_name]
            else:
                raw = hdu.data
            if raw.ndim == 2:
                row_len = raw.shape[1]
                vals = np.asarray(
                    raw[pix // row_len, pix % row_len],
                    dtype=np.float64,
                )
            elif raw.ndim == 1:
                vals = np.asarray(raw[pix], dtype=np.float64)
            else:
                vals = np.asarray(raw.ravel()[pix], dtype=np.float64)
            ebv = np.sum(vals * weights, axis=-1)
        except ImportError:
            import healpy as hp

            if hdu.data.dtype.names:
                values = np.asarray(
                    hdu.data[hdu.data.dtype.names[0]],
                    dtype=np.float64,
                ).ravel()
            else:
                values = np.asarray(hdu.data, dtype=np.float64).ravel()
            ebv = hp.get_interp_val(values, lon, lat, nest=nest, lonlat=True)

    return (scale * ebv).astype(np.float32)


def extinction_per_band(
    ebv: np.ndarray,
    bands: Iterable[str] = BANDS,
) -> dict[str, np.ndarray]:
    """Multiply ``E(B-V)`` by the PhotoPipe bandpass coefficients ``A_b``."""
    ebv_f32 = np.asarray(ebv, dtype=np.float32)
    return {
        b: (ebv_f32 * np.float32(EXT_COEFF[b])).astype(np.float32)
        for b in bands
    }
