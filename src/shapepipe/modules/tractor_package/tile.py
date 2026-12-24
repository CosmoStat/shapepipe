"""MULTI-BAND TILE I/O, CALIBRATION, EMPIRICAL PSF, AND DUST LOOKUP.

Loads UNIONS multi-band coadds on the shared 10,000 x 10,000 TAN grid
(``u, g, r, i, z, z2``), verifies pixel-grid alignment, subtracts a smooth
mesh background, rescales inverse variance to measured correlated sky noise,
stacks an empirical pixel PSF per tile cell at the r-band positions across all
bands uniformly, and queries HEALPix Galactic dust maps for ``E(B-V)``.

"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
import threading
import uuid
from pathlib import Path
from typing import Iterable

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import median_filter

from shapepipe.utilities.hsc import wishes_z_names

from .constants import BANDS, EXT_COEFF, NPSF, PIX_SCALE

HSC_BAD_PLANES: tuple[str, ...] = (
    "BAD",
    "SAT",
    "NO_DATA",
    "CR",
    "UNMASKEDNAN",
    "SUSPECT",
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
            out = Path(str(run_root).strip()) / "output"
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
            + ". To measure fewer bands, list fewer (tractor.bands)."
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
            img = np.asarray(hdul[1].data, dtype=np.float32)
            mask = hdul[2].data
            var = np.asarray(hdul[3].data, dtype=np.float32)
            bad = np.zeros(mask.shape, dtype=bool)
            for plane in HSC_BAD_PLANES:
                bit = hdul[2].header.get("MP_" + plane)
                if bit is not None:
                    bad |= (mask & (1 << int(bit))) != 0
            iv = np.where(
                np.isfinite(var) & (var > 0.0) & (~bad) & np.isfinite(img),
                1.0 / np.maximum(var, 1e-30),
                0.0,
            ).astype(np.float32)
        else:
            idx = 0 if hdul[0].data is not None else 1
            hdr = hdul[idx].header.copy()
            img = np.asarray(hdul[idx].data, dtype=np.float32)
            iv = None

    if kind != "hsc" and weight_path is not None:
        iv = read_weight_map(weight_path)
        iv[~np.isfinite(iv) | (iv < 0.0)] = 0.0

    good = np.isfinite(img) & (img != 0.0)
    img = np.where(good, img, 0.0).astype(np.float32)
    if iv is not None:
        iv = np.where(good, iv, 0.0).astype(np.float32)
    return img, iv, hdr, good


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
_MESH_STATS_LOCK = threading.Lock()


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


_CLEAR_NUMBA = None
_SUB_BKG_BLOCK_NUMBA = None
_TILE_KERNEL_LOCK = threading.Lock()


def _get_tile_kernels():
    """Compile (once, thread-safely) nogil Numba kernels for sky masking & subtraction."""
    global _CLEAR_NUMBA, _SUB_BKG_BLOCK_NUMBA
    if _CLEAR_NUMBA is not None and _SUB_BKG_BLOCK_NUMBA is not None:
        return _CLEAR_NUMBA, _SUB_BKG_BLOCK_NUMBA
    with _TILE_KERNEL_LOCK:
        if _CLEAR_NUMBA is not None and _SUB_BKG_BLOCK_NUMBA is not None:
            return _CLEAR_NUMBA, _SUB_BKG_BLOCK_NUMBA
        from numba import njit

        use_cache = bool(
            os.environ.get("NUMBA_CACHE_DIR")
            or os.access(os.path.dirname(os.path.abspath(__file__)), os.W_OK)
        )

        @njit(nogil=True, cache=use_cache)
        def _clear_disks_kernel(height, width, xs, ys, rs):
            clear = np.ones((height, width), dtype=np.bool_)
            for k in range(xs.shape[0]):
                x0 = xs[k]
                y0 = ys[k]
                r = rs[k]
                r2 = r * r
                r_lo = int(y0 - r)
                if r_lo < 0:
                    r_lo = 0
                r_hi = int(y0 + r) + 2
                if r_hi > height:
                    r_hi = height
                c_lo = int(x0 - r)
                if c_lo < 0:
                    c_lo = 0
                c_hi = int(x0 + r) + 2
                if c_hi > width:
                    c_hi = width
                for row in range(r_lo, r_hi):
                    dy2 = (row - y0) * (row - y0)
                    for col in range(c_lo, c_hi):
                        dx = col - x0
                        if dx * dx + dy2 <= r2:
                            clear[row, col] = False
            return clear

        @njit(nogil=True, cache=use_cache)
        def _sub_bkg_and_gblk_kernel(img_in, img_out, good, sky, bkg, nblock):
            oh, ow = img_in.shape
            gh, gw = bkg.shape
            bh = oh // nblock
            bw = ow // nblock
            gblk = np.ones((bh, bw), dtype=np.bool_)

            y0 = np.empty(oh, dtype=np.int32)
            y1 = np.empty(oh, dtype=np.int32)
            fy = np.empty(oh, dtype=np.float64)
            sy_step = (gh - 1) / (oh - 1) if oh > 1 else 0.0
            for y in range(oh):
                gy = (
                    np.float32(gh - 1)
                    if (oh > 1 and y == oh - 1)
                    else np.float32(y * sy_step)
                )
                yi = int(gy)
                if yi >= gh - 1:
                    yi = gh - 1
                    y1i = gh - 1
                else:
                    y1i = yi + 1
                y0[y] = yi
                y1[y] = y1i
                fy[y] = np.float64(gy) - np.float64(yi)

            x0 = np.empty(ow, dtype=np.int32)
            x1 = np.empty(ow, dtype=np.int32)
            fx = np.empty(ow, dtype=np.float64)
            sx_step = (gw - 1) / (ow - 1) if ow > 1 else 0.0
            for x in range(ow):
                gx = (
                    np.float32(gw - 1)
                    if (ow > 1 and x == ow - 1)
                    else np.float32(x * sx_step)
                )
                xi = int(gx)
                if xi >= gw - 1:
                    xi = gw - 1
                    x1i = gw - 1
                else:
                    x1i = xi + 1
                x0[x] = xi
                x1[x] = x1i
                fx[x] = np.float64(gx) - np.float64(xi)

            hh = bh * nblock
            ww = bw * nblock
            row_bkg = np.empty(gw, dtype=np.float64)
            for y in range(oh):
                yi0 = y0[y]
                yi1 = y1[y]
                fyi = fy[y]
                omfy = 1.0 - fyi
                for gx_i in range(gw):
                    row_bkg[gx_i] = (
                        np.float64(bkg[yi0, gx_i]) * omfy
                        + np.float64(bkg[yi1, gx_i]) * fyi
                    )
                in_bh = y < hh
                by = y // nblock
                for x in range(ow):
                    if good[y, x]:
                        xi0 = x0[x]
                        xi1 = x1[x]
                        fxi = fx[x]
                        bg = np.float32(
                            row_bkg[xi0] * (1.0 - fxi) + row_bkg[xi1] * fxi
                        )
                        v = np.float32(img_in[y, x]) - bg
                    else:
                        v = np.float32(0.0)
                    img_out[y, x] = v
                    if in_bh and x < ww and not sky[y, x]:
                        gblk[by, x // nblock] = False
            return gblk

        _clear_disks_kernel(
            4, 4,
            np.zeros(1, dtype=np.float64),
            np.zeros(1, dtype=np.float64),
            np.ones(1, dtype=np.float64),
        )
        _d32 = np.zeros((5, 5), dtype=np.float32)
        _db = np.ones((5, 5), dtype=np.bool_)
        _sub_bkg_and_gblk_kernel(
            _d32, _d32.copy(), _db, _db, np.zeros((2, 2), dtype=np.float32), 5
        )
        _CLEAR_NUMBA = _clear_disks_kernel
        _SUB_BKG_BLOCK_NUMBA = _sub_bkg_and_gblk_kernel
        return _CLEAR_NUMBA, _SUB_BKG_BLOCK_NUMBA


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
    x_arr = np.asarray(x, dtype=np.float64)
    y_arr = np.asarray(y, dtype=np.float64)
    size = np.nan_to_num(5.0 * np.asarray(flux_radius, dtype=np.float64), nan=10.0)
    size += 5.0 * np.nan_to_num(
        np.clip(22.0 - np.asarray(mag, dtype=np.float64), 0.0, None)
    )
    size = np.clip(size, 5.0, 80.0)
    near = (
        (x_arr > -80.0)
        & (x_arr < width + 80.0)
        & (y_arr > -80.0)
        & (y_arr < height + 80.0)
    )
    clear_kernel, _ = _get_tile_kernels()
    return clear_kernel(
        int(height),
        int(width),
        np.ascontiguousarray(x_arr[near], dtype=np.float64),
        np.ascontiguousarray(y_arr[near], dtype=np.float64),
        np.ascontiguousarray(size[near], dtype=np.float64),
    )


def calibrate_band(
    img: np.ndarray,
    ivar: np.ndarray | None,
    good: np.ndarray,
    cell: int = 200,
    inplace: bool = False,
    clear: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, dict[str, float | str]]:
    """Subtract smooth mesh background and rescale inverse variance.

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
        2D boolean mask of usable pixels.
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
    bkg = np.ascontiguousarray(
        median_filter(_fill_nan(med), size=3), dtype=np.float32
    )
    info: dict[str, float | str] = {
        "bkg_med": float(np.nanmedian(med)),
        "sky_sigma": float(np.nanmedian(sig)),
    }

    nblock = 5
    _, sub_block_kernel = _get_tile_kernels()
    img_in = np.ascontiguousarray(img, dtype=np.float32)
    img_sub = (
        img
        if (inplace and img.dtype == np.float32 and img.flags.c_contiguous)
        else np.empty(img.shape, dtype=np.float32)
    )
    gblk = sub_block_kernel(
        img_in,
        img_sub,
        np.ascontiguousarray(good, dtype=np.bool_),
        np.ascontiguousarray(sky, dtype=np.bool_),
        bkg,
        nblock,
    )
    hh = (img_sub.shape[0] // nblock) * nblock
    ww = (img_sub.shape[1] // nblock) * nblock
    blk = (
        img_sub[:hh, :ww]
        .reshape(hh // nblock, nblock, ww // nblock, nblock)
        .sum(axis=(1, 3))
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


def select_stars(
    mag_auto: np.ndarray,
    flux_radius: np.ndarray,
    flags: np.ndarray,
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
    return base & (np.abs(fr - mode) < 0.12), mode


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
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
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

    Returns
    -------
    tuple of numpy.ndarray
        ``(stamps, x, y, snr)`` of the stars that have every pixel and a
        positive flux; ``snr`` is that of the flux within ``r_norm``.

    """
    height, width = img.shape
    half = psf_size // 2 + 2
    outer_half = int(np.ceil(r_sky[1]))
    use_outer = (
        outer_half > half
        and min(height, width) >= 2 * (outer_half + 4) + 1
    )
    cut_half = outer_half if use_outer else half

    ix = np.round(x_star).astype(int)
    iy = np.round(y_star).astype(int)
    ok = (
        (ix > cut_half)
        & (ix < width - cut_half - 1)
        & (iy > cut_half)
        & (iy < height - cut_half - 1)
    )
    ix, iy = ix[ok], iy[ok]
    xs, ys = np.asarray(x_star)[ok], np.asarray(y_star)[ok]

    offsets = np.arange(-cut_half, cut_half + 1)
    big_stamps = img[
        iy[:, None, None] + offsets[None, :, None],
        ix[:, None, None] + offsets[None, None, :],
    ].astype(np.float64)
    big_good = (
        ivar[
            iy[:, None, None] + offsets[None, :, None],
            ix[:, None, None] + offsets[None, None, :],
        ]
        > 0.0
    )

    yy_b, xx_b = np.mgrid[-cut_half : cut_half + 1, -cut_half : cut_half + 1]
    rr_b = np.hypot(xx_b, yy_b)
    if use_outer:
        ring = (rr_b > r_sky[0]) & (rr_b <= r_sky[1])
    else:
        ring = rr_b > half - 2
    bkg = np.nanmedian(
        np.where(ring[None] & big_good, big_stamps, np.nan).reshape(
            len(big_stamps), -1
        ),
        axis=1,
    )
    pad = cut_half - half
    if pad > 0:
        stamps = big_stamps[:, pad:-pad, pad:-pad]
        good_v = big_good[:, pad:-pad, pad:-pad]
        rr = rr_b[pad:-pad, pad:-pad]
    else:
        stamps = big_stamps
        good_v = big_good
        rr = rr_b

    stamps = stamps - np.nan_to_num(bkg)[:, None, None]
    stamps = _fourier_shift_stamps(
        np.nan_to_num(stamps),
        ix - xs,
        iy - ys,
    )[:, 2:-2, 2:-2]
    rr_crop = rr[2:-2, 2:-2]

    flux = (stamps * (rr_crop < r_norm)).sum(axis=(1, 2))
    clean = good_v.all(axis=(1, 2)) & (flux > 0.0)
    snr = flux[clean] * np.sqrt(
        ivar[iy[clean], ix[clean]] / (rr_crop < r_norm).sum()
    )
    stamps = stamps[clean] / flux[clean, None, None]
    return stamps, xs[clean], ys[clean], snr


def stack_stars(stamps: np.ndarray) -> np.ndarray:
    """Clipped mean of :func:`star_stamps`, of unit sum within the stamp."""
    size = stamps.shape[-1]
    rr = np.hypot(*(np.indices((size, size)) - size // 2))
    med = np.median(stamps, axis=0)
    sd = 1.4826 * np.median(np.abs(stamps - med), axis=0) + 1e-12
    wt = np.abs(stamps - med) < 3.0 * sd
    out = (stamps * wt).sum(axis=0) / np.maximum(wt.sum(axis=0), 1)
    out = np.where(rr < size // 2 + 0.5, out, 0.0)
    return out / np.sum(out)


def typical_stars(stamps: np.ndarray) -> np.ndarray:
    """Which stamps do not stand out from the median of all."""
    dev = np.abs(stamps - np.median(stamps, axis=0)).sum(axis=(1, 2))
    dev_med = np.median(dev)
    dev_mad = 1.4826 * np.median(np.abs(dev - dev_med))
    return dev < dev_med + 3.0 * max(dev_mad, 1e-6)


def build_empirical_psf(
    img: np.ndarray,
    ivar: np.ndarray,
    x_star: np.ndarray,
    y_star: np.ndarray,
    ncell: int = 5,
    min_stars: int = 12,
    psf_size: int = NPSF,
    r_norm: float = 12.0,
    r_sky: tuple[float, float] = (32.0, 40.0),
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Stack an empirical pixel PSF per tile cell at r-band star positions.

    Parameters
    ----------
    img, ivar, x_star, y_star, psf_size, r_norm, r_sky
        As for :func:`star_stamps`.
    ncell : int, optional
        Grid divisions per tile axis (``ncell**2`` cells), default ``5``.
    min_stars : int, optional
        Minimum stars required to build a cell-specific PSF, default ``12``.

    Returns
    -------
    tuple of numpy.ndarray
        ``(psf, n_stars_per_cell, fwhm_arcsec)`` with ``psf`` shaped
        ``(ncell**2, psf_size, psf_size)`` float32.

    """
    stamps, xs, ys, _ = star_stamps(
        img, ivar, x_star, y_star, psf_size, r_norm, r_sky
    )
    if len(stamps) == 0:
        raise ValueError("No clean stars available to construct empirical PSF")

    keep = typical_stars(stamps)
    if np.sum(keep) >= 5:
        stamps, xs, ys = stamps[keep], xs[keep], ys[keep]
    cid = cell_index(xs, ys, img.shape, ncell)

    all_psf = stack_stars(stamps)
    n_cells = ncell * ncell
    psf = np.zeros((n_cells, psf_size, psf_size), dtype=np.float32)
    n_per_cell = np.bincount(cid, minlength=n_cells)
    for c_idx in range(n_cells):
        psf[c_idx] = (
            stack_stars(stamps[cid == c_idx])
            if n_per_cell[c_idx] >= min_stars
            else all_psf
        )
    fwhm_arcsec = np.array(
        [psf_fwhm_pix(p) * PIX_SCALE for p in psf],
        dtype=np.float64,
    )
    return psf, n_per_cell, fwhm_arcsec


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
    ncell: int = 5,
) -> np.ndarray:
    """Assign each ``(x, y)`` pixel position to a flat ``ncell x ncell`` id."""
    height, width = shape
    cx = np.clip((x_pix / width * ncell).astype(int), 0, ncell - 1)
    cy = np.clip((y_pix / height * ncell).astype(int), 0, ncell - 1)
    return cy * ncell + cx


def lookup_ebv(
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    dust_map_path: str | Path,
    scale: float = 1.0,
) -> np.ndarray:
    """Query a HEALPix FITS dust map for ``E(B-V)`` at ``(ra, dec)``.

    Uses ``hpgeom`` (with ``healpy`` fallback) and bilinear interpolation,
    transforming ICRS to Galactic coordinates automatically when the FITS
    header declares ``COORDSYS = 'G'``.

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
    with fits.open(dust_map_path, memmap=False) as hdul:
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
        if hdu.data.dtype.names:
            values = np.asarray(
                hdu.data[hdu.data.dtype.names[0]],
                dtype=np.float64,
            ).ravel()
        else:
            values = np.asarray(hdu.data, dtype=np.float64).ravel()

    ra = np.asarray(ra_deg, dtype=np.float64)
    dec = np.asarray(dec_deg, dtype=np.float64)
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
        ebv = np.sum(values[pix] * weights, axis=-1)
    except ImportError:
        import healpy as hp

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
