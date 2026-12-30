"""R-band coaddition from ShapePipe's own corrected and masked exposures.

Stacks the single-CCD exposure images (readout-pickup and serial-CTI
corrected) with weightmask's inverse-variance weight maps onto the
standard UNIONS 10,000 x 10,000 TAN tile grid using Lanczos-3 resampling
and per-CCD mesh sky subtraction.
"""

from __future__ import annotations

import math
import time
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from numba import njit, prange

from shapepipe.modules.ngmix_package.ngmix import ExposureWCSLog
from shapepipe.modules.tractor_package.tile import SATURATED, parse_tile_id, tile_name_dash
from shapepipe.pipeline.exp_utils import get_exp_output_dirs
from shapepipe.utilities import detection

# Standard MegaPipe / UNIONS r-band TAN tile grid.
CFIS_PIXEL_SCALE_DEG: float = 5.160234650248e-5
CFIS_TILE_SIZE: int = 10000
COADD_ZEROPOINT: float = 30.0
WCS_GRID_STEP: int = 32
SKY_MESH_DEFAULT: int = 256
SKY_FILTER_DEFAULT: int = 3


def cfis_tile_header(
    tile_id: str | float | tuple[int, int],
    *,
    shape: tuple[int, int] = (CFIS_TILE_SIZE, CFIS_TILE_SIZE),
    zp: float = COADD_ZEROPOINT,
) -> fits.Header:
    """Return the standard UNIONS TAN FITS header for ``tile_id``."""
    xxx, yyy = parse_tile_id(tile_id)
    dec = (yyy - 180) * 0.5
    ra = xxx * 0.5 / math.cos(math.radians(dec))
    ny, nx = int(shape[0]), int(shape[1])
    return fits.Header([
        ("SIMPLE", True),
        ("BITPIX", -32),
        ("NAXIS", 2),
        ("NAXIS1", nx),
        ("NAXIS2", ny),
        ("EQUINOX", 2000.0),
        ("RADESYS", "ICRS"),
        ("CTYPE1", "RA---TAN"),
        ("CUNIT1", "deg"),
        ("CRVAL1", ra),
        ("CRPIX1", nx / 2.0),
        ("CD1_1", -CFIS_PIXEL_SCALE_DEG),
        ("CD1_2", 0.0),
        ("CTYPE2", "DEC--TAN"),
        ("CUNIT2", "deg"),
        ("CRVAL2", dec),
        ("CRPIX2", ny / 2.0),
        ("CD2_1", 0.0),
        ("CD2_2", CFIS_PIXEL_SCALE_DEG),
        ("PHOTZP", float(zp)),
        ("SATURATE", float(SATURATED["r"])),
    ])


def _dir_index(directories: list[str]) -> dict[str, Path]:
    """Map filename -> Path across exposure output directories."""
    index: dict[str, Path] = {}
    for directory in directories:
        path = Path(directory)
        if not path.is_dir():
            continue
        for entry in path.iterdir():
            if entry.is_file() or entry.is_symlink():
                index.setdefault(entry.name, entry)
    return index


def _ccd_fscale(header: fits.Header, zp_out: float = COADD_ZEROPOINT) -> float:
    """Return flux scale factor bringing a CCD to ``zp_out``."""
    if "FSCALE" in header:
        val = float(header["FSCALE"])
        if math.isfinite(val) and val > 0.0:
            return val
    if "PHOTZP" in header:
        zp = float(header["PHOTZP"])
        if math.isfinite(zp):
            return 10.0 ** (-0.4 * (zp - zp_out))
    return 1.0


def _ccd_tile_bbox(
    wcs_ccd: WCS,
    nx_ccd: int,
    ny_ccd: int,
    wcs_tile: WCS,
    nx_tile: int,
    ny_tile: int,
    margin: int = 4,
) -> tuple[int, int, int, int] | None:
    """Return ``(x0, x1, y0, y1)`` overlap on the tile grid, or ``None``."""
    xs = np.linspace(0.0, float(nx_ccd - 1), 5)
    ys = np.linspace(0.0, float(ny_ccd - 1), 5)
    pts = np.vstack([
        np.column_stack([xs, np.zeros_like(xs)]),
        np.column_stack([xs, np.full_like(xs, ny_ccd - 1.0)]),
        np.column_stack([np.zeros_like(ys), ys]),
        np.column_stack([np.full_like(ys, nx_ccd - 1.0), ys]),
    ])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ra, dec = wcs_ccd.all_pix2world(pts[:, 0], pts[:, 1], 0)
        tx, ty = wcs_tile.all_world2pix(ra, dec, 0)
    finite = np.isfinite(tx) & np.isfinite(ty)
    if not np.any(finite):
        return None
    x0 = max(0, int(math.floor(float(np.min(tx[finite])))) - margin)
    x1 = min(nx_tile, int(math.ceil(float(np.max(tx[finite])))) + margin + 1)
    y0 = max(0, int(math.floor(float(np.min(ty[finite])))) - margin)
    y1 = min(ny_tile, int(math.ceil(float(np.max(ty[finite])))) + margin + 1)
    if x1 <= x0 or y1 <= y0:
        return None
    return x0, x1, y0, y1


def _wcs_grid(
    wcs_tile: WCS,
    wcs_ccd: WCS,
    x0: int,
    x1: int,
    y0: int,
    y1: int,
    step: int = WCS_GRID_STEP,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate ``(x_ccd, y_ccd, |det J|)`` on a coarse grid covering the bbox."""
    ngx = (x1 - 1 - x0) // step + 2
    ngy = (y1 - 1 - y0) // step + 2
    gx = x0 + np.arange(ngx, dtype=np.float64) * step
    gy = y0 + np.arange(ngy, dtype=np.float64) * step
    xx, yy = np.meshgrid(gx, gy)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ra, dec = wcs_tile.all_pix2world(xx.ravel(), yy.ravel(), 0)
        cx, cy = wcs_ccd.all_world2pix(ra, dec, 0)
    cx = cx.reshape(ngy, ngx)
    cy = cy.reshape(ngy, ngx)
    # Local pixel-area ratio |det d(x_ccd, y_ccd) / d(x_tile, y_tile)|.
    dcx_dx = np.gradient(cx, step, axis=1)
    dcx_dy = np.gradient(cx, step, axis=0)
    dcy_dx = np.gradient(cy, step, axis=1)
    dcy_dy = np.gradient(cy, step, axis=0)
    jac = np.abs(dcx_dx * dcy_dy - dcx_dy * dcy_dx)
    return (
        np.ascontiguousarray(cx, dtype=np.float64),
        np.ascontiguousarray(cy, dtype=np.float64),
        np.ascontiguousarray(jac, dtype=np.float64),
    )


@njit(inline="always", fastmath=True)
def _lanczos3_1d(f: float):
    """Normalized 6-tap Lanczos-3 weights for fractional offset ``f`` in [0, 1)."""
    pi = math.pi
    w0 = 0.0
    w1 = 0.0
    w2 = 0.0
    w3 = 0.0
    w4 = 0.0
    w5 = 0.0
    for k in range(6):
        x = (k - 2) - f
        ax = abs(x)
        if ax < 1e-12:
            w = 1.0
        elif ax < 3.0:
            px = pi * x
            px3 = px / 3.0
            w = (math.sin(px) / px) * (math.sin(px3) / px3)
        else:
            w = 0.0
        if k == 0:
            w0 = w
        elif k == 1:
            w1 = w
        elif k == 2:
            w2 = w
        elif k == 3:
            w3 = w
        elif k == 4:
            w4 = w
        else:
            w5 = w
    inv_s = 1.0 / (w0 + w1 + w2 + w3 + w4 + w5)
    return (
        w0 * inv_s,
        w1 * inv_s,
        w2 * inv_s,
        w3 * inv_s,
        w4 * inv_s,
        w5 * inv_s,
    )


@njit(parallel=True, fastmath=True, cache=True)
def _resample_ccd_lanczos3(
    img: np.ndarray,
    wht: np.ndarray,
    grid_x: np.ndarray,
    grid_y: np.ndarray,
    grid_jac: np.ndarray,
    step: int,
    x0: int,
    y0: int,
    x1: int,
    y1: int,
    fscale: float,
    num: np.ndarray,
    den: np.ndarray,
) -> None:
    """Resample one sky-subtracted CCD into ``(num, den)`` with Lanczos-3.

    Pixels whose 6x6 Lanczos-3 footprint touches any masked pixel
    (``wht <= 0``) are skipped so satellite trails, cosmic rays, and
    saturated cores never ring into neighbouring pixels.
    """
    ny_ccd, nx_ccd = img.shape
    inv_step = 1.0 / float(step)
    for y in prange(y0, y1):
        dy_tot = y - y0
        gy_i = dy_tot // step
        ty = (dy_tot - gy_i * step) * inv_step
        omt_y = 1.0 - ty
        for x in range(x0, x1):
            dx_tot = x - x0
            gx_i = dx_tot // step
            tx = (dx_tot - gx_i * step) * inv_step
            omt_x = 1.0 - tx

            w00 = omt_y * omt_x
            w01 = omt_y * tx
            w10 = ty * omt_x
            w11 = ty * tx

            cx = (
                w00 * grid_x[gy_i, gx_i]
                + w01 * grid_x[gy_i, gx_i + 1]
                + w10 * grid_x[gy_i + 1, gx_i]
                + w11 * grid_x[gy_i + 1, gx_i + 1]
            )
            cy = (
                w00 * grid_y[gy_i, gx_i]
                + w01 * grid_y[gy_i, gx_i + 1]
                + w10 * grid_y[gy_i + 1, gx_i]
                + w11 * grid_y[gy_i + 1, gx_i + 1]
            )
            ix = int(math.floor(cx))
            iy = int(math.floor(cy))
            if ix < 2 or ix + 3 >= nx_ccd or iy < 2 or iy + 3 >= ny_ccd:
                continue

            # Strict 6x6 mask veto: no ringing from masked pixels.
            ok = True
            for j in range(6):
                ry = iy - 2 + j
                for i in range(6):
                    if wht[ry, ix - 2 + i] <= 0.0:
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                continue

            fx = cx - ix
            fy = cy - iy
            wx0, wx1, wx2, wx3, wx4, wx5 = _lanczos3_1d(fx)
            wy0, wy1, wy2, wy3, wy4, wy5 = _lanczos3_1d(fy)

            r0 = iy - 2
            c0 = ix - 2
            val = (
                wy0 * (
                    wx0 * img[r0, c0] + wx1 * img[r0, c0 + 1]
                    + wx2 * img[r0, c0 + 2] + wx3 * img[r0, c0 + 3]
                    + wx4 * img[r0, c0 + 4] + wx5 * img[r0, c0 + 5]
                )
                + wy1 * (
                    wx0 * img[r0 + 1, c0] + wx1 * img[r0 + 1, c0 + 1]
                    + wx2 * img[r0 + 1, c0 + 2] + wx3 * img[r0 + 1, c0 + 3]
                    + wx4 * img[r0 + 1, c0 + 4] + wx5 * img[r0 + 1, c0 + 5]
                )
                + wy2 * (
                    wx0 * img[r0 + 2, c0] + wx1 * img[r0 + 2, c0 + 1]
                    + wx2 * img[r0 + 2, c0 + 2] + wx3 * img[r0 + 2, c0 + 3]
                    + wx4 * img[r0 + 2, c0 + 4] + wx5 * img[r0 + 2, c0 + 5]
                )
                + wy3 * (
                    wx0 * img[r0 + 3, c0] + wx1 * img[r0 + 3, c0 + 1]
                    + wx2 * img[r0 + 3, c0 + 2] + wx3 * img[r0 + 3, c0 + 3]
                    + wx4 * img[r0 + 3, c0 + 4] + wx5 * img[r0 + 3, c0 + 5]
                )
                + wy4 * (
                    wx0 * img[r0 + 4, c0] + wx1 * img[r0 + 4, c0 + 1]
                    + wx2 * img[r0 + 4, c0 + 2] + wx3 * img[r0 + 4, c0 + 3]
                    + wx4 * img[r0 + 4, c0 + 4] + wx5 * img[r0 + 4, c0 + 5]
                )
                + wy5 * (
                    wx0 * img[r0 + 5, c0] + wx1 * img[r0 + 5, c0 + 1]
                    + wx2 * img[r0 + 5, c0 + 2] + wx3 * img[r0 + 5, c0 + 3]
                    + wx4 * img[r0 + 5, c0 + 4] + wx5 * img[r0 + 5, c0 + 5]
                )
            )

            # Bilinear weight interpolation, matching SWarp MAP_WEIGHT.
            w_bilin = (
                (1.0 - fy) * ((1.0 - fx) * wht[iy, ix] + fx * wht[iy, ix + 1])
                + fy * ((1.0 - fx) * wht[iy + 1, ix] + fx * wht[iy + 1, ix + 1])
            )
            if w_bilin <= 0.0:
                continue

            jac = (
                w00 * grid_jac[gy_i, gx_i]
                + w01 * grid_jac[gy_i, gx_i + 1]
                + w10 * grid_jac[gy_i + 1, gx_i]
                + w11 * grid_jac[gy_i + 1, gx_i + 1]
            )
            scale = fscale * jac
            w_scaled = w_bilin / (scale * scale)
            num[y, x] += w_scaled * (val * scale)
            den[y, x] += w_scaled


def _subtract_ccd_sky(
    img: np.ndarray,
    wht: np.ndarray,
    sky_mesh: int,
    sky_filter: int,
) -> np.ndarray:
    """Subtract a smooth mesh sky background from one CCD image."""
    ny, nx = img.shape
    if sky_mesh <= 0 or ny < sky_mesh or nx < sky_mesh:
        good = wht > 0
        if np.any(good):
            return img - np.float32(np.median(img[good]))
        return img
    level, _, _ = detection.sky(img, wht, sky_mesh, sky_filter)
    return img - level


def coadd_r_tile(
    tile_id: str | float | tuple[int, int],
    headers_path: str | Path,
    exp_numbers_path: str | Path,
    exp_dir: str | Path,
    *,
    mask_runner: str = "weightmask_runner",
    sky_mesh: int = SKY_MESH_DEFAULT,
    sky_filter: int = SKY_FILTER_DEFAULT,
    tile_header: fits.Header | None = None,
    out_dir: str | Path | None = None,
    w_log=None,
) -> tuple[np.ndarray, np.ndarray, fits.Header]:
    """Stack the tile's r-band coadd from its own corrected and masked exposures.

    Parameters
    ----------
    tile_id : str, float, or tuple of (int, int)
        UNIONS tile identifier (e.g. ``"130.325"`` or ``"-130-325"``).
    headers_path : path-like
        Tile merged exposure WCS SQLite file (``log_exp_headers-*.sqlite``).
    exp_numbers_path : path-like
        Exposure list written by ``tile_find_exposures``.
    exp_dir : path-like
        Tile exposure forest (``$SP_EXP``).
    mask_runner : str
        Runner supplying per-CCD weights (``"weightmask_runner"`` under
        weightmask, ``"split_exp_runner"`` under survey masking).
    sky_mesh, sky_filter : int
        Mesh size [pixels] and median filter [meshes] for per-CCD sky
        subtraction before stacking.
    tile_header : astropy.io.fits.Header, optional
        Override target TAN grid header; defaults to :func:`cfis_tile_header`.
    out_dir : path-like, optional
        If given, write ``coadd_r-<tile>.fits`` and
        ``coadd_r_weight-<tile>.fits`` here.
    w_log : logging.Logger, optional
        Logger for timing and CCD counts.

    Returns
    -------
    image : numpy.ndarray (float32)
    weight : numpy.ndarray (float32)
    header : astropy.io.fits.Header
    """
    t0 = time.perf_counter()
    header = (
        tile_header.copy() if tile_header is not None else cfis_tile_header(tile_id)
    )
    nx_tile = int(header["NAXIS1"])
    ny_tile = int(header["NAXIS2"])
    zp_out = float(header.get("PHOTZP", COADD_ZEROPOINT))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        wcs_tile = WCS(header, naxis=2)

    img_index = _dir_index(
        get_exp_output_dirs(str(exp_dir), str(exp_numbers_path), "split_exp_runner")
    )
    wht_index = _dir_index(
        get_exp_output_dirs(str(exp_dir), str(exp_numbers_path), mask_runner)
    )

    wcs_log = ExposureWCSLog(str(headers_path))
    num = np.zeros((ny_tile, nx_tile), dtype=np.float64)
    den = np.zeros((ny_tile, nx_tile), dtype=np.float64)

    n_ccds_used = 0
    exps_used: dict[str, int] = {}
    exptime_sum = 0.0
    eff_gains: list[float] = []

    for exp in wcs_log.names():
        entries = wcs_log[exp]
        if isinstance(entries, (str, bytes)):
            continue
        exp_exptime = None
        for ccd, entry in enumerate(entries):
            if not isinstance(entry, dict) or "WCS" not in entry:
                continue
            wcs_ccd = entry["WCS"]
            raw_hdr = entry["header"]
            hdr_ccd = (
                fits.Header.fromstring(raw_hdr)
                if isinstance(raw_hdr, str)
                else raw_hdr
            )
            nx_ccd, ny_ccd = (int(v) for v in wcs_ccd.pixel_shape)
            bbox = _ccd_tile_bbox(
                wcs_ccd, nx_ccd, ny_ccd, wcs_tile, nx_tile, ny_tile
            )
            if bbox is None:
                continue

            name = f"{exp}-{ccd}"
            img_path = img_index.get(f"image-{name}.fits")
            wht_path = wht_index.get(f"weight-{name}.fits")
            if img_path is None or wht_path is None:
                if w_log is not None:
                    w_log.warning(
                        f"coadd_r: missing image or weight for {name}, skipping"
                    )
                continue

            img = np.asarray(fits.getdata(img_path), dtype=np.float32)
            wht = np.asarray(fits.getdata(wht_path), dtype=np.float32)
            bad = (~np.isfinite(img)) | (~np.isfinite(wht)) | (wht <= 0.0)
            if np.all(bad):
                continue
            if np.any(bad):
                img = np.where(bad, np.float32(0.0), img)
                wht = np.where(bad, np.float32(0.0), wht)

            img = _subtract_ccd_sky(img, wht, sky_mesh, sky_filter)
            if np.any(bad):
                img[bad] = 0.0

            x0, x1, y0, y1 = bbox
            grid_x, grid_y, grid_jac = _wcs_grid(
                wcs_tile, wcs_ccd, x0, x1, y0, y1
            )
            fscale = _ccd_fscale(hdr_ccd, zp_out=zp_out)
            _resample_ccd_lanczos3(
                img, wht, grid_x, grid_y, grid_jac, WCS_GRID_STEP,
                x0, y0, x1, y1, fscale, num, den,
            )

            n_ccds_used += 1
            exps_used[exp] = exps_used.get(exp, 0) + 1
            if exp_exptime is None and "EXPTIME" in hdr_ccd:
                exp_exptime = float(hdr_ccd["EXPTIME"])
            if "GAIN" in hdr_ccd:
                g_val = float(hdr_ccd["GAIN"])
                if math.isfinite(g_val) and g_val > 0.0:
                    eff_gains.append(g_val / fscale)

        if exp_exptime is not None and exp in exps_used:
            exptime_sum += exp_exptime

    pos = den > 0.0
    image = np.zeros((ny_tile, nx_tile), dtype=np.float32)
    image[pos] = (num[pos] / den[pos]).astype(np.float32)
    weight = den.astype(np.float32)
    del num, den

    header["PHOTZP"] = zp_out
    header["SATURATE"] = float(SATURATED["r"])
    if exptime_sum > 0.0:
        header["EXPTIME"] = exptime_sum
    if eff_gains:
        header["GAIN"] = float(np.median(eff_gains) * max(len(exps_used), 1))
    header["N_EXP"] = (len(exps_used), "Contributing r exposures")
    header["N_CCD"] = (n_ccds_used, "Contributing r CCDs")
    for exp, count in sorted(exps_used.items()):
        header.add_history(f"input image {exp}.fits {count} extension(s)")

    if out_dir is not None:
        out_path = Path(out_dir)
        out_path.mkdir(parents=True, exist_ok=True)
        tdash = tile_name_dash(tile_id)
        fits.PrimaryHDU(data=image, header=header).writeto(
            out_path / f"coadd_r-{tdash}.fits", overwrite=True
        )
        fits.PrimaryHDU(data=weight, header=header).writeto(
            out_path / f"coadd_r_weight-{tdash}.fits", overwrite=True
        )

    dt = time.perf_counter() - t0
    if w_log is not None:
        w_log.info(
            f"coadd_r: stacked {n_ccds_used} CCDs from {len(exps_used)} exposures "
            f"in {dt:.1f} s ({float(np.mean(pos)) * 100:.1f}% covered)"
        )
    return image, weight, header
