"""Counter-stretched SExtractor detection filter.

Builds a 2D Gaussian convolution kernel stretched across the tile-mean coadd
PSF so that the effective detection PSF (coadd PSF convolved with the filter)
is round, while keeping the filter's area det(Sigma) and L2 noise norm equal
to the release 3-pixel FWHM round Gaussian (gauss_3.0_7x7.conv).
"""

import json
import os
import numpy as np
from astropy.io import fits
from scipy import ndimage
from scipy.signal import fftconvolve

from shapepipe.modules.psfex_interp_package.psfex_interp import (
    native_psf_stamps,
    psfex_monomials,
)

# Release round Gaussian width: FWHM = 3.0 px -> sigma = 1.27398 px.
FWHM_REF = 3.0
SIGMA_REF = FWHM_REF / (2.0 * np.sqrt(2.0 * np.log(2.0)))


def measure_hsm(stamp):
    """Measure adaptive-moment (g1, g2, sigma) of a 2D stamp in pixel coords."""
    import galsim

    img = galsim.Image(np.ascontiguousarray(stamp, dtype=np.float64), scale=1.0)
    mom = galsim.hsm.FindAdaptiveMom(img, strict=False)
    if mom.moments_status == 0 and np.isfinite(mom.moments_sigma):
        sh = mom.observed_shape
        return float(sh.g1), float(sh.g2), float(mom.moments_sigma)
    # Fallback: unweighted central second moments inside a Gaussian window.
    s = np.maximum(np.asarray(stamp, dtype=np.float64), 0.0)
    ny, nx = s.shape
    yy, xx = np.mgrid[:ny, :nx] - np.array([0.5 * (ny - 1), 0.5 * (nx - 1)])[:, None, None]
    w = s * np.exp(-0.5 * (xx * xx + yy * yy) / (4.0 * SIGMA_REF * SIGMA_REF))
    tot = w.sum()
    if tot <= 0:
        return 0.0, 0.0, SIGMA_REF
    mxx = (w * xx * xx).sum() / tot
    myy = (w * yy * yy).sum() / tot
    mxy = (w * xx * yy).sum() / tot
    tr = max(mxx + myy, 1e-6)
    det = max(mxx * myy - mxy * mxy, 0.0)
    denom = tr + 2.0 * np.sqrt(det)
    return float((mxx - myy) / denom), float(2.0 * mxy / denom), float(det ** 0.25)


def eval_psfex_stamps(
    psf_path, xy, default_colour=1.1, star_thresh=22, chi2_thresh=2.0
):
    """Evaluate a PSFEx .psf model at (x, y) pixel positions (native pixels).

    Returns an (N, ny, nx) array of centred stamps, or None if the model does
    not exist or fails ShapePipe's acceptance gates.
    """
    if not os.path.exists(psf_path):
        return None
    with fits.open(psf_path) as hdul:
        hdu = hdul[1]
        hdr = hdu.header
        if hdr.get("ACCEPTED", 0) < star_thresh:
            return None
        if hdr.get("CHI2", 99.0) > chi2_thresh:
            return None
        if not hdr.get("RSV_OK", True):
            return None
        basis = np.array(hdu.data)[0][0].astype(np.float64)
        sampling = float(hdr["PSF_SAMP"])
        n_grp = int(hdr.get("POLNGRP", 1))
        degs = [int(hdr.get(f"POLDEG{g + 1}", 0) or 0) for g in range(n_grp)]
        n_dim = int(hdr.get("POLNAXIS", 2))
        groups = [int(hdr.get(f"POLGRP{d + 1}", 1)) for d in range(n_dim)]
        zeros = [float(hdr[f"POLZERO{d + 1}"]) for d in range(n_dim)]
        scales = [float(hdr[f"POLSCAL{d + 1}"]) for d in range(n_dim)]

    n_pts = len(xy)
    if n_dim == 0 or all(d == 0 for d in degs):
        base = basis if basis.ndim == 2 else basis[0]
        raw = np.repeat(base[None, :, :], n_pts, axis=0)
        return native_psf_stamps(raw, sampling, offsets=None)

    cols = [xy[:, 0], xy[:, 1]]
    for _ in range(2, n_dim):
        cols.append(np.full(n_pts, float(default_colour)))
    ctx = np.column_stack([(cols[d] - zeros[d]) / scales[d] for d in range(n_dim)])
    exps = psfex_monomials(groups, degs)
    weights = np.ones((n_pts, len(exps)), dtype=np.float64)
    for k, powers in enumerate(exps):
        for d, p in enumerate(powers):
            if p:
                weights[:, k] *= ctx[:, d] ** p
    raw = np.tensordot(weights, basis, axes=(1, 0))
    return native_psf_stamps(raw, sampling, offsets=None)


def _crop_or_pad_centre(stamp, size):
    """Centre-crop or zero-pad a square stamp to (size, size)."""
    ny, nx = stamp.shape
    out = np.zeros((size, size), dtype=np.float64)
    cy_s, cx_s = ny // 2, nx // 2
    cy_d, cx_d = size // 2, size // 2
    hy = min(cy_s, cy_d)
    hx = min(cx_s, cx_d)
    out[cy_d - hy : cy_d + hy + 1, cx_d - hx : cx_d + hx + 1] = stamp[
        cy_s - hy : cy_s + hy + 1, cx_s - hx : cx_s + hx + 1
    ]
    return out


def warp_stamp_to_tile(stamp, ccd_wcs, tile_wcs, cx, cy, size=25):
    """Project a native-pixel CCD PSF stamp into tile pixel coordinates."""
    eps = 1.0
    pts_ccd = np.array([[cx, cy], [cx + eps, cy], [cx, cy + eps]], dtype=np.float64)
    sky = ccd_wcs.all_pix2world(pts_ccd, 0)
    pts_tile = tile_wcs.all_world2pix(sky, 0)
    # J maps CCD (dx, dy) -> tile (dx_t, dy_t); affine_transform takes inverse in (row, col) = (y, x).
    j_xy = np.column_stack([pts_tile[1] - pts_tile[0], pts_tile[2] - pts_tile[0]]) / eps
    j_yx = np.array([[j_xy[1, 1], j_xy[1, 0]], [j_xy[0, 1], j_xy[0, 0]]], dtype=np.float64)
    inv_yx = np.linalg.inv(j_yx)

    ny, nx = stamp.shape
    c_in = np.array([0.5 * (ny - 1), 0.5 * (nx - 1)], dtype=np.float64)
    c_out = np.array([0.5 * (size - 1), 0.5 * (size - 1)], dtype=np.float64)
    offset = c_in - inv_yx @ c_out
    warped = ndimage.affine_transform(
        stamp.astype(np.float64), inv_yx, offset=offset, output_shape=(size, size), order=3
    )
    tot = warped.sum()
    if tot > 0:
        warped /= tot
    return warped


def tile_mean_psf(
    tile_wcs,
    tile_shape,
    ccds,
    n_grid=16,
    size=25,
    default_colour=1.1,
    star_thresh=22,
    chi2_thresh=2.0,
):
    """Compute the tile-mean coadd PSF stamp on an n_grid x n_grid grid.

    Parameters
    ----------
    tile_wcs : astropy.wcs.WCS
        WCS of the coadd tile.
    tile_shape : tuple of int
        ``(ny, nx)`` of the tile image.
    ccds : list of dict
        Each dict carries ``wcs`` (astropy WCS), ``shape`` ``(ny, nx)``,
        ``psf_path`` (str), and optional ``is_regularized`` (bool).
    """
    ny, nx = tile_shape
    xs = np.linspace(0.5 * nx / n_grid, nx - 0.5 * nx / n_grid, n_grid)
    ys = np.linspace(0.5 * ny / n_grid, ny - 0.5 * ny / n_grid, n_grid)
    gx, gy = np.meshgrid(xs, ys)
    t_xy = np.column_stack([gx.ravel(), gy.ravel()])
    sky = tile_wcs.all_pix2world(t_xy, 0)

    n_pts = len(t_xy)
    accum = np.zeros((n_pts, size, size), dtype=np.float64)
    counts = np.zeros(n_pts, dtype=np.int32)
    n_used_ccds = 0
    n_reg = 0

    for ccd in ccds:
        cny, cnx = ccd["shape"]
        c_xy = ccd["wcs"].all_world2pix(sky, 0)
        inside = (
            np.isfinite(c_xy[:, 0])
            & np.isfinite(c_xy[:, 1])
            & (c_xy[:, 0] >= 0.0)
            & (c_xy[:, 0] <= cnx - 1.0)
            & (c_xy[:, 1] >= 0.0)
            & (c_xy[:, 1] <= cny - 1.0)
        )
        idx = np.flatnonzero(inside)
        if len(idx) == 0:
            continue
        stamps = eval_psfex_stamps(
            ccd["psf_path"],
            c_xy[idx],
            default_colour=default_colour,
            star_thresh=star_thresh,
            chi2_thresh=chi2_thresh,
        )
        if stamps is None:
            continue
        n_used_ccds += 1
        if ccd.get("is_regularized", False):
            n_reg += 1
        for k, gi in enumerate(idx):
            warped = warp_stamp_to_tile(
                stamps[k], ccd["wcs"], tile_wcs, c_xy[gi, 0], c_xy[gi, 1], size=size
            )
            accum[gi] += warped
            counts[gi] += 1

    valid = counts > 0
    if not np.any(valid):
        return None, {
            "n_points": 0,
            "n_ccd_models": n_used_ccds,
            "n_ccd_regularized": n_reg,
        }

    grid_psfs = accum[valid] / counts[valid, None, None]
    mean_psf = grid_psfs.mean(axis=0)
    tot = mean_psf.sum()
    if tot > 0:
        mean_psf /= tot

    g1s, g2s = [], []
    for st in grid_psfs:
        g1, g2, _ = measure_hsm(st)
        g1s.append(g1)
        g2s.append(g2)
    g1s = np.asarray(g1s, dtype=np.float64)
    g2s = np.asarray(g2s, dtype=np.float64)
    mg1, mg2, msig = measure_hsm(mean_psf)

    summary = {
        "n_points": int(valid.sum()),
        "n_ccd_models": int(n_used_ccds),
        "n_ccd_regularized": int(n_reg),
        "mean_psf": {"g1": mg1, "g2": mg2, "sigma": msig},
        "spread": {
            "g1_mean": float(g1s.mean()),
            "g1_std": float(g1s.std()),
            "g2_mean": float(g2s.mean()),
            "g2_std": float(g2s.std()),
        },
    }
    return mean_psf, summary


def _eval_gaussian_cov(size, sigma_f, d1, d2):
    """Evaluate 2D Gaussian with covariance [[a - d1, -d2], [-d2, a + d1]], det = sigma_f^4."""
    s4 = sigma_f ** 4
    a = np.sqrt(s4 + d1 * d1 + d2 * d2)
    # Inverse covariance: (1 / det) * [[a + d1, d2], [d2, a - d1]]
    c = 0.5 * (size - 1)
    yy, xx = np.mgrid[:size, :size].astype(np.float64) - c
    q = ((a + d1) * xx * xx + 2.0 * d2 * xx * yy + (a - d1) * yy * yy) / s4
    ker = np.exp(-0.5 * q)
    ker /= ker.sum()
    return ker


def counter_kernel(psf_stamp, size=15, sigma_f=SIGMA_REF, max_iter=12, tol=1e-4):
    """Gaussian filter stretched across ``psf_stamp`` so ``psf_stamp * G`` is round.

    Covariance ``Sigma_G = [[a - d1, -d2], [-d2, a + d1]]`` with
    ``a = sqrt(sigma_f^4 + d1^2 + d2^2)`` has constant determinant ``sigma_f^4``
    (always positive-definite and matching the round 3-px Gaussian's L2 noise
    norm). ``(d1, d2)`` is refined iteratively on the convolved stamp
    ``psf_stamp * G`` until its HSM ellipticity is below ``tol``.
    """
    if psf_stamp is None:
        ker = _eval_gaussian_cov(size, sigma_f, 0.0, 0.0)
        return ker, {"g1": 0.0, "g2": 0.0, "sigma": float(sigma_f), "residual_g": 0.0, "fallback": True}

    psf = np.asarray(psf_stamp, dtype=np.float64)
    tot = psf.sum()
    if tot > 0:
        psf = psf / tot

    # Initial guess from Gaussian second-moment addition: Sigma_eff = Sigma_P + Sigma_G.
    pg1, pg2, psig = measure_hsm(psf)
    # For a Gaussian with reduced shear (g1, g2) and area sigma^2, (Qxx - Qyy)/2 = sigma^2 * 2g1/(1-g^2)
    g2_norm = min(pg1 * pg1 + pg2 * pg2, 0.25)
    scale0 = (psig * psig) * 2.0 / (1.0 - g2_norm)
    d1 = scale0 * pg1
    d2 = scale0 * pg2

    # Cap stretch to keep the kernel well inside the stamp.
    d_cap = 3.0 * sigma_f * sigma_f

    ker = _eval_gaussian_cov(size, sigma_f, d1, d2)
    res_g1, res_g2, res_sig = 0.0, 0.0, sigma_f
    for _ in range(max_iter):
        r = np.hypot(d1, d2)
        if r > d_cap:
            d1 *= d_cap / r
            d2 *= d_cap / r
        ker = _eval_gaussian_cov(size, sigma_f, d1, d2)
        conv = fftconvolve(psf, ker, mode="full")
        res_g1, res_g2, res_sig = measure_hsm(conv)
        if np.hypot(res_g1, res_g2) < tol:
            break
        # Step d -> d + 2 * sigma_eff^2 * g_res (damped slightly for Moffat wings).
        step = 1.6 * res_sig * res_sig
        d1 += step * res_g1
        d2 += step * res_g2

    kg1, kg2, ksig = measure_hsm(ker)
    info = {
        "g1": kg1,
        "g2": kg2,
        "sigma": ksig,
        "l2_norm": float(np.sqrt(np.sum(ker * ker))),
        "residual_g1": res_g1,
        "residual_g2": res_g2,
        "residual_g": float(np.hypot(res_g1, res_g2)),
        "fallback": False,
    }
    return ker, info


def write_sex_conv(path, kernel, comment=""):
    """Write a 2D kernel in SExtractor CONV NORM format."""
    ker = np.asarray(kernel, dtype=np.float64)
    ker = ker / ker.sum()
    lines = ["CONV NORM"]
    for ln in comment.splitlines():
        lines.append(f"# {ln}")
    for row in ker:
        lines.append(" ".join(f"{v:.8e}" for v in row))
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def write_summary(path, summary):
    """Write JSON summary."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as f:
        json.dump(summary, f, indent=2, sort_keys=True)
