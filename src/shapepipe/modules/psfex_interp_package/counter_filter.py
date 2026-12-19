"""COUNTER-STRETCHED SEXTRACTOR DETECTION FILTER.

Build a per-tile SExtractor ``.conv`` kernel stretched perpendicular to the
tile-mean coadd PSF so that the smoothed image ``PSF * filter`` is isotropic
(round) while keeping constant Gaussian determinant ``det(Sigma) = sigma_f^4``
(within ~1.5% of the discrete ``gauss_3.0_7x7.conv`` L2 noise norm: 0.2214 vs
0.2182).

Why: with a round detection filter, close galaxy pairs lying along the PSF
major axis merge more often than pairs lying across it, inducing a positive
pair-selection PSF leakage in shape catalogues. Stretching the filter across
the PSF rounds the effective detection kernel so pair merging is isotropic.
"""

import numpy as np
from scipy.signal import fftconvolve

from shapepipe.modules.psfex_interp_package import detect_kernel as dk

# Reference Gaussian sigma matching gauss_3.0_7x7.conv (FWHM = 3.0 px).
SIGMA_REF = 3.0 / (2.0 * np.sqrt(2.0 * np.log(2.0)))


def measure_hsm(stamp):
    """Return ``(g1, g2, sigma)`` from HSM adaptive moments, with a Gaussian-weighted fallback."""
    g1, g2, sigma = dk.moments(stamp)
    if np.isfinite(g1) and np.isfinite(g2) and np.isfinite(sigma):
        return float(g1), float(g2), float(sigma)
    arr = np.asarray(stamp, dtype=np.float64)
    ny, nx = arr.shape
    yy, xx = np.mgrid[:ny, :nx].astype(np.float64)
    yy -= (ny - 1) / 2.0
    xx -= (nx - 1) / 2.0
    w = np.maximum(arr, 0.0) * np.exp(-0.5 * (xx * xx + yy * yy) / 16.0)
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


def tile_mean_psf(
    tile_wcs,
    tile_shape,
    ccds,
    n_grid=16,
    size=25,
    default_colour=1.1,
    star_thresh=dk.DEFAULT_STAR_THRESH,
    chi2_thresh=dk.DEFAULT_CHI2_THRESH,
    reserve_verdict=True,
):
    """Compute the tile-mean coadd PSF stamp via :func:`detect_kernel.coadd_psf_grid`."""
    grid = dk.coadd_psf_grid(
        tile_wcs,
        tile_shape,
        ccds,
        n_grid=n_grid,
        size=size,
        default_colour=default_colour,
        star_thresh=star_thresh,
        chi2_thresh=chi2_thresh,
        reserve_verdict=reserve_verdict,
    )
    valid = grid["n_exp"] > 0
    if not np.any(valid):
        return None, {
            "n_points": 0,
            "n_ccd_models": int(grid["n_ccd_models"]),
            "n_ccd_regularized": int(grid["n_ccd_regularized"]),
        }

    grid_psfs = grid["psf"][valid]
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
        "n_ccd_models": int(grid["n_ccd_models"]),
        "n_ccd_regularized": int(grid["n_ccd_regularized"]),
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


def counter_kernel(
    psf_stamp, size=15, sigma_f=SIGMA_REF, max_iter=12, tol=1e-4, strength=1.0
):
    """Gaussian filter stretched across ``psf_stamp`` to cancel PSF anisotropy.

    Covariance ``Sigma_G = [[a - d1, -d2], [-d2, a + d1]]`` with
    ``a = sqrt(sigma_f^4 + d1^2 + d2^2)`` has constant determinant ``sigma_f^4``
    (always positive-definite, within ~1.5% of ``gauss_3.0_7x7.conv``'s L2
    noise norm). First solves ``(d1, d2)`` iteratively so ``psf_stamp * G`` is
    round within ``tol``, then evaluates the kernel at
    ``(strength * d1, strength * d2)`` (for ``strength = 1.0``, full rounding;
    for ``strength = 0.0``, the round ``size x size`` Gaussian of width
    ``sigma_f``; when ``psf_stamp`` is None, falls back to the round Gaussian).
    """
    strength = float(strength)
    if not (0.0 <= strength <= 1.0):
        raise ValueError(f"strength must be in [0, 1], got {strength}")

    if psf_stamp is None or strength == 0.0:
        ker = _eval_gaussian_cov(size, sigma_f, 0.0, 0.0)
        res_g1, res_g2 = 0.0, 0.0
        if psf_stamp is not None:
            psf = np.asarray(psf_stamp, dtype=np.float64)
            if psf.sum() > 0:
                psf = psf / psf.sum()
            res_g1, res_g2, _ = measure_hsm(fftconvolve(psf, ker, mode="full"))
        return ker, {
            "g1": 0.0,
            "g2": 0.0,
            "sigma": float(sigma_f),
            "l2_norm": float(np.sqrt(np.sum(ker * ker))),
            "residual_g1": res_g1,
            "residual_g2": res_g2,
            "residual_g": float(np.hypot(res_g1, res_g2)),
            "strength": strength,
            "fallback": psf_stamp is None,
        }

    psf = np.asarray(psf_stamp, dtype=np.float64)
    tot = psf.sum()
    if tot > 0:
        psf = psf / tot

    # Solve full counter-stretch (d1, d2) so PSF * G_full is round, then scale
    # (d1, d2) by ``strength`` (matching narcissus Exp3C stretch_fraction:
    # 1.0 = full Option A, 0.6 = close-pair zero-crossing at FWHM=3.0 px).
    pg1, pg2, psig = measure_hsm(psf)
    g2_norm = min(pg1 * pg1 + pg2 * pg2, 0.25)
    scale0 = (psig * psig) * 2.0 / (1.0 - g2_norm)
    d1 = scale0 * pg1
    d2 = scale0 * pg2

    # Cap stretch to keep the kernel well inside the stamp.
    d_cap = 3.0 * sigma_f * sigma_f

    for it in range(max_iter):
        r = np.hypot(d1, d2)
        if r > d_cap:
            d1 *= d_cap / r
            d2 *= d_cap / r
        ker = _eval_gaussian_cov(size, sigma_f, d1, d2)
        conv = fftconvolve(psf, ker, mode="full")
        res_g1, res_g2, res_sig = measure_hsm(conv)
        if np.hypot(res_g1, res_g2) < tol or it == max_iter - 1:
            break
        # Step d -> d + 2 * sigma_eff^2 * g_res (damped slightly for Moffat wings).
        step = 1.6 * res_sig * res_sig
        d1 += step * res_g1
        d2 += step * res_g2

    if strength < 1.0:
        ker = _eval_gaussian_cov(size, sigma_f, strength * d1, strength * d2)
        res_g1, res_g2, _ = measure_hsm(fftconvolve(psf, ker, mode="full"))

    kg1, kg2, ksig = measure_hsm(ker)
    info = {
        "g1": kg1,
        "g2": kg2,
        "sigma": ksig,
        "l2_norm": float(np.sqrt(np.sum(ker * ker))),
        "residual_g1": res_g1,
        "residual_g2": res_g2,
        "residual_g": float(np.hypot(res_g1, res_g2)),
        "strength": strength,
        "fallback": False,
    }
    return ker, info
