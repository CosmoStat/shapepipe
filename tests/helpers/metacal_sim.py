"""Shared metacal-on-a-sim plumbing for the fast science guardrails."""

import numpy as np

from shapepipe.modules.ngmix_package.ngmix import (
    Postage_stamp,
    do_ngmix_metacal,
    get_prior,
)
from shapepipe.testing.simulate import make_data

METACAL_STEP = 0.01
PIXEL_SCALE = 0.1857


def _transform_offset(offset, transform):
    """Apply the image transform's 2x2 action to a ``[dy, dx]`` stamp offset."""
    if transform is None:
        return offset
    yy, xx = np.mgrid[-1:2, -1:2]
    ty, tx = transform(yy), transform(xx)
    # Row and column vectors of the linear map on (dy, dx):
    # original (dy=1, dx=0) sits at (2, 1); (dy=0, dx=1) sits at (1, 2).
    # In transformed array, find where (dy, dx) = (1, 0) and (0, 1) moved to.
    r1, c1 = np.argwhere((ty == 1) & (tx == 0))[0]
    r2, c2 = np.argwhere((ty == 0) & (tx == 1))[0]
    dy, dx = float(offset[0]), float(offset[1])
    return np.array([(r1 - 1) * dy + (r2 - 1) * dx, (c1 - 1) * dy + (c2 - 1) * dx])


def build_stamp(sim, transform=None):
    """Fill a ``Postage_stamp`` from a ``make_data`` sim, optionally transformed.

    Accepts both 6-tuples (without centers) and 7-tuples (``return_centers=True``).
    """
    if len(sim) == 7:
        gals, psfs, _, weights, flags, jacobs, centers = sim
        n = gals[0].shape[0]
        cen = (n + 1) / 2.0
        offsets = [
            _transform_offset(np.array([c.y - cen, c.x - cen]), transform)
            for c in centers
        ]
    else:
        gals, psfs, _, weights, flags, jacobs = sim
        offsets = [np.zeros(2) for _ in gals]
    if transform is not None:
        gals, psfs, weights, flags = (
            [transform(a) for a in gals], [transform(a) for a in psfs],
            [transform(a) for a in weights], [transform(a) for a in flags])
    s = Postage_stamp(bkg_sub=False)
    s.gals, s.psfs, s.weights, s.flags, s.jacobs, s.offsets = (
        gals, psfs, weights, flags, jacobs, offsets,
    )
    return s


def recover(seed, shear, psf_shear=(0.0, 0.0), gal_hlr=0.3, psf_fwhm=0.55,
            transform=None, n_epochs=2, img_size=51, noise=1e-4):
    """Run metacal on one controlled sim; return recovered g and response R."""
    rng = np.random.RandomState(seed)
    prior = get_prior(PIXEL_SCALE, rng)
    sim = make_data(rng=np.random.RandomState(seed + 100), shear=shear,
                    psf_shear=psf_shear, noise=noise, n_epochs=n_epochs,
                    img_size=img_size, gal_hlr=gal_hlr, psf_fwhm=psf_fwhm,
                    return_centers=True)
    res, _, _ = do_ngmix_metacal(build_stamp(sim, transform), prior, rng)
    step = METACAL_STEP
    R = np.array([
        [(res["1p"]["g"][0] - res["1m"]["g"][0]) / (2 * step),
         (res["2p"]["g"][0] - res["2m"]["g"][0]) / (2 * step)],
        [(res["1p"]["g"][1] - res["1m"]["g"][1]) / (2 * step),
         (res["2p"]["g"][1] - res["2m"]["g"][1]) / (2 * step)]])
    g = np.array(res["noshear"]["g"])
    return dict(g=g, R=R, g1=g[0], g2=g[1],
                R11=R[0, 0], R12=R[0, 1], R21=R[1, 0], R22=R[1, 1])


# --------------------------------------------------------------------------- #
# Paired few-seed m estimator — the statistically-powered ladder rung.
# --------------------------------------------------------------------------- #
BOOTSTRAP_B = 1000
DEGENERACY_K = 5


def _paired_arm(seed, shear, gal_hlr, psf_fwhm, n_epochs, img_size, noise):
    """One +-gamma arm of a paired seed: recovered g1 and response R11."""
    rng = np.random.RandomState(seed)
    prior = get_prior(PIXEL_SCALE, rng)
    sim = make_data(rng=np.random.RandomState(seed + 1000), shear=shear,
                    noise=noise, n_epochs=n_epochs, img_size=img_size,
                    gal_hlr=gal_hlr, psf_fwhm=psf_fwhm, return_centers=True)
    res, _, _ = do_ngmix_metacal(build_stamp(sim), prior, rng)
    ns = res["noshear"]
    finite = bool(np.all(np.isfinite(ns["g"])))
    R11 = ((res["1p"]["g"][0] - res["1m"]["g"][0]) / (2 * METACAL_STEP)
           if finite else np.nan)
    ok = finite and int(ns["flags"]) == 0
    return (ns["g"][0] if finite else np.nan), R11, ok


def paired_m1(gamma, gal_hlr, psf_fwhm, n_seeds, seed0, n_epochs=2,
              img_size=51, noise=1e-4, response_scale=1.0):
    """Paired few-seed multiplicative bias ``m1`` at one ladder rung."""
    seeds = [seed0 + s for s in range(n_seeds)]
    p = np.array([_paired_arm(s, (gamma, 0.0), gal_hlr, psf_fwhm, n_epochs,
                              img_size, noise) for s in seeds])
    m_arm = np.array([_paired_arm(s, (-gamma, 0.0), gal_hlr, psf_fwhm, n_epochs,
                                  img_size, noise) for s in seeds])
    mask = (p[:, 2] > 0) & (m_arm[:, 2] > 0)
    gp, gm = p[mask, 0], m_arm[mask, 0]
    Rp, Rm = p[mask, 1], m_arm[mask, 1]
    npair = int(mask.sum())

    Rbar = float(0.5 * (Rp.mean() + Rm.mean())) * response_scale
    boot = np.random.default_rng(seed0)
    idx = boot.integers(0, npair, size=(BOOTSTRAP_B, npair))
    bR = 0.5 * (Rp[idx].mean(axis=1) + Rm[idx].mean(axis=1)) * response_scale
    seR = float(np.std(bR))
    degenerate = abs(Rbar) < DEGENERACY_K * seR
    bm = (gp[idx].mean(axis=1) - gm[idx].mean(axis=1)) / (2 * gamma * bR) - 1.0
    m = None if degenerate else float(
        (gp.mean() - gm.mean()) / (2 * gamma * Rbar) - 1.0)
    m_err = None if degenerate else float(np.std(bm))
    return dict(m=m, m_err=m_err, R11=Rbar, R11_err=seR,
                g1_recovered=float(0.5 * (gp.mean() - gm.mean())),
                n_pairs=npair, degenerate=bool(degenerate))
