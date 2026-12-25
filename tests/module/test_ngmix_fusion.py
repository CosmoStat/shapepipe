"""Tests for FusionFilter metacalibration in ShapePipe."""

import galsim
import ngmix
import numpy as np
import pytest

from shapepipe.modules.ngmix_package import ngmix as sp_ngmix


def _synthetic_stamp(dim=51, n_epoch=3, dudx=-0.187, g1_gal=0.05, g2_gal=-0.03,
                     g1_psf=0.03, g2_psf=-0.02, snr_target=25.0, seed=1234):
    """Build a multi-epoch Postage_stamp with realistic CFIS WCS and noise."""
    rng = np.random.RandomState(seed)
    wcs = galsim.JacobianWCS(dudx, 0.0, 0.0, 0.187)
    psf = galsim.Moffat(beta=2.5, fwhm=0.7).shear(g1=g1_psf, g2=g2_psf)
    gal = galsim.Convolve(
        galsim.Exponential(half_light_radius=0.4).shear(g1=g1_gal, g2=g2_gal),
        psf,
    )
    psf_im = psf.drawImage(nx=dim, ny=dim, wcs=wcs).array
    gal_clean = gal.drawImage(nx=dim, ny=dim, wcs=wcs).array
    sigma = np.sqrt((gal_clean ** 2).sum()) / (snr_target / np.sqrt(n_epoch))

    stamp = sp_ngmix.Postage_stamp()
    for i in range(n_epoch):
        stamp.gals.append(gal_clean + rng.normal(scale=sigma, size=(dim, dim)))
        stamp.weights.append(np.full((dim, dim), 1.0 / sigma ** 2))
        stamp.flags.append(np.zeros((dim, dim), dtype=np.int32))
        stamp.psfs.append(psf_im.copy())
        stamp.jacobs.append(wcs)
        stamp.offsets.append(np.array([0.0, 0.0]))
        stamp.bkg_rms.append(np.full((dim, dim), sigma))
        stamp.epoch_names.append(f"exp-{i}")
    return stamp


def _prior(rng, pixel_scale=0.187):
    return ngmix.joint_prior.PriorSimpleSep(
        cen_prior=ngmix.priors.CenPrior(
            0.0, 0.0, pixel_scale, pixel_scale, rng=rng,
        ),
        g_prior=ngmix.priors.GPriorBA(0.3, rng=rng),
        T_prior=ngmix.priors.FlatPrior(-10.0, 1e6, rng=rng),
        F_prior=ngmix.priors.FlatPrior(-1e4, 1e9, rng=rng),
    )


@pytest.mark.parametrize("dudx", [-0.187, 0.187])
def test_fusion_runs_on_both_wcs_parities(dudx):
    """FusionFilter runs cleanly on 51x51 multi-epoch stamps for both WCS parities."""
    stamp = _synthetic_stamp(dudx=dudx, snr_target=20.0)
    res, psf_reconv, psf_orig = sp_ngmix.do_ngmix_metacal(
        stamp, _prior(np.random.RandomState(1)), rng=np.random.RandomState(7),
    )
    for t in sp_ngmix.METACAL_TYPES:
        assert res[t]["flags"] == 0
    assert np.all(np.isfinite(psf_reconv["g_psf"]))
    assert np.all(np.isfinite(psf_orig["g_psf"]))
    assert res["noshear"]["s2n"] > 10.0
