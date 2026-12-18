"""Tests for Erin Sheldon's metacal FusionFilter integration in ShapePipe."""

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


@pytest.mark.parametrize("metacal_psf", ["azgauss", "fitgauss", "symmetrize4"])
@pytest.mark.parametrize("dudx", [-0.187, 0.187])
def test_fusion_runs_and_boosts_snr(metacal_psf, dudx):
    """FusionFilter runs cleanly on 51x51 multi-epoch stamps and reduces noise."""
    stamp = _synthetic_stamp(dudx=dudx, snr_target=20.0)
    prior_fix = _prior(np.random.RandomState(1))
    prior_fus = _prior(np.random.RandomState(1))

    res_fus, psf_fus, psf_orig_fus = sp_ngmix.do_ngmix_metacal(
        stamp,
        prior_fus,
        flux_guess=1.0,
        rng=np.random.RandomState(7),
        metacal_psf=metacal_psf,
        metacal_noise="fusion",
    )
    for t in sp_ngmix.METACAL_TYPES:
        assert res_fus[t]["flags"] == 0
    assert np.all(np.isfinite(psf_fus["g_psf"]))
    assert np.all(np.isfinite(psf_orig_fus["g_psf"]))

    if metacal_psf in ("azgauss", "fitgauss"):
        res_fix, _, _ = sp_ngmix.do_ngmix_metacal(
            stamp,
            prior_fix,
            flux_guess=1.0,
            rng=np.random.RandomState(7),
            metacal_psf=metacal_psf,
            metacal_noise="fixnoise",
        )
        assert res_fix["noshear"]["flags"] == 0
        # Fusion keeps noise variance ~1.1x vs fixnoise's 2.0x -> higher S/N and smaller g_err.
        assert res_fus["noshear"]["s2n"] > 1.2 * res_fix["noshear"]["s2n"]
        assert np.mean(res_fus["noshear"]["g_err"]) < 0.85 * np.mean(
            res_fix["noshear"]["g_err"]
        )


def test_fusion_full_matches_fixnoise_snr():
    """Diagnostic FusionFilter(full=True) matches fixnoise's ~2x variance level."""
    stamp = _synthetic_stamp(snr_target=30.0)
    res_fix, _, _ = sp_ngmix.do_ngmix_metacal(
        stamp,
        _prior(np.random.RandomState(2)),
        flux_guess=1.0,
        rng=np.random.RandomState(11),
        metacal_psf="azgauss",
        metacal_noise="fixnoise",
    )
    res_full, _, _ = sp_ngmix.do_ngmix_metacal(
        stamp,
        _prior(np.random.RandomState(2)),
        flux_guess=1.0,
        rng=np.random.RandomState(11),
        metacal_psf="azgauss",
        metacal_noise="fusion_full",
    )
    ratio = res_full["noshear"]["s2n"] / res_fix["noshear"]["s2n"]
    assert 0.9 < ratio < 1.1


def test_fusion_azgauss_target_follows_psf_jacobian_origin():
    """A PSF drawn off the stamp centre gives the azgauss target of a centred one."""
    dim, scale = 51, 0.187
    wcs = galsim.JacobianWCS(-scale, 0.0, 0.0, scale)
    psf = galsim.Moffat(beta=2.5, fwhm=0.7).shear(g1=0.03, g2=-0.02)
    shift = (0.4, -0.3)  # [row, col] pixels

    def target(row, col):
        image = psf.drawImage(
            nx=dim, ny=dim, wcs=wcs, offset=galsim.PositionD(col, row),
        ).array
        jac = ngmix.Jacobian(
            row=(dim - 1) / 2 + row, col=(dim - 1) / 2 + col, wcs=wcs,
        )
        psf_obs = ngmix.Observation(image, jacobian=jac)
        obs = ngmix.Observation(
            np.zeros((dim, dim)), jacobian=jac, psf=psf_obs,
        )
        return sp_ngmix._resolve_fusion_target_psf(
            obs, "azgauss", np.random.RandomState(3),
        )

    centred, shifted = target(0.0, 0.0), target(*shift)
    kwargs = dict(nx=dim, ny=dim, scale=scale, method="no_pixel")
    np.testing.assert_allclose(
        shifted.drawImage(**kwargs).array,
        centred.drawImage(**kwargs).array,
        atol=1e-4 * centred.drawImage(**kwargs).array.max(),
    )


def test_make_runners_psf_guesser_uses_unit_flux():
    """PSF images are unit-normalized, so psf_guesser initializes flux=1.0 regardless of galaxy flux_guess."""
    rng = np.random.RandomState(5)
    prior = _prior(rng)
    _, psf_runner = sp_ngmix.make_runners(prior, flux_guess=5e4, rng=rng)
    guesses = psf_runner.guesser(10)
    assert np.all((guesses[:, 5] > 0.5) & (guesses[:, 5] < 1.5))


def test_fusion_reconv_psf_jacobian_recentred_under_stamp_phase():
    """Shifted input PSF (STAMP_PHASE=True) recentres the reconvolution PSF Jacobian to the stamp centre."""
    dim, scale = 51, 0.187
    wcs = galsim.JacobianWCS(-scale, 0.0, 0.0, scale)
    psf = galsim.Moffat(beta=2.5, fwhm=0.7).shear(g1=0.04, g2=-0.03)
    gal = galsim.Convolve(
        galsim.Exponential(half_light_radius=0.45).shear(g1=0.10, g2=-0.05),
        psf,
    )
    shift = (0.35, -0.25)  # (col, row) sub-pixel offset matching STAMP_PHASE=True
    stamp_c = sp_ngmix.Postage_stamp()
    stamp_s = sp_ngmix.Postage_stamp()
    for st, off in ((stamp_c, (0.0, 0.0)), (stamp_s, shift)):
        dx, dy = off
        g_im = gal.drawImage(nx=dim, ny=dim, wcs=wcs, offset=galsim.PositionD(dx, dy)).array
        p_im = psf.drawImage(nx=dim, ny=dim, wcs=wcs, offset=galsim.PositionD(dx, dy)).array
        sigma = np.sqrt((g_im**2).sum()) / 80.0
        st.gals.append(g_im)
        st.weights.append(np.full((dim, dim), 1.0 / sigma**2))
        st.flags.append(np.zeros((dim, dim), dtype=np.int32))
        st.psfs.append(p_im)
        st.jacobs.append(wcs)
        st.offsets.append(np.array([dx, dy]))
        st.bkg_rms.append(np.full((dim, dim), sigma))
        st.epoch_names.append("exp-0")

    res_c, psf_c, _ = sp_ngmix.do_ngmix_metacal(
        stamp_c, _prior(np.random.RandomState(4)), flux_guess=1.0,
        rng=np.random.RandomState(9), metacal_psf="fitgauss", metacal_noise="fusion",
    )
    res_s, psf_s, _ = sp_ngmix.do_ngmix_metacal(
        stamp_s, _prior(np.random.RandomState(4)), flux_guess=1.0,
        rng=np.random.RandomState(9), metacal_psf="fitgauss", metacal_noise="fusion",
    )
    assert res_c["noshear"]["flags"] == 0 and res_s["noshear"]["flags"] == 0
    np.testing.assert_allclose(psf_s["T_psf"], psf_c["T_psf"], rtol=2e-3)
    np.testing.assert_allclose(res_s["noshear"]["g"], res_c["noshear"]["g"], atol=3e-3)


def test_fusion_exp_model_env_knob(monkeypatch):
    """SP_NGMIX_MODEL=exp selects ngmix exponential galaxy model and recovers shear cleanly."""
    monkeypatch.setenv("SP_NGMIX_MODEL", "exp")
    stamp = _synthetic_stamp(snr_target=500.0, g1_gal=0.08, g2_gal=-0.04)
    res, _, _ = sp_ngmix.do_ngmix_metacal(
        stamp, _prior(np.random.RandomState(6)), flux_guess=1.0,
        rng=np.random.RandomState(13), metacal_psf="fitgauss", metacal_noise="fusion",
    )
    for t in sp_ngmix.METACAL_TYPES:
        assert res[t]["flags"] == 0
    r11 = (res["1p"]["g"][0] - res["1m"]["g"][0]) / 0.02
    r22 = (res["2p"]["g"][1] - res["2m"]["g"][1]) / 0.02
    g_cal = np.array([res["noshear"]["g"][0] / r11, res["noshear"]["g"][1] / r22])
    np.testing.assert_allclose(g_cal, [0.08, -0.04], atol=0.01)
