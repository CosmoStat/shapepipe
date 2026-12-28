"""GalSim noise-injection validation of ngmix inverse-variance weights."""

import galsim
import ngmix
import numpy as np
import numpy.testing as npt
import pytest

from shapepipe.modules.ngmix_package.ngmix import (
    PSF_NOISE,
    Postage_stamp,
    defect_mask,
    do_ngmix_metacal,
    get_prior,
    make_ngmix_observation,
    prepare_ngmix_weights,
)

PIX_SCALE = 0.1857
NPIX = 48
PSF_FWHM = 0.55
GAL_HLR = 0.5
GAL_FLUX = 2800.0
G_TRUE = np.array([0.03, -0.02])
SIGMA0 = 3.0
N_REAL = 50
ACC_NSIGMA = 4.0
PULL_STD_TOL = 4.0 / np.sqrt(2 * N_REAL)
CHI2_TOL = 0.05

WCS = galsim.PixelScale(PIX_SCALE)


def rms_flat():
    return np.full((NPIX, NPIX), SIGMA0)


def rms_ramp():
    x = np.broadcast_to(np.arange(NPIX, dtype=float), (NPIX, NPIX))
    return SIGMA0 * (1.0 + 7.0 * np.clip((x - 20.0) / 8.0, 0.0, 1.0))


def draw_stamp(rng, rms_map):
    dy, dx = rng.uniform(low=-PIX_SCALE / 2, high=PIX_SCALE / 2, size=2)
    psf = galsim.Gaussian(fwhm=PSF_FWHM)
    obj = galsim.Convolve(
        psf,
        galsim.Gaussian(half_light_radius=GAL_HLR, flux=GAL_FLUX).shear(
            g1=G_TRUE[0], g2=G_TRUE[1]
        ),
    ).shift(dx, dy)
    gal_im = obj.drawImage(nx=NPIX, ny=NPIX, wcs=WCS).array.astype(np.float64)
    psf_im = psf.drawImage(nx=NPIX, ny=NPIX, wcs=WCS).array.astype(np.float64)
    gal_im += rng.normal(size=gal_im.shape) * rms_map
    psf_im += rng.normal(scale=1e-6, size=psf_im.shape)
    offset = np.array([dy / PIX_SCALE, dx / PIX_SCALE])
    return gal_im, psf_im, offset


def _direct_runners(prior, rng):
    fitter = ngmix.fitting.Fitter(model="gauss", prior=prior)
    guesser = ngmix.guessers.TPSFFluxAndPriorGuesser(rng=rng, T=0.25, prior=prior)
    psf_fitter = ngmix.fitting.Fitter(model="gauss", prior=prior)
    psf_guesser = ngmix.guessers.TFluxGuesser(rng=rng, T=0.25, flux=1.0, prior=prior)
    return (
        ngmix.runners.Runner(fitter=fitter, guesser=guesser, ntry=5),
        ngmix.runners.PSFRunner(fitter=psf_fitter, guesser=psf_guesser, ntry=2),
    )


def fit_direct(gal, psf_im, offset, bkg_rms, seed):
    rng = np.random.RandomState(seed)
    obs = make_ngmix_observation(
        gal, np.ones_like(gal), np.zeros_like(gal), psf_im, WCS.jacobian(),
        rng, bkg_rms=bkg_rms, offset=offset,
    )
    prior = get_prior(PIX_SCALE, rng)
    runner, psf_runner = _direct_runners(prior, rng)
    boot = ngmix.bootstrap.Bootstrapper(
        runner=runner, psf_runner=psf_runner, ignore_failed_psf=True
    )
    obs_list = ngmix.observation.ObsList()
    obs_list.append(obs)
    return boot.go(obs_list)


def fit_metacal(gal, psf_im, offset, bkg_rms, seed):
    rng = np.random.RandomState(seed)
    stamp = Postage_stamp(bkg_sub=False)
    stamp.gals = [gal]
    stamp.psfs = [psf_im]
    stamp.weights = [np.ones_like(gal)]
    stamp.flags = [np.zeros_like(gal)]
    stamp.jacobs = [WCS.jacobian()]
    stamp.offsets = [offset]
    if bkg_rms is not None:
        stamp.bkg_rms = [bkg_rms]
    try:
        res, _, _ = do_ngmix_metacal(stamp, get_prior(PIX_SCALE, rng), rng)
    except ZeroDivisionError:
        return {"flags": 1}
    return res["noshear"]


def run_ensemble(fit_func, rms_map, use_ivar):
    g = np.full((N_REAL, 2), np.nan)
    g_err = np.full((N_REAL, 2), np.nan)
    chi2per = np.full(N_REAL, np.nan)
    for i in range(N_REAL):
        gal, psf_im, offset = draw_stamp(np.random.RandomState(1000 + i), rms_map)
        res = fit_func(gal, psf_im, offset, rms_map if use_ivar else None, 5000 + i)
        if res["flags"] != 0:
            continue
        g[i] = res["g"]
        g_err[i] = np.sqrt(np.diag(res["g_cov"]))
        chi2per[i] = res.get("chi2per", np.nan)
    ok = np.isfinite(g[:, 0])
    assert ok.mean() >= 0.9, f"fit failure rate {1 - ok.mean():.0%} > 10%"
    return {
        "ok": ok,
        "resid": g - G_TRUE,
        "pulls": ((g - G_TRUE) / g_err)[ok].ravel(),
        "chi2per": chi2per[ok],
    }


@pytest.fixture(scope="module")
def direct_flat_ivar():
    return run_ensemble(fit_direct, rms_flat(), use_ivar=True)


@pytest.fixture(scope="module")
def direct_ramp_ivar():
    return run_ensemble(fit_direct, rms_ramp(), use_ivar=True)


@pytest.fixture(scope="module")
def direct_ramp_binary():
    return run_ensemble(fit_direct, rms_ramp(), use_ivar=False)


@pytest.fixture(scope="module")
def metacal_flat_ivar():
    return run_ensemble(fit_metacal, rms_flat(), use_ivar=True)


@pytest.fixture(scope="module")
def metacal_ramp_ivar():
    return run_ensemble(fit_metacal, rms_ramp(), use_ivar=True)


@pytest.fixture(scope="module")
def metacal_ramp_binary():
    return run_ensemble(fit_metacal, rms_ramp(), use_ivar=False)


def assert_unbiased(ens):
    resid = ens["resid"][ens["ok"]]
    bias = resid.mean(axis=0)
    std_err = resid.std(axis=0, ddof=1) / np.sqrt(len(resid))
    npt.assert_array_less(
        np.abs(bias),
        ACC_NSIGMA * std_err,
        err_msg=f"shape bias {bias} exceeds {ACC_NSIGMA} x SE {std_err}",
    )


def paired_scatter_ratio(ens_a, ens_b):
    both = ens_a["ok"] & ens_b["ok"]
    return ens_a["resid"][both].std(ddof=1) / ens_b["resid"][both].std(ddof=1)


def test_direct_flat_ivar_unbiased(direct_flat_ivar):
    assert_unbiased(direct_flat_ivar)


def test_direct_ramp_ivar_unbiased(direct_ramp_ivar):
    assert_unbiased(direct_ramp_ivar)


def test_direct_ramp_binary_unbiased(direct_ramp_binary):
    assert_unbiased(direct_ramp_binary)


@pytest.mark.parametrize("case", ["direct_flat_ivar", "direct_ramp_ivar"])
def test_direct_ivar_pulls_calibrated(case, request):
    pull_std = request.getfixturevalue(case)["pulls"].std(ddof=1)
    assert abs(pull_std - 1.0) < PULL_STD_TOL


@pytest.mark.parametrize("case", ["direct_flat_ivar", "direct_ramp_ivar"])
def test_direct_ivar_chi2_proves_absolute_normalisation(case, request):
    mean_chi2 = request.getfixturevalue(case)["chi2per"].mean()
    assert abs(mean_chi2 - 1.0) < CHI2_TOL


def test_direct_ivar_beats_binary_under_noise_gradient(
    direct_ramp_ivar, direct_ramp_binary
):
    assert paired_scatter_ratio(direct_ramp_ivar, direct_ramp_binary) < 0.8


def test_metacal_flat_ivar_unbiased(metacal_flat_ivar):
    assert_unbiased(metacal_flat_ivar)


def test_metacal_ramp_ivar_unbiased(metacal_ramp_ivar):
    assert_unbiased(metacal_ramp_ivar)


@pytest.mark.parametrize("case", ["metacal_flat_ivar", "metacal_ramp_ivar"])
def test_metacal_ivar_pulls_calibrated(case, request):
    """The quoted errors are the scatter on metacalibrated images too, whose
    chi2/dof is far below one."""
    pull_std = request.getfixturevalue(case)["pulls"].std(ddof=1)
    assert abs(pull_std - 1.0) < PULL_STD_TOL


def test_metacal_ivar_beats_binary_under_noise_gradient(
    metacal_ramp_ivar, metacal_ramp_binary
):
    assert paired_scatter_ratio(metacal_ramp_ivar, metacal_ramp_binary) < 0.9


PSF_SHEAR = (0.05, -0.03)


def _psf_orig_via_metacal(psf_noise, psf_shear=PSF_SHEAR, seed=7):
    import shapepipe.modules.ngmix_package.ngmix as ngm
    from shapepipe.testing.simulate import make_data

    old = ngm.PSF_NOISE
    ngm.PSF_NOISE = psf_noise
    try:
        rng = np.random.RandomState(seed)
        prior = get_prior(PIX_SCALE, rng)
        gals, psfs, _, weights, flags, jacobs, centers = make_data(
            rng=np.random.RandomState(123), shear=(0.0, 0.0), noise=1e-5,
            n_epochs=2, img_size=51, psf_shear=psf_shear, return_centers=True,
        )
        hsm = galsim.hsm.FindAdaptiveMom(galsim.Image(psfs[0], scale=PIX_SCALE))
        g_truth = np.array([hsm.observed_shape.g1, hsm.observed_shape.g2])
        stamp = Postage_stamp(bkg_sub=False)
        stamp.gals, stamp.psfs, stamp.weights, stamp.flags, stamp.jacobs = (
            gals, psfs, weights, flags, jacobs,
        )
        stamp.offsets = [np.array([c.y - 26.0, c.x - 26.0]) for c in centers]
        resdict, _psf_reconv, psf_orig = do_ngmix_metacal(stamp, prior, rng)
        return g_truth, psf_orig, resdict
    finally:
        ngm.PSF_NOISE = old


def test_make_ngmix_observation_psf_obs_is_weighted():
    from shapepipe.testing.simulate import make_data

    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=np.random.RandomState(123), shear=(0.0, 0.0), noise=1e-5,
        n_epochs=1, img_size=51, psf_shear=PSF_SHEAR,
    )
    obs = make_ngmix_observation(
        gals[0], weights[0], flags[0], psfs[0], jacobs[0],
        np.random.RandomState(0), offset=np.zeros(2),
    )
    npt.assert_allclose(obs.psf.weight, 1.0 / PSF_NOISE ** 2)
    assert (obs.psf.weight > 1.0).all()


def test_psf_weight_recovers_original_psf_ellipticity():
    g_truth, psf_orig_w, _ = _psf_orig_via_metacal(PSF_NOISE)
    _, psf_orig_u, _ = _psf_orig_via_metacal(1.0)
    npt.assert_allclose(psf_orig_w["g_psf"], g_truth, atol=1e-3)
    assert np.linalg.norm(psf_orig_u["g_psf"]) < 0.1 * np.linalg.norm(g_truth)


def test_psf_weight_leaves_metacal_shear_invariant():
    _, _, res_w = _psf_orig_via_metacal(PSF_NOISE)
    _, _, res_u = _psf_orig_via_metacal(1.0)
    for mtype in ("noshear", "1p", "1m", "2p", "2m"):
        npt.assert_allclose(res_w[mtype]["g"], res_u[mtype]["g"], rtol=0, atol=1e-6)


def test_exposure_weight_matches_equivalent_bkg_rms_and_ignores_invalid_rms():
    n = 21
    rng_data = np.random.RandomState(42)
    gal = rng_data.normal(0.0, 2.5, (n, n))
    rms = np.linspace(1.5, 4.0, n)[None, :] * np.ones((n, 1))
    weight = 1.0 / rms ** 2
    flag = np.zeros((n, n), dtype=np.int32)
    weight[2, 2] = 0.0
    weight[3, 5] = -1.0
    weight[4, 7] = np.nan
    flag[10, 12] = 1
    weight[10, 12] = 0.0
    gal[2, 2] = gal[3, 5] = gal[4, 7] = gal[10, 12] = 1e6

    rms_ref = np.where(np.isfinite(weight) & (weight > 0), rms, 0.0)
    w_ref_bin = np.where(np.isfinite(weight) & (weight > 0), 1.0, 0.0)

    gal_ew, w_ew, noise_ew = prepare_ngmix_weights(
        gal, weight, flag, np.random.RandomState(9),
        bkg_rms=np.full((n, n), np.nan), weight_source="exposure_weight",
    )
    gal_rms, w_rms, noise_rms = prepare_ngmix_weights(
        gal, w_ref_bin, flag, np.random.RandomState(9),
        bkg_rms=rms_ref, weight_source="bkg_rms",
    )
    npt.assert_allclose(w_ew, w_rms, rtol=1e-12, atol=1e-12)
    npt.assert_allclose(gal_ew, gal_rms, rtol=1e-12, atol=1e-12)
    npt.assert_allclose(noise_ew, noise_rms, rtol=1e-12, atol=1e-12)

    dm = defect_mask(
        weight, flag, bkg_rms=np.full((n, n), np.nan),
        weight_source="exposure_weight",
    )
    expected_dm = (~np.isfinite(weight)) | (weight <= 0) | (flag != 0)
    npt.assert_array_equal(dm, expected_dm)

    with pytest.raises(ValueError, match="WEIGHT_SOURCE"):
        prepare_ngmix_weights(
            gal, weight, flag, np.random.RandomState(0), weight_source="bogus"
        )
    with pytest.raises(ValueError, match="WEIGHT_SOURCE"):
        defect_mask(weight, flag, weight_source="bogus")


def test_exposure_weight_direct_chi2_and_metacal_ramp_gain():
    rms_map = rms_ramp()
    ivar_map = 1.0 / rms_map ** 2

    def fit_direct_ew(gal, psf_im, offset, _unused, seed):
        rng = np.random.RandomState(seed)
        obs = make_ngmix_observation(
            gal, ivar_map, np.zeros_like(gal), psf_im, WCS.jacobian(), rng,
            bkg_rms=None, offset=offset, weight_source="exposure_weight",
        )
        prior = get_prior(PIX_SCALE, rng)
        runner, psf_runner = _direct_runners(prior, rng)
        boot = ngmix.bootstrap.Bootstrapper(
            runner=runner, psf_runner=psf_runner, ignore_failed_psf=True
        )
        obs_list = ngmix.observation.ObsList()
        obs_list.append(obs)
        return boot.go(obs_list)

    def fit_metacal_ew(gal, psf_im, offset, _unused, seed):
        rng = np.random.RandomState(seed)
        stamp = Postage_stamp(bkg_sub=False)
        stamp.gals = [gal]
        stamp.psfs = [psf_im]
        stamp.weights = [ivar_map]
        stamp.flags = [np.zeros_like(gal)]
        stamp.jacobs = [WCS.jacobian()]
        stamp.offsets = [offset]
        try:
            res, _, _ = do_ngmix_metacal(
                stamp, get_prior(PIX_SCALE, rng), rng,
                weight_source="exposure_weight",
            )
        except ZeroDivisionError:
            return {"flags": 1}
        return res["noshear"]

    ens_direct = run_ensemble(fit_direct_ew, rms_map, use_ivar=False)
    assert_unbiased(ens_direct)
    assert abs(ens_direct["chi2per"].mean() - 1.0) < CHI2_TOL

    ens_mcal_ew = run_ensemble(fit_metacal_ew, rms_map, use_ivar=False)
    ens_mcal_bin = run_ensemble(fit_metacal, rms_map, use_ivar=False)
    assert_unbiased(ens_mcal_ew)
    assert paired_scatter_ratio(ens_mcal_ew, ens_mcal_bin) < 0.9
