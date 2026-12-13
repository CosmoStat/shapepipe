"""GalSim noise-injection validation of the background-RMS ngmix weights.

Empirical back pressure for the per-pixel inverse-variance weights built
from the SExtractor BACKGROUND_RMS map (``prepare_ngmix_weights`` /
``make_ngmix_observation``): galaxies with known shape are drawn with
galsim, noise of *known* per-pixel variance is injected, and the stamps
are pushed through the module's own observation/weight building and
fitter configuration. Three statistics give the test teeth:

* **chi2per**: with weights equal to the true inverse variance, the mean
  reduced chi^2 of the fit residuals is 1 to ~0.5%. This is the absolute
  check — ngmix scales its parameter covariance by reduced chi^2
  (``pcov = pcov0 * s_sq`` in ``run_leastsq``), so *pulls cannot see* a
  mis-normalised weight map, but chi2per sees every wiring break
  measured here: normalisation off x4 -> 3.99, rms/variance confusion
  -> 13.2, inverted weights -> 1.5e5, transposed map -> 13.9, scalar
  sigma_mad fallback under a gradient -> 4.8 (all vs 1.00).
* **paired shape scatter**: under a strong RMS gradient (factor 8 across
  the galaxy), inverse-variance weights must beat the old
  MegaPipe-style binary weights (``bkg_rms=None``: binarised mask /
  sigma_mad^2) on the *same* noise realisations. Measured ratio ~0.59
  direct, ~0.68 through metacal; inverted or transposed weights push it
  above 1.6.
* **pulls and mean accuracy**: reported errors are usable (pull std ~1)
  and the recovered shape is unbiased within its standard error.

The error-calibration (pull/chi2per) assertions run on direct fits of
module-built observations because metacal's fixnoise step adds a second
noise field and deconvolution-correlated noise: even with perfect
weights and flat noise the metacal noshear pull std is ~1.5 (an ngmix
fixnoise property, independent of the weight wiring), so through-metacal
pulls test ngmix, not the weights. Accuracy and the ivar-vs-binary
scatter comparison are additionally asserted end-to-end through
``do_ngmix_metacal``.
"""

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
    make_runners,
    prepare_ngmix_weights,
    prepare_postage_stamps,
)

PIX_SCALE = 0.1857  # arcsec, CFIS convention
NPIX = 48
PSF_FWHM = 0.55  # arcsec
GAL_HLR = 0.5  # arcsec
GAL_FLUX = 2800.0  # S/N ~ 100 on flat noise
G_TRUE = np.array([0.03, -0.02])
SIGMA0 = 3.0  # base noise rms; deliberately != 1 so that any
# normalisation confusion (1/rms vs 1/rms^2, missing square, ...)
# shifts chi2per away from 1 instead of hiding at sigma = 1
N_REAL = 50
ACC_NSIGMA = 4.0  # accuracy tolerance in units of the standard error
# Deliberately loose: with 2N = 100 pulls the naive SE of the sample std
# is ~1/sqrt(200) ~ 0.071, but g1/g2 pulls within a realisation are
# correlated (empirical jackknife SE ~ 0.097), so 0.4 is ~4 sigma.
# Absolute error calibration is carried by the chi2per assertion, which a
# uniform 2x weight error fails (chi2per 0.50) while pulls pass (1.07).
PULL_STD_TOL = 4.0 / np.sqrt(2 * N_REAL)
CHI2_TOL = 0.05  # mean chi2per; smallest broken-wiring signature is 3.0

WCS = galsim.PixelScale(PIX_SCALE)


def rms_flat():
    """Constant noise map at SIGMA0."""
    return np.full((NPIX, NPIX), SIGMA0)


def rms_ramp():
    """Strong noise gradient: rms ramps x8 from SIGMA0 across the galaxy.

    The ramp runs through the stamp core (columns 20-28), the regime that
    motivated the rms weights: scalar noise estimates are wrong on both
    sides and flat weights average factor-64 variance differences.
    """
    x = np.broadcast_to(np.arange(NPIX, dtype=float), (NPIX, NPIX))
    return SIGMA0 * (1.0 + 7.0 * np.clip((x - 20.0) / 8.0, 0.0, 1.0))


def draw_stamp(rng, rms_map):
    """Known Gaussian galaxy x Gaussian PSF stamp with injected noise.

    Noise is drawn per pixel with the exact sigma of ``rms_map``, so the
    map fed to the module as BACKGROUND_RMS is the truth by construction.
    """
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
    return gal_im, psf_im


def fit_direct(gal, psf_im, bkg_rms, seed):
    """Fit one module-built Observation with the module's runner stack.

    Identical to ``do_ngmix_metacal`` minus the metacal image
    manipulation: same observation builder, same ``make_runners``
    configuration, plain Bootstrapper instead of MetacalBootstrapper.
    """
    rng = np.random.RandomState(seed)
    obs = make_ngmix_observation(
        gal,
        np.ones_like(gal),
        np.zeros_like(gal),
        psf_im,
        WCS.jacobian(),
        rng,
        bkg_rms=bkg_rms,
        centroid_source="hsm",
    )
    prior = get_prior(PIX_SCALE, rng)
    runner, psf_runner = make_runners(prior, GAL_FLUX, rng)
    boot = ngmix.bootstrap.Bootstrapper(
        runner=runner, psf_runner=psf_runner, ignore_failed_psf=True
    )
    obs_list = ngmix.observation.ObsList()
    obs_list.append(obs)
    return boot.go(obs_list)


def fit_metacal(gal, psf_im, bkg_rms, seed):
    """End-to-end module path: Postage_stamp -> do_ngmix_metacal noshear."""
    rng = np.random.RandomState(seed)
    stamp = Postage_stamp(bkg_sub=False)
    stamp.gals = [gal]
    stamp.psfs = [psf_im]
    stamp.weights = [np.ones_like(gal)]
    stamp.flags = [np.zeros_like(gal)]
    stamp.jacobs = [WCS.jacobian()]
    if bkg_rms is not None:
        stamp.bkg_rms = [bkg_rms]
    res, _, _ = do_ngmix_metacal(
        stamp, get_prior(PIX_SCALE, rng), GAL_FLUX, rng, centroid_source="hsm",
    )
    return res["noshear"]


def run_ensemble(fit_func, rms_map, use_ivar):
    """N_REAL seeded realisations; NaN rows mark failed fits (pairing-safe).

    Image seeds depend only on the realisation index, so ivar and binary
    runs over the same ``rms_map`` see identical noise: the scatter
    comparison is paired.
    """
    g = np.full((N_REAL, 2), np.nan)
    g_err = np.full((N_REAL, 2), np.nan)
    chi2per = np.full(N_REAL, np.nan)
    for i in range(N_REAL):
        gal, psf_im = draw_stamp(np.random.RandomState(1000 + i), rms_map)
        res = fit_func(gal, psf_im, rms_map if use_ivar else None, 5000 + i)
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
    """Mean recovered shape consistent with truth, per component.

    Tolerance is ACC_NSIGMA standard errors of the measured sample —
    nothing hand-tuned, it tightens automatically if the scatter drops.
    """
    resid = ens["resid"][ens["ok"]]
    bias = resid.mean(axis=0)
    std_err = resid.std(axis=0, ddof=1) / np.sqrt(len(resid))
    npt.assert_array_less(
        np.abs(bias),
        ACC_NSIGMA * std_err,
        err_msg=f"shape bias {bias} exceeds {ACC_NSIGMA} x SE {std_err}",
    )


def paired_scatter_ratio(ens_a, ens_b):
    """Std of shape residuals of a relative to b, on common successes.

    The std pools g1/g2 residuals about a pooled mean, so a small
    differential per-component bias inflates "scatter"; negligible at
    current magnitudes (~0.01 offsets vs ~0.07 scatter) and symmetric
    between numerator and denominator.
    """
    both = ens_a["ok"] & ens_b["ok"]
    return (
        ens_a["resid"][both].std(ddof=1) / ens_b["resid"][both].std(ddof=1)
    )


def test_direct_flat_ivar_unbiased(direct_flat_ivar):
    assert_unbiased(direct_flat_ivar)


def test_direct_ramp_ivar_unbiased(direct_ramp_ivar):
    assert_unbiased(direct_ramp_ivar)


def test_direct_ramp_binary_unbiased(direct_ramp_binary):
    """Binary weights are inefficient under a gradient, not biased."""
    assert_unbiased(direct_ramp_binary)


@pytest.mark.parametrize("case", ["direct_flat_ivar", "direct_ramp_ivar"])
def test_direct_ivar_pulls_calibrated(case, request):
    """Pull std == 1 within ~4 sigma: reported errors are real errors."""
    pull_std = request.getfixturevalue(case)["pulls"].std(ddof=1)
    assert abs(pull_std - 1.0) < PULL_STD_TOL, (
        f"{case}: pull std {pull_std:.3f} outside 1 +/- {PULL_STD_TOL:.2f}"
    )


@pytest.mark.parametrize("case", ["direct_flat_ivar", "direct_ramp_ivar"])
def test_direct_ivar_chi2_proves_absolute_normalisation(case, request):
    """Mean reduced chi^2 == 1: the weights are the true inverse variance.

    The one statistic ngmix's chi^2-rescaled covariance cannot launder.
    Every probed wiring break (normalisation, rms vs variance, inversion,
    transposition) lands at >= 3.0; correct wiring sits at 1.00 +/- 0.005.
    """
    mean_chi2 = request.getfixturevalue(case)["chi2per"].mean()
    assert abs(mean_chi2 - 1.0) < CHI2_TOL, (
        f"{case}: mean chi2per {mean_chi2:.3f} != 1 -> weight map is not"
        " the inverse of the injected per-pixel variance"
    )


def test_direct_ivar_beats_binary_under_noise_gradient(
    direct_ramp_ivar, direct_ramp_binary
):
    """The discriminating case: paired scatter ratio well below 1.

    Same noise realisations, only the weights differ. Measured ~0.59;
    binary parity gives 1.0, inverted/transposed weights give > 1.6, so
    the 0.8 threshold catches gross wiring failures (inversion, no
    downweighting). Functional-form errors that still downweight in the
    right direction — e.g. 1/rms instead of 1/rms^2 — pass the ratio
    (0.727 < 0.8) and are caught by the direct-layer chi2per assertion.
    """
    ratio = paired_scatter_ratio(direct_ramp_ivar, direct_ramp_binary)
    assert ratio < 0.8, (
        f"ivar/binary shape-scatter ratio {ratio:.3f} >= 0.8: rms weights"
        " give no precision gain under a factor-8 noise gradient"
    )


def test_metacal_flat_ivar_unbiased(metacal_flat_ivar):
    assert_unbiased(metacal_flat_ivar)


def test_metacal_ramp_ivar_unbiased(metacal_ramp_ivar):
    assert_unbiased(metacal_ramp_ivar)


def test_metacal_ivar_beats_binary_under_noise_gradient(
    metacal_ramp_ivar, metacal_ramp_binary
):
    """End-to-end through do_ngmix_metacal the ivar gain must survive.

    This pins the per-pixel fixnoise noise image: with the noise image
    drawn at a scalar median(rms) instead, fixnoise floods the low-noise
    half of the stamp and this ratio inverts to ~1.5 (ivar *worse* than
    binary). Measured ~0.68 with the per-pixel noise image.
    """
    ratio = paired_scatter_ratio(metacal_ramp_ivar, metacal_ramp_binary)
    assert ratio < 0.9, (
        f"metacal ivar/binary shape-scatter ratio {ratio:.3f} >= 0.9: the"
        " rms-weight advantage does not survive the metacal/fixnoise path"
    )


# ---------------------------------------------------------------------------
# PSF-observation weight (#749 / #774)
#
# make_ngmix_observation built the PSF observation weightless, so ngmix
# defaulted to unit weight on the unit-flux PSF stamp and the galaxy
# GPriorBA(0.4) prior shared with the PSF fitter swamped the likelihood. The
# recovered PSF *shape* then collapsed toward the prior (zero ellipticity).
# With the column grammar (#761) this corrupts the *_psf_orig diagnostic
# columns, fit from the original image PSF by average_original_psf. A finite
# flat weight = 1/PSF_NOISE**2 restores the likelihood. The fix touches only
# the diagnostic original-PSF fit (run with the galaxy prior); metacal fits the
# same psf_obs with a prior-free AdmomFitter, which is insensitive to a flat
# weight's scale, so the calibrated shear is unchanged.
# ---------------------------------------------------------------------------

PSF_SHEAR = (0.05, -0.03)  # injected PSF ellipticity for the recovery test


def _psf_orig_via_metacal(psf_noise, psf_shear=PSF_SHEAR, seed=7):
    """Run the real production path and return (HSM truth, psf_orig, resdict).

    Builds a sheared-PSF stamp with the module's own ``make_data`` simulator,
    pushes it through ``do_ngmix_metacal`` (which fits the original image PSF
    via ``average_original_psf`` into the ``*_psf_orig`` columns), under a
    given ``PSF_NOISE``. ``psf_noise=1.0`` reproduces the pre-fix unit weight.
    """
    import shapepipe.modules.ngmix_package.ngmix as ngm
    from shapepipe.testing.simulate import make_data

    old = ngm.PSF_NOISE
    ngm.PSF_NOISE = psf_noise
    try:
        rng = np.random.RandomState(seed)
        prior = get_prior(PIX_SCALE, rng)
        gals, psfs, _, weights, flags, jacobs = make_data(
            rng=np.random.RandomState(123), shear=(0.0, 0.0), noise=1e-5,
            n_epochs=2, img_size=51, psf_shear=psf_shear,
        )
        hsm = galsim.hsm.FindAdaptiveMom(galsim.Image(psfs[0], scale=PIX_SCALE))
        g_truth = np.array([hsm.observed_shape.g1, hsm.observed_shape.g2])
        stamp = Postage_stamp(bkg_sub=False)
        (stamp.gals, stamp.psfs, stamp.weights, stamp.flags, stamp.jacobs) = (
            gals, psfs, weights, flags, jacobs,
        )
        resdict, _psf_reconv, psf_orig = do_ngmix_metacal(
            stamp, prior, 1.0, rng, centroid_source="hsm",
        )
        return g_truth, psf_orig, resdict
    finally:
        ngm.PSF_NOISE = old


def test_make_ngmix_observation_psf_obs_is_weighted():
    """Structural guard: psf_obs carries the finite 1/PSF_NOISE**2 weight.

    The whole #749 fix is this weight; a regression to the weightless build
    (unit weight) is what we must never ship again.
    """
    from shapepipe.testing.simulate import make_data

    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=np.random.RandomState(123), shear=(0.0, 0.0), noise=1e-5,
        n_epochs=1, img_size=51, psf_shear=PSF_SHEAR,
    )
    obs = make_ngmix_observation(
        gals[0], weights[0], flags[0], psfs[0], jacobs[0],
        np.random.RandomState(0), centroid_source="hsm",
    )
    npt.assert_allclose(obs.psf.weight, 1.0 / PSF_NOISE ** 2)
    assert (obs.psf.weight > 1.0).all(), "PSF obs fell back to unit weight"


def test_psf_weight_recovers_original_psf_ellipticity():
    """#749 done-condition, end to end: *_psf_orig recovers the PSF shape.

    Through the real ``do_ngmix_metacal`` / ``average_original_psf`` path, the
    original-PSF ellipticity matches the injected PSF moment shape with the
    weight, and collapses toward the prior (zero) without it — the contrast
    that proves the weight is load-bearing for the diagnostic columns.
    """
    g_truth, psf_orig_w, _ = _psf_orig_via_metacal(PSF_NOISE)
    _, psf_orig_u, _ = _psf_orig_via_metacal(1.0)  # pre-fix unit weight

    # The fix: original-PSF column recovers the PSF moment shape.
    npt.assert_allclose(psf_orig_w["g_psf"], g_truth, atol=1e-3)

    # The bug it cures: weightless collapses the shape toward the prior.
    assert np.linalg.norm(psf_orig_u["g_psf"]) < 0.1 * np.linalg.norm(g_truth), (
        "weightless original-PSF fit did not collapse -- the #749 contrast is"
        " gone, so this test no longer proves the weight is load-bearing"
    )


def test_psf_weight_leaves_metacal_shear_invariant():
    """The fix must not move the calibration: metacal shear flat in PSF_NOISE.

    Metacal fits the same psf_obs with a prior-free AdmomFitter (then dilates
    to a round reconvolution kernel); a prior-free moment fit is insensitive to
    a flat weight's absolute scale, so every metacal-type shear is invariant to
    the diagnostic weight. Asserted bit-for-bit between the unit weight
    (pre-fix) and the shipped PSF_NOISE.
    """
    _, _, res_w = _psf_orig_via_metacal(PSF_NOISE)
    _, _, res_u = _psf_orig_via_metacal(1.0)
    for mtype in ("noshear", "1p", "1m", "2p", "2m"):
        npt.assert_allclose(
            res_w[mtype]["g"], res_u[mtype]["g"], rtol=0, atol=1e-6,
            err_msg=f"PSF-obs weight moved the metacal {mtype} shear",
        )


# ---------------------------------------------------------------------------
# Direct exposure-weight inverse variance (WEIGHT_SOURCE = "exposure_weight")
# ---------------------------------------------------------------------------


def test_exposure_weight_matches_equivalent_bkg_rms_and_ignores_invalid_rms():
    """exposure_weight uses weight directly and 1/sqrt(weight) for fixnoise."""
    n = 21
    rng_data = np.random.RandomState(42)
    gal = rng_data.normal(0.0, 2.5, (n, n))
    rms = np.linspace(1.5, 4.0, n)[None, :] * np.ones((n, 1))
    weight = 1.0 / rms ** 2
    flag = np.zeros((n, n), dtype=np.int32)
    # Mark a few defects: zero weight, negative weight, NaN weight, and flag.
    weight[2, 2] = 0.0
    weight[3, 5] = -1.0
    weight[4, 7] = np.nan
    flag[10, 12] = 1
    weight[10, 12] = 0.0
    gal[2, 2] = gal[3, 5] = gal[4, 7] = gal[10, 12] = 1e6

    # Equivalent bkg_rms representation on the same defects.
    rms_ref = np.where(np.isfinite(weight) & (weight > 0), rms, 0.0)
    w_ref_bin = np.where(np.isfinite(weight) & (weight > 0), 1.0, 0.0)

    gal_ew, w_ew, noise_ew = prepare_ngmix_weights(
        gal, weight, flag, np.random.RandomState(9),
        bkg_rms=np.full((n, n), np.nan),  # must be ignored
        weight_source="exposure_weight",
    )
    gal_rms, w_rms, noise_rms = prepare_ngmix_weights(
        gal, w_ref_bin, flag, np.random.RandomState(9),
        bkg_rms=rms_ref,
        weight_source="bkg_rms",
    )
    npt.assert_allclose(w_ew, w_rms, rtol=1e-12, atol=1e-12)
    npt.assert_allclose(gal_ew, gal_rms, rtol=1e-12, atol=1e-12)
    npt.assert_allclose(noise_ew, noise_rms, rtol=1e-12, atol=1e-12)

    # Defect mask under exposure_weight catches <=0/non-finite weight and
    # ignores invalid bkg_rms.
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
    """GalSim noise-injection check for weight_source='exposure_weight'.

    With weight = 1 / rms_ramp**2 and bkg_rms=None, direct fits must recover
    chi2per ~ 1 (absolute ivar normalisation) and metacal fits must beat
    binary weights under the x8 noise ramp (proving matching per-pixel
    fixnoise sigma 1/sqrt(weight)).
    """
    rms_map = rms_ramp()
    ivar_map = 1.0 / rms_map ** 2

    def fit_direct_ew(gal, psf_im, _unused, seed):
        rng = np.random.RandomState(seed)
        obs = make_ngmix_observation(
            gal, ivar_map, np.zeros_like(gal), psf_im, WCS.jacobian(), rng,
            bkg_rms=None, centroid_source="hsm",
            weight_source="exposure_weight",
        )
        prior = get_prior(PIX_SCALE, rng)
        runner, psf_runner = make_runners(prior, GAL_FLUX, rng)
        boot = ngmix.bootstrap.Bootstrapper(
            runner=runner, psf_runner=psf_runner, ignore_failed_psf=True
        )
        obs_list = ngmix.observation.ObsList()
        obs_list.append(obs)
        return boot.go(obs_list)

    def fit_metacal_ew(gal, psf_im, _unused, seed):
        rng = np.random.RandomState(seed)
        stamp = Postage_stamp(bkg_sub=False)
        stamp.gals = [gal]
        stamp.psfs = [psf_im]
        stamp.weights = [ivar_map]
        stamp.flags = [np.zeros_like(gal)]
        stamp.jacobs = [WCS.jacobian()]
        res, _, _ = do_ngmix_metacal(
            stamp, get_prior(PIX_SCALE, rng), GAL_FLUX, rng,
            centroid_source="hsm", weight_source="exposure_weight",
        )
        return res["noshear"]

    ens_direct = run_ensemble(fit_direct_ew, rms_map, use_ivar=False)
    assert_unbiased(ens_direct)
    mean_chi2 = ens_direct["chi2per"].mean()
    assert abs(mean_chi2 - 1.0) < CHI2_TOL, (
        f"exposure_weight direct mean chi2per {mean_chi2:.3f} != 1"
    )

    ens_mcal_ew = run_ensemble(fit_metacal_ew, rms_map, use_ivar=False)
    ens_mcal_bin = run_ensemble(fit_metacal, rms_map, use_ivar=False)
    assert_unbiased(ens_mcal_ew)
    ratio = paired_scatter_ratio(ens_mcal_ew, ens_mcal_bin)
    assert ratio < 0.9, (
        f"metacal exposure_weight/binary scatter ratio {ratio:.3f} >= 0.9"
    )


def test_prepare_postage_stamps_exposure_weight_skips_bkg_rms_and_rescales():
    """prepare_postage_stamps rescales weight by 1/Fscale^2 and ignores bkg_rms."""
    from types import SimpleNamespace
    from astropy.io import fits
    from astropy.wcs import WCS as AstropyWCS

    n = 51
    ra, dec = 150.0, 2.0
    wcs = AstropyWCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crval = [ra, dec]
    wcs.wcs.crpix = [n / 2, n / 2]
    wcs.wcs.cdelt = [-0.187 / 3600, 0.187 / 3600]
    fscale = 2.0
    header = fits.Header({"FSCALE": fscale}).tostring()

    rng = np.random.default_rng(7)
    gal = rng.normal(0.0, 1.0, (n, n))
    weight = np.full((n, n), 0.25)
    flag = np.zeros((n, n), dtype=np.int32)

    class _BoomDict:
        def __getitem__(self, _k):
            raise AssertionError("bkg_rms_vign_cat should not be read")

    vignet = SimpleNamespace(
        gal_vign_cat={"1": {"2100001-20": {
            "VIGNET": gal,
            "OFFSET": np.zeros(2),
            "SEG_VIGNET": np.ones((n, n), dtype=np.int32),
            "NEIGHBOUR": np.zeros((n, n), dtype=bool),
            "OFF_TILE": np.zeros((n, n), dtype=bool),
        }}},
        bkg_vign_cat=None,
        bkg_rms_vign_cat=_BoomDict(),
        psf_vign_cat={"1": {"2100001-20": {"VIGNET": np.ones((n, n))}}},
        weight_vign_cat={"1": {"2100001-20": {"VIGNET": weight}}},
        flag_vign_cat={"1": {"2100001-20": {"VIGNET": flag}}},
        f_wcs_file={"2100001": {20: {"WCS": wcs, "header": header}}},
    )
    tile_cat = SimpleNamespace(
        vign=None, seg=None, ra=np.array([ra]), dec=np.array([dec]),
        box_rank=np.zeros(1, dtype=int),
    )
    stamp = prepare_postage_stamps(
        vignet, 1, 0, tile_cat, bkg_sub=False,
        weight_source="exposure_weight",
    )
    assert len(stamp.weights) == 1
    npt.assert_allclose(stamp.weights[0], weight / fscale ** 2)
    assert stamp.bkg_rms == [None]
