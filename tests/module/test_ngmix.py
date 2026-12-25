"""UNIT TESTS FOR MODULE PACKAGE: NGMIX."""

from pathlib import Path
from types import SimpleNamespace

from astropy.io import fits
from astropy.wcs import WCS
import galsim
from hypothesis import given
from hypothesis import strategies as st
import numpy as np
import numpy.testing as npt
import pytest

from shapepipe.modules.ngmix_package.ngmix import (
    Ngmix,
    Postage_stamp,
    do_ngmix_metacal,
    get_galsim_jacobian,
    get_mcal_flags,
    get_prior,
    log_run_health,
    make_ngmix_observation,
    position_seed,
    prepare_ngmix_weights,
    rescale_epoch_fluxes,
    stamp_pixel_scale,
)
from shapepipe.testing.simulate import make_data


class _RecordingLogger:
    def __init__(self):
        self.errors = []
        self.messages = []

    def error(self, msg):
        self.errors.append(msg)

    def info(self, msg, *_args, **_kwargs):
        self.messages.append(msg)

    def warning(self, msg, *_args, **_kwargs):
        self.messages.append(msg)


def _metacal_noshear_g(seed):
    rng = np.random.RandomState(seed)
    prior = get_prior(0.1857, rng)
    gals, psfs, _, weights, flags, jacobs, centers = make_data(
        rng=np.random.RandomState(123),
        shear=(0.02, 0.0),
        noise=1e-4,
        n_epochs=2,
        img_size=51,
        return_centers=True,
    )
    stamp = Postage_stamp(bkg_sub=False)
    stamp.gals, stamp.psfs, stamp.weights, stamp.flags, stamp.jacobs = (
        gals, psfs, weights, flags, jacobs,
    )
    stamp.offsets = [np.array([c.y - 26.0, c.x - 26.0]) for c in centers]
    res, _, _ = do_ngmix_metacal(stamp, prior, rng)
    return np.asarray(res["noshear"]["g"])


def test_metacal_is_reproducible_with_fixed_seed():
    """Same seed produces identical metacal shear."""
    npt.assert_array_equal(_metacal_noshear_g(42), _metacal_noshear_g(42))


_ra = st.floats(min_value=0.0, max_value=359.999, allow_nan=False)
_dec = st.floats(min_value=-40.0, max_value=40.0, allow_nan=False)
_ccd = st.integers(min_value=0, max_value=39)


@given(_ra, _dec, _ccd)
def test_position_seed_in_valid_randomstate_range(ra, dec, ccd):
    seed = position_seed(ra, dec, ccd)
    assert 0 <= seed < 2 ** 32


@given(_ra, _dec, _ccd, st.floats(min_value=-1.4, max_value=1.4))
def test_position_seed_invariant_to_sub_box_jitter(ra, dec, ccd, jitter_arcsec):
    ra_c = (np.floor(ra * 3600 / 3) * 3 + 1.5) / 3600
    dec_c = (np.floor(dec * 3600 / 3) * 3 + 1.5) / 3600
    base = position_seed(ra_c, dec_c, ccd)
    jittered = position_seed(
        ra_c + jitter_arcsec / 3600, dec_c + jitter_arcsec / 3600, ccd
    )
    assert base == jittered


@given(_ra, _dec, _ccd)
def test_position_seed_distinguishes_adjacent_boxes(ra, dec, ccd):
    ra_c = (np.floor(ra * 3600 / 3) * 3 + 1.5) / 3600
    dec_c = (np.floor(dec * 3600 / 3) * 3 + 1.5) / 3600
    base = position_seed(ra_c, dec_c, ccd)
    assert position_seed(ra_c + 3 / 3600, dec_c, ccd) != base
    assert position_seed(ra_c, dec_c + 3 / 3600, ccd) != base


def test_position_seed_resolves_fabian_anti_diagonal_collision():
    ra_a, dec_a = (10 - 1 + 0.5) / 1200, (20 - 2 + 0.5) / 1200
    ra_b, dec_b = (11 - 1 + 0.5) / 1200, (19 - 2 + 0.5) / 1200
    assert position_seed(ra_a, dec_a, 0) != position_seed(ra_b, dec_b, 0)


RECONV_PSF_G = [0.001, 0.002]
RECONV_PSF_G_ERR = [1e-5, 1e-5]
ORIG_PSF_G = [0.004, -0.003]
ORIG_PSF_G_ERR = [2e-5, 3e-5]
ORIG_PSF_T = 0.07
ORIG_PSF_T_ERR = 0.0008


def _fake_metacal_result(T, T_err, T_psf, T_psf_err):
    per_type = {
        "nfev": 1,
        "g": [0.01, -0.02],
        "g_cov": np.diag([1e-4, 1e-4]),
        "T": T,
        "T_err": T_err,
        "flux": 100.0,
        "flux_err": 1.0,
        "s2n": 50.0,
        "flags": 0,
        "pars": [0.0, 0.0, 0.01, -0.02, T, 100.0],
        "detected": 1,
        "det_status": 1,
        "det_nu": 20.0,
        "det_area": 15,
        "det_u": 0.0,
        "det_v": 0.0,
        "det_unshear": np.eye(2),
    }
    res = {
        "obj_id": 1,
        "ra_stamp": 180.0,
        "dec_stamp": 30.0,
        "n_epoch_model": 1,
        "n_epoch_failed": 0,
        "mcal_types_fail": 0,
        "neighbour_flag": -1,
        "n_epoch_interp": 0,
        "imaflags_iso": -1,
        "n_epoch_interp_iso": -1,
        "min_dist_interp": -1.0,
        "min_dist_noisefill": -1.0,
        "g1_psf_orig": ORIG_PSF_G[0],
        "g2_psf_orig": ORIG_PSF_G[1],
        "g1_err_psf_orig": ORIG_PSF_G_ERR[0],
        "g2_err_psf_orig": ORIG_PSF_G_ERR[1],
        "T_psf_orig": ORIG_PSF_T,
        "T_err_psf_orig": ORIG_PSF_T_ERR,
        "g1_psf_reconv": RECONV_PSF_G[0],
        "g2_psf_reconv": RECONV_PSF_G[1],
        "g1_err_psf_reconv": RECONV_PSF_G_ERR[0],
        "g2_err_psf_reconv": RECONV_PSF_G_ERR[1],
        "T_psf_reconv": T_psf,
        "T_err_psf_reconv": T_psf_err,
        "mcal_flags": 0,
    }
    res.update({name: dict(per_type) for name in ("1m", "1p", "2m", "2p", "noshear")})
    return res


def test_compile_results_size_and_psf_families_are_unaliased():
    T, T_err = 0.18, 0.02
    T_psf, T_psf_err = 0.09, 0.001

    inst = object.__new__(Ngmix)
    inst._zero_point = 30.0
    noshear = inst.compile_results(
        [_fake_metacal_result(T, T_err, T_psf, T_psf_err)]
    )["noshear"]

    npt.assert_allclose(noshear["T"], [T])
    npt.assert_allclose(noshear["T_err"], [T_err])
    npt.assert_allclose(noshear["T_psf_reconv"], [T_psf])
    npt.assert_allclose(noshear["T_err_psf_reconv"], [T_psf_err])
    npt.assert_allclose(noshear["T_psf_orig"], [ORIG_PSF_T])
    npt.assert_allclose(noshear["T_err_psf_orig"], [ORIG_PSF_T_ERR])
    assert noshear["T_psf_orig"] != noshear["T_psf_reconv"]
    npt.assert_allclose(noshear["g1_psf_reconv"], [RECONV_PSF_G[0]])
    npt.assert_allclose(noshear["g1_psf_orig"], [ORIG_PSF_G[0]])
    assert noshear["g1_psf_orig"] != noshear["g1_psf_reconv"]
    assert noshear["g2_psf_orig"] != noshear["g2_psf_reconv"]


def test_log_mean_ellipticity_reads_compiled_reconvolution_psf(tmp_path):
    inst = object.__new__(Ngmix)
    inst._zero_point = 30.0
    inst._output_dir = str(tmp_path)
    inst._file_number_string = "-000-000"
    messages, warnings = [], []
    inst._w_log = SimpleNamespace(info=messages.append, warning=warnings.append)
    kept = _fake_metacal_result(0.18, 0.02, 0.09, 0.001)
    rejected = _fake_metacal_result(0.05, 0.01, 0.2, 0.001)
    rejected["obj_id"] = 2
    rejected["noshear"]["g"] = [-0.3, 0.4]
    compiled = inst.compile_results([kept, rejected])
    assert "Tpsf" not in compiled["noshear"]
    inst.save_results(compiled)
    path = Path(inst.get_output_path(str(tmp_path)))
    before = path.read_bytes()

    inst.log_mean_ellipticity()

    assert not warnings
    assert any("no cuts (N=2)" in line for line in messages)
    selected = [line for line in messages if "T/T_psf_reconv" in line]
    assert len(selected) == 1
    assert "(N=1)" in selected[0]
    assert "<e1> = +1.0000e-02" in selected[0]
    assert "<e2> = -2.0000e-02" in selected[0]
    assert path.read_bytes() == before


def test_compile_results_nan_fills_failed_fit_types():
    res = _fake_metacal_result(0.18, 0.02, 0.09, 0.001)
    res["1p"] = {"flags": 0x8, "nfev": 5}
    res["mcal_types_fail"] = 1
    res["mcal_flags"] = get_mcal_flags(res)

    inst = object.__new__(Ngmix)
    inst._zero_point = 30.0
    out = inst.compile_results([res])

    failed = out["1p"]
    for col in (
        "g1", "g2", "g1_err", "g2_err", "T", "T_err", "flux", "flux_err",
        "s2n", "mag", "mag_err",
    ):
        assert np.isnan(failed[col]).all(), col
    assert failed["flags"] == [0x8]
    assert failed["mcal_flags"] == [0x8]
    npt.assert_allclose(failed["T_psf_orig"], [ORIG_PSF_T])
    npt.assert_allclose(failed["T_psf_reconv"], [0.09])
    npt.assert_allclose(out["noshear"]["flux"], [100.0])
    assert out["noshear"]["flags"] == [0]
    assert out["noshear"]["mcal_flags"] == [0x8]


def test_get_mcal_flags_ors_per_type_fit_flags():
    res = {
        name: {"flags": 0, "g": [0.01, -0.02]}
        for name in ("noshear", "1p", "1m", "2p", "2m")
    }
    assert get_mcal_flags(res) == 0
    res["1p"]["flags"] = 0x8
    res["2m"]["flags"] = 0x2
    assert get_mcal_flags(res) == 0xA


@pytest.mark.parametrize(
    "count, n_fitted, n_flagged, n_errors",
    [(10, 0, 0, 1), (10, 10, 10, 1), (10, 9, 1, 0)],
)
def test_log_run_health_logs_wholesale_failure_without_raising(
    count, n_fitted, n_flagged, n_errors
):
    w_log = _RecordingLogger()
    log_run_health(w_log, count=count, n_fitted=n_fitted, n_flagged=n_flagged)
    assert len(w_log.errors) == n_errors


def test_stamp_pixel_scale_reads_a_rotated_flipped_wcs():
    scale, angle = 0.187, np.radians(30.0)
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crval = [180.0, 30.0]
    wcs.wcs.crpix = [100.0, 100.0]
    wcs.wcs.cd = scale / 3600 * np.array([
        [-np.cos(angle), np.sin(angle)],
        [np.sin(angle), np.cos(angle)],
    ])
    jac = get_galsim_jacobian(wcs, 180.0, 30.0)
    assert stamp_pixel_scale([jac]) == pytest.approx(scale, rel=1e-6)


def test_reconv_psf_is_rounder_and_larger_than_orig_on_elliptical_psf():
    rng = np.random.RandomState(7)
    prior = get_prior(0.1857, rng)
    gals, psfs, _, weights, flags, jacobs, centers = make_data(
        rng=np.random.RandomState(123), shear=(0.0, 0.0), noise=1e-5,
        n_epochs=2, img_size=51, psf_shear=(0.05, -0.04), return_centers=True,
    )
    stamp = Postage_stamp(bkg_sub=False)
    stamp.gals, stamp.psfs, stamp.weights, stamp.flags, stamp.jacobs = (
        gals, psfs, weights, flags, jacobs,
    )
    stamp.offsets = [np.array([c.y - 26.0, c.x - 26.0]) for c in centers]
    _, psf_reconv, psf_orig = do_ngmix_metacal(stamp, prior, rng)
    assert psf_reconv["T_psf"] > psf_orig["T_psf"]
    assert np.hypot(*psf_reconv["g_psf"]) < np.hypot(*psf_orig["g_psf"])


def test_weight_map_recovers_injected_inverse_variance():
    noise = 1e-3
    gals, _, _, weights, flags, _ = make_data(
        rng=np.random.RandomState(123), shear=(0.0, 0.0), noise=noise,
        n_epochs=1, img_size=201,
    )
    _, weight_map, _ = prepare_ngmix_weights(
        gals[0], weights[0], flags[0], np.random.RandomState(0)
    )
    npt.assert_allclose(np.median(weight_map[weight_map > 0]), 1.0 / noise**2, rtol=0.15)


def test_background_rms_builds_per_pixel_inverse_variance():
    gal = np.ones((3, 3))
    weight = np.ones((3, 3))
    flag = np.zeros((3, 3))
    bkg_rms = np.array([[1.0, 2.0, 4.0], [0.5, 0.0, np.nan], [3.0, 2.0, 1.0]])
    weight[2, 0] = 0
    flag[2, 1] = 1
    _, weight_map, noise_img = prepare_ngmix_weights(
        gal, weight, flag, np.random.RandomState(0), bkg_rms=bkg_rms
    )
    expected = np.array([[1.0, 0.0, 0.0625], [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    npt.assert_allclose(weight_map, expected)
    assert noise_img.shape == gal.shape


def test_rescale_epoch_fluxes_scales_background_rms_like_image_counts():
    header = fits.Header()
    header["FSCALE"] = 2.0
    gal_s, wt_s, rms_s = rescale_epoch_fluxes(
        np.ones((2, 2)), np.ones((2, 2)) * 8.0, header, np.ones((2, 2)) * 3.0,
    )
    npt.assert_allclose(gal_s, 2.0)
    npt.assert_allclose(wt_s, 2.0)
    npt.assert_allclose(rms_s, 6.0)


def test_spatially_varying_rms_survives_rescale_to_observation():
    img_size = 51
    yy, xx = np.mgrid[:img_size, :img_size]
    rms = 1e-3 * (1.0 + 1.5 * xx / (img_size - 1) + 0.5 * yy / (img_size - 1))
    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=np.random.RandomState(123), shear=(0.0, 0.0), noise=rms,
        n_epochs=1, img_size=img_size,
    )
    weights[0][:3, :3] = 0.0
    flags[0][-3:, -3:] = 8
    header = fits.Header({"FSCALE": 2.0})
    gal_s, wt_s, rms_s = rescale_epoch_fluxes(gals[0], weights[0], header, bkg_rms=rms)
    obs = make_ngmix_observation(
        gal_s, wt_s, flags[0], psfs[0], jacobs[0],
        np.random.RandomState(0), bkg_rms=rms_s, offset=np.zeros(2),
    )
    good = (weights[0] != 0) & (flags[0] == 0)
    expected = np.zeros_like(rms)
    expected[good] = 1.0 / (header["FSCALE"] * rms[good]) ** 2
    npt.assert_allclose(obs.weight, expected)


def test_constant_stamp_fallback_yields_finite_zero_weights():
    with np.errstate(divide="raise", invalid="raise"):
        _, weight_map, _ = prepare_ngmix_weights(
            np.ones((4, 4)), np.zeros((4, 4)), np.zeros((4, 4)),
            np.random.RandomState(0),
        )
    npt.assert_array_equal(weight_map, 0.0)


def _one_epoch_stamp():
    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=np.random.RandomState(1), shear=(0.0, 0.0), noise=1e-5,
        n_epochs=1, img_size=51, psf_shear=(0.0, 0.0),
    )
    return gals[0], weights[0], flags[0], psfs[0], jacobs[0]


def test_wcs_centroid_uses_stored_offset():
    gal, weight, flag, psf, jacob = _one_epoch_stamp()
    offset = np.array([0.3, -0.2])
    obs = make_ngmix_observation(
        gal, weight, flag, psf, jacob, np.random.RandomState(7), offset=offset,
    )
    center = (gal.shape[0] - 1) / 2
    npt.assert_allclose(obs.jacobian.get_cen(), [center + offset[0], center + offset[1]])


def test_wcs_centroid_requires_offset():
    gal, weight, flag, psf, jacob = _one_epoch_stamp()
    with pytest.raises(ValueError, match="offset"):
        make_ngmix_observation(
            gal, weight, flag, psf, jacob, np.random.RandomState(7), offset=None,
        )


def test_failed_epoch_is_dropped_not_the_object():
    rng = np.random.RandomState(5)
    gals, psfs, _, weights, flags, jacobs, centers = make_data(
        rng=np.random.RandomState(123), shear=(0.02, 0.0), noise=1e-4,
        n_epochs=3, img_size=51, return_centers=True,
    )
    gals = [np.array(g, dtype=float) for g in gals]
    flags = [np.array(f) for f in flags]
    flags[1][5, 5] = 1
    gals[1][4:7, 4:7] = np.nan
    gals[1][5, 5] = 0.0
    stamp = Postage_stamp(bkg_sub=False)
    stamp.gals, stamp.psfs, stamp.weights, stamp.flags, stamp.jacobs = (
        gals, psfs, weights, flags, jacobs,
    )
    stamp.offsets = [np.array([c.y - 26.0, c.x - 26.0]) for c in centers]
    stamp.bkg_rms = [np.full(g.shape, 1e-4) for g in gals]
    stamp.epoch_names = ["2000001-1", "2000002-1", "2000003-1"]

    res, psf_res, _ = do_ngmix_metacal(stamp, get_prior(0.1857, rng), rng)
    assert [name for name, _ in stamp.epoch_failures] == ["2000002-1"]
    assert isinstance(stamp.epoch_failures[0][1], RuntimeError)
    assert psf_res["n_epoch"] == 2
    assert res["noshear"]["flags"] == 0
    assert np.all(np.isfinite(res["noshear"]["g"]))


def test_psf_offset_moves_both_jacobian_origins():
    gal, weight, flag, psf, jacob = _one_epoch_stamp()
    offset = np.array([0.3, -0.2])
    obs = make_ngmix_observation(
        gal, weight, flag, psf, jacob, np.random.RandomState(7),
        offset=offset, psf_offset=offset,
    )
    center = (gal.shape[0] - 1) / 2
    npt.assert_allclose(obs.jacobian.get_cen(), [center, center], atol=1e-12)
    npt.assert_allclose(
        obs.psf.jacobian.get_cen(),
        [(psf.shape[0] - 1) / 2 + 0.3, (psf.shape[1] - 1) / 2 - 0.2],
    )


def _phased_metacal(mode, shear, seed=3, n_epochs=4):
    scale, n, sig = 0.187, 51, 1e-3
    rs = np.random.RandomState(seed)
    psf = galsim.Moffat(beta=2.5, fwhm=0.5).shear(g1=0.02, g2=-0.01)
    gal = galsim.Exponential(half_light_radius=0.3, flux=1e4).shear(g1=shear)
    obj = galsim.Convolve(gal, psf)
    stamp = Postage_stamp()
    for dy, dx in rs.uniform(-0.5, 0.5, (n_epochs, 2)):
        psf_shift = (0.0, 0.0) if mode == "centred" else (dx, dy)
        psf_im = psf.drawImage(nx=n, ny=n, scale=scale, offset=psf_shift).array
        stamp.gals.append(
            obj.drawImage(nx=n, ny=n, scale=scale, offset=(dx, dy)).array
            + rs.normal(0, sig, (n, n))
        )
        stamp.psfs.append(psf_im / psf_im.sum())
        stamp.weights.append(np.full((n, n), 1 / sig**2))
        stamp.flags.append(np.zeros((n, n), dtype=np.int32))
        stamp.jacobs.append(galsim.PixelScale(scale).jacobian())
        stamp.offsets.append(np.array([dy, dx]))
        stamp.psf_offsets.append(np.array([dy, dx]) if mode == "phased" else None)
    rng = np.random.RandomState(seed + 7)
    res = do_ngmix_metacal(stamp, get_prior(scale, rng), rng).resdict
    return res["noshear"]["g"][0], res["noshear"]["T"]


def test_phased_psf_stamps_register_like_centred_ones():
    d = {
        mode: [_phased_metacal(mode, s) for s in (+0.02, -0.02)]
        for mode in ("centred", "phased", "phased_unregistered")
    }
    for (g_c, T_c), (g_p, T_p) in zip(d["centred"], d["phased"]):
        assert abs(g_p - g_c) < 2e-4
        assert abs(T_p / T_c - 1) < 2e-3
    T_c, T_u = d["centred"][0][1], d["phased_unregistered"][0][1]
    assert T_u / T_c > 1.03


@pytest.mark.parametrize("on_disk, expected", [
    ("WISHES.52.336.z.fits", "WISHES.52.336.z.fits"),
    ("WISHES.052.336.z.fits", "WISHES.052.336.z.fits"),
    (None, "WISHES.52.336.z.fits"),
])
def test_the_hsc_z_coadd_is_found_under_the_archives_name(
    tmp_path, monkeypatch, on_disk, expected
):
    """ngmix_runner finds both unpadded and zero-padded WISHES HSC z filenames."""
    from shapepipe.modules import ngmix_runner as runner
    from shapepipe.pipeline.config import CustomParser

    if on_disk:
        (tmp_path / on_disk).touch()
    cfg = CustomParser()
    cfg.read_string(
        f"[NGMIX_RUNNER]\nMAG_ZP = 30\nCHUNK = 1\nN_CHUNKS = 1\nHSC_Z_DIR = {tmp_path}\n"
    )
    monkeypatch.setattr(runner, "open_exposures", lambda *a, **k: (None, None))
    monkeypatch.setattr(
        runner, "Ngmix", lambda *a, **k: SimpleNamespace(process=lambda: None),
    )
    log = _RecordingLogger()
    runner.ngmix_runner(
        ["sexcat.fits", "headers.sqlite", "exp_numbers.txt"],
        {"output": str(tmp_path)}, "-052-336", cfg, "NGMIX_RUNNER", log,
    )
    assert f"HSC z coadd = {tmp_path / expected}" in log.messages
