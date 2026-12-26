"""UNIT TESTS FOR THE SERIAL CTI CORRECTION OF SPLIT_EXP.

Verify that pixel-level inverse serial CTI removes cosmic-ray trails and
position-dependent star ellipticity ramps while conserving flux, preserving
dead/saturated/overscan pixels, keeping empty-sky noise stable, handling
big-endian FITS and float32 inputs, caching cleanly across processes, and
leaving simulated exposures untouched bit-for-bit.

"""

import configparser
from pathlib import Path

import numpy as np
import numpy.testing as npt
from astropy.io import fits

from shapepipe.modules.split_exp_package.serial_cti import (
    DEAD,
    MEGACAM_SHAPE,
    SATURATED,
    _get_kernels,
    _half_seed,
    correct_serial_cti,
    forward_serial_cti_half,
)
from shapepipe.modules.split_exp_package.split_exp import SplitExposures

REPO_ROOT = Path(__file__).resolve().parents[2]


def _adaptive_g1(stamp):
    """Gaussian-weighted reduced shear g1 on a background-subtracted stamp."""
    ny, nx = stamp.shape
    y, x = np.mgrid[:ny, :nx]
    cy = ny / 2.0 - 0.5
    cx = nx / 2.0 - 0.5
    for _ in range(5):
        w = np.exp(-((x - cx) ** 2 + (y - cy) ** 2) / (2.0 * 2.2**2)) * stamp
        s = w.sum()
        cx = (w * x).sum() / s
        cy = (w * y).sum() / s
    w = np.exp(-((x - cx) ** 2 + (y - cy) ** 2) / (2.0 * 2.2**2)) * stamp
    s = w.sum()
    qxx = (w * (x - cx) ** 2).sum() / s
    qyy = (w * (y - cy) ** 2).sum() / s
    qxy = (w * (x - cx) * (y - cy)).sum() / s
    det = max(qxx * qyy - qxy * qxy, 0.0)
    return (qxx - qyy) / (qxx + qyy + 2.0 * np.sqrt(det))


def test_serial_cti_recovers_cosmic_rays_and_stars():
    """Forward CTI trails CRs and elongates stars; inverse CTI removes both."""
    rng = np.random.default_rng(7)
    ny, nx = 240, 2112
    overscan = 32
    half_x = nx // 2
    sky = 300.0
    sigma = 6.0

    truth = rng.normal(sky, sigma, (ny, nx)).astype(np.float32)
    cr_ys = np.arange(12, 212, 5)
    cr_x_l = np.full(len(cr_ys), 850)
    cr_x_r = np.full(len(cr_ys), 1260)
    truth[cr_ys, cr_x_l] += 1500.0
    truth[cr_ys, cr_x_r] += 1500.0

    yy, xx = np.indices((ny, nx))
    star_flux = 6000.0
    star_sig = 1.5
    star_ys = (35, 90, 145, 200)
    star_near = [(y, 160) for y in star_ys] + [(y, 1950) for y in star_ys]
    star_far = [(y, 920) for y in star_ys] + [(y, 1190) for y in star_ys]
    for sy, sx in (*star_near, *star_far):
        g = np.exp(-((yy - sy) ** 2 + (xx - sx) ** 2) / (2.0 * star_sig**2))
        truth += star_flux * (g / g.sum())

    rho_pair = (0.22, 0.15)
    delivered_f = truth.copy()
    delivered_f[:, overscan:half_x] = forward_serial_cti_half(
        truth[:, overscan:half_x], rho_pair[0]
    )
    delivered_f[:, nx - overscan - 1 : half_x - 1 : -1] = (
        forward_serial_cti_half(
            truth[:, nx - overscan - 1 : half_x - 1 : -1], rho_pair[1]
        )
    )
    delivered = np.clip(np.rint(delivered_f), 1, SATURATED - 1).astype(np.int16)
    delivered[225:235, 400:410] = DEAD
    delivered[225:235, 1600:1610] = SATURATED
    delivered[:, :overscan] = 0
    delivered[:, nx - overscan :] = 1234

    def _cr_d13(img):
        l_tr = sum(
            img[cr_ys, cr_x_l + d].astype(float) - img[cr_ys, cr_x_l - d]
            for d in (1, 2, 3)
        ) / 1500.0
        r_tr = sum(
            img[cr_ys, cr_x_r - d].astype(float) - img[cr_ys, cr_x_r + d]
            for d in (1, 2, 3)
        ) / 1500.0
        return float(np.mean(l_tr)), float(np.mean(r_tr))

    def _star_far_minus_near(img):
        g_near = [
            _adaptive_g1(img[y - 8 : y + 9, x - 8 : x + 9].astype(float) - sky)
            for y, x in star_near
        ]
        g_far = [
            _adaptive_g1(img[y - 8 : y + 9, x - 8 : x + 9].astype(float) - sky)
            for y, x in star_far
        ]
        return float(np.mean(g_far) - np.mean(g_near))

    cr_l_tru, cr_r_tru = _cr_d13(truth)
    star_tru = _star_far_minus_near(truth)
    cr_l_bef, cr_r_bef = _cr_d13(delivered)
    star_bef = _star_far_minus_near(delivered)
    assert cr_l_bef - cr_l_tru > 5.0e-3
    assert cr_r_bef - cr_r_tru > 3.0e-3
    assert star_bef - star_tru > 8.0e-4

    corrected = delivered.copy()
    n_corr = correct_serial_cti(
        [corrected],
        rho_by_amp=[rho_pair],
        overscan_x=overscan,
        active_rows=ny,
    )
    assert n_corr == 2

    cr_l_aft, cr_r_aft = _cr_d13(corrected)
    star_aft = _star_far_minus_near(corrected)
    assert abs(cr_l_aft - cr_l_tru) < 0.10 * (cr_l_bef - cr_l_tru)
    assert abs(cr_r_aft - cr_r_tru) < 0.10 * (cr_r_bef - cr_r_tru)
    assert abs(star_aft - star_tru) < 0.25 * (star_bef - star_tru)

    npt.assert_array_equal(corrected[225:235, 400:410], DEAD)
    npt.assert_array_equal(corrected[225:235, 1600:1610], SATURATED)
    npt.assert_array_equal(corrected[:, :overscan], 0)
    npt.assert_array_equal(corrected[:, nx - overscan :], 1234)

    patch_b = delivered[10:210, 450:750].astype(float)
    patch_a = corrected[10:210, 450:750].astype(float)
    rms_ratio = np.std(patch_a) / np.std(patch_b)
    assert 0.99 < rms_ratio < 1.02
    active = (delivered[:, overscan : nx - overscan] > DEAD) & (
        delivered[:, overscan : nx - overscan] < SATURATED
    )
    sum_b = delivered[:, overscan : nx - overscan][active].astype(float).sum()
    sum_a = corrected[:, overscan : nx - overscan][active].astype(float).sum()
    assert abs(sum_a - sum_b) / sum_b < 1e-3

    corrected2 = delivered.copy()
    correct_serial_cti(
        [corrected2],
        rho_by_amp=[rho_pair],
        overscan_x=overscan,
        active_rows=ny,
    )
    npt.assert_array_equal(corrected, corrected2)


def test_big_endian_fits_float32_and_zero_amp():
    """Big-endian >i2/>f4 arrays match native outputs and rho=0 amps stay untouched."""
    rng = np.random.default_rng(23)
    ny, nx, overscan = 48, 256, 16
    raw_i16 = rng.integers(260, 340, size=(ny, nx), dtype=np.int16)
    raw_i16[20, 100] = 1800
    raw_i16[20, 155] = 1800
    rho_pair = (0.18, 0.0)

    # Native vs big-endian >i2 produce bit-for-bit identical stochastic output
    nat_i16 = raw_i16.copy()
    be_i16 = raw_i16.astype(">i2")
    assert (
        correct_serial_cti(
            [nat_i16], rho_by_amp=[rho_pair], overscan_x=overscan, active_rows=ny
        )
        == 1
    )
    assert (
        correct_serial_cti(
            [be_i16], rho_by_amp=[rho_pair], overscan_x=overscan, active_rows=ny
        )
        == 1
    )
    npt.assert_array_equal(be_i16.astype(np.int16), nat_i16)
    # Right half had rho=0 and stays untouched bit-for-bit
    npt.assert_array_equal(nat_i16[:, nx // 2 :], raw_i16[:, nx // 2 :])

    # Native float32 vs big-endian >f4 match, and forward accepts >i2 cleanly
    raw_f32 = raw_i16.astype(np.float32)
    nat_f32 = raw_f32.copy()
    be_f32 = raw_f32.astype(">f4")
    correct_serial_cti(
        [nat_f32], rho_by_amp=[rho_pair], overscan_x=overscan, active_rows=ny
    )
    correct_serial_cti(
        [be_f32], rho_by_amp=[rho_pair], overscan_x=overscan, active_rows=ny
    )
    npt.assert_allclose(be_f32.astype(np.float32), nat_f32, rtol=0, atol=1e-5)
    fwd_nat = forward_serial_cti_half(raw_i16[:, overscan : nx // 2], 0.18)
    fwd_be = forward_serial_cti_half(
        raw_i16[:, overscan : nx // 2].astype(">i2"), 0.18
    )
    npt.assert_array_equal(fwd_be, fwd_nat)


def test_numba_kernels_are_closure_free():
    """Compiled kernels have no closures so NUMBA_CACHE_DIR hits across processes."""
    for fn in _get_kernels():
        assert fn.py_func.__closure__ is None


def test_simulated_exposures_untouched_bit_for_bit(tmp_path):
    """Trimmed (4612, 2048) image-sim mosaics and default SplitExposures stay untouched."""
    rng = np.random.default_rng(11)
    sim_chips = [
        rng.integers(250, 350, size=(64, 64), dtype=np.int16) for _ in range(40)
    ]
    before = [c.copy() for c in sim_chips]
    assert correct_serial_cti(sim_chips) == 0
    for a, b in zip(sim_chips, before):
        npt.assert_array_equal(a, b)

    path = tmp_path / "sim_exp.fits"
    fits.HDUList([fits.PrimaryHDU(), *[fits.ImageHDU(c) for c in before]]).writeto(
        path
    )
    SplitExposures(
        [path], tmp_path, "-1", ["image"], 40, correct_serial_cti=True
    ).process()
    for idx in range(40):
        npt.assert_array_equal(
            fits.getdata(tmp_path / f"image-1-{idx}.fits"), before[idx]
        )

    assert MEGACAM_SHAPE != (4612, 2048)


def test_cfis_and_image_sims_config_contract():
    """Real CFIS split config enables serial CTI correction; image sims disable it."""
    cfis_cfg = configparser.ConfigParser()
    cfis_cfg.read(REPO_ROOT / "workflow/config/cfis/config_exp_Sp.ini")
    assert cfis_cfg.getboolean("SPLIT_EXP_RUNNER", "CORRECT_SERIAL_CTI") is True

    sim_cfg = configparser.ConfigParser()
    sim_cfg.read(REPO_ROOT / "workflow/config/cfis_image_sims/config_exp_Sp.ini")
    assert sim_cfg.getboolean("SPLIT_EXP_RUNNER", "CORRECT_SERIAL_CTI") is False


def test_half_seed_fits_signed_int64_across_all_80_amps():
    """Per-half deterministic seeds always fit Numba's signed int64 unboxing."""
    rng = np.random.default_rng(19)
    for amp_idx in range(80):
        patch = rng.integers(200, 400, size=(32, 32), dtype=np.int16)
        seed = _half_seed(patch, amp_idx)
        assert 1 <= seed < (1 << 63)
