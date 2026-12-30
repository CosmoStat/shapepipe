"""UNIT TESTS FOR THE SERIAL CTI CORRECTION OF SPLIT_EXP."""

import configparser
from pathlib import Path

import numpy as np
import numpy.testing as npt
import pytest
from astropy.io import fits

from shapepipe.modules.split_exp_package import serial_cti
from shapepipe.modules.split_exp_package.serial_cti import DEAD, SATURATED
from shapepipe.modules.split_exp_package.split_exp import SplitExposures

REPO_ROOT = Path(__file__).resolve().parents[2]
SKY = 300.0


def _trail(half, rho):
    """Read a half chip out through the traps, column 0 at the amplifier."""
    half = np.ascontiguousarray(half, dtype=np.float32)
    out = np.empty_like(half)
    sky = np.float32(SKY)
    slices = serial_cti._slices(SKY - 4.0 * 6.0)
    for row_in, row_out in zip(half, out):
        serial_cti._transfer_row(row_in, row_out, sky, np.float32(rho), *slices)
    return out


def _e1(image, y, x):
    """Ellipticity of a star along the rows, in a round Gaussian weight."""
    stamp = image[y - 8 : y + 9, x - 8 : x + 9].astype(float) - SKY
    dy, dx = np.mgrid[-8:9, -8:9]
    w = np.exp(-(dx**2 + dy**2) / (2.0 * 2.2**2)) * stamp
    cx = (w * dx).sum() / w.sum()
    qxx, qyy = (w * (dx - cx) ** 2).sum(), (w * dy**2).sum()
    return (qxx - qyy) / (qxx + qyy)


@pytest.fixture
def exposure(monkeypatch):
    """One short chip with spikes and stars, before and after its readout."""
    ny, nx, scan = 240, 2112, serial_cti.OVERSCAN_X
    rhos = (0.22, 0.15)
    monkeypatch.setattr(serial_cti, "MEGACAM_SHAPE", (ny, nx))
    monkeypatch.setattr(serial_cti, "ACTIVE_ROWS", ny)
    monkeypatch.setattr(serial_cti, "RHO_BY_AMP", (rhos,))

    rng = np.random.default_rng(7)
    truth = rng.normal(SKY, 6.0, (ny, nx)).astype(np.float32)
    rows = np.arange(12, 212, 5)
    truth[rows, 850] += 1500.0
    truth[rows, 1260] += 1500.0
    yy, xx = np.indices((ny, nx))
    for y in (35, 90, 145, 200):
        for x in (160, 920, 1190, 1950):
            star = np.exp(-((yy - y) ** 2 + (xx - x) ** 2) / (2.0 * 1.5**2))
            truth += 6000.0 * star / star.sum()

    read = truth.copy()
    left, right = np.s_[:, scan : nx // 2], np.s_[:, -scan - 1 : nx // 2 - 1 : -1]
    read[left] = _trail(truth[left], rhos[0])
    read[right] = _trail(truth[right], rhos[1])
    read = np.rint(read).astype(np.int16)
    read[225:235, 400:410] = DEAD
    read[225:235, 1600:1610] = SATURATED
    read[:, :scan] = 0
    read[:, -scan:] = 1234
    return truth, read, rows


def test_trails_and_star_shapes_come_back(exposure):
    """Spikes lose their trails and stars their e1 far from both amplifiers."""
    truth, read, rows = exposure
    corrected = read.copy()
    assert serial_cti.correct_serial_cti([corrected]) == 2

    def trails(image):
        image = image.astype(float)
        return np.array(
            [
                sum(
                    np.mean(image[rows, x + side * d] - image[rows, x - side * d])
                    for d in (1, 2, 3)
                )
                for x, side in ((850, 1), (1260, -1))
            ]
        )

    def far_minus_near(image):
        stars = (35, 90, 145, 200)
        far = [_e1(image, y, x) for y in stars for x in (920, 1190)]
        near = [_e1(image, y, x) for y in stars for x in (160, 1950)]
        return np.mean(far) - np.mean(near)

    before, after = trails(read) - trails(truth), trails(corrected) - trails(truth)
    assert (before > 4.5).all()
    npt.assert_array_less(np.abs(after), 0.1 * before)
    before = far_minus_near(read) - far_minus_near(truth)
    assert before > 8e-4
    assert abs(far_minus_near(corrected) - far_minus_near(truth)) < 0.25 * before


def test_flagged_and_overscan_pixels_and_the_noise_stay(exposure):
    """Only live pixels change, reproducibly, with sky level and noise kept."""
    _, read, _ = exposure
    corrected, again = read.copy(), read.copy()
    serial_cti.correct_serial_cti([corrected])
    serial_cti.correct_serial_cti([again])
    npt.assert_array_equal(corrected, again)

    scan = serial_cti.OVERSCAN_X
    fixed = (read <= DEAD) | (read >= SATURATED)
    fixed[:, :scan] = fixed[:, -scan:] = True
    npt.assert_array_equal(corrected[fixed], read[fixed])
    npt.assert_allclose(corrected[~fixed].mean(), read[~fixed].mean(), rtol=1e-3)
    sky = np.s_[10:210, 450:750]
    assert 0.99 < corrected[sky].std() / read[sky].std() < 1.02


def test_an_amplifier_without_traps_stays(exposure, monkeypatch):
    """A trap density of zero leaves its half chip as it was read."""
    _, read, _ = exposure
    monkeypatch.setattr(serial_cti, "RHO_BY_AMP", ((0.18, 0.0),))
    corrected = read.copy()
    assert serial_cti.correct_serial_cti([corrected]) == 1
    npt.assert_array_equal(corrected[:, 1056:], read[:, 1056:])
    assert (corrected[:, :1056] != read[:, :1056]).any()


def test_simulated_exposures_stay(tmp_path):
    """Chips without MegaCam's borders pass through the split unchanged."""
    rng = np.random.default_rng(11)
    chips = [rng.integers(250, 350, (64, 64), dtype=np.int16) for _ in range(40)]
    path = tmp_path / "exposure.fits"
    fits.HDUList([fits.PrimaryHDU(), *map(fits.ImageHDU, chips)]).writeto(path)
    SplitExposures(
        [path], tmp_path, "-1", ["image"], 40, correct_serial_cti=True
    ).process()
    for idx, chip in enumerate(chips):
        npt.assert_array_equal(fits.getdata(tmp_path / f"image-1-{idx}.fits"), chip)


@pytest.mark.parametrize("images", ["cfis", "cfis_image_sims"])
def test_serial_cti_is_enabled_in_both_configs(images):
    """Both real and image-simulation split configs enable serial CTI correction
    (trimmed chips are left untouched by shape)."""
    config = configparser.ConfigParser()
    config.read(REPO_ROOT / f"workflow/config/{images}/config_exp_Sp.ini")
    assert config.getboolean("SPLIT_EXP_RUNNER", "CORRECT_SERIAL_CTI") is True


def test_big_endian_int16_chips_are_corrected(exposure, monkeypatch):
    """Uncompressed FITS MEFs yield big-endian >i2 arrays; correct_serial_cti
    converts them to native int16 in place for Numba."""
    _, read, _ = exposure
    monkeypatch.setattr(serial_cti, "RHO_BY_AMP", ((0.18, 0.0),))
    native = read.copy()
    big_endian = read.astype(">i2")
    assert serial_cti.correct_serial_cti([native]) == 1
    chips = [big_endian]
    assert serial_cti.correct_serial_cti(chips) == 1
    assert chips[0].dtype == np.int16 and chips[0].dtype.isnative
    npt.assert_array_equal(chips[0], native)
