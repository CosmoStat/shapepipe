"""UNIT TESTS FOR THE READOUT PICKUP SUBTRACTION OF SPLIT_EXP.

Forty made-up chips with sky noise and stars, some with a pulse that every half
chip of one controller shows at the same pixel, go through SplitExposures.

"""

import numpy as np
import numpy.testing as npt
import pytest
from astropy.io import fits

from shapepipe.modules.split_exp_package.readout_pickup import (
    CONTROLLERS,
    subtract_pickup,
)
from shapepipe.modules.split_exp_package.split_exp import SplitExposures

ROWS, HALF = 600, 150
STREAK = np.s_[200:400, 90]


def _sky_and_stars(rng):
    """Make forty chips of sky at 300 +- 15, some with a saturated star."""
    chips = rng.normal(300, 15, (40, ROWS, 2 * HALF))
    y, x = np.indices(chips[0].shape)
    for idx in range(0, 40, 5):
        star = np.exp(-((y - 300) ** 2 + (x - STREAK[1]) ** 2) / 8)
        chips[idx] += 60000 * star
    return chips


def _pickup(rng, controller, amp_range=(20, 50), delay_std=4.0):
    """Make a chirp in one column, with each half's own amplitude and delay."""
    pickup = np.zeros((40, ROWS, 2 * HALF))
    row = np.arange(200)
    for idx in controller:
        for step in (1, -1):
            delay = rng.normal(0, delay_std)
            wave = np.cos(2 * np.pi * (row - 100 - delay) / 70)
            wave *= np.exp(-(((row - 100) / 50) ** 2))
            half = pickup[idx][:, ::step]
            half[STREAK] = rng.uniform(*amp_range) * wave
    return pickup


def _counts(chips):
    """Turn into whole counts up to saturation, as delivered."""
    return np.clip(np.rint(chips), None, 32760).astype(np.int16)


def _split(tmp_path, chips):
    """Return the chips as SplitExposures writes them."""
    path = tmp_path / "exposure.fits"
    hdus = [fits.ImageHDU(data=chip) for chip in chips]
    fits.HDUList([fits.PrimaryHDU(), *hdus]).writeto(path)
    SplitExposures([path], tmp_path, "-1", ["image"], 40).process()
    return np.array(
        [fits.getdata(tmp_path / f"image-1-{idx}.fits") for idx in range(40)]
    )


@pytest.mark.parametrize("hit", [0, 1])
def test_pickup_goes_and_stars_stay(tmp_path, hit):
    """The streaks go, stars on them keep their light, the rest is left alone.

    With the pattern of 40 halves the error left is a sixth of the sky noise.
    Saturated and dead pixels are recognized downstream by their value.
    """
    rng = np.random.default_rng(3)
    truth, pickup = _sky_and_stars(rng), _pickup(rng, CONTROLLERS[hit])
    delivered, truth = _counts(truth + pickup), _counts(truth)
    delivered[2, 290:310] = truth[2, 290:310] = 0
    delivered[truth == 32760] = 32760
    split = _split(tmp_path, delivered)

    left = split.astype(float) - truth
    on_streak = pickup != 0
    assert np.std(pickup[on_streak]) > 14
    assert np.std(left[on_streak]) < 5
    assert abs(np.mean(left[on_streak])) < 0.5
    no_signal = on_streak & ((truth == 0) | (truth == 32760))
    assert no_signal.sum() > 10
    npt.assert_array_equal(split[no_signal], truth[no_signal])
    assert np.mean(left[list(CONTROLLERS[1 - hit])] != 0) < 0.01


def test_faint_light_on_a_streak_stays(tmp_path):
    """A faint source as long as a streak, on it, keeps nearly all its light.

    It would lose half and more to a pattern its own chip had a part in.
    """
    rng = np.random.default_rng(5)
    truth, pickup = _sky_and_stars(rng), _pickup(rng, CONTROLLERS[0])
    y, x = np.indices(truth[0].shape)
    source = 75 * np.exp(
        -(((y - 300) / 25) ** 2 + ((x - STREAK[1]) / 1.0) ** 2) / 2
    )
    with_source = truth + pickup
    with_source[7] += source
    left = _split(tmp_path, _counts(with_source))[7] - _counts(truth)[7]

    seen = (left * source)[STREAK].sum() / (source**2)[STREAK].sum()
    assert 0.85 < seen < 1.15


def test_without_pickup_bit_for_bit(tmp_path):
    """Chips that share nothing are written as they were delivered."""
    chips = _counts(_sky_and_stars(np.random.default_rng(4)))
    npt.assert_array_equal(_split(tmp_path, chips), chips)


def test_mean_half_matches_numpy_reference():
    """In-place 2-trimmed float32 _mean_half matches sorted NumPy reference."""
    from scipy.ndimage import gaussian_filter1d, median_filter

    from shapepipe.modules.split_exp_package import readout_pickup as rp

    rng = np.random.default_rng(11)
    chips = [
        rng.integers(250, 350, size=(120, 200), dtype=np.int16)
        for _ in range(4)
    ]
    got = rp._mean_half(chips)

    halves, owner = rp._halves(chips)
    sky, noise = np.transpose([rp._sky(c) for c in chips])
    stack = []
    for image, chip in zip(halves, owner):
        bad = (image == rp.DEAD) | (image == rp.SATURATED)
        pixels = np.where(bad, 0.0, (image - sky[chip]) / noise[chip])
        stack.append(np.clip(pixels, -5.0, 5.0).astype(np.float32))
    sorted_stack = np.sort(np.stack(stack, axis=0), axis=0)
    ref = sorted_stack[2:-2].sum(axis=0, dtype=np.float32)
    ref = median_filter(ref, (rp.ROW_MEDIAN, 1), mode="constant")
    ref = gaussian_filter1d(ref, rp.SMOOTH, axis=0, mode="constant")
    ref = np.abs(ref - median_filter(ref, (1, 9)))
    ref /= 1.4826 * np.median(ref[::3, rp.MARGIN : -rp.MARGIN : 3])
    ref[:, : rp.MARGIN] = ref[:, -rp.MARGIN :] = 0
    ref[: rp.ROW_MARGIN, :] = ref[-rp.ROW_MARGIN :, :] = 0
    npt.assert_allclose(got, ref, rtol=1e-5, atol=1e-5)


def test_mean_half_ignores_nan_pixels():
    """Float chips containing NaNs zero those pixels cleanly."""
    from shapepipe.modules.split_exp_package import readout_pickup as rp

    rng = np.random.default_rng(17)
    chips = [
        rng.normal(300.0, 10.0, size=(120, 200)).astype(np.float32)
        for _ in range(4)
    ]
    chips[0][13, 41] = np.nan
    chips[1][60, 150] = np.nan
    got = rp._mean_half(chips)
    assert np.all(np.isfinite(got))
    assert float(got.max()) > 0.0


def test_split_exp_supports_gzip_fits(tmp_path):
    """Stream-compressed .fits.gz MEFs split cleanly without BytesIO errors."""
    import gzip

    raw = tmp_path / "exp.fits"
    arr = np.arange(16, dtype=np.int16).reshape(4, 4)
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(arr)]).writeto(raw)
    gz = tmp_path / "exp.fits.gz"
    with raw.open("rb") as src, gzip.open(gz, "wb") as dst:
        dst.write(src.read())

    out_dir = tmp_path / "out"
    out_dir.mkdir()
    SplitExposures(
        input_file_list=[str(gz)],
        output_dir=str(out_dir),
        file_number_string="-1",
        output_suffix=["weight"],
        n_hdu=1,
    ).process()
    with fits.open(out_dir / "weight-1-0.fits") as hdul:
        npt.assert_array_equal(hdul[0].data, arr)


def test_high_snr_float_u_pickup_goes_and_bright_stars_stay():
    """Remove 10-14 sigma float32 u streaks without clamping bright stars.

    Verifies that bright stars above 32760 keep their float32 flux, fractional
    precision is preserved, and dead chips, dead pixels, and NaNs stay intact.
    """
    rng = np.random.default_rng(9)
    truth = rng.normal(30.0, 6.0, (40, ROWS, 2 * HALF)).astype(np.float32)
    y, x = np.indices(truth[0].shape)
    star = (
        50000.0 * np.exp(-((y - 300) ** 2 + (x - STREAK[1]) ** 2) / 8)
    ).astype(np.float32)
    truth[4] += star
    gal = (
        45.0 * np.exp(-((y - 280) ** 2 + (x - STREAK[1]) ** 2) / 12)
    ).astype(np.float32)
    truth[7] += gal

    pickup = _pickup(
        rng, CONTROLLERS[0], amp_range=(55, 95), delay_std=7.0
    ).astype(np.float32)
    delivered = truth + pickup
    delivered[1] = truth[1] = 0.0
    delivered[2, 290:310, STREAK[1]] = truth[2, 290:310, STREAK[1]] = 0.0
    delivered[3, 250, STREAK[1]] = truth[3, 250, STREAK[1]] = np.nan
    chips = [delivered[i].copy() for i in range(40)]
    peaks = subtract_pickup(chips)
    cleaned = np.array(chips)

    assert peaks[0] > 40
    on_streak = (pickup != 0) & (truth != 0) & np.isfinite(truth)
    sky_streak = on_streak.copy()
    sky_streak[4] = False
    left = cleaned - truth
    assert np.std(pickup[sky_streak]) > 25.0
    assert np.std(left[sky_streak]) < 2.5
    assert cleaned[4, 300, STREAK[1]] > 45000.0
    assert np.any(cleaned[0] != np.rint(cleaned[0]))
    npt.assert_array_equal(cleaned[1], 0.0)
    npt.assert_array_equal(cleaned[2, 290:310, STREAK[1]], 0.0)
    assert np.isnan(cleaned[3, 250, STREAK[1]])
    gal_box = np.s_[265:296, STREAK[1] - 15 : STREAK[1] + 16]
    flux_err = (cleaned[7][gal_box] - truth[7][gal_box]).sum() / gal[
        gal_box
    ].sum()
    assert abs(flux_err) < 0.05


def test_fast_crossing_pre2021_pulse_and_border_untouched():
    """Fast-crossing pulse, border rows, and one-chip dark column stay raw."""
    rng = np.random.default_rng(12)
    chips = [
        rng.normal(25.0, 6.0, (ROWS, 2 * HALF)).astype(np.float32)
        for _ in range(40)
    ]
    for chip in chips:
        chip[300:305, 90] -= 72.0
        chip[300:305, 2 * HALF - 1 - 90] -= 72.0
        chip[0:4, 110] += 40.0
        chip[0:4, 2 * HALF - 1 - 110] += 40.0
    chips[6][:, 120] -= 27.0
    before = [c.copy() for c in chips]
    peaks = subtract_pickup(chips)
    assert max(peaks) < 22
    for b, a in zip(before, chips):
        npt.assert_array_equal(a, b)


def test_single_chip_bad_column_does_not_leak_to_other_chips():
    """Single-chip -4.5 sigma bad column does not clone onto other chips."""
    rng = np.random.default_rng(17)
    truth = rng.normal(35.0, 6.0, (40, ROWS, 2 * HALF)).astype(np.float32)
    pickup = _pickup(
        rng, CONTROLLERS[0], amp_range=(50, 85), delay_std=6.0
    ).astype(np.float32)
    delivered = truth + pickup
    base = [delivered[i].copy() for i in range(40)]
    subtract_pickup(base)

    with_bad = [delivered[i].copy() for i in range(40)]
    with_bad[6][:, STREAK[1]] -= 27.0
    with_bad[6][:, 115] -= 27.0
    subtract_pickup(with_bad)

    for idx in range(40):
        if idx == 6:
            continue
        npt.assert_array_equal(with_bad[idx][:, 115], base[idx][:, 115])
        diff = (with_bad[idx][STREAK] - base[idx][STREAK]) / 6.0
        assert np.std(diff) < 0.2
