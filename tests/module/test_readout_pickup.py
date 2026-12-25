"""UNIT TESTS FOR THE READOUT PICKUP SUBTRACTION OF SPLIT_EXP.

Forty made-up chips with sky noise and stars, some with a pulse that every half
chip of one controller shows at the same pixel, go through SplitExposures.

"""

import numpy as np
import numpy.testing as npt
import pytest
from astropy.io import fits

from shapepipe.modules.split_exp_package.readout_pickup import CONTROLLERS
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


def _pickup(rng, controller):
    """Make a chirp in one column, with each half's own amplitude and delay."""
    pickup = np.zeros((40, ROWS, 2 * HALF))
    row = np.arange(200)
    for idx in controller:
        for step in (1, -1):
            delay = rng.normal(0, 4)
            wave = np.cos(2 * np.pi * (row - 100 - delay) / 70)
            wave *= np.exp(-(((row - 100) / 50) ** 2))
            half = pickup[idx][:, ::step]
            half[STREAK] = rng.uniform(20, 50) * wave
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
    """In-place float32 _mean_half matches the float64 NumPy reference."""
    from scipy.ndimage import gaussian_filter1d, median_filter
    from shapepipe.modules.split_exp_package import readout_pickup as rp

    rng = np.random.default_rng(11)
    chips = [rng.integers(250, 350, size=(120, 200), dtype=np.int16) for _ in range(4)]
    got = rp._mean_half(chips)

    halves, owner = rp._halves(chips)
    sky, noise = np.transpose([rp._sky(c) for c in chips])
    ref = np.zeros(halves[0].shape, dtype=np.float32)
    for image, chip in zip(halves, owner):
        pixels = (image - sky[chip]) / noise[chip]
        ref += np.where(np.abs(pixels) < 5, pixels, 0)
    ref = gaussian_filter1d(ref, rp.SMOOTH, axis=0)
    ref = np.abs(ref - median_filter(ref, (1, 9)))
    ref /= 1.4826 * np.median(ref[::3, rp.MARGIN : -rp.MARGIN : 3])
    ref[:, : rp.MARGIN] = ref[:, -rp.MARGIN :] = 0
    npt.assert_allclose(got, ref, rtol=1e-5, atol=1e-5)


def test_mean_half_ignores_nan_pixels():
    """Float chips containing NaNs zero those pixels just like np.where(< 5)."""
    from shapepipe.modules.split_exp_package import readout_pickup as rp

    rng = np.random.default_rng(17)
    chips = [rng.normal(300.0, 10.0, size=(120, 200)).astype(np.float32) for _ in range(4)]
    chips[0][13, 41] = np.nan
    chips[1][60, 150] = np.nan
    got = rp._mean_half(chips)
    assert np.all(np.isfinite(got))
    assert float(got.max()) > 0.0


def test_split_exp_supports_gzip_fits(tmp_path):
    """Stream-compressed .fits.gz MEFs split cleanly without BytesIO errors."""
    import gzip

    from astropy.io import fits
    from shapepipe.modules.split_exp_package.split_exp import SplitExposures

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
