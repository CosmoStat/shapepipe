"""READOUT PICKUP.

Subtract the interference that MegaCam's readout electronics add to an
exposure.

A periodic pulse reaches the twenty chips read by one controller at the same
moment, so at the same pixel counted from each amplifier: the right half of a
chip mirrors the left. When the pulse's period is close to a multiple of the
time a row takes, as in most exposures since January 2021, it stays in one
column for tens to thousands of rows, usually at one to three times the sky
noise in each pixel, and passes for a very elongated galaxy. No flag or weight
marks it.

The forty half chips of a controller show the same pattern, each with its own
amplitude and a small delay. Their mean finds the pixels that are hit. There,
two templates made from the other nineteen chips, the pattern and its change
with the delay, are fitted to each half and subtracted. A chip's own light is
in neither template; it only adds noise to the two amplitudes.

"""

import numpy as np
from scipy.ndimage import binary_dilation, gaussian_filter1d, median_filter

# 0-based chips read by each of MegaCam's two controllers.
CONTROLLERS = (
    (*range(18), 36, 37),
    (*range(18, 36), 38, 39),
)

# Rows over which the mean is smoothed: a streak's lobes are 30 to 40 long.
SMOOTH = 10

# @sc [decision:preparation.readout_pickup]
# An exposure is cleaned when the peak of either controller's mean exceeds this
# many times its noise: the pulse reaches both, and may be faint in one. With
# streaks the higher of the two peaks is 27 to 132. Without, before and since
# 2021, it is 6 to 18: the pulse is there, but crosses the columns too quickly.
PEAK = 22

# Pixels of the mean above this many times its noise are hit, and so are the
# ``REACH`` rows above and below them.
HIT = 6
REACH = 30

# Neighbors in the row that give a pixel's background.
NEIGHBORS = np.array([-4, -3, -2, -1, 1, 2, 3, 4])

# Columns at both edges of a half that are left alone. The outer 32 are
# overscan and hold no sky; the background of the next few would reach there.
MARGIN = 40

# What an exposure holds, in whole counts, where a pixel is saturated or dead.
SATURATED = 32760
DEAD = 0


def subtract_pickup(chips):
    """Subtract Pickup.

    Subtract the readout pickup from the chips of one MegaCam exposure, in
    place. An exposure without significant pickup is untouched.

    Parameters
    ----------
    chips : list of numpy.ndarray
        The images of the 40 chips, in the order of the exposure's HDUs

    Returns
    -------
    list of float
        Peak of the mean of each controller's chips, over its noise

    """
    groups = [[chips[idx] for idx in controller] for controller in CONTROLLERS]
    means = [_mean_half(group) for group in groups]
    peaks = [float(mean.max()) for mean in means]
    if max(peaks) > PEAK:
        for group, mean in zip(groups, means):
            _clean(group, mean)
    return peaks


def _halves(chips):
    """Return the half chips in readout order, as views, and their chips."""
    half = chips[0].shape[1] // 2
    halves = [
        view
        for chip in chips
        for view in (chip[:, :half], chip[:, : half - 1 : -1])
    ]
    return halves, np.arange(len(halves)) // 2


def _mean_half(chips):
    """Return the size of a controller's mean half chip, over its noise."""
    halves, owner = _halves(chips)
    sky, noise = np.transpose([_sky(chip) for chip in chips])
    mean = np.zeros(halves[0].shape, dtype=np.float32)
    buf = np.empty_like(mean)
    for image, chip in zip(halves, owner):
        n = float(noise[chip])
        if not (n > 0.0 and np.isfinite(n)):
            continue
        np.subtract(image, np.float32(sky[chip]), out=buf, casting="unsafe")
        buf /= np.float32(n)
        buf[~(np.abs(buf) < np.float32(5.0))] = np.float32(0.0)
        mean += buf
    mean = gaussian_filter1d(mean, SMOOTH, axis=0)
    mean = np.abs(mean - median_filter(mean, (1, 9)))
    mean /= 1.4826 * np.median(mean[::3, MARGIN:-MARGIN:3])
    mean[:, :MARGIN] = mean[:, -MARGIN:] = 0
    return mean


def _clean(chips, mean):
    """Subtract the pattern from a controller's chips where its mean is hit."""
    halves, owner = _halves(chips)
    noise = [_sky(chip)[1] for chip in chips]
    hit = binary_dilation(mean > HIT, np.ones((2 * REACH + 1, 1)))
    row, col = np.nonzero(hit)
    beside = (row[:, None], col[:, None] + NEIGHBORS)
    pixels = np.array(
        [
            (image[row, col] - np.median(image[beside], axis=1)) / noise[chip]
            for image, chip in zip(halves, owner)
        ]
    )
    good = np.abs(pixels) < 8
    pixels = np.where(good, pixels, 0)

    # The two leading singular vectors of the other chips' halves.
    gram = pixels @ pixels.T
    for idx, image in enumerate(halves):
        others = np.flatnonzero(owner != owner[idx])
        _, vectors = np.linalg.eigh(gram[np.ix_(others, others)])
        templates = vectors[:, -2:].T @ pixels[others]
        amplitudes = np.linalg.lstsq(
            (templates * good[idx]).T, pixels[idx], rcond=None
        )[0]
        pickup = amplitudes @ templates * noise[owner[idx]]
        # weightmask knows saturated and dead pixels by their value.
        before = image[row, col]
        after = np.minimum(np.rint(before - pickup), SATURATED)
        untouched = (before == SATURATED) | (before == DEAD)
        image[row, col] = np.where(untouched, before, after)


def _sky(chip):
    """Return the median of a chip and the noise about it."""
    sample = chip[::7, ::7]
    sky = np.median(sample)
    return sky, 1.4826 * np.median(np.abs(sample - sky))
