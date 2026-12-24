"""READOUT PICKUP.

Subtract the interference that MegaCam's readout electronics add to an
exposure.

A periodic pulse reaches the twenty chips read by one controller at the same
moment, so at the same pixel counted from each amplifier: the right half of a
chip mirrors the left. When the pulse's period is close to a multiple of the
time a row takes, as in most exposures since January 2021, it stays in one
column for a hundred rows and more, two or three times the sky noise in each
pixel, and passes for a very elongated galaxy. No flag or weight marks it.

The forty half chips of a controller show the same pattern, each with its own
amplitude and a small delay. Their mean finds the pixels that are hit. There,
two templates made from the other nineteen chips, the pattern and its change
with the delay, are fitted to each half and subtracted. A chip's own light is
in neither template, so none of it is removed.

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
# A controller's chips are cleaned when the peak of their mean exceeds this
# many times its noise. Streaks reach 27 to 124. The pulse is there in the
# other exposures too, before and since 2021, but crosses the columns too
# quickly to leave any, and peaks at 7 to 15.
PEAK = 18

# Pixels of the mean above this many times its noise are hit, and so are the
# ``REACH`` rows above and below them.
HIT = 6
REACH = 30

# Neighbors in the row that give a pixel's background.
NEIGHBORS = np.array([-4, -3, -2, -1, 1, 2, 3, 4])

# Columns at the edges of a half that are left alone: 32 of overscan, which
# hold no sky, and those whose neighbors reach into them.
MARGIN = 40

# What an exposure holds, in whole counts, where a pixel is saturated or dead.
SATURATED = 32760
DEAD = 0


def subtract_pickup(chips):
    """Subtract Pickup.

    Subtract the readout pickup from the chips of one MegaCam exposure, in
    place. The chips of a controller without significant pickup are untouched.

    Parameters
    ----------
    chips : list of numpy.ndarray
        The images of the 40 chips, in the order of the exposure's HDUs

    Returns
    -------
    list of float
        Peak of the mean of each controller's chips, over its noise

    """
    return [
        _clean_controller([chips[idx] for idx in controller])
        for controller in CONTROLLERS
    ]


def _clean_controller(chips):
    """Clean the chips of one controller in place, return the peak."""
    half = chips[0].shape[1] // 2
    # Views in readout order: writing to a half writes to its chip.
    halves = [
        view
        for chip in chips
        for view in (chip[:, :half], chip[:, : half - 1 : -1])
    ]
    owner = np.arange(len(halves)) // 2
    sky, noise = np.transpose([_sky(chip) for chip in chips])

    # The mean of the halves, less its background along the row.
    mean = np.zeros(halves[0].shape, dtype=np.float32)
    for image, chip in zip(halves, owner):
        pixels = (image - sky[chip]) / noise[chip]
        mean += np.where(np.abs(pixels) < 5, pixels, 0)
    mean = gaussian_filter1d(mean, SMOOTH, axis=0)
    mean -= median_filter(mean, (1, 9))
    mean = np.abs(mean)
    mean /= 1.4826 * np.median(mean[::3, MARGIN:-MARGIN:3])
    mean[:, :MARGIN] = mean[:, -MARGIN:] = 0
    peak = float(mean.max())
    if not peak > PEAK:
        return peak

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
    return peak


def _sky(chip):
    """Return the median of a chip and the noise about it."""
    sample = chip[::7, ::7]
    sky = np.median(sample)
    return sky, 1.4826 * np.median(np.abs(sample - sky))
