"""READOUT PICKUP.

Subtract the interference that MegaCam's readout electronics add to an
exposure.

A periodic pulse reaches the twenty chips read by one controller at the same
moment, so at the same pixel counted from each amplifier: the right half of a
chip mirrors the left. When the pulse's period is close to a multiple of the
time a row takes, as in most exposures since December 2020, it stays in one
column for tens to thousands of rows, at one to three times the sky noise per
pixel in r and seven to fifteen times in u. No flag or weight marks it.

The forty half chips of a controller show the same pattern, each with its own
amplitude and a small delay. Their trimmed, clamped mean — dropping the two
highest and two lowest halves at every pixel so single-chip bad columns and
stars cannot trigger it, and filtered along rows to reject pre-2021
fast-crossing pulses — finds the pixels that are hit. There, up to four shared
singular vectors of the other nineteen chips (above the noise bulk and
corrected for errors-in-variables attenuation) are fitted to each half and
subtracted. A chip's own light is in none of the templates; it only adds noise
to the fitted amplitudes.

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

# Row-wise median window [pixels] applied to the controller mean before
# smoothing: rejects 1 to 7 row fast-crossing pulses (present even before 2021)
# while preserving 40+ row streaks.
ROW_MEDIAN = 15

# @sc [decision:preparation.readout_pickup]
# An exposure is cleaned when the peak of either controller's mean exceeds this
# many times its noise: the pulse reaches both, and may be faint in one. With
# streaks the higher of the two peaks is 27 to 180. Without, before and since
# 2021, it is 6 to 21.
PEAK = 22

# Pixels of the mean above this many times its noise are hit, and so are the
# ``REACH`` rows above and below them.
HIT = 6
REACH = 30

# Maximum number of shared SVD modes fitted per half chip, residual clip
# [sky noise] around the shared pattern, max squared eigenvector weight on any
# single half chip (rejecting single-chip defects), and column-mean DC residual
# threshold [sky noise] for masking permanent single-chip bad columns.
MAX_TEMPLATES = 4
RESID_CLIP = 6.0
MAX_LOCAL_WEIGHT = 0.35
BAD_COL_MEAN = 2.0

# Neighbors in the row that give a pixel's background.
NEIGHBORS = np.array([-4, -3, -2, -1, 1, 2, 3, 4])

# Columns at both edges of a half that are left alone. The outer 32 are
# overscan and hold no sky; the background of the next few would reach there.
MARGIN = 40

# Top and bottom border rows zeroed in the controller mean so edge bias does
# not trigger the gate; ``REACH`` still extends cleaning to the chip edge when
# a real streak approaches it.
ROW_MARGIN = 20

# What an integer exposure holds, in whole counts, where a pixel is saturated
# or dead.
SATURATED = 32760
DEAD = 0


def subtract_pickup(chips):
    """Subtract Pickup.

    Subtract the readout pickup from the chips of one MegaCam exposure, in
    place. Works identically on integer (r) and floating-point (u) exposures
    without a filter setting. An exposure without significant pickup is
    untouched.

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
    """Return the size of a controller's mean half chip, over its noise.

    Drops the two highest and two lowest half chips at every pixel so
    single-chip bad columns and bright stars cannot enter the hit mask.
    """
    halves, owner = _halves(chips)
    sky, noise = np.transpose([_sky(chip) for chip in chips])
    is_int = np.issubdtype(chips[0].dtype, np.integer)
    shape = halves[0].shape
    total = np.zeros(shape, dtype=np.float32)
    buf = np.empty_like(total)
    hi1 = np.full(shape, -np.inf, dtype=np.float32)
    hi2 = np.full(shape, -np.inf, dtype=np.float32)
    lo1 = np.full(shape, np.inf, dtype=np.float32)
    lo2 = np.full(shape, np.inf, dtype=np.float32)
    n_live = 0
    for image, chip in zip(halves, owner):
        n = float(noise[chip])
        if not (n > 0.0 and np.isfinite(n)):
            continue
        n_live += 1
        np.subtract(image, np.float32(sky[chip]), out=buf, casting="unsafe")
        buf /= np.float32(n)
        np.clip(buf, np.float32(-5.0), np.float32(5.0), out=buf)
        if is_int:
            buf[(image == DEAD) | (image == SATURATED)] = np.float32(0.0)
        else:
            buf[(image == DEAD) | ~np.isfinite(image)] = np.float32(0.0)
        total += buf
        gt = buf > hi1
        np.maximum(hi2, buf, out=hi2)
        hi2[gt] = hi1[gt]
        hi1[gt] = buf[gt]
        lt = buf < lo1
        np.minimum(lo2, buf, out=lo2)
        lo2[lt] = lo1[lt]
        lo1[lt] = buf[lt]
    if n_live < MAX_TEMPLATES + 2:
        return np.zeros(shape, dtype=np.float32)
    mean = total - hi1 - hi2 - lo1 - lo2
    mean = median_filter(mean, (ROW_MEDIAN, 1), mode="constant")
    mean = gaussian_filter1d(mean, SMOOTH, axis=0, mode="constant")
    mean = np.abs(mean - median_filter(mean, (1, 9)))
    scale = float(1.4826 * np.median(mean[::3, MARGIN:-MARGIN:3]))
    if scale <= 0:
        return np.zeros_like(mean)
    mean /= scale
    mean[:, :MARGIN] = mean[:, -MARGIN:] = 0
    mean[:ROW_MARGIN, :] = mean[-ROW_MARGIN:, :] = 0
    return mean


def _shared_modes(evals, vectors, n_hit):
    """Select up to MAX_TEMPLATES shared SVD modes above the noise bulk."""
    n_halves = len(evals)
    noise_ev = float(
        np.median(evals[: max(1, n_halves - MAX_TEMPLATES - 2)])
    )
    mp_thr = noise_ev * (1.0 + 1.5 * np.sqrt(n_halves / max(n_hit, 1))) ** 2
    keep = []
    for idx in range(n_halves - 1, -1, -1):
        if evals[idx] <= mp_thr:
            break
        if float((vectors[:, idx] ** 2).max()) < MAX_LOCAL_WEIGHT:
            keep.append(idx)
            if len(keep) == MAX_TEMPLATES:
                break
    return keep, noise_ev


def _fit_amplitudes(templates, y, mask, noise_ev):
    """Fit template amplitudes with errors-in-variables de-attenuation."""
    masked_t = templates * mask
    masked_y = np.where(mask, y, 0.0)
    gram = masked_t @ masked_t.T
    diag_n = noise_ev * float(mask.mean())
    ev_diag = np.diag(gram)
    sub = np.where(ev_diag > 1.5 * diag_n, diag_n, 0.0)
    return np.linalg.solve(gram - np.diag(sub), masked_t @ masked_y)


def _clean(chips, mean):
    """Subtract the pattern from a controller's chips where its mean is hit."""
    halves, owner = _halves(chips)
    noise = [_sky(chip)[1] for chip in chips]
    hit = binary_dilation(mean > HIT, np.ones((2 * REACH + 1, 1)))
    row, col = np.nonzero(hit)
    if len(row) == 0:
        return
    beside = (row[:, None], col[:, None] + NEIGHBORS)
    pixels = np.array(
        [
            (
                image[row, col].astype(np.float32)
                - np.median(image[beside], axis=1)
            )
            / noise[chip]
            if noise[chip] > 0
            else np.zeros(len(row), dtype=np.float32)
            for image, chip in zip(halves, owner)
        ],
        dtype=np.float32,
    )
    is_int = np.issubdtype(chips[0].dtype, np.integer)
    valid = np.array(
        [
            (noise[chip] > 0)
            & (
                (image[row, col] != DEAD) & (image[row, col] != SATURATED)
                if is_int
                else (image[row, col] != DEAD) & np.isfinite(image[row, col])
            )
            for image, chip in zip(halves, owner)
        ],
        dtype=bool,
    )
    finite = np.isfinite(pixels)
    valid &= finite
    pixels = np.where(finite, pixels, 0.0)
    live = np.array(
        [noise[chip] > 0 and valid[i].any() for i, chip in enumerate(owner)],
        dtype=bool,
    )
    if live.sum() < MAX_TEMPLATES + 2:
        return

    # Mask objects and single-chip defects relative to the shared pattern so
    # high-S/N u-band streaks (7 to 18 sigma) are kept intact.
    center = np.median(pixels[live], axis=0)
    spread = 1.4826 * np.median(np.abs(pixels[live] - center), axis=0)
    good = valid & (
        np.abs(pixels - center) < np.maximum(RESID_CLIP, 4.0 * spread)
    )
    work = np.where(good, pixels, center)

    live_idx = np.flatnonzero(live)
    n_hit = len(row)
    _, col_inv = np.unique(col, return_inverse=True)
    long_cols = np.flatnonzero(np.bincount(col_inv) >= 20)
    bad_col = np.zeros_like(valid)

    for _ in range(2):
        gram0 = work[live_idx] @ work[live_idx].T
        ev0, evecs0 = np.linalg.eigh(gram0)
        keep0, _ = _shared_modes(ev0, evecs0, n_hit)
        if not keep0:
            break
        v_use = evecs0[:, keep0]
        approx = v_use @ (v_use.T @ work[live_idx])
        resid = pixels[live_idx] - approx
        g_live = valid[live_idx] & (np.abs(resid) < RESID_CLIP)
        bc_live = np.zeros_like(g_live)
        for ci in long_cols:
            cm = col_inv == ci
            cmean = np.mean(np.where(g_live[:, cm], resid[:, cm], 0.0), axis=1)
            bad_h = np.abs(cmean) > BAD_COL_MEAN
            if bad_h.any():
                bc_live[bad_h[:, None] & cm[None, :]] = True
        g_live &= ~bc_live
        bad_col[live_idx] = bc_live
        good[live_idx] = g_live
        work[live_idx] = np.where(g_live, pixels[live_idx], approx)

    # Leave-one-chip-out SVD modes above the noise bulk, de-attenuated.
    gram = work @ work.T
    for idx, image in enumerate(halves):
        if not live[idx]:
            continue
        others = np.flatnonzero((owner != owner[idx]) & live)
        evals, vectors = np.linalg.eigh(gram[np.ix_(others, others)])
        keep, noise_ev = _shared_modes(evals, vectors, n_hit)
        if not keep:
            keep = [len(others) - 1]
        templates = vectors[:, keep].T @ work[others]

        g_i = good[idx] if good[idx].sum() >= len(keep) + 10 else valid[idx]
        amplitudes = _fit_amplitudes(templates, pixels[idx], g_i, noise_ev)
        g_i2 = (
            valid[idx]
            & ~bad_col[idx]
            & (np.abs(pixels[idx] - amplitudes @ templates) < RESID_CLIP)
        )
        if g_i2.sum() >= len(keep) + 10:
            amplitudes = _fit_amplitudes(
                templates, pixels[idx], g_i2, noise_ev
            )
        pickup = amplitudes @ templates * noise[owner[idx]]

        before = image[row, col]
        if is_int:
            # weightmask knows saturated and dead pixels by their value.
            after = np.minimum(np.rint(before - pickup), SATURATED)
            untouched = (before == SATURATED) | (before == DEAD)
            image[row, col] = np.where(untouched, before, after).astype(
                image.dtype
            )
        else:
            after = before - pickup
            untouched = (before == DEAD) | ~np.isfinite(before)
            image[row, col] = np.where(untouched, before, after)


def _sky(chip):
    """Return the median of a chip and the noise about it."""
    sample = chip[::7, ::7]
    ok = (sample != DEAD) & np.isfinite(sample)
    if not ok.any():
        return 0.0, 0.0
    sample = sample[ok]
    sky = float(np.median(sample))
    return sky, float(1.4826 * np.median(np.abs(sample - sky)))
