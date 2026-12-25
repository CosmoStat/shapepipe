"""STELLAR LOCUS.

The size of stars on a coadd, which jumps where one of its exposures ends.
"""

import numpy as np
from scipy.spatial import cKDTree

NEAREST = 32
SCALE_RANK = 8
BANDWIDTH = 0.08
WINDOW = 0.12
MIN_RATIO = 0.5
MAX_RATIO = 2.0
PROMINENCE = 0.35


def local_star_size(flux_radius, x, y, bright, size):
    """``FLUX_RADIUS`` of the stars around each object.

    Among the ``NEAREST`` bright objects whose size is ``MIN_RATIO`` to
    ``MAX_RATIO`` times the tile's modal stellar size, finds the lowest
    prominent peak of the distance-weighted ``FLUX_RADIUS`` density. Stars at
    one position share a tight locus at the small-size edge even where an
    exposure ends and seeing jumps by up to a factor of two, while galaxies
    spread across larger sizes.

    Parameters
    ----------
    flux_radius, x, y : numpy.ndarray
        Sizes and positions of all objects, in pixels.
    bright : numpy.ndarray of bool
        Clean, unsaturated objects bright enough for a sharp locus.
    size : float
        The tile's modal stellar ``FLUX_RADIUS``.

    Returns
    -------
    numpy.ndarray
        One size per object; ``size`` where the tile has too few such objects.
    """
    ratio = flux_radius / size
    near = np.flatnonzero(
        bright
        & (ratio > MIN_RATIO)
        & (ratio < MAX_RATIO)
        & np.isfinite(x)
        & np.isfinite(y)
    )
    out = np.full(len(flux_radius), float(size))
    if len(near) < 6:
        return out
    k = min(NEAREST, len(near))
    k_scale = min(SCALE_RANK, k - 1)
    placed = np.flatnonzero(np.isfinite(x) & np.isfinite(y))
    if len(placed) == 0:
        return out
    dist, idx = cKDTree(np.column_stack([x[near], y[near]])).query(
        np.column_stack([x[placed], y[placed]]), k
    )
    sizes_all = flux_radius[near][idx]
    res = np.empty(len(placed), dtype=np.float64)
    for start in range(0, len(placed), 4096):
        stop = min(start + 4096, len(placed))
        s = sizes_all[start:stop]
        d = dist[start:stop]
        d_scale = np.maximum(d[:, k_scale : k_scale + 1], 1.0)
        w = 1.0 / (1.0 + (d / d_scale) ** 3)
        diff = (s[:, :, None] - s[:, None, :]) / BANDWIDTH
        score = np.einsum("bk,bjk->bj", w, np.exp(-0.5 * diff * diff))
        prominent = score >= PROMINENCE * score.max(axis=1, keepdims=True)
        s_lo = np.where(prominent, s, np.inf).min(axis=1, keepdims=True)
        in_lo = s <= s_lo + 2.0 * WINDOW
        peak = s[
            np.arange(stop - start),
            np.argmax(np.where(in_lo, score, -1.0), axis=1),
        ]
        w_in = w * (np.abs(s - peak[:, None]) < WINDOW)
        res[start:stop] = np.sum(w_in * s, axis=1) / np.maximum(
            np.sum(w_in, axis=1), 1e-12
        )
    out[placed] = res
    return out
