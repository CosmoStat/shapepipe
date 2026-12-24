"""STELLAR LOCUS.

The size of stars on a coadd, which jumps where one of its exposures ends.
"""

import numpy as np
from scipy.spatial import cKDTree

NEAREST = 24


def local_star_size(flux_radius, x, y, bright, size):
    """``FLUX_RADIUS`` of the stars around each object.

    Of the ``NEAREST`` bright objects whose size is 0.8 to 1.3 times the
    tile's, the half that agree best are stars: they share one size, and
    galaxies do not.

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
    near = np.flatnonzero(bright & (ratio > 0.8) & (ratio < 1.3))
    out = np.full(len(flux_radius), float(size))
    if len(near) < NEAREST:
        return out
    placed = np.isfinite(x) & np.isfinite(y)
    _, i = cKDTree(np.column_stack([x[near], y[near]])).query(
        np.column_stack([x[placed], y[placed]]), NEAREST
    )
    sizes = np.sort(flux_radius[near][i], axis=1)
    half = NEAREST // 2
    first = np.argmin(sizes[:, half - 1:] - sizes[:, :-half + 1], axis=1)
    middle = np.take_along_axis(
        sizes, first[:, None] + [half // 2 - 1, half // 2], axis=1
    )
    out[placed] = middle.mean(axis=1)
    return out
