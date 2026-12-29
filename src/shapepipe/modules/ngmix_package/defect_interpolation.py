"""DEFECT INTERPOLATION.

Clough-Tocher interpolation of short defect runs before metacal (see
:func:`shapepipe.modules.ngmix_package.ngmix.prepare_ngmix_weights`).

"""

import numpy as np
from numba import njit
from scipy.interpolate import CloughTocher2DInterpolator
from scipy.spatial import QhullError

# Longest row or column run of defect pixels that is interpolated.
MAX_INTERPOLATED_RUN = 3

# Clean pixels within this Chebyshev distance (pixels) of the interpolated
# pixels support the interpolant.
SUPPORT_RADIUS = 4

_EMPTY_BOOL_2D = np.zeros((1, 1), dtype=np.bool_)


@njit(cache=True)
def _interpolable_defects_nb(defect, removed, has_removed, max_run):
    """Pixels of ``defect & ~removed`` in a row or column run of at most
    ``max_run`` pixels whose neighbours beyond both ends lie on the stamp and
    outside ``defect | removed``."""
    ny, nx = defect.shape
    out = np.zeros((ny, nx), dtype=np.bool_)
    if max_run <= 0:
        return out
    # Row runs
    for r in range(ny):
        c = 0
        while c < nx:
            if defect[r, c] and not (has_removed and removed[r, c]):
                c0 = c
                c += 1
                while c < nx and defect[r, c] and not (has_removed and removed[r, c]):
                    c += 1
                if (
                    c - c0 <= max_run
                    and c0 > 0
                    and c < nx
                    and not (defect[r, c0 - 1] or (has_removed and removed[r, c0 - 1]))
                    and not (defect[r, c] or (has_removed and removed[r, c]))
                ):
                    for k in range(c0, c):
                        out[r, k] = True
            else:
                c += 1
    # Column runs
    for c in range(nx):
        r = 0
        while r < ny:
            if defect[r, c] and not (has_removed and removed[r, c]):
                r0 = r
                r += 1
                while r < ny and defect[r, c] and not (has_removed and removed[r, c]):
                    r += 1
                if (
                    r - r0 <= max_run
                    and r0 > 0
                    and r < ny
                    and not (defect[r0 - 1, c] or (has_removed and removed[r0 - 1, c]))
                    and not (defect[r, c] or (has_removed and removed[r, c]))
                ):
                    for k in range(r0, r):
                        out[k, c] = True
            else:
                r += 1
    return out


def interpolable_defects(defect, removed=None, max_run=MAX_INTERPOLATED_RUN):
    """Defect pixels that :func:`interpolate_defects` fills.

    @sc [decision:shape_measurement.defect_fill] interpolable-defects
    A defect pixel is interpolated when its row or its column run of defect
    pixels is at most ``max_run`` (3) long and the pixels beyond both ends
    support the interpolant: on the stamp, not a defect, and not
    ``removed``. That covers columns, 3-px bleeds and isolated pixels.
    Wider holes, edge bands and runs that end on a removed pixel are
    noise-filled.
    Each interpolated pixel lies between two support pixels, so the
    interpolant reaches it unless all the support near it lies on one line,
    where it is noise-filled too. The rule reads only the masks and commutes with
    quarter turns of the stamp.

    Parameters
    ----------
    defect : numpy.ndarray of bool
        Defect mask of one epoch stamp.
    removed : numpy.ndarray of bool, optional
        Pixels whose light the image replaces (noisefill neighbours). They
        neither support the interpolant nor are interpolated.
    max_run : int, optional
        Longest interpolated run; the default is ``MAX_INTERPOLATED_RUN``.

    Returns
    -------
    numpy.ndarray of bool
        ``True`` on the defect pixels to interpolate.
    """
    defect = np.ascontiguousarray(defect, dtype=np.bool_)
    if removed is None:
        return _interpolable_defects_nb(defect, _EMPTY_BOOL_2D, False, int(max_run))
    removed = np.ascontiguousarray(removed, dtype=np.bool_)
    return _interpolable_defects_nb(defect, removed, True, int(max_run))


@njit(cache=True)
def _support_mask_nb(target, excluded, radius):
    """Pixels outside ``excluded`` within Chebyshev distance ``radius`` of ``target``."""
    ny, nx = target.shape
    horiz = np.zeros((ny, nx), dtype=np.bool_)
    for r in range(ny):
        last = -radius - 1
        for c in range(nx):
            if target[r, c]:
                last = c
            if c - last <= radius:
                horiz[r, c] = True
        last = nx + radius
        for c in range(nx - 1, -1, -1):
            if target[r, c]:
                last = c
            if last - c <= radius:
                horiz[r, c] = True
    support = np.zeros((ny, nx), dtype=np.bool_)
    for c in range(nx):
        last = -radius - 1
        for r in range(ny):
            if horiz[r, c]:
                last = r
            if r - last <= radius and not excluded[r, c]:
                support[r, c] = True
        last = ny + radius
        for r in range(ny - 1, -1, -1):
            if horiz[r, c]:
                last = r
            if last - r <= radius and not excluded[r, c]:
                support[r, c] = True
    return support


def fourfold(mask):
    """Union of a square stamp mask with its quarter turns.

    Parameters
    ----------
    mask : numpy.ndarray of bool
        Square mask.

    Returns
    -------
    numpy.ndarray of bool
        ``mask`` ORed with its rotations by 90, 180 and 270 degrees about
        the stamp centre.

    Raises
    ------
    ValueError
        If ``mask`` is not square.
    """
    mask = np.asarray(mask, dtype=bool)
    if mask.ndim != 2 or mask.shape[0] != mask.shape[1]:
        raise ValueError(
            f"A quarter-turn orbit needs a square stamp, not {mask.shape}"
        )
    return mask | np.rot90(mask) | np.rot90(mask, 2) | np.rot90(mask, 3)


def interpolate_defects(planes, excluded, target):
    """Replace the ``target`` pixels of every plane by a Clough-Tocher
    interpolant of the kept pixels around them.

    @sc [decision:shape_measurement.defect_fill] shared-interpolant
    The support is the pixels within ``SUPPORT_RADIUS`` (4 px) of the target
    outside ``excluded``; no excluded pixel enters it, so their values are
    never read. One Delaunay triangulation of the support serves every
    plane, so the science image and the metacal noise image see the same
    linear operator and fixnoise mirrors the science image's interpolated
    noise.

    Parameters
    ----------
    planes : array_like
        Stamp planes, shape ``(n, ny, nx)``.
    excluded : numpy.ndarray of bool
        Pixels that never support the interpolant, shape ``(ny, nx)``: every
        defect, and any pixel whose light the image does not keep.
    target : numpy.ndarray of bool
        Defect pixels to interpolate (:func:`interpolable_defects`).

    Returns
    -------
    numpy.ndarray
        A copy of ``planes`` with ``target`` pixels interpolated; NaN at a
        target pixel the support cannot reach.
    """
    planes = np.asarray(planes, dtype=float)
    excluded = np.ascontiguousarray(excluded, dtype=np.bool_)
    target = np.ascontiguousarray(target, dtype=np.bool_)
    out = planes.copy()
    if not target.any():
        return out
    out[:, target] = np.nan
    support = _support_mask_nb(target, excluded, SUPPORT_RADIUS)
    points = np.argwhere(support).astype(float)
    if len(points) < 3:
        return out
    query = np.argwhere(target)
    try:
        interpolant = CloughTocher2DInterpolator(
            points, planes[:, support].T, fill_value=np.nan,
        )
    except QhullError:
        return out
    out[:, query[:, 0], query[:, 1]] = interpolant(query.astype(float)).T
    return out
