"""OBJECT DETECTION.

Finds and measures the objects of an image: the sky and its noise
(:func:`sky`), the objects' footprints (:func:`segment`), and their positions,
fluxes and sizes (:func:`measure`).

Footprints. The pixels of the filtered image above threshold are taken from
the brightest down. A pixel with no labelled neighbour starts an object;
any other joins the object of its brightest neighbour. Where two groups of
objects meet, the fainter one's peak stays an object of its own if it stands
high enough above the meeting point, the saddle: by ``DEPTH`` sigma of the
filtered noise. Otherwise it is absorbed. So one rule thresholds, groups and splits, it has no order or
direction, and it takes one pass. An object whose peak would be below the
threshold without the wings of brighter objects is noise lifted by them, and is
dropped (:func:`wings`).

Measurements follow SExtractor's definitions (Bertin & Arnouts 1996), so that
``MAG_AUTO``, ``FLUX_RADIUS``, ``XWIN_IMAGE`` and ``SNR_WIN`` keep their meaning.
"""

import numpy as np
from numba import njit, prange
from scipy.interpolate import CubicSpline
from scipy.ndimage import median_filter
from scipy.spatial import cKDTree

FWHM_TO_SIGMA = 1.0 / 2.3548200450309493

# How far a peak must stand above its saddle to be an object, in sigma of the
# filtered noise.
DEPTH = 2.0

# Slope of the wings that brighter objects are given beyond their footprints.
WING_BETA = 2.0

# Fewest pixels of a footprint.
MIN_AREA = 3


# --------------------------------------------------------------------------- #
# Sky
# --------------------------------------------------------------------------- #

@njit(cache=True)
def _mode(values):
    """Sky level and noise of a mesh: ``2.5 median - 1.5 mean`` after clipping
    at 3 sigma about the median until sigma settles; the median if the
    clipped distribution is still skewed."""
    v = np.sort(values)
    n = v.size
    s1 = np.zeros(n + 1)
    s2 = np.zeros(n + 1)
    zero = v[n // 2]
    for i in range(n):
        d = v[i] - zero
        s1[i + 1] = s1[i] + d
        s2[i + 1] = s2[i] + d * d
    lo, hi = 0, n
    # A first cut at 2 sigma about the mean takes the brightest objects out.
    mean = s1[n] / n
    sigma = np.sqrt(max(s2[n] / n - mean * mean, 0.0))
    med = mean
    cut = 2.0
    for _ in range(100):
        lo = np.searchsorted(v, zero + med - cut * sigma)
        hi = np.searchsorted(v, zero + med + cut * sigma, side="right")
        m = hi - lo
        if m < 2:
            break
        mean = (s1[hi] - s1[lo]) / m
        last = sigma
        sigma = np.sqrt(max((s2[hi] - s2[lo]) / m - mean * mean, 0.0))
        med = 0.5 * (v[lo + (m - 1) // 2] + v[lo + m // 2]) - zero
        if cut == 3.0 and abs(sigma - last) <= 1e-4 * last:
            break
        cut = 3.0
    if sigma > 0 and abs(mean - med) < 0.3 * sigma:
        return zero + 2.5 * med - 1.5 * mean, sigma
    return zero + med, sigma


@njit(cache=True, parallel=True)
def _meshes(image, weight, size):
    """Level, noise and mean variance of each mesh; NaN where fewer than half
    the pixels have weight."""
    ny, nx = image.shape
    my, mx = (ny - 1) // size + 1, (nx - 1) // size + 1
    level = np.full((my, mx), np.nan)
    noise = np.full((my, mx), np.nan)
    var = np.full((my, mx), np.nan)
    for k in prange(my * mx):
        j, i = k // mx, k % mx
        a = image[j * size:(j + 1) * size, i * size:(i + 1) * size]
        w = weight[j * size:(j + 1) * size, i * size:(i + 1) * size]
        good = np.empty(a.size)
        n, total = 0, 0.0
        for r in range(a.shape[0]):
            for c in range(a.shape[1]):
                if w[r, c] > 0 and np.isfinite(a[r, c]):
                    good[n] = a[r, c]
                    total += 1.0 / w[r, c]
                    n += 1
        if 2 * n >= a.size and n > 1:
            level[j, i], noise[j, i] = _mode(good[:n])
            var[j, i] = total / n
    return level, noise, var


def _smooth_map(mesh, size, shape, width):
    """A mesh's map: empty meshes take the mean of the nearest filled ones, a median filter of
    ``width`` meshes, natural cubic splines between the meshes' centres."""
    empty = np.isnan(mesh)
    if empty.all():
        return np.zeros(shape, np.float32)
    if empty.any():
        jj, ii = np.nonzero(~empty)
        filled = mesh.copy()
        for j, i in zip(*np.nonzero(empty)):
            d2 = (jj - j) ** 2 + (ii - i) ** 2
            filled[j, i] = mesh[jj, ii][d2 == d2.min()].mean()
        mesh = filled
    mesh = median_filter(mesh, size=width, mode="nearest")
    out = mesh
    for axis, n in enumerate(shape):
        nodes = (np.arange(mesh.shape[axis]) + 0.5) * size - 0.5
        if len(nodes) > 1:
            out = CubicSpline(nodes, out, axis=axis, bc_type="natural")(np.arange(n))
        else:
            out = np.repeat(out, n, axis=axis)
    return out.astype(np.float32)


def sky(image, weight, size, width=3):
    """The sky of an image.

    Parameters
    ----------
    image, weight : numpy.ndarray
        Image and its inverse variance, up to a constant factor; 0 where
        there are no data.
    size : int
        Side of a mesh [pixels].
    width : int
        Side of the median filter [meshes].

    Returns
    -------
    level, noise : numpy.ndarray
        Sky level and noise per pixel, float32 maps.
    scale : float
        ``scale / weight`` is the noise variance: the weight's missing factor.
    """
    level, noise, var = _meshes(image, weight, size)
    ratio = noise ** 2 / var
    ratio = ratio[np.isfinite(ratio) & (ratio > 0)]
    return (
        _smooth_map(level, size, image.shape, width),
        _smooth_map(noise, size, image.shape, width),
        float(np.median(ratio)) if ratio.size else 1.0,
    )


# --------------------------------------------------------------------------- #
# Footprints
# --------------------------------------------------------------------------- #

@njit(cache=True)
def _find(parent, x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x


@njit(cache=True)
def _flood(filt, noise, order, depth, minarea):
    """Labels of :func:`segment`; ``order`` holds the flat indices of the pixels
    above threshold, brightest first."""
    ny, nx = filt.shape
    labels = np.zeros((ny, nx), np.int32)
    cap = 1024
    peak = np.empty(cap, np.int64)
    obj = np.empty(cap, np.int32)     # object that absorbed this one
    group = np.empty(cap, np.int32)   # connected group, named by its highest peak
    n = 0
    near = np.empty(8, np.int32)
    where = np.empty(8, np.int64)
    for p in order:
        y, x = p // nx, p % nx
        value = filt[y, x]
        best, brightest, m = -1, -np.inf, 0
        for dy in range(-1, 2):
            for dx in range(-1, 2):
                yy, xx = y + dy, x + dx
                if (dy == 0 and dx == 0) or yy < 0 or xx < 0 or yy >= ny or xx >= nx:
                    continue
                lab = labels[yy, xx]
                if lab == 0:
                    continue
                o = _find(obj, lab - 1)
                near[m] = o
                m += 1
                if filt[yy, xx] > brightest:
                    brightest, best = filt[yy, xx], o
        if m == 0:
            if n == cap:
                cap *= 2
                peak = np.append(peak, np.empty(cap // 2, np.int64))
                obj = np.append(obj, np.empty(cap // 2, np.int32))
                group = np.append(group, np.empty(cap // 2, np.int32))
            peak[n], obj[n], group[n] = p, n, n
            n += 1
            labels[y, x] = n
            continue
        # The group with the highest peak among those that meet here.
        top = _find(group, near[0])
        host = near[0]
        for k in range(1, m):
            g = _find(group, near[k])
            if g < top:
                top, host = g, near[k]
        for k in range(m):
            g = _find(group, near[k])
            if g == top:
                continue
            high = filt.flat[peak[g]]
            if high - value < depth * noise.flat[peak[g]]:
                obj[g] = _find(obj, host)
            group[g] = top
        labels[y, x] = _find(obj, best) + 1
    area = np.zeros(n, np.int64)
    for p in order:
        o = _find(obj, labels.flat[p] - 1)
        labels.flat[p] = o + 1
        area[o] += 1
    # Number the objects down the image, as they are read.
    number = np.zeros(n + 1, np.int32)
    keep = [i for i in range(n) if obj[i] == i and area[i] >= minarea]
    peaks = np.empty(len(keep), np.int64)
    for k, i in enumerate(keep):
        peaks[k] = peak[i]
    rank = np.argsort(peaks)
    for new, k in enumerate(rank):
        number[keep[k] + 1] = new + 1
    for p in order:
        labels.flat[p] = number[labels.flat[p]]
    return labels, peaks[rank]


def segment(filt, noise, nsigma, depth=DEPTH, minarea=MIN_AREA):
    """Footprints of the objects of a filtered image.

    Parameters
    ----------
    filt : numpy.ndarray
        Filtered image, sky subtracted.
    noise : numpy.ndarray
        Its noise at each pixel; 0 or infinite where there are no data.
    nsigma : float
        Threshold, in units of ``noise``.

    Returns
    -------
    labels : numpy.ndarray
        1 to n, 0 for sky.
    peaks : numpy.ndarray
        ``(n, 2)`` pixel ``(row, col)`` of each object's peak.
    """
    noise = np.where(np.isfinite(noise) & (noise > 0), noise, 0).astype(np.float32)
    above = np.flatnonzero((filt > nsigma * noise) & (noise > 0))
    order = above[np.argsort(-filt.ravel()[above], kind="stable")]
    labels, peaks = _flood(
        np.ascontiguousarray(filt), noise, order, depth, minarea
    )
    return labels, np.column_stack(np.divmod(peaks, filt.shape[1]))


# --------------------------------------------------------------------------- #
# Noise lifted by the wings of bright objects
# --------------------------------------------------------------------------- #

@njit(cache=True)
def _moments(labels, n):
    """Area, centre ``(row, col)`` and second moments of each footprint."""
    out = np.zeros((n, 6))
    ny, nx = labels.shape
    first = np.zeros((n, 2))
    for y in range(ny):
        for x in range(nx):
            k = labels[y, x] - 1
            if k < 0:
                continue
            m = out[k]
            if m[0] == 0:
                first[k] = (y, x)
            dy, dx = y - first[k, 0], x - first[k, 1]
            m[0] += 1
            m[1] += dy
            m[2] += dx
            m[3] += dy * dy
            m[4] += dx * dx
            m[5] += dx * dy
    for k in range(n):
        m = out[k]
        if m[0] > 0:
            m[1:] /= m[0]
            # A pixel is a square, of variance 1/12.
            m[3] += 1 / 12 - m[1] ** 2
            m[4] += 1 / 12 - m[2] ** 2
            m[5] -= m[1] * m[2]
            m[1:3] += first[k]
    return out


def wings(labels, peaks, height, threshold, beta=WING_BETA):
    """Light of brighter objects' wings at each object's peak.

    A brighter object is given a Moffat profile of slope ``beta`` through its
    peak and its footprint's edge, where it falls to the threshold, with the
    footprint's elliptical shape.

    Parameters
    ----------
    labels, peaks : numpy.ndarray
        From :func:`segment`.
    height, threshold : numpy.ndarray
        The filtered image and the threshold at each peak.
    """
    out = np.zeros(len(peaks))
    if len(peaks) == 0:
        return out
    area, cy, cx, yy, xx, xy = _moments(labels, len(peaks)).T
    det = np.maximum(yy * xx - xy ** 2, 1e-3)
    slope = np.maximum(height / threshold, 1.0) ** (1 / beta) - 1
    # Out to where the wing is a hundredth of the threshold.
    reach = np.sqrt(area / np.pi) * 100 ** (0.5 / beta) * np.sqrt(xx + yy) / det ** 0.25
    tree = cKDTree(peaks)
    for j in np.flatnonzero(area > MIN_AREA):
        k = np.array(tree.query_ball_point((cy[j], cx[j]), reach[j]))
        k = k[height[k] < height[j]] if len(k) else k
        if len(k) == 0:
            continue
        dy, dx = peaks[k, 0] - cy[j], peaks[k, 1] - cx[j]
        # Squared radius in units of the edge: a filled ellipse has a quarter
        # of its squared axes as second moments.
        r2 = (yy[j] * dx * dx + xx[j] * dy * dy - 2 * xy[j] * dx * dy) / (4 * det[j])
        out[k] += height[j] * (1 + slope[j] * r2) ** -beta
    return out


def detect(filt, noise, nsigma, **rule):
    """Objects of a filtered image: :func:`segment`, less the noise that the
    :func:`wings` of brighter objects lift above the threshold.

    Returns
    -------
    labels : numpy.ndarray
        1 to n, 0 for sky.
    peaks : numpy.ndarray
        ``(n, 2)`` pixel ``(row, col)`` of each object's peak.
    """
    labels, peaks = segment(filt, noise, nsigma, **rule)
    at = tuple(peaks.T)
    height, threshold = filt[at].astype(float), nsigma * noise[at].astype(float)
    keep = height - wings(labels, peaks, height, threshold) > threshold
    number = np.zeros(len(peaks) + 1, labels.dtype)
    number[1:][keep] = np.arange(1, keep.sum() + 1)
    return number[labels], peaks[keep]
