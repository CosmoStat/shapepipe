"""WHICH OBJECTS OF A COADD ARE KEPT.

A filter that follows the PSF decides *which* objects of a tile are detected;
their outlines, splits and measurements come from a compact round filter.

Why: near the limit a round filter selects noise excesses that deconvolve
anti-aligned with the PSF, so detection must carry the PSF's anisotropy. But
outlines drawn on the PSF-filtered image, which is wider and elongated along
the PSF, merge close pairs lying along the PSF's axis into one unflagged
object, which is a PSF leakage of its own. So the PSF-filtered image only
answers yes or no. Its pixels above threshold form *islands*, however it would
split them:

* an object of the round image is kept if an island overlaps its footprint;
* an island touching no footprint belongs to the nearest one if that is
  closer than ``MIN_SEP`` pixels: the same object with its noise peak
  displaced, or a companion the round image does not separate;
* an island on light that no footprint holds but a brighter object spreads
  there (``NO_ROW``) is that light;
* any other island is a new object, at the island's peak.

A new object's footprint is a disc of ``DISC_RADIUS`` pixels. The round image
holds no isophote for it at its threshold, one at a lower threshold would be
shaped by the noise, and the PSF-filtered image's would carry the PSF's shape
into its neighbours' masks. A disc favours no direction.
"""

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

from shapepipe.utilities.detection import NO_ROW

# Closest an island may lie to a round footprint (pixels, centre to centre)
# and still be a new object. Larger than a new object's disc.
MIN_SEP = 5.0

# Footprint of a new object. Its 21 pixels exceed the 3 to 14 of the faintest
# quarter of round footprints on real tiles, so neighbours mask it generously.
DISC_RADIUS = 2.5

# PSF_DET column: how the PSF-filtered image detected the object.
DET_OWN, DET_SHARED, DET_NEAR, DET_NEW = 1, 2, 3, 4

_EIGHT = np.ones((3, 3), int)


def assign_islands(seg, detected, min_sep=MIN_SEP):
    """Match the PSF-filtered image's islands to the round image's footprints.

    Parameters
    ----------
    seg : numpy.ndarray
        Footprints on the round image (labels, 0 on sky)
    detected : numpy.ndarray of bool
        Pixels detected on the PSF-filtered image
    min_sep : float
        An island closer than this to a footprint is not a new object

    Returns
    -------
    status : dict
        Label to ``DET_OWN`` (an island of its own), ``DET_SHARED`` (an
        island that covers several footprints) or ``DET_NEAR`` (claimed by
        distance), for each detected label of ``seg``
    islands : numpy.ndarray
        Island labels
    new : numpy.ndarray of int
        Islands that are new objects
    boxes : list
        ``ndimage.find_objects(islands)``, for :func:`island_peaks`
    """
    islands, n_isl = ndimage.label(detected, structure=_EIGHT)
    over = detected & (seg > 0)
    pairs = np.column_stack(np.divmod(
        np.unique(islands[over].astype(np.int64) << 32 | seg[over]), 1 << 32
    ))
    n_obj = np.bincount(pairs[:, 0], minlength=n_isl + 1)
    status = {}
    for isl, lab in pairs:
        one = DET_OWN if n_obj[isl] == 1 else DET_SHARED
        status[int(lab)] = max(one, status.get(int(lab), 0))

    boxes = ndimage.find_objects(islands)
    pad = int(np.ceil(min_sep))
    min_sep2 = float(min_sep) ** 2
    new = []
    for isl in np.flatnonzero(n_obj[1:] == 0) + 1:
        box = tuple(
            slice(max(s.start - pad, 0), s.stop + pad) for s in boxes[isl - 1]
        )
        seg_box = seg[box]
        near = np.argwhere(seg_box > 0)
        if len(near):
            pts = np.argwhere(islands[box] == isl)
            if len(pts) * len(near) <= 4096:
                diff = pts[:, None, :] - near[None, :, :]
                d2 = np.einsum("ijk,ijk->ij", diff, diff)
                flat_k = int(np.argmin(d2))
                _, j_near = divmod(flat_k, len(near))
                if d2.flat[flat_k] < min_sep2:
                    lab = int(seg_box[tuple(near[j_near])])
                    status.setdefault(lab, DET_NEAR)
                    continue
            else:
                dist, idx = cKDTree(near).query(pts)
                k = int(np.argmin(dist))
                if dist[k] < min_sep:
                    lab = int(seg_box[tuple(near[idx[k]])])
                    status.setdefault(lab, DET_NEAR)
                    continue
        new.append(isl)
    return status, islands, np.array(new, int), boxes


def island_peaks(image, islands, which, boxes=None, subpixel=True):
    """0-based (x, y) of the maximum of ``image`` in each island of ``which``.

    With ``subpixel``, refined to a fraction of a pixel by a parabola along
    each axis.
    """
    if len(which) == 0:
        return np.zeros((0, 2))
    if boxes is None:
        boxes = ndimage.find_objects(islands)
    n_w = len(which)
    iy = np.empty(n_w, dtype=int)
    ix = np.empty(n_w, dtype=int)
    for k, isl in enumerate(which):
        sl_y, sl_x = boxes[int(isl) - 1]
        mask = islands[sl_y, sl_x] == isl
        vals = image[sl_y, sl_x][mask]
        coords = np.argwhere(mask)[int(np.argmax(vals))]
        iy[k] = sl_y.start + int(coords[0])
        ix[k] = sl_x.start + int(coords[1])
    if not subpixel:
        return np.column_stack([ix, iy]).astype(float)
    ny, nx = image.shape

    def refine(lo, mid, hi):
        curv = lo - 2.0 * mid + hi
        with np.errstate(divide="ignore", invalid="ignore"):
            off = np.where(curv < 0, 0.5 * (lo - hi) / curv, 0.0)
        return np.clip(off, -0.5, 0.5)

    mid = image[iy, ix].astype(float)
    dx = refine(image[iy, np.maximum(ix - 1, 0)], mid,
                image[iy, np.minimum(ix + 1, nx - 1)])
    dy = refine(image[np.maximum(iy - 1, 0), ix], mid,
                image[np.minimum(iy + 1, ny - 1), ix])
    return np.column_stack([ix + dx, iy + dy])


def draw_discs(seg, peaks, first, radius=DISC_RADIUS):
    """Write a disc around each peak on the sky pixels of ``seg``, in place.

    The labels count up from ``first``. Where discs overlap, a pixel goes to
    the nearest peak.
    """
    half = int(np.ceil(radius)) + 1
    ny, nx = seg.shape
    for lab, (x, y) in enumerate(peaks, first):
        x0, x1 = max(int(x) - half, 0), min(int(x) + half + 2, nx)
        y0, y1 = max(int(y) - half, 0), min(int(y) + half + 2, ny)
        gy, gx = np.mgrid[y0:y1, x0:x1]
        cut = seg[y0:y1, x0:x1]
        r2 = (gx - x) ** 2 + (gy - y) ** 2
        free = cut == 0
        ours = cut >= first
        px, py = peaks[cut[ours] - first].T
        free[ours] = r2[ours] < (gx[ours] - px) ** 2 + (gy[ours] - py) ** 2
        cut[(r2 <= radius**2) & free] = lab


def choose(labels, level, detected, image, subpixel=True):
    """Keep the objects that the PSF-filtered image detects, and add its own.

    Parameters
    ----------
    labels : numpy.ndarray
        Footprints on the round image, 1 to n, 0 for sky
    level : numpy.ndarray
        Light each of the n stands on
    detected : numpy.ndarray of bool
        Pixels detected on the PSF-filtered image
    image : numpy.ndarray
        The PSF-filtered image
    subpixel : bool
        Whether a new object's disc is centred on a fraction of a pixel
        (:func:`island_peaks`)

    Returns
    -------
    labels : numpy.ndarray
        Footprints of the kept objects, then of the new ones, 1 to m;
        ``NO_ROW`` for those of the others
    level : numpy.ndarray
        Light each of the m objects stands on, 0 for a new one
    status : numpy.ndarray
        ``PSF_DET`` of the m objects
    """
    status, islands, new, boxes = assign_islands(labels, detected)
    # An island on the light of a brighter object is that light.
    lit = np.unique(islands[(labels == NO_ROW) & detected])
    new = new[~np.isin(new, lit)]
    kept = np.array(sorted(status), int)
    # The last entry is that of the label NO_ROW, -1.
    number = np.full(labels.max() + 2, NO_ROW, labels.dtype)
    number[0] = 0
    number[kept] = np.arange(1, len(kept) + 1)
    labels = number[labels]
    draw_discs(
        labels,
        island_peaks(image, islands, new, boxes=boxes, subpixel=subpixel),
        len(kept) + 1,
    )
    return labels, np.r_[level[kept - 1], np.zeros(len(new))], np.array(
        [status[k] for k in kept] + [DET_NEW] * len(new), np.int32
    )
