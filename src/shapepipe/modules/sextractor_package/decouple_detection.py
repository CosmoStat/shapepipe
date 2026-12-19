"""PSF-MATCHED DETECTION WITH THE ROUND IMAGE'S SEGMENTATION.

Decide *which* objects of a tile are detected with a filter that follows the
PSF, and take everything else (footprints, deblending, flags, photometry,
the segmentation UberSeg reads) from the release's SExtractor run on the
compact round filter.

Why: near the limit a round filter selects noise excesses that deconvolve
anti-aligned with the PSF, so detection must carry the PSF's anisotropy. But
handing SExtractor the PSF-filtered image as its detection image also moves
the segmentation and the deblending onto an image that is wider and elongated
along the PSF: close pairs lying along the PSF axis merge into one unflagged
object, which is a PSF leakage of its own. Here the PSF-filtered image only
answers yes or no.

Three SExtractor runs:

1. the release's run, already done by the runner: rows and segmentation;
2. the ``coadd_psf_map`` run (dual-image mode on the PSF-filtered tile).
   Only the union of its footprints is used, as *islands* of connected
   detected pixels, so its deblending has no effect;
3. the release's configuration again, in dual-image mode on the tile plus a
   compact round marker at each object only run 2 found, which gives those
   objects rows measured on the tile with their neighbours known to
   SExtractor (subject to SExtractor's dual-image background difference,
   see sextractor_script.py). Only the marked rows are used.

Rules (:func:`assign_islands`):

* an object of run 1 is detected if a detected pixel of run 2 falls in its
  footprint;
* an island touching no footprint belongs to the nearest one if that is
  closer than ``MIN_SEP`` pixels: the same object with its noise peak
  displaced, or a companion the round image does not separate;
* any other island is a new object, at the island's peak.

So every island is used, and an object enters or leaves the catalogue by run
2 alone. Objects of run 1 that run 2 does not detect leave the catalogue;
their footprints stay in the segmentation, as those of rows a catalogue join
drops do (-1 once relabelled).

A new object's footprint is a disc of ``DISC_RADIUS`` pixels. The round image
holds no isophote for it at the release threshold, one at a lower threshold
would be shaped by the noise, and the PSF-filtered image's would carry the
PSF's shape into its neighbours' UberSeg masks. A disc favours no direction.
"""

import os
import shutil
import time

import numpy as np
from astropy.io import fits
from scipy import ndimage
from scipy.spatial import cKDTree

from shapepipe.modules.sextractor_package import sextractor_script as ss
from shapepipe.modules.sextractor_package.match_catalogue import (
    UNMATCHED_LABEL,
    relabel,
)
from shapepipe.pipeline.execute import execute

# Closest an island may lie to a round footprint (pixels, centre to centre)
# and still be a new object. Larger than a marker's footprint, so a marker
# does not merge with a neighbour.
MIN_SEP = 5.0

# Footprint of a new object. Its 21 pixels exceed the 3 to 14 of the faintest
# quarter of round footprints on real tiles, so neighbours mask it generously.
DISC_RADIUS = 2.5

# Marker: a Gaussian of the release filter's width (3 px FWHM), whose filtered
# peak is MARKER_PEAK times the local detection threshold.
MARKER_SIGMA = 3.0 / 2.3548
MARKER_PEAK = 5.0

# Largest distance between a new object's peak and its row in run 3 (pixels).
MARKER_MATCH = 1.5

# PSF_DET column: how run 2 detected the object.
DET_OWN, DET_SHARED, DET_NEAR, DET_NEW = 1, 2, 3, 4

_EIGHT = np.ones((3, 3), int)


def assign_islands(seg, detected, min_sep=MIN_SEP, return_boxes=False):
    """Match the PSF-filtered run's islands to the round run's footprints.

    Parameters
    ----------
    seg : numpy.ndarray
        Segmentation of the round run (labels, 0 on sky)
    detected : numpy.ndarray of bool
        Pixels detected by the PSF-filtered run
    min_sep : float
        An island closer than this to a footprint is not a new object
    return_boxes : bool, optional
        If True, also return ``ndimage.find_objects(islands)`` so callers can
        reuse bounding boxes in :func:`island_peaks`.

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
    boxes : list, optional
        Returned only when ``return_boxes=True``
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
    new_arr = np.array(new, int)
    if return_boxes:
        return status, islands, new_arr, boxes
    return status, islands, new_arr


def island_peaks(image, islands, which, boxes=None):
    """0-based (x, y) of the maximum of ``image`` in each island of ``which``.

    Refined to a fraction of a pixel by a parabola along each axis.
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


def add_markers(image, peaks, thresholds):
    """``image`` plus a round Gaussian at each peak.

    ``thresholds`` is the detection threshold at each peak, in the units of
    the filtered image. For a round 3-px filter of the marker's width, the
    factor of 2 recovers a filtered peak of ``MARKER_PEAK`` times threshold
    (still well above threshold, ~3.5x at maximum stretch, with a
    counter-stretched filter).
    """
    out = image.copy()
    half = int(np.ceil(5 * MARKER_SIGMA))
    ny, nx = image.shape
    for (x, y), thr in zip(peaks, thresholds):
        x0, x1 = max(int(x) - half, 0), min(int(x) + half + 2, nx)
        y0, y1 = max(int(y) - half, 0), min(int(y) + half + 2, ny)
        gy, gx = np.mgrid[y0:y1, x0:x1]
        r2 = (gx - x) ** 2 + (gy - y) ** 2
        out[y0:y1, x0:x1] += (
            2.0 * MARKER_PEAK * thr * np.exp(-0.5 * r2 / MARKER_SIGMA**2)
        )
    return out


def local_thresholds(peaks, weight, data):
    """Round-run detection threshold at each peak (image units).

    The nearest object's ``THRESHOLD``, scaled by the weights: SExtractor's
    threshold goes as the noise, weight^(-1/2). If the round catalogue is
    empty, falls back to ``weight^(-1/2)`` at each peak.
    """
    def at(pos):
        col = np.clip(np.rint(pos[:, 0]).astype(int), 0, weight.shape[1] - 1)
        row = np.clip(np.rint(pos[:, 1]).astype(int), 0, weight.shape[0] - 1)
        return weight[row, col].astype(float)

    w_peak = at(peaks)
    if len(data) == 0:
        return np.where(
            w_peak > 0,
            1.0 / np.sqrt(np.where(w_peak > 0, w_peak, 1.0)),
            1.0,
        )

    xy = np.column_stack([data["X_IMAGE"] - 1.0, data["Y_IMAGE"] - 1.0])
    _, idx = cKDTree(xy).query(peaks)
    w_obj = at(xy[idx])
    ratio = np.where((w_obj > 0) & (w_peak > 0),
                     w_obj / np.where(w_peak > 0, w_peak, 1.0), 1.0)
    return data["THRESHOLD"][idx].astype(float) * np.sqrt(ratio)


def draw_discs(seg, peaks, labels, radius=DISC_RADIUS):
    """Write a disc of each label on the sky pixels of ``seg``, in place."""
    half = int(np.ceil(radius)) + 1
    ny, nx = seg.shape
    for (x, y), lab in zip(peaks, labels):
        x0, x1 = max(int(x) - half, 0), min(int(x) + half + 2, nx)
        y0, y1 = max(int(y) - half, 0), min(int(y) + half + 2, ny)
        gy, gx = np.mgrid[y0:y1, x0:x1]
        cut = seg[y0:y1, x0:x1]
        cut[((gx - x) ** 2 + (gy - y) ** 2 <= radius**2) & (cut == 0)] = lab


def _objects(path):
    with fits.open(path) as hdul:
        return [hdu.copy() for hdu in hdul]


def _rewrite(path, hdus, table):
    fits.HDUList(
        [table if h.name == "LDAC_OBJECTS" else h for h in hdus]
    ).writeto(path, overwrite=True)


def append_rows_in_memory(hdus, rows, numbers):
    """Return ``hdus`` with ``rows`` appended to ``LDAC_OBJECTS``."""
    objects = next(h for h in hdus if h.name == "LDAC_OBJECTS")
    n_old = len(objects.data)
    new = fits.BinTableHDU.from_columns(
        objects.columns, header=objects.header, nrows=n_old + len(rows),
        name="LDAC_OBJECTS",
    )
    for name in objects.columns.names:
        new.data[name][n_old:] = (
            numbers if name == "NUMBER" else rows[name]
        )
    return [new if h is objects else h for h in hdus]


def append_rows(cat_path, rows, numbers):
    """Append ``rows`` (same columns) to a catalogue, numbered ``numbers``."""
    hdus = _objects(cat_path)
    hdus = append_rows_in_memory(hdus, rows, numbers)
    fits.HDUList(hdus).writeto(cat_path, overwrite=True)


def keep_detected_in_memory(hdus, status):
    """Return ``hdus`` filtered to ``status`` with ``PSF_DET`` appended."""
    objects = next(h for h in hdus if h.name == "LDAC_OBJECTS")
    data = objects.data
    number = np.asarray(data["NUMBER"], np.int64)
    det = np.array([status.get(int(n), 0) for n in number], np.int32)
    keep = det > 0
    columns = []
    for col in objects.columns:
        array = data[col.name]
        if col.name == "SEG_VIGNET":
            array = relabel(np.asarray(array), number,
                            np.where(keep, number, UNMATCHED_LABEL))
        columns.append(fits.Column(
            name=col.name, format=col.format, unit=col.unit, dim=col.dim,
            array=array[keep],
        ))
    columns.append(fits.Column(name="PSF_DET", format="J", array=det[keep]))
    new = fits.BinTableHDU.from_columns(
        columns, header=objects.header, name="LDAC_OBJECTS",
    )
    return [new if h is objects else h for h in hdus]


def keep_detected(cat_path, status):
    """Keep the rows in ``status`` and record it as the column ``PSF_DET``.

    ``SEG_VIGNET`` labels of the rows that leave become
    ``UNMATCHED_LABEL``; vignetmaker does the same with the full
    segmentation, from ``SEG_LABEL``.
    """
    hdus = _objects(cat_path)
    hdus = keep_detected_in_memory(hdus, status)
    fits.HDUList(hdus).writeto(cat_path, overwrite=True)


def _run(command, w_log):
    w_log.info(f"Calling command: {command}")
    stderr, stdout = execute(command)
    stdout, stderr = ss.SExtractorCaller.parse_errors(stderr, stdout)
    if stderr:
        raise RuntimeError(f"SExtractor failed: {command}\n{stderr}")


def run_psf_detection(
    image_path, weight_path, detect_path, exec_path, psf_dot_sex, dot_conv,
    tmp_dir, num_str, w_log,
):
    """Run SExtractor Run 2 on the PSF-filtered image and return its seg path."""
    os.makedirs(tmp_dir, exist_ok=True)
    par = os.path.join(tmp_dir, "number.param")
    with open(par, "w") as f:
        f.write("NUMBER\n")
    psf_run = ss.SExtractorCaller(
        [image_path, weight_path, detect_path], tmp_dir, num_str,
        psf_dot_sex, par, dot_conv, True, False, False, True, False,
        False, False, check_image=["SEGMENTATION"], output_prefix="psf",
    )
    _run(psf_run.make_command_line(exec_path), w_log)
    return psf_run.check_paths["SEGMENTATION"]


def add_new_objects(
    cat_path, seg_path, image_path, weight_path, detect_path, exec_path,
    dot_sex, dot_param, dot_conv, psf_dot_sex, work_dir, num_str, w_log,
    *,
    run2_seg_path=None,
    hdus=None,
    return_state=False,
):
    """Runs 2 and 3: add the PSF-only objects to run 1's products.

    Rewrites the catalogue with the new rows appended (``NUMBER`` continuing
    run 1's) and the SEGMENTATION check image with their discs. When
    ``hdus`` and ``return_state=True`` are given, updates ``hdus`` in memory
    without rewriting ``cat_path`` and returns ``(status, hdus, seg, weight,
    image, saturate)`` for downstream in-memory fusion.

    Returns
    -------
    dict or tuple
        Detection status dict, or ``(status, hdus, seg, weight, image,
        saturate)`` when ``return_state=True``.
    """
    tmp = os.path.join(work_dir, f"decouple{num_str}")
    os.makedirs(tmp, exist_ok=True)
    t_total = time.perf_counter()
    try:
        # run 2: only its segmentation is used (may already have run concurrently)
        t_r2 = time.perf_counter()
        if run2_seg_path is None:
            run2_seg_path = run_psf_detection(
                image_path, weight_path, detect_path, exec_path,
                psf_dot_sex, dot_conv, tmp, num_str, w_log,
            )
            run2_s = time.perf_counter() - t_r2
        else:
            run2_s = 0.0
        detected = fits.getdata(run2_seg_path) > 0

        t_asgn = time.perf_counter()
        with fits.open(seg_path) as hdul:
            seg, seg_hdr = np.array(hdul[0].data), hdul[0].header.copy()
        status, islands, new, boxes = assign_islands(
            seg, detected, return_boxes=True
        )
        peaks = island_peaks(
            fits.getdata(detect_path), islands, new, boxes=boxes
        )
        del islands, detected, boxes
        assign_s = time.perf_counter() - t_asgn

        write_cat = hdus is None
        if hdus is None:
            hdus = _objects(cat_path)
        data = next(h for h in hdus if h.name == "LDAC_OBJECTS").data
        n_round = len(data)
        n_lost = 0
        run3_s = 0.0
        weight = None
        image = None
        saturate = None
        if len(new):
            # run 3: the release configuration on the tile plus markers
            t_r3 = time.perf_counter()
            with fits.open(image_path, memmap=False) as ihdul:
                ihdu = ihdul[0] if ihdul[0].data is not None else ihdul[1]
                image = ihdu.data
                hdr = ihdu.header.copy()
                if "SATURATE" in hdr:
                    try:
                        saturate = float(hdr["SATURATE"])
                    except (TypeError, ValueError):
                        saturate = None
            weight = fits.getdata(weight_path)
            marked = os.path.join(tmp, "marked.fits")
            thr = local_thresholds(peaks, weight, data)
            fits.PrimaryHDU(
                add_markers(image.astype(np.float32), peaks, thr), header=hdr,
            ).writeto(marked)
            if not return_state:
                del image, weight
                image = weight = None
            mark_run = ss.SExtractorCaller(
                [image_path, weight_path, marked], tmp, num_str, dot_sex,
                dot_param, dot_conv, True, False, False, True, False, False,
                False, output_prefix="marked", check_image=[""],
            )
            _run(mark_run.make_command_line(exec_path), w_log)
            rows = next(
                h for h in _objects(mark_run.path_output_file)
                if h.name == "LDAC_OBJECTS"
            ).data
            if len(rows):
                xy = np.column_stack(
                    [rows["X_IMAGE"] - 1.0, rows["Y_IMAGE"] - 1.0]
                )
                dist, idx = cKDTree(xy).query(peaks)
                valid = np.flatnonzero(dist < MARKER_MATCH)
                order = valid[np.argsort(dist[valid])]
                _, first = np.unique(idx[order], return_index=True)
                keep = np.sort(order[first])
                n_lost = len(peaks) - len(keep)
                peaks, idx = peaks[keep], idx[keep]
            else:
                n_lost = len(peaks)
                peaks, idx = peaks[:0], np.array([], dtype=int)
            if len(idx):
                max_num = int(np.max(data["NUMBER"])) if len(data) else 0
                start = max(max_num, int(seg.max())) + 1
                numbers = np.arange(start, start + len(idx))
                hdus = append_rows_in_memory(hdus, rows[idx], numbers)
                if write_cat:
                    fits.HDUList(hdus).writeto(cat_path, overwrite=True)
                draw_discs(seg, peaks, numbers)
                fits.PrimaryHDU(seg, header=seg_hdr).writeto(
                    seg_path, overwrite=True
                )
                status.update({int(n): DET_NEW for n in numbers})
            run3_s = time.perf_counter() - t_r3
        total_s = time.perf_counter() - t_total
        count = np.bincount(np.fromiter(status.values(), dtype=int), minlength=5)
        w_log.info(
            f"PSF-matched detection: {n_round} round objects, "
            f"{n_round - count[1:4].sum()} not detected; "
            f"{count[DET_OWN]} alone in their island, {count[DET_SHARED]} "
            f"sharing one, {count[DET_NEAR]} by distance; {count[DET_NEW]} "
            f"new, {n_lost} new peaks without a row "
            f"(timing: run2={run2_s:.2f}s assign={assign_s:.2f}s "
            f"run3={run3_s:.2f}s total={total_s:.2f}s)"
        )
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    if return_state:
        return status, hdus, seg, weight, image, saturate
    return status
