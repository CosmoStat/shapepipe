"""SELF-CONTAINED NATIVE DETECTION COLUMNS FOR STAGE 2.

Adds the native Stage 2 columns to a tile's SExtractor FITS-LDAC catalogue
(``sexcat-XXX-YYY.fits``) under ``tile_detection: sextractor``, eliminating
dependence on external MegaPipe catalogues and external bright-star/coverage
mask ladders:

* ``OBJECT_ID`` (int64): ``10**12 + TILE_ID * 10**6 + NUMBER``
* ``PSF_DET`` (int32): Option A detection status (1..4 when decoupled PSF
  detection ran, 0 otherwise)
* ``BLEND_ID`` (int32): smallest ``NUMBER`` in the 8-connected group of
  touching kept footprints in ``SEGMENTATION``
* ``N_BLEND`` (int32): number of kept objects in that blend group
* ``MASK_NATIVE`` (int32): bitmask —
  ``1`` Gaia DR3 star halo, ``2`` Gaia DR3 star body,
  ``4`` pixel defect or saturation, ``8`` no r-band data
* ``STAR_FLAG`` (bool): clean unsaturated point sources on the local
  ``FLUX_RADIUS`` stellar locus (for Tractor PSF stacking; does not veto on
  star-body or star-halo bits)
"""

import time

import numpy as np
from astropy.io import fits
from scipy.signal import find_peaks
from scipy.spatial import cKDTree

from shapepipe.utilities import cfis
from shapepipe.utilities.stellar_locus import local_star_size

# MASK_NATIVE bit definitions (Stage 2 interface contract).
MASK_STAR_HALO = 1
MASK_STAR_BODY = 2
MASK_PIXEL_DEFECT = 4
MASK_NO_R_DATA = 8

# PSF_DET value when decoupled PSF detection was not active.
PSF_DET_UNFILTERED = 0

# SExtractor FLAGS bits indicating saturation, corrupted photometry, or
# extraction/deblend overflow (excluding blending bits 1 and 2 and boundary
# aperture truncation bit 8).
_SEX_DEFECT_BITS = 4 | 16 | 32 | 64 | 128

# Gaia DR3 bright-star mask magnitude limits and MegaCam empirical radius law
# calibrated against UNIONS DR6 healsparse masks (n1/n2 halos, n4 star bodies).
GAIA_HALO_GMAX = 10.8
GAIA_BODY_GMAX = 17.5
_GAIA_GMIN_CLAMP = 3.0

# Row-strip height for memory-lean 10k x 10k segmap/weight scans.
_STRIP_ROWS = 1024


def gaia_star_body_radius(g_mag):
    """Star-body mask radius in arcsec from Gaia DR3 ``phot_g_mean_mag``.

    Empirical MegaCam star-body profile calibrated to UNIONS DR6 ``n4``
    across ``6 <= G <= 17.5`` (~131" at G=6.25, ~55" at G=10.25, ~25" at
    G=13.25, ~7" at G=17.25; 0 for ``G > 17.5``).
    """
    g = np.asarray(g_mag, dtype=np.float64)
    gc = np.maximum(g, _GAIA_GMIN_CLAMP)
    valid = np.isfinite(g) & (g <= GAIA_BODY_GMAX)
    r = np.zeros_like(g, dtype=np.float64)
    r[valid] = 10.0 ** (
        2.51262 - 0.04477 * gc[valid] - 0.002984 * gc[valid] ** 2
    )
    return r[()] if r.ndim == 0 else r


def gaia_star_halo_radius(g_mag):
    """Star-halo mask radius in arcsec from Gaia DR3 ``phot_g_mean_mag``.

    CFHT/MegaCam internal optical ghost reflection ring (~220"-245", ~7.5'
    diameter) calibrated to UNIONS DR6 ``n1 | n2`` halos for ``G <= 10.8``.
    """
    g = np.asarray(g_mag, dtype=np.float64)
    gc = np.maximum(g, _GAIA_GMIN_CLAMP)
    valid = np.isfinite(g) & (g <= GAIA_HALO_GMAX)
    r = np.zeros_like(g, dtype=np.float64)
    r[valid] = 220.0 + 5.5 * np.maximum(GAIA_HALO_GMAX - gc[valid], 0.0)
    return r[()] if r.ndim == 0 else r


def _unit_xyz(ra_deg, dec_deg):
    """Convert ``(ra, dec)`` in degrees to unit-sphere ``(N, 3)`` Cartesian."""
    ra = np.deg2rad(np.asarray(ra_deg, dtype=np.float64))
    dec = np.deg2rad(np.asarray(dec_deg, dtype=np.float64))
    cd = np.cos(dec)
    return np.column_stack([cd * np.cos(ra), cd * np.sin(ra), np.sin(dec)])


def _chord(arcsec):
    """Unit-sphere chord length for an angular radius in arcsec."""
    rad = np.deg2rad(np.asarray(arcsec, dtype=np.float64) / 3600.0)
    return 2.0 * np.sin(0.5 * rad)


def load_gaia_catalogue(path):
    """Load Gaia DR3 bright stars (and optional binaries) from npz or FITS.

    Supports ``.npz`` written by ``workflow/scripts/build_gaia_binaries.py
    --include-stars`` (``star_ra``, ``star_dec``, ``phot_g_mean_mag``, plus
    binary ``ra``, ``dec``), standalone Gaia ``.npz`` (``ra``, ``dec``,
    ``phot_g_mean_mag`` or ``gmag``), and FITS tables with ``RA``/``DEC`` and
    ``PHOT_G_MEAN_MAG``/``G``.
    """
    path = str(path)
    out = {
        "star_ra": np.zeros(0, dtype=np.float64),
        "star_dec": np.zeros(0, dtype=np.float64),
        "star_g": np.zeros(0, dtype=np.float64),
        "bin_ra": np.zeros(0, dtype=np.float64),
        "bin_dec": np.zeros(0, dtype=np.float64),
    }
    if path.endswith(".npz"):
        with np.load(path, allow_pickle=False) as z:
            files = set(z.files)
            if {"star_ra", "star_dec"}.issubset(files):
                out["star_ra"] = np.asarray(z["star_ra"], dtype=np.float64)
                out["star_dec"] = np.asarray(z["star_dec"], dtype=np.float64)
                gkey = next(
                    (
                        k
                        for k in ("phot_g_mean_mag", "star_gmag", "gmag", "g")
                        if k in files
                    ),
                    None,
                )
                if gkey is None:
                    raise ValueError(f"Gaia npz {path} lacks magnitude column")
                out["star_g"] = np.asarray(z[gkey], dtype=np.float64)
                if {"ra", "dec"}.issubset(files):
                    out["bin_ra"] = np.asarray(z["ra"], dtype=np.float64)
                    out["bin_dec"] = np.asarray(z["dec"], dtype=np.float64)
            elif {"ra", "dec"}.issubset(files):
                gkey = next(
                    (
                        k
                        for k in ("phot_g_mean_mag", "gmag", "g")
                        if k in files
                    ),
                    None,
                )
                if gkey is not None:
                    out["star_ra"] = np.asarray(z["ra"], dtype=np.float64)
                    out["star_dec"] = np.asarray(z["dec"], dtype=np.float64)
                    out["star_g"] = np.asarray(z[gkey], dtype=np.float64)
                    if "is_binary" in files:
                        bm = np.asarray(z["is_binary"], dtype=bool)
                        out["bin_ra"] = out["star_ra"][bm]
                        out["bin_dec"] = out["star_dec"][bm]
                else:
                    # Binary-only catalogue (ra, dec without magnitudes)
                    out["bin_ra"] = np.asarray(z["ra"], dtype=np.float64)
                    out["bin_dec"] = np.asarray(z["dec"], dtype=np.float64)
            else:
                raise ValueError(
                    f"Gaia npz {path} must contain star_ra/star_dec or ra/dec"
                )
        return out

    with fits.open(path, memmap=False) as hdul:
        hdu = next(
            (
                h
                for h in hdul
                if h.data is not None and getattr(h.data, "names", None)
            ),
            None,
        )
        if hdu is None:
            raise ValueError(f"No table HDU found in Gaia catalogue {path}")
        names = {n.lower(): n for n in hdu.data.names}
        ra_col = names.get("ra") or names.get("star_ra")
        dec_col = names.get("dec") or names.get("star_dec")
        g_col = (
            names.get("phot_g_mean_mag")
            or names.get("gmag")
            or names.get("g")
        )
        if not (ra_col and dec_col and g_col):
            raise ValueError(
                f"Gaia FITS {path} needs RA, DEC, and PHOT_G_MEAN_MAG/G"
            )
        out["star_ra"] = np.asarray(hdu.data[ra_col], dtype=np.float64)
        out["star_dec"] = np.asarray(hdu.data[dec_col], dtype=np.float64)
        out["star_g"] = np.asarray(hdu.data[g_col], dtype=np.float64)
        if "is_binary" in names:
            bm = np.asarray(hdu.data[names["is_binary"]], dtype=bool)
            out["bin_ra"] = out["star_ra"][bm]
            out["bin_dec"] = out["star_dec"][bm]
    return out


def compute_blend_groups(seg, numbers):
    """Group kept objects whose segmentation footprints touch (8-connectivity).

    Labels present in ``seg`` but absent from ``numbers`` (footprints rejected
    by PSF-matched detection) are ignored when connecting kept objects.
    Each kept object receives ``BLEND_ID`` equal to the smallest ``NUMBER`` in
    its connected component and ``N_BLEND`` equal to the component size.

    Parameters
    ----------
    seg : numpy.ndarray
        2D integer ``SEGMENTATION`` check image (0 on sky, >0 object labels)
    numbers : array_like of int
        Kept catalogue ``NUMBER``s (positive, unique)

    Returns
    -------
    blend_id : numpy.ndarray of int32
    n_blend : numpy.ndarray of int32
    """
    nums = np.asarray(numbers, dtype=np.int32)
    n_obj = len(nums)
    if n_obj == 0:
        return np.zeros(0, dtype=np.int32), np.zeros(0, dtype=np.int32)

    seg_max = int(seg.max()) if seg.size else 0
    num_max = int(nums.max())
    max_lab = max(seg_max, num_max)
    # Lookup table mapping segmap label -> catalogue row index (-1 if not kept)
    lut = np.full(max_lab + 1, -1, dtype=np.int32)
    lut[nums] = np.arange(n_obj, dtype=np.int32)

    # Path-compressed Union-Find over 0..n_obj-1
    parent = np.arange(n_obj, dtype=np.int32)

    def _find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def _union_pairs(a, b):
        m = (a != b) & (a > 0) & (b > 0)
        if not np.any(m):
            return
        ia = lut[a[m]]
        ib = lut[b[m]]
        kept = (ia >= 0) & (ib >= 0)
        if not np.any(kept):
            return
        ia = ia[kept]
        ib = ib[kept]
        # Deduplicate directed pairs before unioning
        lo = np.minimum(ia, ib).astype(np.int64)
        hi = np.maximum(ia, ib).astype(np.int64)
        keys = np.unique((lo << 32) | hi)
        for k in keys:
            u = _find(int(k >> 32))
            v = _find(int(k & 0xFFFFFFFF))
            if u != v:
                if nums[u] < nums[v]:
                    parent[v] = u
                else:
                    parent[u] = v

    ny = seg.shape[0]
    for y0 in range(0, ny, _STRIP_ROWS):
        y1 = min(y0 + _STRIP_ROWS, ny)
        strip = seg[y0:y1]
        # Horizontal neighbours within strip
        if strip.shape[1] > 1:
            _union_pairs(strip[:, :-1], strip[:, 1:])
        # Vertical and diagonal neighbours, including seam to next strip
        y1_v = min(y1 + 1, ny)
        if y1_v - y0 > 1:
            sv = seg[y0:y1_v]
            _union_pairs(sv[:-1, :], sv[1:, :])
            if sv.shape[1] > 1:
                _union_pairs(sv[:-1, :-1], sv[1:, 1:])
                _union_pairs(sv[:-1, 1:], sv[1:, :-1])

    # Flatten roots and pick minimum NUMBER per component
    roots = np.array([_find(i) for i in range(n_obj)], dtype=np.int32)
    uniq, inv, counts = np.unique(
        roots, return_inverse=True, return_counts=True
    )
    # Union keeps the smaller-NUMBER root; compute explicitly via minimum.at
    # to be invariant to traversal order.
    min_num = np.full(len(uniq), np.iinfo(np.int32).max, dtype=np.int32)
    np.minimum.at(min_num, inv, nums)
    blend_id = min_num[inv].astype(np.int32)
    n_blend = counts[inv].astype(np.int32)
    return blend_id, n_blend


def compute_gaia_star_masks(ra, dec, gaia_ra, gaia_dec, gaia_g):
    """Compute ``MASK_STAR_HALO`` (bit 1) and ``MASK_STAR_BODY`` (bit 2).

    Parameters
    ----------
    ra, dec : array_like
        Catalogue object sky positions in degrees
    gaia_ra, gaia_dec, gaia_g : array_like
        Gaia DR3 star positions (degrees) and ``phot_g_mean_mag``

    Returns
    -------
    numpy.ndarray of int32
        Per-object bitmask with bits ``MASK_STAR_HALO`` and ``MASK_STAR_BODY``
    """
    ra = np.asarray(ra, dtype=np.float64)
    dec = np.asarray(dec, dtype=np.float64)
    n_obj = len(ra)
    mask = np.zeros(n_obj, dtype=np.int32)
    if n_obj == 0 or len(gaia_ra) == 0:
        return mask

    gaia_ra = np.asarray(gaia_ra, dtype=np.float64)
    gaia_dec = np.asarray(gaia_dec, dtype=np.float64)
    gaia_g = np.asarray(gaia_g, dtype=np.float64)

    r_body = gaia_star_body_radius(gaia_g)
    r_halo = gaia_star_halo_radius(gaia_g)
    active = (r_body > 0.0) | (r_halo > 0.0)
    if not np.any(active):
        return mask

    # Coarse spherical prefilter around catalogue centroid + max mask radius
    obj_xyz = _unit_xyz(ra, dec)
    centre = obj_xyz.mean(axis=0)
    cnorm = np.linalg.norm(centre)
    if cnorm > 0:
        centre /= cnorm
        max_obj_chord = float(
            np.max(np.linalg.norm(obj_xyz - centre, axis=1))
        )
        max_rad = max(float(r_halo[active].max()), float(r_body[active].max()))
        pad_chord = float(_chord(max_rad))
        s_xyz = _unit_xyz(gaia_ra[active], gaia_dec[active])
        dist_c = np.linalg.norm(s_xyz - centre, axis=1)
        near_tile = dist_c <= (max_obj_chord + pad_chord + 1e-4)
        if not np.any(near_tile):
            return mask
        s_xyz = s_xyz[near_tile]
        rb = r_body[active][near_tile]
        rh = r_halo[active][near_tile]
    else:
        s_xyz = _unit_xyz(gaia_ra[active], gaia_dec[active])
        rb = r_body[active]
        rh = r_halo[active]

    tree = cKDTree(obj_xyz)
    halo_idx = np.flatnonzero(rh > 0.0)
    if len(halo_idx):
        hits = tree.query_ball_point(s_xyz[halo_idx], _chord(rh[halo_idx]))
        for h in hits:
            if h:
                mask[h] |= MASK_STAR_HALO

    body_idx = np.flatnonzero(rb > 0.0)
    if len(body_idx):
        hits = tree.query_ball_point(s_xyz[body_idx], _chord(rb[body_idx]))
        for h in hits:
            if h:
                mask[h] |= MASK_STAR_BODY

    return mask


def compute_pixel_masks(
    x_pix, y_pix, flags, seg, numbers, weight, image=None, saturate=None
):
    """Compute ``MASK_PIXEL_DEFECT`` (bit 4) and ``MASK_NO_R_DATA`` (bit 8).

    Parameters
    ----------
    x_pix, y_pix : array_like
        0-indexed tile pixel positions (``XWIN_IMAGE - 1``, ``YWIN_IMAGE - 1``)
    flags : array_like of int
        SExtractor ``FLAGS``
    seg : numpy.ndarray
        2D ``SEGMENTATION`` check image
    numbers : array_like of int
        Kept catalogue ``NUMBER``s
    weight : numpy.ndarray
        2D tile weight map
    image : numpy.ndarray, optional
        2D tile image (used for non-finite and ``saturate`` checks)
    saturate : float, optional
        Saturation threshold in image ADU (from tile ``SATURATE`` header)

    Returns
    -------
    numpy.ndarray of int32
        Per-object bitmask with ``MASK_PIXEL_DEFECT`` and ``MASK_NO_R_DATA``
    """
    nums = np.asarray(numbers, dtype=np.int32)
    n_obj = len(nums)
    mask = np.zeros(n_obj, dtype=np.int32)
    if n_obj == 0:
        return mask

    ny, nx = weight.shape
    xf = np.asarray(x_pix, dtype=np.float64)
    yf = np.asarray(y_pix, dtype=np.float64)
    fin = np.isfinite(xf) & np.isfinite(yf)
    ix = np.full(n_obj, -1, dtype=np.int64)
    iy = np.full(n_obj, -1, dtype=np.int64)
    if np.any(fin):
        ix[fin] = np.rint(xf[fin]).astype(np.int64)
        iy[fin] = np.rint(yf[fin]).astype(np.int64)
    in_bounds = fin & (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)

    no_data = ~in_bounds
    if np.any(in_bounds):
        ib = np.flatnonzero(in_bounds)
        w_val = weight[iy[ib], ix[ib]]
        bad_c = (~np.isfinite(w_val)) | (w_val <= 0)
        if image is not None:
            bad_c |= ~np.isfinite(image[iy[ib], ix[ib]])
        no_data[ib] = bad_c
    mask[no_data] |= MASK_NO_R_DATA

    # SExtractor saturation / corrupted photometry / overflow bits
    flg = np.asarray(flags, dtype=np.int64)
    defect = (flg & _SEX_DEFECT_BITS) != 0

    # Scan segmap footprints in row strips for zero-weight or saturated pixels
    max_lab = max(int(seg.max()) if seg.size else 0, int(nums.max()))
    lut = np.full(max_lab + 1, -1, dtype=np.int32)
    lut[nums] = np.arange(n_obj, dtype=np.int32)
    has_sat = (
        (image is not None)
        and (saturate is not None)
        and np.isfinite(saturate)
    )

    for y0 in range(0, ny, _STRIP_ROWS):
        y1 = min(y0 + _STRIP_ROWS, ny)
        s_strip = seg[y0:y1]
        w_strip = weight[y0:y1]
        bad_px = (s_strip > 0) & ((~np.isfinite(w_strip)) | (w_strip <= 0))
        if image is not None:
            im_strip = image[y0:y1]
            bad_px |= (s_strip > 0) & (~np.isfinite(im_strip))
            if has_sat:
                bad_px |= (s_strip > 0) & (im_strip >= saturate)
        if np.any(bad_px):
            labs = np.unique(s_strip[bad_px])
            idx = lut[labs]
            idx = idx[idx >= 0]
            if len(idx):
                defect[idx] = True

    mask[defect] |= MASK_PIXEL_DEFECT
    return mask


def select_tile_stars(
    mag_auto,
    flux_radius,
    flags,
    mask_native,
    x,
    y,
    *,
    ra=None,
    dec=None,
    bin_ra=None,
    bin_dec=None,
    r_min=18.0,
    r_max=22.0,
    half_width=0.12,
    binary_veto_arcsec=1.0,
):
    """Select clean unsaturated point sources on the stellar locus around them.

    Excludes SExtractor-flagged objects and ``MASK_PIXEL_DEFECT`` /
    ``MASK_NO_R_DATA`` but explicitly does **not** veto on ``MASK_STAR_BODY``
    or ``MASK_STAR_HALO`` (bright PSF stars sit inside their own star-body
    mask). When Gaia DR3 binary coordinates are supplied, vetoes objects within
    ``binary_veto_arcsec``.

    Returns
    -------
    star_flag : numpy.ndarray of bool
    locus_mode : float
        Modal stellar ``FLUX_RADIUS`` [px], or ``np.nan`` if undetermined
    """
    mag = np.asarray(mag_auto, dtype=np.float64)
    fr = np.asarray(flux_radius, dtype=np.float64)
    flg = np.asarray(flags, dtype=np.int64)
    m_nat = np.asarray(mask_native, dtype=np.int32)
    n_obj = len(mag)
    if n_obj == 0:
        return np.zeros(0, dtype=bool), float("nan")

    clean_px = (m_nat & (MASK_PIXEL_DEFECT | MASK_NO_R_DATA)) == 0
    base = (
        (flg == 0)
        & clean_px
        & np.isfinite(mag)
        & (mag > r_min)
        & (mag < r_max)
        & np.isfinite(fr)
        & (fr > 0.5)
        & (fr < 6.0)
    )
    if int(base.sum()) < 5:
        return np.zeros(n_obj, dtype=bool), float("nan")

    bright = base & (mag < min(20.5, r_max))
    sample = fr[bright] if int(bright.sum()) >= 15 else fr[base]

    bins = np.arange(0.8, 5.02, 0.02)
    hist, edges = np.histogram(sample, bins=bins)
    kernel = np.array([1.0, 4.0, 6.0, 4.0, 1.0], dtype=np.float64)
    smooth = np.convolve(hist.astype(np.float64), kernel, mode="same")
    peak_max = float(smooth.max())
    if peak_max <= 0:
        return np.zeros(n_obj, dtype=bool), float("nan")

    # Lowest prominent true local maximum (>= 35% of global peak) locates the
    # stellar locus reliably even on sparse high-latitude tiles where bright
    # galaxies outnumber stars, without locking onto rising-flank shoulders.
    centres = 0.5 * (edges[:-1] + edges[1:])
    peak_indices, _ = find_peaks(smooth, height=0.35 * peak_max)
    if len(peak_indices):
        mode = float(centres[peak_indices[0]])
    else:
        mode = float(centres[int(np.argmax(smooth))])

    local = local_star_size(
        fr, np.asarray(x, float), np.asarray(y, float), bright, mode
    )
    star_flag = base & (np.abs(fr - local) < half_width)

    if (
        star_flag.any()
        and ra is not None
        and dec is not None
        and bin_ra is not None
        and bin_dec is not None
        and len(bin_ra) > 0
    ):
        cand_idx = np.flatnonzero(star_flag)
        cand_xyz = _unit_xyz(
            np.asarray(ra)[cand_idx], np.asarray(dec)[cand_idx]
        )
        b_xyz = _unit_xyz(bin_ra, bin_dec)
        veto_r = float(_chord(binary_veto_arcsec))
        # Build the tree on the small per-tile candidate set (~400 stars) and
        # prefilter binaries to the tile bounding sphere so survey-wide Gaia
        # catalogues stay fast.
        centre = cand_xyz.mean(axis=0)
        cnorm = np.linalg.norm(centre)
        if cnorm > 0:
            centre /= cnorm
            tile_r = float(
                np.max(np.linalg.norm(cand_xyz - centre, axis=1))
            )
            near = np.linalg.norm(b_xyz - centre, axis=1) <= (
                tile_r + veto_r + 1e-4
            )
            b_xyz = b_xyz[near]
        if len(b_xyz):
            c_tree = cKDTree(cand_xyz)
            hits = c_tree.query_ball_point(b_xyz, veto_r)
            for h in hits:
                if h:
                    star_flag[cand_idx[h]] = False

    return star_flag, mode


def add_native_detection_columns_in_memory(
    hdus,
    tile_id,
    *,
    seg=None,
    seg_path=None,
    weight=None,
    weight_path=None,
    image=None,
    image_path=None,
    saturate=None,
    gaia_path=None,
    w_log=None,
):
    """Add Stage 2 self-contained columns to ``hdus`` in memory.

    Accepts preloaded ``seg``, ``weight``, and ``image`` arrays so callers that
    already hold them avoid redundant FITS reads. Returns ``(new_hdus, summary)``.
    """
    t0 = time.perf_counter()
    objects = next(h for h in hdus if h.name == "LDAC_OBJECTS")
    data = objects.data
    n_obj = len(data)
    numbers = np.asarray(data["NUMBER"], dtype=np.int32)

    object_id = cfis.get_native_object_id(int(tile_id), numbers).astype(
        np.int64
    )
    has_psf_det = "PSF_DET" in objects.columns.names
    psf_det = (
        np.asarray(data["PSF_DET"], dtype=np.int32)
        if has_psf_det
        else np.full(n_obj, PSF_DET_UNFILTERED, dtype=np.int32)
    )

    loaded_seg = seg is None
    if loaded_seg:
        seg = fits.getdata(seg_path)
    loaded_weight = weight is None
    if loaded_weight:
        weight = fits.getdata(weight_path)
    loaded_image = image is None and image_path is not None
    if loaded_image:
        with fits.open(image_path, memmap=False) as ihdul:
            ihdu = ihdul[0] if ihdul[0].data is not None else ihdul[1]
            image = ihdu.data
            if saturate is None and "SATURATE" in ihdu.header:
                try:
                    saturate = float(ihdu.header["SATURATE"])
                except (TypeError, ValueError):
                    saturate = None

    t_blend = time.perf_counter()
    blend_id, n_blend = compute_blend_groups(seg, numbers)
    blend_s = time.perf_counter() - t_blend

    t_mask = time.perf_counter()
    col_names = set(objects.columns.names)
    x_col = "XWIN_IMAGE" if "XWIN_IMAGE" in col_names else "X_IMAGE"
    y_col = "YWIN_IMAGE" if "YWIN_IMAGE" in col_names else "Y_IMAGE"
    mask_native = compute_pixel_masks(
        np.asarray(data[x_col], dtype=np.float64) - 1.0,
        np.asarray(data[y_col], dtype=np.float64) - 1.0,
        data["FLAGS"],
        seg,
        numbers,
        weight,
        image=image,
        saturate=saturate,
    )
    if loaded_seg:
        del seg
    if loaded_weight:
        del weight
    if loaded_image:
        del image

    bin_ra = bin_dec = None
    ra_col = "XWIN_WORLD" if "XWIN_WORLD" in col_names else "X_WORLD"
    dec_col = "YWIN_WORLD" if "YWIN_WORLD" in col_names else "Y_WORLD"
    ra = np.asarray(data[ra_col], dtype=np.float64)
    dec = np.asarray(data[dec_col], dtype=np.float64)

    if gaia_path:
        gaia = load_gaia_catalogue(gaia_path)
        if len(gaia["star_ra"]):
            mask_native |= compute_gaia_star_masks(
                ra, dec, gaia["star_ra"], gaia["star_dec"], gaia["star_g"]
            )
        elif w_log is not None:
            w_log.warning(
                "gaia_star_cat=%s contains 0 magnitude-bearing stars; "
                "MASK_NATIVE star halo/body bits remain 0",
                gaia_path,
            )
        if len(gaia["bin_ra"]):
            bin_ra, bin_dec = gaia["bin_ra"], gaia["bin_dec"]
    mask_s = time.perf_counter() - t_mask

    star_flag, locus_mode = select_tile_stars(
        data["MAG_AUTO"],
        data["FLUX_RADIUS"],
        data["FLAGS"],
        mask_native,
        data[x_col],
        data[y_col],
        ra=ra,
        dec=dec,
        bin_ra=bin_ra,
        bin_dec=bin_dec,
    )

    extra_names = {
        "OBJECT_ID",
        "PSF_DET",
        "BLEND_ID",
        "N_BLEND",
        "MASK_NATIVE",
        "STAR_FLAG",
    }
    cols = [
        fits.Column(
            name=c.name,
            format=c.format,
            unit=c.unit,
            dim=c.dim,
            array=data[c.name],
        )
        for c in objects.columns
        if c.name not in extra_names
    ]
    cols.extend(
        [
            fits.Column(name="OBJECT_ID", format="K", array=object_id),
            fits.Column(name="PSF_DET", format="J", array=psf_det),
            fits.Column(name="BLEND_ID", format="J", array=blend_id),
            fits.Column(name="N_BLEND", format="J", array=n_blend),
            fits.Column(name="MASK_NATIVE", format="J", array=mask_native),
            fits.Column(name="STAR_FLAG", format="L", array=star_flag),
        ]
    )
    new_table = fits.BinTableHDU.from_columns(
        cols, header=objects.header, name="LDAC_OBJECTS"
    )
    new_hdus = [new_table if h is objects else h for h in hdus]

    elapsed_s = time.perf_counter() - t0
    summary = {
        "n_obj": int(n_obj),
        "n_blended": int(np.sum(n_blend > 1)),
        "max_n_blend": int(n_blend.max()) if n_obj else 0,
        "n_mask_halo": int(np.sum((mask_native & MASK_STAR_HALO) != 0)),
        "n_mask_body": int(np.sum((mask_native & MASK_STAR_BODY) != 0)),
        "n_mask_defect": int(np.sum((mask_native & MASK_PIXEL_DEFECT) != 0)),
        "n_mask_no_r": int(np.sum((mask_native & MASK_NO_R_DATA) != 0)),
        "n_stars": int(np.sum(star_flag)),
        "star_locus_fr": float(locus_mode),
        "blend_s": float(blend_s),
        "mask_s": float(mask_s),
        "elapsed_s": float(elapsed_s),
    }
    if w_log is not None:
        w_log.info(
            "Native detection columns: n=%d, blended=%d (max_group=%d), "
            "stars=%d (locus_fr=%.3f), "
            "masks[halo=%d body=%d defect=%d no_r=%d], "
            "time=%.2fs (blend=%.2fs mask=%.2fs)",
            summary["n_obj"],
            summary["n_blended"],
            summary["max_n_blend"],
            summary["n_stars"],
            summary["star_locus_fr"],
            summary["n_mask_halo"],
            summary["n_mask_body"],
            summary["n_mask_defect"],
            summary["n_mask_no_r"],
            summary["elapsed_s"],
            summary["blend_s"],
            summary["mask_s"],
        )
    return new_hdus, summary


def add_native_detection_columns(
    cat_path,
    seg_path,
    tile_id,
    weight_path,
    image_path=None,
    gaia_path=None,
    w_log=None,
):
    """Add Stage 2 self-contained columns to a tile ``sexcat`` FITS-LDAC file.

    Appends (or updates) ``OBJECT_ID``, ``PSF_DET`` (if absent), ``BLEND_ID``,
    ``N_BLEND``, ``MASK_NATIVE``, and ``STAR_FLAG`` on ``LDAC_OBJECTS`` in one
    rewrite. Returns a summary dict with counts and wall time.

    @sc [decision:detection.native_detection_columns]
    """
    with fits.open(cat_path) as hdul:
        hdus = [hdu.copy() for hdu in hdul]
    hdus, summary = add_native_detection_columns_in_memory(
        hdus,
        tile_id,
        seg_path=seg_path,
        weight_path=weight_path,
        image_path=image_path,
        gaia_path=gaia_path,
        w_log=w_log,
    )
    fits.HDUList(hdus).writeto(cat_path, overwrite=True)
    return summary
