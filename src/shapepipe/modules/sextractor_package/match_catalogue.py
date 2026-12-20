"""MATCH CATALOGUE.

Join a SExtractor tile catalogue to an external catalogue of the same image,
so the tile's rows carry the external catalogue's object numbers.

The UNIONS tile catalogue (Stephen Gwyn's MegaPipe SExtractor run on the DR6
tile) defines the object list and the ``NUMBER`` that the photometry and
photo-z catalogues share. ShapePipe runs its own SExtractor on the same image
with the same detection configuration, which reproduces that catalogue for
all but a few objects in a thousand, and takes membership and ``NUMBER`` from
it here: every
measurement (windowed positions, ``VIGNET`` and its neighbour marking, the
SExtractor columns) stays SExtractor's own.

:Author: Cail Daley

"""

import logging

import numpy as np
from astropy.io import ascii as asc
from astropy.io import fits
from scipy.spatial import cKDTree

# The SEG_VIGNET label of a footprint whose SExtractor row has no partner in
# the external catalogue, and so leaves the catalogue. Negative, so it never
# collides with a NUMBER (match_catalogue requires positive ones); UberSeg only
# asks "self or not self".
UNMATCHED_LABEL = -1

# The largest NUMBER the int32 NUMBER and SEG_VIGNET columns hold.
MAX_NUMBER = np.iinfo(np.int32).max

# Carried through tile_detect into the published tile_make_cat.json manifest.
MATCH_HEADER = dict(
    n_sextractor="MCHNSEX", n_external="MCHNEXT", n_paired="MCHNPAIR",
    n_dropped="MCHNDROP", n_external_only="MCHNONLY",
    external_paired_fraction="MCHFRAC", external_warning_budget="MCHBUDG",
)


def read_match_record(cat_path):
    """Read join diagnostics, or None for a catalogue with no external join."""
    header = fits.getheader(cat_path, "LDAC_OBJECTS")
    if MATCH_HEADER["n_sextractor"] not in header:
        return None
    return {name: header[key] for name, key in MATCH_HEADER.items()}


def mutual_nearest(x_a, y_a, x_b, y_b, radius):
    """One-to-one pairs of mutual nearest neighbours closer than ``radius``.

    Parameters
    ----------
    x_a, y_a : array_like
        Positions of the first set
    x_b, y_b : array_like
        Positions of the second set, in the same units
    radius : float
        Largest separation of a pair

    Returns
    -------
    numpy.ndarray
        Indices into the first set of the paired rows, ascending
    numpy.ndarray
        Index into the second set of each one's partner
    numpy.ndarray
        Separation of each pair

    """
    a = np.column_stack([x_a, y_a]).astype(np.float64)
    b = np.column_stack([x_b, y_b]).astype(np.float64)
    if len(a) == 0 or len(b) == 0:
        empty = np.zeros(0, np.int64)
        return empty, empty, np.zeros(0)
    dist, nearest_b = cKDTree(b).query(a)
    _, nearest_a = cKDTree(a).query(b)
    idx_a = np.arange(len(a))
    paired = (dist < radius) & (nearest_a[nearest_b] == idx_a)
    return idx_a[paired], nearest_b[paired], dist[paired]


def relabel(seg_vignets, old_number, new_number, *, preserve_unmatched=False):
    """Map segmentation labels from one numbering to another.

    Parameters
    ----------
    seg_vignets : numpy.ndarray
        Segmentation stamps labelled with the old numbering, 0 on sky
    old_number : array_like of int
        Every old label in use (the catalogue's ``NUMBER`` before the join)
    new_number : array_like of int
        New label of each ``old_number``; ``UNMATCHED_LABEL`` for one that
        leaves the catalogue
    preserve_unmatched : bool, optional
        If ``True``, pre-existing ``UNMATCHED_LABEL`` pixels (e.g. from an
        earlier decoupled-detection pass) stay ``UNMATCHED_LABEL`` while other
        negative labels still raise ``ValueError``.

    Returns
    -------
    numpy.ndarray
        The stamps in the new numbering, int32; labels outside
        ``old_number`` become ``UNMATCHED_LABEL``

    """
    old_number = np.asarray(old_number, np.int64)
    table = np.full(int(max(old_number.max(initial=0),
                            seg_vignets.max(initial=0))) + 1,
                    UNMATCHED_LABEL, np.int32)
    table[0] = 0
    table[old_number] = new_number
    if preserve_unmatched:
        unmatched = seg_vignets == UNMATCHED_LABEL
        if np.any((seg_vignets < 0) & ~unmatched):
            raise ValueError("Segmentation stamps hold negative labels.")
        out = table[np.where(unmatched, 0, seg_vignets)]
        out[unmatched] = UNMATCHED_LABEL
        return out
    if seg_vignets.min(initial=0) < 0:
        raise ValueError("Segmentation stamps hold negative labels.")
    return table[seg_vignets]


def match_catalogue(cat_path, ext_cat_path, radius=1.0, min_fraction=0.98,
                    tolerated_unpaired=20, preserve_unmatched=False,
                    w_log=None):
    """Take membership and ``NUMBER`` from an external catalogue.

    Each SExtractor row is paired with its mutual nearest neighbour in the
    external catalogue (``X_IMAGE``, ``Y_IMAGE``, same image grid) within
    ``radius`` pixels. Paired rows take the external ``NUMBER``; unpaired
    rows leave the catalogue. A ``SEG_VIGNET`` column, when present, is
    relabelled through the whole map from old to new numbers, with the
    footprints of rows that left marked ``UNMATCHED_LABEL``: as the external
    numbers are unique integers in ``[1, MAX_NUMBER]``, each row's own
    footprint carries its new ``NUMBER`` and no other footprint can,
    whatever the two numberings share.
    The catalogue is rewritten in place; every other HDU and column is kept.

    Both catalogues come from the same pixels, so pairs agree to ~1e-4
    pixel, and on eight DR6 tiles at least 99.2% of each side pairs; the
    shortfall is deblending that differs near very large objects (a cD
    galaxy, a bright star's halo). On different pixels (a DR5 image against
    the DR6 catalogue) only ~95% pair. The guard is there to catch that: the
    SExtractor-side guard stops when unpaired detections exceed both
    ``(1 - min_fraction)`` of that side and ``tolerated_unpaired``.
    External-only losses never reject a tile: warn above max(20, 0.02 N +
    50) (without the 50 when no pairs exist).
    Record every tile's counts, external paired fraction and warning budget
    in LDAC_OBJECTS headers for publication in the make-cat manifest, so
    analysts can cut downstream. Sparse edge losses need not scale with N.

    Parameters
    ----------
    cat_path : str
        Path to the SExtractor FITS-LDAC catalogue, rewritten in place
    ext_cat_path : str
        Path to the external ASCII catalogue in SExtractor format, with
        ``NUMBER``, ``X_IMAGE`` and ``Y_IMAGE``
    radius : float, optional
        Largest separation of a pair, in pixels; default 1
    min_fraction : float, optional
        Minimum SExtractor paired fraction; default 0.98.
    tolerated_unpaired : int, optional
        Number of unpaired SExtractor rows accepted whatever the
        fraction; default 20
    w_log : logging.Logger, optional
        Pipeline logger
    Returns
    -------
    dict
        ``n_sextractor``, ``n_external``, ``n_paired``, ``n_dropped``
        (SExtractor rows without a partner) and ``n_external_only``
        (external objects without a SExtractor row), plus
        ``external_paired_fraction`` (zero for an empty external catalogue)
        and ``external_warning_budget``

    Raises
    ------
    ValueError
        If the external ``NUMBER`` repeats or is not an integer in
        ``[1, MAX_NUMBER]``, or if unpaired rows exceed the absolute tolerance
        and the SExtractor fractional loss budget

    @sc [decision:detection.tile_detection]
    """
    ext = asc.read(ext_cat_path, format="sextractor",
                   include_names=["NUMBER", "X_IMAGE", "Y_IMAGE"])
    ext_number = np.asarray(ext["NUMBER"])
    if (not np.issubdtype(ext_number.dtype, np.integer)
            or (ext_number <= 0).any() or (ext_number > MAX_NUMBER).any()
            or len(np.unique(ext_number)) < len(ext)):
        raise ValueError(
            f"{ext_cat_path} has a NUMBER that is not an integer in"
            + f" [1, {MAX_NUMBER}] or that repeats; the join needs unique"
            + " numbers that fit the int32 NUMBER and SEG_VIGNET columns, so"
            + " that no relabelled footprint takes another object's number."
        )
    with fits.open(cat_path) as hdul:
        hdus = [hdu.copy() for hdu in hdul]
    objects = next(h for h in hdus if h.name == "LDAC_OBJECTS")
    data = objects.data

    i_sex, i_ext, dist = mutual_nearest(
        data["X_IMAGE"], data["Y_IMAGE"], ext["X_IMAGE"], ext["Y_IMAGE"],
        radius,
    )
    counts = dict(
        n_sextractor=len(data), n_external=len(ext), n_paired=len(i_sex),
        n_dropped=len(data) - len(i_sex),
        n_external_only=len(ext) - len(i_sex),
    )
    summary = ", ".join(f"{k}={v}" for k, v in counts.items())
    def too_many_unpaired(n_total):
        unpaired = n_total - len(i_sex)
        return (unpaired > tolerated_unpaired
                and unpaired > (1 - min_fraction) * n_total)

    fraction = len(i_sex) / max(len(data), 1)
    if too_many_unpaired(len(data)):
        raise ValueError(
            f"Only {fraction:.4f} of the SExtractor rows of {cat_path} pair"
            + f" with {ext_cat_path} within {radius} px (minimum"
            + f" {min_fraction} beyond {tolerated_unpaired} unpaired;"
            + f" {summary}). The catalogue must come from the"
            + " same pixels as the image: check that the tile image is the"
            + " release of the catalogue (DR6)."
        )
    fraction_ext = len(i_sex) / max(len(ext), 1)
    budget = max(20, 0.02 * len(ext) + (50 if len(i_sex) else 0))
    counts.update(external_paired_fraction=fraction_ext,
                  external_warning_budget=budget)
    if counts["n_external_only"] > budget:
        (w_log or logging.getLogger(__name__)).warning(
            f"Only {fraction_ext:.4f} of the objects of {ext_cat_path} pair"
            + f" with a row of {cat_path} within {radius} px (external-only"
            + f" warning budget {budget}; {summary}). Recording for a"
            + " downstream catalogue cut; the tile is not rejected."
        )

    old_number = np.asarray(data["NUMBER"])
    new_number = np.full(len(data), UNMATCHED_LABEL, np.int64)
    new_number[i_sex] = ext_number[i_ext]

    columns = []
    for col in objects.columns:
        array = data[col.name][i_sex]
        if col.name == "NUMBER":
            array = new_number[i_sex].astype(array.dtype)
        elif col.name == "SEG_VIGNET":
            array = relabel(np.asarray(data[col.name]), old_number,
                            new_number,
                            preserve_unmatched=preserve_unmatched)[i_sex]
        columns.append(fits.Column(
            name=col.name, format=col.format, unit=col.unit, dim=col.dim,
            array=array,
        ))
    new = fits.BinTableHDU.from_columns(
        columns, header=objects.header, name="LDAC_OBJECTS",
    )
    for name, key in MATCH_HEADER.items():
        new.header[key] = counts[name]
    fits.HDUList(
        [new if h is objects else h for h in hdus]
    ).writeto(cat_path, overwrite=True)

    if w_log:
        sep = np.quantile(dist, [0.5, 0.99]) if len(dist) else [np.nan] * 2
        w_log.info(
            f"Matched {cat_path} to {ext_cat_path} within {radius} px:"
            + f" {summary}; pair separation p50 {sep[0]:.2e} px,"
            + f" p99 {sep[1]:.2e} px"
        )
    return counts
