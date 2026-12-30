"""EXPOSURES OF A TILE'S OBJECTS.

Which exposures cover each object of a tile, and on which CCD.
"""

import re

import numpy as np
from astropy.io import fits
from astropy.wcs.wcs import InvalidCoordinateError

from shapepipe.pipeline.sqlite_store import read_sqlitedict


def ccd_candidate_mask(
    w, ra, dec, ccd_size, margin_frac=0.5, *, _trig=None
):
    """CCD Candidate Mask.

    Flag catalogue positions that lie near a CCD's sky footprint.

    @sc [decision:detection.epoch_membership_ccd_bounds,label:invariant] tile-candidate-mask-is-superset
    The mask only prefilters the strict CCD_SIZE test in
    :func:`epochs`; it must keep every position that test could
    accept. Tightening it (margin, radius) silently drops epochs and lowers
    N_EPOCH instead of just skipping divergent WCS inversions.

    The footprint is obtained by forward-projecting (pixel to world) the
    CCD centre and corners, which is always well defined.  The returned
    mask selects positions within the corner radius plus a fractional
    margin; only those need the (iterative, and potentially divergent)
    inverse projection in :func:`epochs`.

    Parameters
    ----------
    w : astropy.wcs.WCS
        Single-CCD WCS
    ra : numpy.ndarray
        Right ascension values in degrees
    dec : numpy.ndarray
        Declination values in degrees
    ccd_size : list
        CCD pixel bounds ``[xmin, xmax, ymin, ymax]``
    margin_frac : float, optional
        Fractional margin added to the footprint radius; default is
        ``0.5``

    Returns
    -------
    numpy.ndarray
        Boolean mask over the input positions

    """
    xmin, xmax = int(ccd_size[0]), int(ccd_size[1])
    ymin, ymax = int(ccd_size[2]), int(ccd_size[3])
    corners_x = [xmin, xmin, xmax, xmax, (xmin + xmax) / 2.0]
    corners_y = [ymin, ymax, ymin, ymax, (ymin + ymax) / 2.0]
    c_ra, c_dec = w.all_pix2world(corners_x, corners_y, 0)

    ra0, dec0 = np.radians(c_ra[-1]), np.radians(c_dec[-1])
    sin_d0, cos_d0 = np.sin(dec0), np.cos(dec0)

    def _sep(ra_a, dec_a):
        return np.arccos(np.clip(
            sin_d0 * np.sin(dec_a)
            + cos_d0 * np.cos(dec_a) * np.cos(ra_a - ra0),
            -1.0,
            1.0,
        ))

    radius = max(
        _sep(np.radians(c_ra[idx]), np.radians(c_dec[idx]))
        for idx in range(4)
    )
    cos_thresh = np.cos(radius * (1.0 + margin_frac))

    if _trig is not None:
        ra_r, sin_dec, cos_dec = _trig
        cos_sep = sin_d0 * sin_dec + cos_d0 * cos_dec * np.cos(ra_r - ra0)
        return cos_sep > cos_thresh

    ra_r, dec_r = np.radians(ra), np.radians(dec)
    return _sep(ra_r, dec_r) < radius * (1.0 + margin_frac)


def active_ccd_bounds(shape_xy, ccd_size):
    """Return ``(xlo, xhi, ylo, yhi)`` in 0-based CCD pixels for a CCD of shape ``(nx, ny)``.

    Untrimmed MegaCam CCDs ``(2112, 4644)`` use ``ccd_size`` (default DATASEC
    ``33, 2080, 1, 4612``). When a trimmed CCD has ``nx <= xhi`` or ``ny <= yhi``
    (e.g. ``(2048, 4612)``), fall back to its full active frame
    ``(0, nx - 1, 0, ny - 1)``.
    """
    xlo, xhi, ylo, yhi = (int(v) for v in ccd_size)
    if shape_xy is not None and len(shape_xy) == 2:
        nx, ny = int(shape_xy[0]), int(shape_xy[1])
        if nx > 0 and ny > 0 and (xhi >= nx or yhi >= ny):
            return 0, nx - 1, 0, ny - 1
    return xlo, xhi, ylo, yhi


def epochs(numbers, ra, dec, header, f_wcs_path, ccd_size, w_log=None):
    """Exposures and CCDs that cover each object of a tile.

    @sc [decision:detection.epoch_membership_ccd_bounds,label:convention] tile-epoch-bounds-strict-per-ccd
    An object is on a CCD when its inverse-projected pixel lies strictly inside
    CCD_SIZE (33, 2080, 1, 4612 committed), and each such CCD adds one to
    N_EPOCH. A WCS inversion that fails drops that one CCD's epoch for the
    objects near it, never the tile. CCD_N is the 0-based index that split_exp
    gives the CCD file and its header entry.

    @sc [decision:preparation.epoch_provenance_from_tile_history,label:invariant] tile-history-cards-count-once
    Repeated HISTORY cards for one exposure yield one EPOCH HDU and count once
    in N_EPOCH, as find_exposures' deduplicated list does.

    Parameters
    ----------
    numbers, ra, dec : numpy.ndarray
        ``NUMBER`` and position [deg] of the objects
    header : astropy.io.fits.Header
        The tile's, whose HISTORY names its exposures
    f_wcs_path : str
        WCS of every CCD of those exposures, from ``merge_headers_runner``
    ccd_size : list
        CCD pixel bounds ``[xmin, xmax, ymin, ymax]``

    Returns
    -------
    n_epoch : numpy.ndarray
        Number of CCDs that cover each object
    hdus : list of astropy.io.fits.BinTableHDU
        ``EPOCH_<i>`` for each exposure: ``NUMBER``, ``EXP_NAME`` and
        ``CCD_N``, -1 where the exposure does not cover the object

    Raises
    ------
    KeyError
        If an exposure is not in the header file
    """
    f_wcs = read_sqlitedict(f_wcs_path)
    names = []
    for card in header.get("HISTORY", []):
        found = re.search(r"([0-9]+)p?\.(.*)", card)
        if found is None:
            raise ValueError(f"No exposure ID in the HISTORY entry '{card}'")
        names.append(found.group(1))
    trig = (np.radians(ra), np.sin(np.radians(dec)), np.cos(np.radians(dec)))
    n_epoch = np.zeros(len(numbers), np.int32)
    hdus = []
    for i, name in enumerate(dict.fromkeys(names)):
        if name not in f_wcs:
            raise KeyError(f"Exposure {name} of the tile is not in {f_wcs_path}")
        ccd = np.full(len(numbers), -1, np.int32)
        for j, entry in enumerate(f_wcs[name]):
            wcs = entry["WCS"]
            bxlo, bxhi, bylo, byhi = active_ccd_bounds(
                getattr(wcs, "pixel_shape", None), ccd_size
            )
            near = np.flatnonzero(
                ccd_candidate_mask(
                    wcs, ra, dec, [bxlo, bxhi, bylo, byhi], _trig=trig
                )
            )
            if len(near) == 0:
                continue
            try:
                x, y = wcs.all_world2pix(ra[near], dec[near], 0, quiet=True)
            except InvalidCoordinateError:
                if w_log is not None:
                    w_log.info(
                        f"WCS inversion diverged for {len(near)} objects near"
                        f" exposure {name} HDU {j}; no epoch recorded for them"
                    )
                continue
            on = near[(x > bxlo) & (x < bxhi) & (y > bylo) & (y < byhi)]
            ccd[on] = j
            n_epoch[on] += 1
        hdus.append(fits.BinTableHDU.from_columns([
            fits.Column("NUMBER", "J", array=numbers),
            fits.Column("EXP_NAME", f"{len(name)}A", array=np.full(len(numbers), name)),
            fits.Column("CCD_N", "J", array=ccd),
        ], name=f"EPOCH_{i}"))
    return n_epoch, hdus
