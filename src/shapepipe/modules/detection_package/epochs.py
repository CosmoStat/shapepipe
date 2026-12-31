"""EXPOSURES OF A TILE'S OBJECTS.

Which exposures cover each object of a tile, and on which CCD.
"""

import re

import numpy as np
from astropy.io import fits
from astropy.wcs.wcs import InvalidCoordinateError

from sourcier.geometry import active_ccd_bounds, ccd_candidate_mask

from shapepipe.pipeline.sqlite_store import read_sqlitedict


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
