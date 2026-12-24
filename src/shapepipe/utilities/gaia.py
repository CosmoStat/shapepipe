"""GAIA'S STARS OVER THE WHOLE SURVEY.

The tables of ``workflow/scripts/build_gaia_dr3_unions.py`` and
``build_gaia_dr4_unions.py``: HDF5 files of one row per star, in the order of the
nested HEALPix pixels it lies in, so that a tile reads its own few pixels.
"""

import h5py
import hpgeom
import numpy as np


def stars_near(path, ra, dec, columns):
    """The stars in the pixels of these positions and in all pixels around them,
    0.9 degrees wide.

    Parameters
    ----------
    path : str
        A table
    ra, dec : numpy.ndarray
        Positions, in degrees
    columns : list of str
        The columns wanted

    Returns
    -------
    list of numpy.ndarray
        One array per column, of the table's type

    Raises
    ------
    ValueError
        If the table was not made for this part of the sky
    """
    with h5py.File(path) as table:
        nside = int(table.attrs["healpix_nside"])
        own = np.unique(hpgeom.angle_to_pixel(nside, ra, dec, nest=True))
        pixels = np.union1d(own, hpgeom.neighbors(nside, own, nest=True))
        pixels = pixels[pixels >= 0]
        if not np.isin(pixels, table["footprint_pix6"][:]).any():
            raise ValueError(
                f"{path} does not cover RA {ra.min():.3f} to {ra.max():.3f}, "
                f"Dec {dec.min():.3f} to {dec.max():.3f}"
            )
        first = table["hpx6_offsets"][:]
        return [
            np.concatenate([table[c][first[p]:first[p + 1]] for p in pixels])
            for c in columns
        ]
