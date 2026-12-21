"""TRACTOR PHOTOMETRY PACKAGE.

GPU/CPU batched multi-band forward-model (Tractor) photometry and pixel-PSF
GAaP baseline on the shared 10,000 x 10,000 UNIONS TAN tile grid
(``u, g, r, i, z, z2``).

:Parent modules:

- ``sextractor_runner`` (``det_cat`` tile catalogue)

:Input: Tile detection catalogue and multi-band coadd FITS images/weights

:Output: ``tractor_phot-XXX-YYY.parquet``

"""

from .constants import BAND_ZP, BANDS, EXT_COEFF, OBJECT_ID_OFFSET, PIX_SCALE
from .tractor import TractorPhotometry, fit_tile_arrays

__all__ = [
    "BANDS",
    "BAND_ZP",
    "EXT_COEFF",
    "OBJECT_ID_OFFSET",
    "PIX_SCALE",
    "TractorPhotometry",
    "fit_tile_arrays",
]
