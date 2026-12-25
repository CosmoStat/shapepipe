"""NGMIX PACKAGE.

Per-image metadetection and multi-epoch Gaussian shape measurement.

:Author: Lucie Baumont, Axel Guinot

:Parent modules:

- ``tile_photometry_runner``
- ``merge_headers_runner``
- ``find_exposures_runner``

:Input: Tile catalogue, exposure WCS headers, exposure list, and exposure planes

:Output: Five-HDU metacalibration shape catalogue

Module-specific config file entries
===================================

MAG_ZP : float
    Photometric zero point.
CHUNK, N_CHUNKS : int
    1-based chunk index and total chunks partitioning the tile's patch grid.
WEIGHT_SOURCE : {"exposure_weight", "bkg_rms"}, optional
    Per-pixel inverse-variance weight source.
NGMIX_BACKEND : {"numba", "jax", "auto", "cpu", "gpu"}, optional
    Engine running metacalibration (FusionFilter, fitgauss target) and the
    multi-epoch Gaussian fits.
HSC_Z_DIR : str, optional
    Directory of WISHES HSC z coadds for joint r + z fits.
BKG_SUB : bool, optional
    Subtract per-exposure background maps (default ``True``).

"""

__all__ = ["ngmix"]
