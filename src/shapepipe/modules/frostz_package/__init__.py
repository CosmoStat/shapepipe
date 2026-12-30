"""FROSTZ PACKAGE.

Photometric redshifts and r-band spectral moments from Tractor photometry,
fitted by the ``frostz`` package (https://github.com/calumhrmurray/frostz).

:Parent module: ``tile_photometry_runner``

:Input: ``tractor_phot-XXX-YYY.parquet``

:Output: ``frostz_sed-XXX-YYY.parquet``
"""

from .frostz import (
    BACKENDS,
    BANDS,
    FLUX_MODES,
    MAG_RANGE,
    MIN_BANDS,
    MOMENTS,
    ODDS_HALF_WIDTH,
    SUMMARIES,
    FrostzBundle,
    load_bundle,
    load_frostz_sed,
    object_ids,
    prior_magnitude,
)

__all__ = [
    "BACKENDS",
    "BANDS",
    "FLUX_MODES",
    "MAG_RANGE",
    "MIN_BANDS",
    "MOMENTS",
    "ODDS_HALF_WIDTH",
    "SUMMARIES",
    "FrostzBundle",
    "load_bundle",
    "load_frostz_sed",
    "object_ids",
    "prior_magnitude",
]
