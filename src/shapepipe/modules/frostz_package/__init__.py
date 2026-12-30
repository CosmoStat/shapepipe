"""FROSTZ PACKAGE.

Photometric redshifts and r-band spectral moments from Tractor photometry.

:Parent module: ``tile_photometry_runner``

:Input: ``tractor_phot-XXX-YYY.parquet``

:Output: ``frostz_sed-XXX-YYY.parquet``

Re-exports the standalone ``frostz`` package when installed, falling back to
the decoupled in-tree copy until the external dependency is pinned.
"""

try:
    from frostz import (
        BACKENDS,
        BANDS,
        BATCH,
        FLUX_MODES,
        JAX_BATCH,
        MAG_PIVOT,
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
except ImportError:
    from .frostz import (
        BACKENDS,
        BANDS,
        BATCH,
        FLUX_MODES,
        JAX_BATCH,
        MAG_PIVOT,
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
    "BATCH",
    "FLUX_MODES",
    "JAX_BATCH",
    "MAG_PIVOT",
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
