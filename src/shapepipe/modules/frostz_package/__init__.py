"""FROSTZ PACKAGE.

Photometric redshifts and r-band spectral moments from Tractor photometry.

:Parent module: ``tractor_runner``

:Input: ``tractor_phot-XXX-YYY.parquet``

:Output: ``frostz_sed-XXX-YYY.parquet``

``frostz`` fits 1,000 galaxy templates on a redshift grid to the six-band
fluxes. ``bundle`` builds, once, the file of trained weights it runs on.
"""

from .frostz import BANDS, FrostzBundle, FrostzPhotoz

__all__ = ["BANDS", "FrostzBundle", "FrostzPhotoz"]
