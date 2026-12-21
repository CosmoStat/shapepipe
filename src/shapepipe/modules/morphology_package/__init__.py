"""MORPHOLOGY PACKAGE.

PSF-deconvolved galaxy morphology on the r-band tile coadd, measured with the
tile's own PSF: point source, round exponential, exponential, de Vaucouleurs,
free Sersic and bulge+disc (``FRACDEV``) fits with model selection, and
non-parametric growth-curve radii, concentrations and spread model.

The measurement is opt-in and strictly downstream of detection: it reads the
detection catalogue and the tile image, writes its own Parquet file, and no
shape-measurement module reads that file.

:Parent module: ``sextractor_runner``

:Input: tile detection catalogue, r-band tile image and weight

:Output: ``morphology-XXX-YYY.parquet``, one row per detection

"""

__all__ = ["constants", "fit", "morphology"]
