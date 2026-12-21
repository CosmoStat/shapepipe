"""MORPHOLOGY PACKAGE.

PSF-deconvolved galaxy morphology on the r-band tile coadd, measured with the
tile's own PSF: point source, round exponential, exponential, de Vaucouleurs,
free Sersic and bulge+disc (``FRACDEV``) fits with model selection, and
non-parametric growth-curve radii, concentrations and spread model.

The measurement is opt-in and strictly downstream of detection: it reads the
detection catalogue and the tile image and writes its own file, which no
shape-measurement module reads. ``make_cat`` can join its columns to the
finished catalogue.

:Parent module: ``sextractor_runner``

:Input: tile detection catalogue, r-band tile image and weight

:Output: ``morphology-XXX-YYY.hdf5``, one row per detection

"""

__all__ = ["constants", "fit", "morphology"]
