"""PIXEL-LEVEL PSF PACKAGE.

One Fisher-optimal PSF model of the pixels of an exposure's stars across all 40
MegaCam CCDs, without PSFEx or HSM:

- ``data``: load star vignettes, masks, focal-plane coordinates, and observing geometry,
- ``pixel_field``: Stage-1 40-CCD non-affine pixel field and leftover-sky removal,
- ``gp_kernel``: Stage-2 cross-CCD Fisher Gaussian process, brighter-fatter, and Empirical Bayes,
- ``chromatic``, ``colour_term``: MegaCam WFC chromatic optics, Maunakea differential
  refraction, and seeing dilution of achromatic ellipticity (constants in
  ``colour_term.MEGACAM_CALIBRATED``),
- ``optics_prior``: optional shared-optics prior across exposures,
- ``cpu_kernels`` (CPU default) and ``render`` / ``gp_jax`` (GPU): numerical kernels,
- ``pipeline``: end-to-end exposure fit writing PSFEx-compatible ``.psf`` files.
"""

from shapepipe.modules.jax_psf_package.data import (
    ExposureData,
    load_exposure_from_files,
    load_exposure_from_tar,
)

__all__ = [
    "ExposureData",
    "load_exposure_from_files",
    "load_exposure_from_tar",
]
