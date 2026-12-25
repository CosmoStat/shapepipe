"""JAX PIXEL-LEVEL PSF PACKAGE.

One differentiable, Fisher-optimal PSF model of the pixels of an exposure's stars across
all 40 MegaCam CCDs:

- the non-affine 40-CCD pixel PSF (``rung2_nonaffine``), without PSFEx or HSM,
- the MegaCam WFC's chromatic optics, Maunakea's differential refraction, and
  chromatic seeing dilution of achromatic PSF ellipticity, with the colours of
  stars and galaxies (``chromatic``, ``colour_term``; calibrated constants in
  ``colour_term.MEGACAM_CALIBRATED``),
- exposures to PSFEx-compatible ``.psf`` files (``pipeline``).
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
