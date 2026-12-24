"""PSFEX REGULARIZATION PACKAGE.

The parts of the pixel PSF (:mod:`~shapepipe.modules.jax_psf_package`) that need no JAX:
MegaCam's focal plane (``psfex_reg``), the grid of the correction between the stars
(``star_field``) and the table of the fitted stars (``star_fit``).
"""

__all__ = ["psfex_reg", "star_field", "star_fit"]
