"""APERTURE PHOTOMETRY PACKAGE.

Fluxes in every band and a photometric redshift for each row of a finished
shape catalogue, on each of its five metacalibrated images.

:Parent module: ``make_cat_runner``

:Input: the catalogue's columns and the bands that Tractor prepared

:Output: the columns ``FLUX_AP_<band>_<TYPE>``, ``FLUXERR_AP_<band>_<TYPE>``
    and ``Z_PHOT_<TYPE>``

One Gaussian aperture, the same for every galaxy and band, is laid on the
coadds where each image's own detection found the galaxy, sheared the opposite
way to that image. This gives the flux a circular aperture has on the sheared
sky, so that colors, redshifts and bins respond to shear as the sky does,
while the coadds stay as they are. r, and Subaru g and z where the shape was
fitted with them, have the same aperture on the metacalibrated epochs of the shape fit
(``ngmix_package.aperture``).
"""

from .aperture_photometry import measure

__all__ = ["measure"]
