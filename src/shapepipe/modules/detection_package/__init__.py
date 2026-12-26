"""DETECTION PACKAGE.

This package contains the modules ``detection`` (a CCD of an exposure) and
``tile_detection`` (a coadd).

:Parent modules: ``split_exp_runner``; ``get_images_runner``,
    ``uncompress_fits_runner``, ``merge_headers_runner``, ``find_exposures_runner``

:Input: image, weight and flag image; or image, weight, the exposures' WCSs and
    their names

:Output: FITS_LDAC catalogue of the objects (``sexcat``), with maps of the sky for
    a CCD

Description
===========

Finds and measures the objects of an image with
:mod:`shapepipe.utilities.detection`. The catalogue uses SExtractor's column
names, and its measurements follow SExtractor's definitions. A CCD's
catalogue holds a stamp of each object, ``VIGNET``, ``-1e30`` on pixels without data or
of another object.

A coadd is detected through two filters: the coadd cross-correlated with its
local PSF (:mod:`~shapepipe.modules.detection_package.psf_filter`) decides which
objects exist (:mod:`~shapepipe.modules.detection_package.choice`), and the
round Gaussian ``KERNEL_FILE`` draws their outlines and splits blends. Its
catalogue also holds object IDs, blend
groups and star masks
(:mod:`~shapepipe.modules.detection_package.native_detection`) and, as extensions
``EPOCH_<i>``, the CCD of each exposure that covers each object
(:mod:`~shapepipe.modules.detection_package.epochs`).

Module-specific config file entries
===================================

Both modules:

KERNEL_FILE : str
    Detection filter, a SExtractor ``.conv`` file
THRESHOLD : float
    Detection threshold: on a CCD in sigma of the filtered noise, on a coadd in
    sigma of a pixel
MIN_AREA : int
    Fewest pixels of an object
SKY_MESH : int
    Side of a sky mesh, in pixels
SKY_FILTER : int
    Side of the median filter of the sky meshes, in meshes

``detection``:

STAMP_SIZE : int
    Side of ``VIGNET``, in pixels
ZP_KEY : str
    Header key of the magnitude zero point
MAPS : list
    Sky maps to write: ``BACKGROUND`` (shape-fit sky level), ``BACKGROUND_RMS`` (noise)
GAIA_STAR_CAT : str
    Gaia stars for bright-star radial sky subtraction; empty for none

``tile_detection``:

PSF_MODEL : str
    ``fitted`` to make the filters from the fitted PSFs; otherwise ``KERNEL_FILE``
    is the only one
PSF_EXP_DIR, PSF_PATTERN : str
    Where the exposures' PSF models are, and how their files are named
STAR_THRESH, CHI2_THRESH : int, float
    A CCD's model is used with at least so many stars, and at most this chi^2
PSF_FILTERED_THRESHOLD : float
    Threshold on the PSF-filtered coadd, in sigma of its noise
GAIA_STAR_CAT : str
    Gaia stars, for the star masks; empty for none
CCD_SIZE : str
    ``xmin,xmax,ymin,ymax`` of a CCD that covers an object, exclusive

"""

__all__ = ["choice", "detection", "epochs", "native_detection", "psf_filter"]
