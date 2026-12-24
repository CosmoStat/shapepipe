"""DETECTION PACKAGE.

This package contains the modules ``detection`` (a CCD of an exposure) and
``tile_detection`` (a coadd).

:Parent modules: ``split_exp_runner``; ``get_images_runner``,
    ``uncompress_fits_runner``, ``merge_headers_runner``, ``find_exposures_runner``

:Input: image, weight and flag image; or image, weight, the exposures' WCSs and
    their names

:Output: FITS_LDAC catalogue of the objects (``sexcat``), with maps of the sky for
    a CCD and the map of the footprints (``segmentation``) for a coadd

Description
===========

Finds and measures the objects of an image with
:mod:`shapepipe.utilities.detection`. The catalogue uses SExtractor's column
names, and its measurements follow SExtractor's definitions. ``VIGNET`` is
``-1e30`` on pixels without data or of another object.

A coadd is detected through filters made from its exposures' PSF models
(:mod:`~shapepipe.modules.detection_package.psf_filter`): the coadd filtered with
its PSF decides which objects exist
(:mod:`~shapepipe.modules.detection_package.choice`), and a Gaussian stretched
across the PSF draws their outlines. Its catalogue also holds object IDs, blend
groups and star masks
(:mod:`~shapepipe.modules.detection_package.native_detection`), ``SEG_VIGNET``
(the footprints' numbers on the stamp) and, as extensions ``EPOCH_<i>``, the CCD of
each exposure that covers each object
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
STAMP_SIZE : int
    Side of ``VIGNET``, in pixels

``detection``:

ZP_KEY : str
    Header key of the magnitude zero point
MAPS : list
    Sky maps to write: ``BACKGROUND`` (level), ``BACKGROUND_RMS`` (noise)

``tile_detection``:

PSF_MODEL : str
    ``psfex`` to make the filters from the fitted PSFs; otherwise ``KERNEL_FILE``
    is the only one
PSF_EXP_DIR, PSF_PATTERN : str
    Where the exposures' PSF models are, and how their files are named
STAR_THRESH, CHI2_THRESH : int, float
    A CCD's model is used with at least so many stars, and at most this chi^2
DEFAULT_COLOUR : float
    Colour at which a PSF with a colour term is evaluated
PSF_FILTERED_THRESHOLD : float
    Threshold on the PSF-filtered coadd, in sigma of its noise
GAIA_STAR_CAT : str
    Gaia stars, for the star masks; empty for none
CCD_SIZE : str
    ``xmin,xmax,ymin,ymax`` of a CCD that covers an object, exclusive

"""

__all__ = ["choice", "detection", "epochs", "native_detection", "psf_filter"]
