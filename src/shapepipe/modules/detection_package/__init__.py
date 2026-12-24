"""DETECTION PACKAGE.

This package contains the module for ``detection``.

:Parent module: ``split_exp_runner``

:Input: single-exposure CCD image, weight and flag image

:Output: FITS_LDAC catalogue of the objects (``sexcat``) and maps of the sky

Description
===========

Finds and measures the objects of an image with
:mod:`shapepipe.utilities.detection`. The catalogue uses SExtractor's column
names, and its measurements follow SExtractor's definitions. ``VIGNET`` is
``-1e30`` on pixels without data or of another object.

Module-specific config file entries
===================================

KERNEL_FILE : str
    Detection filter, a SExtractor ``.conv`` file
THRESHOLD : float
    Detection threshold, in sigma of the filtered noise
MIN_AREA : int
    Fewest pixels of an object
SKY_MESH : int
    Side of a sky mesh, in pixels
SKY_FILTER : int
    Side of the median filter of the sky meshes, in meshes
STAMP_SIZE : int
    Side of ``VIGNET``, in pixels
ZP_KEY : str
    Header key of the magnitude zero point
MAPS : list
    Sky maps to write: ``BACKGROUND`` (level), ``BACKGROUND_RMS`` (noise)

"""

__all__ = ["detection"]
