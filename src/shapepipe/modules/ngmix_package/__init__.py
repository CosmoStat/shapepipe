"""NGMIX PACKAGE.

This package contains the module for ``ngmix``.

:Author: Lucie Baumont, Axel Guinot

:Parent modules:

- ``sextractor_runner``
- ``psfex_interp_runner`` or ``mccd_interp_runner``
- ``vignetmaker_runner``
- ``merge_headers_runner``

:Input: Galaxy image vignets

:Output: Shape catalogue

Description
===========

This module calls the weak-lensing shape measurment and metacalibration
software NGMIX :cite:`sheldon:15`. In particular the GalSim :cite:`rowe:15`
fitting method of NGXMIX is called to obtain galaxy shape measurements.
The metacalibration routines of NGMIX are also called to provide all of the
measurements required to calibrate the shear values.

The merged single-exposure WCS header log (``log_exp_headers.sqlite`` from
``merge_headers_runner``) is passed as the last entry of
``FILE_PATTERN``/``FILE_EXT``, not via a config option.

Module-specific config file entries
===================================

MAG_ZP : float
    Photometric zero point
SAVE_BATCH : int, optional
    Save the output catalogue in batches of this size; default is ``-1``
    (no batch saving)
ID_OBJ_MIN : int
    First tile-catalogue row to process, as a 1-based row position (not a
    ``NUMBER`` value); not used if set to ``-1`` (default). Environment
    variables are expanded, so an orchestrator can set the row range per
    chunk, for example ``ID_OBJ_MIN = $NGMIX_ROW_MIN``.
ID_OBJ_MAX : int
    Last tile-catalogue row to process (1-based, inclusive); not used if
    set to ``-1`` (default). Environment variables are expanded, as for
    ``ID_OBJ_MIN``.
PER_IMAGE_DETECTION : bool, optional
    Detect, deblend, centre and mask on each of the five metacalibrated
    images of the whole tile (``exposures``, ``per_image_detection``), so that
    the catalogue's selection response covers detection and deblending and its
    rows carry no PSF direction from the tile's detection. ``CHUNK`` of
    ``N_CHUNKS``, from 1, then says which patches of the tile's grid to
    process instead of ``ID_OBJ_MIN`` and ``ID_OBJ_MAX``, the inputs are the
    tile catalogue, the WCS log and the exposure numbers, and the options that
    locate the exposures' images and PSF models are those of
    ``workflow/config/cfis/config_tile_Ng.ini``. A row takes the ``NUMBER`` of the nearest
    tile object; ``SLOT`` numbers the rows that share one, each image with its
    own ``DETECTED`` flag. Needs ``NGMIX_BACKEND`` numba or jax and
    ``METACAL_NOISE`` fusion. Default ``False``.
BKG_RMS_VIGNET_PATH : str, optional
    Path to a ``background_rms_vignet*.sqlite`` file produced by
    ``vignetmaker_runner``. The string may contain
    ``{file_number_string}``, which is replaced by the current tile ID.

Random number generation
========================

Each object gets its own random number stream, seeded from its sky position,
CCD and rank among the tile's objects in its 3-arcsec seed box
(``ngmix.position_seed``).

"""

__all__ = ["ngmix"]
