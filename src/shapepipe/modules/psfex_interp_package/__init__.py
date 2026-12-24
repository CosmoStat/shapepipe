r"""PSFEX INTERPOLATION PACKAGE.

This package contains the module for ``psfex_interp``.

:Author: Axel Guinot

:Parent modules:

- ``psfex_runner``
- ``setools_runner``

:Input: PSFEx PSF model

:Output: PSFEx PSF estimates at interpolated positions

Description
===========

This module interpolates the PSFEx PSF model.

In ``VALIDATION`` mode it writes, at each validation star, those not
fitted, the HSM moments (``G1``, ``G2``, ``T``, ``FLAG``, ``M4_1``, ``M4_2``,
``RHO4``) of the star (``HSM_*_STAR``), of the PSF model fitted without
the reserve (``HSM_*_PSF``), of the PSF model galaxies receive evaluated at the same reference
magnitude (``HSM_*_PSF_GAL``) and of that model in the zero-flux limit galaxies
receive it in (``HSM_*_PSF_GAL_ZEROFLUX``). The model galaxies receive is the one ``MULTI-EPOCH`` mode
evaluates: the fit without the held-out stars under ``GALAXIES_HELD_OUT``, and
the simulation's input model under ``SP_TRUE_PSF_DIR``.

Module-specific config file entries
===================================

MODE : str
    Run mode for module, options are ``CLASSIC``, ``MULTI-EPOCH``
    or ``VALIDATION``
POSITION_PARAMS : list
    List of position parameter value names in the SExtractor output catalogue
GET_SHAPES : bool
    Option to compute shapes for the PSF model
STAR_THRESH : int
    Threshold of stars under which the PSF is not interpolated
CHI2_THRESH : int
    Threshold for chi squared (:math:`\chi^2`)
ME_DOT_PSF_EXP_DIR : str
    Root of the per-exposure work directories, for multi-epoch processing;
    the ``psfex_runner`` output directory of every exposure listed in the
    input ``exp_numbers`` file is resolved beneath it
ME_DOT_PSF_PATTERN : str
    Input file name pattern for PSFEx PSF model files, for multi-epoch
    processing

In ``MULTI-EPOCH`` mode the input file list is positional and carries three
entries -- the galaxy catalogue, the world-coordinate-system log
(``*sqlite``) and the ``exp_numbers`` file -- set through ``FILE_PATTERN``
and ``FILE_EXT``, not through module-specific keys.

"""

__all__ = ["psfex_interp"]
