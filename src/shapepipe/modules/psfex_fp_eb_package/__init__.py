"""Focal-plane Empirical-Bayes regularization of per-CCD PSFEx models."""

from shapepipe.modules.psfex_fp_eb_package.psfex_fp_eb import (
    regularize_exposure_psfex,
)

__all__ = ["regularize_exposure_psfex"]
