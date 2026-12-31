"""Alias for :mod:`tael.pixel_field`.

@sc [decision:star_selection_psf.star_selection_box]
@sc [decision:star_selection_psf.psf_star_background]
"""

import sys

from tael import pixel_field as _mod

# Governed constants enforced in tael.pixel_field (kept visible to ASTRA here):
# @sc [decision:star_selection_psf.star_selection_box]
UNSURE_SIZE_VAR = 100.0
# @sc [decision:star_selection_psf.star_selection_box]
MIN_GOLDEN_PER_CCD = 5
# @sc [decision:star_selection_psf.psf_star_background]
SKY_MIN_RADIUS = 18.0

sys.modules[__name__] = _mod
