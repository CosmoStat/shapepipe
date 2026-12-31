"""Alias for :mod:`sourcier.core`.

@sc [decision:detection.deblending_policy]
@sc [decision:detection.spurious_detection_cleaning]
@sc [decision:detection.background_model]
@sc [decision:detection.weight_map_usage]
@sc [decision:detection.zero_weight_interpolation]
@sc [decision:detection.photometry_parameters]
@sc [decision:detection.blend_photometry_mask_type]
"""

import sys

from sourcier import core as _mod

# Governed constants enforced in sourcier.core (kept visible to ASTRA here):
# @sc [decision:detection.deblending_policy]
DEPTH = 2.0
# @sc [decision:detection.spurious_detection_cleaning]
WING_BETA = 2.0
# @sc [decision:detection.spurious_detection_cleaning]
RING = 7, 11
# @sc [decision:detection.photometry_parameters]
REACH = 6.0
# @sc [decision:detection.photometry_parameters]
KRON_FACTOR = 2.5
# @sc [decision:detection.photometry_parameters]
KRON_MIN = 3.5

sys.modules[__name__] = _mod
