"""Alias for :mod:`tael.gp_kernel`.

@sc [decision:star_selection_psf.psf_brighter_fatter]
"""

import sys

from tael import gp_kernel as _mod

sys.modules[__name__] = _mod
