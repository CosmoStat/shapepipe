"""Alias for :mod:`tael.gp_kernel`."""

import sys

from tael import gp_kernel as _mod

sys.modules[__name__] = _mod
