"""Alias for :mod:`tael.data`."""

import sys

from tael import data as _mod

sys.modules[__name__] = _mod
