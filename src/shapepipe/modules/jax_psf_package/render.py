"""Alias for :mod:`tael.render`."""

import sys

from tael import render as _mod

sys.modules[__name__] = _mod
