"""Alias for :mod:`tael.pipeline`."""

import sys

from tael import pipeline as _mod

sys.modules[__name__] = _mod
