"""Alias for :mod:`sourcier.core`."""

import sys

from sourcier import core as _mod

sys.modules[__name__] = _mod
