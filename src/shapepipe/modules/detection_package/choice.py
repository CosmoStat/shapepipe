"""Two-filter PSF-matched choice rule (re-exported from ``sourcier``)."""

from sourcier import choice as _choice

globals().update({k: v for k, v in vars(_choice).items() if not k.startswith("__")})
