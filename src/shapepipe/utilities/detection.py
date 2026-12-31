"""Source detection, flood-fill segmentation, and measurement (re-exported from ``sourcier``)."""

from sourcier import core as _core

globals().update({k: v for k, v in vars(_core).items() if not k.startswith("__")})
