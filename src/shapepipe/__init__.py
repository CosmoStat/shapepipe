"""SHAPEPIPE PACKAGE.

ShapePipe is a galaxy shape measurement pipeline.

:Author: Samuel Farrens <samuel.farrens@cea.fr>

"""

__all__ = ["modules", "pipeline", "utilities"]

from importlib.metadata import PackageNotFoundError, metadata, version
from . import *

try:
    __version__ = version("shapepipe")
    __about__ = metadata("shapepipe").get("Summary")
except PackageNotFoundError:
    __version__ = "0.0.0+checkout"
    __about__ = ""
