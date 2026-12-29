"""Static seam checks between HSM column producers and consumers.

Contracts ``psfex-validation-hsm-columns`` / ``psfex-starcat-columns-strict``
(psfex_interp ↔ workflow/scripts/merge_star_cat.py) and
``psfex-me-shapes-columns`` / ``psf-epoch-slot-columns``
(psfex_interp ↔ make_cat).
"""

import ast
import importlib.util
import inspect
import textwrap
from pathlib import Path

import numpy as np

from shapepipe.modules.make_cat_package.make_cat import SaveCatalogue
from shapepipe.modules.psfex_interp_package.psfex_interp import (
    _HSM_ROW,
    _hsm_columns,
)

_MERGE_SCRIPT = (
    Path(__file__).resolve().parents[2]
    / "workflow"
    / "scripts"
    / "merge_star_cat.py"
)


def _load_merge_star_cat():
    spec = importlib.util.spec_from_file_location("_merge_star_cat", _MERGE_SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _hsm_literals(func):
    """Set of ``HSM_*`` string literals in ``func``'s source."""
    tree = ast.parse(textwrap.dedent(inspect.getsource(func)))
    nodes = (n for n in ast.walk(tree) if isinstance(n, ast.Constant))
    return {
        n.value
        for n in nodes
        if isinstance(n.value, str) and n.value.startswith("HSM_")
    }


def _written(obj):
    return set(_hsm_columns(np.zeros((2, len(_HSM_ROW))), obj))


def test_merge_starcat_reads_exactly_what_psfex_validation_writes():
    """psfex-validation-hsm-columns == workflow/scripts/merge_star_cat columns."""
    merge = _load_merge_star_cat()
    written = set().union(
        *map(_written, ("PSF", "PSF_GAL", "PSF_GAL_ZEROFLUX", "STAR"))
    )
    required = {c for c in merge.COLUMNS if c.startswith("HSM_")}
    optional = {c for c in merge.GALAXY_PSF_MISSING if c.startswith("HSM_")}
    assert optional == _written("PSF_GAL") | _written("PSF_GAL_ZEROFLUX")
    read = required | optional
    assert written == read, {
        "written_not_read": sorted(written - read),
        "read_not_written": sorted(read - written),
    }


def test_make_cat_epoch_columns_come_from_psfex_me_shapes():
    """psf-epoch-slot-columns ⊆ psfex-me-shapes-columns."""
    produced = _written("PSF")
    consumed = _hsm_literals(SaveCatalogue._save_psf_data)
    assert consumed <= produced, sorted(consumed - produced)
