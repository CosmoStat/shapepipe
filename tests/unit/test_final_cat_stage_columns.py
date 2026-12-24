"""The column lists of Tractor and frostz name what those stages write."""

import importlib.util
from pathlib import Path

import numpy as np

from shapepipe.modules.frostz_package.frostz import FrostzBundle
from shapepipe.modules.tractor_package.calibration import expected_columns
from shapepipe.modules.tractor_package.constants import BANDS
from tests.module.test_frostz import bundle_path  # noqa: F401 - fixture

REPO = Path(__file__).resolve().parents[2]
CONFIG = REPO / "workflow" / "config" / "cfis"

_spec = importlib.util.spec_from_file_location(
    "_create_final_cat", REPO / "scripts" / "python" / "create_final_cat.py")
create_final_cat = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(create_final_cat)


def _listed(name):
    return create_final_cat.read_param_file(str(CONFIG / name))


def test_tractor_list_is_the_photometry_table():
    assert _listed("final_cat_tractor.param") == [
        c for c in expected_columns() if c != "OBJECT_ID"]


def test_frostz_list_is_the_photoz_table(bundle_path):  # noqa: F811
    n = 2
    fitted = FrostzBundle(bundle_path).fit(
        np.ones((n, 6)), np.full((n, 6), 0.1), np.ones((n, 6), bool),
        np.full(n, 21.0))
    assert set(_listed("final_cat_frostz.param")) == set(fitted)


def test_aperture_list_is_every_image_and_band():
    assert _listed("final_cat_aperture.param") == [
        column for name in ("NOSHEAR", "1P", "1M", "2P", "2M") for column in (
            f"Z_PHOT_{name}",
            *(f"FLUX_AP_{band}_{name}" for band in BANDS),
            *(f"FLUXERR_AP_{band}_{name}" for band in BANDS))]


def test_no_two_lists_name_the_same_column():
    """final_cat_photoz_table.param stands in for frostz's list and has the same
    names of the colours the PSF was evaluated at."""
    names = [c for path in CONFIG.glob("final_cat*.param")
             if path.name != "final_cat_photoz_table.param"
             for c in _listed(path.name)]
    assert len(names) == len(set(names))
    assert _listed("final_cat_photoz_table.param") == ["B_LN", "V_DCR"]
    assert {"B_LN", "V_DCR"} <= set(_listed("final_cat_frostz.param"))


def test_the_columns_sp_validation_reads_are_listed():
    """Their names are an interface (workflow/PRODUCTS.md): renaming one breaks
    sp_validation's redshift bins."""
    assert "OBJECT_ID" in _listed("final_cat_native.param")
    assert "NGMIX_SLOT" in _listed("final_cat_per_image.param")
    assert "Z_PHOT" in _listed("final_cat_frostz.param")
    photometry = _listed("final_cat_tractor.param")
    for band in ("u", "g", "r", "i", "z", "z2"):
        assert {f"FLUX_SW_{band}", f"FLUXERR_SW_{band}",
                f"OK_{band}"} <= set(photometry)
