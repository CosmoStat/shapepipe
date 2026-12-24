"""exp_psf completeness: a CCD lost to setools' star split warns, an exposure
with no PSFEx-regularised product fails (astra: per_unit_completeness)."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[2] / "workflow" / "scripts"


def _completeness():
    sys.path.insert(0, str(SCRIPTS))
    try:
        spec = importlib.util.spec_from_file_location("_test_completeness_psf", SCRIPTS / "completeness.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
    finally:
        sys.path.remove(str(SCRIPTS))
    return mod


def _exposure(tmp_path, n_ccd, reg=1):
    """An exp_psf run dir whose per-CCD runners produced n_ccd CCDs."""
    counts = {"sextractor_runner": (120, ""), "mask_query_runner": (40, ""),
              "setools_runner": (2 * n_ccd, "rand_split"), "star_colour_runner": (2 * n_ccd, ""),
              "psfex_runner": (2 * n_ccd, ""), "psfex_reg_runner": (reg, ""),
              "psfex_interp_runner": (n_ccd, "")}
    for runner, (n, sub) in counts.items():
        out = tmp_path / runner / "output" / sub
        out.mkdir(parents=True, exist_ok=True)
        for i in range(n):
            (out / f"f{i}").touch()
    return tmp_path


def test_ccd_without_psf_stars_warns(tmp_path, monkeypatch):
    monkeypatch.setenv("SP_PSF", "psfex")
    ok, details = _completeness().check_counts("exp_psf", _exposure(tmp_path, 38))
    assert ok
    short = {r for r, n, expect, warn in details if n < expect}
    assert short == {"setools_runner", "star_colour_runner", "psfex_runner", "psfex_interp_runner"}


@pytest.mark.parametrize("prior, short", [
    ("stack5", set()), ("rung2_nonaffine", set()), ("fp_global", {"psfex_runner"})])
def test_a_psf_fitted_without_psfex_leaves_one_file_per_ccd(
        tmp_path, monkeypatch, prior, short):
    monkeypatch.setenv("SP_PSF", "psfex")
    monkeypatch.setenv("SP_PSFEX_REG_PRIOR", prior)
    exp = _exposure(tmp_path, 40)
    for i in range(40, 80):
        (exp / "psfex_runner" / "output" / f"f{i}").unlink()
    ok, details = _completeness().check_counts("exp_psf", exp)
    assert ok
    assert {r for r, n, expect, warn in details if n < expect} == short


def test_exposure_without_regularised_psf_fails(tmp_path, monkeypatch):
    monkeypatch.setenv("SP_PSF", "psfex")
    ok, _ = _completeness().check_counts("exp_psf", _exposure(tmp_path, 0, reg=0))
    assert not ok


def test_make_cat_records_the_share_without_own_colour(tmp_path, monkeypatch):
    """The manifest published beside the catalogue counts the rows whose PSF is
    at the reference colour."""
    mod = _completeness()
    monkeypatch.setattr(mod, "gather_manifests", lambda *_: {})
    monkeypatch.setenv("NGMIX_N_CHUNKS", "1")
    out = tmp_path / "output/run_sp_tile_Mc/make_cat_runner/output"
    out.mkdir(parents=True)
    with h5py.File(out / "final_cat-254-289.hdf5", "w") as cat:
        cat["PSF_COLOUR_OWN"] = np.array([1, 0, 1, 1], dtype=np.int8)
    monkeypatch.delenv("SP_CHROMATIC_PSF", raising=False)
    manifest, ok = mod.build_manifest("tile_make_cat", tmp_path, "254.289")
    assert ok and "psf_colour" not in manifest
    monkeypatch.setenv("SP_CHROMATIC_PSF", "True")
    manifest, ok = mod.build_manifest("tile_make_cat", tmp_path, "254.289")
    assert ok
    assert manifest["psf_colour"] == {
        "rows": 4, "without_own_colour": 1, "fraction_without_own_colour": 0.25}
