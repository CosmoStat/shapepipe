"""exp_psf completeness: a CCD lost to setools' star split warns, an exposure
without a PSF fit fails (astra: per_unit_completeness)."""

from __future__ import annotations

import importlib.util
import json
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
    counts = {"detection_runner": (120, ""), "mask_query_runner": (40, ""),
              "setools_runner": (2 * n_ccd, "rand_split"),
              "psfex_runner": (2 * n_ccd, ""), "psfex_reg_runner": (reg, ""),
              "psfex_interp_runner": (n_ccd, "")}
    for runner, (n, sub) in counts.items():
        out = tmp_path / runner / "output" / sub
        out.mkdir(parents=True, exist_ok=True)
        for i in range(n):
            (out / f"f{i}").touch()
    return tmp_path


def test_ccd_without_psf_stars_warns(tmp_path, monkeypatch):
    monkeypatch.setenv("SP_PSF", "fitted")
    ok, details = _completeness().check_counts("exp_psf", _exposure(tmp_path, 38))
    assert ok
    short = {r for r, n, expect, warn in details if n < expect}
    assert short == {"setools_runner", "psfex_interp_runner"}


def test_exposure_without_regularised_psf_fails(tmp_path, monkeypatch):
    monkeypatch.setenv("SP_PSF", "fitted")
    ok, _ = _completeness().check_counts("exp_psf", _exposure(tmp_path, 0, reg=0))
    assert not ok


@pytest.mark.parametrize("repair, warns", [
    ({"status": "refined"}, False),
    ({"status": "skipped", "reason": "no_gaia_h5"}, False),
    ({"status": "skipped", "reason": "too_few_matches"}, True),
])
def test_an_exposure_that_keeps_its_delivered_positions_warns(
        tmp_path, monkeypatch, repair, warns):
    monkeypatch.setenv("SP_PSF", "fitted")
    stage = _exposure(tmp_path / "output/run_sp_exp_SxSePsf", 40, reg=0)
    (stage / "psfex_reg_runner/output/psfex_reg_summary.json").write_text(
        json.dumps({"wcs_refine": repair}))
    manifest, ok = _completeness().build_manifest("exp_psf", tmp_path, "2236653")
    assert ok
    assert [f["runner"] for f in manifest["failures"]] == ["wcs_refine"] * warns
    assert manifest["status"] == ("warn" if warns else "complete")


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
        cat["NGMIX_MCAL_FLAGS"] = np.zeros(4, dtype=np.int64)
    monkeypatch.delenv("SP_CHROMATIC_PSF", raising=False)
    manifest, ok = mod.build_manifest("tile_make_cat", tmp_path, "254.289")
    assert ok and "psf_colour" not in manifest
    monkeypatch.setenv("SP_CHROMATIC_PSF", "True")
    manifest, ok = mod.build_manifest("tile_make_cat", tmp_path, "254.289")
    assert ok
    assert manifest["psf_colour"] == {
        "rows": 4, "without_own_colour": 1, "fraction_without_own_colour": 0.25}


@pytest.mark.parametrize("flags, passes", [([4096, 4096], False), ([0, 4096], True), ([], True)])
def test_a_tile_with_objects_and_no_shape_fails(tmp_path, monkeypatch, flags, passes):
    """One good shape is enough, and a tile without objects has none to miss."""
    mod = _completeness()
    monkeypatch.setattr(mod, "gather_manifests", lambda *_: {})
    monkeypatch.setenv("NGMIX_N_CHUNKS", "1")
    monkeypatch.delenv("SP_CHROMATIC_PSF", raising=False)
    out = tmp_path / "output/run_sp_tile_Mc/make_cat_runner/output"
    out.mkdir(parents=True)
    with h5py.File(out / "final_cat-254-289.hdf5", "w") as cat:
        cat["NGMIX_MCAL_FLAGS"] = np.array(flags, dtype=np.int64)
    manifest, ok = mod.build_manifest("tile_make_cat", tmp_path, "254.289")
    assert ok == passes
    assert manifest["status"] == ("complete" if passes else "failed")
