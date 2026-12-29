"""Workflow wiring tests for exposure_masking (weightmask default and survey).

Verifies that:
- Setting `exposure_masking: survey` expands every exposure and tile config
  identically to `split_exp_runner`.
- `exposure_masking: weightmask` (data default) switches
  `DETECTION_RUNNER.INPUT_DIR`, `NGMIX_RUNNER.ME_IMAGE_EXP_RUNNERS`, and
  `exp_maps.py --flag-dir` without breaking any committed config or
  completeness invariant.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from shapepipe.pipeline.config import CustomParser

REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIG_DIR = REPO_ROOT / "workflow" / "config" / "cfis"
SCRIPTS = REPO_ROOT / "workflow" / "scripts"


def _load_script(name: str):
    path = SCRIPTS / f"{name}.py"
    sys.path.insert(0, str(SCRIPTS))
    try:
        spec = importlib.util.spec_from_file_location(f"_test_{name}", path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
    finally:
        sys.path.remove(str(SCRIPTS))
    return mod


def test_exp_psf_config_switches_weight_and_flag_dir(monkeypatch):
    """SP_EXP_MASK_SUBDIR comes first so weight/flag override split_exp."""
    monkeypatch.setenv("SP_RUN", "/tmp/run")
    monkeypatch.delenv("SP_EXP_MASK_SUBDIR", raising=False)

    parser = CustomParser()
    parser.read(CONFIG_DIR / "config_exp_jax_psf.ini")
    default_dirs = parser.getlist("DETECTION_RUNNER", "INPUT_DIR")
    assert default_dirs == [
        "/tmp/run/output/run_sp_exp_Sp/split_exp_runner/output",
        "/tmp/run/output/run_sp_exp_Sp/split_exp_runner/output",
    ]

    monkeypatch.setenv("SP_EXP_MASK_SUBDIR", "run_sp_exp_Wm/weightmask_runner")
    wm_dirs = parser.getlist("DETECTION_RUNNER", "INPUT_DIR")
    assert wm_dirs == [
        "/tmp/run/output/run_sp_exp_Wm/weightmask_runner/output",
        "/tmp/run/output/run_sp_exp_Sp/split_exp_runner/output",
    ]


def test_file_handler_resolves_weight_and_flag_from_weightmask_first(
    tmp_path, monkeypatch
):
    """Real FileHandler resolves image from split_exp, weight/flag from wm."""
    from shapepipe.pipeline.file_handler import FileHandler

    sp_dir = (
        tmp_path / "output" / "run_sp_exp_Sp" / "split_exp_runner" / "output"
    )
    wm_dir = (
        tmp_path / "output" / "run_sp_exp_Wm" / "weightmask_runner" / "output"
    )
    sp_dir.mkdir(parents=True)
    wm_dir.mkdir(parents=True)

    for name in (
        "image-1234567-0.fits",
        "weight-1234567-0.fits",
        "flag-1234567-0.fits",
    ):
        (sp_dir / name).write_bytes(b"")
    for name in ("weight-1234567-0.fits", "flag-1234567-0.fits"):
        (wm_dir / name).write_bytes(b"")

    monkeypatch.setenv("SP_RUN", str(tmp_path))
    monkeypatch.setenv("SP_EXP_MASK_SUBDIR", "run_sp_exp_Wm/weightmask_runner")
    parser = CustomParser()
    parser.read(CONFIG_DIR / "config_exp_jax_psf.ini")
    dir_list = parser.getlist("DETECTION_RUNNER", "INPUT_DIR")

    fh = FileHandler.__new__(FileHandler)
    fh._verbose = False
    fh._correct_pattern = False
    fh._numbering_scheme = "-0000000-0"
    re_pat = FileHandler._get_re("-0000000-0")
    resolved = {}
    for pat in ("image", "weight", "flag"):
        out_npy = tmp_path / f"{pat}_nums.npy"
        _, _, true_path = fh._save_num_patterns(
            dir_list, re_pat, pat, ".fits", str(out_npy)
        )
        resolved[pat] = true_path

    assert resolved["image"] == str(sp_dir)
    assert resolved["weight"] == str(wm_dir)
    assert resolved["flag"] == str(wm_dir)


def test_tile_ngmix_config_switches_mask_runner(monkeypatch):
    """ME_IMAGE_EXP_RUNNERS pairs flag and weight with SP_EXP_MASK_RUNNER."""
    monkeypatch.delenv("SP_EXP_MASK_RUNNER", raising=False)

    parser = CustomParser()
    parser.read(CONFIG_DIR / "config_tile_Ng.ini")
    assert parser.getlist("NGMIX_RUNNER", "ME_IMAGE_EXP_RUNNERS") == [
        "split_exp_runner",
        "split_exp_runner",
        "split_exp_runner",
        "detection_runner",
        "detection_runner",
    ]

    monkeypatch.setenv("SP_EXP_MASK_RUNNER", "weightmask_runner")
    assert parser.getlist("NGMIX_RUNNER", "ME_IMAGE_EXP_RUNNERS") == [
        "weightmask_runner",
        "split_exp_runner",
        "weightmask_runner",
        "detection_runner",
        "detection_runner",
    ]


def test_completeness_registers_exp_weightmask():
    """completeness.py STAGE_DIR and COMPLETENESS match config_exp_Wm.ini."""
    completeness = _load_script("completeness")
    parser = CustomParser()
    parser.read(CONFIG_DIR / "config_exp_Wm.ini")
    assert completeness.STAGE_DIR["exp_weightmask"] == (
        "exp",
        parser["DEFAULT"]["RUN_NAME"].strip(),
    )
    assert completeness.COMPLETENESS["exp_weightmask"] == {
        "weightmask_runner": {"expect": 80}
    }


def test_exp_maps_source_ccds_honors_flag_dir(tmp_path):
    """exp_maps.source_ccds reads flags from --flag-dir when supplied."""
    exp_maps = _load_script("exp_maps")
    exp_dir = tmp_path / "exp"
    split_dir = exp_dir / exp_maps.SPLIT_DIR
    wm_dir = (
        exp_dir / "output" / "run_sp_exp_Wm" / "weightmask_runner" / "output"
    )
    split_dir.mkdir(parents=True)
    wm_dir.mkdir(parents=True)

    fits.PrimaryHDU(np.zeros((8, 8), dtype=np.int16)).writeto(
        split_dir / "image-1234567-0.fits"
    )
    fits.PrimaryHDU(np.ones((8, 8), dtype=np.int16)).writeto(
        split_dir / "flag-1234567-0.fits"
    )
    fits.PrimaryHDU(np.full((8, 8), 2, dtype=np.int16)).writeto(
        wm_dir / "flag-1234567-0.fits"
    )

    for flag_dir, flag in ((None, 1), (wm_dir, 2)):
        _, _, flags = next(exp_maps.source_ccds(exp_dir, "1234567", flag_dir))
        assert int(flags[0, 0]) == flag


def test_config_tile_ng_expands_weight_source_and_runner_skips_bkg_rms(
    tmp_path, monkeypatch
):
    """config_tile_Ng.ini expands SP_NGMIX_WEIGHT_SOURCE and
    open_exposures skips background_rms directories under exposure_weight."""
    from types import SimpleNamespace
    import shapepipe.modules.ngmix_runner as ngmix_runner_mod

    parser = CustomParser()
    parser.read(CONFIG_DIR / "config_tile_Ng.ini")
    monkeypatch.setenv("SP_NGMIX_WEIGHT_SOURCE", "exposure_weight")
    assert (
        parser.getexpanded("NGMIX_RUNNER", "WEIGHT_SOURCE")
        == "exposure_weight"
    )

    seen = {}

    class _DummyExposures:
        def __init__(self, wcs_log, image_dirs, psfs, w_log):
            seen["image_dirs"] = dict(image_dirs)

    monkeypatch.setattr(ngmix_runner_mod, "Exposures", _DummyExposures)
    monkeypatch.setattr(ngmix_runner_mod, "ExposureWCSLog", lambda p: p)
    monkeypatch.setattr(ngmix_runner_mod, "GivenPsfs", lambda p: p)
    monkeypatch.setattr(
        ngmix_runner_mod, "get_exp_output_dirs",
        lambda base, exps, runner, log: [f"{base}/{runner}"],
    )
    monkeypatch.setenv("SP_EXP", str(tmp_path))
    monkeypatch.setenv("SP_PSF", "fake")
    monkeypatch.setenv("PSF_DICT", str(tmp_path / "psf.pickle"))
    log = SimpleNamespace(info=lambda *a, **k: None, warning=lambda *a, **k: None)

    ngmix_runner_mod.open_exposures(
        parser, "NGMIX_RUNNER", "cat.fits", "wcs.sqlite", "exps.txt",
        "-001-001", bkg_sub=True, weight_source="exposure_weight", w_log=log,
    )
    assert "background_rms" not in seen["image_dirs"]
    assert "background" in seen["image_dirs"]

    ngmix_runner_mod.open_exposures(
        parser, "NGMIX_RUNNER", "cat.fits", "wcs.sqlite", "exps.txt",
        "-001-001", bkg_sub=True, weight_source="bkg_rms", w_log=log,
    )
    assert "background_rms" in seen["image_dirs"]


def test_config_exp_wm_expands_flat_dir_from_env(monkeypatch):
    """FLAT_DIR expands to empty when SP_INPUT_FLATS is unset and to the path when set."""
    monkeypatch.setenv("SP_RUN", "/tmp/run")
    monkeypatch.delenv("SP_INPUT_FLATS", raising=False)
    parser = CustomParser()
    parser.read(CONFIG_DIR / "config_exp_Wm.ini")
    assert parser.getexpanded("WEIGHTMASK_RUNNER", "FLAT_DIR") == ""

    monkeypatch.setenv("SP_INPUT_FLATS", "/data/inputs/flats")
    assert parser.getexpanded("WEIGHTMASK_RUNNER", "FLAT_DIR") == "/data/inputs/flats"


def test_exp_split_outputs_and_completeness_follow_sp_split_outputs(
    tmp_path, monkeypatch
):
    """SP_SPLIT_OUTPUTS=image narrows config_exp_Sp.ini and expects 41 files."""
    monkeypatch.setenv("SP_RUN", "/tmp/run")
    monkeypatch.delenv("SP_SPLIT_OUTPUTS", raising=False)
    parser = CustomParser()
    parser.read(CONFIG_DIR / "config_exp_Sp.ini")
    assert parser.getlist("SPLIT_EXP_RUNNER", "OUTPUT_SUFFIX") == [
        "image",
        "weight",
        "flag",
    ]

    monkeypatch.setenv("SP_SPLIT_OUTPUTS", "image")
    assert parser.getlist("SPLIT_EXP_RUNNER", "OUTPUT_SUFFIX") == ["image"]

    completeness = _load_script("completeness")
    out = tmp_path / "split_exp_runner" / "output"
    out.mkdir(parents=True)
    for idx in range(40):
        (out / f"image-1234567-{idx}.fits").write_bytes(b"")
    (out / "headers-1234567.npy").write_bytes(b"")

    ok, details = completeness.check_counts("exp_split", tmp_path)
    assert ok and details == [("split_exp_runner", 41, 41, False)]

    monkeypatch.delenv("SP_SPLIT_OUTPUTS", raising=False)
    ok_full, details_full = completeness.check_counts("exp_split", tmp_path)
    assert not ok_full and details_full == [("split_exp_runner", 41, 121, False)]

