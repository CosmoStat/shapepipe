"""Workflow wiring tests for exposure_masking (weightmask default and survey).

Verifies that:
- Setting `exposure_masking: survey` expands every exposure and tile config
  identically to `split_exp_runner`.
- `exposure_masking: weightmask` (data default) switches
  `SEXTRACTOR_RUNNER.INPUT_DIR`, `VIGNETMAKER_RUNNER.ME_IMAGE_EXP_RUNNERS`, and
  `exp_maps.py --flag-dir` without breaking any committed config or
  completeness invariant.
"""

from __future__ import annotations

import argparse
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


def test_config_exp_wm_expands_defaults_and_overrides(monkeypatch):
    """config_exp_Wm.ini parses with defaults and exported overrides."""
    monkeypatch.setenv("SP_RUN", "/tmp/run")
    for var in (
        "SP_WEIGHTMASK_CONFIG",
        "SP_WEIGHTMASK_STREAKS",
        "SP_WEIGHTMASK_PRESERVE_SURVEY",
        "SP_WEIGHTMASK_FLAT_DIR",
    ):
        monkeypatch.delenv(var, raising=False)

    parser = CustomParser()
    parser.read(CONFIG_DIR / "config_exp_Wm.ini")
    assert parser["DEFAULT"]["RUN_NAME"].strip() == "run_sp_exp_Wm"
    assert parser.getexpanded("WEIGHTMASK_RUNNER", "WEIGHTMASK_CONFIG") == ""
    assert parser.getexpanded("WEIGHTMASK_RUNNER", "STREAK_MASKING") == ""
    assert (
        parser.getexpandedboolean("WEIGHTMASK_RUNNER", "PRESERVE_SURVEY_MASK")
        is True
    )
    assert parser.getexpanded("WEIGHTMASK_RUNNER", "FLAT_DIR") == ""

    monkeypatch.setenv("SP_WEIGHTMASK_CONFIG", "/tmp/wm.yml")
    monkeypatch.setenv("SP_WEIGHTMASK_STREAKS", "True")
    monkeypatch.setenv("SP_WEIGHTMASK_PRESERVE_SURVEY", "False")
    monkeypatch.setenv("SP_WEIGHTMASK_FLAT_DIR", "/tmp/flats")
    assert (
        parser.getexpanded("WEIGHTMASK_RUNNER", "WEIGHTMASK_CONFIG")
        == "/tmp/wm.yml"
    )
    assert (
        parser.getexpandedboolean("WEIGHTMASK_RUNNER", "STREAK_MASKING")
        is True
    )
    monkeypatch.setenv("SP_WEIGHTMASK_STREAKS", "False")
    assert (
        parser.getexpandedboolean("WEIGHTMASK_RUNNER", "STREAK_MASKING")
        is False
    )
    assert (
        parser.getexpandedboolean("WEIGHTMASK_RUNNER", "PRESERVE_SURVEY_MASK")
        is False
    )
    assert parser.getexpanded("WEIGHTMASK_RUNNER", "FLAT_DIR") == "/tmp/flats"


@pytest.mark.parametrize(
    "cfg_name", ["config_exp_psfex.ini", "config_exp_mccd.ini"]
)
def test_exp_psf_configs_switch_weight_and_flag_dir(monkeypatch, cfg_name):
    """SP_EXP_MASK_SUBDIR comes first so weight/flag override split_exp."""
    monkeypatch.setenv("SP_RUN", "/tmp/run")
    monkeypatch.delenv("SP_EXP_MASK_SUBDIR", raising=False)

    parser = CustomParser()
    parser.read(CONFIG_DIR / cfg_name)
    default_dirs = parser.getlist("SEXTRACTOR_RUNNER", "INPUT_DIR")
    assert default_dirs == [
        "/tmp/run/output/run_sp_exp_Sp/split_exp_runner/output",
        "/tmp/run/output/run_sp_exp_Sp/split_exp_runner/output",
    ]

    monkeypatch.setenv("SP_EXP_MASK_SUBDIR", "run_sp_exp_Wm/weightmask_runner")
    wm_dirs = parser.getlist("SEXTRACTOR_RUNNER", "INPUT_DIR")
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
    parser.read(CONFIG_DIR / "config_exp_psfex.ini")
    dir_list = parser.getlist("SEXTRACTOR_RUNNER", "INPUT_DIR")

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


@pytest.mark.parametrize(
    "cfg_name", ["config_tile_PiViVi_psfex.ini", "config_tile_PiViVi_mccd.ini"]
)
def test_tile_vignets_configs_switch_mask_runner(monkeypatch, cfg_name):
    """ME_IMAGE_EXP_RUNNERS pairs flag and weight with SP_EXP_MASK_RUNNER."""
    monkeypatch.delenv("SP_EXP_MASK_RUNNER", raising=False)

    parser = CustomParser()
    parser.read(CONFIG_DIR / cfg_name)
    assert parser.getlist("VIGNETMAKER_RUNNER", "ME_IMAGE_EXP_RUNNERS") == [
        "split_exp_runner",
        "split_exp_runner",
        "split_exp_runner",
        "sextractor_runner",
        "sextractor_runner",
    ]

    monkeypatch.setenv("SP_EXP_MASK_RUNNER", "weightmask_runner")
    assert parser.getlist("VIGNETMAKER_RUNNER", "ME_IMAGE_EXP_RUNNERS") == [
        "weightmask_runner",
        "split_exp_runner",
        "weightmask_runner",
        "sextractor_runner",
        "sextractor_runner",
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

    args_default = argparse.Namespace(
        exp_dir=exp_dir,
        flag_dir=None,
        exp="1234567",
        image_mef=None,
        flag_mef=None,
    )
    _, _, flg_default = next(exp_maps.source_ccds(args_default))
    assert int(flg_default[0, 0]) == 1

    args_wm = argparse.Namespace(
        exp_dir=exp_dir,
        flag_dir=wm_dir,
        exp="1234567",
        image_mef=None,
        flag_mef=None,
    )
    _, _, flg_wm = next(exp_maps.source_ccds(args_wm))
    assert int(flg_wm[0, 0]) == 2


def test_run_report_includes_exp_weightmask_only_when_opted_in(monkeypatch):
    """run_report.EXP_STAGES adds exp_weightmask iff opted in."""
    monkeypatch.delenv("SP_EXPOSURE_MASKING", raising=False)
    mod_default = _load_script("run_report")
    assert mod_default.EXP_STAGES == ["exp_get_images", "exp_split", "exp_psf"]

    monkeypatch.setenv("SP_EXPOSURE_MASKING", "weightmask")
    mod_wm = _load_script("run_report")
    assert mod_wm.EXP_STAGES == [
        "exp_get_images",
        "exp_split",
        "exp_weightmask",
        "exp_psf",
    ]


def test_config_tile_ng_expands_weight_source_and_runner_skips_bkg_rms(
    tmp_path, monkeypatch
):
    """config_tile_Ng_template.ini expands SP_NGMIX_WEIGHT_SOURCE and
    ngmix_runner skips opening BKG_RMS_VIGNET_PATH under exposure_weight."""
    from types import SimpleNamespace
    from sqlitedict import SqliteDict
    import shapepipe.modules.ngmix_runner as ngmix_runner_mod

    monkeypatch.delenv("SP_NGMIX_WEIGHT_SOURCE", raising=False)
    parser = CustomParser()
    parser.read(CONFIG_DIR / "config_tile_Ng_template.ini")
    assert parser.getexpanded("NGMIX_RUNNER", "WEIGHT_SOURCE") == ""

    monkeypatch.setenv("SP_NGMIX_WEIGHT_SOURCE", "exposure_weight")
    assert (
        parser.getexpanded("NGMIX_RUNNER", "WEIGHT_SOURCE")
        == "exposure_weight"
    )

    # Invoke ngmix_runner with a non-existent BKG_RMS_VIGNET_PATH:
    # exposure_weight must not fail or pass it; bkg_rms must raise.
    cfg = CustomParser()
    cfg.read_string(
        f"""
[NGMIX_RUNNER]
MAG_ZP = 30.0
ID_OBJ_MIN = 1
ID_OBJ_MAX = 1
WEIGHT_SOURCE = exposure_weight
BKG_RMS_VIGNET_PATH = {tmp_path}/does_not_exist{{file_number_string}}.sqlite
"""
    )
    inputs = []
    for name in (
        "sexcat.fits",
        "image.sqlite",
        "bkg.sqlite",
        "psf.sqlite",
        "weight.sqlite",
        "flag.sqlite",
        "wcs.sqlite",
    ):
        p = tmp_path / name
        if name.endswith(".sqlite"):
            with SqliteDict(str(p)) as db:
                db["1"] = {"2100001-0": {"VIGNET": np.ones((5, 5))}}
                db.commit()
        else:
            p.write_bytes(b"")
        inputs.append(str(p))

    captured = {}

    class _DummyNgmix:
        def __init__(self, input_file_list, *args, **kwargs):
            captured["input_file_list"] = list(input_file_list)
            captured["weight_source"] = kwargs["weight_source"]

        def process(self):
            captured["processed"] = True

    monkeypatch.setattr(ngmix_runner_mod, "Ngmix", _DummyNgmix)
    log = SimpleNamespace(info=lambda *a, **k: None, warning=lambda *a, **k: None)
    ngmix_runner_mod.ngmix_runner(
        inputs,
        {"output": str(tmp_path)},
        "-001-001",
        cfg,
        "NGMIX_RUNNER",
        log,
    )
    assert captured["processed"] is True
    assert captured["weight_source"] == "exposure_weight"
    assert len(captured["input_file_list"]) == 6  # no bkg_rms appended

    cfg.set("NGMIX_RUNNER", "WEIGHT_SOURCE", "bkg_rms")
    with pytest.raises(FileNotFoundError, match="does_not_exist"):
        ngmix_runner_mod.ngmix_runner(
            inputs,
            {"output": str(tmp_path)},
            "-001-001",
            cfg,
            "NGMIX_RUNNER",
            log,
        )
