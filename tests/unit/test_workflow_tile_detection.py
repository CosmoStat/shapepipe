"""tile_photometry's ini and completeness's tables agree on its run directory and
products. Container-free: the scripts are stdlib-only."""

import configparser
import importlib.util
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = REPO_ROOT / "workflow" / "scripts"
CONFIG_DIR = REPO_ROOT / "workflow" / "config" / "cfis"


def _load(name):
    sys.path.insert(0, str(SCRIPTS))
    try:
        spec = importlib.util.spec_from_file_location(f"_{name}", SCRIPTS / f"{name}.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(str(SCRIPTS))
    return module


def _ini(name):
    parser = configparser.ConfigParser()
    assert parser.read(CONFIG_DIR / name) == [str(CONFIG_DIR / name)]
    return parser


completeness = _load("completeness")


def test_detection_ini_writes_the_stage_dir():
    level, subdir = completeness.STAGE_DIR["tile_photometry"]
    assert level == "tile"
    assert _ini("config_tile_Ph.ini")["DEFAULT"]["RUN_NAME"].strip() == subdir


def _stage_dir(tmp_path, runner, n):
    out = tmp_path / runner / "output"
    out.mkdir(parents=True)
    for k in range(n):
        (out / f"f{k}").write_text("")
    return tmp_path


def test_stage_counts(tmp_path, monkeypatch):
    monkeypatch.delenv("SP_TRACTOR_BANDS", raising=False)
    monkeypatch.delenv("SP_FROSTZ_BUNDLE", raising=False)
    ok, details = completeness.check_counts(
        "tile_photometry", _stage_dir(tmp_path, "tile_photometry_runner", 1))
    assert ok and details == [("tile_photometry_runner", 1, 1, False)]

    monkeypatch.setenv("SP_TRACTOR_BANDS", "u,g,r,i,z")
    ok2, details2 = completeness.check_counts(
        "tile_photometry", _stage_dir(tmp_path / "b2", "tile_photometry_runner", 2))
    assert ok2 and details2 == [("tile_photometry_runner", 2, 2, False)]

    monkeypatch.setenv("SP_FROSTZ_BUNDLE", "/tmp/bundle.npz")
    ok3, details3 = completeness.check_counts(
        "tile_photometry", _stage_dir(tmp_path / "b3", "tile_photometry_runner", 3))
    assert ok3 and details3 == [("tile_photometry_runner", 3, 3, False)]
