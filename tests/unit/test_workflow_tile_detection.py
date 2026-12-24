"""tile_detect's ini and completeness's tables agree on its run directory and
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
    level, subdir = completeness.STAGE_DIR["tile_detect"]
    assert level == "tile"
    assert _ini("config_tile_Sx.ini")["DEFAULT"]["RUN_NAME"].strip() == subdir


def _stage_dir(tmp_path, runner, n):
    out = tmp_path / runner / "output"
    out.mkdir(parents=True)
    for k in range(n):
        (out / f"f{k}").write_text("")
    return tmp_path


def test_stage_counts(tmp_path):
    ok, details = completeness.check_counts(
        "tile_detect", _stage_dir(tmp_path, "tile_detection_runner", 2))
    assert ok and details == [("tile_detection_runner", 2, 2, False)]


def test_per_image_detection_makes_no_vignettes(tmp_path, monkeypatch):
    """Without the galaxy stamps tile_vignets is complete only where ngmix
    cuts its own."""
    run_dir = _stage_dir(tmp_path, "psfex_interp_runner", 1)
    assert not completeness.check_counts("tile_vignets", run_dir)[0]
    monkeypatch.setenv("SP_PER_IMAGE_DETECTION", "True")
    assert completeness.check_counts("tile_vignets", run_dir)[0]
