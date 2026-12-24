"""An exposure none of whose CCDs has PSF stars, from its SExtractor catalogues to
a tile that also has a good exposure."""

import json
import os
import sqlite3
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from shapepipe.pipeline.exp_utils import get_exp_output_dirs
from tests.module.test_stack5_standalone import _write_synthetic_star_ldac

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow" / "scripts"
CONFIG = REPO / "workflow" / "config" / "cfis"
DECLINED, GOOD, TILE = "2236653", "2236654", "254.289"
AFTER_SEXTRACTOR = "mask_query_runner, setools_runner, star_colour_runner, {}psfex_reg_runner, psfex_interp_runner"


def _detections(path, ccd, n_stars):
    """A CCD's SExtractor catalogue, holding ``n_stars`` round stars."""
    _write_synthetic_star_ldac(path, ccd, np.random.default_rng(ccd), n_stars=n_stars)
    with fits.open(path) as hdus:
        columns = fits.ColDefs([
            fits.Column(name=name, format=form, array=np.full(n_stars, value))
            for name, form, value in (
                ("FWHM_IMAGE", "E", 4.7), ("FWHM_WORLD", "E", 2.44e-4), ("X2WIN_IMAGE", "D", 4.0),
                ("Y2WIN_IMAGE", "D", 4.0), ("FLAGS", "I", 0), ("IMAFLAGS_ISO", "I", 0))])
        objects = fits.BinTableHDU.from_columns(hdus[2].columns + columns, name="LDAC_OBJECTS")
        fits.HDUList([hdus[0].copy(), hdus[1].copy(), objects]).writeto(path, overwrite=True)


def _script(name, *args):
    return subprocess.run([sys.executable, str(SCRIPTS / f"{name}.py"), *map(str, args)],
                          capture_output=True, text=True)


def _run_exp_psf(run, config, env):
    return subprocess.run(
        [sys.executable, "-m", "shapepipe.shapepipe_run", "-c", str(CONFIG / config), "-b", "2"],
        env={**os.environ, "SP_RUN": str(run), "SP_CONFIG": str(CONFIG), "SP_STAR_MASK": "none",
             "SP_STAR_TRAIN_RATIO": "90", "SP_STAR_TEST_RATIO": "10",
             "SP_GAIA_BINARY_CAT": "none", "SP_ALLOW_EXISTING_RUN_DIR": "1", **env},
        capture_output=True, text=True)


@pytest.mark.parametrize("config, prior", [
    ("config_exp_jax_psf.ini", "stack5"), ("config_exp_psfex.ini", "fp_global")])
def test_a_star_split_under_another_ratio_stops_the_stage(tmp_path, config, prior):
    """Splits on disk that the next module does not ask for are lost stars, not
    an exposure without any."""
    split = tmp_path / "output/run_sp_exp_SxSePsf/setools_runner/output/rand_split"
    split.mkdir(parents=True)
    for ratio in (90, 10):
        _detections(split / f"star_split_ratio_{ratio}-{DECLINED}-3.fits", 3, 30)
    run = _run_exp_psf(tmp_path, config, {
        "SP_PSFEX_REG_PRIOR": prior, "SP_STAR_TRAIN_RATIO": "80", "SP_STAR_TEST_RATIO": "20",
        "SP_EXP_PSF_MODULES": "star_colour_runner, psfex_reg_runner, psfex_interp_runner"})
    assert run.returncode == 1
    assert 'No files found matching "star_split_ratio_80"' in run.stdout + run.stderr
    assert not (tmp_path / "output/run_sp_exp_SxSePsf/psfex_reg_runner").exists()


@pytest.mark.parametrize("config, prior, selection", [
    ("config_exp_jax_psf.ini", "stack5", "star_selection_hsm_gaia_90"),
    ("config_exp_jax_psf.ini", "stack5", "star_selection_hsm_gaia_dr4"),
    ("config_exp_jax_psf.ini", "stack5", "star_selection_locus_gaia_dr4"),
    ("config_exp_psfex.ini", "fp_global", "star_selection_hsm_gaia_90"),
])
def test_an_exposure_without_psf_stars_is_declined_and_its_tile_goes_on(
        tmp_path, monkeypatch, config, prior, selection):
    exp = tmp_path / "exp" / DECLINED[:2] / DECLINED
    stage = exp / "output" / "run_sp_exp_SxSePsf"
    detected = stage / "sextractor_runner" / "output"
    detected.mkdir(parents=True)
    # CCDs with no detection, one star, and two stars. The windowed-size
    # selection keeps the two, which split into one to fit and one in reserve.
    for ccd in range(3):
        _detections(detected / f"sexcat-{DECLINED}-{ccd}.fits", ccd, ccd)
    no_split = "locus" not in selection
    env = {"SP_PSFEX_REG_PRIOR": prior, "SP_STAR_SELECTION": selection,
           "SP_EXP_PSF_MODULES": AFTER_SEXTRACTOR.format(
               "psfex_runner, " if prior == "fp_global" else "")}
    if selection == "star_selection_hsm_gaia_90" and prior == "stack5":
        # A stage that lost its detections still stops.
        lost = tmp_path / "lost"
        (lost / "output/run_sp_exp_SxSePsf/sextractor_runner/output").mkdir(parents=True)
        run = _run_exp_psf(lost, config, env)
        assert run.returncode == 1 and "No files found matching" in run.stdout + run.stderr
    run = _run_exp_psf(exp, config, env)
    assert run.returncode == 0, run.stdout[-3000:] + run.stderr[-3000:]
    assert (not list(stage.glob("setools_runner/output/rand_split/*"))) is no_split
    assert (not list(stage.glob("psfex_runner/output/*"))) is no_split

    # The verdict of the stage, given the other CCDs' SExtractor and mask files.
    for runner, n in (("sextractor_runner", 120), ("mask_query_runner", 40)):
        for i in range(n - 3):
            (stage / runner / "output" / f"f{i}").touch()
    monkeypatch.setenv("SP_PSF", "psfex")
    monkeypatch.setenv("SP_PSFEX_REG_PRIOR", prior)
    manifest = exp / "manifests" / "exp_psf.json"
    check = _script("completeness", "check", "exp_psf", manifest, "--log",
                    exp / "logs" / "exp_psf.json", "--run-dir", exp, "--job-rc", 0)
    assert check.returncode == 0, check.stderr
    assert json.loads(manifest.read_text())["status"] == "warn"

    products = tmp_path / "products" / "exp" / DECLINED[:2] / DECLINED
    persist = _script("persist_exp", "--exp-dir", exp, "--exp", DECLINED, "--dest",
                      products / "psf", "--manifest", products / "manifests/exp_persist.json",
                      "--pattern", "psf_model")
    assert persist.returncode == 0, persist.stderr
    (reason, *_) = json.loads(
        (products / "manifests/exp_persist.json").read_text())["no_usable_psf"]
    assert ("star_split_ratio_90" in reason and "not found" in reason) is no_split
    assert ("Not enough stars" in reason) is not no_split

    # A tile on this exposure and a good one.
    good = tmp_path / "exp" / GOOD[:2] / GOOD
    (good / "output/run_sp_exp_SxSePsf/psfex_runner/output").mkdir(parents=True)
    (good / "manifests").mkdir()
    (good / "manifests/exp_psf.json").write_text(json.dumps({
        "status": "complete", "failures": [],
        "runners": {"psfex_interp_runner": {"found": 40, "expect": 40, "warn": True}}}))
    index = tmp_path / "index.sqlite"
    with sqlite3.connect(index) as con:
        con.execute("CREATE TABLE tile_exposures (tile_id, exp_id)")
        con.executemany("INSERT INTO tile_exposures VALUES (?, ?)", [(TILE, DECLINED), (TILE, GOOD)])
    forest = tmp_path / "exp_forest"
    built = _script("build_forest", "--tile", TILE, "--run-dir", tmp_path, "--index", index,
                    "--forest", forest)
    assert built.returncode == 0, built.stderr
    assert list(json.loads((forest / "exposures_without_psf.json").read_text())) == [DECLINED]
    # The tile's detection filter and PSF interpolation look for the models of
    # every exposure, and take the CCDs they find there.
    numbers = tmp_path / "exp_numbers.txt"
    numbers.write_text(f"{DECLINED}p\n{GOOD}p\n")
    assert len(get_exp_output_dirs(str(forest), str(numbers), "psfex_runner")) == 2
