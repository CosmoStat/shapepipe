"""What tile_photometry records of its tiles, and what the run
report says of them: the rules' own shells run on a stand-in shapepipe_run."""

import json
import os
import subprocess
import sys

import numpy as np
import pytest

from shapepipe.modules.tractor_package import calibration
from tests.workflow.harness import REPO, Campaign
from tests.workflow.test_self_contained_detection_dag import _phot_fixtures
from workflow.scripts import build_index, run_config, run_report

TILE = "124.220"


def _photometry_table(path, n_stars):
    columns = {name: np.zeros(3) for name in calibration.expected_columns()}
    calibration.write_tractor_parquet(path, columns, {"n_psf_stars_sel": n_stars})


def _run(job, tmp_path, products):
    """Run the job's shell; ``products`` are the files the module writes, and
    without any it dies."""
    store = tmp_path / "module"
    stub = tmp_path / "bin" / "shapepipe_run"
    stub.parent.mkdir(exist_ok=True)
    stage = "run_sp_tile_Ph/tile_photometry_runner"
    stub.write_text(
        "#!/bin/bash\n"
        f'out="$SP_RUN/output/{stage}/output"; mkdir -p "$out"\n'
        + "".join(f'cp "{store / name}" "$out"\n' for name in products)
        + ("" if products else "exit 1\n"))
    stub.chmod(0o755)
    for path in job.output:
        os.makedirs(os.path.dirname(path), exist_ok=True)
    env = {**os.environ, "PATH": os.pathsep.join(
        (str(stub.parent), os.path.dirname(sys.executable), os.environ["PATH"]))}
    return subprocess.run(["bash", "-c", job.shellcmd], env=env,
                          capture_output=True, text=True)


def _report(campaign):
    """What the run's report says."""
    build_index.build([*campaign.tiles], campaign.run_dir, campaign.index_db)
    run_report.report(run_config.load(REPO / "workflow/config.yaml", campaign.config_path),
                      campaign.run_dir, campaign.index_db)
    return json.loads((campaign.index_db.parent / "run_report.json").read_text())


@pytest.mark.parametrize("photoz, n_stars, written, status", [
    (True, 40, ("sexcat", "phot", "sed"), "complete"),
    (True, 0, ("sexcat", "phot", "sed"), "warn"),
    (True, 40, ("sexcat", "phot"), "failed"),
    (True, 40, (), "failed"),
    (False, 40, ("sexcat", "phot"), "complete"),
])
def test_photometry_reports_its_verdict(
        tmp_path, resolve_dag, photoz, n_stars, written, status):
    """A tile without photo-z it should have, or whose module died, fails; one
    without a PSF star, which has no photometry, warns and is published."""
    campaign = Campaign(tmp_path / "campaign", "data", "fitted")
    photometry = _phot_fixtures(tmp_path)
    campaign.config.update(
        gaia_colour_cat="none",
        photometry=photometry if photoz else {**photometry, "photoz_weights": ""})
    campaign.write_config()
    files = {"sexcat": "sexcat-124-220.fits",
             "phot": "tractor_phot-124-220.parquet",
             "sed": "frostz_sed-124-220.parquet"}
    (tmp_path / "module").mkdir()
    (tmp_path / "module" / files["sexcat"]).write_text("sexcat")
    _photometry_table(tmp_path / "module" / files["phot"], n_stars)
    (tmp_path / "module" / files["sed"]).write_text("photo-z")

    with resolve_dag(campaign) as dag:
        job, = [j for j in dag.jobs_for("tile_photometry") if j.wildcards.tile == TILE]
        res = _run(job, tmp_path, [files[name] for name in written])
        report = _report(campaign)
        published = {p for p in map(str, job.output)
                     if p.endswith(".parquet") and os.path.exists(p)}
        declared = {p for p in map(str, job.output) if p.endswith(".parquet")}

    assert (res.returncode == 0) is (status != "failed"), res.stderr
    assert published == (declared if status != "failed" else set())
    stages = report["tile_stages"]
    assert stages["tile_photometry"][status] == [TILE]
    row = next(r for r in report["tiles"] if r["unit"] == TILE)
    assert row["n_bad_stages"] == len(stages) - (status == "complete")
    if not n_stars:
        manifest = json.loads(campaign.tile_manifest(TILE, "tile_photometry").read_text())
        assert "no object of the tile has photometry" in str(manifest["failures"])
