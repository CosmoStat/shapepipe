"""What tile_tractor and tile_frostz record of their tiles, and what the run
report says of them: the rules' own shells run on a stand-in shapepipe_run."""

import json
import os
import subprocess
import sys

import numpy as np
import pytest

from shapepipe.modules.tractor_package import calibration
from tests.workflow.harness import REPO, Campaign
from tests.workflow.test_photometry_on_a_finished_campaign import _phot_paths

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
    stage = {"tile_tractor": "run_sp_tile_Tr/tractor_runner",
             "tile_frostz": "run_sp_tile_Frostz/frostz_runner"}[job.rule.name]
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


def _report(dag, campaign, tmp_path):
    ns = dag.namespace
    out = tmp_path / "report.json"
    subprocess.run(
        [sys.executable, REPO / "workflow/scripts/run_report.py", "--run-dir",
         campaign.run_dir, "--index", campaign.index_db, "--out", out],
        env={**os.environ, **{f"SP_{name}": str(ns[name]) for name in (
            "TRACTOR_PHOTOMETRY", "FROSTZ_PHOTOZ", "FROSTZ_FUSED")}},
        check=True, capture_output=True)
    return json.loads(out.read_text())


@pytest.mark.parametrize("fused, n_stars, written, status", [
    (True, 40, ("phot", "sed"), "complete"),
    (True, 0, ("phot", "sed"), "warn"),
    (True, 40, ("phot",), "failed"),
    (True, 40, (), "failed"),
    (False, 40, ("phot",), "complete"),
])
def test_photometry_reports_its_verdict(
        tmp_path, resolve_dag, fused, n_stars, written, status):
    """A tile without photo-z it should have, or whose module died, fails; one
    without a PSF star, which has no photometry, warns and is published."""
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    tractor, frostz = _phot_paths(tmp_path)
    campaign.config.update(
        tractor=tractor, frostz={**frostz, "fused_with_tractor": fused},
        gaia_colour_cat="none")
    campaign.write_config()
    files = {"phot": "tractor_phot-124-220.parquet",
             "sed": "frostz_sed-124-220.parquet"}
    (tmp_path / "module").mkdir()
    _photometry_table(tmp_path / "module" / files["phot"], n_stars)
    (tmp_path / "module" / files["sed"]).write_text("photo-z")

    with resolve_dag(campaign) as dag:
        job, = [j for j in dag.jobs_for("tile_tractor") if j.wildcards.tile == TILE]
        res = _run(job, tmp_path, [files[name] for name in written])
        report = _report(dag, campaign, tmp_path)
        published = {p for p in map(str, job.output)
                     if p.endswith(".parquet") and os.path.exists(p)}
        declared = {p for p in map(str, job.output) if p.endswith(".parquet")}

    assert (res.returncode == 0) is (status != "failed"), res.stderr
    assert published == (declared if status != "failed" else set())
    stages = report["tile_stages"]
    assert stages["tile_tractor"][status] == [TILE]
    assert ("tile_frostz" in stages) is (not fused)
    row = next(r for r in report["tiles"] if r["unit"] == TILE)
    assert row["n_bad_stages"] == len(stages) - (status == "complete")
    if not n_stars:
        manifest = json.loads(campaign.tile_manifest(TILE, "tile_tractor").read_text())
        assert "no object of the tile has photometry" in str(manifest["failures"])


def test_photoz_of_its_own_stage_reports_its_verdict(tmp_path, resolve_dag):
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    _, frostz = _phot_paths(tmp_path)
    tables = tmp_path / "tables"
    tables.mkdir()
    campaign.config.update(
        frostz={**frostz, "tractor_dir": str(tables)}, gaia_colour_cat="none")
    campaign.write_config()
    (tmp_path / "module").mkdir()
    (tmp_path / "module" / "frostz_sed-124-220.parquet").write_text("photo-z")
    with resolve_dag(campaign) as dag:
        for tile, products, status in (
                (TILE, ["frostz_sed-124-220.parquet"], "complete"),
                ("123.220", [], "failed")):
            job, = [j for j in dag.jobs_for("tile_frostz")
                    if j.wildcards.tile == tile]
            assert (_run(job, tmp_path, products).returncode == 0) is (
                status == "complete")
            assert os.path.exists(job.output.sed) is (status == "complete")
            stages = _report(dag, campaign, tmp_path)["tile_stages"]
            assert tile in stages["tile_frostz"][status]
        assert "tile_tractor" not in stages
