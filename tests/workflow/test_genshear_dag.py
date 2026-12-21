"""Workflow DAG and switch-off parity tests for ``shape_estimator: metacal | genshear | both``."""

from __future__ import annotations

import json
from pathlib import Path

from tests.workflow.harness import Campaign
from tests.workflow.params import params_pin

PIN = Path(__file__).with_name("params_pin.json")


def test_default_metacal_switch_off_parity_matches_pinned_dag(tmp_path, resolve_dag):
    """With default shape_estimator=metacal, the DAG and params pin are bit-identical."""
    campaign = Campaign(tmp_path / "metacal_default", "data", "psfex")
    with resolve_dag(campaign) as dag:
        actual = params_pin(dag)
        rule_names = {r.name for r in dag.workflow.rules}
        assert "tile_ngmix" in rule_names
        assert "tile_genshear" not in rule_names
    assert actual == json.loads(PIN.read_text())


def test_genshear_only_dag_replaces_ngmix_and_sets_75px_stamps(tmp_path, resolve_dag):
    """shape_estimator=genshear schedules tile_genshear, 75-px stamps, and omits tile_ngmix."""
    campaign = Campaign(tmp_path / "genshear_only", "data", "psfex")
    campaign.config["shape_estimator"] = "genshear"
    campaign.config["genshear_estimator"] = "moments"
    campaign.config["genshear_stamp_size"] = 75
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        gs_jobs = dag.jobs_for("tile_genshear")
        ng_jobs = dag.jobs_for("tile_ngmix")
        vig_jobs = dag.jobs_for("tile_vignets")
        mc_jobs = dag.jobs_for("tile_make_cat")
        fcm_jobs = dag.jobs_for("final_cat_merge")
        assert len(gs_jobs) > 0
        assert len(ng_jobs) == 0
        assert any("STAMP_SIZE = 75" in getattr(j.params, "pre", "") for j in vig_jobs)
        assert any("SHAPE_MEASUREMENT_TYPE = genshear" in getattr(j.params, "pre", "") for j in mc_jobs)
        assert any("final_cat_genshear.param" in j.shellcmd for j in fcm_jobs)
        assert all("export SP_GENSHEAR_SNR_LO='10.0'" in getattr(j.params, "pre", "") for j in gs_jobs)


def test_genshear_snr_lo_reaches_tile_genshear(tmp_path, resolve_dag):
    """genshear_snr_lo sets the lower edge of genshear's S/N window (SNR_LO)."""
    campaign = Campaign(tmp_path / "genshear_snr_lo", "data", "psfex")
    campaign.config["shape_estimator"] = "genshear"
    campaign.config["genshear_snr_lo"] = 5.0
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        gs_jobs = dag.jobs_for("tile_genshear")
        assert gs_jobs and all("export SP_GENSHEAR_SNR_LO='5.0'" in j.params.pre for j in gs_jobs)


def test_both_estimators_dag_schedules_ngmix_and_genshear(tmp_path, resolve_dag):
    """shape_estimator=both schedules both tile_ngmix and tile_genshear into final_cat."""
    campaign = Campaign(tmp_path / "both_estimators", "data", "psfex")
    campaign.config["shape_estimator"] = "both"
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        assert len(dag.jobs_for("tile_ngmix")) > 0
        assert len(dag.jobs_for("tile_genshear")) > 0
        mc_jobs = dag.jobs_for("tile_make_cat")
        assert any("SHAPE_MEASUREMENT_TYPE = ngmix, genshear" in getattr(j.params, "pre", "") for j in mc_jobs)
