"""Resolved-DAG checks for exposure_masking=weightmask (default) and survey."""

import pytest
from snakemake.exceptions import WorkflowError

from tests.workflow.harness import Campaign


def test_weightmask_default_matches_explicit_weightmask_on_data(
    tmp_path, resolve_dag
):
    """Unset exposure_masking on data plans the same DAG as weightmask."""
    surfaces = {}
    for mode in (None, "weightmask"):
        campaign = Campaign(tmp_path / str(mode), "data", "fitted")
        if mode is not None:
            campaign.config["exposure_masking"] = mode
        campaign.write_config()
        with resolve_dag(campaign) as dag:
            surfaces[mode] = (dag.rule_names, dag.commands())

    assert surfaces[None] == surfaces["weightmask"]
    rules, _ = surfaces[None]
    assert "exp_weightmask" in rules


def test_survey_opt_out_omits_weightmask_and_image_sims_defaults_to_survey(
    tmp_path, resolve_dag
):
    """Explicit exposure_masking=survey and image_sims omit weightmask."""
    survey = Campaign(tmp_path / "survey", "data", "fitted")
    survey.config["exposure_masking"] = "survey"
    survey.write_config()
    with resolve_dag(survey) as dag:
        assert "exp_weightmask" not in dag.rule_names
        for shell, _ in dag.commands().values():
            assert "SP_EXP_MASK_" not in shell
            assert "SP_SPLIT_OUTPUTS" not in shell
            assert "SP_NGMIX_WEIGHT_SOURCE='exposure_weight'" not in shell
            assert "--flag-dir" not in shell

    sims = Campaign(tmp_path / "sims-default", "image_sims", "fake")
    with resolve_dag(sims) as dag:
        assert "exp_weightmask" not in dag.rule_names
        for shell, _ in dag.commands().values():
            assert "SP_SPLIT_OUTPUTS" not in shell
            assert "SP_NGMIX_WEIGHT_SOURCE='exposure_weight'" not in shell


def test_weightmask_runs_on_simulated_exposures(tmp_path, resolve_dag):
    """exposure_masking=weightmask masks and weights image_sims without master flats."""
    sims = Campaign(tmp_path / "sims-weightmask", "image_sims", "fitted")
    sims.config["exposure_masking"] = "weightmask"
    sims.write_config()
    with resolve_dag(sims) as dag:
        assert "exp_weightmask" in dag.rule_names
        assert any("SP_NGMIX_WEIGHT_SOURCE='exposure_weight'" in shell
                   for shell, _ in dag.commands().values())
        for job in dag.jobs_for("exp_weightmask"):
            assert "SP_INPUT_FLATS" not in job.params.pre


def test_weightmask_dag_wires_exposure_and_tile_stages(tmp_path, resolve_dag):
    """exposure_masking=weightmask wires exp_weightmask and downstream jobs."""
    campaign = Campaign(tmp_path / "wm", "data", "fitted")
    campaign.config["exposure_masking"] = "weightmask"
    campaign.write_config()

    with resolve_dag(campaign) as dag:
        assert "exp_weightmask" in dag.rule_names
        wm_jobs = dag.jobs_for("exp_weightmask")
        assert {j.wildcards.exp for j in wm_jobs} == set(campaign.exposures)

        for job in dag.jobs_for("exp_split"):
            assert (
                "export SP_SPLIT_OUTPUTS='image'"
                in job.params.pre.splitlines()
            )

        for job in wm_jobs:
            exp = job.wildcards.exp
            assert any(
                f"/exp/{exp[:2]}/{exp}/manifests/exp_split.json" in str(p)
                for p in job.input
            )
            assert (
                f"export SP_INPUT_FLATS='{campaign.root}/inputs/flats'"
                in job.params.pre.splitlines()
            )
            assert (
                'shapepipe_run -c "$SP_CONFIG/config_exp_Wm.ini"'
                in job.shellcmd
            )

        for job in dag.jobs_for("exp_psf"):
            assert "SP_INPUT_FLATS" not in job.params.pre
            exp = job.wildcards.exp
            assert any(
                f"/exp/{exp[:2]}/{exp}/manifests/exp_weightmask.json" in str(p)
                for p in job.input
            )
            assert (
                "export SP_EXP_MASK_SUBDIR='run_sp_exp_Wm/weightmask_runner'"
                in job.params.pre.splitlines()
            )

        for job in dag.jobs_for("tile_ngmix"):
            exports = job.params.pre.splitlines()
            assert "export SP_EXP_MASK_RUNNER='weightmask_runner'" in exports
            assert "export SP_NGMIX_WEIGHT_SOURCE='exposure_weight'" in exports

        for job in dag.jobs_for("exp_maps"):
            assert (
                "--flag-dir "
                f"'{job.params.exp_dir}/output/run_sp_exp_Wm/weightmask_runner/output'"
                in job.shellcmd
            )


def test_weightmask_flats_opt_out_on_data_omits_env(tmp_path, resolve_dag):
    """Explicit inputs.flats='' on data omits SP_INPUT_FLATS from exp_weightmask."""
    campaign = Campaign(tmp_path / "no-flats", "data", "fitted")
    campaign.config["inputs"]["flats"] = ""
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        for job in dag.jobs_for("exp_weightmask"):
            assert "SP_INPUT_FLATS" not in job.params.pre


def test_weightmask_validation_errors_at_parse_time(tmp_path, resolve_dag):
    """An unknown mode fails."""
    bad_mode = Campaign(tmp_path / "bad-mode", "data", "fitted")
    bad_mode.config["exposure_masking"] = "bogus"
    bad_mode.write_config()
    with pytest.raises(
        WorkflowError, match=r"Invalid exposure_masking='bogus'"
    ):
        with resolve_dag(bad_mode):
            pass
