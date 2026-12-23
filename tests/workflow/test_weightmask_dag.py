"""Resolved-DAG checks for exposure_masking=weightmask (default) and survey."""

import hashlib
import os

import pytest
from snakemake.exceptions import WorkflowError

from tests.workflow.harness import Campaign


def _jobs(dag, campaign):
    """Location-normalized (pre, shell, mem_mb) per resolved job."""
    run_hash = hashlib.sha1(str(campaign.run_dir).encode()).hexdigest()[:8]

    def normalize(value):
        if not isinstance(value, str):
            return value
        return (
            value.replace(run_hash, "<RUN_DIR_SHA1>")
            .replace(str(campaign.root), "<ROOT>")
        )

    return {
        (job.rule.name, tuple(sorted(job.wildcards_dict.items()))): tuple(
            normalize(v)
            for v in (
                getattr(job.params, "pre", None),
                job.shellcmd,
                job.resources.get("mem_mb"),
            )
        )
        for job in dag.jobs
    }


def test_weightmask_default_matches_explicit_weightmask_on_data(
    tmp_path, resolve_dag
):
    """Unset exposure_masking on data plans the same DAG as weightmask."""
    surfaces = {}
    for mode in (None, "weightmask"):
        campaign = Campaign(tmp_path / str(mode), "data", "psfex")
        if mode is not None:
            campaign.config["exposure_masking"] = mode
        campaign.write_config()
        with resolve_dag(campaign) as dag:
            surfaces[mode] = (dag.rule_names, _jobs(dag, campaign))

    assert surfaces[None] == surfaces["weightmask"]
    rules, _ = surfaces[None]
    assert "exp_weightmask" in rules


def test_survey_opt_out_omits_weightmask_and_image_sims_defaults_to_survey(
    tmp_path, resolve_dag
):
    """Explicit exposure_masking=survey and image_sims omit weightmask."""
    survey = Campaign(tmp_path / "survey", "data", "psfex")
    survey.config["exposure_masking"] = "survey"
    survey.write_config()
    with resolve_dag(survey) as dag:
        assert "exp_weightmask" not in dag.rule_names
        for (_, _), (pre, shell, _) in _jobs(dag, survey).items():
            assert "SP_EXP_MASK_" not in (pre or "")
            assert "SP_WEIGHTMASK_" not in (pre or "")
            assert "SP_NGMIX_WEIGHT_SOURCE" not in (pre or "")
            assert "--flag-dir" not in (shell or "")

    sims = Campaign(tmp_path / "sims-default", "image_sims", "fake")
    with resolve_dag(sims) as dag:
        assert "exp_weightmask" not in dag.rule_names
        for (_, _), (pre, _, _) in _jobs(dag, sims).items():
            assert "SP_NGMIX_WEIGHT_SOURCE" not in (pre or "")


def test_weightmask_runs_on_simulated_exposures(tmp_path, resolve_dag):
    """exposure_masking=weightmask masks and weights image_sims like data."""
    sims = Campaign(tmp_path / "sims-weightmask", "image_sims", "psfex")
    sims.config["exposure_masking"] = "weightmask"
    sims.write_config()
    with resolve_dag(sims) as dag:
        assert "exp_weightmask" in dag.rule_names
        pres = [pre or "" for pre, _, _ in _jobs(dag, sims).values()]
        assert any("SP_NGMIX_WEIGHT_SOURCE='exposure_weight'" in pre
                   for pre in pres)


def test_weightmask_dag_wires_exposure_and_tile_stages(tmp_path, resolve_dag):
    """exposure_masking=weightmask wires exp_weightmask and downstream jobs."""
    wm_yaml = tmp_path / "wm_override.yml"
    wm_yaml.write_text("streak_masking:\n  enable: true\n")
    flat_dir = tmp_path / "flats"
    flat_dir.mkdir()

    campaign = Campaign(tmp_path / "wm", "data", "psfex")
    campaign.config["exposure_masking"] = "weightmask"
    campaign.config["weightmask_config"] = str(wm_yaml)
    campaign.config["weightmask_flat_dir"] = str(flat_dir)
    campaign.write_config()

    with resolve_dag(campaign) as dag:
        assert "exp_weightmask" in dag.rule_names
        wm_jobs = dag.jobs_for("exp_weightmask")
        assert {j.wildcards.exp for j in wm_jobs} == set(campaign.exposures)

        for job in wm_jobs:
            exp = job.wildcards.exp
            assert any(
                f"/exp/{exp[:2]}/{exp}/manifests/exp_split.json" in str(p)
                for p in job.input
            )
            pre_lines = set(job.params.pre.splitlines())
            assert f"export SP_WEIGHTMASK_CONFIG='{wm_yaml}'" in pre_lines
            # Unset weightmask_streaks exports empty string so YAML wins.
            assert "export SP_WEIGHTMASK_STREAKS=''" in pre_lines
            assert "export SP_WEIGHTMASK_PRESERVE_SURVEY='True'" in pre_lines
            assert f"export SP_WEIGHTMASK_FLAT_DIR='{flat_dir}'" in pre_lines
            assert (
                'shapepipe_run -c "$SP_CONFIG/config_exp_Wm.ini"'
                in job.shellcmd
            )

        for job in dag.jobs_for("exp_psf"):
            exp = job.wildcards.exp
            assert any(
                f"/exp/{exp[:2]}/{exp}/manifests/exp_weightmask.json" in str(p)
                for p in job.input
            )
            assert (
                "export SP_EXP_MASK_SUBDIR='run_sp_exp_Wm/weightmask_runner'"
                in job.params.pre.splitlines()
            )

        for job in dag.jobs_for("tile_vignets"):
            assert (
                "export SP_EXP_MASK_RUNNER='weightmask_runner'"
                in job.params.pre.splitlines()
            )
            assert job.params.weight_source == "exposure_weight"

        for job in dag.jobs_for("tile_ngmix"):
            assert (
                "export SP_NGMIX_WEIGHT_SOURCE='exposure_weight'"
                in job.params.pre.splitlines()
            )

        for job in dag.jobs_for("exp_maps"):
            assert (
                "--flag-dir "
                f"'{job.params.exp_dir}/output/run_sp_exp_Wm/weightmask_runner/output'"
                in job.shellcmd
            )


@pytest.mark.parametrize(
    ("cfg_val", "expected_export"),
    [(True, "True"), (False, "False")],
)
def test_weightmask_streaks_explicit_override_exports_bool(
    tmp_path, resolve_dag, cfg_val, expected_export
):
    """Explicit weightmask_streaks exports True/False to override YAML."""
    campaign = Campaign(tmp_path / f"streaks-{cfg_val}", "data", "psfex")
    campaign.config["exposure_masking"] = "weightmask"
    campaign.config["weightmask_streaks"] = cfg_val
    campaign.write_config()

    with resolve_dag(campaign) as dag:
        for job in dag.jobs_for("exp_weightmask"):
            assert (
                f"export SP_WEIGHTMASK_STREAKS='{expected_export}'"
                in job.params.pre.splitlines()
            )


def test_weightmask_validation_errors_at_parse_time(tmp_path, resolve_dag):
    """Invalid mode, missing config, or missing flat dir fail."""
    bad_mode = Campaign(tmp_path / "bad-mode", "data", "psfex")
    bad_mode.config["exposure_masking"] = "bogus"
    bad_mode.write_config()
    with pytest.raises(
        WorkflowError, match=r"Invalid exposure_masking='bogus'"
    ):
        with resolve_dag(bad_mode):
            pass

    missing_cfg = Campaign(tmp_path / "missing-cfg", "data", "psfex")
    missing_cfg.config["exposure_masking"] = "weightmask"
    missing_cfg.config["weightmask_config"] = str(tmp_path / "nope.yml")
    missing_cfg.write_config()
    with pytest.raises(WorkflowError, match=r"Invalid weightmask_config"):
        with resolve_dag(missing_cfg):
            pass

    missing_flat = Campaign(tmp_path / "missing-flat", "data", "psfex")
    missing_flat.config["exposure_masking"] = "weightmask"
    missing_flat.config["weightmask_flat_dir"] = str(tmp_path / "no-flats")
    missing_flat.write_config()
    with pytest.raises(WorkflowError, match=r"Invalid weightmask_flat_dir"):
        with resolve_dag(missing_flat):
            pass

    bad_ws = Campaign(tmp_path / "bad-ws", "data", "psfex")
    bad_ws.config["ngmix_weight_source"] = "bogus"
    bad_ws.write_config()
    with pytest.raises(
        WorkflowError, match=r"Invalid ngmix_weight_source='bogus'"
    ):
        with resolve_dag(bad_ws):
            pass


def test_ngmix_weight_source_explicit_overrides(tmp_path, resolve_dag):
    """ngmix_weight_source overrides the mode default on both data and sims."""
    wm_bkg = Campaign(tmp_path / "wm-bkg", "data", "psfex")
    wm_bkg.config["exposure_masking"] = "weightmask"
    wm_bkg.config["ngmix_weight_source"] = "bkg_rms"
    wm_bkg.write_config()
    with resolve_dag(wm_bkg) as dag:
        for job in dag.jobs_for("tile_ngmix"):
            assert (
                "export SP_NGMIX_WEIGHT_SOURCE='bkg_rms'"
                in job.params.pre.splitlines()
            )
        for job in dag.jobs_for("tile_vignets"):
            assert job.params.weight_source == "bkg_rms"

    sims_ew = Campaign(tmp_path / "sims-ew", "image_sims", "fake")
    sims_ew.config["ngmix_weight_source"] = "exposure_weight"
    sims_ew.write_config()
    with resolve_dag(sims_ew) as dag:
        for job in dag.jobs_for("tile_ngmix"):
            assert (
                "export SP_NGMIX_WEIGHT_SOURCE='exposure_weight'"
                in job.params.pre.splitlines()
            )
        for job in dag.jobs_for("tile_vignets"):
            assert job.params.weight_source == "exposure_weight"


INHERITED_WM_ENV = {
    f"{prefix}{name}": value
    for prefix in ("", "APPTAINERENV_", "SINGULARITYENV_")
    for name, value in (
        ("SP_EXP_MASK_SUBDIR", "run_sp_exp_Wm/weightmask_runner"),
        ("SP_EXP_MASK_RUNNER", "weightmask_runner"),
        ("SP_WEIGHTMASK_CONFIG", "/tmp/wm.yml"),
        ("SP_WEIGHTMASK_STREAKS", "True"),
        ("SP_WEIGHTMASK_PRESERVE_SURVEY", "False"),
        ("SP_WEIGHTMASK_FLAT_DIR", "/tmp/flats"),
        ("SP_NGMIX_WEIGHT_SOURCE", "exposure_weight"),
    )
}


def test_survey_strips_inherited_weightmask_env_vars(tmp_path, resolve_dag):
    """Inherited SP_EXP_MASK_* / SP_WEIGHTMASK_* vars are stripped on parse."""
    clean = Campaign(tmp_path / "clean", "data", "psfex")
    clean.config["exposure_masking"] = "survey"
    clean.write_config()
    dirty = Campaign(tmp_path / "dirty", "data", "psfex")
    dirty.config["exposure_masking"] = "survey"
    dirty.write_config()
    with resolve_dag(clean) as dag:
        clean_jobs = _jobs(dag, clean)

    with resolve_dag(dirty, launch_env=INHERITED_WM_ENV) as dag:
        leaked = sorted(set(INHERITED_WM_ENV) & set(os.environ))
        dirty_jobs = _jobs(dag, dirty)

    assert leaked == []
    assert dirty_jobs == clean_jobs


def test_weightmask_exp_maps_reclaimed_when_wm_output_missing(
    tmp_path, resolve_dag
):
    """Missing weightmask output marks exposure reclaimed, no raw backfill."""
    campaign = Campaign(tmp_path / "reclaimed", "data", "psfex")
    campaign.config["exposure_masking"] = "weightmask"
    campaign.write_config()

    for exp in campaign.exposures:
        persist = campaign.persist_manifest(exp)
        persist.parent.mkdir(parents=True)
        persist.write_text("{}")
        store = campaign.run_dir / "exp" / exp[:2] / exp
        # split_exp exists, but weightmask output is gone (reclaimed).
        (store / "output/run_sp_exp_Sp/split_exp_runner/output").mkdir(
            parents=True
        )
        (store / "manifests").mkdir()
        (store / "manifests/exp_psf.json").write_text("{}")

    with pytest.raises(
        (WorkflowError, ValueError),
        match=r"cannot be backfilled from raw survey \.flag\.fits\.fz",
    ) as err:
        with resolve_dag(campaign):
            pass
    assert "--flag-mef" not in str(err.value)
    assert "--flag-dir" in str(err.value)
