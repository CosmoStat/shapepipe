"""Photometry of every row on its own images is a stage of its own: added to a
finished campaign it reads the catalogues and reruns nothing."""

import pytest
from snakemake.exceptions import WorkflowError

from tests.workflow.harness import Campaign
from tests.workflow.test_resume import seed_outputs

APERTURE = {"band_dirs": ["/bands", "/hsc"], "bands": "u,g,r,i,z",
            "dust_map": "/dust.fits", "bundle": "/frostz.npz"}


def _needed(dag):
    return {job.rule.name for job in dag.workflow.dag.needrun_jobs()}


def test_a_finished_campaign_gets_it_without_a_shape(tmp_path, resolve_dag):
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    campaign.config.update(clean=False, clean_tiles=False)
    campaign.write_config()
    seed_outputs(campaign, resolve_dag)
    with resolve_dag(campaign) as dag:
        assert "tile_aperture" not in dag.declared_rule_names
    campaign.config["aperture_photometry"] = APERTURE
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        assert _needed(dag) - {"all"} == {"tile_aperture", "final_cat_merge"}
        merge, = dag.jobs_for("final_cat_merge")
        assert "final_cat_aperture.param" in merge.shellcmd
        jobs = dag.jobs_for("tile_aperture")
        assert len(jobs) == len(campaign.ready)
        for job in jobs:
            assert "export SP_APERTURE_BAND_DIRS='/bands,/hsc'" in job.shellcmd


def test_the_tile_is_cleaned_after_it(tmp_path, resolve_dag):
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    campaign.config.update(clean_tiles=True, aperture_photometry=APERTURE)
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        for job in dag.jobs_for("clean_tile"):
            assert any("aperture_phot-" in str(path) for path in job.input)


@pytest.mark.parametrize("missing", ["band_dirs", "bands", "dust_map", "bundle"])
def test_a_missing_input_is_named(tmp_path, resolve_dag, missing):
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    campaign.config["aperture_photometry"] = {
        k: v for k, v in APERTURE.items() if k != missing}
    campaign.write_config()
    with pytest.raises(WorkflowError, match=rf"aperture_photometry\.{missing}"):
        with resolve_dag(campaign):
            pass
