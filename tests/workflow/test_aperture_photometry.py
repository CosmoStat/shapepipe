"""Photometry of every row on its own images is a stage of its own, which reads the
tile's finished catalogue."""

import pytest
from snakemake.exceptions import WorkflowError

from tests.workflow.harness import Campaign

APERTURE = {"band_dirs": ["/bands", "/hsc"], "bands": "u,g,r,i,z",
            "dust_map": "/dust.fits", "bundle": "/frostz.npz"}


def test_it_reads_the_catalogue_and_its_columns_are_merged(tmp_path, resolve_dag):
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    with resolve_dag(campaign) as dag:
        assert "tile_aperture" not in dag.declared_rule_names
    campaign.config["aperture_photometry"] = APERTURE
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        merge, = dag.jobs_for("final_cat_merge")
        assert "final_cat_aperture.param" in merge.shellcmd
        jobs = dag.jobs_for("tile_aperture")
        assert len(jobs) == len(campaign.tiles)
        for job in jobs:
            assert list(job.input) == [str(campaign.final_cat(job.wildcards.tile))]
            assert "export SP_APERTURE_BAND_DIRS='/bands,/hsc'" in job.shellcmd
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
