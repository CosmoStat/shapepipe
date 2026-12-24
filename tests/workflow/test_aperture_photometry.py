"""Photometry of every row on its own images is a stage of its own, which reads the
tile's finished catalogue."""

from tests.workflow.harness import Campaign


def test_it_reads_the_catalogue_and_its_columns_are_merged(tmp_path, resolve_dag):
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    with resolve_dag(campaign) as dag:
        assert "tile_aperture" not in dag.declared_rule_names
    for band_dir in (tmp_path / "bands", tmp_path / "hsc"):
        band_dir.mkdir()
    campaign.config["tractor"] = {
        "bands": "u,g,r,i,z", "band_dirs": [str(tmp_path / d) for d in ("bands", "hsc")]}
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        merge, = dag.jobs_for("final_cat_merge")
        assert "final_cat_aperture.param" in merge.shellcmd
        jobs = dag.jobs_for("tile_aperture")
        assert len(jobs) == len(campaign.tiles)
        for job in jobs:
            assert list(job.input) == [str(campaign.final_cat(job.wildcards.tile))]
            assert f"export SP_APERTURE_BAND_DIRS='{tmp_path}/bands,{tmp_path}/hsc'" in job.shellcmd
        for job in dag.jobs_for("clean_tile"):
            assert any("aperture_phot-" in str(path) for path in job.input)

