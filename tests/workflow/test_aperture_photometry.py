"""Photometry of every row on its own images runs inside tile_make_cat and is
written directly into final_cat."""

from tests.workflow.harness import Campaign


def test_aperture_photometry_runs_in_tile_make_cat_and_merges(tmp_path, resolve_dag):
    campaign = Campaign(tmp_path / "campaign", "data", "fitted")
    with resolve_dag(campaign) as dag:
        for job in dag.jobs_for("tile_make_cat"):
            assert "SP_FROSTZ_BUNDLE" not in job.shellcmd
            assert job.threads == 1
        merge, = dag.jobs_for("final_cat_merge")
        assert "final_cat_aperture.param" not in merge.shellcmd
    for band_dir in (tmp_path / "bands", tmp_path / "hsc"):
        band_dir.mkdir()
    campaign.config["tractor"] = {
        "bands": "u,g,r,i,z", "band_dirs": [str(tmp_path / d) for d in ("bands", "hsc")]}
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        merge, = dag.jobs_for("final_cat_merge")
        assert "final_cat_aperture.param" in merge.shellcmd
        jobs = dag.jobs_for("tile_make_cat")
        assert len(jobs) == len(campaign.tiles)
        for job in jobs:
            assert job.threads == 4
            assert f"export SP_TRACTOR_BAND_DIRS='{tmp_path}/bands,{tmp_path}/hsc'" in job.shellcmd
            assert "export SP_FROSTZ_BUNDLE=" in job.shellcmd

