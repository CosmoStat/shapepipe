"""``psf_galaxies_held_out`` reaches the exposures' and the tiles' PSF stages."""

import pytest
from snakemake.exceptions import WorkflowError

from shapepipe.pipeline.config import CustomParser
from tests.workflow.harness import REPO, Campaign

EXPORT = "export SP_PSF_GALAXIES_HELD_OUT='True'"


@pytest.mark.parametrize("prior, exposure_ini", [
    ("joint_stars", "config_exp_psfex.ini"),
    ("stack5", "config_exp_jax_psf.ini"),
])
def test_every_psf_reader_takes_the_switch(
        tmp_path, resolve_dag, monkeypatch, prior, exposure_ini):
    """The star catalogue is written by exp_psf, the galaxies' PSF by
    tile_vignets, and tile_ngmix evaluates it for its own stamps: they get the
    export, no other stage, and their inis read it."""
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    campaign.config.update(psfex_reg_prior=prior, psf_galaxies_held_out=True)
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        exporting = {job.rule.name for job in dag.jobs
                     if EXPORT in (getattr(job.params, "pre", None) or "")}
        assert exporting == {"exp_psf", "tile_vignets", "tile_ngmix"}
        assert exposure_ini in dag.jobs_for("exp_psf")[0].shellcmd
    monkeypatch.setenv("SP_PSF_GALAXIES_HELD_OUT", "True")
    for ini in (exposure_ini, "config_tile_PiViVi_psfex.ini"):
        parser = CustomParser()
        parser.read(REPO / "workflow" / "config" / "cfis" / ini)
        assert parser.getexpandedboolean("PSFEX_INTERP_RUNNER", "GALAXIES_HELD_OUT")
    monkeypatch.setenv("SP_PSF", "psfex")
    parser = CustomParser()
    parser.read(REPO / "workflow/config/cfis/config_tile_Ng_per_image.ini")
    assert parser.getexpandedboolean("NGMIX_RUNNER", "GALAXIES_HELD_OUT")


def test_simulated_true_psf_refuses_the_switch(tmp_path, resolve_dag):
    campaign = Campaign(tmp_path / "campaign", "image_sims", "fake")
    campaign.config["psf_galaxies_held_out"] = True
    campaign.write_config()
    with pytest.raises(WorkflowError, match="psf_galaxies_held_out: true has no meaning"):
        with resolve_dag(campaign):
            pytest.fail("the switch must be refused at parse time")
