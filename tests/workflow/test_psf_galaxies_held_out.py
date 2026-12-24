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


@pytest.mark.parametrize("prior", ["joint_stars", "stack5", "stack5_shared_optics"])
def test_no_reserve_star_selection_plans_all_stars(tmp_path, resolve_dag, prior):
    """star_selection_hsm_gaia_all exports 100/0 split ratios for STAR_FIT priors."""
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    campaign.config.update(
        psfex_reg_prior=prior,
        psf_star_selection="star_selection_hsm_gaia_all",
    )
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        psf_pre = dag.jobs_for("exp_psf")[0].params.pre
        vig_pre = dag.jobs_for("tile_vignets")[0].params.pre
    assert "export SP_STAR_SELECTION='star_selection_hsm_gaia_all'" in psf_pre
    assert "export SP_STAR_TRAIN_RATIO='100'" in psf_pre
    assert "export SP_STAR_TEST_RATIO='0'" in psf_pre
    assert "export SP_STAR_TRAIN_RATIO='100'" in vig_pre


def test_no_reserve_refuses_galaxies_held_out_and_plain_psfex(tmp_path, resolve_dag):
    campaign = Campaign(tmp_path / "c1", "data", "psfex")
    campaign.config.update(
        psfex_reg_prior="stack5",
        psf_star_selection="star_selection_hsm_gaia_all",
        psf_galaxies_held_out=True,
    )
    campaign.write_config()
    with pytest.raises(WorkflowError, match="holds no stars out"):
        with resolve_dag(campaign):
            pytest.fail("must refuse psf_galaxies_held_out with no reserve")

    campaign2 = Campaign(tmp_path / "c2", "data", "psfex")
    campaign2.config.update(
        psfex_reg_prior="fp_global",
        psf_star_selection="star_selection_hsm_gaia_all",
    )
    campaign2.write_config()
    with pytest.raises(WorkflowError, match="writes STAR_FIT"):
        with resolve_dag(campaign2):
            pytest.fail("must refuse no-reserve selection without a STAR_FIT prior")
