"""The example run configs plan the pipeline they describe."""

import re

import pytest

from tests.workflow.harness import EXAMPLES, Campaign

def _plan(campaign, resolve_dag):
    """Rules, tile_ngmix's shell, and the merge's shell."""
    with resolve_dag(campaign) as dag:
        return (
            dag.rule_names,
            dag.jobs_for("tile_ngmix")[0].shellcmd,
            dag.jobs_for("final_cat_merge")[0].shellcmd,
        )


@pytest.mark.parametrize("example, input_type, psf_model", [
    (None, "data", "fitted"),
    ("image_sims", "image_sims", "fake"),
])
def test_default_detects_and_fits_the_same_on_data_and_sims(
        tmp_path, resolve_dag, example, input_type, psf_model):
    """A name and a tile list are enough: no external catalogue, detection on
    each metacal image, for data and simulations alike."""
    campaign = Campaign(tmp_path / "campaign", input_type, psf_model)
    if example:
        extra = ({"psf_dict": str(campaign.root / "psf_dict.pickle")}
                 if psf_model == "fake" else {})
        campaign.apply_example(example, **extra)
    with resolve_dag(campaign) as dag:
        ph_pre = dag.jobs_for("tile_photometry")[0].params.pre
        ngmix = dag.jobs_for("tile_ngmix")[0].shellcmd
        merge = dag.jobs_for("final_cat_merge")[0].shellcmd
    assert "SP_BANDS" not in ph_pre
    assert "config_tile_Ng.ini" in ngmix
    assert "final_cat_per_image.param" in merge


def test_data_and_sims_shape_fits_share_the_same_default_options(
        tmp_path, resolve_dag):
    """Default data and default image_sims export identical tile_ngmix options,
    including exposure_weight; setting exposure_masking: survey switches to bkg_rms."""
    options = {}
    for input_type, psf_model in (("data", "fitted"), ("image_sims", "fitted")):
        campaign = Campaign(tmp_path / input_type, input_type, psf_model)
        _, ngmix, _ = _plan(campaign, resolve_dag)
        options[input_type] = dict(re.findall(
            r"^export (SP_(?:NGMIX|METACAL|PER_IMAGE|BLEND|DEFECT|SEED|SINGLE|HSC)"
            r"\w*)='(.*)'$", ngmix, re.MULTILINE))
    assert options["data"] == options["image_sims"]
    assert options["data"]["SP_NGMIX_WEIGHT_SOURCE"] == "exposure_weight"

    skills = Campaign(tmp_path / "skills", "image_sims", "fake")
    skills.apply_example("image_sims", psf_dict=str(skills.root / "psf_dict.pickle"))
    _, ngmix, _ = _plan(skills, resolve_dag)
    skills_opts = dict(re.findall(
        r"^export (SP_(?:NGMIX|METACAL|PER_IMAGE|BLEND|DEFECT|SEED|SINGLE|HSC)"
        r"\w*)='(.*)'$", ngmix, re.MULTILINE))
    assert skills_opts.pop("SP_NGMIX_WEIGHT_SOURCE") == "bkg_rms"
    data_without_weight = dict(options["data"])
    data_without_weight.pop("SP_NGMIX_WEIGHT_SOURCE")
    assert data_without_weight == skills_opts


def test_a_name_and_a_tile_list_give_the_five_band_survey(tmp_path, resolve_dag):
    """Photometry, photo-z, shapes in r and z, and photometry on each image."""
    campaign = Campaign(tmp_path / "campaign", "data", "fitted")
    del campaign.config["photometry"], campaign.config["gaia_binary_cat"]
    campaign.apply_example("self_contained")
    # What `sp stream` writes into the config of a shard.
    campaign.config["photometry"] = {"bands": "u,g,r,i,z"}
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        rules = dag.rule_names
        tiles = campaign.root / "inputs" / campaign.name / "tiles"
        ph = dag.jobs_for("tile_photometry")[0].params.pre
        ngmix = dag.jobs_for("tile_ngmix")[0].params.pre
        make_cat = dag.jobs_for("tile_make_cat")[0].params.pre
        psf = dag.jobs_for("exp_psf")[0].params.pre
        merge = dag.jobs_for("final_cat_merge")[0].shellcmd
    assert "tile_photometry" in rules
    assert "export SP_PHOTOZ_WEIGHTS=" in make_cat
    assert "export SP_BANDS='u,g,r,i,z'" in ph
    assert f"export SP_HSC_Z_DIR='{tiles}'" in ph
    assert f"export SP_HSC_Z_DIR='{tiles}'" in ngmix
    assert re.search(r"^export SP_UNFITTED_MAP='.*_n8\.hsp'$", ph, re.MULTILINE)
    assert "export SP_PSFEX_REG_PRIOR='stack5'" in psf
    assert f"export SP_GAIA_COLOUR_CAT='{campaign.root}/inputs/aux/gaia_dr3_unions.h5'" in psf
    for name in ("hsc", "hsc_z", "per_image", "colour", "tractor", "frostz", "aperture"):
        assert f"final_cat_{name}.param" in merge


def test_every_example_is_tested():
    assert {p.stem for p in EXAMPLES.glob("*.yaml")} == {
        "self_contained", "image_sims"}
