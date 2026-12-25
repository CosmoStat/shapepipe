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
        campaign.apply_example(example)
    with resolve_dag(campaign) as dag:
        ph_pre = dag.jobs_for("tile_photometry")[0].params.pre
        ngmix = dag.jobs_for("tile_ngmix")[0].shellcmd
        merge = dag.jobs_for("final_cat_merge")[0].shellcmd
    assert "SP_TRACTOR_BANDS" not in ph_pre
    assert "config_tile_Ng.ini" in ngmix
    assert "final_cat_per_image.param" in merge


def test_only_the_pixel_weights_differ_between_data_and_sims_shape_fits(
        tmp_path, resolve_dag):
    """What README.md ("Image simulations") and config.yaml state: of the
    options tile_ngmix is given by default, the weight source alone differs."""
    options = {}
    for input_type, psf_model in (("data", "fitted"), ("image_sims", "fake")):
        campaign = Campaign(tmp_path / input_type, input_type, psf_model)
        _, ngmix, _ = _plan(campaign, resolve_dag)
        options[input_type] = dict(re.findall(
            r"^export (SP_(?:NGMIX|METACAL|PER_IMAGE|BLEND|DEFECT|SEED|SINGLE|HSC)"
            r"\w*)='(.*)'$", ngmix, re.MULTILINE))
    data, sims = options["data"], options["image_sims"]
    assert data.pop("SP_NGMIX_WEIGHT_SOURCE") == "exposure_weight"
    assert sims.pop("SP_NGMIX_WEIGHT_SOURCE") == "bkg_rms"
    assert data == sims


def test_a_name_and_a_tile_list_give_the_five_band_survey(tmp_path, resolve_dag):
    """Photometry, photo-z, shapes in r and z, and photometry on each image."""
    campaign = Campaign(tmp_path / "campaign", "data", "fitted")
    del campaign.config["tractor"], campaign.config["gaia_binary_cat"]
    campaign.apply_example("self_contained")
    # What `sp stream` writes into the config of a shard.
    campaign.config["tractor"] = {"bands": "u,g,r,i,z"}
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
    assert "export SP_FROSTZ_BUNDLE=" in make_cat
    assert "export SP_TRACTOR_BANDS='u,g,r,i,z'" in ph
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
