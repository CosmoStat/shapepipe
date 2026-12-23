"""The example run configs plan the pipeline they describe."""

import re

import pytest

from shapepipe.modules.ngmix_package.ngmix import WEIGHT_SOURCE
from tests.workflow.harness import EXAMPLES, Campaign


def _plan(campaign, resolve_dag):
    """Rules, tile_ngmix's and exp_psf's prologues, and the merge's shell."""
    with resolve_dag(campaign) as dag:
        return (
            dag.rule_names,
            dag.jobs_for("tile_ngmix")[0].params.pre,
            dag.jobs_for("exp_psf")[0].params.pre,
            dag.jobs_for("final_cat_merge")[0].shellcmd,
        )


@pytest.mark.parametrize("example, input_type, psf_model", [
    (None, "data", "psfex"),
    ("image_sims", "image_sims", "fake"),
])
def test_default_detects_and_fits_the_same_on_data_and_sims(
        tmp_path, resolve_dag, example, input_type, psf_model):
    """A name and a tile list are enough: no external catalogue, detection on
    each metacal image and numba fits, for data and simulations alike."""
    campaign = Campaign(tmp_path / "campaign", input_type, psf_model)
    if example:
        campaign.apply_example(example)
    rules, ngmix, _, merge = _plan(campaign, resolve_dag)
    assert "tile_get_catalogue" not in rules
    assert not {"tile_tractor", "tile_frostz"} & rules
    assert "export SP_NGMIX_BACKEND='numba'" in ngmix
    assert "export SP_PER_IMAGE_DETECTION='True'" in ngmix
    assert "export SP_METACAL_NOISE='fusion'" in ngmix
    assert "final_cat_native.param" in merge
    assert "final_cat_per_image.param" in merge


def test_only_the_pixel_weights_differ_between_data_and_sims_shape_fits(
        tmp_path, resolve_dag):
    """What README.md ("Image simulations") and config.yaml state: of the
    options tile_ngmix is given by default, the weight source alone differs."""
    options = {}
    for input_type, psf_model in (("data", "psfex"), ("image_sims", "fake")):
        campaign = Campaign(tmp_path / input_type, input_type, psf_model)
        _, ngmix, _, _ = _plan(campaign, resolve_dag)
        options[input_type] = dict(re.findall(
            r"^export (SP_(?:NGMIX|METACAL|PER_IMAGE|BLEND|DEFECT|SEED|SINGLE|HSC)"
            r"\w*)='(.*)'$", ngmix, re.MULTILINE))
    data, sims = options["data"], options["image_sims"]
    assert data.pop("SP_NGMIX_WEIGHT_SOURCE") == "exposure_weight"
    assert data == sims
    # Unset, the module takes its own default.
    assert WEIGHT_SOURCE == "bkg_rms"


def test_self_contained_adds_photometry_and_photoz(tmp_path, resolve_dag):
    """The default's detection and fits, with Tractor and frostz in the
    final catalogue."""
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    gaia = tmp_path / "stars.npz"
    gaia.touch()
    campaign.apply_example("self_contained", gaia_star_cat=str(gaia))
    rules, ngmix, _, merge = _plan(campaign, resolve_dag)
    assert "tile_get_catalogue" not in rules
    assert "tile_tractor" in rules
    assert "export SP_NGMIX_BACKEND='numba'" in ngmix
    assert "export SP_PER_IMAGE_DETECTION='True'" in ngmix
    for name in ("native", "per_image", "tractor", "frostz"):
        assert f"final_cat_{name}.param" in merge


def test_catalogue_joined_measures_the_tile_detections_with_stock_ngmix(
        tmp_path, resolve_dag):
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    campaign.apply_example("catalogue_joined")
    rules, ngmix, _, merge = _plan(campaign, resolve_dag)
    assert "tile_get_catalogue" in rules
    assert "SP_NGMIX_BACKEND" not in ngmix
    assert "SP_PER_IMAGE_DETECTION" not in ngmix
    assert "SP_SINGLE_EPOCH_DIR" in ngmix
    assert "final_cat_native.param" not in merge


def test_release_candidate_psf_settings_reach_the_psf_fit(
        tmp_path, resolve_dag):
    """v2.1.0-rc.2: PSFEx with joint_stars, 10% of each CCD's stars held out,
    Gaia-vetted star selection and the count-aware reserve gate."""
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    gaia = campaign.config["gaia_binary_cat"]
    campaign.apply_example("release_v2.1.0-rc.2", gaia_binary_cat=gaia)
    rules, ngmix, psf, _ = _plan(campaign, resolve_dag)
    assert "tile_get_catalogue" in rules
    for line in (
        "export SP_PSFEX_REG_PRIOR='joint_stars'",
        "export SP_STAR_SELECTION='star_selection_hsm_gaia_90'",
        "export SP_STAR_TRAIN_RATIO='90'",
        "export SP_STAR_TEST_RATIO='10'",
        f"export SP_GAIA_BINARY_CAT='{gaia}'",
        "export SP_PSF_RESERVE_REF_N='12'",
    ):
        assert line in psf.split("\n")
    assert "SP_PER_IMAGE_DETECTION" not in ngmix


@pytest.mark.parametrize("sims", [False, True])
def test_release_candidate_psf_settings_run_under_the_default_detection(
        tmp_path, resolve_dag, sims):
    """The same PSF settings plan with self-contained detection, on data and
    on simulations that contain stars."""
    campaign = Campaign(
        tmp_path / "campaign", "image_sims" if sims else "data", "psfex")
    masks = campaign.root / "masks"
    campaign.config["inputs"] = {"masks": str(masks)}
    campaign.config.update(
        psfex_reg_prior="joint_stars",
        psf_star_selection="star_selection_hsm_gaia_90",
        psf_reserve_ref_n=12,
    )
    campaign.write_config()
    rules, ngmix, psf, _ = _plan(campaign, resolve_dag)
    assert "export SP_PSFEX_REG_PRIOR='joint_stars'" in psf
    assert "export SP_STAR_TEST_RATIO='10'" in psf
    assert "export SP_PER_IMAGE_DETECTION='True'" in ngmix


def test_every_example_is_tested():
    assert {p.stem for p in EXAMPLES.glob("*.yaml")} == {
        "self_contained", "catalogue_joined", "release_v2.1.0-rc.2",
        "image_sims"}
