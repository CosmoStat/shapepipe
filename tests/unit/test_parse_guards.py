"""Parse-time refusals in the Snakefile for campaigns that would otherwise fail
late or destroy products.

Each guard is a top-level ``def`` in the Snakefile, called once at parse time.
The tests lift the ``def`` by name (as ``test_campaign_lineage.py`` does for the
path helpers), exercise it against a stub ``WorkflowError``, and check that the
Snakefile calls it on the live values.
"""

import re
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SNAKEFILE = REPO_ROOT / "workflow" / "Snakefile"


class WorkflowError(Exception):
    pass


def _lift(name):
    text = SNAKEFILE.read_text()
    m = re.search(rf"^def {name}\(.*?(?=^\S)", text, re.M | re.S)
    assert m, f"Snakefile no longer defines {name}()"
    ns = {"Path": Path, "WorkflowError": WorkflowError}
    exec(m.group(0), ns)
    return ns[name]


def _called(call):
    """The Snakefile calls ``call`` at top level (not only inside a def)."""
    return re.search(rf"^{re.escape(call)}", SNAKEFILE.read_text(), re.M)


# --- masks: every chain that queries them needs inputs.masks -------------------

@pytest.mark.parametrize(
    "input_type, psf_model, n_users",
    [("data", "fitted", 2), ("image_sims", "fitted", 0), ("image_sims", "fake", 0)],
)
def test_mask_users(input_type, psf_model, n_users):
    assert len(_lift("mask_users")(input_type, psf_model)) == n_users


def test_data_without_masks_are_refused():
    users = _lift("mask_users")("data", "fitted")
    with pytest.raises(WorkflowError) as exc:
        _lift("refuse_missing_masks")(users, None, "here")
    assert "config_exp_jax_psf.ini" in str(exc.value)


@pytest.mark.parametrize("psf_model", ["fake", "fitted"])
def test_sims_need_no_masks(psf_model):
    users = _lift("mask_users")("image_sims", psf_model)
    _lift("refuse_missing_masks")(users, None, "here")


def test_star_mask_is_the_manual_map_or_none():
    assert _lift("star_mask")(None) == "none"
    assert _lift("star_mask")("/m") == "/m/mask_ugriz_nside131072_n8.hsp"


def test_sims_share_the_masked_star_selection():
    """Sims with stars run the data star selection, whose MASK_EXT cuts need the
    column: mask_query writes zeros when the workflow exports `none`."""
    sims = REPO_ROOT / "workflow/config/cfis_image_sims"
    data = REPO_ROOT / "workflow/config/cfis"
    ini, setools = "config_exp_jax_psf.ini", "star_selection_gaia_single.setools"
    assert (sims / ini).resolve() == (data / ini).resolve()
    assert "MASK_PATHS = $SP_STAR_MASK" in (data / ini).read_text()

    def lines(path):
        return {line for line in path.read_text().splitlines() if not line.startswith("#")}

    # On data the PSF is fitted to 200 stars of a CCD at most.
    assert lines(sims / setools) ^ lines(data / setools) == {"MAX_TRAIN = 200"}
    assert "MASK_EXT == 0" in lines(data / setools)


def test_mask_guard_runs_on_the_parsed_run():
    assert _called("MASK_USERS = mask_users(INPUT_TYPE, PSF_MODEL)")
    assert _called("refuse_missing_masks(")


# --- Gaia catalogues: a named one, and a simulation's, must be on disk --------

def test_missing_gaia_catalogues_are_all_named(tmp_path):
    here = tmp_path / "stars.npz"
    here.touch()
    guard = _lift("refuse_missing_gaia_cats")
    guard("fitted", {"gaia_binary_cat": str(here)}, "here")
    with pytest.raises(WorkflowError) as exc:
        guard("fitted", {"gaia_binary_cat": "", "gaia_star_cat": "/no/such"}, "here")
    assert "gaia_binary_cat (got '') and gaia_star_cat (got '/no/such')" in str(exc.value)


def test_a_known_psf_needs_no_gaia_catalogue():
    _lift("refuse_missing_gaia_cats")("fake", {"gaia_binary_cat": ""}, "here")


def test_gaia_guard_runs_on_the_parsed_run():
    assert _called("refuse_missing_gaia_cats(")
