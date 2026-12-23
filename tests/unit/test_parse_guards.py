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


# --- MCCD: persistence and the star-catalogue merge read PSFEx products only --

def test_mccd_is_refused_naming_the_psfex_only_readers():
    guard = _lift("refuse_unpersistable_psf")
    with pytest.raises(WorkflowError) as exc:
        guard("mccd")
    msg = str(exc.value)
    assert "persist_exp.py" in msg and "merge_star_cat.py" in msg
    assert "PSFEx" in msg


@pytest.mark.parametrize("model", ["psfex", "fake"])
def test_psfex_and_fake_pass(model):
    _lift("refuse_unpersistable_psf")(model)


def test_psf_guard_runs_on_the_parsed_model():
    assert _called("refuse_unpersistable_psf(PSF_MODEL)")


# --- one root: the cleaners would reclaim the products ------------------------

@pytest.mark.parametrize("clean,clean_tiles",
                         [(True, False), (False, True), (True, True)])
def test_one_root_with_a_cleaner_is_refused(tmp_path, clean, clean_tiles):
    guard = _lift("refuse_one_root_cleaners")
    with pytest.raises(WorkflowError) as exc:
        guard(tmp_path, tmp_path, clean, clean_tiles)
    msg = str(exc.value)
    assert "clean_tile" in msg and "clean_exposure" in msg
    assert "clean: false" in msg and "clean_tiles: false" in msg


def test_one_root_is_compared_resolved(tmp_path):
    (tmp_path / "run").mkdir()
    (tmp_path / "alias").symlink_to(tmp_path / "run")
    with pytest.raises(WorkflowError):
        _lift("refuse_one_root_cleaners")(
            tmp_path / "alias", tmp_path / "run", True, False)


def test_one_root_without_cleaners_passes(tmp_path):
    _lift("refuse_one_root_cleaners")(tmp_path, tmp_path, False, False)


def test_two_roots_with_cleaners_pass(tmp_path):
    _lift("refuse_one_root_cleaners")(
        tmp_path / "products", tmp_path / "run", True, True)


def test_root_guard_runs_on_the_raw_flags():
    """The raw config flags, not CLEAN/CLEAN_TILES: those are off outside the
    compute phase, and the prepare parse should already refuse."""
    assert _called('refuse_one_root_cleaners(PRODUCTS_DIR, RUN_DIR, '
                   'flag(config.get("clean")),')


# --- masks: every chain that queries them needs inputs.masks -------------------

@pytest.mark.parametrize(
    "input_type, psf_model, n_users",
    [("data", "psfex", 2), ("data", "mccd", 2),
     ("image_sims", "psfex", 0), ("image_sims", "mccd", 0),
     ("image_sims", "fake", 0)],
)
def test_mask_users(input_type, psf_model, n_users):
    assert len(_lift("mask_users")(input_type, psf_model)) == n_users


def test_data_without_masks_are_refused():
    users = _lift("mask_users")("data", "psfex")
    with pytest.raises(WorkflowError) as exc:
        _lift("refuse_missing_masks")(users, None, "here")
    assert "config_exp_psfex.ini" in str(exc.value)


@pytest.mark.parametrize("psf_model", ["fake", "psfex"])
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
    for name in ("star_selection.setools", "config_exp_psfex.ini", "config_exp_mccd.ini"):
        assert (sims / name).resolve() == (data / name).resolve(), name
        if name.endswith(".ini"):
            assert "MASK_PATHS = $SP_STAR_MASK" in (data / name).read_text()
    assert "MASK_EXT == 0" in (data / "star_selection.setools").read_text()


def test_mask_guard_runs_on_the_parsed_run():
    assert _called("MASK_USERS = mask_users(INPUT_TYPE, PSF_MODEL)")
    assert _called("refuse_missing_masks(")


# --- Gaia binary catalogue: required when the selection vetoes binaries -----

HSM_GAIA = "star_selection_hsm_gaia"


def test_gaia_binary_cat_refused_when_unset():
    with pytest.raises(WorkflowError, match="gaia_binary_cat must name"):
        _lift("refuse_missing_gaia_binary_cat")(HSM_GAIA, "psfex", "", "here")


def test_gaia_binary_cat_refused_when_missing(tmp_path):
    with pytest.raises(WorkflowError, match="gaia_binary_cat must name"):
        _lift("refuse_missing_gaia_binary_cat")(
            HSM_GAIA, "psfex", str(tmp_path / "missing.npz"), "here"
        )


def test_gaia_binary_cat_accepted_when_present(tmp_path):
    cat = tmp_path / "gaia_binaries.npz"
    cat.write_bytes(b"placeholder")
    _lift("refuse_missing_gaia_binary_cat")(HSM_GAIA, "psfex", str(cat), "here")


def test_locus_selection_and_fake_psf_need_no_gaia_binary_cat():
    guard = _lift("refuse_missing_gaia_binary_cat")
    guard("star_selection", "psfex", "", "here")
    guard(HSM_GAIA, "fake", "", "here")


def test_gaia_binary_guard_runs_on_the_parsed_run():
    assert _called("refuse_missing_gaia_binary_cat(")
