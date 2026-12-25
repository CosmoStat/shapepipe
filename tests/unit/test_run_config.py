"""``workflow/scripts/run_config.py``: config.yaml's own keys < those of the input type <
those of the machine < the run config, with $variables expanded across all of them;
`run:` as a required key; and every path expanding fully or being reported.

`run:` names the campaign's merged catalogues (``final_cat_<run>.hdf5``,
``full_starcat_<run>.hdf5``), so a run config whose paths never mention
``$run`` is refused too.

Container-free: run_config.py needs only PyYAML.
"""

import importlib.util
import re
from pathlib import Path

import pytest

yaml = pytest.importorskip("yaml")

REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIG_YAML = REPO_ROOT / "workflow" / "config.yaml"

_spec = importlib.util.spec_from_file_location(
    "_run_config", REPO_ROOT / "workflow" / "scripts" / "run_config.py")
run_config = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(run_config)

BASE = {
    "input_type": "data", "run": None, "tile_list": None, "machine": None,
    "psf_model": "fitted", "psf_dict": None, "exposure_masking": "survey",
    "inputs": {"tiles": None, "exposures": None},
    "outputs": {"run_dir": "/scratch/$run", "products_dir": "$base_dir/out/$run"},
    "input_types": {
        "data": {"exposure_masking": "weightmask",
                 "inputs": {"tiles": "$base_dir/tiles", "exposures": "$base_dir/exp"}},
        "image_sims": {"psf_model": "fake", "psf_dict": "$base_dir/$run.pkl"},
    },
    "machines": {"m": {"base_dir": "/base/$USER", "exposure_masking": "machine's"},
                 "n": {"base_dir": "/n"}},
}


def _resolve(tmp_path, over):
    base_path = tmp_path / "config.yaml"
    base_path.write_text(yaml.safe_dump(BASE))
    run_path = tmp_path / "run.yaml"
    run_path.write_text(yaml.safe_dump(
        {"run": "r1", "tile_list": "/tiles.txt", "machine": "n", **over}))
    return run_config.load(str(base_path), str(run_path))


def test_each_layer_is_over_the_last(tmp_path):
    assert _resolve(tmp_path, {"input_type": "image_sims"})["exposure_masking"] == "survey"
    assert _resolve(tmp_path, {})["exposure_masking"] == "weightmask"
    assert _resolve(tmp_path, {"machine": "m"})["exposure_masking"] == "machine's"
    assert _resolve(tmp_path, {"machine": "m", "exposure_masking": "x"})["exposure_masking"] == "x"


def test_the_input_types_values_expand(tmp_path):
    assert _resolve(tmp_path, {"input_type": "image_sims"})["psf_dict"] == "/n/r1.pkl"


def test_a_machine_of_the_run_configs_own(tmp_path):
    """Needs no entry in config.yaml."""
    config = _resolve(tmp_path, {"machine": "new", "base_dir": "/new"})
    assert config["outputs"]["products_dir"] == "/new/out/r1"
    assert run_config.unresolved(config) == []
    assert "outputs.products_dir" in run_config.unresolved(_resolve(tmp_path, {"machine": "new"}))


def test_dicts_merge_per_subkey_and_expand(tmp_path):
    config = _resolve(tmp_path, {
        "run": "r2", "inputs": {"exposures": "$base_dir/own_exp"}})
    assert config["inputs"] == {"tiles": "/n/tiles", "exposures": "/n/own_exp"}
    assert config["outputs"]["run_dir"] == "/scratch/r2"
    assert run_config.unresolved(config) == []


def test_a_key_config_yaml_does_not_name_stops_the_run(tmp_path):
    """Unless the run config uses it as a $variable of its own."""
    config = _resolve(tmp_path, {
        "disk": "/big", "outputs": {"run_dir": "$disk/run"}})
    assert config["outputs"]["run_dir"] == "/big/run"
    assert "disk" not in config
    with pytest.raises(SystemExit, match="sets inputs.exposure, psf_modle, which"):
        _resolve(tmp_path, {"psf_modle": "fake", "inputs": {"exposure": "/e"}})


@pytest.mark.parametrize("key, value", [
    ("inputs", {"catalogues": "/path"}), ("tractor", {"sky": True}),
    ("frostz", {"n_workers": 4})])
def test_a_nested_key_that_config_yaml_only_mentions_stops_the_run(key, value):
    with pytest.raises(SystemExit, match=f"sets {key}\\."):
        run_config.load(CONFIG_YAML, {"run": "r", "machine": "candide", key: value})


def test_a_key_without_a_value_is_unset():
    config = run_config.load(CONFIG_YAML, {"run": "r", "machine": "candide"})
    assert "psf_dict" not in config and "container" not in config
    assert set(config["inputs"]) == {"tiles", "exposures", "flats", "aux", "masks"}
    sim = run_config.load(CONFIG_YAML, {"run": "r", "machine": "candide", "input_type": "image_sims"})
    assert "flats" not in sim["inputs"]


def test_every_key_the_workflow_reads_is_one_a_run_may_set():
    """A key read by the code and unnamed in config.yaml would be refused."""
    workflow = CONFIG_YAML.parent
    files = [workflow / "Snakefile", *workflow.glob("rules/*.smk"), *workflow.glob("scripts/*.py")]
    read = {key for f in files for key in re.findall(
        r"""\b(?:config|cfg)(?:\.get\(|\[)\s*["'](\w+)["']""", f.read_text())}
    assert "psf_model" in read
    assert run_config.unknown_keys(
        run_config.listed(run_config.read(CONFIG_YAML)), dict.fromkeys(read)) == []


def test_a_name_that_nothing_sets_is_reported(tmp_path):
    for key, over in (
            ("outputs.run_dir", {"outputs": {"run_dir": "$nowhere/x"}}),
            ("run", {"run": "$nope"}), ("psf_dict", {"psf_dict": "/c/$nope.sif"}),
            ("tile_list", {"tile_list": None}), ("run", {"run": None})):
        assert key in run_config.unresolved(_resolve(tmp_path, over))


def test_shorthands_nest_and_run_is_written_back(tmp_path):
    """Top-level scalars are variables, ${name} delimits, nesting resolves."""
    cfg = _resolve(tmp_path, {
        "shear": "1p2z", "grid": "grid_2", "run": "${shear}_${grid}",
        "base_dir": "/b/$run", "outputs": {"run_dir": "/o/$run/scratch"}})
    assert cfg["run"] == "1p2z_grid_2"
    assert cfg["outputs"] == {"run_dir": "/o/1p2z_grid_2/scratch",
                              "products_dir": "/b/1p2z_grid_2/out/1p2z_grid_2"}
    assert run_config.unresolved(cfg) == []


def load(**over):
    """A three-line run on Candide, with `over`."""
    return run_config.load(CONFIG_YAML, {
        "run": "r", "tile_list": "/tiles.txt", "machine": "candide", **over})


ROOT = "/n23data1/someone/unions-pipeline"


@pytest.fixture(autouse=True)
def someone(monkeypatch):
    for name in ("LOGNAME", "USER"):
        monkeypatch.setenv(name, "someone")


def test_three_lines_are_a_whole_run():
    """Under whoever runs, on every machine."""
    for machine in run_config.read(CONFIG_YAML)["machines"]:
        cfg = load(machine=machine)
        assert run_config.unresolved(cfg) == []
        assert "cdaley" not in str(cfg)
    cfg = load()
    assert cfg["outputs"] == {"run_dir": f"{ROOT}/work/r", "products_dir": f"{ROOT}/runs/r"}
    assert cfg["tractor"] == {
        "bands": "u,g,r,i,z/z2", "band_dirs": [f"{ROOT}/inputs/tiles"],
        "dust_map": f"{ROOT}/inputs/aux/sfd_ebv.fits"}
    assert run_config.band_choices(cfg) == ["u,g,r,i,z,z2", "u,g,r,i,z", "u,g,r,i,z2"]
    assert run_config.photoz_bundle(cfg) == f"{ROOT}/inputs/aux/{run_config.FROSTZ_BUNDLE}"
    assert run_config.aperture_photometry(cfg)
    assert cfg["hsc_z_dir"] == f"{ROOT}/inputs/tiles"
    assert cfg["gaia_binary_cat"] == f"{ROOT}/inputs/aux/gaia_dr4_unions.h5"


@pytest.mark.parametrize("over, photoz, aperture, joint", [
    ({"tractor": {"bands": None}}, False, False, False),
    ({"frostz": {"bundle": ""}}, False, False, True),
    ({"aperture_photometry": False, "hsc_z_dir": ""}, True, False, False),
    ({"ngmix_backend": "jax"}, True, True, True),
    ({"input_type": "image_sims", "tractor": {"bands": "u,r"}}, False, False, False),
    ({"input_type": "image_sims", "tractor": {"bands": "u,r"}, "hsc_z_dir": "/z",
      "frostz": {"bundle": "/b.npz"}}, True, True, True),
])
def test_what_a_run_computes_follows_its_bands(over, photoz, aperture, joint):
    cfg = load(**over)
    assert bool(run_config.photoz_bundle(cfg)) is photoz
    assert run_config.aperture_photometry(cfg) is aperture
    assert bool(cfg.get("hsc_z_dir")) is joint


def test_a_list_of_paths_expands_and_reports_unknown_variables():
    cfg = load(tractor={"band_dirs": ["$base_dir/ugiz", "$nope/z2"]})
    assert cfg["tractor"]["band_dirs"] == [f"{ROOT}/ugiz", "$nope/z2"]
    assert run_config.unresolved(cfg) == ["tractor.band_dirs"]


@pytest.mark.parametrize("tractor, fetched", [
    ({"bands": None}, ["r"]),
    ({"bands": "u,g,r,i,z"}, ["u", "g", "r", "i", "z"]),
    ({"bands": ["r", "z2"]}, ["r", "z2"]),
    ({"bands": "u,r", "band_dirs": ["/elsewhere"]}, ["r"]),
])
def test_the_bands_measured_are_fetched_unless_they_are_elsewhere(tractor, fetched):
    assert run_config.fetched_bands(load(tractor=tractor)) == fetched


def test_an_unknown_band_is_refused():
    with pytest.raises(ValueError, match="unknown y; expected some of u, g"):
        run_config.photometry_bands({"tractor": {"bands": "r,y"}})
    with pytest.raises(ValueError, match="unknown y; expected some of u, g"):
        run_config.parse_bands("r,y")
    with pytest.raises(ValueError, match="unknown y; expected some of u, g"):
        run_config.candidate_bands({"tractor": {"bands": "u,r,y/z"}})


def test_parse_bands_candidate_bands_and_per_tile_fetched_bands():
    assert run_config.parse_bands("u, r, u, g") == ["u", "r", "g"]
    assert run_config.parse_bands(None) == []
    assert run_config.candidate_bands(load()) == ["u", "g", "r", "i", "z", "z2"]
    assert run_config.candidate_bands(load(tractor={"bands": "u,r"})) == ["u", "r"]
    assert run_config.candidate_bands(load(tractor={"bands": None})) == []
    assert run_config.fetched_bands(load(), "u,r") == ["u", "r"]
    assert run_config.fetched_bands(
        load(tractor={"bands": "u,g,r,i,z/z2", "band_dirs": ["/elsewhere"]}), "u,r"
    ) == ["r"]


R_ALONE = {"tractor": {"bands": None}}
SIMS = {"input_type": "image_sims", "tractor": {"bands": "g,r"}, "frostz": {"bundle": "/b.npz"}}


@pytest.mark.parametrize("over, fitted", [
    (R_ALONE, "stack5"),
    ({"tractor": {"bands": "r"}}, "stack5"),
    ({"tractor": {"bands": "g,r"}}, "stack5"),
    ({**R_ALONE, "psfex_reg_prior": "stack5_shared_optics"}, "stack5_shared_optics"),
    (SIMS, "rung2_nonaffine"),
    ({**SIMS, "gaia_colour_cat": "/c.npz"}, "stack5"),
    ({**SIMS, "gaia_colour_cat": "/c.npz", "tractor": {"bands": None}}, "rung2_nonaffine"),
    ({**SIMS, "psfex_reg_prior": "stack5_shared_optics"}, "jax_nonaffine_shared_optics"),
])
def test_a_colour_term_is_fitted_on_data_and_coloured_sims(over, fitted):
    cfg = load(**over)
    prior, why = run_config.fitted_psf_prior(cfg)
    assert prior == fitted
    assert bool(why) == (prior != cfg["psfex_reg_prior"])


@pytest.mark.parametrize("over, name", [
    (R_ALONE, "gaia_dr3_unions.h5"),
    ({"tractor": {"bands": "r"}}, "gaia_dr3_unions.h5"),
    ({"tractor": {"bands": "g,r"}}, "gaia_dr3_unions.h5"),
    ({"gaia_colour_cat": "none", "tractor": {"bands": "g,r"}}, "none"),
    ({"gaia_colour_cat": "/c.npz", "tractor": {"bands": "g,r"}}, "c.npz"),
    ({"psfex_reg_prior": "rung2_nonaffine"}, None),
])
def test_stars_have_gaias_colours_where_the_psf_has_a_colour_term(over, name):
    colours = load(**over).get("gaia_colour_cat")
    assert (colours and Path(colours).name) == name
