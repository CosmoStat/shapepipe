"""``workflow/scripts/run_config.py``: the resolver's layering (config.yaml <
input_types < machines < run config, with $variables expanded across every
layer), `run:` as a required key, and every path expanding fully or being
reported.

`run:` names the campaign's merged catalogues (``final_cat_<run>.hdf5``,
``full_starcat_<run>.hdf5``), so a run config whose paths never mention
``$run`` is refused too, and the shipped ``config.yaml`` leaves the name to
the run config.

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
    "input_type": "data",
    "run": "r1",
    "input_types": {
        "data": {"psf_model": "psfex", "exposure_masking": "weightmask"},
        "image_sims": {"psf_model": "psfex", "exposure_masking": "survey"},
    },
    "machines": {
        "m": {
            "base_dir": "/base",
            "data": {
                "tile_list": "$base_dir/$run/tiles.txt",
                "inputs": {"tiles": "$base_dir/tiles",
                           "exposures": "$base_dir/exp"},
                "outputs": {"run_dir": "/scratch/$run",
                            "index_db": "/idx/$run.sqlite"},
            },
            "image_sims": {"psf_model": "fake",
                           "inputs": {"tiles": "/sims/$run"}},
        },
    },
}


def _resolve(tmp_path, monkeypatch, over, base=BASE):
    monkeypatch.setenv("SP_PROFILE", "m")
    base_path = tmp_path / "config.yaml"
    base_path.write_text(yaml.safe_dump(base))
    run_path = tmp_path / "run.yaml"
    run_path.write_text(yaml.safe_dump(over))
    return run_config.load(str(base_path), str(run_path))


def test_input_type_table_supplies_its_defaults(tmp_path, monkeypatch):
    config = _resolve(tmp_path, monkeypatch, {})
    assert config["psf_model"] == "psfex"
    assert config["exposure_masking"] == "weightmask"


def test_machine_entry_beats_input_type_table(tmp_path, monkeypatch):
    config = _resolve(tmp_path, monkeypatch, {"input_type": "image_sims"})
    assert config["psf_model"] == "fake"
    assert config["exposure_masking"] == "survey"


def test_run_config_beats_both_tables(tmp_path, monkeypatch):
    config = _resolve(tmp_path, monkeypatch, {
        "input_type": "image_sims", "psf_model": "psfex",
        "exposure_masking": "weightmask"})
    assert config["psf_model"] == "psfex"
    assert config["exposure_masking"] == "weightmask"


def test_dicts_merge_per_subkey_and_expand(tmp_path, monkeypatch):
    config = _resolve(tmp_path, monkeypatch, {
        "run": "r2", "inputs": {"exposures": "$base_dir/own_exp"}})
    assert config["inputs"] == {"tiles": "/base/tiles",
                                "exposures": "/base/own_exp"}
    assert config["tile_list"] == "/base/r2/tiles.txt"
    assert run_config.unresolved(config) == []


def test_a_key_config_yaml_does_not_name_stops_the_run(tmp_path, monkeypatch):
    """Unless the run config uses it as a $variable of its own."""
    config = _resolve(tmp_path, monkeypatch, {
        "disk": "/big", "outputs": {"run_dir": "$disk/run"}})
    assert config["outputs"]["run_dir"] == "/big/run"
    assert "disk" not in config
    with pytest.raises(SystemExit, match="sets psf_modle, inputs.exposure, which"):
        _resolve(tmp_path, monkeypatch, {"psf_modle": "fake", "inputs": {"exposure": "/e"}})


@pytest.mark.parametrize("key, value", [
    ("inputs", {"catalogues": "/path"}), ("tractor", {"sky": True}),
    ("frostz", {"n_workers": 4}), ("machines", {"nibi": {"gpu": {}}})])
def test_a_nested_key_that_config_yaml_only_mentions_stops_the_run(key, value):
    with pytest.raises(SystemExit, match=f"sets {key}\\."):
        run_config.load(CONFIG_YAML, {"run": "r", "machine": "nibi", key: value})


def test_a_key_without_a_value_is_unset():
    config = run_config.load(CONFIG_YAML, {"run": "r", "machine": "nibi"})
    assert "frostz" not in config and "gaia_star_cat" not in config
    assert config["tractor"] == {"n_workers": 8}
    assert set(config["inputs"]) == {"tiles", "exposures", "gaia", "aux", "masks"}


def test_every_key_the_workflow_reads_is_one_a_run_may_set():
    """A key read by the code and unnamed in config.yaml would be refused."""
    workflow = CONFIG_YAML.parent
    files = [workflow / "Snakefile", *workflow.glob("rules/*.smk"), *workflow.glob("scripts/*.py")]
    read = {key for f in files for key in re.findall(
        r"""\b(?:config|cfg)(?:\.get\(|\[)\s*["'](\w+)["']""", f.read_text())}
    assert "psf_model" in read
    assert run_config.unknown_keys(
        run_config.listed(run_config.read(CONFIG_YAML)), dict.fromkeys(read)) == []


def test_input_type_table_values_expand(tmp_path, monkeypatch):
    base = dict(BASE, input_types={"data": {"psf_dict": "$base_dir/$run.pkl"}})
    config = _resolve(tmp_path, monkeypatch, {}, base=base)
    assert config["psf_dict"] == "/base/r1.pkl"


def test_unexpanded_variable_is_unresolved(tmp_path, monkeypatch):
    config = _resolve(tmp_path, monkeypatch,
                      {"outputs": {"run_dir": "$nowhere/x"}})
    assert run_config.unresolved(config) == ["outputs.run_dir"]


def test_committed_top_level_sets_no_table_key():
    """config.yaml's top level sits beneath both tables only because it sets
    none of their keys: one that did would shadow them, since the tables fill
    only what is unset."""
    config = run_config.read(CONFIG_YAML)
    table_keys = set()
    for entry in config["input_types"].values():
        table_keys |= set(entry)
    for machine in config["machines"].values():
        for input_type in config["input_types"]:
            table_keys |= set(machine.get(input_type) or {})
    assert not table_keys & set(run_config.with_values(config))


# Every other REQUIRED key, as literal paths with no `$run` in them.
LITERAL = {
    "tile_list": "/data/tiles.txt",
    "inputs": {"tiles": "/data/tiles", "exposures": "/data/exp"},
    "outputs": {"run_dir": "/scratch/run", "index_db": "/data/index.sqlite"},
}


def test_run_is_required():
    assert "run" in run_config.REQUIRED


def test_literal_paths_without_run_are_refused():
    assert run_config.unresolved(dict(LITERAL)) == ["run"]


def test_literal_paths_with_run_resolve():
    assert run_config.unresolved({**LITERAL, "run": "smk-g6"}) == []


def test_shipped_config_leaves_run_to_the_run_config(tmp_path, monkeypatch):
    monkeypatch.setenv("SP_PROFILE", "nibi")
    assert "run" not in (yaml.safe_load(CONFIG_YAML.read_text()) or {})

    no_run = tmp_path / "no_run.yaml"
    no_run.write_text(yaml.safe_dump(LITERAL))
    assert "run" in run_config.unresolved(
        run_config.load(CONFIG_YAML, no_run))

    with_run = tmp_path / "with_run.yaml"
    with_run.write_text(yaml.safe_dump({"run": "smk-test"}))
    cfg = run_config.load(CONFIG_YAML, with_run)
    assert run_config.unresolved(cfg) == []
    assert cfg["outputs"]["run_dir"].endswith("/smk-test")


def _machine_config(base_dir, **over):
    return {"run": "smk-g6", "machine": "m", "input_type": "data",
            "machines": {"m": {"base_dir": base_dir, "data": {
                "tile_list": "$base_dir/tiles.txt",
                "inputs": {"tiles": "$base_dir/tiles",
                           "exposures": "$base_dir/exp"},
                "outputs": {"run_dir": "$base_dir/run",
                            "index_db": "$base_dir/index.sqlite"}}}},
            **over}


def test_base_dir_holding_run_expands_fully():
    cfg = run_config.apply_defaults(_machine_config("/b/$run"))
    assert cfg["outputs"]["run_dir"] == "/b/smk-g6/run"
    assert run_config.unresolved(cfg) == []


def test_run_config_shorthands_nest_and_run_is_written_back():
    """Top-level scalars are variables, ${name} delimits, nesting resolves."""
    cfg = run_config.apply_defaults(_machine_config(
        "/b", shear="1p2z", grid="grid_2", run="${shear}_${grid}",
        outputs={"run_dir": "/o/$run/scratch"}))
    assert cfg["run"] == "1p2z_grid_2"
    assert cfg["outputs"]["run_dir"] == "/o/1p2z_grid_2/scratch"
    assert run_config.unresolved(cfg) == []


def test_candide_writes_under_whoever_runs(monkeypatch):
    """The candide entry's output paths are the invoking user's."""
    monkeypatch.setenv("SP_PROFILE", "candide")
    for name in ("LOGNAME", "USER"):
        monkeypatch.setenv(name, "someone")
    for input_type in ("data", "image_sims"):
        config = yaml.safe_load(CONFIG_YAML.read_text())
        cfg = run_config.apply_defaults(
            {**config, "run": "r1", "input_type": input_type})
        assert cfg["outputs"] == {
            "run_dir": "/n23data1/someone/unions-pipeline/work/r1",
            "products_dir": "/n23data1/someone/unions-pipeline/runs/r1",
            "index_db": "/n23data1/someone/unions-pipeline/runs/r1/index/run_index.sqlite",
        }


def test_run_holding_an_unknown_variable_is_reported():
    cfg = run_config.apply_defaults(_machine_config("/b", run="$nope"))
    assert "run" in run_config.unresolved(cfg)


def test_optional_path_with_an_unknown_variable_is_reported():
    cfg = run_config.apply_defaults(_machine_config(
        "/b", outputs={"products_dir": "/p/$nope/products"},
        inputs={"masks": "/m/$nope"}, container="/c/$nope.sif"))
    assert set(run_config.unresolved(cfg)) == {
        "outputs.products_dir", "inputs.masks", "container"}


@pytest.mark.parametrize("over, on", [
    ({}, {"native_detection_cols", "per_image_detection"}),
    ({"native_detection_cols": False}, set()),
    ({"per_image_detection": False}, {"native_detection_cols"}),
    ({"native_detection_cols": False, "tractor": {"bands": "u,r"}}, {"tractor_photometry"}),
    ({"native_detection_cols": False, "tractor": {"bands": "u,r"},
      "frostz": {"bundle": "/b.npz"}},
     {"tractor_photometry", "frostz_photoz"}),
    ({"native_detection_cols": False, "tractor": {"n_workers": 8},
      "frostz": {"n_workers": 8}, "inputs": {"aux": "/aux"}}, set()),
])
def test_switches_follow_the_key_they_depend_on(over, on):
    cfg = run_config.apply_defaults(_machine_config("/b", **over))
    switches = ("native_detection_cols", "per_image_detection",
                "tractor_photometry", "frostz_photoz")
    assert {k for k in switches if cfg[k]} == on


def test_a_list_of_paths_expands_and_reports_unknown_variables():
    cfg = run_config.apply_defaults(_machine_config(
        "/b", tractor={"band_dirs": ["$base_dir/ugiz", "$nope/z2"]}))
    assert cfg["tractor"]["band_dirs"] == ["/b/ugiz", "$nope/z2"]
    assert run_config.unresolved(cfg) == ["tractor.band_dirs"]


@pytest.mark.parametrize("tractor, band_dirs, fetched", [
    ({}, None, ["r"]),
    ({"bands": "u,g,r,i,z"}, ["/b/tiles"], ["u", "g", "r", "i", "z"]),
    ({"bands": ["r", "z2"]}, ["/b/tiles"], ["r", "z2"]),
    ({"bands": "u,r", "band_dirs": ["/elsewhere"]}, ["/elsewhere"], ["r"]),
])
def test_the_bands_measured_are_fetched_unless_they_are_elsewhere(
        tractor, band_dirs, fetched):
    cfg = run_config.apply_defaults(_machine_config(
        "/b", tractor=tractor, inputs={"tiles": "$base_dir/tiles"}))
    assert (cfg["tractor"] or {}).get("band_dirs") == band_dirs
    assert run_config.fetched_bands(cfg) == fetched


def test_an_unknown_band_is_refused():
    with pytest.raises(ValueError, match="unknown y; expected some of u, g"):
        run_config.photometry_bands({"tractor": {"bands": "r,y"}})


FITTED = {"psf_model": "psfex"}
ALL_FOUR = {"detect_kernel": "coadd_psf_map", "detect_thresh": 4.0,
            "detect_segmentation": "round", "counter_psf_filter": True}


@pytest.mark.parametrize("over, detection", [
    (FITTED, ALL_FOUR),
    ({**FITTED, "psf_model": "fake"}, {}),
    ({**FITTED, "detect_kernel": None}, {"detect_kernel": None}),
    ({**FITTED, "detect_segmentation": "map"},
     {"detect_kernel": "coadd_psf_map", "detect_thresh": 4.0,
      "detect_segmentation": "map"}),
    ({**FITTED, "counter_psf_filter": False}, {**ALL_FOUR, "counter_psf_filter": False}),
])
def test_each_detection_key_follows_the_one_before_it(over, detection):
    cfg = run_config.apply_defaults(_machine_config("/b", **over))
    assert {k: cfg[k] for k in ALL_FOUR if k in cfg} == detection


COLOURS = {"tractor": {"bands": "g,r"}, "frostz": {"bundle": "/b.npz"}}


@pytest.mark.parametrize("over, fitted", [
    ({"psfex_reg_prior": "stack5"}, "rung2_nonaffine"),
    ({"psfex_reg_prior": "stack5", **COLOURS}, "stack5"),
    ({"psfex_reg_prior": "stack5", "bpz_dir": "/b", "bpz_table": "/t.npz"}, "stack5"),
    ({"psfex_reg_prior": "stack5", "bpz_dir": "/b"}, "rung2_nonaffine"),
    ({"psfex_reg_prior": "stack5", "input_type": "image_sims", **COLOURS},
     "rung2_nonaffine"),
    ({"psfex_reg_prior": "stack5", "input_type": "image_sims", **COLOURS,
      "gaia_colour_cat": "/c.npz"}, "stack5"),
    ({"psfex_reg_prior": "stack5_shared_optics"}, "jax_nonaffine_shared_optics"),
])
def test_a_colour_term_is_fitted_where_galaxies_have_colours(over, fitted):
    config = _machine_config("/b", **over)
    config["machines"]["m"]["image_sims"] = config["machines"]["m"]["data"]
    prior, why = run_config.fitted_psf_prior(run_config.apply_defaults(config))
    assert prior == fitted
    assert bool(why) == (prior != over["psfex_reg_prior"])


@pytest.mark.parametrize("over, lacks", [
    ({"psfex_reg_prior": "stack5"}, False),
    ({"psfex_reg_prior": "stack5", **COLOURS}, True),
    ({"psfex_reg_prior": "stack5", **COLOURS, "gaia_colour_cat": "none"}, False),
    ({"psfex_reg_prior": "stack5", **COLOURS, "gaia_colour_cat": "/c.npz"}, False),
    ({"psfex_reg_prior": "stack5", **COLOURS, "tractor": {"bands": "r"}}, False),
])
def test_star_colours_are_fetched_only_when_fitted_psf_is_chromatic(over, lacks):
    cfg = run_config.apply_defaults(_machine_config("/b", **over))
    assert run_config.lacks_star_colours(cfg) is lacks


def test_candide_defaults_use_base_dir_layout_and_dr4_binaries(tmp_path, monkeypatch):
    monkeypatch.setenv("SP_PROFILE", "candide")
    run_cfg = tmp_path / "run.yaml"
    run_cfg.write_text(yaml.safe_dump({"run": "mask-check"}))
    cfg = run_config.load(CONFIG_YAML, run_cfg)
    assert cfg["inputs"]["masks"].endswith("/unions-pipeline/masks")
    assert cfg["gaia_binary_cat"] == "/n23data1/cdaley/unions-pipeline/aux/gaia_dr4_unions.h5"
