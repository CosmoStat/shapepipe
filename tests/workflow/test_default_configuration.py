"""What a run computes when its config names only its tiles, its inputs and its
bands: the configuration the science tests run, on every kind of input."""

from types import SimpleNamespace

import pytest
from snakemake.exceptions import WorkflowError
from snakemake.logging import logger

from tests.workflow.harness import Campaign

@pytest.fixture
def photometry(tmp_path):
    """On-disk Tractor band dir, dust map, and frostz bundle for planning."""
    bands = tmp_path / "bands"
    bands.mkdir()
    dust = tmp_path / "dust.fits"
    dust.touch()
    bundle = tmp_path / "frostz.npz"
    bundle.touch()
    return {
        "tractor": {"band_dirs": [str(bands)], "bands": "u,g,r,i,z", "dust_map": str(dust)},
        "frostz": {"bundle": str(bundle)},
    }


@pytest.fixture
def plan(tmp_path, resolve_dag, monkeypatch):
    """Resolve a campaign with the given keys: its jobs' exports by rule, one job
    of each rule, and what the run logs."""
    def _plan(mode="data", psf="psfex", drop=(), **config):
        campaign = Campaign(tmp_path / f"campaign{len(list(tmp_path.iterdir()))}", mode, psf)
        for key in drop:
            campaign.config.pop(key, None)
        campaign.config.update(config)
        campaign.write_config()
        log = []
        for level in ("info", "warning"):
            monkeypatch.setattr(logger, level, lambda m, *_, **__: log.append(str(m)))
        with resolve_dag(campaign) as dag:
            jobs = {}
            for rule in dag.rule_names:
                job = dag.jobs_for(rule)[0]
                jobs[rule] = SimpleNamespace(
                    shellcmd=job.shellcmd or "", pre=getattr(job.params, "pre", None) or "")
            exports = {
                rule: dict(line.removeprefix("export ").replace("'", "").split("=", 1)
                           for line in job.pre.split("\n")
                           if line.startswith("export SP_"))
                for rule, job in jobs.items()}
        return exports, jobs, "\n".join(log)
    return _plan


@pytest.fixture
def colours(tmp_path):
    path = tmp_path / "colours.npz"
    path.touch()
    return str(path)


STARS = {"SP_STAR_SELECTION": "star_selection_hsm_gaia_90",
         "SP_STAR_TRAIN_RATIO": "90", "SP_STAR_TEST_RATIO": "10",
         "SP_PSF_RESERVE_REF_N": "12"}


def test_five_bands_fit_the_psf_with_colours(plan, photometry, colours):
    """Stars take Gaia's colours and galaxies photo-z's."""
    exports, jobs, log = plan(**photometry, gaia_colour_cat=colours)
    psf = exports["exp_psf"]
    assert STARS.items() <= psf.items()
    assert psf["SP_PSFEX_REG_PRIOR"] == "stack5"
    assert psf["SP_GAIA_COLOUR_CAT"] == colours
    assert "config_exp_jax_psf.ini" in jobs["exp_psf"].shellcmd
    assert "SP_FROSTZ_SED" in exports["tile_vignets"]
    assert "colour" not in log


def test_photometry_refits_a_bad_sky_with_eight_processes(plan, photometry, colours):
    _, jobs, _ = plan(**photometry, gaia_colour_cat=colours)
    tractor = jobs["tile_tractor"]
    assert "export SP_TRACTOR_SKY_REFIT_SIGMA='5.0'" in tractor.pre
    assert "export SP_TRACTOR_N_WORKERS=8\n" in tractor.shellcmd


@pytest.mark.parametrize("off", ["", None])
def test_the_sky_refit_switches_off(plan, photometry, colours, off):
    exports, _, _ = plan(
        **{**photometry, "tractor": {**photometry["tractor"], "sky_refit_sigma": off}},
        gaia_colour_cat=colours)
    assert exports["tile_tractor"]["SP_TRACTOR_SKY_REFIT_SIGMA"] == ""


@pytest.mark.parametrize("prior, fitted", [
    (None, "rung2_nonaffine"),
    ("stack5_shared_optics", "jax_nonaffine_shared_optics"),
])
@pytest.mark.parametrize("mode, use_phot, why", [
    ("data", False, "galaxies have no colours"),
    ("image_sims", False, "share one colour"),
    ("image_sims", True, "share one colour"),
])
def test_without_galaxy_colours_the_psf_has_no_colour_term(
        plan, photometry, colours, prior, fitted, mode, use_phot, why):
    """On r alone and on simulated images, whatever colour files are named: stars
    corrected to a colour the galaxies do not have would shift the galaxies' PSF."""
    extra = photometry if use_phot else {}
    exports, jobs, log = plan(
        mode, gaia_colour_cat=colours, **extra,
        **({"bpz_dir": "/bpz"} if mode == "image_sims" else {}),
        **({"psfex_reg_prior": prior} if prior else {}))
    psf = exports["exp_psf"]
    assert STARS.items() <= psf.items()
    assert psf["SP_PSFEX_REG_PRIOR"] == fitted
    for rule in ("exp_psf", "tile_vignets", "tile_make_cat"):
        assert not {"SP_GAIA_COLOUR_CAT", "SP_OWN_STAR_COLOUR_CAT", "SP_BPZ_DIR",
                    "SP_CHROMATIC_PSF"} & exports[rule].keys()
    assert "SP_FROSTZ_SED" not in exports["tile_vignets"]
    assert "final_cat_colour.param" not in jobs["final_cat_merge"].shellcmd
    assert f"as {fitted}: " in log and why in log


@pytest.mark.parametrize("bands, min_bands", [("r", None), ("g,r", 3)])
def test_too_few_photometry_bands_drop_the_psf_colour_term(
        plan, photometry, colours, bands, min_bands):
    """With frostz on but fewer bands than frostz.min_bands, no galaxy gets a
    colour, so the PSF drops its colour term instead of correcting stars alone."""
    frostz = dict(photometry["frostz"])
    if min_bands is not None:
        frostz["min_bands"] = min_bands
    exports, jobs, log = plan(
        tractor={**photometry["tractor"], "bands": bands},
        frostz=frostz,
        gaia_colour_cat=colours,
    )
    assert exports["exp_psf"]["SP_PSFEX_REG_PRIOR"] == "rung2_nonaffine"
    assert "SP_GAIA_COLOUR_CAT" not in exports["exp_psf"]
    assert "SP_FROSTZ_SED" not in exports["tile_vignets"]
    assert "final_cat_colour.param" not in jobs["final_cat_merge"].shellcmd
    assert "frostz needs at least" in log


@pytest.mark.parametrize("key", ["gaia_colour_cat", "own_star_colour_cat"])
def test_named_star_colours_without_photoz_warn_on_data(
        tmp_path, resolve_dag, monkeypatch, colours, key):
    """Naming gaia_colour_cat or own_star_colour_cat on a data run whose colour
    term is dropped logs a warning saying the file is ignored and star residuals
    carry no colour correction."""
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    campaign.config[key] = colours
    campaign.write_config()
    warnings = []
    monkeypatch.setattr(logger, "warning", lambda m, *_, **__: warnings.append(str(m)))
    with resolve_dag(campaign):
        pass
    joined = "\n".join(warnings)
    assert key in joined and "ignored" in joined and "star residuals carry no colour correction" in joined


@pytest.mark.parametrize("mode", ["data", "image_sims"])
def test_a_fitted_psf_makes_the_detection_kernel(plan, mode):
    _, jobs, _ = plan(mode)
    assert "--kind coadd_psf_map" in jobs["tile_detect"].pre


def test_the_simulations_known_psf_is_detected_through_the_round_filter(plan):
    """Nothing is fitted, so nothing reads the star selection either."""
    exports, jobs, log = plan("image_sims", "fake")
    assert not STARS.keys() & exports["exp_psf"].keys()
    assert "SP_PSFEX_REG_PRIOR" not in exports["exp_psf"]
    assert '-c "$SP_CONFIG/config_tile_Sx.ini"' in jobs["tile_detect"].shellcmd
    assert "round filter" in log and "colour" not in log


def test_the_joined_catalogue_is_detected_through_its_own_filter(plan):
    _, jobs, _ = plan(tile_detection="unions_catalogue", ngmix_backend="stock")
    assert '-c "$SP_CONFIG/config_tile_Sx.ini"' in jobs["tile_detect"].shellcmd


def test_the_joined_catalogue_with_psf_matched_detection_keeps_round_outlines(plan):
    """Asking for coadd_psf_map + round segmentation under unions_catalogue does
    not turn counter_psf_filter on behind the user's back."""
    _, jobs, _ = plan(
        tile_detection="unions_catalogue",
        ngmix_backend="stock",
        detect_kernel="coadd_psf_map",
        detect_thresh=4.0,
        detect_segmentation="round",
    )
    pre = jobs["tile_detect"].pre
    assert "--kind coadd_psf_map" in pre
    assert "--counter-conv" not in pre


ROUND_RUN = "/default_tile.sex\" >> "       # PSF_DETECTION_DOT_SEX, appended for round


@pytest.mark.parametrize("override, there, gone", [
    ({"detect_kernel": None}, [], ["detect_kernel.py", "counter_psf_filter"]),
    ({"detect_segmentation": "map"}, ["coadd_psf_map", "DETECTION_IMAGE = True"],
     ["--counter-conv", ROUND_RUN]),
    ({"counter_psf_filter": False}, ["coadd_psf_map", ROUND_RUN], ["--counter-conv"]),
    ({"detect_thresh": 4.5}, ["DETECT_THRESH    4.5", "--counter-conv"], []),
    ({"detect_kernel": "coadd_psf", "detect_thresh": 0.68},
     ["--kind coadd_psf ", "DETECT_THRESH    0.68"], ["--counter-conv", ROUND_RUN]),
])
def test_each_detection_key_changes_alone(plan, override, there, gone):
    _, jobs, _ = plan(**override)
    pre = jobs["tile_detect"].pre
    assert all(text in pre for text in there)
    assert not any(text in pre for text in gone)


def test_explicit_none_opts_out_of_gaia_files_on_data(plan, photometry):
    """Literal `none` is the explicit opt-out on data: binaries stay among the
    PSF stars and stars take the mean star's colour, each with a warning."""
    exports, _, log = plan(
        gaia_binary_cat="none", gaia_colour_cat="none", **photometry)
    assert STARS.items() <= exports["exp_psf"].items()
    assert exports["exp_psf"]["SP_GAIA_BINARY_CAT"] == "none"
    assert "SP_GAIA_COLOUR_CAT" not in exports["exp_psf"]
    assert exports["exp_psf"]["SP_PSFEX_REG_PRIOR"] == "stack5"
    assert "gaia_binary_cat: none" in log and "gaia_colour_cat: none" in log


@pytest.mark.parametrize("mode, drop, use_phot, config, named", [
    ("data", ("gaia_binary_cat",), False, {}, "gaia_binary_cat.*gaia_binary_cat: none"),
    ("data", (), True, {}, "gaia_colour_cat.*gaia_colour_cat: none"),
    ("image_sims", ("gaia_binary_cat", "gaia_star_cat"), False, {},
     "gaia_binary_cat .*and gaia_star_cat"),
    ("image_sims", ("gaia_star_cat",), False, {}, "so gaia_star_cat"),
    ("image_sims", ("gaia_binary_cat", "gaia_star_cat"), False,
     {"native_detection_cols": False}, r"so gaia_binary_cat \(got ''\) must"),
    ("data", (), False, {"gaia_binary_cat": "/no/such.npz"}, "gaia_binary_cat"),
    ("data", (), True, {"gaia_colour_cat": "/no/such.npz"}, "gaia_colour_cat"),
    ("data", (), True, {"own_star_colour_cat": "/no/such.parquet"},
     "own_star_colour_cat"),
    ("data", (), False, {"psfex_reg_prior": "stack-5"}, "Invalid psfex_reg_prior"),
])
def test_a_file_the_psf_needs_and_nothing_makes_stops_the_run(
        plan, photometry, mode, drop, use_phot, config, named):
    """A simulation's stars are in no archive, so it must name them; a file named
    must be there."""
    merged = {**(photometry if use_phot else {}), **config}
    with pytest.raises(WorkflowError, match=named):
        plan(mode, drop=drop, **merged)


def test_a_machine_supplies_the_binaries_a_run_does_not_name(
        tmp_path, resolve_dag):
    """As candide's entry in config.yaml does for data."""
    binaries = tmp_path / "gaia_dr4_unions.h5"
    binaries.touch()
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    del campaign.config["gaia_binary_cat"]
    campaign.config["machines"]["candide"]["data"]["gaia_binary_cat"] = str(binaries)
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        assert (f"export SP_GAIA_BINARY_CAT='{binaries}'"
                in dag.jobs_for("exp_psf")[0].params.pre)


@pytest.mark.parametrize("bad_key, patch", [
    ("tractor.band_dirs", lambda p: {"tractor": {**p["tractor"], "band_dirs": ["/no/such/bands"]}}),
    ("tractor.dust_map", lambda p: {"tractor": {**p["tractor"], "dust_map": "/no/such/dust.fits"}}),
    ("frostz.bundle", lambda p: {"frostz": {"bundle": "/no/such/frostz.npz"}}),
    ("frostz.tractor_dir", lambda p: {"tractor": {}, "frostz": {**p["frostz"], "tractor_dir": "/no/such/tr"}}),
])
def test_missing_photometry_or_photoz_paths_stop_at_parse(
        plan, photometry, colours, bad_key, patch):
    """A wrong path for band_dirs, dust_map, frostz.bundle or tractor_dir stops
    before any exposure runs."""
    cfg = {**photometry, **patch(photometry), "gaia_colour_cat": colours}
    with pytest.raises(WorkflowError, match=bad_key.replace(".", r"\.")):
        plan(**cfg)


@pytest.fixture
def photoz_table(tmp_path):
    """The galaxies' colours from a photo-z extract, on the r band alone."""
    extract = tmp_path / "extract"
    extract.mkdir()
    table = tmp_path / "bpz.npz"
    table.touch()
    return {"bpz_dir": str(extract), "bpz_table": str(table)}


def test_the_r_band_with_a_photoz_table_fits_the_colour_term(plan, colours, photoz_table):
    exports, jobs, _ = plan(gaia_colour_cat=colours, **photoz_table)
    assert exports["exp_psf"]["SP_PSFEX_REG_PRIOR"] == "stack5"
    assert exports["exp_psf"]["SP_GAIA_COLOUR_CAT"] == colours
    for rule in ("tile_vignets", "tile_make_cat"):
        assert exports[rule]["SP_BPZ_DIR"] == photoz_table["bpz_dir"]
        assert exports[rule]["SP_BPZ_TABLE"] == photoz_table["bpz_table"]
    assert exports["tile_make_cat"]["SP_CHROMATIC_PSF"] == "True"
    merge = jobs["final_cat_merge"].shellcmd
    assert "final_cat_colour.param" in merge and "final_cat_photoz_table.param" in merge
    assert "final_cat_frostz.param" not in merge


def test_frostz_brings_the_colour_columns_beside_a_photoz_table(
        plan, colours, photometry, photoz_table):
    _, jobs, _ = plan(gaia_colour_cat=colours, **photometry, **photoz_table)
    merge = jobs["final_cat_merge"].shellcmd
    assert "final_cat_frostz.param" in merge
    assert "final_cat_photoz_table.param" not in merge


@pytest.mark.parametrize("key", ["bpz_dir", "bpz_table"])
@pytest.mark.parametrize("value", ["/no/such", ""])
def test_a_missing_photoz_table_stops_at_parse(plan, colours, photoz_table, key, value):
    with pytest.raises(WorkflowError, match=f"{key}='{value}' is not"):
        plan(gaia_colour_cat=colours, **{**photoz_table, key: value})


def test_a_simulation_that_selects_stars_without_gaia_names_no_file(plan):
    exports, _, _ = plan("image_sims", drop=("gaia_binary_cat", "gaia_star_cat"),
                         psf_star_selection="star_selection")
    assert "SP_GAIA_BINARY_CAT" not in exports["exp_psf"]


def test_only_psfex_leaves_a_catalogue_of_its_stars_to_keep(plan):
    _, pixel, _ = plan()
    _, psfex, _ = plan(psfex_reg_prior="fp_global")
    assert "psfex_cat" not in pixel["exp_persist"].shellcmd
    assert "--pattern 'psfex_cat'" in psfex["exp_persist"].shellcmd


@pytest.mark.parametrize("override, key", [
    ({"psfex_config": "default.psfex"}, "psfex_config"),
    ({"psfex_reg_lambda": 0}, "psfex_reg_lambda"),
    ({"psfex_reg_lambda_lin": 0}, "psfex_reg_lambda_lin"),
    ({"psfex_reg_fp_degree": 3}, "psfex_reg_fp_degree"),
])
def test_psfex_keys_without_psfex_prior_stop_and_name_fp_global(
        plan, override, key):
    """Setting PSFEx-only keys under the default pixel PSF stops and points to
    psfex_reg_prior: fp_global, while setting fp_global lets them through."""
    with pytest.raises(WorkflowError, match=f"{key}.*psfex_reg_prior: fp_global"):
        plan(**override)
    exports, _, _ = plan(psfex_reg_prior="fp_global", **override)
    assert exports["exp_psf"].get("SP_PSFEX_REG_PRIOR") in (None, "fp_global")


def test_image_sims_with_fitted_pixel_psf_logs_skills_fp_global_note(plan):
    """A simulation fitting the pixel PSF logs that SKiLLS images need fp_global."""
    _, _, log = plan("image_sims", "psfex")
    assert "SKiLLS" in log and "psfex_reg_prior: fp_global" in log
    _, _, log_fp = plan("image_sims", "psfex", psfex_reg_prior="fp_global")
    assert "SKiLLS" not in log_fp


def test_none_wins_over_bpz_dir_for_the_stars_only(plan, colours, photoz_table):
    """bpz_dir also holds star colours: it gives them where gaia_colour_cat is
    unset, and gaia_colour_cat: none turns them off. Galaxies keep theirs."""
    for gaia, stars in (("none", False), ("", True)):
        exports, _, _ = plan(gaia_colour_cat=gaia, **photoz_table)
        assert ("SP_BPZ_DIR" in exports["exp_psf"]) is stars
        assert "SP_GAIA_COLOUR_CAT" not in exports["exp_psf"]
        assert exports["exp_psf"]["SP_PSFEX_REG_PRIOR"] == "stack5"
        assert exports["tile_vignets"]["SP_BPZ_DIR"] == photoz_table["bpz_dir"]
