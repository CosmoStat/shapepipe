"""What a run computes when its config names only its tiles, its inputs and its
bands: the configuration the science tests run, on every kind of input."""

import subprocess
from types import SimpleNamespace

import numpy as np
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
    np.savez(bundle, b_ln_hsc_g=0.0)
    return {
        "photometry": {"band_dirs": [str(bands)], "bands": "u,g,r,i,z", "dust_map": str(dust),
                       "photoz_weights": str(bundle)},
    }


@pytest.fixture
def plan(tmp_path, resolve_dag, monkeypatch):
    """Resolve a campaign with the given keys: its jobs' exports by rule, one job
    of each rule, and what the run logs."""
    def _plan(mode="data", psf="fitted", drop=(), **config):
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


def test_five_bands_fit_the_psf_with_colours(plan, photometry, colours):
    """Stars take Gaia's colours and galaxies photo-z's."""
    exports, jobs, log = plan(**photometry, gaia_colour_cat=colours)
    psf = exports["exp_psf"]
    assert psf["SP_PSFEX_REG_PRIOR"] == "stack5"
    assert psf["SP_GAIA_COLOUR_CAT"] == colours
    assert "config_exp_jax_psf.ini" in jobs["exp_psf"].shellcmd
    assert "SP_FROSTZ_SED" in exports["tile_vignets"]
    assert "colour" not in log


def test_photometry_runs_eight_processes(plan, photometry, colours):
    _, jobs, _ = plan(**photometry, gaia_colour_cat=colours)
    photometry = jobs["tile_photometry"]
    assert "export SP_THREADS=8 " in photometry.shellcmd


@pytest.mark.parametrize("use_phot, why", [
    (False, "galaxies have no colours"),
    (True, "the simulated stars have no colours"),
])
def test_simulations_without_star_or_galaxy_colours_drop_the_psf_colour_term(
        plan, photometry, colours, use_phot, why):
    """Simulations that omit either star colours or galaxy photo-z fit the PSF
    without a colour term."""
    extra = photometry if use_phot else {}
    if use_phot:
        colours = "none"
    exports, jobs, log = plan(
        "image_sims", gaia_colour_cat=colours, **extra)
    psf = exports["exp_psf"]
    assert psf["SP_PSFEX_REG_PRIOR"] == "rung2_nonaffine"
    for rule in ("exp_psf", "tile_vignets", "tile_ngmix", "tile_make_cat"):
        assert not {"SP_GAIA_COLOUR_CAT", "SP_CHROMATIC_PSF"} & exports[rule].keys()
    assert "SP_FROSTZ_SED" not in exports["tile_vignets"]
    assert "final_cat_colour.param" not in jobs["final_cat_merge"].shellcmd
    assert "as rung2_nonaffine: " in log and why in log


@pytest.mark.parametrize("bands", [None, "r"])
def test_r_alone_on_data_keeps_the_psf_colour_term(plan, photometry, colours, bands):
    """On data with r alone (with or without Tractor), stars still have Gaia
    colours and galaxies take the r-magnitude fallback, so the PSF keeps its
    colour term and writes PSF_COLOUR_OWN."""
    extra = (
        {"photometry": {**photometry["photometry"], "bands": "r"}}
        if bands == "r"
        else {"photometry": {"bands": None}}
    )
    exports, jobs, log = plan(gaia_colour_cat=colours, **extra)
    assert exports["exp_psf"]["SP_PSFEX_REG_PRIOR"] == "stack5"
    assert exports["exp_psf"]["SP_GAIA_COLOUR_CAT"] == colours
    for rule in ("tile_vignets", "tile_ngmix", "tile_make_cat"):
        assert exports[rule]["SP_CHROMATIC_PSF"] == "True"
    for rule in ("tile_vignets", "tile_ngmix"):
        assert exports[rule]["SP_DUST_MAP"].endswith("sfd_ebv.fits") or exports[rule]["SP_DUST_MAP"] == photometry["photometry"]["dust_map"]
    assert ("SP_FROSTZ_SED" in exports["tile_vignets"]) is (bands == "r")
    assert "final_cat_colour.param" in jobs["final_cat_merge"].shellcmd
    assert "colour" not in log


def test_named_star_colours_ignored_warn_when_colour_term_dropped(
        tmp_path, resolve_dag, monkeypatch, colours):
    """Naming gaia_colour_cat on a simulation whose colour term is dropped logs a
    warning saying the file is ignored and star residuals carry no colour
    correction."""
    campaign = Campaign(tmp_path / "campaign", "image_sims", "fitted")
    campaign.config["gaia_colour_cat"] = colours
    campaign.write_config()
    warnings = []
    monkeypatch.setattr(logger, "warning", lambda m, *_, **__: warnings.append(str(m)))
    with resolve_dag(campaign):
        pass
    joined = "\n".join(warnings)
    assert "gaia_colour_cat" in joined and "ignored" in joined and "star residuals carry no colour correction" in joined


@pytest.mark.parametrize("mode", ["data", "image_sims"])
def test_a_fitted_psf_makes_the_detection_filters(plan, mode):
    exports, _, _ = plan(mode)
    assert exports["tile_photometry"]["SP_PSF"] == "fitted"


def test_the_simulations_known_psf_is_detected_through_the_round_filter(plan):
    """Nothing is fitted, so nothing reads Gaia's binaries either."""
    exports, jobs, log = plan("image_sims", "fake")
    assert "SP_GAIA_BINARY_CAT" not in exports["exp_psf"]
    assert "SP_PSFEX_REG_PRIOR" not in exports["exp_psf"]
    assert '-c "$SP_CONFIG/config_tile_Ph.ini"' in jobs["tile_photometry"].shellcmd
    assert exports["tile_photometry"]["SP_PSF"] == "fake"
    assert "colour" not in log


@pytest.mark.parametrize("mode, psf", [
    ("data", "fitted"), ("image_sims", "fitted"), ("image_sims", "fake")])
@pytest.mark.parametrize("use_phot", [False, True])
def test_every_rule_is_valid_bash(plan, photometry, mode, psf, use_phot):
    _, jobs, _ = plan(
        mode, psf, **(photometry if use_phot else {"photometry": {"bands": None}}))
    for rule, job in jobs.items():
        check = subprocess.run(
            ["bash", "-n"], input=job.shellcmd, text=True, capture_output=True)
        assert check.returncode == 0, f"{rule}: {check.stderr}"


def test_explicit_none_opts_out_of_gaia_files_on_data(plan, photometry):
    """Literal `none` is the explicit opt-out on data: binaries stay among the
    PSF stars and stars take the mean star's colour, each with a warning."""
    exports, _, log = plan(
        gaia_binary_cat="none", gaia_colour_cat="none", **photometry)
    assert exports["exp_psf"]["SP_GAIA_BINARY_CAT"] == "none"
    assert "SP_GAIA_COLOUR_CAT" not in exports["exp_psf"]
    assert exports["exp_psf"]["SP_PSFEX_REG_PRIOR"] == "stack5"
    assert "gaia_binary_cat: none" in log and "gaia_colour_cat: none" in log


@pytest.mark.parametrize("mode, drop, use_phot, config, named", [
    ("image_sims", ("gaia_binary_cat", "gaia_star_cat"), False, {},
     "gaia_binary_cat .*and gaia_star_cat"),
    ("image_sims", ("gaia_star_cat",), False, {}, "so gaia_star_cat"),
    ("data", (), False, {"gaia_binary_cat": "/no/such.npz"}, "gaia_binary_cat"),
    ("data", (), True, {"gaia_colour_cat": "/no/such.npz"}, "gaia_colour_cat"),
    ("data", (), False, {"psfex_reg_prior": "fp_global"}, "Invalid psfex_reg_prior"),
])
def test_a_file_the_psf_needs_and_nothing_makes_stops_the_run(
        plan, photometry, mode, drop, use_phot, config, named):
    """A simulation's stars are in no archive, so it must name them; a file named
    must be there."""
    merged = {**(photometry if use_phot else {}), **config}
    with pytest.raises(WorkflowError, match=named):
        plan(mode, drop=drop, **merged)


def test_data_read_gaia_dr4s_binaries_unless_told_otherwise(plan):
    exports, _, _ = plan(drop=("gaia_binary_cat",))
    assert exports["exp_psf"]["SP_GAIA_BINARY_CAT"].endswith("/inputs/aux/gaia_dr4_unions.h5")


@pytest.mark.parametrize("bad_key, patch", [
    ("photometry.band_dirs", lambda p: {"photometry": {**p["photometry"], "band_dirs": ["/no/such/bands"]}}),
    ("photometry.dust_map", lambda p: {"photometry": {**p["photometry"], "dust_map": "/no/such/dust.fits"}}),
    ("photometry.photoz_weights", lambda p: {"photometry": {**p["photometry"], "photoz_weights": "/no/such/frostz.npz"}}),
])
def test_missing_photometry_or_photoz_paths_stop_at_parse(
        plan, photometry, colours, bad_key, patch):
    """A wrong path for band_dirs, dust_map or photometry.photoz_weights stops
    before any exposure runs."""
    cfg = {**photometry, **patch(photometry), "gaia_colour_cat": colours}
    with pytest.raises(WorkflowError, match=bad_key.replace(".", r"\.")):
        plan(**cfg)


def test_image_sims_with_a_fitted_psf_say_which_images_it_suits(plan):
    """SKiLLS images have one PSF per CCD, which the focal-plane model cannot follow."""
    _, _, log = plan("image_sims", "fitted")
    assert "SKiLLS" in log


def test_old_psf_model_name_is_refused_with_rename_hint(plan):
    with pytest.raises(WorkflowError, match="renamed to 'fitted'"):
        plan("data", "psfex")


@pytest.mark.parametrize("mode, psf, extra, match", [
    ("image_sims", "fake", {"psf_dict": "/no/such/psf_dict.pickle"}, "psf_dict .*does not exist"),
    ("data", "fitted", {"hsc_z_dir": "/no/such/hsc_z"}, "hsc_z_dir .*does not exist"),
    ("image_sims", "fitted", {"hsc_g_dir": "/no/such/hsc_g"}, "hsc_g_dir .*does not exist"),
])
def test_missing_psf_dict_or_hsc_dirs_stop_at_parse(plan, mode, psf, extra, match):
    """A nonexistent psf_dict or hsc_{z,g}_dir stops before any stage runs."""
    with pytest.raises(WorkflowError, match=match):
        plan(mode, psf, **extra)
