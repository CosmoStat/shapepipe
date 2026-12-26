"""Workflow DAG and staging tests for self-contained Stage 2 detection."""

import re

import numpy as np
import pytest
from snakemake.exceptions import WorkflowError

from tests.workflow.harness import MODES, Campaign


def _make_campaign(path, mode="data", psf="fitted", **extra):
    c = Campaign(path, mode, psf)
    if extra:
        c.config.update(extra)
        c.write_config()
    return c


def test_default_detection_reads_the_psf(tmp_path, resolve_dag):
    """By default the tile is detected with filters made from its exposures'
    PSFs, and detected again on each metacalibrated image."""
    gaia = tmp_path / "gaia_stars.npz"
    gaia.write_bytes(b"placeholder")
    c = _make_campaign(tmp_path / "selfdet", gaia_star_cat=str(gaia))
    with resolve_dag(c) as r:
        j = r.jobs_for("tile_photometry")[0]
        assert {"forest", "psf", "fe"}.issubset(set(j.input.keys()))
        assert f"SP_GAIA_STAR_CAT='{gaia}'" in j.params.pre
        m = r.jobs_for("final_cat_merge")[0]
        assert "final_cat_per_image.param" in m.shellcmd
        for ng in r.jobs_for("tile_ngmix"):
            assert "config_tile_Ng.ini" in ng.shellcmd


def test_ngmix_reads_the_exposures(tmp_path, resolve_dag):
    """ngmix sees the exposure forest, and an exposure is cleaned only after the
    final catalogue of every tile on it."""
    c = _make_campaign(tmp_path)
    with resolve_dag(c) as r:
        for ng in r.jobs_for("tile_ngmix"):
            forest = c.tile_manifest(ng.wildcards.tile, "x").parents[1] / "exp_forest"
            assert f"export SP_EXP='{forest}'" in ng.params.pre
        cleaned = r.jobs_for("clean_exposure")
        assert {j.wildcards.exp for j in cleaned} <= set(c.exposures)
        for job in cleaned:
            tiles = [t for t, e in c.tiles.items() if job.wildcards.exp in e]
            inputs = set(map(str, job.input))
            assert {str(c.final_cat(t)) for t in tiles} <= inputs
            assert not any("tile_vignets" in i for i in inputs)


def test_per_image_detection_on_simulations_with_the_true_psf(tmp_path, resolve_dag):
    """Simulated tiles with a given PSF are searched the same way."""
    c = _make_campaign(tmp_path, mode="image_sims", psf="fake")
    with resolve_dag(c) as r:
        for ng in r.jobs_for("tile_ngmix"):
            assert "config_tile_Ng.ini" in ng.shellcmd
            assert "export SP_PSF='fake'" in ng.params.pre
            assert "export PSF_DICT=" in ng.params.pre


def test_a_gaia_file_that_is_not_there_stops_the_run(tmp_path, resolve_dag):
    c = _make_campaign(tmp_path / "bad", gaia_star_cat="/nonexistent/gaia.npz")
    with pytest.raises(WorkflowError, match="gaia_star_cat: /nonexistent/gaia.npz does not exist"):
        with resolve_dag(c):
            pass


def test_a_tile_reads_the_stars_of_the_whole_survey(tmp_path, resolve_dag):
    """DR3's for its star masks, DR4's for the binaries, unless the run names others."""
    c = _make_campaign(tmp_path / "campaign", gaia_binary_cat=None)
    del c.config["gaia_binary_cat"]
    c.write_config()
    with resolve_dag(c) as r:
        for job in r.jobs_for("tile_photometry"):
            for key, name in (("STAR", "gaia_dr3_unions.h5"), ("BINARY", "gaia_dr4_unions.h5")):
                assert (f"export SP_GAIA_{key}_CAT='{c.root}/inputs/aux/{name}'"
                        in job.params.pre)


def _phot_fixtures(root):
    bands = root / "bands_ugiz"
    bands.mkdir(exist_ok=True)
    dust = root / "sfd.fits"
    dust.touch()
    bundle = root / "bundle.npz"
    np.savez(bundle, b_ln_hsc_g=0.0)
    return {"band_dirs": [str(bands)], "bands": "u,g,r,i,z", "dust_map": str(dust),
            "photoz_weights": str(bundle)}


@pytest.mark.parametrize("case, measured", [
    ("none", False),
    ("dust_only", False),
    ("fluxes_alone", True),
    ("photoz", True),
    ("photoz_default_bundle", True),
])
def test_photometry_and_photoz_follow_their_inputs(
        tmp_path, resolve_dag, case, measured):
    """Naming photometry.bands turns those stages on; without it the campaign measures
    shapes alone."""
    photometry = _phot_fixtures(tmp_path)
    extra = {
        "none": {},
        "dust_only": {"photometry": {"bands": None, "dust_map": photometry["dust_map"]}},
        "fluxes_alone": {"photometry": {**photometry, "photoz_weights": ""}},
        "photoz": {"photometry": photometry, "gaia_colour_cat": "none"},
        "photoz_default_bundle": {
            "photometry": {"bands": "u,r"},
            "gaia_colour_cat": "none",
        },
    }[case]
    c = _make_campaign(tmp_path / "campaign", **extra)
    with resolve_dag(c) as r:
        for job in r.jobs_for("tile_photometry"):
            assert ("SP_BANDS" in job.params.pre) is measured
        assert r.jobs_for("tile_make_cat")


@pytest.mark.parametrize("extra, missing", [
    ({"photometry": {"bands": "r,y"}}, r"photometry\.bands: unknown y"),
    ({"photometry": {"bands": "r,i", "dust_map": "",
                     "photoz_weights": "$base_dir/inputs/aux/frostz_bundle-v2-own-with-hsc-g.npz"}},
     r"needs photometry\.dust_map"),
])
def test_photometry_without_an_input_names_the_missing_key(
        tmp_path, resolve_dag, extra, missing):
    c = _make_campaign(tmp_path / "campaign", **extra)
    with pytest.raises(WorkflowError, match=missing):
        with resolve_dag(c):
            pass


@pytest.mark.parametrize("keys, dust", [
    ({}, "{root}/inputs/aux/sfd_ebv.fits"), ({"dust_map": ""}, ""),
    ({"dust_map": None}, "{root}/inputs/aux/sfd_ebv.fits")])
def test_photometry_reads_what_sp_stage_fetched(
        tmp_path, resolve_dag, keys, dust):
    """The bands and the dust map, unless the run config asks for no map."""
    c = _make_campaign(tmp_path / "campaign", photometry={"bands": "u,r", **keys}, gaia_colour_cat="none")
    with resolve_dag(c) as r:
        tiles = f"{c.root}/inputs/{c.name}/tiles"
        for job in r.jobs_for("tile_photometry"):
            lines = job.params.pre.split("\n")
            assert f"export SP_BAND_DIRS='{tiles}'" in lines
            assert f"export SP_DUST_MAP='{dust.format(root=c.root)}'" in lines


@pytest.mark.parametrize("prior, chromatic", [
    ("rung2_nonaffine", False), ("stack5", True)])
def test_photoz_colours_go_to_a_psf_that_has_a_colour_term(
        tmp_path, resolve_dag, prior, chromatic):
    """psfex_interp refuses colours for a PSF without a colour term, so photo-z
    reach tile_vignets only for one that has it, and the catalogue always."""
    photometry = _phot_fixtures(tmp_path)
    c = _make_campaign(tmp_path / "campaign", psfex_reg_prior=prior,
                       photometry=photometry, gaia_colour_cat="none")
    with resolve_dag(c) as r:
        for job in r.jobs_for("tile_vignets"):
            table = str(c.tile_manifest(job.wildcards.tile, "tile_photometry"))
            assert ("SP_FROSTZ_SED" in job.params.pre) is chromatic
            assert table in map(str, job.input)
        for job in r.jobs_for("tile_make_cat"):
            table = str(c.tile_manifest(job.wildcards.tile, "tile_photometry"))
            assert "export SP_FROSTZ_SED=" in job.params.pre
            assert table in map(str, job.input)
            assert ("SP_CHROMATIC_PSF" in job.params.pre) is chromatic
        (merge,) = r.jobs_for("final_cat_merge")
        assert ("final_cat_colour.param" in merge.shellcmd) is chromatic
        assert "final_cat_frostz.param" in merge.shellcmd


@pytest.mark.parametrize("photoz", [False, True])
def test_tractor_products_outlive_tile_cleanup(tmp_path, resolve_dag, photoz):
    """With Tractor on (alone or with photo-z), `all` asks for the
    published photometry, not the work-tree manifest clean_tile removes, and
    the catalogue clean_tile waits for reads Tractor's table."""
    photometry = _phot_fixtures(tmp_path)
    c = _make_campaign(tmp_path / f"photoz-{photoz}", gaia_colour_cat="none",
                       photometry=photometry if photoz else {**photometry, "photoz_weights": ""})
    with resolve_dag(c) as r:
        targets = {str(f) for f in r.jobs_for("all")[0].input}
        for job in r.jobs_for("tile_photometry"):
            tile = job.wildcards.tile
            phot = {str(f) for f in job.output if str(f).endswith(".parquet")}
            assert phot and phot <= targets
            assert str(c.tile_manifest(tile, "tile_photometry")) not in targets
            cat = next(j for j in r.jobs_for("tile_make_cat")
                       if j.wildcards.tile == tile)
            clean = next(j for j in r.jobs_for("clean_tile")
                         if j.wildcards.tile == tile)
            assert (str(c.tile_manifest(tile, "tile_photometry"))
                    in {str(f) for f in cat.input})
            assert {str(f) for f in cat.output} & {str(f) for f in clean.input}
            exports = cat.params.pre
            assert (f"export SP_TRACTOR_PHOT='{job.params.parquet}'" in exports)
            assert ("export SP_FROSTZ_SED=" in exports) is photoz
        (merge,) = r.jobs_for("final_cat_merge")
        assert "final_cat_tractor.param" in merge.shellcmd
        assert ("final_cat_frostz.param" in merge.shellcmd) is photoz


@pytest.mark.parametrize("mode, psf", MODES)
def test_every_config_a_job_names_exists(tmp_path, resolve_dag, mode, psf):
    """Photometry and photo-z have their configs and column lists for data and
    simulations alike."""
    photometry = _phot_fixtures(tmp_path)
    c = _make_campaign(tmp_path / "campaign", mode, psf, photometry=photometry,
                       gaia_colour_cat="none")
    with resolve_dag(c) as r:
        config_dir = r.namespace["CONFIG_DIR"]
        inis = {name for job in r.jobs if job.shellcmd
                for name in re.findall(r'-c "\$SP_CONFIG/([^"]+)"', job.shellcmd)}
        assert "config_tile_Ph.ini" in inis
        for name in inis:
            assert (config_dir / name).is_file(), name
        for path in r.namespace["FINAL_CAT_EXTRA_PARAMS"]:
            assert path.is_file(), path


@pytest.mark.parametrize("name", [
    "masks/mask_ugriz_nside131072_n8.hsp",
    "inputs/aux/sfd_ebv.fits",
    "inputs/aux/frostz_bundle-v2-own-with-hsc-g.npz",
    "inputs/aux/gaia_dr4_unions.h5",
])
def test_a_missing_input_stops_the_run_before_any_job(tmp_path, resolve_dag, name):
    c = _make_campaign(tmp_path / "campaign", photometry={"bands": "u,r"},
                       gaia_binary_cat=None, gaia_colour_cat="none")
    (c.root / name).unlink()
    with pytest.raises(WorkflowError, match=f"{name} is missing; `sp stage` fetches"):
        with resolve_dag(c):
            pass


def test_default_photoz_weights_resolve_to_inputs_aux_and_custom_path_is_checked(
        tmp_path, resolve_dag):
    c = _make_campaign(tmp_path / "campaign", photometry={"bands": "u,r"},
                       gaia_colour_cat="none")
    with resolve_dag(c) as r:
        for job in r.jobs_for("tile_photometry"):
            assert (f"export SP_PHOTOZ_WEIGHTS='{c.root}/inputs/aux/frostz_bundle-v2-own-with-hsc-g.npz'"
                    in job.params.pre)
    c2 = _make_campaign(tmp_path / "custom", photometry={
                            "bands": "u,r", "photoz_weights": str(tmp_path / "missing.npz")},
                        gaia_colour_cat="none")
    with pytest.raises(WorkflowError, match=r"photometry\.photoz_weights: .*missing\.npz does not exist"):
        with resolve_dag(c2):
            pass
