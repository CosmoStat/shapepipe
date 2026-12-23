"""Workflow DAG and staging tests for self-contained Stage 2 detection."""

import re

import pytest
from snakemake.exceptions import WorkflowError

from tests.workflow.harness import MODES, Campaign


def _make_campaign(path, mode="data", psf="psfex", **extra):
    c = Campaign(path, mode, psf)
    if extra:
        c.config.update(extra)
        c.write_config()
    return c


def test_native_detection_cols_follow_the_detection_mode(
    tmp_path, resolve_dag
):
    """The catalogue join turns the native columns off, as setting them does."""
    c0 = _make_campaign(tmp_path / "off", tile_detection="unions_catalogue")
    c1 = _make_campaign(tmp_path / "false", tile_detection="unions_catalogue",
                        native_detection_cols=False)
    with resolve_dag(c0) as r0:
        d0 = r0.jobs_for("tile_detect")[0]
        m0 = r0.jobs_for("final_cat_merge")[0]
        snap0 = (
            d0.shellcmd.replace(str(c0.root), "<ROOT>"),
            d0.params.pre.replace(str(c0.root), "<ROOT>"),
            m0.shellcmd.replace(str(c0.root), "<ROOT>"),
            m0.params.script_hash,
        )
    with resolve_dag(c1) as r1:
        d1 = r1.jobs_for("tile_detect")[0]
        m1 = r1.jobs_for("final_cat_merge")[0]
        snap1 = (
            d1.shellcmd.replace(str(c1.root), "<ROOT>"),
            d1.params.pre.replace(str(c1.root), "<ROOT>"),
            m1.shellcmd.replace(str(c1.root), "<ROOT>"),
            m1.params.script_hash,
        )
    assert snap0 == snap1
    assert "SP_NATIVE_DETECTION_COLS" not in snap0[1]
    assert "final_cat_native.param" not in snap0[2]


def test_self_contained_option_a_wires_stage2_and_drops_megapipe(
    tmp_path, resolve_dag
):
    """Self-contained Option A wires Stage 2 knobs and drops MegaPipe."""
    gaia = tmp_path / "gaia_stars.npz"
    gaia.write_bytes(b"placeholder")
    c = _make_campaign(
        tmp_path / "selfdet",
        mode="data",
        tile_detection="sextractor",
        detect_kernel="coadd_psf_map",
        detect_thresh=4.0,
        detect_segmentation="round",
        counter_psf_filter=True,
        native_detection_cols=True,
        ngmix_backend="numba",
        gaia_star_cat=str(gaia),
    )
    with resolve_dag(c) as r:
        assert not r.jobs_for("tile_get_catalogue")
        j = r.jobs_for("tile_detect")[0]
        assert "cat" not in j.input.keys()
        assert {"forest", "psf", "fe"}.issubset(set(j.input.keys()))
        assert "SP_NATIVE_DETECTION_COLS='True'" in j.params.pre
        assert f"SP_GAIA_STAR_CAT='{gaia}'" in j.params.pre
        # Default counter_psf_strength is 0.6 (Exp3C zero-crossing), fused into detect_kernel.
        assert "--counter-strength 0.6" in j.params.pre
        assert "--pattern star_split_ratio_" not in j.params.pre
        m = r.jobs_for("final_cat_merge")[0]
        assert "final_cat_native.param" in m.shellcmd
        # Detection repeated on each metacalibrated image comes with it.
        assert "final_cat_per_image.param" in m.shellcmd
        for ng in r.jobs_for("tile_ngmix"):
            assert "SP_PER_IMAGE_DETECTION='True'" in ng.params.pre
            assert "SP_SINGLE_EPOCH_DIR" not in ng.params.pre


def test_per_image_detection_off_leaves_dag_unchanged(tmp_path, resolve_dag):
    """The catalogue-dependent configuration's jobs do not know the switch."""
    c = _make_campaign(tmp_path, tile_detection="unions_catalogue")
    snaps = []
    for switch in ({}, {"per_image_detection": False}):
        c.config.update(switch)
        c.write_config()
        with resolve_dag(c) as r:
            jobs = r.jobs_for("tile_ngmix") + r.jobs_for("final_cat_merge")
            snaps.append(sorted(
                (j.params.get("pre") or "") + j.shellcmd for j in jobs
            ))
    assert snaps[0] == snaps[1]
    assert not any(
        "SP_PER_IMAGE" in s or "final_cat_per_image" in s for s in snaps[0]
    )


def test_star_test_ratio_passes_pattern_to_psf_scripts(
    tmp_path, resolve_dag
):
    """star_selection_hsm_gaia_90 forwards --pattern to PSF scripts."""
    gaia = tmp_path / "gaia_bin.npz"
    gaia.write_bytes(b"placeholder")
    c = _make_campaign(
        tmp_path / "ratio10",
        mode="data",
        tile_detection="sextractor",
        psf_star_selection="star_selection_hsm_gaia_90",
        gaia_binary_cat=str(gaia),
        detect_kernel="coadd_psf_map",
        detect_thresh=4.0,
        detect_segmentation="round",
        counter_psf_filter=True,
        native_detection_cols=True,
        ngmix_backend="numba",
    )
    with resolve_dag(c) as r:
        j = r.jobs_for("tile_detect")[0]
        assert j.params.pre.count("--pattern star_split_ratio_90") == 1
        assert "--counter-conv" in j.params.pre


@pytest.mark.parametrize(
    "overrides,match",
    [
        (
            {"tile_detection": "unions_catalogue",
             "native_detection_cols": True},
            "requires tile_detection: sextractor",
        ),
        (
            {"tile_detection": "sextractor", "native_detection_cols": "yes"},
            "must be true or false",
        ),
        (
            {"tile_detection": "sextractor",
             "gaia_star_cat": "/nonexistent/gaia.npz"},
            "does not exist on disk",
        ),
        (
            {"tile_detection": "sextractor", "counter_psf_filter": False,
             "counter_psf_strength": 0.6},
            "requires counter_psf_filter: true",
        ),
        (
            {"tile_detection": "sextractor", "counter_psf_filter": True,
             "counter_psf_strength": 0.0},
            "must be in",
        ),
        (
            {"ngmix_backend": "stock"},
            "per_image_detection .* needs ngmix_backend",
        ),
        (
            {"per_image_detection": True, "ngmix_backend": "numba",
             "metacal_noise": "fixnoise"},
            "per_image_detection .* needs ngmix_backend",
        ),
    ],
)
def test_self_contained_validation_rejects_bad_configs(
    overrides, match, tmp_path, resolve_dag
):
    """Parse-time guards reject invalid self-contained detection configs."""
    c = _make_campaign(tmp_path / "bad", mode="data", **overrides)
    with pytest.raises(WorkflowError, match=match):
        with resolve_dag(c):
            pass


def test_tile_detect_masks_the_stars_fetched_for_its_tile(
        tmp_path, resolve_dag):
    """Each tile's stars are fetched before it is detected on, unless one file
    holds them; the catalogue join fetches none."""
    c = _make_campaign(tmp_path / "campaign")
    with resolve_dag(c) as r:
        for job in r.jobs_for("tile_detect"):
            stars = c.run_dir / "tiles" / job.wildcards.shard / job.wildcards.tile / "gaia_stars.npz"
            assert job.input.gaia == str(stars)
            assert f"export SP_GAIA_STAR_CAT='{stars}'" in job.params.pre
        assert len(r.jobs_for("tile_gaia_stars")) == len(c.ready)
    gaia = tmp_path / "stars.npz"
    gaia.write_bytes(b"")
    for name, keys in (("one-file", {"gaia_star_cat": str(gaia)}),
                       ("joined", {"tile_detection": "unions_catalogue"})):
        with resolve_dag(_make_campaign(tmp_path / name, **keys)) as r:
            assert "tile_gaia_stars" not in r.declared_rule_names


TRACTOR = {"band_dirs": ["/bands/ugiz"], "bands": "u,g,r,i,z",
           "dust_map": "$base_dir/inputs/aux/sfd_ebv.fits"}
FROSTZ = {"bundle": "$base_dir/inputs/aux/frostz_bundle.npz"}


@pytest.mark.parametrize("extra, rules", [
    ({}, set()),
    ({"tractor": {"dust_map": "/dust/sfd_ebv.fits"}}, set()),
    ({"tractor": TRACTOR}, {"tile_tractor"}),
    ({"tractor": TRACTOR, "tractor_photometry": False}, set()),
    ({"tractor": TRACTOR, "frostz": FROSTZ}, {"tile_tractor"}),
    ({"tractor": {"bands": "u,r"}, "frostz_photoz": True}, {"tile_tractor"}),
    ({"tractor": TRACTOR, "frostz": {**FROSTZ, "fused_with_tractor": False}},
     {"tile_tractor", "tile_frostz"}),
    ({"frostz": {**FROSTZ, "tractor_dir": "/tractor"}}, {"tile_frostz"}),
])
def test_photometry_and_photoz_follow_their_inputs(
        tmp_path, resolve_dag, extra, rules):
    """Naming tractor.bands and frostz.bundle turns those stages on;
    without them the campaign measures shapes alone."""
    c = _make_campaign(tmp_path / "campaign", **extra)
    with resolve_dag(c) as r:
        assert r.rule_names & {"tile_tractor", "tile_frostz"} == rules
        assert r.jobs_for("tile_make_cat")


@pytest.mark.parametrize("extra, missing", [
    ({"tractor_photometry": True}, r"needs tractor\.bands"),
    ({"tractor": {"bands": "r,y"}}, r"tractor\.bands: unknown y"),
    ({"tractor": {"bands": "u,r"}, "retrieve": "vos"}, r"`sp stage`"),
    ({"frostz_photoz": True, "inputs": {"aux": ""}}, r"needs frostz\.bundle"),
    ({"frostz_photoz": True}, r"needs photometry: tractor\.bands"),
    ({"frostz": FROSTZ}, r"tractor\.bands .*frostz\.tractor_dir"),
    ({"tractor": {"band_dirs": ["/bands"]}}, r"needs tractor\.bands"),
    ({"tractor": {"bands": "r,i", "dust_map": ""}, "frostz": FROSTZ},
     r"needs tractor\.dust_map"),
])
def test_photometry_without_an_input_names_the_missing_key(
        tmp_path, resolve_dag, extra, missing):
    c = _make_campaign(tmp_path / "campaign", **extra)
    with pytest.raises(WorkflowError, match=missing):
        with resolve_dag(c):
            pass


@pytest.mark.parametrize("tractor, dust", [
    ({}, "{root}/inputs/aux/sfd_ebv.fits"), ({"dust_map": ""}, ""),
    ({"dust_map": None}, "")])
def test_photometry_reads_what_sp_stage_fetched(
        tmp_path, resolve_dag, tractor, dust):
    """The bands and the dust map, unless the run config asks for no map."""
    c = _make_campaign(tmp_path / "campaign", tractor={"bands": "u,r", **tractor})
    with resolve_dag(c) as r:
        tiles = f"{c.root}/inputs/{c.name}/tiles"
        for job in r.jobs_for("tile_tractor"):
            lines = job.params.pre.split("\n")
            assert f"export SP_TRACTOR_BAND_DIRS='{tiles}'" in lines
            assert f"export SP_TRACTOR_DUST_MAP='{dust.format(root=c.root)}'" in lines


def test_tractor_options_reach_the_module(tmp_path, resolve_dag):
    """n_cell and min_psf_stars are exported with the other Tractor options."""
    c = _make_campaign(tmp_path / "campaign",
                       tractor={**TRACTOR, "n_cell": 7, "min_psf_stars": 9,
                                "weightless_bands": "i"})
    with resolve_dag(c) as r:
        for job in r.jobs_for("tile_tractor"):
            lines = job.params.pre.split("\n")
            assert "export SP_TRACTOR_BAND_DIRS='/bands/ugiz'" in lines
            assert "export SP_TRACTOR_BANDS='u,g,r,i,z'" in lines
            assert "export SP_TRACTOR_WEIGHTLESS_BANDS='i'" in lines
            assert "export SP_TRACTOR_N_CELL='7'" in lines
            assert "export SP_TRACTOR_MIN_PSF_STARS='9'" in lines


@pytest.mark.parametrize("prior, chromatic", [
    ("fp_global", False), ("joint_stars", False), ("rung2_nonaffine", False),
    ("stack5", True)])
@pytest.mark.parametrize("fused", [True, False])
def test_photoz_colours_go_to_a_psf_that_has_a_colour_term(
        tmp_path, resolve_dag, prior, chromatic, fused):
    """psfex_interp refuses colours for a PSF without a colour term, so photo-z
    reach tile_vignets only for one that has it, and the catalogue always."""
    c = _make_campaign(tmp_path / "campaign", psfex_reg_prior=prior,
                       tractor=TRACTOR,
                       frostz={**FROSTZ, "fused_with_tractor": fused})
    with resolve_dag(c) as r:
        photoz = "tile_tractor" if fused else "tile_frostz"
        for job in r.jobs_for("tile_vignets"):
            table = str(c.tile_manifest(job.wildcards.tile, photoz))
            assert ("SP_FROSTZ_SED" in job.params.pre) is chromatic
            assert table in map(str, job.input)
        for job in r.jobs_for("tile_make_cat"):
            table = str(c.tile_manifest(job.wildcards.tile, photoz))
            assert "export SP_FROSTZ_SED=" in job.params.pre
            assert table in map(str, job.input)
            assert ("SP_CHROMATIC_PSF" in job.params.pre) is chromatic
        (merge,) = r.jobs_for("final_cat_merge")
        assert ("final_cat_colour.param" in merge.shellcmd) is chromatic
        assert "final_cat_frostz.param" in merge.shellcmd


@pytest.mark.parametrize("frostz", [False, True])
def test_tractor_products_outlive_tile_cleanup(tmp_path, resolve_dag, frostz):
    """With Tractor on (alone or fused with frostz), `all` asks for the
    published photometry, not the work-tree manifest clean_tile removes, and
    the catalogue clean_tile waits for reads Tractor's table."""
    c = _make_campaign(tmp_path / f"tractor-{frostz}", tractor=TRACTOR,
                       **({"frostz": FROSTZ} if frostz else {}))
    with resolve_dag(c) as r:
        targets = {str(f) for f in r.jobs_for("all")[0].input}
        for job in r.jobs_for("tile_tractor"):
            tile = job.wildcards.tile
            phot = {str(f) for f in job.output if str(f).endswith(".parquet")}
            assert phot and phot <= targets
            assert str(c.tile_manifest(tile, "tile_tractor")) not in targets
            cat = next(j for j in r.jobs_for("tile_make_cat")
                       if j.wildcards.tile == tile)
            clean = next(j for j in r.jobs_for("clean_tile")
                         if j.wildcards.tile == tile)
            assert (str(c.tile_manifest(tile, "tile_tractor"))
                    in {str(f) for f in cat.input})
            assert {str(f) for f in cat.output} & {str(f) for f in clean.input}
            exports = cat.params.pre
            assert (f"export SP_TRACTOR_PHOT='{job.params.parquet}'" in exports)
            assert ("export SP_FROSTZ_SED=" in exports) is frostz
        (merge,) = r.jobs_for("final_cat_merge")
        assert "final_cat_tractor.param" in merge.shellcmd
        assert ("final_cat_frostz.param" in merge.shellcmd) is frostz


@pytest.mark.parametrize("mode, psf", MODES)
def test_every_config_a_job_names_exists(tmp_path, resolve_dag, mode, psf):
    """Photometry and photo-z have their configs and column lists for data and
    simulations alike."""
    c = _make_campaign(tmp_path / "campaign", mode, psf, tractor=TRACTOR,
                       frostz={**FROSTZ, "fused_with_tractor": False})
    with resolve_dag(c) as r:
        config_dir = r.namespace["CONFIG_DIR"]
        inis = {name for job in r.jobs if job.shellcmd
                for name in re.findall(r'-c "\$SP_CONFIG/([^"]+)"', job.shellcmd)}
        assert {"config_tile_Tr.ini", "config_tile_Frostz.ini"} <= inis
        for name in inis:
            assert (config_dir / name).is_file(), name
        for path in r.namespace["FINAL_CAT_EXTRA_PARAMS"]:
            assert path.is_file(), path


@pytest.mark.parametrize("name", [
    "masks/mask_ugriz_nside131072_n8.hsp", "inputs/aux/sfd_ebv.fits"])
def test_a_missing_input_stops_the_run_before_any_job(tmp_path, resolve_dag, name):
    c = _make_campaign(tmp_path / "campaign", tractor={"bands": "u,r"})
    (c.root / name).unlink()
    with pytest.raises(WorkflowError, match=f"{name} is missing; `sp stage` fetches"):
        with resolve_dag(c):
            pass


def test_a_run_without_the_photoz_weights_says_where_to_get_them(
        tmp_path, resolve_dag):
    c = _make_campaign(tmp_path / "campaign", tractor={"bands": "u,r"},
                       frostz_photoz=True)
    with resolve_dag(c) as r:
        for job in r.jobs_for("tile_tractor"):
            assert (f"export SP_FROSTZ_BUNDLE='{c.root}/inputs/aux/frostz_bundle.npz'"
                    in job.params.pre)
    (c.root / "inputs/aux/frostz_bundle.npz").unlink()
    with pytest.raises(WorkflowError, match="photo-z weights .* ask him or .* put it there"):
        with resolve_dag(c):
            pass


def test_a_run_of_its_own_detections_names_no_catalogue_directory(tmp_path, resolve_dag):
    c = _make_campaign(tmp_path / "campaign")
    c.config["machines"]["candide"]["data"]["inputs"]["catalogues"] = ""
    c.write_config()
    with resolve_dag(c) as r:
        assert "tile_get_catalogue" not in r.declared_rule_names
        assert r.jobs_for("tile_make_cat")
