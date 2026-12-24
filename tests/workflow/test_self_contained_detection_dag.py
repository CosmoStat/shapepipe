"""Workflow DAG and staging tests for self-contained Stage 2 detection."""

import re

import pytest
from snakemake.exceptions import WorkflowError

from shapepipe.pipeline.config import CustomParser
from tests.workflow.harness import MODES, REPO, Campaign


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


def test_default_detection_reads_the_psf_and_no_catalogue(tmp_path, resolve_dag):
    """By default objects are chosen on the PSF-filtered tile and outlined through
    the counter-stretched filter, with the native columns and detection on each
    metacalibrated image, and no UNIONS catalogue."""
    gaia = tmp_path / "gaia_stars.npz"
    gaia.write_bytes(b"placeholder")
    c = _make_campaign(tmp_path / "selfdet", gaia_star_cat=str(gaia))
    with resolve_dag(c) as r:
        assert not r.jobs_for("tile_get_catalogue")
        j = r.jobs_for("tile_detect")[0]
        assert "cat" not in j.input.keys()
        assert {"forest", "psf", "fe"}.issubset(set(j.input.keys()))
        assert "SP_NATIVE_DETECTION_COLS='True'" in j.params.pre
        assert f"SP_GAIA_STAR_CAT='{gaia}'" in j.params.pre
        assert "detect_kernel.py --kind coadd_psf_map" in j.params.pre
        assert "DETECT_THRESH    4.0" in j.params.pre
        assert "PSF_DETECTION_DOT_SEX" in j.params.pre
        assert "--counter-strength 0.6" in j.params.pre
        assert j.resources["mem_mb"] == 13000
        m = r.jobs_for("final_cat_merge")[0]
        assert "final_cat_native.param" in m.shellcmd
        # Detection repeated on each metacalibrated image comes with it.
        assert "final_cat_per_image.param" in m.shellcmd
        for ng in r.jobs_for("tile_ngmix"):
            assert "config_tile_Ng_per_image.ini" in ng.shellcmd
            assert "SP_SINGLE_EPOCH_DIR" not in ng.params.pre


def test_per_image_detection_reads_the_exposures(tmp_path, resolve_dag):
    """ngmix sees the exposure forest and a split of the patches, only the PSFs
    are interpolated at the tile's objects, and an exposure is cleaned only
    after the final catalogue of every tile on it."""
    c = _make_campaign(
        tmp_path, per_image_detection=True, ngmix_backend="numba",
        metacal_noise="fusion", psf_star_thresh=17,
    )
    with resolve_dag(c) as r:
        for ng in r.jobs_for("tile_ngmix"):
            forest = c.tile_manifest(ng.wildcards.tile, "x").parents[1] / "exp_forest"
            assert f"export SP_EXP='{forest}'" in ng.params.pre
            assert "export SP_PSF_STAR_THRESH='17'" in ng.params.pre
            assert "SP_TILE_VIGNETS_MODULES" not in ng.params.pre
        for job in r.jobs_for("tile_vignets"):
            assert "--patches --n-chunks" in job.params.pre
            assert "SP_TILE_VIGNETS_MODULES='psfex_interp_runner'" in job.params.pre
        cleaned = r.jobs_for("clean_exposure")
        assert {j.wildcards.exp for j in cleaned} <= set(c.exposures)
        for job in cleaned:
            tiles = [t for t, e in c.ready.items() if job.wildcards.exp in e]
            inputs = set(map(str, job.input))
            assert {str(c.final_cat(t)) for t in tiles} <= inputs
            assert not any("tile_vignets" in i for i in inputs)


@pytest.mark.parametrize("chain,psf", [("cfis", "psfex"), ("cfis_image_sims", "fake")])
def test_the_vignettes_stage_can_interpolate_the_psfs_alone(chain, psf, monkeypatch):
    """Its modules are the PSF's interpolation and the stamps, or the first."""
    config = CustomParser()
    config.read(REPO / f"workflow/config/{chain}/config_tile_PiViVi_{psf}.ini")
    modules = lambda: config.getexpanded("EXECUTION", "MODULE").split(", ")
    monkeypatch.delenv("SP_TILE_VIGNETS_MODULES", raising=False)
    assert modules() == [f"{psf}_interp_runner", "vignetmaker_runner"]
    monkeypatch.setenv("SP_TILE_VIGNETS_MODULES", f"{psf}_interp_runner")
    assert modules() == [f"{psf}_interp_runner"]


def test_per_image_detection_on_simulations_with_the_true_psf(tmp_path, resolve_dag):
    """Simulated tiles with a given PSF are searched the same way."""
    c = _make_campaign(
        tmp_path, mode="image_sims", psf="fake", per_image_detection=True,
        ngmix_backend="numba", metacal_noise="fusion",
    )
    with resolve_dag(c) as r:
        for ng in r.jobs_for("tile_ngmix"):
            assert "config_tile_Ng_per_image.ini" in ng.shellcmd
            assert "export SP_PSF='fake'" in ng.params.pre
            assert "export PSF_DICT=" in ng.params.pre
        for job in r.jobs_for("tile_vignets"):
            assert "SP_TILE_VIGNETS_MODULES='fake_interp_runner'" in job.params.pre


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


@pytest.mark.parametrize("extra, args", [
    ({}, ["--pattern star_split_ratio_90"]),
    ({"psf_star_selection": "star_selection_hsm_gaia"}, []),
    ({"psf_star_thresh": 12}, ["--pattern star_split_ratio_90", "--star-thresh 12"]),
])
@pytest.mark.parametrize("kernel", ["coadd_psf_map", None])
def test_detection_takes_the_psf_models_the_shapes_take(
        tmp_path, resolve_dag, extra, args, kernel):
    """The detection scripts are told how the PSF files are named, which follows
    the held-out fraction, and the fewest stars a model may rest on."""
    c = _make_campaign(tmp_path / "campaign", detect_kernel=kernel,
                       counter_psf_filter=True, **extra)
    with resolve_dag(c) as r:
        pre = r.jobs_for("tile_detect")[0].params.pre
    for option in ("--pattern", "--star-thresh"):
        assert pre.count(option) == sum(a.startswith(option) for a in args)
    assert all(a in pre for a in args)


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
        (
            {"per_image_detection": True, "ngmix_backend": "numba",
             "metacal_noise": "fusion", "stamp_phase": False},
            "needs .* stamp_phase",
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


def _phot_fixtures(root):
    bands = root / "bands_ugiz"
    bands.mkdir(exist_ok=True)
    dust = root / "sfd.fits"
    dust.touch()
    bundle = root / "bundle.npz"
    bundle.touch()
    tr_dir = root / "tractor_tables"
    tr_dir.mkdir(exist_ok=True)
    return (
        {"band_dirs": [str(bands)], "bands": "u,g,r,i,z", "dust_map": str(dust)},
        {"bundle": str(bundle)},
        str(tr_dir),
    )


@pytest.mark.parametrize("case, rules", [
    ("none", set()),
    ("dust_only", set()),
    ("tractor", {"tile_tractor"}),
    ("tractor_off", set()),
    ("fused", {"tile_tractor"}),
    ("fused_default_bundle", {"tile_tractor"}),
    ("split", {"tile_tractor", "tile_frostz"}),
    ("frostz_only", {"tile_frostz"}),
])
def test_photometry_and_photoz_follow_their_inputs(
        tmp_path, resolve_dag, case, rules):
    """Naming tractor.bands and frostz.bundle (or frostz_photoz) turns those
    stages on; without them the campaign measures shapes alone."""
    tractor, frostz, tr_dir = _phot_fixtures(tmp_path)
    extra = {
        "none": {},
        "dust_only": {"tractor": {"dust_map": tractor["dust_map"]}},
        "tractor": {"tractor": tractor},
        "tractor_off": {"tractor": tractor, "tractor_photometry": False},
        "fused": {"tractor": tractor, "frostz": frostz, "gaia_colour_cat": "none"},
        "fused_default_bundle": {
            "tractor": {"bands": "u,r"}, "frostz_photoz": True,
            "gaia_colour_cat": "none",
        },
        "split": {"tractor": tractor, "frostz": {**frostz, "fused_with_tractor": False},
                  "gaia_colour_cat": "none"},
        "frostz_only": {"frostz": {**frostz, "tractor_dir": tr_dir},
                        "gaia_colour_cat": "none"},
    }[case]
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
    ({"frostz": {"bundle": "$base_dir/inputs/aux/frostz_bundle-v1-own.npz"}},
     r"tractor\.bands .*frostz\.tractor_dir"),
    ({"tractor": {"band_dirs": ["/bands"]}}, r"needs tractor\.bands"),
    ({"tractor": {"bands": "r,i", "dust_map": ""},
      "frostz": {"bundle": "$base_dir/inputs/aux/frostz_bundle-v1-own.npz"}},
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
    tractor, _, _ = _phot_fixtures(tmp_path)
    c = _make_campaign(tmp_path / "campaign",
                       tractor={**tractor, "n_cell": 7, "min_psf_stars": 9,
                                "weightless_bands": "i"})
    with resolve_dag(c) as r:
        for job in r.jobs_for("tile_tractor"):
            lines = job.params.pre.split("\n")
            assert f"export SP_TRACTOR_BAND_DIRS='{tractor['band_dirs'][0]}'" in lines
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
    tractor, frostz, _ = _phot_fixtures(tmp_path)
    c = _make_campaign(tmp_path / "campaign", psfex_reg_prior=prior,
                       tractor=tractor,
                       frostz={**frostz, "fused_with_tractor": fused},
                       gaia_colour_cat="none")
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
    tractor, frostz_cfg, _ = _phot_fixtures(tmp_path)
    c = _make_campaign(tmp_path / f"tractor-{frostz}", tractor=tractor,
                       **({"frostz": frostz_cfg, "gaia_colour_cat": "none"} if frostz else {}))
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
    tractor, frostz, _ = _phot_fixtures(tmp_path)
    c = _make_campaign(tmp_path / "campaign", mode, psf, tractor=tractor,
                       frostz={**frostz, "fused_with_tractor": False},
                       gaia_colour_cat="none")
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
    "masks/mask_ugriz_nside131072_n8.hsp",
    "inputs/aux/sfd_ebv.fits",
    "inputs/aux/frostz_bundle-v1-own.npz",
])
def test_a_missing_input_stops_the_run_before_any_job(tmp_path, resolve_dag, name):
    c = _make_campaign(tmp_path / "campaign", tractor={"bands": "u,r"},
                       frostz_photoz=True, gaia_colour_cat="none")
    (c.root / name).unlink()
    with pytest.raises(WorkflowError, match=f"{name} is missing; `sp stage` fetches"):
        with resolve_dag(c):
            pass


def test_default_photoz_weights_resolve_to_inputs_aux_and_custom_path_is_checked(
        tmp_path, resolve_dag):
    c = _make_campaign(tmp_path / "campaign", tractor={"bands": "u,r"},
                       frostz_photoz=True, gaia_colour_cat="none")
    with resolve_dag(c) as r:
        for job in r.jobs_for("tile_tractor"):
            assert (f"export SP_FROSTZ_BUNDLE='{c.root}/inputs/aux/frostz_bundle-v1-own.npz'"
                    in job.params.pre)
    c2 = _make_campaign(tmp_path / "custom", tractor={"bands": "u,r"},
                        frostz={"bundle": str(tmp_path / "missing.npz")},
                        gaia_colour_cat="none")
    with pytest.raises(WorkflowError, match=r"frostz\.bundle: .*missing\.npz does not exist"):
        with resolve_dag(c2):
            pass


def test_a_run_of_its_own_detections_names_no_catalogue_directory(tmp_path, resolve_dag):
    c = _make_campaign(tmp_path / "campaign")
    c.config["machines"]["candide"]["data"]["inputs"]["catalogues"] = ""
    c.write_config()
    with resolve_dag(c) as r:
        assert "tile_get_catalogue" not in r.declared_rule_names
        assert r.jobs_for("tile_make_cat")
