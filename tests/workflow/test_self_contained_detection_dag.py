"""Workflow DAG and staging tests for self-contained Stage 2 detection."""

import importlib.util
import sys

import pytest
from snakemake.exceptions import WorkflowError

from shapepipe.pipeline.config import CustomParser
from tests.workflow.harness import REPO, Campaign


def _make_campaign(path, mode="data", psf="psfex", **extra):
    c = Campaign(path, mode, psf)
    if extra:
        c.config.update(extra)
        c.write_config()
    return c


def test_native_detection_cols_off_leaves_dag_unchanged(
    tmp_path, resolve_dag
):
    """Turning native_detection_cols off leaves the resolved DAG identical."""
    c0 = _make_campaign(tmp_path / "off")
    c1 = _make_campaign(tmp_path / "false", native_detection_cols=False)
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
    c = _make_campaign(tmp_path)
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
            {"tile_detection": "sextractor", "native_detection_cols": True},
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


def test_stage_cadc_skips_megapipe_catalogues_when_disabled(tmp_path):
    """Verify stage_cadc omits MegaPipe catalogues when disabled."""
    scripts = REPO / "workflow" / "scripts"
    sys.path.insert(0, str(scripts))
    try:
        spec = importlib.util.spec_from_file_location(
            "_stage_cadc", scripts / "stage_cadc.py"
        )
        sc = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(sc)
    finally:
        sys.path.remove(str(scripts))

    inputs = {"tiles": str(tmp_path / "t"), "exposures": str(tmp_path / "e")}
    paths = sc.tile_paths("255.290", inputs, include_catalogues=False)
    assert [p.name for p in paths] == [
        "CFIS.255.290.r.fits",
        "CFIS.255.290.r.weight.fits.fz",
    ]
    full = sc.tile_paths(
        "255.290",
        {**inputs, "catalogues": str(tmp_path / "c")},
        include_catalogues=True,
    )
    assert len(full) == 4
    # staged() with include_catalogues=False must not require inputs.catalogues
    assert sc.staged(["255.290"], inputs, include_catalogues=False) is False


@pytest.mark.parametrize("frostz", [False, True])
def test_tractor_products_outlive_tile_cleanup(tmp_path, resolve_dag, frostz):
    """With Tractor on (alone or fused with frostz), `all` asks for the
    published photometry, not the work-tree manifest clean_tile removes, and
    clean_tile waits for Tractor."""
    extra = dict(tractor_photometry=True)
    if frostz:
        extra.update(frostz_photoz=True, frostz={"fused_with_tractor": True})
    c = _make_campaign(tmp_path / f"tractor-{frostz}", **extra)
    with resolve_dag(c) as r:
        targets = {str(f) for f in r.jobs_for("all")[0].input}
        for job in r.jobs_for("tile_tractor"):
            tile = job.wildcards.tile
            phot = {str(f) for f in job.output if str(f).endswith(".parquet")}
            assert phot and phot <= targets
            assert str(c.tile_manifest(tile, "tile_tractor")) not in targets
            clean = next(j for j in r.jobs_for("clean_tile")
                         if j.wildcards.tile == tile)
            assert phot <= {str(f) for f in clean.input}
