"""Workflow DAG tests for counter_psf_filter and catalogue join tolerances."""

import configparser
import subprocess

import pytest
from snakemake.exceptions import WorkflowError

from tests.workflow.harness import REPO, Campaign


def _make_campaign(path, mode="data", psf="psfex", **extra):
    c = Campaign(path, mode, psf)
    if extra:
        c.config.update(extra)
        c.write_config()
    return c


def test_counter_psf_filter_follows_the_detection_kernel(tmp_path, resolve_dag):
    """Without a kernel it is off, as setting it false makes it."""
    c0 = _make_campaign(tmp_path / "off", detect_kernel=None)
    c1 = _make_campaign(tmp_path / "false", detect_kernel=None, counter_psf_filter=False)
    with resolve_dag(c0) as r0:
        j0 = r0.jobs_for("tile_detect")[0]
        snap0 = (
            j0.shellcmd.replace(str(c0.root), "<ROOT>"),
            j0.params.pre.replace(str(c0.root), "<ROOT>"),
            j0.params.script_hash,
            list(j0.input.keys()),
        )
    with resolve_dag(c1) as r1:
        j1 = r1.jobs_for("tile_detect")[0]
        snap1 = (
            j1.shellcmd.replace(str(c1.root), "<ROOT>"),
            j1.params.pre.replace(str(c1.root), "<ROOT>"),
            j1.params.script_hash,
            list(j1.input.keys()),
        )
    assert snap0 == snap1
    assert "counter_psf_filter" not in snap0[0]
    assert "counter_psf_filter" not in snap0[1]
    assert "SP_MATCH_RADIUS" not in snap0[1]
    assert "SP_MATCH_MIN_FRACTION" not in snap0[1]


@pytest.mark.parametrize(
    "mode,extra",
    [
        ("data", {"detect_kernel": None}),
        ("image_sims", {"detect_kernel": None}),
    ],
)
def test_counter_psf_filter_on_wires_psf_inputs_shell_and_script_hash(
    mode, extra, tmp_path, resolve_dag
):
    c_off = _make_campaign(tmp_path / f"{mode}_off", mode=mode, **extra)
    c_on = _make_campaign(
        tmp_path / f"{mode}_on", mode=mode, counter_psf_filter=True, **extra
    )
    with resolve_dag(c_off) as r_off:
        j_off = r_off.jobs_for("tile_detect")[0]
        hash_off = j_off.params.script_hash
    with resolve_dag(c_on) as r_on:
        j_on = r_on.jobs_for("tile_detect")[0]
        assert {"forest", "psf", "fe"}.issubset(set(j_on.input.keys()))
        assert "counter_psf_filter/config_tile_Sx.ini" in j_on.shellcmd
        assert "counter_psf_filter.py" in j_on.params.pre
        assert j_on.params.script_hash != hash_off


def test_counter_psf_filter_rejects_non_psfex(tmp_path, resolve_dag):
    c = _make_campaign(
        tmp_path / "mccd",
        mode="data",
        psf="mccd",
        tile_detection="sextractor",
        counter_psf_filter=True,
    )
    with pytest.raises(WorkflowError, match="psf_model psfex"):
        with resolve_dag(c):
            pass


def test_counter_psf_filter_standalone_rejects_unions_catalogue(tmp_path, resolve_dag):
    c = _make_campaign(
        tmp_path / "bad_join",
        mode="data",
        tile_detection="unions_catalogue",
        counter_psf_filter=True,
    )
    with pytest.raises(WorkflowError, match="detect_segmentation: round"):
        with resolve_dag(c):
            pass


@pytest.mark.parametrize("cfg_sub", ["cfis", "cfis_image_sims"])
def test_emitted_sed_rewrite_matches_committed_sx_ini(cfg_sub, tmp_path, resolve_dag):
    """Execute the actual sed/diff guard emitted by tile_detect against committed inis."""
    mode = "data" if cfg_sub == "cfis" else "image_sims"
    extra = {"tile_detection": "sextractor"} if mode == "data" else {}
    c = _make_campaign(
        tmp_path / cfg_sub, mode=mode, detect_kernel=None, counter_psf_filter=True, **extra
    )
    with resolve_dag(c) as r:
        pre = r.jobs_for("tile_detect")[0].params.pre

    lines = pre.splitlines()
    sed_idx = next(i for i, ln in enumerate(lines) if ln.startswith("sed "))
    end_idx = next(
        i for i, ln in enumerate(lines[sed_idx:], sed_idx)
        if ln.startswith('rm -rf "$SP_RUN/output/')
    )
    cf_dir = tmp_path / f"cf_{cfg_sub}"
    cf_dir.mkdir()
    script = "\n".join(
        [
            "set -euo pipefail",
            f'export SP_CONFIG="{REPO / "workflow" / "config" / cfg_sub}"',
            f'_cf="{cf_dir}"',
            *lines[sed_idx:end_idx],
        ]
    )
    res = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
    assert res.returncode == 0, f"sed/diff guard failed:\n{res.stderr}\n{script}"
    ini = configparser.ConfigParser(interpolation=None)
    ini.read(cf_dir / "config_tile_Sx.ini")
    assert ini["SEXTRACTOR_RUNNER"]["DOT_CONV_FILE"] == str(cf_dir / "counter.conv")


@pytest.mark.parametrize("cfg_sub", ["cfis", "cfis_image_sims"])
def test_combined_emitted_sed_rewrite_matches_committed_sx_ini(
    cfg_sub, tmp_path, resolve_dag
):
    """Execute the combined counter_psf_filter + coadd_psf_map + round sed/diff guard."""
    mode = "data" if cfg_sub == "cfis" else "image_sims"
    extra = {"tile_detection": "sextractor"} if mode == "data" else {}
    c = _make_campaign(
        tmp_path / f"comb_{cfg_sub}",
        mode=mode,
        detect_kernel="coadd_psf_map",
        detect_thresh=4.0,
        detect_segmentation="round",
        counter_psf_filter=True,
        **extra,
    )
    with resolve_dag(c) as r:
        pre = r.jobs_for("tile_detect")[0].params.pre

    lines = pre.splitlines()
    sed_idx = next(i for i, ln in enumerate(lines) if ln.startswith("sed "))
    end_idx = next(
        i for i, ln in enumerate(lines[sed_idx:], sed_idx)
        if ln.startswith('rm -rf "$SP_RUN/output/')
    )
    run_dir = tmp_path / f"run_{cfg_sub}"
    kd_dir = run_dir / "detect_kernel"
    kd_dir.mkdir(parents=True)
    script = "\n".join(
        [
            "set -euo pipefail",
            f'export SP_CONFIG="{REPO / "workflow" / "config" / cfg_sub}"',
            f'export SP_RUN="{run_dir}"',
            f'_kd="{kd_dir}"',
            *lines[sed_idx:end_idx],
        ]
    )
    res = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
    assert res.returncode == 0, f"combined sed/diff guard failed:\n{res.stderr}\n{script}"
    ini = configparser.ConfigParser(interpolation=None)
    ini.read(kd_dir / "config_tile_Sx.ini")
    sx = ini["SEXTRACTOR_RUNNER"]
    assert sx["DETECTION_IMAGE"] == "False"
    assert sx["DOT_CONV_FILE"] == f"{run_dir}/counter_psf_filter/counter.conv"
    assert sx["PSF_DETECTION_DOT_SEX"] == str(kd_dir / "default_tile.sex")


def test_decoupled_counter_filter_combines_under_unions_catalogue_with_join_knobs(
    tmp_path, resolve_dag
):
    c = _make_campaign(
        tmp_path / "decoupled_join",
        mode="data",
        tile_detection="unions_catalogue",
        detect_kernel="coadd_psf_map",
        detect_thresh=4.0,
        detect_segmentation="round",
        counter_psf_filter=True,
        unions_match_radius=3.0,
        unions_match_min_fraction=0.95,
    )
    with resolve_dag(c) as r:
        j = r.jobs_for("tile_detect")[0]
        assert {"forest", "psf", "fe", "cat"}.issubset(set(j.input.keys()))
        assert "detect_kernel/config_tile_Sx.ini" in j.shellcmd
        assert "detect_kernel.py" in j.params.pre
        assert "--counter-conv" in j.params.pre
        assert "counter_psf_filter/counter.conv" in j.params.pre
        assert "PSF_DETECTION_DOT_SEX" in j.params.pre
        assert "SP_MATCH_RADIUS" in j.params.pre and "3.0" in j.params.pre
        assert "SP_MATCH_MIN_FRACTION" in j.params.pre and "0.95" in j.params.pre


@pytest.mark.parametrize(
    "overrides,match",
    [
        ({"unions_match_radius": 0}, "unions_match_radius must be a positive"),
        ({"unions_match_radius": True}, "unions_match_radius must be a positive"),
        ({"unions_match_min_fraction": 1.5}, "unions_match_min_fraction must be in"),
        (
            {"tile_detection": "sextractor", "unions_match_radius": 3.0},
            "require tile_detection: unions_catalogue",
        ),
    ],
)
def test_unions_match_knobs_reject_invalid_configs(overrides, match, tmp_path, resolve_dag):
    c = _make_campaign(tmp_path / "bad_match", mode="data", **overrides)
    with pytest.raises(WorkflowError, match=match):
        with resolve_dag(c):
            pass


def test_counter_psf_filter_rejects_non_decoupled_detect_kernel(tmp_path, resolve_dag):
    c = _make_campaign(
        tmp_path / "bad_combo",
        mode="data",
        tile_detection="sextractor",
        detect_kernel="coadd_psf_map",
        detect_thresh=4.0,
        detect_segmentation="map",
        counter_psf_filter=True,
    )
    with pytest.raises(WorkflowError, match="only combines with"):
        with resolve_dag(c):
            pass
