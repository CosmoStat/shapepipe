"""Resolved-DAG and parse-guard checks for detect_kernel / detect_thresh."""

import configparser
import subprocess

import pytest
from snakemake.exceptions import WorkflowError

from tests.workflow.harness import REPO, Campaign


@pytest.mark.parametrize(
    "overrides, match",
    [
        ({"detect_kernel": None, "detect_thresh": 4.1},
         "detect_thresh is set without detect_kernel"),
        (
            {"tile_detection": "sextractor", "detect_kernel": "bad", "detect_thresh": 1.0},
            "Invalid detect_kernel",
        ),
        (
            {"tile_detection": "sextractor", "detect_kernel": "coadd_psf"},
            "detect_kernel needs detect_thresh",
        ),
        (
            {"tile_detection": "sextractor", "detect_kernel": "coadd_psf_map", "detect_thresh": 0},
            "detect_kernel needs detect_thresh",
        ),
        (
            {"tile_detection": "sextractor", "detect_kernel": "coadd_psf_map", "detect_thresh": True},
            "detect_kernel needs detect_thresh",
        ),
        (
            {"tile_detection": "unions_catalogue", "detect_kernel": "coadd_psf_map",
             "detect_segmentation": "map"},
            "detect_segmentation: round",
        ),
        (
            {"tile_detection": "sextractor", "detect_kernel": "coadd_psf", "detect_thresh": 1.0,
             "detect_segmentation": "round"},
            "needs detect_kernel: coadd_psf_map",
        ),
        ({"detect_kernel": None, "detect_segmentation": "round"},
         "needs detect_kernel: coadd_psf_map"),
        ({"detect_segmentation": "compact"}, "Invalid detect_segmentation"),
    ],
)
def test_detect_kernel_invalid_configs_fail_at_parse(tmp_path, resolve_dag, overrides, match):
    campaign = Campaign(tmp_path / "bad", "data", "psfex")
    campaign.config.update(overrides)
    campaign.write_config()
    with pytest.raises(WorkflowError, match=match):
        with resolve_dag(campaign):
            pass


def test_detect_kernel_refuses_non_psfex(tmp_path, resolve_dag):
    campaign = Campaign(tmp_path / "fake", "image_sims", "fake")
    campaign.config.update(
        {"tile_detection": "sextractor", "detect_kernel": "coadd_psf_map", "detect_thresh": 4.1}
    )
    campaign.write_config()
    with pytest.raises(WorkflowError, match="psf_model psfex only"):
        with resolve_dag(campaign):
            pass


def _detect_summary(dag):
    jobs = {}
    for j in dag.jobs:
        if j.rule.name == "tile_detect":
            jobs[j.wildcards.tile] = dict(
                mem_mb=j.resources["mem_mb"],
                input_keys=set(j.input.keys()),
                pre=j.params.pre,
                shell=j.shellcmd,
            )
    return jobs


def test_detect_kernel_coadd_psf_map_wires_tile_detect(tmp_path, resolve_dag):
    base = Campaign(tmp_path / "base", "data", "psfex")
    base.config["detect_kernel"] = None
    base.write_config()
    with resolve_dag(base) as base_dag:
        base_det = _detect_summary(base_dag)

    mapped = Campaign(tmp_path / "mapped", "data", "psfex")
    mapped.config.update(
        {"tile_detection": "sextractor", "detect_kernel": "coadd_psf_map", "detect_thresh": 4.1,
         "detect_segmentation": "map"}
    )
    mapped.write_config()
    with resolve_dag(mapped) as map_dag:
        map_det = _detect_summary(map_dag)

    assert set(base_det) == set(map_det) and len(base_det) == 2
    for tile in base_det:
        b, m = base_det[tile], map_det[tile]
        assert b["mem_mb"] == 7000
        assert m["mem_mb"] == b["mem_mb"] + 3000
        assert "forest" not in b["input_keys"]
        assert "forest" in m["input_keys"]
        assert "psf" in m["input_keys"]
        assert "detect_kernel.py --kind coadd_psf_map" in m["pre"]
        assert "--weight" in m["pre"] and "--det-out" in m["pre"]
        assert "DETECTION_IMAGE = True" in m["pre"]
        assert "FILTER           N" in m["pre"]
        assert "$SP_RUN/detect_kernel/config_tile_Sx.ini" in m["shell"]
        assert 'rm -rf "/local/scratch/sp-detect-' in m["shell"]


def test_detect_kernel_coadd_psf_keeps_mem_and_wires_conv(tmp_path, resolve_dag):
    campaign = Campaign(tmp_path / "coadd_psf", "data", "psfex")
    campaign.config.update(
        {"tile_detection": "sextractor", "detect_kernel": "coadd_psf", "detect_thresh": 0.68}
    )
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        det = _detect_summary(dag)
    assert len(det) == 2
    for info in det.values():
        assert info["mem_mb"] == 7000
        assert {"forest", "psf"}.issubset(info["input_keys"])
        assert "detect_kernel.py --kind coadd_psf" in info["pre"]
        assert "DOT_CONV_FILE =" in info["pre"]
        assert "$SP_RUN/detect_kernel/config_tile_Sx.ini" in info["shell"]
        assert "sp-detect-" not in info["shell"]


@pytest.mark.parametrize(
    "kind, thresh, segmentation",
    [("coadd_psf", 0.68, None),
     ("coadd_psf_map", 4.1, "map"), ("coadd_psf_map", 4.1, "round")],
)
def test_detect_kernel_sed_rewrites_match_committed_configs(
    tmp_path, resolve_dag, kind, thresh, segmentation
):
    """Execute the sed/diff verification block emitted by tile_detect against committed configs."""
    campaign = Campaign(tmp_path / kind, "data", "psfex")
    campaign.config.update(
        {"tile_detection": "sextractor", "detect_kernel": kind, "detect_thresh": thresh}
    )
    if segmentation:
        campaign.config.update(detect_segmentation=segmentation, counter_psf_filter=False)
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        job = next(j for j in dag.jobs if j.rule.name == "tile_detect")
        pre = job.params.pre

    # Extract only the sed + diff validation lines (skip python detect_kernel.py)
    lines = pre.splitlines()
    sed_idx = next(i for i, ln in enumerate(lines) if ln.startswith("sed "))
    end_idx = next(i for i, ln in enumerate(lines[sed_idx:], sed_idx) if ln.startswith("rm -rf \"$SP_RUN/output/"))
    kd = tmp_path / f"kd_{kind}"
    kd.mkdir()
    script = "\n".join(
        [
            "set -euo pipefail",
            f'export SP_CONFIG="{REPO / "workflow" / "config" / "cfis"}"',
            f'_kd="{kd}"',
            *lines[sed_idx:end_idx],
        ]
    )
    res = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
    assert res.returncode == 0, f"sed/diff guard failed:\n{res.stderr}\n{script}"
    ini = configparser.ConfigParser(interpolation=None)
    ini.read(kd / "config_tile_Sx.ini")
    section = ini["SEXTRACTOR_RUNNER"]
    if segmentation == "round":
        assert section["DETECTION_IMAGE"] == "False"
        assert section["DOT_SEX_FILE"] == "$SP_CONFIG/default_tile.sex"
        assert section["PSF_DETECTION_DOT_SEX"] == str(kd / "default_tile.sex")
        assert "CFIS_detect" in section["FILE_PATTERN"]
    else:
        assert "PSF_DETECTION_DOT_SEX" not in section
