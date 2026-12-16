"""Workflow DAG tests for counter_psf_filter."""

import subprocess
from pathlib import Path

import pytest
from snakemake.exceptions import WorkflowError

from tests.workflow.harness import Campaign


def _make_campaign(path, mode="data", psf="psfex", **extra):
    c = Campaign(path, mode, psf)
    if extra:
        c.config.update(extra)
        c.write_config()
    return c


def test_counter_psf_filter_off_leaves_tile_detect_unchanged(tmp_path, resolve_dag):
    c0 = _make_campaign(tmp_path / "off")
    c1 = _make_campaign(tmp_path / "false", counter_psf_filter=False)
    with resolve_dag(c0) as r0:
        j0 = r0.jobs_for("tile_detect")[0]
        cmd0, in0 = j0.rule.shellcmd, list(j0.rule.input.keys())
    with resolve_dag(c1) as r1:
        j1 = r1.jobs_for("tile_detect")[0]
        cmd1, in1 = j1.rule.shellcmd, list(j1.rule.input.keys())
    assert cmd0 == cmd1
    assert in0 == in1


@pytest.mark.parametrize("mode", ["data", "image_sims"])
def test_counter_psf_filter_on_wires_psf_inputs_and_shell(mode, tmp_path, resolve_dag):
    c = _make_campaign(tmp_path / mode, mode=mode, counter_psf_filter=True)
    with resolve_dag(c) as r:
        j = r.jobs_for("tile_detect")[0]
        assert "forest" in j.rule.input.keys()
        assert "psf" in j.rule.input.keys()
        assert "fe" in j.rule.input.keys()
        assert "counter_psf_filter/config_tile_Sx.ini" in j.rule.shellcmd
        assert "counter_psf_filter.py" in j.params.pre


def test_counter_psf_filter_rejects_non_psfex(tmp_path, resolve_dag):
    c = _make_campaign(tmp_path / "mccd", mode="data", psf="mccd", counter_psf_filter=True)
    with pytest.raises(WorkflowError, match="psf_model psfex"):
        with resolve_dag(c):
            pass


@pytest.mark.parametrize("cfg_sub", ["cfis", "cfis_image_sims"])
def test_sed_rewrite_matches_committed_sx_ini(cfg_sub, tmp_path):
    repo = Path(__file__).resolve().parents[2]
    src = repo / "workflow" / "config" / cfg_sub / "config_tile_Sx.ini"
    dst = tmp_path / "config_tile_Sx.ini"
    fake_cf = "/tmp/fake_cf"
    cmd = (
        f"sed 's|^DOT_CONV_FILE = \\$SP_CONFIG/gauss_3.0_7x7.conv$|"
        f"DOT_CONV_FILE = {fake_cf}/counter.conv|' '{src}' > '{dst}'"
    )
    subprocess.check_call(["bash", "-c", cmd])
    assert f"DOT_CONV_FILE = {fake_cf}/counter.conv" in dst.read_text()
    diff = subprocess.run(["diff", str(src), str(dst)], capture_output=True, text=True)
    changed = [ln for ln in diff.stdout.splitlines() if ln.startswith(("<", ">"))]
    assert len(changed) == 2


def test_counter_psf_filter_combines_with_decoupled_psf_map(tmp_path, resolve_dag):
    c = _make_campaign(
        tmp_path / "combined",
        mode="data",
        tile_detection="sextractor",
        detect_kernel="coadd_psf_map",
        detect_thresh=4.0,
        detect_segmentation="round",
        counter_psf_filter=True,
    )
    with resolve_dag(c) as r:
        j = r.jobs_for("tile_detect")[0]
        assert {"forest", "psf", "fe"}.issubset(set(j.rule.input.keys()))
        assert "detect_kernel/config_tile_Sx.ini" in j.rule.shellcmd
        assert "counter_psf_filter.py" in j.params.pre
        assert "detect_kernel.py" in j.params.pre
        assert "counter_psf_filter/counter.conv" in j.params.pre
        assert "PSF_DETECTION_DOT_SEX" in j.params.pre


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
