"""Unit tests for disjoint 50/50 spatially-stratified star-split PSF mode."""

import os
from pathlib import Path
from unittest import mock

import numpy as np
import pytest

from shapepipe.modules.psfex_reg_package import psfex_reg as reg
from shapepipe.modules.psfex_reg_package import star_field
from shapepipe.modules.setools_package.setools import SETools, _stratified_half_split


def test_stratified_half_split_exact_partition_and_balance():
    rng = np.random.default_rng(42)
    for n in [0, 1, 2, 3, 4, 5, 6, 7, 15, 24, 31, 60, 121]:
        x = rng.uniform(1.0, 2048.0, size=n)
        y = rng.uniform(1.0, 4612.0, size=n)
        a, b = _stratified_half_split(x, y, seed=12345 + n)
        assert len(a) + len(b) == n
        assert abs(len(a) - len(b)) <= 1
        assert set(a.tolist()).isdisjoint(set(b.tolist()))
        assert set(a.tolist()) | set(b.tolist()) == set(range(n))
        # Deterministic for fixed seed
        a2, b2 = _stratified_half_split(x, y, seed=12345 + n)
        np.testing.assert_array_equal(a, a2)
        np.testing.assert_array_equal(b, b2)


def test_stratified_half_split_symmetry_and_spatial_balance():
    rng = np.random.default_rng(7)
    n = 48
    x = rng.uniform(0.0, 2048.0, size=n)
    y = rng.uniform(0.0, 4612.0, size=n)
    counts_a = np.zeros(n, dtype=int)
    n_trials = 600
    for s in range(n_trials):
        a, _ = _stratified_half_split(x, y, seed=s)
        counts_a[a] += 1
    frac = counts_a / n_trials
    assert np.all(np.abs(frac - 0.5) < 0.08)

    # Quadrant balance is tighter than unstratified random permutations.
    qx = x >= 1024.0
    qy = y >= 2306.0
    quad = qx.astype(int) + 2 * qy.astype(int)
    imbal_strat, imbal_rand = [], []
    for s in range(200):
        a, b = _stratified_half_split(x, y, seed=1000 + s)
        imbal_strat.append(
            sum(abs((quad[a] == q).sum() - (quad[b] == q).sum()) for q in range(4))
        )
        perm = np.random.RandomState(1000 + s).permutation(n)
        ra, rb = perm[: n // 2], perm[n // 2 :]
        imbal_rand.append(
            sum(abs((quad[ra] == q).sum() - (quad[rb] == q).sum()) for q in range(4))
        )
    assert np.mean(imbal_strat) < 0.5 * np.mean(imbal_rand)


def test_setools_rand_split_ab_complementary(tmp_path, monkeypatch):
    rng = np.random.default_rng(99)
    n = 55
    dtype = np.dtype(
        [
            ("NUMBER", "i4"),
            ("XWIN_IMAGE", "f8"),
            ("YWIN_IMAGE", "f8"),
            ("FLAGS", "i4"),
        ]
    )
    cat = np.zeros(n, dtype=dtype)
    cat["NUMBER"] = np.arange(1, n + 1)
    cat["XWIN_IMAGE"] = rng.uniform(1.0, 2048.0, size=n)
    cat["YWIN_IMAGE"] = rng.uniform(1.0, 4612.0, size=n)
    cat["FLAGS"] = 0

    cfg = tmp_path / "split.setools"
    cfg.write_text(
        "[MASK:stars]\nFLAGS == 0\n\n[RAND_SPLIT:star_split]\nRATIO = 10\nMASK = stars\n"
    )

    def run_half(half):
        if half is None:
            monkeypatch.delenv("SP_STAR_SPLIT_HALF", raising=False)
        else:
            monkeypatch.setenv("SP_STAR_SPLIT_HALF", half)
        se = SETools(cat, str(tmp_path), "-2575638-12", str(cfg), cat_file=False)
        se.read()
        se._make_mask()
        se._make_rand_split()
        return se.rand_split["star_split"]

    res_a = run_half("A")
    res_b = run_half("B")
    res_full = run_half(None)

    train_a, rsv_a = res_a["ratio_90"], res_a["ratio_10"]
    train_b, rsv_b = res_b["ratio_90"], res_b["ratio_10"]

    # Exact complement: A's train == B's reserve, A's reserve == B's train
    np.testing.assert_array_equal(train_a, rsv_b)
    np.testing.assert_array_equal(rsv_a, train_b)
    assert set(train_a.tolist()).isdisjoint(set(train_b.tolist()))
    assert set(train_a.tolist()) | set(train_b.tolist()) == set(range(n))
    assert abs(len(train_a) - len(train_b)) <= 1

    # Unset mode keeps the original 90/10 split sizes
    assert len(res_full["ratio_10"]) == int(np.ceil(n * 0.10))
    assert len(res_full["ratio_90"]) == n - len(res_full["ratio_10"])


def test_star_field_train_only_never_reads_reserve():
    """With train_only=True, reserve path is never read and slots 0 and 1 match."""
    # Construct a tiny synthetic 1-CCD Gaussian PSF and synthetic training stars.
    ny, nx = 31, 31
    yy, xx = np.mgrid[:ny, :nx] - (ny - 1) / 2.0
    sigma = 2.5
    base = np.exp(-0.5 * (xx**2 + yy**2) / sigma**2)
    base /= base.sum()
    modes = np.zeros((6, ny, nx), dtype=float)
    modes[0] = base

    rng = np.random.default_rng(123)
    n_train = 15
    pos = np.column_stack([rng.uniform(100, 1900, n_train), rng.uniform(100, 4500, n_train)])
    offsets = np.zeros((n_train, 2))
    snr = np.full(n_train, 80.0)
    # Slightly sheared copies of base as star vignets
    vignets = np.repeat(base[None, :, :], n_train, axis=0)
    masks = np.zeros_like(vignets, dtype=bool)

    def fake_read_stars(path):
        if path == "FORBIDDEN_RESERVE":
            raise AssertionError("reserve catalogue must not be read when train_only=True")
        return pos, offsets, snr, vignets, masks

    ccds = {
        0: {
            "modes": modes,
            "sampling": 1.0,
            "accepted": pos,
            "train": "TRAIN_ONLY",
            "reserve": "FORBIDDEN_RESERVE",
        }
    }
    with mock.patch.object(star_field, "read_stars", side_effect=fake_read_stars):
        grids = star_field.star_fields(ccds, train_only=True)

    assert 0 in grids
    assert grids[0].shape == (2, 3, star_field.GRID_NY, star_field.GRID_NX)
    np.testing.assert_array_equal(grids[0][0], grids[0][1])


def test_allocation_psf_gate_expands_env_default():
    import sys

    wf_scripts = str(Path(__file__).resolve().parents[2] / "workflow" / "scripts")
    if wf_scripts not in sys.path:
        sys.path.insert(0, wf_scripts)
    import allocation

    tile_ini = (
        Path(__file__).resolve().parents[2]
        / "workflow"
        / "config"
        / "cfis"
        / "config_tile_PiViVi_psfex.ini"
    )
    headers = {
        "1000-0": {"ACCEPTED": 15, "CHI2": 1.1, "RSV_OK": True},
        "1000-1": {"ACCEPTED": 10, "CHI2": 1.1, "RSV_OK": True},
    }
    gate_default = allocation.psf_gate(headers, tile_ini)
    assert gate_default["thresholds"]["STAR_THRESH"] == 22.0
    assert set(gate_default["declined"]) == {"1000-0", "1000-1"}

    gate_12 = allocation.psf_gate(headers, tile_ini, star_thresh=12)
    assert gate_12["thresholds"]["STAR_THRESH"] == 12.0
    assert set(gate_12["declined"]) == {"1000-1"}


def test_config_ini_expansion_default_and_star_split(monkeypatch):
    from shapepipe.pipeline.config import CustomParser

    cfg_dir = Path(__file__).resolve().parents[2] / "workflow" / "config" / "cfis"
    for var in (
        "SP_EXP_PSF_MODULES",
        "SP_TILE_VIGNETS_MODULES",
        "SP_PSF_STAR_THRESH",
        "SP_PSFEX_REG_STAR_THRESH",
        "SP_STAR_SPLIT_HALF",
    ):
        monkeypatch.delenv(var, raising=False)

    exp_cfg = CustomParser()
    exp_cfg.read(cfg_dir / "config_exp_psfex.ini")
    assert exp_cfg.getlist("EXECUTION", "MODULE") == [
        "sextractor_runner",
        "mask_query_runner",
        "setools_runner",
        "star_colour_runner",
        "psfex_runner",
        "psfex_reg_runner",
        "psfex_interp_runner",
    ]
    assert int(exp_cfg.getexpanded("PSFEX_REG_RUNNER", "STAR_THRESH")) == 20
    assert int(exp_cfg.getexpanded("PSFEX_INTERP_RUNNER", "STAR_THRESH")) == 22
    assert exp_cfg.getexpanded("PSFEX_REG_RUNNER", "STAR_SPLIT_HALF") == ""

    tile_cfg = CustomParser()
    tile_cfg.read(cfg_dir / "config_tile_PiViVi_psfex.ini")
    assert tile_cfg.getlist("EXECUTION", "MODULE") == [
        "psfex_interp_runner",
        "vignetmaker_runner",
    ]
    assert int(tile_cfg.getexpanded("PSFEX_INTERP_RUNNER", "STAR_THRESH")) == 22

    monkeypatch.setenv("SP_TILE_VIGNETS_MODULES", "psfex_interp_runner")
    monkeypatch.setenv("SP_PSF_STAR_THRESH", "12")
    monkeypatch.setenv("SP_PSFEX_REG_STAR_THRESH", "11")
    monkeypatch.setenv("SP_STAR_SPLIT_HALF", "A")
    assert tile_cfg.getlist("EXECUTION", "MODULE") == ["psfex_interp_runner"]
    assert int(tile_cfg.getexpanded("PSFEX_INTERP_RUNNER", "STAR_THRESH")) == 12
    assert int(exp_cfg.getexpanded("PSFEX_REG_RUNNER", "STAR_THRESH")) == 11
    assert exp_cfg.getexpanded("PSFEX_REG_RUNNER", "STAR_SPLIT_HALF") == "A"


def test_file_handler_allow_existing_run_dir(tmp_path, monkeypatch):
    from shapepipe.pipeline.config import create_config_parser
    from shapepipe.pipeline.file_handler import FileHandler

    out_dir = tmp_path / "output"
    existing = out_dir / "run_reuse"
    (existing / "kept_runner" / "output").mkdir(parents=True)
    (existing / "kept_runner" / "output" / "sentinel.txt").write_text("ok")

    ini = tmp_path / "test.ini"
    ini.write_text(
        "[DEFAULT]\nRUN_NAME = run_reuse\nRUN_DATETIME = False\n"
        "[EXECUTION]\nMODULE = setools_runner\nMODE = SMP\n"
        f"[FILE]\nLOG_NAME = log_sp\nRUN_LOG_NAME = log_run\n"
        f"INPUT_DIR = {existing / 'kept_runner' / 'output'}\nOUTPUT_DIR = {out_dir}\n"
        "[JOB]\nSMP_BATCH_SIZE = 1\n"
        "[SETOOLS_RUNNER]\nFILE_PATTERN = sentinel\nFILE_EXT = .txt\n"
    )
    config = create_config_parser(str(ini))

    monkeypatch.delenv("SP_ALLOW_EXISTING_RUN_DIR", raising=False)
    fh1 = FileHandler("run_reuse", ["setools_runner"], config)
    with pytest.raises(OSError, match="already exists"):
        fh1.create_global_run_dirs()

    monkeypatch.setenv("SP_ALLOW_EXISTING_RUN_DIR", "1")
    fh2 = FileHandler("run_reuse", ["setools_runner"], config)
    fh2.create_global_run_dirs()
    assert (existing / "kept_runner" / "output" / "sentinel.txt").read_text() == "ok"
    assert (existing / "logs").is_dir()
    assert (existing / "tmp").is_dir()




def test_setools_sky_split_keeps_each_star_in_one_half(tmp_path, monkeypatch):
    """In sky mode a star lands in the same half whatever exposure, order or
    companions it comes with."""
    rng = np.random.default_rng(5)
    n = 400
    ra = 150.0 + rng.uniform(0, 0.5, n)
    dec = 30.0 + rng.uniform(0, 0.5, n)
    dtype = np.dtype([("NUMBER", "i4"), ("XWIN_IMAGE", "f8"), ("YWIN_IMAGE", "f8"),
                      ("XWIN_WORLD", "f8"), ("YWIN_WORLD", "f8"), ("FLAGS", "i4")])
    cfg = tmp_path / "split.setools"
    cfg.write_text(
        "[MASK:stars]\nFLAGS == 0\n\n[RAND_SPLIT:star_split]\nRATIO = 10\nMASK = stars\n"
    )
    monkeypatch.setenv("SP_STAR_SPLIT_HALF", "A")
    monkeypatch.setenv("SP_STAR_SPLIT_MODE", "sky")

    def half_a(rows, file_number):
        cat = np.zeros(len(rows), dtype=dtype)
        cat["NUMBER"] = np.arange(1, len(rows) + 1)
        cat["XWIN_IMAGE"] = rng.uniform(1, 2048, len(rows))
        cat["YWIN_IMAGE"] = rng.uniform(1, 4612, len(rows))
        cat["XWIN_WORLD"], cat["YWIN_WORLD"] = ra[rows], dec[rows]
        se = SETools(cat, str(tmp_path), file_number, str(cfg), cat_file=False)
        se.read()
        se._make_mask()
        se._make_rand_split()
        return set(rows[se.rand_split["star_split"]["ratio_90"]].tolist())

    first = rng.permutation(n)[:300]
    second = rng.permutation(n)[:300]
    in_a_1, in_a_2 = half_a(first, "-2575638-12"), half_a(second, "-2575999-3")
    common = set(first.tolist()) & set(second.tolist())
    assert in_a_1 & common == in_a_2 & common
    assert 0.4 < len(in_a_1) / len(first) < 0.6


def test_star_field_eps_scales_star_noise():
    scales = star_field.SCALES["shape"]
    snr = np.array([10.0, 50.0, 300.0])
    np.testing.assert_allclose(
        star_field.star_variance(snr, scales, 0.3),
        0.3 * star_field.star_variance(snr, scales),
    )


def test_config_ini_star_field_eps(monkeypatch):
    from shapepipe.pipeline.config import CustomParser

    cfg_dir = Path(__file__).resolve().parents[2] / "workflow" / "config" / "cfis"
    monkeypatch.delenv("SP_STAR_FIELD_EPS", raising=False)
    cfg = CustomParser()
    cfg.read(cfg_dir / "config_exp_psfex.ini")
    assert float(cfg.getexpanded("PSFEX_REG_RUNNER", "STAR_FIELD_EPS")) == 1.0
    monkeypatch.setenv("SP_STAR_FIELD_EPS", "0.3")
    assert float(cfg.getexpanded("PSFEX_REG_RUNNER", "STAR_FIELD_EPS")) == 0.3
