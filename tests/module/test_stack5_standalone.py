"""End-to-end tests for standalone zero-PSFEx stack-5 (rung2_nonaffine + chromatic + GPU server)."""

import json
import logging
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from shapepipe.modules.jax_psf_package.bpz_chromatic import (
    MEAN_STAR_BLN_644,
    MEAN_STAR_VDCR,
)
from shapepipe.modules.jax_psf_package.gpu_server import submit_to_server
from shapepipe.modules.psfex_interp_package.psfex_interp import PSFExInterpolator
from shapepipe.pipeline.config import SetUpParser


def _write_synthetic_star_ldac(path: Path, ccd: int, rng: np.random.Generator, n_stars: int = 36):
    n_nat = 51
    yy, xx = np.mgrid[:n_nat, :n_nat]
    c = n_nat // 2
    x_img = rng.integers(200, 1850, size=n_stars).astype(np.float64)
    y_img = rng.integers(300, 4300, size=n_stars).astype(np.float64)
    dx = rng.uniform(-0.4, 0.4, size=n_stars)
    dy = rng.uniform(-0.4, 0.4, size=n_stars)
    xwin = x_img + dx
    ywin = y_img + dy

    # Elliptical Gaussian PSF with mild focal-plane gradient + clean SNR=120 noise
    sig = 2.0
    g1 = 0.025 + 0.005 * ((ccd % 4) - 1.5)
    g2 = -0.015
    vignets = np.empty((n_stars, n_nat, n_nat), dtype=np.float32)
    flux = rng.uniform(3.0e4, 1.5e5, size=n_stars)
    for i in range(n_stars):
        rx = (xx - c) - dx[i]
        ry = (yy - c) - dy[i]
        ux = (1.0 - g1) * rx - g2 * ry
        uy = -g2 * rx + (1.0 + g1) * ry
        stamp = np.exp(-0.5 * (ux * ux + uy * uy) / (sig**2))
        stamp /= np.sum(stamp)
        vignets[i] = (flux[i] * stamp + rng.normal(0.0, 12.0, size=(n_nat, n_nat))).astype(np.float32)

    hdr_cards = [
        "SIMPLE  =                    T",
        "BITPIX  =                  -32",
        "NAXIS   =                    2",
        "NAXIS1  =                 2112",
        "NAXIS2  =                 4644",
        "GAIN    =                1.585",
        "DATASEC = '[33:2080,1:4612]'",
        "RA      = '09:36:00.00'",
        "DEC     = '+60:00:00.0'",
        "HA      = '+01:00:00.0'",
        "AIRMASS =                 1.25",
        "CTYPE1  = 'RA---TAN'",
        "CTYPE2  = 'DEC--TAN'",
        "CRVAL1  =                144.0",
        "CRVAL2  =                 60.0",
        "CRPIX1  =               1024.5",
        "CRPIX2  =               2306.5",
        "CD1_1   =          -5.19444E-5" if ccd < 18 else "CD1_1   =           5.19444E-5",
        "CD1_2   =                  0.0",
        "CD2_1   =                  0.0",
        "CD2_2   =          -5.19444E-5" if ccd < 18 else "CD2_2   =           5.19444E-5",
        "END",
    ]
    imhead_arr = np.array([f"{s:<80}" for s in hdr_cards], dtype="S80")
    imhead = fits.BinTableHDU.from_columns(
        [fits.Column(name="Field Header Card", format=f"{80 * len(hdr_cards)}A", dim=f"(80,{len(hdr_cards)})", array=[imhead_arr])],
        name="LDAC_IMHEAD",
    )
    objs = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="NUMBER", format="1J", array=np.arange(1, n_stars + 1, dtype=np.int32)),
            fits.Column(name="VIGNET", format=f"{n_nat * n_nat}E", dim=f"({n_nat},{n_nat})", array=vignets),
            fits.Column(name="XWIN_IMAGE", format="1D", array=xwin),
            fits.Column(name="YWIN_IMAGE", format="1D", array=ywin),
            fits.Column(name="X_IMAGE", format="1E", array=x_img.astype(np.float32)),
            fits.Column(name="Y_IMAGE", format="1E", array=y_img.astype(np.float32)),
            fits.Column(name="XWIN_WORLD", format="1D", array=144.0 + (xwin - 1024.0) * 5.2e-5),
            fits.Column(name="YWIN_WORLD", format="1D", array=60.0 + (ywin - 2306.0) * 5.2e-5),
            fits.Column(name="SNR_WIN", format="1E", array=np.full(n_stars, 120.0, dtype=np.float32)),
            fits.Column(name="MAG_AUTO", format="1E", array=np.full(n_stars, 20.0, dtype=np.float32)),
            fits.Column(name="FLUX_AUTO", format="1E", array=flux.astype(np.float32)),
        ],
        name="LDAC_OBJECTS",
    )
    fits.HDUList([fits.PrimaryHDU(), imhead, objs]).writeto(path, overwrite=True)


def test_config_exp_jax_psf_parses_cleanly(monkeypatch):
    cfg_path = Path(__file__).resolve().parents[2] / "workflow" / "config" / "cfis" / "config_exp_jax_psf.ini"
    monkeypatch.setenv("SP_RUN", "/tmp/sp_run")
    monkeypatch.setenv("SP_CONFIG", str(cfg_path.parent))
    monkeypatch.setenv("SP_INPUT_MASKS", "/tmp/masks")
    monkeypatch.setenv("SP_STAR_TRAIN_RATIO", "90")
    monkeypatch.setenv("SP_STAR_TEST_RATIO", "10")
    monkeypatch.setenv("SP_BPZ_DIR", "/tmp/bpz")
    parser = SetUpParser(str(cfg_path))
    cfg = parser.config
    cfg.read(str(cfg_path))
    mods = cfg.getlist("EXECUTION", "MODULE")
    assert "psfex_runner" not in mods
    assert "psfex_reg_runner" in mods
    assert "psfex_interp_runner" in mods
    assert cfg.getlist("PSFEX_REG_RUNNER", "FILE_EXT") == [".fits", ".fits"]
    assert cfg.getlist("PSFEX_INTERP_RUNNER", "FILE_EXT") == [".psf", ".fits"]
    assert cfg.getexpanded("PSFEX_REG_RUNNER", "BPZ_DIR") == "/tmp/bpz"


@pytest.mark.parametrize("backend", ["auto", "gpu"])
def test_the_psf_server_gets_the_backend_the_run_asked_for(
        tmp_path, monkeypatch, backend):
    from shapepipe.modules.jax_psf_package import gpu_server
    from shapepipe.modules.psfex_reg_package.psfex_reg import (
        regularize_exposure_psfs,
    )

    sent = []
    monkeypatch.setenv("SP_JAX_SERVER", "/server.sock")
    monkeypatch.setattr(gpu_server, "submit_to_server",
                        lambda _sock, req: sent.append(req) or {"status": "ok"})
    regularize_exposure_psfs(
        psf_paths=[], cat_paths=[], prior_mode="stack5", backend=backend,
        star_paths=[["star_split_ratio_90-2236653-5.fits"], []],
        output_psf_dir=str(tmp_path),
    )
    assert [req["backend"] for req in sent] == [backend]


def test_standalone_rung2_and_validation_and_server_roundtrip(tmp_path):
    from shapepipe.modules.jax_psf_package.pipeline import (
        run_standalone_rung2_exposure,
    )

    rng = np.random.default_rng(7)
    train_paths, reserve_paths = [], []
    for ccd in (5, 22):
        tr = tmp_path / f"star_split_ratio_90-2236653-{ccd}.fits"
        te = tmp_path / f"star_split_ratio_10-2236653-{ccd}.fits"
        _write_synthetic_star_ldac(tr, ccd, rng, n_stars=32)
        _write_synthetic_star_ldac(te, ccd, rng, n_stars=8)
        train_paths.append(str(tr))
        reserve_paths.append(str(te))

    out_psf = tmp_path / "psf_out"
    summary = run_standalone_rung2_exposure(
        train_paths=train_paths,
        reserve_paths=reserve_paths,
        out_psf_dir=str(out_psf),
        prior_mode="stack5",
    )
    assert summary["status"] == "ok"
    assert summary["n_regularized"] == 2
    assert summary["chromatic_mode"] == "phys_prior"

    # Verify written .psf files pass psfex_interp VALIDATION (with psfex_cat_path=None)
    # and MULTI-EPOCH chromatic evaluation!
    for ccd, te_path in zip((5, 22), reserve_paths):
        psf_file = out_psf / f"star_split_ratio_90-2236653-{ccd}.psf"
        assert psf_file.is_file()
        with fits.open(psf_file) as hdul:
            hdr = hdul[1].header
            assert hdr["PSFREG_P"] == "stack5"
            assert hdr["JPSF_LA"] == 7
            assert hdr["JPSF_CM"] == "phys_prior"
            assert "JPSF_RBL" in hdr
            assert "JPSF_RVD" in hdr
            assert "STAR_FIELD" in hdul
            assert "STAR_FIELD_STAMPS" in hdul

        val_out = tmp_path / f"val_{ccd}"
        val_out.mkdir()
        interp = PSFExInterpolator(
            str(psf_file),
            te_path,
            str(val_out),
            f"-2236653-{ccd}",
            logging.getLogger("test_stack5"),
            pos_params=["XWIN_IMAGE", "YWIN_IMAGE"],
            star_thresh=12,
            chi2_thresh=5,
            reserve_gate={"max_dg": 0.04, "max_dT": 0.08, "ref_n": 12},
        )
        interp.process_validation(psfex_cat_path=None)
        assert (val_out / f"validation_psf-2236653-{ccd}.fits").is_file()

        # Chromatic shift works on the written standalone .psf
        pos = np.array([[1000.0, 2000.0], [1000.0, 2000.0]])
        s0 = interp.interpsfex(str(psf_file), pos)
        s1 = interp.interpsfex(
            str(psf_file),
            pos,
            chrom_sed=(
                np.array([MEAN_STAR_BLN_644 + 0.02, MEAN_STAR_BLN_644]),
                np.array([MEAN_STAR_VDCR, MEAN_STAR_VDCR]),
                np.array([True, False]),
            ),
        )
        np.testing.assert_array_equal(s1[1], s0[1])
        assert not np.allclose(s1[0], s0[0])

    # Verify Unix-socket gpu_server roundtrip
    sock = str(tmp_path / "jaxpsf.sock")
    stats_file = tmp_path / "stats.json"
    srv_out = tmp_path / "psf_srv"
    env = dict(os.environ, JAX_PLATFORMS="cpu", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    proc = subprocess.Popen(
        [sys.executable, "-m", "shapepipe.modules.jax_psf_package.gpu_server", sock, str(stats_file)],
        env=env,
    )
    try:
        t0 = time.time()
        while not os.path.exists(sock) and time.time() - t0 < 60.0:
            assert proc.poll() is None, f"server exited early with {proc.returncode}"
            time.sleep(0.2)
        assert os.path.exists(sock)
        srv_summary = submit_to_server(
            sock,
            {
                "train_paths": train_paths,
                "reserve_paths": reserve_paths,
                "out_psf_dir": str(srv_out),
                "prior_mode": "stack5",
                "backend": "auto",
            },
        )
        assert srv_summary["status"] == "ok"
        # A server without a GPU refuses a stage that asks for one.
        with pytest.raises(RuntimeError, match="no GPU device"):
            submit_to_server(sock, {"train_paths": train_paths,
                                    "out_psf_dir": str(srv_out), "backend": "gpu"})
        assert (srv_out / "star_split_ratio_90-2236653-5.psf").is_file()
    finally:
        proc.terminate()
        proc.wait(timeout=30)
    stats = json.loads(stats_file.read_text())
    assert stats["exposures"] == 1
    assert stats["errors"] == 1
