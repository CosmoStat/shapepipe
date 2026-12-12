"""Unit and invariant tests for focal-plane Empirical-Bayes PSFEx regularization."""

import numpy as np
import pytest
from astropy.io import fits

from shapepipe.modules.psfex_fp_eb_package.psfex_fp_eb import (
    eval_psfex_grid,
    focal_plane_design,
    regularize_exposure_psfex,
)


def _make_tan_header(ra_c, dec_c, nx=2048, ny=4612, flip_180=False):
    """Build a minimal MegaCam-like TAN WCS header for one CCD."""
    scale = 0.187 / 3600.0  # deg / px
    hdr = fits.Header()
    hdr["NAXIS"] = 2
    hdr["NAXIS1"] = nx
    hdr["NAXIS2"] = ny
    hdr["CTYPE1"] = "RA---TAN"
    hdr["CTYPE2"] = "DEC--TAN"
    hdr["CRPIX1"] = 0.5 * nx
    hdr["CRPIX2"] = 0.5 * ny
    hdr["CRVAL1"] = ra_c
    hdr["CRVAL2"] = dec_c
    # South CCDs: CD1_1 < 0, CD2_2 > 0; North CCDs (180 deg rotated): CD1_1 > 0, CD2_2 < 0
    hdr["CD1_1"] = scale if flip_180 else -scale
    hdr["CD1_2"] = 0.0
    hdr["CD2_1"] = 0.0
    hdr["CD2_2"] = -scale if flip_180 else scale
    return hdr


def _write_synthetic_exposure(
    tmp_path,
    n_ccds=16,
    noise_quad=0.0,
    accepted_val=40,
    piston_std=0.0,
    seed=0,
    ra0=180.0,
):
    """Create synthetic split CCD image headers + degree-2 PSFEx .psf files.

    The ground-truth PSF across the focal plane is a smooth degree-4 focal-plane
    polynomial in a 15x15 asymmetric stamp (so 180-deg flip mistakes break
    symmetry immediately!) plus optional per-CCD constant piston and optional
    per-CCD random quadratic overfitting noise.
    """
    rng = np.random.default_rng(seed)
    stamp_n = 15
    yy, xx = np.mgrid[:stamp_n, :stamp_n] - (stamp_n // 2)
    r2 = xx**2 + yy**2
    g0 = np.exp(-0.5 * r2 / 2.2**2)
    g0 /= g0.sum()
    # Asymmetric modes (dipole + quadrupole) to test 180-deg rotation invariance strictly
    m_dip = (xx / 3.0) * g0
    m_q1 = ((xx**2 - yy**2) / 9.0) * g0
    m_q2 = ((xx * yy) / 9.0) * g0

    # Ground-truth smooth focal-plane degree-4 coefficients for (g0, m_dip, m_q1, m_q2)
    dec0 = 30.0
    cosd = np.cos(np.radians(dec0))
    n_fp_terms = focal_plane_design(np.array([0.0]), np.array([0.0]), 4).shape[1]
    true_fp_atoms = np.zeros((n_fp_terms, stamp_n, stamp_n), dtype=np.float64)
    true_fp_atoms[0] = g0
    for k in range(1, n_fp_terms):
        true_fp_atoms[k] = (
            rng.normal(0, 0.015) * m_dip
            + rng.normal(0, 0.04) * m_q1
            + rng.normal(0, 0.04) * m_q2
        )

    nx, ny = 200, 400
    gx, gy = np.meshgrid(np.linspace(0.08 * nx, 0.92 * nx, 5), np.linspace(0.08 * ny, 0.92 * ny, 5))
    gx_f, gy_f = gx.ravel(), gy.ravel()

    psf_paths, img_paths = [], []
    truth_grids = {}
    orig_grids = {}

    n_cols = 4
    n_rows = n_ccds // n_cols
    for c in range(n_ccds):
        row, col = divmod(c, n_cols)
        flip = row < (n_rows // 2)
        ra_c = (ra0 + ((col - 0.5 * (n_cols - 1)) * 0.14) / cosd) % 360.0
        dec_c = dec0 + (row - 0.5 * (n_rows - 1)) * 0.26
        ihdr = _make_tan_header(ra_c, dec_c, nx=nx, ny=ny, flip_180=flip)
        # Scale pixel size up by 10x so 200x400 covers the same MegaCam angular footprint!
        ihdr["CD1_1"] *= 10.0
        ihdr["CD2_2"] *= 10.0
        ipath = tmp_path / f"image-1000001-{c}.fits"
        fits.PrimaryHDU(data=np.zeros((ny, nx), dtype=np.uint8), header=ihdr).writeto(
            ipath
        )
        img_paths.append(ipath)

        # Evaluate true sky-oriented focal-plane PSF on this CCD's 5x5 grid
        from astropy.wcs import WCS

        rs, ds = WCS(ihdr).all_pix2world(gx_f, gy_f, 1)
        ux = ((rs - ra0 + 180.0) % 360.0 - 180.0) * cosd * 60.0 / 30.0
        vy = (ds - dec0) * 60.0 / 30.0
        st_true = np.tensordot(focal_plane_design(ux, vy, 4), true_fp_atoms, axes=(1, 0))
        if flip:
            st_true = st_true[:, ::-1, ::-1]
        # Add per-CCD constant piston (focus-height step)
        if piston_std > 0:
            st_true = st_true + rng.normal(0, piston_std) * m_q1[None, :, :]
        # Project truth onto degree-2 CCD basis (the best possible degree-2 model)
        pz1, ps1 = 100.0 + c, 190.0
        pz2, ps2 = 200.0 + c, 390.0
        xs = (gx_f - pz1) / ps1
        ys = (gy_f - pz2) / ps2
        M = np.column_stack([np.ones_like(xs), xs, xs**2, ys, xs * ys, ys**2])
        truth_atoms = np.linalg.lstsq(M, st_true.reshape(len(gx_f), -1), rcond=None)[0].reshape(
            6, stamp_n, stamp_n
        )
        truth_grids[c] = np.tensordot(M, truth_atoms, axes=(1, 0))

        # Add per-CCD random quadratic overfitting noise
        u_g = (gx_f - 0.5 * nx) / (0.5 * nx)
        v_g = (gy_f - 0.5 * ny) / (0.5 * ny)
        st_obs = truth_grids[c].copy()
        if noise_quad > 0:
            for basis_vec in (1.5 * u_g**2 - 0.5, u_g * v_g, 1.5 * v_g**2 - 0.5):
                st_obs += (
                    basis_vec[:, None, None]
                    * (
                        rng.normal(0, noise_quad) * m_q1
                        + rng.normal(0, noise_quad) * m_q2
                    )[None, :, :]
                )
        atoms = np.linalg.lstsq(M, st_obs.reshape(len(gx_f), -1), rcond=None)[0].reshape(
            6, stamp_n, stamp_n
        )
        orig_grids[c] = np.tensordot(M, atoms.astype(np.float32), axes=(1, 0))

        col_def = fits.Column(
            name="PSF_MASK",
            format=f"{6 * stamp_n * stamp_n}E",
            dim=f"({stamp_n},{stamp_n},6)",
            array=atoms.astype(np.float32)[None, ...],
        )
        tbhdu = fits.BinTableHDU.from_columns([col_def], name="PSF_DATA")
        tbhdu.header["POLDEG1"] = 2
        tbhdu.header["POLZERO1"] = pz1
        tbhdu.header["POLSCAL1"] = ps1
        tbhdu.header["POLZERO2"] = pz2
        tbhdu.header["POLSCAL2"] = ps2
        tbhdu.header["PSF_SAMP"] = 1.0
        tbhdu.header["ACCEPTED"] = accepted_val
        tbhdu.header["CHI2"] = 0.95
        ppath = tmp_path / f"star_split_ratio_80-1000001-{c}.psf"
        fits.HDUList([fits.PrimaryHDU(), tbhdu]).writeto(ppath)
        psf_paths.append(ppath)

    return psf_paths, img_paths, truth_grids, orig_grids, gx_f, gy_f


def test_identity_limit_preserves_monomials(tmp_path):
    """n_lin=0, n_quad=0 must reproduce input PSFEx stamps to float32 precision."""
    psf_paths, img_paths, _, noisy_grids, gx_f, gy_f = _write_synthetic_exposure(
        tmp_path, n_ccds=12, noise_quad=0.05, piston_std=0.03, seed=1
    )
    out_dir = tmp_path / "out"
    summary = regularize_exposure_psfex(
        psf_paths, img_paths, fp_degree=4, n_lin=0.0, n_quad=0.0, output_dir=out_dir
    )
    assert summary["n_updated"] == 12
    assert summary["median_w1"] == pytest.approx(1.0)
    assert summary["median_w2"] == pytest.approx(1.0)
    for c, p in enumerate(psf_paths):
        with fits.open(out_dir / p.name) as hdul:
            ev = eval_psfex_grid(hdul[1].header, hdul[1].data["PSF_MASK"][0], gx_f, gy_f)
        np.testing.assert_allclose(ev, noisy_grids[c], atol=1e-6, rtol=1e-5)


def test_exact_noiseless_fp4_recovery_with_180deg_flip_and_piston(tmp_path):
    """On noiseless FP4 + per-CCD piston + 180-deg North/South flips, strong shrinkage
    must preserve BOTH the smooth FP4 field AND the per-CCD constant piston exactly."""
    psf_paths, img_paths, truth_grids, _, gx_f, gy_f = _write_synthetic_exposure(
        tmp_path, n_ccds=16, noise_quad=0.0, piston_std=0.04, seed=2
    )
    out_dir = tmp_path / "out"
    summary = regularize_exposure_psfex(
        psf_paths,
        img_paths,
        fp_degree=4,
        n_lin=1e9,
        n_quad=1e9,
        ridge=1e-8,
        output_dir=out_dir,
    )
    assert summary["n_fit_ccds"] == 16
    assert summary["median_w2"] < 1e-6
    for c, p in enumerate(psf_paths):
        with fits.open(out_dir / p.name) as hdul:
            ev = eval_psfex_grid(hdul[1].header, hdul[1].data["PSF_MASK"][0], gx_f, gy_f)
        rms_err = float(np.sqrt(np.mean((ev - truth_grids[c]) ** 2)))
        assert rms_err < 1e-5, f"CCD {c} flip/piston mismatch: rms_err={rms_err}"


def test_quadratic_noise_suppression_known_answer(tmp_path):
    """On noisy 40-star CCDs, FP4 EB shrinkage must cut quadratic error variance by >70%."""
    psf_paths, img_paths, truth_grids, noisy_grids, gx_f, gy_f = _write_synthetic_exposure(
        tmp_path, n_ccds=16, noise_quad=0.08, accepted_val=35, piston_std=0.02, seed=3
    )
    out_dir = tmp_path / "out"
    summary = regularize_exposure_psfex(
        psf_paths, img_paths, fp_degree=4, n_lin=0.0, n_quad=120.0, output_dir=out_dir
    )
    assert summary["n_updated"] == 16
    assert 0.20 < summary["median_w2"] < 0.26

    mse_before, mse_after = [], []
    for c, p in enumerate(psf_paths):
        with fits.open(out_dir / p.name) as hdul:
            hdr = hdul[1].header
            assert hdr["FPEB_DEG"] == 4
            assert hdr["FPEB_NQ"] == pytest.approx(120.0)
            ev = eval_psfex_grid(hdr, hdul[1].data["PSF_MASK"][0], gx_f, gy_f)
        mse_before.append(np.mean((noisy_grids[c] - truth_grids[c]) ** 2))
        mse_after.append(np.mean((ev - truth_grids[c]) ** 2))

    reduction = 1.0 - float(np.mean(mse_after)) / float(np.mean(mse_before))
    assert reduction > 0.70, f"Expected >70% MSE reduction, got {reduction * 100:.1f}%"


def test_runner_disabled_noop_and_enabled_in_place(tmp_path):
    """Runner must be a strict no-op when ENABLED=False and update .psf in place when ENABLED=True."""
    import logging

    from shapepipe.modules.psfex_fp_eb_runner import psfex_fp_eb_runner
    from shapepipe.pipeline.config import CustomParser

    psf_paths, img_paths, _, orig_grids, gx_f, gy_f = _write_synthetic_exposure(
        tmp_path, n_ccds=12, noise_quad=0.06, accepted_val=35, seed=4
    )
    w_log = logging.getLogger("test_psfex_fp_eb")

    cfg_off = CustomParser()
    cfg_off["PSFEX_FP_EB_RUNNER"] = {
        "ENABLED": "False",
        "IMAGE_DIR": str(tmp_path),
    }
    psfex_fp_eb_runner(
        [[str(p)] for p in psf_paths],
        {"output": str(tmp_path)},
        "-1000001",
        cfg_off,
        "PSFEX_FP_EB_RUNNER",
        w_log,
    )
    with fits.open(psf_paths[0]) as hdul:
        assert "FPEB_DEG" not in hdul[1].header

    cfg_on = CustomParser()
    cfg_on["PSFEX_FP_EB_RUNNER"] = {
        "ENABLED": "True",
        "IMAGE_DIR": str(tmp_path),
        "FP_DEGREE": "4",
        "N_LIN": "0.0",
        "N_QUAD": "120.0",
    }
    psfex_fp_eb_runner(
        [np.array([[str(p)] for p in psf_paths])],
        {"output": str(tmp_path)},
        "-1000001",
        cfg_on,
        "PSFEX_FP_EB_RUNNER",
        w_log,
    )
    with fits.open(psf_paths[0]) as hdul:
        assert hdul[1].header["FPEB_DEG"] == 4
        assert hdul[1].header["FPEB_NCC"] == 12
        ev = eval_psfex_grid(hdul[1].header, hdul[1].data["PSF_MASK"][0], gx_f, gy_f)
    assert np.all(np.isfinite(ev))
    assert not np.allclose(ev, orig_grids[0], atol=1e-4)


def test_meridian_ra_wraparound_idempotency_and_permissions(tmp_path):
    """Exposures straddling RA=0/360 must not blow up, re-runs must be no-ops,
    and file mode bits must be preserved across atomic replacement."""
    import os

    psf_paths, img_paths, truth_grids, _, gx_f, gy_f = _write_synthetic_exposure(
        tmp_path, n_ccds=16, noise_quad=0.0, piston_std=0.02, seed=5, ra0=0.0
    )
    os.chmod(psf_paths[0], 0o640)
    summary1 = regularize_exposure_psfex(
        psf_paths, img_paths, fp_degree=4, n_lin=1e9, n_quad=1e9, ridge=1e-8
    )
    assert summary1["n_updated"] == 16
    assert (os.stat(psf_paths[0]).st_mode & 0o777) == 0o640
    for c, p in enumerate(psf_paths):
        with fits.open(p) as hdul:
            ev = eval_psfex_grid(hdul[1].header, hdul[1].data["PSF_MASK"][0], gx_f, gy_f)
        rms_err = float(np.sqrt(np.mean((ev - truth_grids[c]) ** 2)))
        assert rms_err < 1e-5, f"Meridian wraparound failed on CCD {c}: rms_err={rms_err}"

    # Second in-place run must be an exact idempotent no-op
    summary2 = regularize_exposure_psfex(
        psf_paths, img_paths, fp_degree=4, n_lin=1e9, n_quad=1e9, ridge=1e-8
    )
    assert summary2["n_updated"] == 0
    assert summary2["n_fit_ccds"] == 0

