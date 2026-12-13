"""Unit and scientific-invariant tests for psfex_reg_package."""

import math
import numpy as np
import pytest
from astropy.io import fits

from shapepipe.modules.psfex_reg_package.psfex_reg import (
    LX,
    LY,
    XC,
    YC,
    ccd_center_fp,
    fit_focal_plane_quad_prior,
    fit_global_focal_plane_prior,
    gram_local_to_global,
    gram_ridge_regularize,
    local_to_global,
    ortho_design,
    psfex_design,
    psfex_to_ortho_matrix,
    regularize_exposure_psfs,
)


def _write_synthetic_psf(path, basis, polzero1=1050.0, polscal1=1950.0, polzero2=2320.0, polscal2=4400.0, n_acc=40, chi2=1.0, deg=2, sampling=1.0):
    """Write a minimal valid PSFEx .psf FITS file."""
    ny, nx = basis.shape[1:]
    col = fits.Column(
        name="PSF_MASK",
        format=f"{basis.size}E",
        dim=f"({nx},{ny},{basis.shape[0]})",
        array=basis.astype(np.float32)[None, ...],
    )
    hdu = fits.BinTableHDU.from_columns([col], name="PSF_DATA")
    hdr = hdu.header
    hdr["POLNAXIS"] = 2
    hdr["POLNAME1"] = "XWIN_IMAGE"
    hdr["POLZERO1"] = polzero1
    hdr["POLSCAL1"] = polscal1
    hdr["POLNAME2"] = "YWIN_IMAGE"
    hdr["POLZERO2"] = polzero2
    hdr["POLSCAL2"] = polscal2
    hdr["POLNGRP"] = 1
    hdr["POLGRP1"] = 1
    hdr["POLGRP2"] = 1
    hdr["POLDEG1"] = deg
    hdr["PSF_SAMP"] = sampling
    hdr["ACCEPTED"] = n_acc
    hdr["CHI2"] = chi2
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path, overwrite=True)


def _write_synthetic_psfex_cat(path, x, y, flags=None, snr=None):
    """Write a minimal valid PSFEx LDAC output catalogue."""
    n = len(x)
    if flags is None:
        flags = np.zeros(n, dtype=np.int16)
    vc = np.column_stack([x, y]).astype(np.float64)
    cols = [
        fits.Column(name="FLAGS_PSF", format="I", array=flags),
        fits.Column(name="VECTOR_CONTEXT", format="2D", array=vc),
    ]
    if snr is not None:
        cols.append(fits.Column(name="SNR_PSF", format="E", array=np.asarray(snr, dtype=np.float32)))
    imhead = fits.BinTableHDU.from_columns([fits.Column(name="Field Header Card", format="80A", array=["SIMPLE  = T"])], name="LDAC_IMHEAD")
    objs = fits.BinTableHDU.from_columns(cols, name="LDAC_OBJECTS")
    fits.HDUList([fits.PrimaryHDU(), imhead, objs]).writeto(path, overwrite=True)


def test_psfex_to_ortho_round_trip():
    rng = np.random.default_rng(7)
    M = psfex_to_ortho_matrix(1053.7, 1969.9, 2339.8, 4413.7)
    B = rng.normal(size=(6, 15, 15))
    L = np.tensordot(M, B, axes=(1, 0))
    B_rec = np.tensordot(np.linalg.inv(M), L, axes=(1, 0))
    np.testing.assert_allclose(B_rec, B, atol=1e-13)


def test_top_bottom_ccd_rotation_is_self_inverse():
    rng = np.random.default_rng(11)
    L = rng.normal(size=(6, 11, 11))
    for ccd in (0, 12, 17, 18, 25, 36, 39):
        Lg = local_to_global(L, ccd)
        L_back = local_to_global(Lg, ccd)
        np.testing.assert_allclose(L_back, L, atol=1e-15)


def test_gram_ridge_limits_zero_and_inf():
    rng = np.random.default_rng(19)
    u = rng.uniform(-1, 1, size=45)
    v = rng.uniform(-1, 1, size=45)
    psi = ortho_design(u, v)
    G = psi.T @ psi
    L = rng.normal(size=(6, 9, 9))
    Q_prior = rng.normal(size=(3, 9, 9))

    # lambda -> 0 recovers L identically
    L_zero = gram_ridge_regularize(L, G, Q_prior, lambda_quad=0.0)
    np.testing.assert_allclose(L_zero, L, atol=1e-13)

    # lambda -> inf pins Q to Q_prior and preserves star-weighted linear fit
    L_inf = gram_ridge_regularize(L, G, Q_prior, lambda_quad=math.inf)
    np.testing.assert_allclose(L_inf[3:6], Q_prior, atol=1e-13)
    # Normal equation on linear subspace: Psi_lin^T (Psi L_inf - Psi L) == 0
    resid_at_stars = np.tensordot(psi, L_inf - L, axes=(1, 0))
    lin_proj = np.tensordot(psi[:, :3].T, resid_at_stars, axes=(1, 0))
    np.testing.assert_allclose(lin_proj, 0.0, atol=1e-12)


def test_focal_plane_quad_prior_recovers_known_field():
    """Scientific invariant: noise-free degree-2 focal-plane quadratic field is recovered exactly."""
    rng = np.random.default_rng(23)
    sx, sy = 12000.0, 10000.0
    terms = [(p, q) for d in range(3) for p in range(d, -1, -1) for q in [d - p]]
    true_C = rng.normal(scale=0.1, size=(len(terms), 3, 7, 7))

    ccd_L, ccd_G, true_Q = {}, {}, {}
    for ccd in range(40):
        xc, yc = ccd_center_fp(ccd)
        row = np.array([(xc / sx) ** p * (yc / sy) ** q for (p, q) in terms])
        Q = np.tensordot(row, true_C, axes=(0, 0))
        L = np.zeros((6, 7, 7))
        L[3:6] = Q
        ccd_L[ccd] = L
        ccd_G[ccd] = 50.0 * np.eye(6)
        true_Q[ccd] = Q

    rec = fit_focal_plane_quad_prior(ccd_L, ccd_G, fp_degree=2, ridge=0.0)
    for ccd in range(40):
        np.testing.assert_allclose(rec[ccd], true_Q[ccd], atol=1e-12)


def test_monte_carlo_gram_ridge_beats_ols_on_low_nstar():
    """Scientific invariant: on noisy low-N_star CCDs with realistic quadratic signal-to-noise,
    Gram-Ridge cuts out-of-sample MSE and quadratic overfitting variance vs unregularized OLS."""
    rng = np.random.default_rng(2026)
    n_trials = 200
    n_star = 32
    sigma_noise = 0.05
    # True signal: strong constant+linear, modest quadratic (realistic MegaCam SNR)
    L_true = np.array([1.0, 0.08, -0.06, 0.012, -0.008, 0.010])[:, None, None]

    # Uniform evaluation grid over [-1, 1]^2
    gu, gv = np.meshgrid(np.linspace(-0.9, 0.9, 10), np.linspace(-0.9, 0.9, 10))
    psi_eval = ortho_design(gu.ravel(), gv.ravel())
    y_true_eval = psi_eval @ L_true[:, 0, 0]

    mse_ols, mse_reg = [], []
    qvar_ols, qvar_reg = [], []
    for _ in range(n_trials):
        u = rng.uniform(-1, 1, size=n_star)
        v = rng.uniform(-1, 1, size=n_star)
        psi = ortho_design(u, v)
        G = psi.T @ psi
        y = psi @ L_true[:, 0, 0] + rng.normal(0.0, sigma_noise, size=n_star)
        L_ols = np.linalg.solve(G, psi.T @ y)[:, None, None]
        L_reg = gram_ridge_regularize(L_ols, G, np.zeros((3, 1, 1)), lambda_quad=60.0)

        mse_ols.append(np.mean((psi_eval @ L_ols[:, 0, 0] - y_true_eval) ** 2))
        mse_reg.append(np.mean((psi_eval @ L_reg[:, 0, 0] - y_true_eval) ** 2))
        qvar_ols.append(np.sum(L_ols[3:6, 0, 0] ** 2))
        qvar_reg.append(np.sum(L_reg[3:6, 0, 0] ** 2))

    # Gram-Ridge must cut out-of-sample MSE and cut quadratic variance by > 50%
    assert np.mean(mse_reg) < 0.75 * np.mean(mse_ols)
    assert np.mean(qvar_reg) < 0.30 * np.mean(qvar_ols)


@pytest.mark.parametrize("stamp_size,sampling", [(51, 1.0), (73, 0.7)])
def test_regularize_exposure_psfs_end_to_end_and_idempotency_guard(tmp_path, stamp_size, sampling):
    """End-to-end FITS read/write for both 51x51 (Run 1) and 73x73 (Run 2 0.7-px) stamps."""
    rng = np.random.default_rng(99)
    psf_paths, cat_paths = [], []
    for ccd in range(12):
        psf_p = tmp_path / f"star_split_ratio_80-3141866-{ccd}.psf"
        cat_p = tmp_path / f"psfex_cat-3141866-{ccd}.cat"
        basis = rng.normal(scale=0.01, size=(6, stamp_size, stamp_size))
        basis[0] += 0.1
        _write_synthetic_psf(psf_p, basis, n_acc=35, sampling=sampling)
        x = rng.uniform(50, 2000, size=35)
        y = rng.uniform(50, 4550, size=35)
        _write_synthetic_psfex_cat(cat_p, x, y)
        psf_paths.append(str(psf_p))
        cat_paths.append(str(cat_p))

    summary_p = tmp_path / "psfex_reg_summary.json"
    summary = regularize_exposure_psfs(
        psf_paths,
        cat_paths,
        lambda_quad=60.0,
        prior_mode="focal_plane",
        fp_degree=1,
        output_summary_path=str(summary_p),
    )
    assert summary["status"] == "ok"
    assert summary["n_regularized"] == 12
    assert summary["median_q_power_ratio"] < 0.5
    assert summary_p.is_file()

    with fits.open(psf_paths[0]) as hdul:
        assert hdul[1].header["PSFREG_L"] == 60.0
        assert hdul[1].header["PSFREG_P"] == "focal_plane"
        assert hdul[1].data["PSF_MASK"].shape == (1, 6, stamp_size, stamp_size)

    # Double-regularizing an already-regularized .psf must raise
    with pytest.raises(RuntimeError, match="already regularized"):
        regularize_exposure_psfs(psf_paths, cat_paths, lambda_quad=60.0)


def test_global_focal_plane_prior_recovers_field_with_arbitrary_pistons():
    """Scientific invariant: FWL piston-centered global focal-plane fit recovers
    a noise-free continuous degree-2 global PSF field to machine precision (and
    a degree-4 field to its intra-CCD degree-2 truncation floor) despite arbitrary
    per-CCD constant focus-height piston offsets."""
    rng = np.random.default_rng(314)
    ug, vg = np.meshgrid(np.linspace(-0.84, 0.84, 5), np.linspace(-0.84, 0.84, 5))
    ug_f, vg_f = ug.ravel(), vg.ravel()
    psi_g = ortho_design(ug_f, vg_f)
    pinv_psi = np.linalg.pinv(psi_g)

    for deg, atol in ((2, 1e-11), (4, 1e-4)):
        terms = [(i, d - i) for d in range(1, deg + 1) for i in range(d + 1)]
        true_C = rng.normal(scale=0.05, size=(len(terms), 5, 5))

        ccd_L, ccd_n, true_L = {}, {}, {}
        for ccd in range(40):
            cx, cy = ccd_center_fp(ccd)
            ux = (cx + LX * ug_f) / 11500.0
            vy = (cy + LY * vg_f) / 10000.0
            X = np.column_stack([(ux**p) * (vy**q) for (p, q) in terms])
            st = np.tensordot(X, true_C, axes=(1, 0))
            L_true = (pinv_psi @ st.reshape(len(ug_f), -1)).reshape(6, 5, 5)
            L_with_piston = L_true.copy()
            L_with_piston[0] += rng.normal(scale=2.0, size=(5, 5))
            ccd_L[ccd] = L_with_piston
            ccd_n[ccd] = 40 + (ccd % 30)
            true_L[ccd] = L_true

        rec = fit_global_focal_plane_prior(ccd_L, ccd_n, fp_degree=deg, ridge=0.0)
        for ccd in range(40):
            np.testing.assert_allclose(rec[ccd][1:6], true_L[ccd][1:6], atol=atol)


def test_regularize_exposure_fp_global_with_linear_and_quad_penalties(tmp_path):
    """End-to-end FITS test for unified fp_global degree-6 prior + linear & quadratic Gram-Ridge."""
    rng = np.random.default_rng(101)
    psf_paths, cat_paths = [], []
    for ccd in range(16):
        psf_p = tmp_path / f"star_split_ratio_80-3141866-{ccd}.psf"
        cat_p = tmp_path / f"psfex_cat-3141866-{ccd}.cat"
        basis = rng.normal(scale=0.01, size=(6, 73, 73))
        basis[0] += 0.1
        _write_synthetic_psf(psf_p, basis, n_acc=40, sampling=0.7)
        x = rng.uniform(50, 2000, size=40)
        y = rng.uniform(50, 4550, size=40)
        _write_synthetic_psfex_cat(cat_p, x, y)
        psf_paths.append(str(psf_p))
        cat_paths.append(str(cat_p))

    summary = regularize_exposure_psfs(
        psf_paths,
        cat_paths,
        lambda_quad=120.0,
        lambda_lin=20.0,
        prior_mode="fp_global",
        fp_degree=6,
    )
    assert summary["status"] == "ok"
    assert summary["n_regularized"] == 16
    assert summary["lambda_lin"] == 20.0
    assert summary["median_q_power_ratio"] < 0.6
    with fits.open(psf_paths[0]) as hdul:
        assert hdul[1].header["PSFREG_L"] == 120.0
        assert hdul[1].header["PSFREG_1"] == 20.0
        assert hdul[1].header["PSFREG_P"] == "fp_global"
        assert hdul[1].header["PSFREG_D"] == 6


def test_psfex_reg_runner_serial_nested_input_file_list(tmp_path):
    """Regression test: ShapePipe serial runners receive input_file_list as
    40 x 2 per-CCD pairs [[psf_0, cat_0], ...] (or numpy object arrays), not
    [[psf_0..39], [cat_0..39]]. Verify the runner actually regularizes every .psf."""
    import configparser
    import logging
    from shapepipe.modules.psfex_reg_runner import psfex_reg_runner

    rng = np.random.default_rng(2027)
    pairs = []
    for ccd in range(12):
        psf_p = tmp_path / f"star_split_ratio_80-3141866-{ccd}.psf"
        cat_p = tmp_path / f"psfex_cat-3141866-{ccd}.cat"
        basis = rng.normal(scale=0.01, size=(6, 15, 15))
        basis[0] += 0.1
        _write_synthetic_psf(psf_p, basis, n_acc=40, sampling=0.7)
        _write_synthetic_psfex_cat(
            cat_p, rng.uniform(50, 2000, size=40), rng.uniform(50, 4550, size=40)
        )
        pairs.append([str(psf_p), str(cat_p)])

    class _Cfg(configparser.ConfigParser):
        def getexpanded(self, sec, opt):
            return self.get(sec, opt)

    cfg = _Cfg()
    cfg["PSFEX_REG_RUNNER"] = {
        "LAMBDA_QUAD": "120",
        "LAMBDA_LIN": "20",
        "PRIOR_MODE": "fp_global",
        "FP_DEGREE": "6",
        "STAR_THRESH": "20",
        "CHI2_THRESH": "10",
    }
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    # Pass as nested numpy array matching ShapePipe's JobHandler serial dispatch
    nested_arr = np.array(pairs, dtype=object)
    psfex_reg_runner(
        nested_arr,
        {"output": str(out_dir)},
        "-3141866",
        cfg,
        "PSFEX_REG_RUNNER",
        logging.getLogger("test_psfex_reg"),
    )
    for psf_p, _ in pairs:
        with fits.open(psf_p) as hdul:
            assert hdul[1].header["PSFREG_L"] == 120.0
            assert hdul[1].header["PSFREG_1"] == 20.0
            assert hdul[1].header["PSFREG_P"] == "fp_global"
            assert hdul[1].header["PSFREG_D"] == 6


def test_regularize_exposure_psfs_rejects_mixed_exposures(tmp_path):
    """Guard: refusing mixed-exposure file lists prevents cross-exposure CCD collisions."""
    p1 = tmp_path / "star_split_ratio_80-3141866-0.psf"
    p2 = tmp_path / "star_split_ratio_80-3141867-1.psf"
    c1 = tmp_path / "psfex_cat-3141866-0.cat"
    c2 = tmp_path / "psfex_cat-3141867-1.cat"
    with pytest.raises(ValueError, match="expects one exposure"):
        regularize_exposure_psfs([str(p1), str(p2)], [str(c1), str(c2)], lambda_quad=60.0)


def test_snr2_gram_weighting_reduces_neff_and_records_headers(tmp_path):
    """SNR^2 Gram weighting computes Kish N_eff < N_acc for heterogeneous SNR stars and writes headers."""
    rng = np.random.default_rng(123)
    psf_paths, cat_paths = [], []
    # Mix of 5 bright stars (SNR=400) and 35 faint stars (SNR=40): Kish N_eff << 40
    snr_mix = np.concatenate([np.full(5, 400.0), np.full(35, 40.0)])
    acc = 0.003
    w_exp = (snr_mix**2) / (1.0 + (acc * snr_mix) ** 2)
    neff_expected = float((w_exp.sum() ** 2) / (w_exp**2).sum())
    assert neff_expected < 15.0  # stark effective count drop vs N=40

    for ccd in (0, 5, 18, 25):
        psf_p = tmp_path / f"star_split_ratio_80-3141866-{ccd}.psf"
        cat_p = tmp_path / f"psfex_cat-3141866-{ccd}.cat"
        basis = rng.normal(scale=0.05, size=(6, 9, 9))
        basis[0] = 1.0
        _write_synthetic_psf(psf_p, basis, n_acc=40)
        _write_synthetic_psfex_cat(
            cat_p,
            rng.uniform(50, 2000, size=40),
            rng.uniform(50, 4550, size=40),
            snr=snr_mix,
        )
        psf_paths.append(str(psf_p))
        cat_paths.append(str(cat_p))

    summary = regularize_exposure_psfs(
        psf_paths,
        cat_paths,
        lambda_quad=120.0,
        lambda_lin=40.0,
        prior_mode="fp_global",
        fp_degree=1,
        gram_weight_mode="snr2",
        psf_accuracy=acc,
    )
    assert summary["gram_weight_mode"] == "snr2"
    assert summary["median_n_eff"] == pytest.approx(neff_expected, rel=1e-3)
    with fits.open(psf_paths[0]) as hdul:
        assert hdul[1].header["PSFREG_W"] == "snr2"
        assert hdul[1].header["PSFREG_N"] == pytest.approx(neff_expected, abs=0.05)


def test_snr2_gram_weighting_falls_back_when_snr_psf_absent(tmp_path):
    """When SNR_PSF column is absent, gram_weight_mode='snr2' falls back to unweighted N_eff == N_acc."""
    rng = np.random.default_rng(77)
    psf_p = tmp_path / "star_split_ratio_80-3141866-0.psf"
    cat_p = tmp_path / "psfex_cat-3141866-0.cat"
    basis = rng.normal(scale=0.05, size=(6, 9, 9))
    basis[0] = 1.0
    _write_synthetic_psf(psf_p, basis, n_acc=30)
    _write_synthetic_psfex_cat(
        cat_p,
        rng.uniform(50, 2000, size=30),
        rng.uniform(50, 4550, size=30),
        snr=None,
    )
    summary = regularize_exposure_psfs(
        [str(psf_p)],
        [str(cat_p)],
        lambda_quad=80.0,
        lambda_lin=20.0,
        prior_mode="zero",
        gram_weight_mode="snr2",
    )
    assert summary["median_n_eff"] == pytest.approx(30.0)


def test_fp_global_lambda_const_shrinks_noisy_piston_and_preserves_flux():
    """Shrinking L[0] toward the focal-plane constant polynomial reduces CCD piston noise while preserving unit sum."""
    rng = np.random.default_rng(2026)
    ccds = list(range(36))
    ny, nx = 9, 9
    # Smooth focal-plane constant stamp (unit sum) + per-CCD noise
    base_stamp = np.ones((ny, nx), dtype=np.float64) / (ny * nx)
    grad_stamp = np.linspace(-1.0, 1.0, ny * nx).reshape(ny, nx)
    grad_stamp -= grad_stamp.mean()  # zero sum so total flux stays 1

    L_true = {}
    L_noisy = {}
    n_acc = {}
    for c in ccds:
        from shapepipe.modules.psfex_reg_package.psfex_reg import ccd_center_fp

        cx, cy = ccd_center_fp(c)
        L0_t = base_stamp + 0.01 * (cx / 11500.0) * grad_stamp + 0.008 * (cy / 10000.0) * grad_stamp
        noise = rng.normal(0.0, 0.005, size=(ny, nx))
        noise -= noise.mean()
        L_t = np.zeros((6, ny, nx), dtype=np.float64)
        L_t[0] = L0_t
        L_n = L_t.copy()
        L_n[0] = L0_t + noise
        L_true[c] = L_t
        L_noisy[c] = L_n
        n_acc[c] = 40.0

    priors = fit_global_focal_plane_prior(L_noisy, n_acc, fp_degree=3, fp_const_degree=2)
    G = np.diag([40.0] * 6)

    err_free, err_shrunk = [], []
    for c in ccds:
        L_free = gram_ridge_regularize(L_noisy[c], G, priors[c], lambda_quad=120.0, lambda_lin=40.0, lambda_const=0.0)
        L_reg = gram_ridge_regularize(L_noisy[c], G, priors[c], lambda_quad=120.0, lambda_lin=40.0, lambda_const=30.0)
        # lambda_const=0 leaves L[0] untouched
        np.testing.assert_allclose(L_free[0], L_noisy[c][0], atol=1e-12)
        # Unit flux preserved exactly
        assert float(L_reg[0].sum()) == pytest.approx(1.0, abs=1e-10)
        err_free.append(float(np.mean((L_free[0] - L_true[c][0]) ** 2)))
        err_shrunk.append(float(np.mean((L_reg[0] - L_true[c][0]) ** 2)))

    # Shrinking toward smooth focal plane cuts constant-mode MSE substantially
    assert np.mean(err_shrunk) < 0.65 * np.mean(err_free)


