"""Unit and scientific-invariant tests for psfex_reg_package."""

import math
import numpy as np
import pytest
from astropy.io import fits

from shapepipe.modules.psfex_reg_package.psfex_reg import (
    JAX_NONAFFINE_MODES,
    JOINT_SCALES,
    LX,
    LY,
    XC,
    YC,
    ccd_center_fp,
    fit_focal_plane_quad_prior,
    fit_global_focal_plane_prior,
    ellipticity_part,
    fit_exposure_jointly,
    gram_ridge_regularize,
    joint_prior_covariance,
    local_to_global,
    ortho_design,
    psfex_design,
    psfex_to_ortho_matrix,
    regularize_exposure_psfs,
)
from workflow.scripts import run_config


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


def _write_synthetic_psfex_cat(path, x, y, flags=None, snr=120.0):
    """Write a minimal valid PSFEx LDAC output catalogue."""
    n = len(x)
    if flags is None:
        flags = np.zeros(n, dtype=np.int16)
    vc = np.column_stack([x, y]).astype(np.float64)
    c1 = fits.Column(name="FLAGS_PSF", format="I", array=flags)
    c2 = fits.Column(name="VECTOR_CONTEXT", format="2D", array=vc)
    c3 = fits.Column(name="SNR_PSF", format="E", array=np.full(n, snr))
    imhead = fits.BinTableHDU.from_columns([fits.Column(name="Field Header Card", format="80A", array=["SIMPLE  = T"])], name="LDAC_IMHEAD")
    objs = fits.BinTableHDU.from_columns([c1, c2, c3], name="LDAC_OBJECTS")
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


def _joint_exposure(rng, n_star, scales):
    """Draw one exposure from the joint estimate's own model, one pixel per
    angular part: the true modes, the raw fits and the stars of every CCD."""
    ccds = list(range(40))
    truth = np.linalg.cholesky(
        joint_prior_covariance(ccds, scales["ccd"]) + 1e-14 * np.eye(240)
    ) @ rng.normal(size=240)
    truth = truth.reshape(40, 6)
    raw, stars = {}, {}
    floor, a = scales["star"]
    for c in ccds:
        psi = ortho_design(*rng.uniform(-1, 1, size=(2, n_star)))
        snr = 10 ** rng.uniform(1.4, 2.8, size=n_star)
        cov = np.linalg.inv((psi / (floor**2 + (a / snr) ** 2)[:, None]).T @ psi)
        raw[c] = truth[c] + np.linalg.cholesky(cov) @ rng.normal(size=6)
        stars[c] = (psi, snr)
    return truth, raw, stars


def test_ellipticity_part_splits_a_stamp_by_symmetry():
    y, x = np.mgrid[-7:8, -7:8].astype(float)
    g = np.exp(-(x**2 + y**2) / 18)
    for spin2 in ((x**2 - y**2) * g, x * y * g):
        np.testing.assert_allclose(ellipticity_part(spin2), spin2, atol=1e-14)
    for other in (g, x * g, y * g, (x**2 + y**2) * g):
        np.testing.assert_allclose(ellipticity_part(other), 0, atol=1e-14)


def test_joint_fit_reaches_the_error_its_model_predicts():
    """Known answer: on exposures drawn from the model, the error of the joint
    estimate is the posterior variance, well below the raw fits' error."""
    rng = np.random.default_rng(5)
    y, x = np.mgrid[-2:3, -2:3].astype(float)
    stamp = x * y  # changes sign under a quarter turn
    scales = JOINT_SCALES["shape"]
    err, err_raw, predicted = [], [], []
    prior = joint_prior_covariance(range(40), scales["ccd"])
    for _ in range(30):
        truth, raw, stars = _joint_exposure(rng, 40, scales)
        est = fit_exposure_jointly(
            {c: v[:, None, None] * stamp for c, v in raw.items()}, stars
        )
        est = np.array([est[c][:, 0, 0] / stamp[0, 0] for c in range(40)])
        err.append(np.mean((est - truth) ** 2))
        err_raw.append(np.mean((np.array([raw[c] for c in range(40)]) - truth) ** 2))
        info = np.zeros((240, 240))
        for c, (psi, snr) in stars.items():
            w = 1 / (scales["star"][0] ** 2 + (scales["star"][1] / snr) ** 2)
            info[6 * c : 6 * c + 6, 6 * c : 6 * c + 6] = (psi * w[:, None]).T @ psi
        total = prior + np.linalg.inv(info)
        predicted.append(
            np.trace(prior - prior @ np.linalg.solve(total, prior)) / 240
        )
    assert np.mean(err) == pytest.approx(np.mean(predicted), rel=0.05)
    assert np.mean(err) < 0.75 * np.mean(err_raw)


def test_joint_mode_rewrites_the_models_of_an_exposure(tmp_path):
    """From files: a PSF smooth over the focal plane, CCDs of both orientations,
    noisy raw fits. The joint estimate is closer to the truth on every mode, and
    most on the quadratic ones, which vary least from CCD to CCD."""
    rng = np.random.default_rng(8)
    y, x = np.mgrid[-10:11, -10:11].astype(float)
    g = np.exp(-(x**2 + y**2) / 18)
    g /= g.sum()
    quad = x * y * g / 9
    M = psfex_to_ortho_matrix(1050.0, 1950.0, 2320.0, 4400.0)
    su, sv = 0.002, 0.003  # change of the PSF over half a CCD
    psf_paths, cat_paths, truth, raw = [], [], {}, {}
    for ccd in range(40):
        cx, cy = ccd_center_fp(ccd)
        modes = np.array([0.03 + su * cx / LX + sv * cy / LY, su / 3**0.5, sv / 3**0.5, 0, 0, 0])
        truth[ccd] = local_to_global(modes[:, None, None] * quad, ccd)
        noise = rng.normal(scale=1.5e-3, size=6)[:, None, None] * quad
        raw[ccd] = truth[ccd] + noise
        basis = raw[ccd].copy()
        basis[0] += g
        psf_paths.append(str(tmp_path / f"star_split_ratio_80-3141866-{ccd}.psf"))
        cat_paths.append(str(tmp_path / f"psfex_cat-3141866-{ccd}.cat"))
        _write_synthetic_psf(
            psf_paths[-1], np.tensordot(np.linalg.inv(M), basis, axes=(1, 0))
        )
        _write_synthetic_psfex_cat(
            cat_paths[-1], rng.uniform(50, 2000, 40), rng.uniform(50, 4550, 40)
        )
    summary = regularize_exposure_psfs(psf_paths, cat_paths, 0.0, prior_mode="joint")
    assert summary["status"] == "ok" and summary["n_regularized"] == 40
    err, err_raw = [], []
    for ccd, path in enumerate(psf_paths):
        with fits.open(path) as hdul:
            assert hdul[1].header["PSFREG_P"] == "joint"
            new = np.tensordot(M, hdul[1].data["PSF_MASK"][0].astype(float), axes=(1, 0))
        new[0] -= g
        err.append(np.sum((new - truth[ccd]) ** 2, axis=(1, 2)))
        err_raw.append(np.sum((raw[ccd] - truth[ccd]) ** 2, axis=(1, 2)))
    err, err_raw = np.mean(err, axis=0), np.mean(err_raw, axis=0)
    assert np.all(err < err_raw) and np.all(err[3:] < 0.3 * err_raw[3:])
    with pytest.raises(RuntimeError, match="already regularized"):
        regularize_exposure_psfs(psf_paths, cat_paths, 0.0, prior_mode="joint")


def test_the_workflow_offers_the_priors_the_module_has():
    """The workflow checks psfex_reg_prior before any job, from its own lists."""
    assert set(run_config.PIXEL_PSF_PRIORS) == set(JAX_NONAFFINE_MODES)
    # A PSFEx prior passes the module's check of the name: without penalties it
    # does nothing, and the joint ones ask for the PSFEx files.
    for prior in run_config.PSFEX_PRIORS:
        try:
            regularize_exposure_psfs(prior_mode=prior)
        except Exception as exc:
            assert "Unsupported prior_mode" not in str(exc)
    with pytest.raises(ValueError, match="Unsupported prior_mode"):
        regularize_exposure_psfs(prior_mode="stack-5")
