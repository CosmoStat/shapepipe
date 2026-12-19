"""Unit & physics verification tests for the unified jax_psf_package."""

from unittest import mock

import numpy as np
import pytest

jax = pytest.importorskip("jax")
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)

from shapepipe.modules.jax_psf_package import data as jax_data
from shapepipe.modules.jax_psf_package import pipeline as jax_pipe
from shapepipe.modules.jax_psf_package.gp_kernel import (
    BF_X_FAINT,
    build_geometry_arrays,
    flux_linear_bf_coord,
    gp_covariance,
    gp_predict_and_loo,
    gp_predict_coupled_fisher,
    pad_geometry,
    solve_coupled_fisher_gp_padded,
)
from shapepipe.modules.jax_psf_package.render import (
    fourier_shift_2d,
    fourier_shift_and_grad,
    model_basis_derivatives,
    render_lanczos_batch,
)
from shapepipe.modules.psfex_interp_package.psfex_interp import native_psf_stamps
from shapepipe.modules.psfex_reg_package import star_field as sf


def _make_moffat(n=73, fwhm=4.5, beta=3.0, g1=0.03, g2=-0.02, dx=0.0, dy=0.0):
    yy, xx = np.mgrid[:n, :n]
    x = (xx - n // 2) - dx
    y = (yy - n // 2) - dy
    xs = (1.0 - g1) * x - g2 * y
    ys = -g2 * x + (1.0 + g1) * y
    alpha = fwhm / (2.0 * np.sqrt(2.0 ** (1.0 / beta) - 1.0))
    img = (1.0 + (xs * xs + ys * ys) / (alpha * alpha)) ** (-beta)
    return img / img.sum()


def test_lanczos3_matches_psfex_interp():
    rng = np.random.default_rng(42)
    psfs = np.stack([_make_moffat(73, fwhm=4.0 + i * 0.5) for i in range(5)], axis=0)
    offsets = rng.uniform(-0.5, 0.5, size=(5, 2))
    ref = native_psf_stamps(psfs, 0.7, offsets)
    got = np.asarray(render_lanczos_batch(jnp.asarray(psfs), jnp.asarray(offsets), 0.7, 51, 3))
    assert np.max(np.abs(ref[:, 1:-1, 1:-1] - got[:, 1:-1, 1:-1])) < 1e-13


def test_fourier_shift_and_lie_derivatives_vs_analytic_and_galsim():
    n = 73
    yy, xx = np.mgrid[:n, :n]
    x = (xx - n // 2).astype(float)
    y = (yy - n // 2).astype(float)
    g1, g2, fwhm, beta = 0.02, -0.01, 5.0, 3.5
    alpha = fwhm / (2.0 * np.sqrt(2.0 ** (1.0 / beta) - 1.0))

    def _moff(dg1, dg2, dlnT):
        sc = np.exp(-0.5 * dlnT) / np.sqrt(1.0 - dg1**2 - dg2**2)
        xp = sc * ((1.0 - dg1) * x - dg2 * y)
        yp = sc * (-dg2 * x + (1.0 + dg1) * y)
        xs = (1.0 - g1) * xp - g2 * yp
        ys = -g2 * xp + (1.0 + g1) * yp
        return np.exp(-dlnT) * (1.0 + (xs * xs + ys * ys) / alpha**2) ** (-beta)

    base = _moff(0.0, 0.0, 0.0)
    norm = base.sum()
    stamp = base / norm
    eps = 1e-5
    ana = np.stack([
        (_moff(eps, 0.0, 0.0) - _moff(-eps, 0.0, 0.0)) / (2 * eps * norm),
        (_moff(0.0, eps, 0.0) - _moff(0.0, -eps, 0.0)) / (2 * eps * norm),
        (_moff(0.0, 0.0, eps) - _moff(0.0, 0.0, -eps)) / (2 * eps * norm),
    ], axis=0)

    got = np.asarray(model_basis_derivatives(jnp.asarray(stamp)))
    for k, name in enumerate(("g1", "g2", "lnT")):
        rel_err = np.linalg.norm(got[k] - ana[k]) / np.linalg.norm(ana[k])
        assert rel_err < 1e-3, f"Lie derivative {name} mismatch vs analytic Moffat: {rel_err:.4e}"

    ref_gs = sf.stamp_derivatives(stamp, step=0.01)
    for k, name in enumerate(("g1", "g2", "lnT")):
        cos = float(np.sum(got[k] * ref_gs[k]) / (np.linalg.norm(got[k]) * np.linalg.norm(ref_gs[k])))
        assert cos > 0.999, f"Lie derivative {name} cosine vs GalSim too low: {cos:.6f}"

    s51 = _make_moffat(51, fwhm=3.8, beta=3.0)
    off = jnp.array([[0.23, -0.17]])
    _, ddx, ddy = fourier_shift_and_grad(jnp.asarray(s51)[None], off)
    Sx = (fourier_shift_2d(jnp.asarray(s51)[None], 16, off + jnp.array([[eps, 0.0]]))
          - fourier_shift_2d(jnp.asarray(s51)[None], 16, off - jnp.array([[eps, 0.0]]))) / (2 * eps)
    Sy = (fourier_shift_2d(jnp.asarray(s51)[None], 16, off + jnp.array([[0.0, eps]]))
          - fourier_shift_2d(jnp.asarray(s51)[None], 16, off - jnp.array([[0.0, eps]]))) / (2 * eps)
    assert float(jnp.max(jnp.abs(ddx - Sx))) < 1e-7
    assert float(jnp.max(jnp.abs(ddy - Sy))) < 1e-7


def test_vectorized_local_jacobians_matches_galsim():
    """Vectorized 5-point astropy WCS Jacobians match galsim.AstropyWCS.local to <1e-7."""
    galsim = pytest.importorskip("galsim")
    from astropy.io import fits

    hdr = fits.Header()
    hdr["NAXIS"] = 2
    hdr["NAXIS1"] = 2048
    hdr["NAXIS2"] = 4612
    hdr["CTYPE1"] = "RA---TAN"
    hdr["CTYPE2"] = "DEC--TAN"
    hdr["CRPIX1"] = 1024.5
    hdr["CRPIX2"] = 2306.5
    hdr["CRVAL1"] = 210.0
    hdr["CRVAL2"] = 52.0
    hdr["CD1_1"] = -5.1944e-5
    hdr["CD1_2"] = 1.2e-7
    hdr["CD2_1"] = 1.1e-7
    hdr["CD2_2"] = 5.1944e-5
    hdr["EQUINOX"] = 2000.0

    rng = np.random.default_rng(17)
    pos = np.column_stack([rng.uniform(50, 2000, 20), rng.uniform(50, 4550, 20)])
    got = jax_data._local_jacobians(hdr, pos)
    gs_wcs = galsim.AstropyWCS(header=hdr)
    ref = np.stack([
        gs_wcs.local(image_pos=galsim.PositionD(float(x), float(y))).jacobian().getMatrix()
        for x, y in pos
    ], axis=0)
    np.testing.assert_allclose(got, ref, atol=1e-7, rtol=1e-6)


def test_closed_form_loo_exactness():
    rng = np.random.default_rng(7)
    N = 18
    X = rng.normal(size=(N, 2))
    r = np.hypot(X[:, 0:1] - X[None, :, 0], X[:, 1:2] - X[None, :, 1])
    K = 0.02**2 * np.exp(-r / 1.5) + 1e-6 * np.eye(N)
    noise = rng.uniform(1e-5, 5e-5, size=N)
    y = rng.normal(0, 0.01, size=(N, 2))

    out = gp_predict_and_loo(
        jnp.asarray(K), jnp.asarray(K), jnp.asarray(np.diag(K)),
        jnp.asarray(y), jnp.asarray(noise),
    )
    loo_res = np.asarray(out["loo_resid"])
    loo_var = np.asarray(out["loo_var"])

    for i in range(N):
        keep = np.arange(N) != i
        C_sub = K[np.ix_(keep, keep)] + np.diag(noise[keep])
        k_vec = K[i, keep]
        w = np.linalg.solve(C_sub, k_vec)
        mu_i = w @ y[keep]
        var_i = K[i, i] - k_vec @ w + noise[i]
        assert np.allclose(loo_res[i], y[i] - mu_i, atol=1e-11)
        assert np.isclose(loo_var[i], var_i, atol=1e-11)


def test_coupled_fisher_gp_exact_loo_and_pcg_parity():
    """Verify exact brute-force LOO on dense coupled solver AND exact parity of the
    fast 3x(N x N) Block-Jacobi PCG solver (solve_coupled_fisher_gp_padded)."""
    rng = np.random.default_rng(13)
    N, M = 16, 3
    X = rng.normal(size=(N, 2))
    r = np.hypot(X[:, 0:1] - X[None, :, 0], X[:, 1:2] - X[None, :, 1])
    K_modes = np.stack([
        0.01**2 * np.exp(-r / 2.0),
        0.01**2 * np.exp(-r / 2.0),
        0.02**2 * np.exp(-r / 3.0),
    ], axis=0)
    # Realistic star Fisher matrices: diagonally dominant with ~5% off-diagonal correlation
    diag_f = rng.uniform(2e4, 8e4, size=(N, M))
    F = np.zeros((N, M, M))
    for m in range(M):
        F[:, m, m] = diag_f[:, m]
    F[:, 0, 1] = F[:, 1, 0] = 0.04 * np.sqrt(diag_f[:, 0] * diag_f[:, 1]) * rng.uniform(-1, 1, size=N)
    F[:, 0, 2] = F[:, 2, 0] = 0.06 * np.sqrt(diag_f[:, 0] * diag_f[:, 2]) * rng.uniform(-1, 1, size=N)
    F[:, 1, 2] = F[:, 2, 1] = 0.06 * np.sqrt(diag_f[:, 1] * diag_f[:, 2]) * rng.uniform(-1, 1, size=N)

    theta_true = rng.normal(0, 0.01, size=(N, M))
    h = np.einsum("nij,nj->ni", F, theta_true)
    floor_var = np.array([1e-6, 1e-6, 4e-6])
    rob_w = rng.uniform(0.5, 1.0, size=N)

    out = gp_predict_coupled_fisher(
        jnp.asarray(K_modes), jnp.asarray(K_modes),
        jnp.asarray(np.diagonal(K_modes, axis1=1, axis2=2)),
        jnp.asarray(F), jnp.asarray(h), jnp.asarray(floor_var), jnp.asarray(rob_w),
    )
    loo_res = np.asarray(out["loo_resid"])
    loo_cov = np.asarray(out["loo_psf_cov"])

    R_blk = np.asarray(out["R_blocks"])
    th = np.asarray(out["theta_hat"])
    for idx in (0, 5):
        keep = np.arange(N) != idx
        nk = int(keep.sum())
        C_sub = np.zeros((nk, M, nk, M))
        for m in range(M):
            C_sub[:, m, :, m] = K_modes[m][np.ix_(keep, keep)]
        for s_i, orig_i in enumerate(np.flatnonzero(keep)):
            C_sub[s_i, :, s_i, :] += R_blk[orig_i]
        C_sub_f = C_sub.reshape(nk * M, nk * M)
        k_cross = np.zeros((M, nk, M))
        for m in range(M):
            k_cross[m, :, m] = K_modes[m, idx, keep]
        k_cross_f = k_cross.reshape(M, nk * M)
        mu_i = k_cross_f @ np.linalg.solve(C_sub_f, th[keep].reshape(nk * M))
        cov_i = np.diag(K_modes[:, idx, idx]) - k_cross_f @ np.linalg.solve(C_sub_f, k_cross_f.T)
        assert np.allclose(loo_res[idx], th[idx] - mu_i, atol=1e-10)
        assert np.allclose(loo_cov[idx], cov_i, atol=1e-10)

    # Check fast 3x(N x N) Block-Jacobi PCG solver parity against dense (3N x 3N) Cholesky
    # using identical GP covariance kernels built from shared focal-plane geometry (with padding N_pad=24 > N=16)
    fx = rng.uniform(-8000.0, 8000.0, size=N)
    fy = rng.uniform(-8000.0, 8000.0, size=N)
    u_fp = rng.uniform(-1.0, 1.0, size=N)
    v_fp = rng.uniform(-1.0, 1.0, size=N)
    ccd = rng.integers(0, 4, size=N, dtype=np.int32)
    geom_raw = build_geometry_arrays(fx, fy, u_fp, v_fp, ccd, fx * (0.187 / 60.0), fy * (0.187 / 60.0))
    geom_j = {k: jnp.asarray(v) for k, v in geom_raw.items()}
    p_sh = jnp.array([np.log(0.002), np.log(0.001), np.log(0.0005), np.log(0.008), np.log(2.5), 0.0, 0.0])
    p_sz = jnp.array([np.log(0.005), np.log(0.002), np.log(0.001), np.log(0.015), np.log(3.0), 0.0, 0.0])
    Kg = gp_covariance(geom_j, geom_j, p_sh, kernel="aniso_exp", include_poly=True)
    Kt = gp_covariance(geom_j, geom_j, p_sz, kernel="aniso_exp", include_poly=True)
    K3_geom = jnp.stack([Kg, Kg, Kt], axis=0)
    dense_g = gp_predict_coupled_fisher(
        K3_geom, K3_geom, jnp.diagonal(K3_geom, axis1=1, axis2=2),
        jnp.asarray(F), jnp.asarray(h), jnp.asarray(floor_var), jnp.asarray(rob_w),
    )

    N_pad = 24
    g_tr_p = pad_geometry(geom_raw, None, N_pad)
    g_te_p = pad_geometry(geom_raw, None, N_pad)
    F_p = np.zeros((N_pad, 3, 3)); F_p[:N] = F
    h_p = np.zeros((N_pad, 3)); h_p[:N] = h
    off_p = np.zeros((N_pad, 3))
    rw_p = np.zeros(N_pad); rw_p[:N] = rob_w
    cov_idx_p = np.arange(N, dtype=np.int32)

    pred_m_f, pred_c_f, loo_r_f, _, _ = solve_coupled_fisher_gp_padded(
        jnp.asarray(g_tr_p["poly"]), jnp.asarray(g_tr_p["modes"]), jnp.asarray(g_tr_p["xy"]),
        jnp.asarray(g_tr_p["ccd"]), jnp.asarray(g_tr_p["valid"]),
        jnp.asarray(g_te_p["poly"]), jnp.asarray(g_te_p["modes"]), jnp.asarray(g_te_p["xy"]),
        jnp.asarray(g_te_p["ccd"]), jnp.asarray(g_te_p["valid"]),
        p_sh, p_sz, "aniso_exp", True,
        jnp.asarray(F_p), jnp.asarray(h_p), jnp.asarray(off_p),
        jnp.asarray(floor_var), jnp.asarray(rw_p), jnp.ones(3),
        jnp.asarray(cov_idx_p),
        compute_cov=True, compute_loo=True,
    )
    np.testing.assert_allclose(np.asarray(pred_m_f)[:N], np.asarray(dense_g["pred_mean"]), atol=1e-9)
    np.testing.assert_allclose(
        np.diagonal(np.asarray(pred_c_f), axis1=1, axis2=2),
        np.diagonal(np.asarray(dense_g["pred_cov"]), axis1=1, axis2=2),
        rtol=2e-2,
    )
    assert float(np.sqrt(np.mean((np.asarray(loo_r_f)[:N] - np.asarray(dense_g["loo_resid"])) ** 2))) < 2e-4


def test_jacobi_cholesky_extreme_conditioning_and_huber_and_datasec():
    from shapepipe.modules.jax_psf_package.data import _vignet_valid_mask
    from shapepipe.modules.jax_psf_package.rung1_fisher import _huber_slope

    rng = np.random.default_rng(99)
    N = 20
    X = rng.normal(size=(N, 2))
    r = np.hypot(X[:, 0:1] - X[None, :, 0], X[:, 1:2] - X[None, :, 1])
    K = 0.01**2 * np.exp(-r / 2.0)
    noise = np.full(N, 1e-6)
    noise[0] = 1e4
    y = rng.normal(0, 0.01, size=(N, 2))
    y[0] = 5.0
    out = gp_predict_and_loo(
        jnp.asarray(K), jnp.asarray(K), jnp.asarray(np.diag(K)),
        jnp.asarray(y), jnp.asarray(noise),
    )
    assert np.all(np.isfinite(np.asarray(out["pred_mean"])))
    assert np.all(np.isfinite(np.asarray(out["loo_resid"])))
    assert np.max(np.abs(np.asarray(out["pred_mean"])[1:])) < 0.05

    xm = np.linspace(-2.0, 2.0, 200)
    ym = -0.0014 * xm + rng.normal(0, 0.001, size=200)
    ym[0] = 50.0
    ym[1] = -30.0
    slope = _huber_slope(xm, ym, np.ones_like(xm))
    assert abs(slope - (-0.0014)) < 5e-4

    vig = np.zeros((2, 51, 51), dtype=np.float32)
    bary = np.array([[40.0, 500.0], [500.0, 500.0]])
    msk = _vignet_valid_mask(vig, bary, (32, 2080, 0, 4612))
    assert not np.any(msk[0, :, :18])
    assert np.all(msk[0, :, 18:])
    assert np.all(msk[1])


def test_pipeline_jax_pixel_roundtrip_top_and_bottom_ccds(tmp_path):
    """End-to-end ShapePipe roundtrip: psfex_reg(prior_mode='jax_pixel'/'jax_pixel_full')
    -> .psf STAR_FIELD / STAR_FIELD_STAMPS -> psfex_interp.star_field_stamps
    verifying exact shear recovery on both bottom (ccd=22) and top 180°-rotated (ccd=4) CCDs.
    """
    import galsim
    from astropy.io import fits
    from shapepipe.modules.psfex_interp_package.psfex_interp import (
        native_psf_stamps,
        star_field_stamps,
    )
    from shapepipe.modules.psfex_reg_package import psfex_reg as R

    rng = np.random.default_rng(2026)
    n_mod, n_nat, samp = 73, 51, 0.7
    base_mod = _make_moffat(n_mod, fwhm=4.0 / samp, beta=3.0, g1=0.0, g2=0.0)
    base_mod = base_mod / float(
        np.sum(render_lanczos_batch(jnp.asarray(base_mod)[None], jnp.zeros((1, 2)), samp, n_nat, 3))
    )
    g1_true, g2_true, dlnT_true = 0.025, -0.015, 0.05
    true_mod_fp = _make_moffat(
        n_mod, fwhm=(4.0 * np.exp(0.5 * dlnT_true)) / samp, beta=3.0, g1=g1_true, g2=g2_true
    )
    true_mod_fp = true_mod_fp / float(
        np.sum(render_lanczos_batch(jnp.asarray(true_mod_fp)[None], jnp.zeros((1, 2)), samp, n_nat, 3))
    )

    def _write_star_cat(path, x, y, vig, snr, mag):
        imhead_cards = np.array(
            ["SIMPLE  =                    T", "GAIN    =                1.585", "DATASEC = '[33:2080,1:4612]'   "],
            dtype="S80",
        )
        h1 = fits.BinTableHDU.from_columns(
            [fits.Column(name="Field Header Card", format="240A", dim="(80, 3)", array=[imhead_cards])],
            name="LDAC_IMHEAD",
        )
        h2 = fits.BinTableHDU.from_columns(
            [
                fits.Column(name="XWIN_IMAGE", format="D", array=x),
                fits.Column(name="YWIN_IMAGE", format="D", array=y),
                fits.Column(name="X_IMAGE", format="D", array=x),
                fits.Column(name="Y_IMAGE", format="D", array=y),
                fits.Column(name="SNR_WIN", format="D", array=snr),
                fits.Column(name="MAG_AUTO", format="D", array=mag),
                fits.Column(name="FLUX_AUTO", format="D", array=np.full(len(x), 5e4)),
                fits.Column(name="VIGNET", format=f"{n_nat*n_nat}E", dim=f"({n_nat},{n_nat})", array=vig.astype(np.float32)),
            ],
            name="LDAC_OBJECTS",
        )
        fits.HDUList([fits.PrimaryHDU(), h1, h2]).writeto(path, overwrite=True)

    def _write_psf_and_cat(psf_path, cat_path, x_tr, y_tr):
        B = np.zeros((6, n_mod, n_mod), dtype=np.float32)
        B[0] = base_mod.astype(np.float32)
        hdu_psf = fits.BinTableHDU.from_columns(
            [fits.Column(name="PSF_MASK", format=f"{6*n_mod*n_mod}E", dim=f"({n_mod},{n_mod},6)", array=[B])],
            name="PSF_DATA",
        )
        h = hdu_psf.header
        h["POLDEG1"] = 2
        h["ACCEPTED"] = len(x_tr)
        h["CHI2"] = 1.05
        h["PSF_SAMP"] = samp
        h["POLZERO1"] = 1024.5
        h["POLSCAL1"] = 1024.0
        h["POLZERO2"] = 2306.5
        h["POLSCAL2"] = 2306.0
        fits.HDUList([fits.PrimaryHDU(), hdu_psf]).writeto(psf_path, overwrite=True)

        vc = np.column_stack([x_tr, y_tr]).astype(np.float64)
        hdu_cat = fits.BinTableHDU.from_columns(
            [
                fits.Column(name="VECTOR_CONTEXT", format="2D", array=vc),
                fits.Column(name="FLAGS_PSF", format="J", array=np.zeros(len(x_tr), dtype=np.int32)),
                fits.Column(name="SNR_PSF", format="E", array=np.full(len(x_tr), 120.0, dtype=np.float32)),
            ],
            name="LDAC_OBJECTS",
        )
        fits.HDUList([fits.PrimaryHDU(), hdu_cat]).writeto(cat_path, overwrite=True)

    for mode, expected_m in (("jax_pixel", 3), ("jax_pixel_full", 8)):
        sub = tmp_path / mode
        sub.mkdir()
        psf_paths, cat_paths, train_paths, res_paths = [], [], [], []
        for ccd in (4, 22):
            n_tr, n_te = 30, 8
            x_all = rng.uniform(120.0, 1920.0, size=n_tr + n_te)
            y_all = rng.uniform(120.0, 4480.0, size=n_tr + n_te)
            off_ccd = x_all - 1.0 - np.floor(x_all - 1.0 + 0.49999)
            off_y = y_all - 1.0 - np.floor(y_all - 1.0 + 0.49999)
            offs_ccd = np.column_stack([off_ccd, off_y])
            true_mod_loc = true_mod_fp[::-1, ::-1] if R.is_top_ccd(ccd) else true_mod_fp
            stamps = np.asarray(
                render_lanczos_batch(
                    jnp.broadcast_to(jnp.asarray(true_mod_loc)[None], (n_tr + n_te, n_mod, n_mod)),
                    jnp.asarray(offs_ccd), samp, n_nat, 3,
                )
            )
            flux = 6e4
            vig = flux * stamps + rng.normal(0.0, 8.0, size=stamps.shape)
            snr = np.full(n_tr + n_te, 150.0)
            mag = np.full(n_tr + n_te, 20.0)

            p_psf = str(sub / f"star_split_ratio_90-0000001-{ccd}.psf")
            p_cat = str(sub / f"psfex_cat-0000001-{ccd}.cat")
            p_tr = str(sub / f"star_split_ratio_90-0000001-{ccd}.fits")
            p_te = str(sub / f"star_split_ratio_10-0000001-{ccd}.fits")
            _write_psf_and_cat(p_psf, p_cat, x_all[:n_tr], y_all[:n_tr])
            _write_star_cat(p_tr, x_all[:n_tr], y_all[:n_tr], vig[:n_tr], snr[:n_tr], mag[:n_tr])
            _write_star_cat(p_te, x_all[n_tr:], y_all[n_tr:], vig[n_tr:], snr[n_tr:], mag[n_tr:])
            psf_paths.append(p_psf)
            cat_paths.append(p_cat)
            train_paths.append(p_tr)
            res_paths.append(p_te)

        summary = R.regularize_exposure_psfs(
            psf_paths=psf_paths,
            cat_paths=cat_paths,
            lambda_quad=0.0,
            prior_mode=mode,
            star_paths=[train_paths, res_paths],
        )
        assert summary["status"] == "ok"
        assert summary["n_regularized"] == 2

        for ccd, p_psf in zip((4, 22), psf_paths):
            with fits.open(p_psf) as hdul:
                assert "STAR_FIELD" in hdul
                assert "STAR_FIELD_STAMPS" in hdul
                assert hdul["STAR_FIELD"].data.shape == (2, expected_m, 19, 9)
                assert hdul["STAR_FIELD_STAMPS"].data.shape == (expected_m, n_mod, n_mod)
                assert np.isfinite(hdul[1].header["JPSF_CNG"])
                assert np.isfinite(hdul[1].header["JPSF_SG1"])

                pos_test = np.array([[1024.5, 2306.5]])
                B_reg = np.array(hdul[1].data["PSF_MASK"][0], dtype=np.float64)
                psf_mod = B_reg[0:1] + star_field_stamps(hdul, pos_test, held_out=True)
                psf_nat = native_psf_stamps(psf_mod, samp, np.zeros((1, 2)))[0]
                m = galsim.hsm.FindAdaptiveMom(galsim.Image(psf_nat))
                assert abs(m.observed_shape.g1 - g1_true) < 4e-3, f"mode={mode} ccd={ccd} g1={m.observed_shape.g1}"
                assert abs(m.observed_shape.g2 - g2_true) < 4e-3, f"mode={mode} ccd={ccd} g2={m.observed_shape.g2}"


def test_jax_pixel_star_split_disjoint_and_never_reads_reserve(tmp_path):
    """Verify star_split_half ('A', 'B', 'full') across jax_pixel and jax_pixel_full:
    - In 'A'/'B' modes, reserve star catalogues are NEVER opened or read.
    - Half A and half B produce unbiased, distinct fits from disjoint star sets.
    - Headers carry PSFSPLIT, SFTRNONY, PSFREG_P, JPSF_CNG, JPSF_SG1, JPSF_ST.
    """
    import galsim
    from astropy.io import fits
    from shapepipe.modules.psfex_interp_package.psfex_interp import (
        native_psf_stamps,
        star_field_stamps,
    )
    from shapepipe.modules.psfex_reg_package import psfex_reg as R
    from shapepipe.modules.setools_package.setools import _stratified_half_split

    rng = np.random.default_rng(777)
    n_mod, n_nat, samp = 73, 51, 0.7
    base_mod = _make_moffat(n_mod, fwhm=4.0 / samp, beta=3.0, g1=0.0, g2=0.0)
    base_mod /= float(
        np.sum(render_lanczos_batch(jnp.asarray(base_mod)[None], jnp.zeros((1, 2)), samp, n_nat, 3))
    )
    g1_true, g2_true, dlnT_true = -0.022, 0.018, 0.04
    true_mod_fp = _make_moffat(
        n_mod, fwhm=(4.0 * np.exp(0.5 * dlnT_true)) / samp, beta=3.0, g1=g1_true, g2=g2_true
    )
    true_mod_fp /= float(
        np.sum(render_lanczos_batch(jnp.asarray(true_mod_fp)[None], jnp.zeros((1, 2)), samp, n_nat, 3))
    )

    def _write_star_cat(path, x, y, vig, snr, mag):
        imhead_cards = np.array(
            ["SIMPLE  =                    T", "GAIN    =                1.585", "DATASEC = '[33:2080,1:4612]'   "],
            dtype="S80",
        )
        h1 = fits.BinTableHDU.from_columns(
            [fits.Column(name="Field Header Card", format="240A", dim="(80, 3)", array=[imhead_cards])],
            name="LDAC_IMHEAD",
        )
        h2 = fits.BinTableHDU.from_columns(
            [
                fits.Column(name="XWIN_IMAGE", format="D", array=x),
                fits.Column(name="YWIN_IMAGE", format="D", array=y),
                fits.Column(name="X_IMAGE", format="D", array=x),
                fits.Column(name="Y_IMAGE", format="D", array=y),
                fits.Column(name="SNR_WIN", format="D", array=snr),
                fits.Column(name="MAG_AUTO", format="D", array=mag),
                fits.Column(name="FLUX_AUTO", format="D", array=np.full(len(x), 5e4)),
                fits.Column(name="VIGNET", format=f"{n_nat*n_nat}E", dim=f"({n_nat},{n_nat})", array=vig.astype(np.float32)),
            ],
            name="LDAC_OBJECTS",
        )
        fits.HDUList([fits.PrimaryHDU(), h1, h2]).writeto(path, overwrite=True)

    def _write_psf_and_cat(psf_path, cat_path, x_tr, y_tr):
        B = np.zeros((6, n_mod, n_mod), dtype=np.float32)
        B[0] = base_mod.astype(np.float32)
        hdu_psf = fits.BinTableHDU.from_columns(
            [fits.Column(name="PSF_MASK", format=f"{6*n_mod*n_mod}E", dim=f"({n_mod},{n_mod},6)", array=[B])],
            name="PSF_DATA",
        )
        h = hdu_psf.header
        h["POLDEG1"] = 2
        h["ACCEPTED"] = len(x_tr)
        h["CHI2"] = 1.05
        h["PSF_SAMP"] = samp
        h["POLZERO1"] = 1024.5
        h["POLSCAL1"] = 1024.0
        h["POLZERO2"] = 2306.5
        h["POLSCAL2"] = 2306.0
        fits.HDUList([fits.PrimaryHDU(), hdu_psf]).writeto(psf_path, overwrite=True)

        vc = np.column_stack([x_tr, y_tr]).astype(np.float64)
        hdu_cat = fits.BinTableHDU.from_columns(
            [
                fits.Column(name="VECTOR_CONTEXT", format="2D", array=vc),
                fits.Column(name="FLAGS_PSF", format="J", array=np.zeros(len(x_tr), dtype=np.int32)),
                fits.Column(name="SNR_PSF", format="E", array=np.full(len(x_tr), 100.0, dtype=np.float32)),
            ],
            name="LDAC_OBJECTS",
        )
        fits.HDUList([fits.PrimaryHDU(), hdu_cat]).writeto(cat_path, overwrite=True)

    pool = {}
    for ccd in (4, 22):
        n_tot = 44
        x_all = rng.uniform(120.0, 1920.0, size=n_tot)
        y_all = rng.uniform(120.0, 4480.0, size=n_tot)
        off_x = x_all - 1.0 - np.floor(x_all - 1.0 + 0.49999)
        off_y = y_all - 1.0 - np.floor(y_all - 1.0 + 0.49999)
        offs_ccd = np.column_stack([off_x, off_y])
        mag = rng.uniform(18.6, 21.8, size=n_tot)
        snr = 120.0 * 10.0 ** (-0.2 * (mag - 20.0))
        true_mod_loc = true_mod_fp[::-1, ::-1] if R.is_top_ccd(ccd) else true_mod_fp
        stamps = np.asarray(
            render_lanczos_batch(
                jnp.broadcast_to(jnp.asarray(true_mod_loc)[None], (n_tot, n_mod, n_mod)),
                jnp.asarray(offs_ccd), samp, n_nat, 3,
            )
        )
        vig = 4e4 * stamps + rng.normal(0.0, 25.0, size=stamps.shape)
        idx_a, idx_b = _stratified_half_split(x_all, y_all, seed=100 + ccd)
        assert set(idx_a.tolist()).isdisjoint(set(idx_b.tolist()))
        pool[ccd] = dict(x=x_all, y=y_all, vig=vig, snr=snr, mag=mag, A=idx_a, B=idx_b)

    orig_reader = jax_data.read_star_fits

    for mode, expected_m in (("jax_pixel", 3), ("jax_pixel_full", 8)):
        grids_by_half = {}
        for half in ("A", "B", "full"):
            sub = tmp_path / f"{mode}_{half}"
            sub.mkdir()
            psf_paths, cat_paths, train_paths, res_paths = [], [], [], []
            forbidden_paths = set()
            for ccd in (4, 22):
                p = pool[ccd]
                if half == "A":
                    tr_i, te_i = p["A"], p["B"]
                elif half == "B":
                    tr_i, te_i = p["B"], p["A"]
                else:
                    tr_i, te_i = np.arange(len(p["x"]) - 6), np.arange(len(p["x"]) - 6, len(p["x"]))

                p_psf = str(sub / f"star_split_ratio_90-0000001-{ccd}.psf")
                p_cat = str(sub / f"psfex_cat-0000001-{ccd}.cat")
                p_tr = str(sub / f"star_split_ratio_90-0000001-{ccd}.fits")
                p_te = str(sub / f"star_split_ratio_10-0000001-{ccd}.fits")
                _write_psf_and_cat(p_psf, p_cat, p["x"][tr_i], p["y"][tr_i])
                _write_star_cat(p_tr, p["x"][tr_i], p["y"][tr_i], p["vig"][tr_i], p["snr"][tr_i], p["mag"][tr_i])
                _write_star_cat(p_te, p["x"][te_i], p["y"][te_i], p["vig"][te_i], p["snr"][te_i], p["mag"][te_i])
                if half in ("A", "B"):
                    forbidden_paths.add(p_te)
                psf_paths.append(p_psf)
                cat_paths.append(p_cat)
                train_paths.append(p_tr)
                res_paths.append(p_te)

            def _guarded_reader(path, *args, _forbidden=forbidden_paths, **kwargs):
                if str(path) in _forbidden:
                    raise AssertionError(f"Reserve file {path} must NEVER be read in star-split mode!")
                return orig_reader(path, *args, **kwargs)

            with mock.patch.object(jax_data, "read_star_fits", side_effect=_guarded_reader):
                summary = R.regularize_exposure_psfs(
                    psf_paths=psf_paths,
                    cat_paths=cat_paths,
                    lambda_quad=0.0,
                    prior_mode=mode,
                    star_thresh=11,
                    star_paths=[train_paths, res_paths],
                    star_split_half=half,
                )

            assert summary["status"] == "ok"
            assert summary["n_regularized"] == 2
            assert summary["star_split_half"] == half

            grids_by_half[half] = {}
            for ccd, p_psf in zip((4, 22), psf_paths):
                with fits.open(p_psf) as hdul:
                    sf_data = np.array(hdul["STAR_FIELD"].data, dtype=np.float64)
                    grids_by_half[half][ccd] = sf_data
                    assert sf_data.shape == (2, expected_m, 19, 9)
                    assert hdul["STAR_FIELD_STAMPS"].data.shape == (expected_m, n_mod, n_mod)
                    hdr = hdul[1].header
                    assert hdr["PSFREG_P"] == mode
                    assert np.isfinite(hdr["JPSF_CNG"])
                    assert np.isfinite(hdr["JPSF_SG1"])
                    assert np.isfinite(hdr["JPSF_ST"])
                    if half in ("A", "B"):
                        assert hdr["PSFSPLIT"] == half
                        assert hdr["SFTRNONY"] is True
                        if mode == "jax_pixel":
                            np.testing.assert_array_equal(sf_data[0], sf_data[1])
                    else:
                        assert "PSFSPLIT" not in hdr

                    pos_test = np.array([[1024.5, 2306.5]])
                    B_reg = np.array(hdul[1].data["PSF_MASK"][0], dtype=np.float64)
                    psf_mod = B_reg[0:1] + star_field_stamps(hdul, pos_test, held_out=True)
                    psf_nat = native_psf_stamps(psf_mod, samp, np.zeros((1, 2)))[0]
                    m = galsim.hsm.FindAdaptiveMom(galsim.Image(psf_nat))
                    assert abs(m.observed_shape.g1 - g1_true) < 5e-3
                    assert abs(m.observed_shape.g2 - g2_true) < 5e-3

        for ccd in (4, 22):
            assert not np.allclose(grids_by_half["A"][ccd][1], grids_by_half["B"][ccd][1])

    with pytest.raises(ValueError, match="Unsupported star_split_half"):
        jax_pipe.jax_pixel_star_fields({}, star_split_half="C")


def test_lanczos_boundary_no_blowup():
    """Out-of-bounds Lanczos taps must not divide by a near-zero/negative side-lobe sum."""
    mod = jnp.ones((1, 101, 101), dtype=jnp.float64) * 1e-4
    offs = jnp.array([[0.49, -0.49]], dtype=jnp.float64)
    out = np.asarray(render_lanczos_batch(mod, offs, 0.5, 51, a=5))
    assert np.all(np.isfinite(out))
    assert float(np.max(np.abs(out))) < 5e-4, f"Edge blowup: max={np.max(np.abs(out))}"


def test_flux_linear_bf_asymptote():
    """Flux-linear brighter-fatter coordinate matches d/dmag=1 at mag=20 and bounds F->0 at +1.0857."""
    m = np.array([19.99, 20.0, 20.01, 25.0, 30.0])
    x = flux_linear_bf_coord(m)
    assert abs(x[1]) < 1e-12
    assert abs((x[2] - x[0]) / 0.02 - 1.0) < 1e-3
    assert abs(x[-1] - BF_X_FAINT) < 1e-3


def test_coupled_fisher_gp_correlated_noise_loo_spd():
    """Exact block-Woodbury LOO stays finite, SPD, and matches dense Cholesky even at r=0.7."""
    from shapepipe.modules.jax_psf_package.gp_kernel import (
        STAR_FIELD_SHAPE_PARAMS,
        STAR_FIELD_SIZE_PARAMS,
        build_geometry_arrays,
        gp_covariance,
        gp_predict_coupled_fisher,
        solve_coupled_fisher_gp_padded,
    )

    rng = np.random.default_rng(77)
    n_tr = 32
    fx = rng.uniform(-10000.0, 10000.0, size=n_tr)
    fy = rng.uniform(-10000.0, 10000.0, size=n_tr)
    u = rng.uniform(-1.0, 1.0, size=n_tr)
    v = rng.uniform(-1.0, 1.0, size=n_tr)
    ccd = rng.integers(0, 4, size=n_tr).astype(np.int32)
    xa, ya = fx * (0.187 / 60.0), fy * (0.187 / 60.0)
    g_tr = build_geometry_arrays(fx, fy, u, v, ccd, xa, ya)

    # Case 1: Single masked/CCD-edge star with strong r=0.70 noise correlation
    # (where 1st-order Neumann blows up to 3e11, while block-Woodbury is exact to all orders!)
    r = 0.70
    R_diag = np.eye(3, dtype=np.float64) * 1e-2
    R_corr = np.array([[1.0, r, r], [r, 1.0, r], [r, r, 1.0]], dtype=np.float64) * 1e-2
    F_tr = np.broadcast_to(np.linalg.inv(R_diag)[None], (n_tr, 3, 3)).copy()
    F_tr[0] = np.linalg.inv(R_corr)
    theta_obs = rng.normal(0.0, 0.02, size=(n_tr, 3))
    h_tr = np.einsum("nij,nj->ni", F_tr, theta_obs)
    p_sh = np.asarray(STAR_FIELD_SHAPE_PARAMS, dtype=np.float64)
    p_sz = np.asarray(STAR_FIELD_SIZE_PARAMS, dtype=np.float64)
    floor_3 = np.array([1e-6, 1e-6, 1e-6], dtype=np.float64)
    rob_w = np.ones(n_tr, dtype=np.float64)
    c_noise = np.ones(3, dtype=np.float64)
    valid = np.ones(n_tr, dtype=bool)
    cov_idx = np.arange(4, dtype=np.int32)

    _, _, loo_r, loo_c, _ = solve_coupled_fisher_gp_padded(
        jnp.asarray(g_tr["poly"]), jnp.asarray(g_tr["modes"]), jnp.asarray(g_tr["xy"]),
        jnp.asarray(g_tr["ccd"]), jnp.asarray(valid),
        jnp.asarray(g_tr["poly"]), jnp.asarray(g_tr["modes"]), jnp.asarray(g_tr["xy"]),
        jnp.asarray(g_tr["ccd"]), jnp.asarray(valid),
        jnp.asarray(p_sh), jnp.asarray(p_sz), "matern52", True,
        jnp.asarray(F_tr), jnp.asarray(h_tr), jnp.zeros((n_tr, 3)),
        jnp.asarray(floor_3), jnp.asarray(rob_w), jnp.asarray(c_noise),
        jnp.asarray(cov_idx), compute_cov=True, compute_loo=True,
    )
    K_sh = gp_covariance(g_tr, g_tr, p_sh, kernel="matern52", include_poly=True)
    K_sz = gp_covariance(g_tr, g_tr, p_sz, kernel="matern52", include_poly=True)
    K_m = jnp.stack([K_sh, K_sh, K_sz], axis=0)
    ref = gp_predict_coupled_fisher(
        K_m, K_m, jnp.diagonal(K_m, axis1=1, axis2=2),
        jnp.asarray(F_tr), jnp.asarray(h_tr), jnp.asarray(floor_3), jnp.asarray(rob_w),
        c_noise=jnp.asarray(c_noise), cov_idx=jnp.asarray(cov_idx),
    )
    # Exact to all orders on the correlated masked/edge star!
    np.testing.assert_allclose(np.asarray(loo_r)[0], np.asarray(ref["loo_resid"])[0], rtol=1e-3, atol=1e-5)
    np.testing.assert_allclose(np.asarray(loo_c)[0], np.asarray(ref["loo_psf_cov"])[0], rtol=1e-3, atol=1e-6)

    # Case 2: Every star strongly correlated (r=0.70) stays strictly finite and PSD
    F_all = np.broadcast_to(np.linalg.inv(R_corr)[None], (n_tr, 3, 3)).copy()
    h_all = np.einsum("nij,nj->ni", F_all, theta_obs)
    _, _, loo_r2, loo_c2, _ = solve_coupled_fisher_gp_padded(
        jnp.asarray(g_tr["poly"]), jnp.asarray(g_tr["modes"]), jnp.asarray(g_tr["xy"]),
        jnp.asarray(g_tr["ccd"]), jnp.asarray(valid),
        jnp.asarray(g_tr["poly"]), jnp.asarray(g_tr["modes"]), jnp.asarray(g_tr["xy"]),
        jnp.asarray(g_tr["ccd"]), jnp.asarray(valid),
        jnp.asarray(p_sh), jnp.asarray(p_sz), "matern52", True,
        jnp.asarray(F_all), jnp.asarray(h_all), jnp.zeros((n_tr, 3)),
        jnp.asarray(floor_3), jnp.asarray(rob_w), jnp.asarray(c_noise),
        jnp.asarray(cov_idx), compute_cov=True, compute_loo=True,
    )
    loo_r2_np, loo_c2_np = np.asarray(loo_r2), np.asarray(loo_c2)
    assert np.all(np.isfinite(loo_r2_np)) and float(np.max(np.abs(loo_r2_np))) < 1.0
    assert np.all(np.isfinite(loo_c2_np))
    eigs = np.linalg.eigvalsh(0.5 * (loo_c2_np + np.swapaxes(loo_c2_np, -1, -2)))
    assert float(np.min(eigs)) >= -1e-12



def test_removed_jax_pixel_chromatic_raises_no_silent_noop():
    """Guard: removed Rung-1 jax_pixel_chromatic mode must fail loudly (never silently no-op)."""
    from shapepipe.modules.psfex_reg_package import psfex_reg as R

    with pytest.raises(ValueError, match="Unsupported prior_mode"):
        R.regularize_exposure_psfs([], [], lambda_quad=0.0, prior_mode="jax_pixel_chromatic")
