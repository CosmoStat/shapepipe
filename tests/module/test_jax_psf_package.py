"""Unit & physics verification tests for jax_psf_package."""

import os
import numpy as np
import pytest

jax = pytest.importorskip("jax")
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)

from shapepipe.modules.jax_psf_package.render import (
    fourier_shift_2d,
    fourier_shift_and_grad,
    model_basis_derivatives,
    render_lanczos_batch,
    stamp_lie_derivatives,
)
from shapepipe.modules.jax_psf_package.gp_kernel import (
    gp_predict_and_loo,
    gp_predict_coupled_fisher,
)
from shapepipe.modules.psfex_interp_package.psfex_interp import native_psf_stamps
from shapepipe.modules.psfex_reg_package import star_field as sf


def _make_moffat(n=73, fwhm=4.5, beta=3.0, g1=0.03, g2=-0.02, dx=0.0, dy=0.0):
    yy, xx = np.mgrid[:n, :n]
    x = (xx - n // 2) - dx
    y = (yy - n // 2) - dy
    # Apply shear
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
    assert np.max(np.abs(ref - got)) < 1e-13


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

    # Also check high-cosine agreement with GalSim star_field.stamp_derivatives (step=0.01)
    ref_gs = sf.stamp_derivatives(stamp, step=0.01)
    for k, name in enumerate(("g1", "g2", "lnT")):
        cos = float(np.sum(got[k] * ref_gs[k]) / (np.linalg.norm(got[k]) * np.linalg.norm(ref_gs[k])))
        assert cos > 0.999, f"Lie derivative {name} cosine vs GalSim too low: {cos:.6f}"

    # Verify fourier_shift_and_grad against finite differences
    s51 = _make_moffat(51, fwhm=3.8, beta=3.0)
    off = jnp.array([[0.23, -0.17]])
    S, ddx, ddy = fourier_shift_and_grad(jnp.asarray(s51)[None], off)
    Sx = (fourier_shift_2d(jnp.asarray(s51)[None], 16, off + jnp.array([[eps, 0.0]]))
          - fourier_shift_2d(jnp.asarray(s51)[None], 16, off - jnp.array([[eps, 0.0]]))) / (2 * eps)
    Sy = (fourier_shift_2d(jnp.asarray(s51)[None], 16, off + jnp.array([[0.0, eps]]))
          - fourier_shift_2d(jnp.asarray(s51)[None], 16, off - jnp.array([[0.0, eps]]))) / (2 * eps)
    assert float(jnp.max(jnp.abs(ddx - Sx))) < 1e-7
    assert float(jnp.max(jnp.abs(ddy - Sy))) < 1e-7


def test_rung2_warped_renderer_exact_shear_and_dilation():
    import galsim
    from shapepipe.modules.jax_psf_package.rung2_standalone import render_warped_lanczos_batch

    # Round Moffat on 0.5-px 101x101 grid (FWHM = 4 native px = 8 model px)
    P_mod = _make_moffat(101, fwhm=8.0, beta=3.0, g1=0.0, g2=0.0)
    # Normalize so native sum == 1
    P_mod = P_mod / float(np.sum(render_lanczos_batch(jnp.asarray(P_mod)[None], jnp.zeros((1, 2)), 0.5, 51, 5)))
    g1_t = jnp.array([0.0, 0.06, -0.04])
    g2_t = jnp.array([0.0, -0.03, 0.05])
    dlnT_t = jnp.array([0.0, 0.15, -0.12])
    offs = jnp.array([[0.0, 0.0], [0.27, -0.31], [-0.19, 0.42]])

    stamps = np.asarray(render_warped_lanczos_batch(jnp.asarray(P_mod), g1_t, g2_t, dlnT_t, offs, 0.5, 51, 5))
    m0 = galsim.hsm.FindAdaptiveMom(galsim.Image(stamps[0]))
    T0 = 2.0 * m0.moments_sigma**2
    for i in range(1, 3):
        mi = galsim.hsm.FindAdaptiveMom(galsim.Image(stamps[i]))
        Ti = 2.0 * mi.moments_sigma**2
        assert abs(mi.observed_shape.g1 - float(g1_t[i])) < 1.5e-3
        assert abs(mi.observed_shape.g2 - float(g2_t[i])) < 1.5e-3
        assert abs(np.log(Ti / T0) - float(dlnT_t[i])) < 3e-3
        assert abs(stamps[i].sum() - 1.0) < 3e-3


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

    # Brute-force leave-one-out check
    for i in range(N):
        keep = np.arange(N) != i
        C_sub = K[np.ix_(keep, keep)] + np.diag(noise[keep])
        k_vec = K[i, keep]
        w = np.linalg.solve(C_sub, k_vec)
        mu_i = w @ y[keep]
        var_i = K[i, i] - k_vec @ w + noise[i]
        assert np.allclose(loo_res[i], y[i] - mu_i, atol=1e-11)
        assert np.isclose(loo_var[i], var_i, atol=1e-11)


def test_coupled_fisher_gp_exact_loo():
    rng = np.random.default_rng(13)
    N, M = 14, 3
    X = rng.normal(size=(N, 2))
    r = np.hypot(X[:, 0:1] - X[None, :, 0], X[:, 1:2] - X[None, :, 1])
    K_modes = np.stack([
        0.01**2 * np.exp(-r / 2.0),
        0.01**2 * np.exp(-r / 2.0),
        0.02**2 * np.exp(-r / 3.0),
    ], axis=0)
    # Random SPD Fisher matrices with off-diagonal coupling
    A = rng.normal(size=(N, M, M))
    F = np.einsum("nik,njk->nij", A, A) * 1e4 + 5e3 * np.eye(M)[None]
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

    # Brute-force leave-one-star-out check on star 0 and star 5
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


def test_jacobi_cholesky_extreme_conditioning_and_huber_and_datasec():
    from shapepipe.modules.jax_psf_package.data import _vignet_valid_mask
    from shapepipe.modules.jax_psf_package.rung1_fisher import _huber_slope

    # Extreme conditioning (1e10 dynamic range between bright star and downweighted outlier)
    rng = np.random.default_rng(99)
    N = 20
    X = rng.normal(size=(N, 2))
    r = np.hypot(X[:, 0:1] - X[None, :, 0], X[:, 1:2] - X[None, :, 1])
    K = 0.01**2 * np.exp(-r / 2.0)
    noise = np.full(N, 1e-6)
    noise[0] = 1e4  # heavily downweighted outlier!
    y = rng.normal(0, 0.01, size=(N, 2))
    y[0] = 5.0
    out = gp_predict_and_loo(
        jnp.asarray(K), jnp.asarray(K), jnp.asarray(np.diag(K)),
        jnp.asarray(y), jnp.asarray(noise),
    )
    assert np.all(np.isfinite(np.asarray(out["pred_mean"])))
    assert np.all(np.isfinite(np.asarray(out["loo_resid"])))
    # Outlier with noise=1e4 must have virtually zero leverage on other stars
    assert np.max(np.abs(np.asarray(out["pred_mean"])[1:])) < 0.05

    # Huber slope immune to extreme outlier
    xm = np.linspace(-2.0, 2.0, 200)
    ym = -0.0014 * xm + rng.normal(0, 0.001, size=200)
    ym[0] = 50.0
    ym[1] = -30.0
    slope = _huber_slope(xm, ym, np.ones_like(xm))
    assert abs(slope - (-0.0014)) < 5e-4

    # DATASEC mask flags MegaCam left overscan (x_0idx <= 31) cleanly
    vig = np.zeros((2, 51, 51), dtype=np.float32)
    bary = np.array([[40.0, 500.0], [500.0, 500.0]])  # star 0 touches left overscan
    msk = _vignet_valid_mask(vig, bary, (32, 2080, 0, 4612))
    # Star 0 center at x_0idx=39 -> columns 0..17 correspond to x_0idx = 14..31 -> masked!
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
    # Base PSFEx model: round Moffat on 0.7-px grid
    base_mod = _make_moffat(n_mod, fwhm=4.0 / samp, beta=3.0, g1=0.0, g2=0.0)
    base_mod = base_mod / float(
        np.sum(render_lanczos_batch(jnp.asarray(base_mod)[None], jnp.zeros((1, 2)), samp, n_nat, 3))
    )
    # True sky-frame shear perturbation (+0.025, -0.015) and size (+0.05) across both CCDs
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
        for ccd in (4, 22):  # ccd=4 is top (180°-rotated), ccd=22 is bottom!
            n_tr, n_te = 30, 8
            x_all = rng.uniform(120.0, 1920.0, size=n_tr + n_te)
            y_all = rng.uniform(120.0, 4480.0, size=n_tr + n_te)
            off_ccd = x_all - 1.0 - np.floor(x_all - 1.0 + 0.49999)
            off_y = y_all - 1.0 - np.floor(y_all - 1.0 + 0.49999)
            offs_ccd = np.column_stack([off_ccd, off_y])
            # Render true PSF in CCD-local frame (180°-rotated for top CCD!)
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

        # Read back every .psf through psfex_interp.star_field_stamps and verify recovered (g1, g2)!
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
                # At CCD center, monomials = [1, 0, 0, 0, 0, 0]
                psf_mod = B_reg[0:1] + star_field_stamps(hdul, pos_test, held_out=True)
                psf_nat = native_psf_stamps(psf_mod, samp, np.zeros((1, 2)))[0]
                m = galsim.hsm.FindAdaptiveMom(galsim.Image(psf_nat))
                # Spin-2 (g1, g2) is invariant under 180° CCD rotation!
                assert abs(m.observed_shape.g1 - g1_true) < 4e-3, f"mode={mode} ccd={ccd} g1={m.observed_shape.g1}"
                assert abs(m.observed_shape.g2 - g2_true) < 4e-3, f"mode={mode} ccd={ccd} g2={m.observed_shape.g2}"


def test_jax_pixel_star_split_disjoint_and_never_reads_reserve(tmp_path):
    """Verify star_split_half ('A', 'B', 'full') across jax_pixel and jax_pixel_full:
    - In 'A'/'B' modes, reserve star catalogues are NEVER opened or read.
    - Half A and half B produce unbiased, distinct fits from disjoint star sets.
    - For jax_pixel, slot 0 == slot 1 in star-split mode; for jax_pixel_full,
      slot 0 carries faint-galaxy BF extrapolation while slot 1 stays at star mag=20.
    - Headers carry PSFSPLIT, SFTRNONY, PSFREG_P, JPSF_CNG, JPSF_SG1, JPSF_ST.
    """
    from unittest import mock
    import galsim
    from astropy.io import fits
    from shapepipe.modules.jax_psf_package import pipeline as jax_pipe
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

    # Pre-generate one shared star pool per CCD (4=top, 22=bottom) split 50/50 by KD-tree
    pool = {}
    for ccd in (4, 22):
        n_tot = 44  # 22 per half (sparse-patch density!)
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

    orig_reader = jax_pipe._read_star_fits_fast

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

            def _guarded_reader(path, _forbidden=forbidden_paths):
                if path in _forbidden:
                    raise AssertionError(f"Reserve file {path} must NEVER be read in star-split mode!")
                return orig_reader(path)

            with mock.patch.object(jax_pipe, "_read_star_fits_fast", side_effect=_guarded_reader):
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

        # Disjoint halves must produce distinct realizations (non-identical grids)
        for ccd in (4, 22):
            assert not np.allclose(grids_by_half["A"][ccd][1], grids_by_half["B"][ccd][1])

    with pytest.raises(ValueError, match="Unsupported star_split_half"):
        jax_pipe.jax_pixel_star_fields({}, star_split_half="C")


def test_lanczos_boundary_no_blowup():
    """Out-of-bounds Lanczos taps must not divide by a near-zero/negative side-lobe sum."""
    # Nonzero border pixels + large sub-pixel shift on 0.5-px grid with a=5
    mod = jnp.ones((1, 101, 101), dtype=jnp.float64) * 1e-4
    offs = jnp.array([[0.49, -0.49]], dtype=jnp.float64)
    out = np.asarray(render_lanczos_batch(mod, offs, 0.5, 51, a=5))
    assert np.all(np.isfinite(out))
    assert float(np.max(np.abs(out))) < 5e-4, f"Edge blowup: max={np.max(np.abs(out))}"


def test_flux_linear_bf_asymptote():
    """Flux-linear brighter-fatter coordinate matches d/dmag=1 at mag=20 and bounds F->0 at +1.0857."""
    bf_norm = 0.4 * np.log(10.0)
    m = np.array([19.99, 20.0, 20.01, 25.0, 30.0])
    x = (1.0 - np.power(10.0, -0.4 * np.clip(m - 20.0, -2.5, 10.0))) / bf_norm
    assert abs(x[1]) < 1e-12
    assert abs((x[2] - x[0]) / 0.02 - 1.0) < 1e-3
    assert abs(x[-1] - 1.0 / bf_norm) < 1e-3
