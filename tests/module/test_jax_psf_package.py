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
