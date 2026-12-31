"""Unit & physics verification tests for the unified jax_psf_package."""

import numpy as np

import jax
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)

from shapepipe.modules.jax_psf_package.data import _vignet_valid_mask
from shapepipe.modules.jax_psf_package.gp_kernel import (
    BF_X_FAINT,
    STAR_FIELD_SHAPE_PARAMS,
    STAR_FIELD_SIZE_PARAMS,
    _gp_cov_padded,
    build_geometry_arrays,
    flux_linear_bf_coord,
    huber_slope,
    pad_geometry,
    solve_coupled_fisher_gp_padded,
)
from shapepipe.modules.jax_psf_package.render import (
    model_basis_derivatives,
    render_lanczos_batch,
)
from shapepipe.modules.psfex_interp_package.psfex_interp import native_psf_stamps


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


def test_lie_derivatives_vs_analytic():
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


def _covariance(geom, params, kernel):
    """Prior covariance of the points of ``geom`` with one another."""
    side = [jnp.asarray(geom[k]) for k in ("poly", "modes", "xy", "ccd")]
    side.append(jnp.ones(len(geom["ccd"])))
    return np.asarray(_gp_cov_padded(
        *side, *side, jnp.asarray(params), kernel=kernel))


def _dense_fisher_gp(K, F, h, floor_var, rob_w):
    """The coupled Fisher GP solved as one ``3N x 3N`` system, at its own points.

    ``K`` ``(3, N, N)``. Returns the mean, the diagonal of its covariance, and the
    leave-one-out residuals and covariances of the model, by leaving out each star.
    """
    n = K.shape[1]
    F_inv = np.linalg.inv(F)
    theta = np.einsum("nij,nj->ni", F_inv, h)
    R = (F_inv + np.diag(floor_var)) / rob_w[:, None, None]
    prior = np.zeros((n, 3, n, 3))
    for m in range(3):
        prior[:, m, :, m] = K[m]
    data = prior.copy()
    data[range(n), :, range(n), :] += R
    prior, data = prior.reshape(3 * n, 3 * n), data.reshape(3 * n, 3 * n)
    cross = np.linalg.solve(data, prior)
    mean = (cross.T @ theta.ravel()).reshape(n, 3)
    var = np.diag(prior - prior @ cross).reshape(n, 3)
    loo_resid, loo_cov = np.empty((n, 3)), np.empty((n, 3, 3))
    for i in range(n):
        own = np.arange(3 * i, 3 * i + 3)
        rest = np.delete(np.arange(3 * n), own)
        weights = np.linalg.solve(data[np.ix_(rest, rest)], prior[np.ix_(rest, own)])
        loo_resid[i] = theta[i] - weights.T @ theta.ravel()[rest]
        loo_cov[i] = prior[np.ix_(own, own)] - prior[np.ix_(own, rest)] @ weights
    return mean, var, loo_resid, loo_cov


def test_coupled_fisher_gp_matches_the_dense_solution():
    """The fast 3x(N x N) Block-Jacobi PCG solver, on padded arrays, against the dense
    3N x 3N system and its brute-force leave-one-out."""
    rng = np.random.default_rng(13)
    N, M = 16, 3
    # Realistic star Fisher matrices: diagonally dominant with ~5% off-diagonal correlation
    diag_f = rng.uniform(2e4, 8e4, size=(N, M))
    F = np.zeros((N, M, M))
    for m in range(M):
        F[:, m, m] = diag_f[:, m]
    for i, j, rho in ((0, 1, 0.04), (0, 2, 0.06), (1, 2, 0.06)):
        F[:, i, j] = F[:, j, i] = (
            rho * np.sqrt(diag_f[:, i] * diag_f[:, j]) * rng.uniform(-1, 1, size=N))
    h = np.einsum("nij,nj->ni", F, rng.normal(0, 0.01, size=(N, M)))
    floor_var = np.array([1e-6, 1e-6, 4e-6])
    rob_w = rng.uniform(0.5, 1.0, size=N)

    fx = rng.uniform(-8000.0, 8000.0, size=N)
    fy = rng.uniform(-8000.0, 8000.0, size=N)
    u_fp = rng.uniform(-1.0, 1.0, size=N)
    v_fp = rng.uniform(-1.0, 1.0, size=N)
    ccd = rng.integers(0, 4, size=N, dtype=np.int32)
    geom_raw = build_geometry_arrays(fx, fy, u_fp, v_fp, ccd, fx * (0.187 / 60.0), fy * (0.187 / 60.0))
    p_sh = jnp.array([np.log(0.002), np.log(0.001), np.log(0.0005), np.log(0.008), np.log(2.5), 0.0, 0.0])
    p_sz = jnp.array([np.log(0.005), np.log(0.002), np.log(0.001), np.log(0.015), np.log(3.0), 0.0, 0.0])
    Kg, Kt = (_covariance(geom_raw, p, "exp") for p in (p_sh, p_sz))
    mean, var, loo_resid, _ = _dense_fisher_gp(np.stack([Kg, Kg, Kt]), F, h, floor_var, rob_w)

    N_pad = 24
    g_tr_p = pad_geometry(geom_raw, N_pad)
    g_te_p = pad_geometry(geom_raw, N_pad)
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
        p_sh, p_sz, "exp",
        jnp.asarray(F_p), jnp.asarray(h_p), jnp.asarray(off_p),
        jnp.asarray(floor_var), jnp.asarray(rw_p), jnp.ones(3),
        jnp.asarray(cov_idx_p),
        compute_cov=True, compute_loo=True,
    )
    np.testing.assert_allclose(np.asarray(pred_m_f)[:N], mean, atol=1e-9)
    np.testing.assert_allclose(np.diagonal(np.asarray(pred_c_f), axis1=1, axis2=2), var, rtol=2e-2)
    assert float(np.sqrt(np.mean((np.asarray(loo_r_f)[:N] - loo_resid) ** 2))) < 2e-4


def test_huber_slope_and_the_datasec_mask():
    rng = np.random.default_rng(99)
    xm = np.linspace(-2.0, 2.0, 200)
    ym = -0.0014 * xm + rng.normal(0, 0.001, size=200)
    ym[0] = 50.0
    ym[1] = -30.0
    slope = huber_slope(xm, ym, np.ones_like(xm))
    assert abs(slope - (-0.0014)) < 5e-4

    vig = np.zeros((2, 51, 51), dtype=np.float32)
    bary = np.array([[40.0, 500.0], [500.0, 500.0]])
    msk = _vignet_valid_mask(vig, bary, (32, 2080, 0, 4612))
    assert not np.any(msk[0, :, :18])
    assert np.all(msk[0, :, 18:])
    assert np.all(msk[1])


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
        jnp.asarray(p_sh), jnp.asarray(p_sz), "exp",
        jnp.asarray(F_tr), jnp.asarray(h_tr), jnp.zeros((n_tr, 3)),
        jnp.asarray(floor_3), jnp.asarray(rob_w), jnp.asarray(c_noise),
        jnp.asarray(cov_idx), compute_cov=True, compute_loo=True,
    )
    K_sh, K_sz = (_covariance(g_tr, p, "exp") for p in (p_sh, p_sz))
    _, _, loo_resid, loo_cov = _dense_fisher_gp(np.stack([K_sh, K_sh, K_sz]), F_tr, h_tr, floor_3, rob_w)
    # Exact to all orders on the correlated masked/edge star!
    np.testing.assert_allclose(np.asarray(loo_r)[0], loo_resid[0], rtol=1e-3, atol=1e-5)
    np.testing.assert_allclose(np.asarray(loo_c)[0], loo_cov[0], rtol=1e-3, atol=1e-6)

    # Case 2: Every star strongly correlated (r=0.70) stays strictly finite and PSD
    F_all = np.broadcast_to(np.linalg.inv(R_corr)[None], (n_tr, 3, 3)).copy()
    h_all = np.einsum("nij,nj->ni", F_all, theta_obs)
    _, _, loo_r2, loo_c2, _ = solve_coupled_fisher_gp_padded(
        jnp.asarray(g_tr["poly"]), jnp.asarray(g_tr["modes"]), jnp.asarray(g_tr["xy"]),
        jnp.asarray(g_tr["ccd"]), jnp.asarray(valid),
        jnp.asarray(g_tr["poly"]), jnp.asarray(g_tr["modes"]), jnp.asarray(g_tr["xy"]),
        jnp.asarray(g_tr["ccd"]), jnp.asarray(valid),
        jnp.asarray(p_sh), jnp.asarray(p_sz), "exp",
        jnp.asarray(F_all), jnp.asarray(h_all), jnp.zeros((n_tr, 3)),
        jnp.asarray(floor_3), jnp.asarray(rob_w), jnp.asarray(c_noise),
        jnp.asarray(cov_idx), compute_cov=True, compute_loo=True,
    )
    loo_r2_np, loo_c2_np = np.asarray(loo_r2), np.asarray(loo_c2)
    assert np.all(np.isfinite(loo_r2_np)) and float(np.max(np.abs(loo_r2_np))) < 1.0
    assert np.all(np.isfinite(loo_c2_np))
    eigs = np.linalg.eigvalsh(0.5 * (loo_c2_np + np.swapaxes(loo_c2_np, -1, -2)))
    assert float(np.min(eigs)) >= -1e-12


def test_jacobi_cholesky_with_one_very_noisy_star():
    """Noise variances from 1e-6 to 1e4 on one diagonal, as an edge star brings."""
    from shapepipe.modules.jax_psf_package.gp_kernel import _jacobi_cholesky

    rng = np.random.default_rng(99)
    xy = rng.normal(size=(20, 2))
    noise = np.full(20, 1e-6)
    noise[0] = 1e4
    C = 0.01**2 * np.exp(-np.hypot(*(xy[:, None] - xy[None]).T) / 2.0) + np.diag(noise)
    L, d = map(np.asarray, _jacobi_cholesky(jnp.asarray(C)))
    np.testing.assert_allclose((L @ L.T) * np.outer(d, d), C, rtol=1e-6, atol=1e-12)


def test_assemble_exposure_caps_reserve_stars_independently_of_training(monkeypatch):
    """A CCD that saturates max_stars_per_ccd training stars still keeps its
    held-out reserve stars (capped independently), without changing the chosen
    training stars."""
    from shapepipe.modules.jax_psf_package import data as jdata

    def _fake_block(n, offset):
        rng = np.random.default_rng(offset)
        pos = np.column_stack([
            rng.uniform(100.0, 1900.0, n),
            rng.uniform(100.0, 4500.0, n),
        ])
        return dict(
            vig=rng.normal(0.0, 1.0, (n, 51, 51)).astype(np.float32),
            pos=pos,
            bary=pos.copy(),
            off=np.zeros((n, 2), dtype=np.float64),
            snr=np.full(n, 80.0, dtype=np.float64),
            mag=np.full(n, 19.5, dtype=np.float64),
            ra=np.full(n, 200.0, dtype=np.float64),
            dec=np.full(n, 30.0, dtype=np.float64),
            gain=1.585,
            datasec=(32, 2080, 0, 4612),
            obs_geom={"tan2_z": 0.1, "dcr_u1": 0.0, "dcr_u2": 1.0},
        )

    blocks = {
        "t0": _fake_block(240, 10),
        "r0": _fake_block(30, 11),
        "t1": _fake_block(240, 20),
        "r1": _fake_block(70, 21),
        "t2": _fake_block(100, 30),
        "r2": None,
        "u2": _fake_block(250, 31),
    }
    monkeypatch.setattr(
        jdata, "read_star_fits",
        lambda key, flag=jdata.CERTAIN: blocks[key] if flag == jdata.CERTAIN else blocks["u2"],
    )

    exp = jdata._assemble_exposure(
        2600000,
        {0: "t0", 1: "t1", 2: "t2"},
        {0: "r0", 1: "r1", 2: "r2"},
        max_stars_per_ccd=200,
    )
    assert exp.external_reserve_ccds == frozenset({0, 1})
    # Candidate added stars keep 2x headroom over remaining slots for two-pass vetting
    for c, n_tr, n_te, n_unsure in ((0, 200, 30, 0), (1, 200, 50, 0), (2, 100, 0, 200)):
        assert int(np.sum((exp.ccd == c) & (~exp.reserve) & exp.single)) == n_tr
        assert int(np.sum((exp.ccd == c) & (~exp.single))) == n_unsure
        assert int(np.sum((exp.ccd == c) & exp.reserve)) == n_te

    # Training star selection is bit-for-bit unchanged by the presence of reserve stars
    exp_no_res = jdata._assemble_exposure(
        2600000, {0: "t0", 1: "t1", 2: "t2"}, {}, max_stars_per_ccd=200
    )
    np.testing.assert_array_equal(
        exp.pos_ccd[~exp.reserve & exp.single], exp_no_res.pos_ccd
    )
    np.testing.assert_array_equal(
        exp.vignets[~exp.reserve & exp.single], exp_no_res.vignets
    )
