"""JAX GPU KERNELS FOR STAGE-2 GAUSSIAN PROCESS AND SCHUR-COMPLEMENT PIXEL FISHER.

Loaded on demand when running on a GPU (or when tests directly import the JAX
primitives through :mod:`shapepipe.modules.jax_psf_package.gp_kernel`), so CPU
production runs never import JAX or initialize XLA.
"""

from functools import partial
import math
import os

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

import jax
import jax.numpy as jnp
import numpy as np

from shapepipe.modules.jax_psf_package.render import stamp_lie_derivatives

jax.config.update("jax_enable_x64", True)


def pad_geometry(geom: dict, n_pad: int) -> dict:
    """Pad geometry arrays to bucket length ``n_pad`` with explicit ``valid`` indicator."""
    n = len(geom["ccd"])
    out = {}
    for k, arr in geom.items():
        buf = np.zeros((n_pad,) + arr.shape[1:], dtype=arr.dtype)
        buf[:n] = arr
        out[k] = jnp.asarray(buf)
    val = np.zeros(n_pad, dtype=np.float64)
    val[:n] = 1.0
    out["valid"] = jnp.asarray(val)
    return out


def _aniso_distance(
    xy_a: jnp.ndarray,
    xy_b: jnp.ndarray,
    log_theta: jnp.ndarray,
    a1: jnp.ndarray,
    a2: jnp.ndarray,
) -> jnp.ndarray:
    """Smooth wind-anisotropic dimensionless separation ``r_aniso(x_a - x_b)``."""
    dx = xy_a[:, 0:1] - xy_b[None, :, 0]
    dy = xy_a[:, 1:2] - xy_b[None, :, 1]
    rho = jnp.sqrt(a1 * a1 + a2 * a2 + 1e-16)
    ch = jnp.cosh(rho)
    sh_over_rho = jnp.where(rho > 1e-6, jnp.sinh(rho) / rho, 1.0 + rho * rho / 6.0)
    m00 = ch + sh_over_rho * a1
    m11 = ch - sh_over_rho * a1
    m01 = sh_over_rho * a2
    q = m00 * dx * dx + 2.0 * m01 * dx * dy + m11 * dy * dy
    return jnp.sqrt(jnp.maximum(q, 0.0) + 1e-14) * jnp.exp(-log_theta)


def _atm_kernel(s: jnp.ndarray, amp: jnp.ndarray, kernel: str) -> jnp.ndarray:
    a2 = amp * amp
    k = kernel.replace("aniso_", "")
    if k == "exp":
        return a2 * jnp.exp(-s)
    if k == "vonkarman":
        u = jnp.maximum(s, 0.0)
        return a2 * jnp.power(1.0 + (u / 2.2) ** 2, -1.0 / 3.0) * jnp.exp(-0.5 * u)
    raise ValueError(f"Unknown kernel {kernel!r}")


def _gp_cov_padded(
    poly_a, modes_a, xy_a, ccd_a, valid_a,
    poly_b, modes_b, xy_b, ccd_b, valid_b,
    params, kernel: str = "exp",
) -> jnp.ndarray:
    """Prior covariance ``K(a, b)`` with dummy padded slots strictly zeroed out."""
    c, l, q, amp = jnp.exp(params[0]), jnp.exp(params[1]), jnp.exp(params[2]), jnp.exp(params[3])
    rms2 = jnp.array([c * c, l * l, l * l, q * q, q * q, q * q])
    same = (ccd_a[:, None] == ccd_b[None, :]).astype(jnp.float64)
    K = same * ((modes_a * rms2[None, :]) @ modes_b.T) + poly_a @ poly_b.T
    s = _aniso_distance(xy_a, xy_b, params[4], params[5], params[6])
    return (K + _atm_kernel(s, amp, kernel)) * (valid_a[:, None] * valid_b[None, :])


def _jacobi_cholesky(C: jnp.ndarray, jitter: float = 1e-11):
    """Symmetric Jacobi-scaled Cholesky: ``C = D (L_sc L_sc^T) D`` with unit diagonal."""
    n = C.shape[0]
    C_sym = 0.5 * (C + C.T)
    d = jnp.sqrt(jnp.maximum(jnp.diag(C_sym), 1e-18))
    C_sc = (C_sym / d[:, None]) / d[None, :]
    C_sc = 0.5 * (C_sc + C_sc.T) + jitter * jnp.eye(n, dtype=jnp.float64)
    L_sc = jnp.linalg.cholesky(C_sc)
    return L_sc, d


@partial(jax.jit, static_argnums=(7,))
def _eb_nll_grad_fixed_k(
    vec: jnp.ndarray,
    p0: jnp.ndarray,
    prior_w: jnp.ndarray,
    K_fixed: jnp.ndarray,
    xy: jnp.ndarray,
    valid: jnp.ndarray,
    y_and_fvar: tuple,
    kernel: str,
):
    """Fast EB NLL + grad when per-CCD jumps are fixed (only atm + noise vary)."""
    y_tr, fvar_tr = y_and_fvar
    vv = valid[:, None] * valid[None, :]

    def _loss(v):
        amp = jnp.exp(jnp.clip(v[3], -12.0, 0.0))
        log_theta = jnp.clip(v[4], jnp.log(1.0), jnp.log(120.0))
        a1 = jnp.clip(v[5], -1.2, 1.2)
        a2 = jnp.clip(v[6], -1.2, 1.2)
        c_n = jnp.exp(jnp.clip(v[7], jnp.log(0.25), jnp.log(6.0)))
        fl = jnp.exp(jnp.clip(v[8], jnp.log(1e-4), jnp.log(0.15)))
        diag_add = jnp.where(valid > 0.5, jnp.maximum(c_n * fvar_tr + fl * fl, 1e-12), 1.0)
        s = _aniso_distance(xy, xy, log_theta, a1, a2)
        C = K_fixed + _atm_kernel(s, amp, kernel) * vv + jnp.diag(diag_add)
        L_sc, d = _jacobi_cholesky(C)
        y_m = y_tr * valid[:, None]
        alpha = jax.scipy.linalg.cho_solve((L_sc, True), y_m / d[:, None]) / d[:, None]
        quad = 0.5 * jnp.sum(y_m * alpha)
        logdet = y_tr.shape[1] * (jnp.sum(jnp.log(jnp.diag(L_sc))) + jnp.sum(jnp.log(d)))
        return quad + logdet + 0.5 * jnp.sum(prior_w * (v - p0) ** 2)

    return jax.value_and_grad(_loss)(vec)


@jax.jit
def _build_k_fixed_padded(poly, modes, ccd, valid, init_params):
    c, l, q = jnp.exp(init_params[0]), jnp.exp(init_params[1]), jnp.exp(init_params[2])
    rms2 = jnp.array([c * c, l * l, l * l, q * q, q * q, q * q])
    same = (ccd[:, None] == ccd[None, :]).astype(jnp.float64)
    K = same * ((modes * rms2[None, :]) @ modes.T)
    if poly.ndim == 3:
        K = K + jnp.mean(jnp.einsum("cni,cmi->cnm", poly, poly), axis=0)
    else:
        K = K + poly @ poly.T
    return K * (valid[:, None] * valid[None, :])


@partial(jax.jit, static_argnums=(12, 20, 21))
def solve_coupled_fisher_gp_padded(
    geom_tr_poly, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
    geom_te_poly, geom_te_modes, geom_te_xy, geom_te_ccd, geom_te_valid,
    p_shape, p_size,
    kernel: str,
    F_tr, h_tr, offset_tr, floor_3, rob_w, c_noise_3,
    cov_idx_pad,
    compute_cov: bool = True,
    compute_loo: bool = True,
):
    """Exact 3x3 coupled Fisher GP solve using three N x N Jacobi-Cholesky factors plus 8-step PCG."""
    N_tr = geom_tr_modes.shape[0]
    N_te = geom_te_modes.shape[0]
    eye_3 = jnp.eye(3, dtype=jnp.float64)
    per_comp_poly = geom_tr_poly.ndim == 3

    p_tr_0 = geom_tr_poly[0] if per_comp_poly else geom_tr_poly
    p_tr_1 = geom_tr_poly[1] if per_comp_poly else geom_tr_poly
    p_tr_2 = geom_tr_poly[2] if per_comp_poly else geom_tr_poly

    K_g0_tr = _gp_cov_padded(
        p_tr_0, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
        p_tr_0, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
        p_shape, kernel=kernel,
    )
    if per_comp_poly:
        K_g1_tr = _gp_cov_padded(
            p_tr_1, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
            p_tr_1, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
            p_shape, kernel=kernel,
        )
    else:
        K_g1_tr = K_g0_tr
    K_t_tr = _gp_cov_padded(
        p_tr_2, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
        p_tr_2, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
        p_size, kernel=kernel,
    )

    c_sqrt = jnp.sqrt(jnp.maximum(c_noise_3, 1e-6))
    F_sym = 0.5 * (F_tr + jnp.swapaxes(F_tr, -1, -2))
    w_f, V_f = jnp.linalg.eigh(F_sym)
    F_inv_raw = jnp.einsum("nij,nj,nkj->nik", V_f, 1.0 / jnp.maximum(w_f, 1e-4), V_f)
    theta_hat = (jnp.einsum("nij,nj->ni", F_inv_raw, h_tr) + offset_tr) * geom_tr_valid[:, None]

    F_inv = F_inv_raw * (c_sqrt[None, :, None] * c_sqrt[None, None, :])
    R_real = (F_inv + jnp.diag(floor_3)[None, :, :]) / jnp.maximum(rob_w, 1e-4)[:, None, None]
    R_blocks = jnp.where(geom_tr_valid[:, None, None] > 0.5, R_real, eye_3[None, :, :])

    L0, d0 = _jacobi_cholesky(K_g0_tr + jnp.diag(R_blocks[:, 0, 0]))
    L1, d1 = _jacobi_cholesky(K_g1_tr + jnp.diag(R_blocks[:, 1, 1]))
    L2, d2 = _jacobi_cholesky(K_t_tr + jnp.diag(R_blocks[:, 2, 2]))

    def _apply_C0_inv(v):
        return jnp.stack([
            jax.scipy.linalg.cho_solve((L0, True), v[:, 0] / d0) / d0,
            jax.scipy.linalg.cho_solve((L1, True), v[:, 1] / d1) / d1,
            jax.scipy.linalg.cho_solve((L2, True), v[:, 2] / d2) / d2,
        ], axis=1)

    def _apply_C(v):
        return jnp.stack([
            K_g0_tr @ v[:, 0], K_g1_tr @ v[:, 1], K_t_tr @ v[:, 2],
        ], axis=1) + jnp.einsum("nij,nj->ni", R_blocks, v)

    x0 = _apply_C0_inv(theta_hat)
    r0 = theta_hat - _apply_C(x0)
    z0 = _apply_C0_inv(r0)
    rz0 = jnp.sum(r0 * z0)

    def _pcg(carry, _):
        x, r, z, p, rz = carry
        Ap = _apply_C(p)
        pAp = jnp.sum(p * Ap)
        a = jnp.where(pAp > 1e-30, rz / jnp.maximum(pAp, 1e-30), 0.0)
        xn = x + a * p
        rn = r - a * Ap
        zn = _apply_C0_inv(rn)
        rzn = jnp.sum(rn * zn)
        b = jnp.where(rz > 1e-30, rzn / jnp.maximum(rz, 1e-30), 0.0)
        return (xn, rn, zn, zn + b * p, rzn), None

    (alpha, _, _, _, _), _ = jax.lax.scan(_pcg, (x0, r0, z0, z0, rz0), None, length=8)

    if compute_cov:
        p_te_0 = geom_te_poly[0] if per_comp_poly else geom_te_poly
        p_te_1 = geom_te_poly[1] if per_comp_poly else geom_te_poly
        p_te_2 = geom_te_poly[2] if per_comp_poly else geom_te_poly

        K_g0_te = _gp_cov_padded(
            p_te_0, geom_te_modes, geom_te_xy, geom_te_ccd, geom_te_valid,
            p_tr_0, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
            p_shape, kernel=kernel,
        )
        if per_comp_poly:
            K_g1_te = _gp_cov_padded(
                p_te_1, geom_te_modes, geom_te_xy, geom_te_ccd, geom_te_valid,
                p_tr_1, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
                p_shape, kernel=kernel,
            )
        else:
            K_g1_te = K_g0_te
        K_t_te = _gp_cov_padded(
            p_te_2, geom_te_modes, geom_te_xy, geom_te_ccd, geom_te_valid,
            p_tr_2, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
            p_size, kernel=kernel,
        )
        pred_mean = jnp.stack([K_g0_te @ alpha[:, 0], K_g1_te @ alpha[:, 1], K_t_te @ alpha[:, 2]], axis=1)

        def _diag_k(poly, modes, p):
            c, l, q, amp = jnp.exp(p[:4])
            rms2 = jnp.array([c * c, l * l, l * l, q * q, q * q, q * q])
            return jnp.sum((modes * modes) * rms2[None, :], axis=1) + amp * amp + jnp.sum(poly * poly, axis=1)

        Kg0_sub = K_g0_te[cov_idx_pad]
        Kg1_sub = K_g1_te[cov_idx_pad]
        Kt_sub = K_t_te[cov_idx_pad]
        V0 = jax.scipy.linalg.solve_triangular(L0, (Kg0_sub / d0[None, :]).T, lower=True)
        V1 = jax.scipy.linalg.solve_triangular(L1, (Kg1_sub / d1[None, :]).T, lower=True)
        V2 = jax.scipy.linalg.solve_triangular(L2, (Kt_sub / d2[None, :]).T, lower=True)
        dg0_sub = _diag_k(p_te_0, geom_te_modes, p_shape)[cov_idx_pad]
        dg1_sub = _diag_k(p_te_1, geom_te_modes, p_shape)[cov_idx_pad]
        dt_sub = _diag_k(p_te_2, geom_te_modes, p_size)[cov_idx_pad]
        pv = jnp.stack([
            jnp.maximum(dg0_sub - jnp.sum(V0 * V0, axis=0), 0.0),
            jnp.maximum(dg1_sub - jnp.sum(V1 * V1, axis=0), 0.0),
            jnp.maximum(dt_sub - jnp.sum(V2 * V2, axis=0), 0.0),
        ], axis=1)
        pred_cov = jnp.einsum("tm,mn->tmn", pv, eye_3)
    else:
        pred_mean = jnp.zeros((N_te, 3), dtype=jnp.float64)
        pred_cov = jnp.zeros((cov_idx_pad.shape[0], 3, 3), dtype=jnp.float64)

    if compute_loo:
        I_n = jnp.eye(N_tr, dtype=jnp.float64)
        q0 = jnp.sum((jax.scipy.linalg.solve_triangular(L0, I_n, lower=True) / d0[None, :]) ** 2, axis=0)
        q1 = jnp.sum((jax.scipy.linalg.solve_triangular(L1, I_n, lower=True) / d1[None, :]) ** 2, axis=0)
        q2 = jnp.sum((jax.scipy.linalg.solve_triangular(L2, I_n, lower=True) / d2[None, :]) ** 2, axis=0)
        q_vec = jnp.stack([q0, q1, q2], axis=1)
        loo_var_diag = jnp.maximum(
            1.0 / jnp.maximum(q_vec, 1e-12) - jnp.diagonal(R_blocks, axis1=1, axis2=2), 0.0
        )
        loo_psf_cov = jnp.einsum("nm,mj->nmj", loo_var_diag, eye_3)
        Q_inv = R_blocks + loo_psf_cov
        loo_resid = jnp.einsum("nij,nj->ni", Q_inv, alpha)
    else:
        loo_resid = jnp.zeros((N_tr, 3), dtype=jnp.float64)
        loo_psf_cov = jnp.zeros((N_tr, 3, 3), dtype=jnp.float64)

    return pred_mean, pred_cov, loo_resid, loo_psf_cov, R_blocks


@partial(jax.jit, static_argnums=(5,))
def flux_and_smooth_var_jax(
    vignets: jnp.ndarray,
    masks: jnp.ndarray,
    s0: jnp.ndarray,
    sky_var: jnp.ndarray,
    inv_gain: jnp.ndarray,
    r_ap_flux: float = 16.0,
):
    """Exact 2-step optimal flux, smooth/model-predicted Poisson pixel variance, and core chi2."""
    n_nat = vignets.shape[-1]
    yy, xx = jnp.mgrid[:n_nat, :n_nat]
    ap = (jnp.hypot(xx - n_nat // 2, yy - n_nat // 2) <= r_ap_flux).astype(jnp.float64)
    m_ap = masks.astype(jnp.float64) * ap[None, :, :]

    f0 = jnp.maximum(
        jnp.sum(m_ap * vignets * s0, axis=(1, 2))
        / jnp.maximum(jnp.sum(m_ap * s0 * s0, axis=(1, 2)), 1e-12),
        1.0,
    )
    var0 = sky_var[:, None, None] + jnp.maximum(f0[:, None, None] * s0, 0.0) * inv_gain[:, None, None]
    w = m_ap / var0
    f_hat = jnp.maximum(
        jnp.sum(w * vignets * s0, axis=(1, 2))
        / jnp.maximum(jnp.sum(w * s0 * s0, axis=(1, 2)), 1e-12),
        1.0,
    )
    var = sky_var[:, None, None] + jnp.maximum(f_hat[:, None, None] * s0, 0.0) * inv_gain[:, None, None]

    core = (jnp.hypot(xx - n_nat // 2, yy - n_nat // 2) < 6.0).astype(jnp.float64)[None, :, :] * masks.astype(jnp.float64)
    r2 = ((vignets - f_hat[:, None, None] * s0) ** 2) / var
    chi2_core = jnp.sum(r2 * core, axis=(1, 2)) / jnp.maximum(jnp.sum(core, axis=(1, 2)), 1.0)
    return f_hat, var, chi2_core


@partial(jax.jit, static_argnums=(7,))
def _schur_fisher_core3_jit(
    vignets: jnp.ndarray,
    masks: jnp.ndarray,
    s0: jnp.ndarray,
    f_hat: jnp.ndarray,
    var: jnp.ndarray,
    offsets: jnp.ndarray,
    aperture_radius: float,
    r_box: int,
):
    dS_ddx, dS_ddy, dg1, dg2, dlnT = stamp_lie_derivatives(s0, offsets, pad=16)
    N, H, W = vignets.shape
    rb = min(r_box, H // 2)
    c0, c1 = max(H // 2 - rb, 0), min(H // 2 + rb + 1, H)
    sl = slice(c0, c1)
    n_pix = (c1 - c0) ** 2
    yy = jnp.arange(c0, c1, dtype=jnp.float64) - (H // 2)
    xx = jnp.arange(c0, c1, dtype=jnp.float64) - (W // 2)
    ap = (jnp.hypot(xx[None, :], yy[:, None]) <= aperture_radius).astype(jnp.float64)

    s0_c = s0[:, sl, sl]
    vig_c = vignets[:, sl, sl]
    msk_c = masks[:, sl, sl]
    var_c = var[:, sl, sl]
    w_pix = (msk_c.astype(jnp.float64) * ap[None, :, :]) * (f_hat[:, None, None] ** 2) / var_c
    r = (vig_c - f_hat[:, None, None] * s0_c) / jnp.maximum(f_hat[:, None, None], 1.0)

    U = jnp.stack([s0_c, dS_ddx[:, sl, sl], dS_ddy[:, sl, sl]], axis=-1).reshape(N, n_pix, 3)
    J = jnp.stack([dg1[:, sl, sl], dg2[:, sl, sl], dlnT[:, sl, sl]], axis=-1).reshape(N, n_pix, 3)
    wf = w_pix.reshape(N, n_pix)
    rf = r.reshape(N, n_pix)
    Jw = J * wf[:, :, None]
    Uw = U * wf[:, :, None]

    F_JJ = jnp.einsum("npi,npj->nij", J, Jw)
    F_JU = jnp.einsum("npi,npk->nik", J, Uw)
    F_UU = jnp.einsum("npk,npl->nkl", U, Uw) + 1e-12 * jnp.eye(3)[None, :, :]
    h_J = jnp.einsum("npi,np->ni", Jw, rf)
    h_U = jnp.einsum("npk,np->nk", Uw, rf)

    X = jnp.linalg.solve(F_UU, jnp.swapaxes(F_JU, -1, -2))
    u = jnp.linalg.solve(F_UU, h_U[..., None])[..., 0]
    Fs = F_JJ - jnp.einsum("nik,nkj->nij", F_JU, X)
    F_schur = 0.5 * (Fs + jnp.swapaxes(Fs, -1, -2))
    h_schur = h_J - jnp.einsum("nik,nk->ni", F_JU, u)
    return F_schur, h_schur


def schur_fisher_core3_padded(
    vignets: jnp.ndarray,
    masks: jnp.ndarray,
    s0: jnp.ndarray,
    f_hat: jnp.ndarray,
    var: jnp.ndarray,
    offsets: jnp.ndarray,
    aperture_radius: float,
    r_box: int | None = None,
):
    """Exact bucket-padded 3x3 Schur-complement Fisher ``(F3, h3)`` for ``(g1, g2, ln T)``."""
    rb_min = 12 if r_box is None else int(r_box)
    rb = max(int(math.ceil(float(aperture_radius))), rb_min)
    return _schur_fisher_core3_jit(vignets, masks, s0, f_hat, var, offsets, float(aperture_radius), rb)
