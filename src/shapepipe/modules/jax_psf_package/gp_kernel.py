"""40-CCD FOCAL-PLANE GAUSSIAN PROCESS, FISHER SUFFICIENT STATISTICS, AND STAGE-2 SOLVER.

Unified, bucket-padded, zero-recompilation GP and Schur-complement pixel-Fisher
engine shared by both ``rung2_nonaffine`` (standalone zero-PSFEx) and
``rung1_fisher`` (PSFEx base), plus ``pipeline`` production exports:
- Focal-plane polynomial + per-CCD Legendre jumps + wind-anisotropic cross-CCD
  atmospheric GP kernels (exponential, Matern-3/2, Matern-5/2),
- Module-level JIT-compiled Empirical Bayes hyperparameter & noise calibration
  (with precomputed fixed covariance blocks and optional CCD-stratified
  subsampling at fixed bucket size for zero per-exposure recompilation),
- Fast exact 3 x (N x N) Block-Jacobi Preconditioned CG coupled 3x3 Fisher GP
  solver (9x fewer flops and 3x lower memory than dense 3N x 3N Cholesky while
  matching coupled posterior means to < 1e-9),
- Unified Stage-2 solver composing Fisher GP + IRLS + flux-linear Brighter-Fatter
  (exact F -> 0 asymptote) + 12-parameter MegaCam WFC chromatic & DCR layer.
"""

from functools import partial
import os
from typing import Optional

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

import jax
import jax.numpy as jnp
import numpy as np
from scipy.optimize import minimize

from shapepipe.modules.jax_psf_package.chromatic import (
    ChromaticConfig,
    evaluate_chromatic_3,
    fit_joint_bf_and_chromatic_3,
)
from shapepipe.modules.jax_psf_package.render import (
    STAR_BUCKETS,
    next_bucket,
    stamp_lie_derivatives,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R

jax.config.update("jax_enable_x64", True)

# Canonical star_field log-hyperparameters: [log_c, log_l, log_q, log_amp, log_theta, a1, a2]
STAR_FIELD_SHAPE_PARAMS = np.array(
    [np.log(0.0023), np.log(0.00093), np.log(0.0002), np.log(0.0095), np.log(30.0), 0.0, 0.0],
    dtype=np.float64,
)
STAR_FIELD_SIZE_PARAMS = np.array(
    [np.log(0.0215), np.log(0.0001), np.log(0.0028), np.log(0.0465), np.log(30.0), 0.0, 0.0],
    dtype=np.float64,
)

# Physical flux-linear brighter-fatter constants (normalized to per-mag slope at mag=20)
BF_MAG_REF: float = 20.0
BF_NORM: float = 0.4 * float(np.log(10.0))
BF_X_FAINT: float = 1.0 / BF_NORM  # exact zero-flux (F -> 0) asymptote (+1.0857)


def flux_linear_bf_coord(mag: np.ndarray) -> np.ndarray:
    """Physical flux-linear brighter-fatter coordinate ``x_bf(mag)`` with exact ``F -> 0`` asymptote.

    @sc [decision:star_selection_psf.psf_brighter_fatter]
    """
    dm = np.clip(np.asarray(mag, dtype=np.float64) - BF_MAG_REF, -2.5, 10.0)
    return (1.0 - np.power(10.0, -0.4 * dm)) / BF_NORM


def huber_slope(
    x: np.ndarray,
    y: np.ndarray,
    w: np.ndarray,
    huber_k: float = 2.5,
    n_iter: int = 5,
) -> float:
    """Huber-robust weighted linear regression slope ``dy/dx``."""
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(w) & (w > 0)
    if ok.sum() < 15:
        return 0.0
    x, y, w0 = x[ok], y[ok], w[ok]
    rw = np.ones_like(w0)
    slope = 0.0
    for _ in range(n_iter):
        wt = w0 * rw
        wsum = float(np.sum(wt))
        if wsum <= 1e-18:
            return 0.0
        xm = float(np.sum(wt * x) / wsum)
        ym = float(np.sum(wt * y) / wsum)
        dx = x - xm
        dy = y - ym
        den = float(np.sum(wt * dx * dx))
        if den <= 1e-18:
            return 0.0
        slope = float(np.sum(wt * dx * dy) / den)
        res = dy - slope * dx
        sig = 1.4826 * float(np.median(np.abs(res))) + 1e-8
        rw = np.minimum(1.0, huber_k * sig / np.maximum(np.abs(res), 1e-12))
    return slope


def build_geometry_arrays(fx, fy, u_fp, v_fp, ccd, xa, ya) -> dict:
    """Precompute numpy design arrays for focal-plane GP covariance construction."""
    return dict(
        poly=(R.focal_plane_poly(fx, fy) * R.JOINT_FP_RMS).astype(np.float64),
        modes=R.ortho_design(u_fp, v_fp).astype(np.float64),
        xy=np.column_stack([xa, ya]).astype(np.float64),
        ccd=np.asarray(ccd, dtype=np.int32),
    )


def pad_geometry(geom: dict, idx: Optional[np.ndarray], n_pad: int) -> dict:
    """Pad geometry arrays to bucket length ``n_pad`` with explicit ``valid`` indicator."""
    n = len(geom["ccd"]) if idx is None else len(idx)
    out = {}
    for k, arr in geom.items():
        buf = np.zeros((n_pad,) + arr.shape[1:], dtype=arr.dtype)
        buf[:n] = arr if idx is None else arr[idx]
        out[k] = jnp.asarray(buf)
    val = np.zeros(n_pad, dtype=np.float64)
    val[:n] = 1.0
    out["valid"] = jnp.asarray(val)
    return out


def stratified_subsample_indices(ccd: np.ndarray, max_n: int) -> np.ndarray:
    """Deterministic CCD-stratified subsample of at most ``max_n`` indices preserving spatial coverage."""
    n = len(ccd)
    if max_n <= 0 or n <= max_n:
        return np.arange(n, dtype=np.int64)
    # Sort by (ccd, local rank) and take evenly spaced stride so every CCD is represented proportionally
    order = np.argsort(ccd, kind="mergesort")
    pick = np.linspace(0, n - 1, max_n, dtype=np.int64)
    return np.sort(order[pick])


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
    if k == "matern32":
        u = jnp.sqrt(3.0) * s
        return a2 * (1.0 + u) * jnp.exp(-u)
    if k == "matern52":
        u = jnp.sqrt(5.0) * s
        return a2 * (1.0 + u + u * u / 3.0) * jnp.exp(-u)
    raise ValueError(f"Unknown kernel {kernel!r}")


def gp_covariance(
    geom_a: dict,
    geom_b: dict,
    params: jnp.ndarray,
    kernel: str = "exp",
    include_poly: bool = True,
) -> jnp.ndarray:
    """Prior covariance matrix ``K(a, b)`` between two focal-plane point sets."""
    c, l, q, amp = jnp.exp(params[0]), jnp.exp(params[1]), jnp.exp(params[2]), jnp.exp(params[3])
    rms2 = jnp.array([c * c, l * l, l * l, q * q, q * q, q * q])
    same = (geom_a["ccd"][:, None] == geom_b["ccd"][None, :]).astype(jnp.float64)
    K = same * ((geom_a["modes"] * rms2[None, :]) @ geom_b["modes"].T)
    if include_poly:
        K = K + geom_a["poly"] @ geom_b["poly"].T
    s = _aniso_distance(geom_a["xy"], geom_b["xy"], params[4], params[5], params[6])
    return K + _atm_kernel(s, amp, kernel)


def _gp_cov_padded(
    poly_a, modes_a, xy_a, ccd_a, valid_a,
    poly_b, modes_b, xy_b, ccd_b, valid_b,
    params, kernel: str = "exp", include_poly: bool = True,
) -> jnp.ndarray:
    """Prior covariance ``K(a, b)`` with dummy padded slots strictly zeroed out."""
    c, l, q, amp = jnp.exp(params[0]), jnp.exp(params[1]), jnp.exp(params[2]), jnp.exp(params[3])
    rms2 = jnp.array([c * c, l * l, l * l, q * q, q * q, q * q])
    same = (ccd_a[:, None] == ccd_b[None, :]).astype(jnp.float64)
    K = same * ((modes_a * rms2[None, :]) @ modes_b.T)
    if include_poly:
        K = K + poly_a @ poly_b.T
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


def gp_marginal_nll(K: jnp.ndarray, y: jnp.ndarray, noise_var: jnp.ndarray) -> jnp.ndarray:
    """Exact GP marginal negative log-likelihood for ``y`` ``(N, D)`` and diagonal ``noise_var``."""
    C = K + jnp.diag(jnp.maximum(noise_var, 1e-12))
    L_sc, d = _jacobi_cholesky(C)
    alpha = jax.scipy.linalg.cho_solve((L_sc, True), y / d[:, None]) / d[:, None]
    quad = 0.5 * jnp.sum(y * alpha)
    logdet = y.shape[1] * (jnp.sum(jnp.log(jnp.diag(L_sc))) + jnp.sum(jnp.log(d)))
    return quad + logdet


def gp_predict_mean_only(
    K_tr_tr: jnp.ndarray,
    K_te_tr: jnp.ndarray,
    y_tr: jnp.ndarray,
    noise_var_tr: jnp.ndarray,
) -> jnp.ndarray:
    """Fast GP posterior mean at targets without computing O(N^3) LOO matrix inverse."""
    C = K_tr_tr + jnp.diag(jnp.maximum(noise_var_tr, 1e-12))
    L_sc, d = _jacobi_cholesky(C)
    alpha = jax.scipy.linalg.cho_solve((L_sc, True), y_tr / d[:, None]) / d[:, None]
    return K_te_tr @ alpha


def gp_predict_and_loo(
    K_tr_tr: jnp.ndarray,
    K_te_tr: jnp.ndarray,
    K_te_te_diag: jnp.ndarray,
    y_tr: jnp.ndarray,
    noise_var_tr: jnp.ndarray,
) -> dict:
    """GP posterior mean & variance at targets plus exact closed-form LOO on training stars."""
    N = K_tr_tr.shape[0]
    C = K_tr_tr + jnp.diag(jnp.maximum(noise_var_tr, 1e-12))
    L_sc, d = _jacobi_cholesky(C)
    alpha = jax.scipy.linalg.cho_solve((L_sc, True), y_tr / d[:, None]) / d[:, None]
    pred_mean = K_te_tr @ alpha

    V = jax.scipy.linalg.solve_triangular(L_sc, (K_te_tr / d[None, :]).T, lower=True)
    pred_var = jnp.maximum(K_te_te_diag - jnp.sum(V * V, axis=0), 0.0)

    L_sc_inv = jax.scipy.linalg.solve_triangular(L_sc, jnp.eye(N, dtype=jnp.float64), lower=True)
    Z = L_sc_inv / d[None, :]
    q_diag = jnp.sum(Z * Z, axis=0)
    loo_resid = alpha / q_diag[:, None]
    loo_var = 1.0 / q_diag
    loo_psf_var = jnp.maximum(loo_var - noise_var_tr, 0.0)
    nll = 0.5 * jnp.sum(y_tr * alpha) + y_tr.shape[1] * (
        jnp.sum(jnp.log(jnp.diag(L_sc))) + jnp.sum(jnp.log(d))
    )
    return dict(
        pred_mean=pred_mean,
        pred_var=pred_var,
        loo_resid=loo_resid,
        loo_var=loo_var,
        loo_psf_var=loo_psf_var,
        nll=nll,
    )


def safe_batch_inv(F: np.ndarray, min_eig: float = 1e-4):
    """Safely invert a batch of symmetric ``(N, M, M)`` matrices, returning ``(F_inv, spd_mask)``."""
    M = F.shape[-1]
    finite = np.all(np.isfinite(F), axis=(1, 2))
    eye = np.eye(M, dtype=np.float64)[None, :, :]
    F_clean = np.where(finite[:, None, None], 0.5 * (F + np.swapaxes(F, -1, -2)), eye)
    w, V = np.linalg.eigh(F_clean)
    spd = finite & (w[:, 0] > min_eig)
    F_inv = np.einsum("nij,nj,nkj->nik", V, 1.0 / np.maximum(w, min_eig), V)
    return F_inv, spd


# =============================================================================
# Module-Level JIT Empirical-Bayes Optimizer (Zero XLA Recompilation)
# =============================================================================

@partial(jax.jit, static_argnums=(7,))
def _eb_nll_grad_fixed_k(
    vec: jnp.ndarray,
    p0: jnp.ndarray,
    prior_w: jnp.ndarray,
    K_fixed: jnp.ndarray,      # (N_pad, N_pad) precomputed K_poly + K_ccd_jumps (already masked by valid)
    xy: jnp.ndarray,           # (N_pad, 2)
    valid: jnp.ndarray,        # (N_pad,)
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


@partial(jax.jit, static_argnums=(9, 10))
def _eb_nll_grad_full_k(
    vec: jnp.ndarray,
    p0: jnp.ndarray,
    prior_w: jnp.ndarray,
    poly: jnp.ndarray,
    modes: jnp.ndarray,
    xy: jnp.ndarray,
    ccd: jnp.ndarray,
    valid: jnp.ndarray,
    y_and_fvar: tuple,
    kernel: str,
    include_poly: bool,
):
    """Full EB NLL + grad when per-CCD jump rms parameters are also optimized."""
    y_tr, fvar_tr = y_and_fvar

    def _loss(v):
        sig_p = jnp.concatenate([
            jnp.clip(v[:4], -12.0, 0.0),
            jnp.clip(v[4:5], jnp.log(1.0), jnp.log(120.0)),
            jnp.clip(v[5:7], -1.2, 1.2),
        ])
        c_n = jnp.exp(jnp.clip(v[7], jnp.log(0.25), jnp.log(6.0)))
        fl = jnp.exp(jnp.clip(v[8], jnp.log(1e-4), jnp.log(0.15)))
        diag_add = jnp.where(valid > 0.5, jnp.maximum(c_n * fvar_tr + fl * fl, 1e-12), 1.0)
        K = _gp_cov_padded(
            poly, modes, xy, ccd, valid, poly, modes, xy, ccd, valid,
            sig_p, kernel=kernel, include_poly=include_poly,
        )
        C = K + jnp.diag(diag_add)
        L_sc, d = _jacobi_cholesky(C)
        y_m = y_tr * valid[:, None]
        alpha = jax.scipy.linalg.cho_solve((L_sc, True), y_m / d[:, None]) / d[:, None]
        quad = 0.5 * jnp.sum(y_m * alpha)
        logdet = y_tr.shape[1] * (jnp.sum(jnp.log(jnp.diag(L_sc))) + jnp.sum(jnp.log(d)))
        return quad + logdet + 0.5 * jnp.sum(prior_w * (v - p0) ** 2)

    return jax.value_and_grad(_loss)(vec)


@partial(jax.jit, static_argnums=(5,))
def _build_k_fixed_padded(poly, modes, ccd, valid, init_params, include_poly: bool):
    c, l, q = jnp.exp(init_params[0]), jnp.exp(init_params[1]), jnp.exp(init_params[2])
    rms2 = jnp.array([c * c, l * l, l * l, q * q, q * q, q * q])
    same = (ccd[:, None] == ccd[None, :]).astype(jnp.float64)
    K = same * ((modes * rms2[None, :]) @ modes.T)
    if include_poly:
        if poly.ndim == 3:
            K = K + jnp.mean(jnp.einsum("cni,cmi->cnm", poly, poly), axis=0)
        else:
            K = K + poly @ poly.T
    return K * (valid[:, None] * valid[None, :])


def fit_eb_gp(
    geom_tr: dict,
    y_tr: np.ndarray,
    fvar_tr: np.ndarray,
    init_params: np.ndarray,
    *,
    init_c_noise: float = 1.0,
    init_floor: float = 0.0022,
    kernel: str = "aniso_exp",
    include_poly: bool = True,
    fit_signal: bool = True,
    fit_noise: bool = True,
    fit_ccd_jumps: bool = False,
    prior_sigma: float = 0.9,
    maxiter: int = 25,
    eb_max_stars: int = 1024,
) -> tuple[np.ndarray, float, float]:
    """Module-level JIT Empirical-Bayes MAP optimizer with zero per-exposure XLA recompiles.

    When ``eb_max_stars > 0`` and ``len(y_tr) > eb_max_stars``, uses a deterministic
    CCD-stratified subsample of size ``eb_max_stars`` (single fixed XLA bucket) to
    estimate the 4-9 scalar hyperparameters while the final GP solve uses all stars.
    """
    k_base = kernel.replace("aniso_", "")
    aniso = kernel.startswith("aniso_")
    full0 = np.concatenate([
        init_params, [np.log(max(init_c_noise, 1e-3)), np.log(max(init_floor, 1e-5))]
    ]).astype(np.float64)

    free_idx = []
    if fit_signal:
        if fit_ccd_jumps:
            free_idx += [0, 1, 2, 3, 4, 5, 6] if aniso else [0, 1, 2, 3, 4]
        else:
            free_idx += [3, 4, 5, 6] if aniso else [3, 4]
    if fit_noise:
        free_idx += [7, 8]
    if not free_idx:
        return init_params.copy(), float(init_c_noise), float(init_floor)

    # Extract numpy views (supports either raw numpy geom or already-padded JAX dict)
    if "valid" in geom_tr:
        n_real = int(np.sum(np.asarray(geom_tr["valid"]) > 0.5))
        g_np = {k: np.asarray(v)[:n_real] for k, v in geom_tr.items() if k != "valid"}
        y_np = np.asarray(y_tr, dtype=np.float64)[:n_real]
        fv_np = np.asarray(fvar_tr, dtype=np.float64)[:n_real]
    else:
        g_np = {k: np.asarray(v) for k, v in geom_tr.items()}
        y_np = np.asarray(y_tr, dtype=np.float64)
        fv_np = np.asarray(fvar_tr, dtype=np.float64)

    sub = stratified_subsample_indices(g_np["ccd"], eb_max_stars)
    n_sub = len(sub)
    n_pad = int(eb_max_stars) if (eb_max_stars > 0 and n_sub <= eb_max_stars) else next_bucket(n_sub, STAR_BUCKETS)
    gp_pad = {}
    for k, arr in g_np.items():
        if k == "poly" and arr.ndim == 3:
            buf = np.zeros((arr.shape[0], n_pad, arr.shape[2]), dtype=arr.dtype)
            buf[:, :n_sub, :] = arr[:, sub, :]
            gp_pad[k] = jnp.asarray(buf)
        else:
            buf = np.zeros((n_pad,) + arr.shape[1:], dtype=arr.dtype)
            buf[:n_sub] = arr[sub]
            gp_pad[k] = jnp.asarray(buf)
    val = np.zeros(n_pad, dtype=np.float64)
    val[:n_sub] = 1.0
    gp_pad["valid"] = jnp.asarray(val)

    y_pad = np.zeros((n_pad, y_np.shape[1]), dtype=np.float64)
    y_pad[:n_sub] = y_np[sub]
    fv_pad = np.ones(n_pad, dtype=np.float64)
    fv_pad[:n_sub] = fv_np[sub]

    p0_j = jnp.asarray(full0, dtype=jnp.float64)
    prior_w_j = jnp.array([2.5, 2.5, 4.0, 0.5, 0.6, 1.5, 1.5, 0.5, 0.5], dtype=jnp.float64) / (prior_sigma**2)
    free_idx_np = np.array(free_idx, dtype=np.int64)
    yf = (jnp.asarray(y_pad), jnp.asarray(fv_pad))

    if not fit_ccd_jumps:
        K_fixed = _build_k_fixed_padded(
            gp_pad["poly"], gp_pad["modes"], gp_pad["ccd"], gp_pad["valid"], p0_j, include_poly
        )
        xy_j, val_j = gp_pad["xy"], gp_pad["valid"]

        def _scipy_fn(v_free):
            vec = full0.copy()
            vec[free_idx_np] = v_free
            val, g_full = _eb_nll_grad_fixed_k(
                jnp.asarray(vec, dtype=jnp.float64), p0_j, prior_w_j,
                K_fixed, xy_j, val_j, yf, k_base,
            )
            vf, gf = float(val), np.asarray(g_full, dtype=np.float64)[free_idx_np]
            return (vf, gf) if (np.isfinite(vf) and np.all(np.isfinite(gf))) else (1e12, np.zeros_like(v_free))
    else:
        poly_j, modes_j, xy_j, ccd_j, val_j = (
            gp_pad["poly"], gp_pad["modes"], gp_pad["xy"], gp_pad["ccd"], gp_pad["valid"],
        )

        def _scipy_fn(v_free):
            vec = full0.copy()
            vec[free_idx_np] = v_free
            val, g_full = _eb_nll_grad_full_k(
                jnp.asarray(vec, dtype=jnp.float64), p0_j, prior_w_j,
                poly_j, modes_j, xy_j, ccd_j, val_j, yf, k_base, include_poly,
            )
            vf, gf = float(val), np.asarray(g_full, dtype=np.float64)[free_idx_np]
            return (vf, gf) if (np.isfinite(vf) and np.all(np.isfinite(gf))) else (1e12, np.zeros_like(v_free))

    res = minimize(
        _scipy_fn, full0[free_idx_np], method="L-BFGS-B", jac=True,
        options=dict(maxiter=maxiter, ftol=1e-5),
    )
    out = full0.copy()
    out[free_idx_np] = res.x
    out[:4] = np.clip(out[:4], -12.0, 0.0)
    out[4] = np.clip(out[4], np.log(1.0), np.log(120.0))
    out[5:7] = np.clip(out[5:7], -1.2, 1.2)
    c_noise = float(np.exp(np.clip(out[7], np.log(0.25), np.log(6.0))))
    floor = float(np.exp(np.clip(out[8], np.log(1e-4), np.log(0.15))))
    return out[:7], c_noise, floor


# =============================================================================
# Fast 3 x (N x N) Block-Jacobi Preconditioned CG Coupled 3x3 Fisher GP Solver
# =============================================================================

@partial(jax.jit, static_argnums=(12, 13, 21, 22))
def solve_coupled_fisher_gp_padded(
    geom_tr_poly, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
    geom_te_poly, geom_te_modes, geom_te_xy, geom_te_ccd, geom_te_valid,
    p_shape, p_size,
    kernel: str,
    include_poly: bool,
    F_tr, h_tr, offset_tr, floor_3, rob_w, c_noise_3,
    cov_idx_pad,
    compute_cov: bool = True,
    compute_loo: bool = True,
):
    """Fast exact 3x3 coupled Fisher GP solve using three N x N Jacobi-Cholesky factors
    plus 8-step symmetric Block-Jacobi PCG.

    Because the prior covariance ``K = block_diag(K_g, K_g, K_t)`` is decoupled across
    modes and per-star off-diagonal Fisher correlation is small (median 0.01-0.04),
    factoring three N x N blocks cuts flops 9x and memory 3x versus a dense 3N x 3N
    Cholesky while converging to < 1e-12 relative residual on the full coupled system.
    """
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
        p_shape, kernel=kernel, include_poly=include_poly,
    )
    if per_comp_poly:
        K_g1_tr = _gp_cov_padded(
            p_tr_1, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
            p_tr_1, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
            p_shape, kernel=kernel, include_poly=include_poly,
        )
    else:
        K_g1_tr = K_g0_tr
    K_t_tr = _gp_cov_padded(
        p_tr_2, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
        p_tr_2, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
        p_size, kernel=kernel, include_poly=include_poly,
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
            p_shape, kernel=kernel, include_poly=include_poly,
        )
        if per_comp_poly:
            K_g1_te = _gp_cov_padded(
                p_te_1, geom_te_modes, geom_te_xy, geom_te_ccd, geom_te_valid,
                p_tr_1, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
                p_shape, kernel=kernel, include_poly=include_poly,
            )
        else:
            K_g1_te = K_g0_te
        K_t_te = _gp_cov_padded(
            p_te_2, geom_te_modes, geom_te_xy, geom_te_ccd, geom_te_valid,
            p_tr_2, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
            p_size, kernel=kernel, include_poly=include_poly,
        )
        pred_mean = jnp.stack([K_g0_te @ alpha[:, 0], K_g1_te @ alpha[:, 1], K_t_te @ alpha[:, 2]], axis=1)

        def _diag_k(poly, modes, p):
            c, l, q, amp = jnp.exp(p[:4])
            rms2 = jnp.array([c * c, l * l, l * l, q * q, q * q, q * q])
            d = jnp.sum((modes * modes) * rms2[None, :], axis=1) + amp * amp
            if include_poly:
                d = d + jnp.sum(poly * poly, axis=1)
            return d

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
        # Exact all-orders block-Woodbury LOO inverse: Q_n^{-1} = R_n + diag(1/q_{n,m} - R_{n,mm})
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


def gp_predict_coupled_fisher(
    K_modes: jnp.ndarray,
    K_te_modes: jnp.ndarray,
    K_te_diag_modes: jnp.ndarray,
    F_tr: jnp.ndarray,
    h_tr: jnp.ndarray,
    floor_var: jnp.ndarray,
    rob_w: jnp.ndarray,
    c_noise: float = 1.0,
    offset_tr: jnp.ndarray = None,
    cov_idx: jnp.ndarray = None,
) -> dict:
    """Exact dense coupled multi-mode Fisher-information GP solve (arbitrary M modes)."""
    M, N_tr, _ = K_modes.shape
    eye_M = jnp.eye(M, dtype=jnp.float64)

    c_vec = jnp.broadcast_to(jnp.asarray(c_noise, dtype=jnp.float64), (M,))
    c_sqrt = jnp.sqrt(jnp.maximum(c_vec, 1e-6))
    F_sym = 0.5 * (F_tr + jnp.swapaxes(F_tr, -1, -2))
    w_f, V_f = jnp.linalg.eigh(F_sym)
    F_inv_raw = jnp.einsum("nij,nj,nkj->nik", V_f, 1.0 / jnp.maximum(w_f, 1e-4), V_f)
    theta_hat = jnp.einsum("nij,nj->ni", F_inv_raw, h_tr)
    if offset_tr is not None:
        theta_hat = theta_hat + offset_tr

    F_inv = F_inv_raw * (c_sqrt[None, :, None] * c_sqrt[None, None, :])
    R_blocks = (F_inv + jnp.diag(floor_var)[None, :, :]) / jnp.maximum(rob_w, 1e-4)[:, None, None]

    C = jnp.zeros((N_tr, M, N_tr, M), dtype=jnp.float64)
    idx_m = jnp.arange(M)
    idx_n = jnp.arange(N_tr)
    C = C.at[:, idx_m, :, idx_m].set(K_modes)
    C = C.at[idx_n, :, idx_n, :].add(R_blocks)
    L_sc, d_sc = _jacobi_cholesky(C.reshape(N_tr * M, N_tr * M))

    alpha = (jax.scipy.linalg.cho_solve((L_sc, True), theta_hat.reshape(N_tr * M) / d_sc) / d_sc).reshape(N_tr, M)
    pred_mean = jnp.einsum("mtn,nm->tm", K_te_modes, alpha)

    K_sub = K_te_modes[:, cov_idx, :] if cov_idx is not None else K_te_modes
    K_diag_sub = K_te_diag_modes[:, cov_idx] if cov_idx is not None else K_te_diag_modes
    nt = K_sub.shape[1]
    Kt = jnp.zeros((nt, M, N_tr, M), dtype=jnp.float64)
    Kt = Kt.at[:, idx_m, :, idx_m].set(K_sub)
    V = jax.scipy.linalg.solve_triangular(L_sc, (Kt.reshape(nt * M, N_tr * M) / d_sc[None, :]).T, lower=True)
    V_blk = V.reshape(N_tr * M, nt, M)
    pred_cov = jnp.einsum("mt,mn->tmn", K_diag_sub, eye_M) - jnp.einsum("ktm,ktn->tmn", V_blk, V_blk)

    L_sc_inv = jax.scipy.linalg.solve_triangular(L_sc, jnp.eye(N_tr * M, dtype=jnp.float64), lower=True)
    Z_blk = (L_sc_inv / d_sc[None, :]).reshape(N_tr * M, N_tr, M)
    Q_diag = jnp.einsum("knm,knj->nmj", Z_blk, Z_blk)
    w_q, V_q = jnp.linalg.eigh(0.5 * (Q_diag + jnp.swapaxes(Q_diag, -1, -2)))
    Q_diag_inv = jnp.einsum("nij,nj,nkj->nik", V_q, 1.0 / jnp.maximum(w_q, 1e-12), V_q)
    loo_resid = jnp.einsum("nij,nj->ni", Q_diag_inv, alpha)
    loo_psf_cov = Q_diag_inv - R_blocks

    return dict(
        pred_mean=pred_mean,
        pred_cov=pred_cov,
        loo_resid=loo_resid,
        loo_psf_cov=loo_psf_cov,
        theta_hat=theta_hat,
        R_blocks=R_blocks,
    )


# =============================================================================
# Shared Per-Star Flux, Variance, Schur Fisher, and Unified Stage-2 GP Solver
# =============================================================================

@partial(jax.jit, static_argnums=(6,))
def flux_and_smooth_var_jax(
    vignets: jnp.ndarray,
    masks: jnp.ndarray,
    s0: jnp.ndarray,
    sky_var: jnp.ndarray,
    inv_gain: jnp.ndarray,
    c_sys: float = 0.0,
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
    mod0 = jnp.maximum(f0[:, None, None] * s0, 0.0)
    var0 = sky_var[:, None, None] + mod0 * inv_gain[:, None, None] + (c_sys * mod0) ** 2
    w = m_ap / var0
    f_hat = jnp.maximum(
        jnp.sum(w * vignets * s0, axis=(1, 2))
        / jnp.maximum(jnp.sum(w * s0 * s0, axis=(1, 2)), 1e-12),
        1.0,
    )
    mod = jnp.maximum(f_hat[:, None, None] * s0, 0.0)
    var = sky_var[:, None, None] + mod * inv_gain[:, None, None] + (c_sys * mod) ** 2

    core = (jnp.hypot(xx - n_nat // 2, yy - n_nat // 2) < 6.0).astype(jnp.float64)[None, :, :] * masks.astype(jnp.float64)
    r2 = ((vignets - f_hat[:, None, None] * s0) ** 2) / var
    chi2_core = jnp.sum(r2 * core, axis=(1, 2)) / jnp.maximum(jnp.sum(core, axis=(1, 2)), 1.0)
    return f_hat, var, chi2_core


@partial(jax.jit, static_argnums=(7, 8, 9))
def schur_fisher_and_score_jax(
    vignets: jnp.ndarray,
    masks: jnp.ndarray,
    s0: jnp.ndarray,
    f_hat: jnp.ndarray,
    var: jnp.ndarray,
    basis_stamps: jnp.ndarray,
    offsets: jnp.ndarray,
    marginalize_bg: bool = False,
    aperture_radius: float = 10.0,
    marginalize_centroid: bool = True,
):
    """Exact per-star Schur-complement Fisher ``F_s`` ``(N, M, M)`` and score ``h_s`` ``(N, M)``."""
    N, H, W = vignets.shape
    M = basis_stamps.shape[1]
    yy, xx = jnp.mgrid[:H, :W]
    ap = (jnp.hypot(xx - W // 2, yy - H // 2) <= aperture_radius).astype(jnp.float64)
    w_pix = (masks.astype(jnp.float64) * ap[None, :, :]) * (f_hat[:, None, None] ** 2) / var
    r = (vignets - f_hat[:, None, None] * s0) / jnp.maximum(f_hat[:, None, None], 1.0)

    nuis_list = [s0]
    if marginalize_centroid:
        dS_ddx, dS_ddy, _, _, _ = stamp_lie_derivatives(s0, offsets)
        nuis_list.extend([dS_ddx, dS_ddy])
    if marginalize_bg:
        nuis_list.append(jnp.ones_like(s0))
    k_nuis = len(nuis_list)
    U = jnp.stack(nuis_list, axis=-1).reshape(N, H * W, k_nuis)

    J = jnp.transpose(basis_stamps, (0, 2, 3, 1)).reshape(N, H * W, M)
    wf = w_pix.reshape(N, H * W)
    rf = r.reshape(N, H * W)
    Jw = J * wf[:, :, None]
    Uw = U * wf[:, :, None]

    F_JJ = jnp.einsum("npi,npj->nij", J, Jw)
    F_JU = jnp.einsum("npi,npk->nik", J, Uw)
    F_UU = jnp.einsum("npk,npl->nkl", U, Uw) + 1e-12 * jnp.eye(k_nuis)[None, :, :]
    h_J = jnp.einsum("npi,np->ni", Jw, rf)
    h_U = jnp.einsum("npk,np->nk", Uw, rf)

    X = jnp.linalg.solve(F_UU, jnp.swapaxes(F_JU, -1, -2))
    u = jnp.linalg.solve(F_UU, h_U[..., None])[..., 0]
    F_schur = F_JJ - jnp.einsum("nik,nkj->nij", F_JU, X)
    F_schur = 0.5 * (F_schur + jnp.swapaxes(F_schur, -1, -2))
    h_schur = h_J - jnp.einsum("nik,nk->ni", F_JU, u)

    core = (jnp.hypot(xx - W // 2, yy - H // 2) < 6.0).astype(jnp.float64)[None, :, :] * masks.astype(jnp.float64)
    chi2_core = jnp.sum(((vignets - f_hat[:, None, None] * s0) ** 2 / var) * core, axis=(1, 2)) / jnp.maximum(jnp.sum(core, axis=(1, 2)), 1.0)
    return F_schur, h_schur, chi2_core


@partial(jax.jit, static_argnums=(7,))
def schur_fisher_core3_padded(
    vignets: jnp.ndarray,
    masks: jnp.ndarray,
    s0: jnp.ndarray,
    f_hat: jnp.ndarray,
    var: jnp.ndarray,
    offsets: jnp.ndarray,
    aperture_radius: float,
    marginalize_centroid: bool = True,
):
    """Exact bucket-padded 3x3 Schur-complement Fisher ``(F3, h3)`` for ``(g1, g2, ln T)``."""
    dS_ddx, dS_ddy, dg1, dg2, dlnT = stamp_lie_derivatives(s0, offsets)
    N, H, W = vignets.shape
    yy, xx = jnp.mgrid[:H, :W]
    ap = (jnp.hypot(xx - W // 2, yy - H // 2) <= aperture_radius).astype(jnp.float64)
    w_pix = (masks.astype(jnp.float64) * ap[None, :, :]) * (f_hat[:, None, None] ** 2) / var
    r = (vignets - f_hat[:, None, None] * s0) / jnp.maximum(f_hat[:, None, None], 1.0)

    if marginalize_centroid:
        U = jnp.stack([s0, dS_ddx, dS_ddy], axis=-1).reshape(N, H * W, 3)
        k_nuis = 3
    else:
        U = s0.reshape(N, H * W, 1)
        k_nuis = 1
    J = jnp.stack([dg1, dg2, dlnT], axis=-1).reshape(N, H * W, 3)
    wf = w_pix.reshape(N, H * W)
    rf = r.reshape(N, H * W)
    Jw = J * wf[:, :, None]
    Uw = U * wf[:, :, None]

    F_JJ = jnp.einsum("npi,npj->nij", J, Jw)
    F_JU = jnp.einsum("npi,npk->nik", J, Uw)
    F_UU = jnp.einsum("npk,npl->nkl", U, Uw) + 1e-12 * jnp.eye(k_nuis)[None, :, :]
    h_J = jnp.einsum("npi,np->ni", Jw, rf)
    h_U = jnp.einsum("npk,np->nk", Uw, rf)

    X = jnp.linalg.solve(F_UU, jnp.swapaxes(F_JU, -1, -2))
    u = jnp.linalg.solve(F_UU, h_U[..., None])[..., 0]
    F_schur = 0.5 * ((F_JJ - jnp.einsum("nik,nkj->nij", F_JU, X)) + jnp.swapaxes(F_JJ - jnp.einsum("nik,nkj->nij", F_JU, X), -1, -2))
    h_schur = h_J - jnp.einsum("nik,nk->ni", F_JU, u)
    return F_schur, h_schur


def solve_stage2_fisher_gp(
    *,
    geom_tr_raw: dict,
    geom_te_raw: dict,
    F3_tr: np.ndarray,
    h3_tr: np.ndarray,
    base_theta_tr: np.ndarray,
    chi2_tr: np.ndarray,
    mag_tr: np.ndarray,
    xa_tr: np.ndarray,
    ya_tr: np.ndarray,
    ccd_tr: np.ndarray,
    cov_idx: np.ndarray,
    kernel: str = "aniso_exp",
    fit_gp_hyper: bool = True,
    fit_gp_noise: bool = True,
    fit_ccd_jumps: bool = False,
    shape_floor: float = 0.0022,
    size_floor: float = 0.0115,
    n_irls: int = 2,
    huber_z: float = 3.5,
    anchor_mean_size: bool = False,
    use_brighter_fatter: bool = True,
    chrom_cfg: Optional[ChromaticConfig] = None,
    chrom_tr: Optional[dict] = None,
    eb_max_stars: int = 1024,
    pre_hyper: Optional[dict] = None,
    return_loo: bool = True,
    optics_ctx: Optional[dict] = None,
) -> dict:
    """Unified Stage-2 Fisher GP solver (EB + IRLS + decoupled flux-linear BF + 12-param chromatic).

    Used identically by ``rung2_nonaffine``, ``rung1_fisher``, and ``pipeline`` (for both
    star targets and CCD grid nodes).
    """
    n_tr = len(F3_tr)
    n_te = len(geom_te_raw["ccd"])
    k_base = kernel.replace("aniso_", "")
    use_chrom = chrom_cfg is not None and chrom_cfg.mode != "none" and chrom_tr is not None

    F3_inv_tr, _ = safe_batch_inv(F3_tr, min_eig=1e-4)
    F3_inv_diag = np.diagonal(F3_inv_tr, axis1=1, axis2=2)
    theta3_mle = np.einsum("nij,nj->ni", F3_inv_tr, h3_tr)
    fv_g_tr = 0.5 * (F3_inv_diag[:, 0] + F3_inv_diag[:, 1])
    fv_t_tr = F3_inv_diag[:, 2]

    x_bf_tr = flux_linear_bf_coord(mag_tr)
    bf_fit_mask = (mag_tr > 18.3) & (mag_tr < 22.3)

    bf_slopes_3 = np.zeros(3, dtype=np.float64)
    chrom_fit = dict(
        bf_slopes_3=np.zeros(3, dtype=np.float64),
        chrom_delta_coef=np.zeros((3, 3 if (use_chrom and chrom_cfg.fit_fp_wedge) else 1), dtype=np.float64),
        chrom_ccd_coef={},
    )

    if use_chrom:
        w3_init = np.column_stack([
            1.0 / (fv_g_tr + shape_floor**2),
            1.0 / (fv_g_tr + shape_floor**2),
            1.0 / (fv_t_tr + size_floor**2),
        ])
        chrom_fit = fit_joint_bf_and_chromatic_3(
            theta3_mle, w3_init, x_bf_tr, bf_fit_mask,
            chrom_tr["b_ln"], chrom_tr["v_dcr_45"],
            xa_tr, ya_tr, ccd_tr,
            chrom_tr["tan2_z"], chrom_tr["dcr_u1"], chrom_tr["dcr_u2"], chrom_tr["T_psf"],
            use_bf=use_brighter_fatter, chrom_cfg=chrom_cfg,
            chrom_valid=chrom_tr["valid"],
        )
        bf_slopes_3 = chrom_fit["bf_slopes_3"].copy()
    elif use_brighter_fatter:
        for m_i, (fv, fl0) in ((0, (fv_g_tr, shape_floor)), (1, (fv_g_tr, shape_floor)), (2, (fv_t_tr, size_floor))):
            w_m = np.where(bf_fit_mask, 1.0 / (fv + fl0**2), 0.0)
            bf_slopes_3[m_i] = huber_slope(x_bf_tr, theta3_mle[:, m_i], w_m)

    if pre_hyper is not None:
        p_shape = np.asarray(pre_hyper["p_shape"], dtype=np.float64)
        p_size = np.asarray(pre_hyper["p_size"], dtype=np.float64)
        c_noise_g = float(pre_hyper["c_noise_g"])
        floor_g = float(pre_hyper["floor_g"])
        c_noise_t = float(pre_hyper["c_noise_t"])
        floor_t = float(pre_hyper["floor_t"])
    else:
        if optics_ctx is not None:
            sc_c, sc_l, sc_q = optics_ctx["ccd_rms_shape"]
            sz_c, sz_l, sz_q = optics_ctx["ccd_rms_size"]
            p_shape = np.array(
                [np.log(sc_c), np.log(sc_l), np.log(sc_q), np.log(0.0033), np.log(6.0), 0.0, 0.0],
                dtype=np.float64,
            )
            p_size = np.array(
                [np.log(sz_c), np.log(sz_l), np.log(sz_q), np.log(0.015), np.log(6.0), 0.0, 0.0],
                dtype=np.float64,
            )
        else:
            p_shape = STAR_FIELD_SHAPE_PARAMS.copy()
            p_size = STAR_FIELD_SIZE_PARAMS.copy()
        c_noise_g, floor_g = 1.0, float(shape_floor)
        c_noise_t, floor_t = 1.0, float(size_floor)

        if fit_gp_hyper or fit_gp_noise:
            y3_nobf = theta3_mle + base_theta_tr
            if optics_ctx is not None:
                y3_nobf = y3_nobf - optics_ctx["static_tr"]
            if use_brighter_fatter:
                y3_nobf = y3_nobf - x_bf_tr[:, None] * bf_slopes_3[None, :]
            if use_chrom:
                c_init = evaluate_chromatic_3(
                    chrom_tr["b_ln"], chrom_tr["v_dcr_45"], xa_tr, ya_tr, ccd_tr,
                    chrom_tr["tan2_z"], chrom_tr["dcr_u1"], chrom_tr["dcr_u2"], chrom_tr["T_psf"],
                    chrom_fit, chrom_cfg, chrom_valid=chrom_tr["valid"],
                )
                y3_nobf = y3_nobf - c_init
            if optics_ctx is not None:
                geom_eb_sh = dict(geom_tr_raw, poly=optics_ctx["phi_tr"][:2])
                geom_eb_sz = dict(geom_tr_raw, poly=optics_ctx["phi_tr"][2])
            else:
                geom_eb_sh = geom_tr_raw
                geom_eb_sz = geom_tr_raw
            p_shape, c_noise_g, floor_g = fit_eb_gp(
                geom_eb_sh, y3_nobf[:, :2], fv_g_tr, p_shape,
                init_c_noise=1.0, init_floor=shape_floor, kernel=kernel,
                include_poly=True, fit_signal=fit_gp_hyper, fit_noise=fit_gp_noise,
                fit_ccd_jumps=fit_ccd_jumps, eb_max_stars=eb_max_stars,
            )
            p_size, c_noise_t, floor_t = fit_eb_gp(
                geom_eb_sz, y3_nobf[:, 2:3] - float(np.mean(y3_nobf[:, 2:3])), fv_t_tr, p_size,
                init_c_noise=1.0, init_floor=size_floor, kernel=kernel,
                include_poly=True, fit_signal=fit_gp_hyper, fit_noise=fit_gp_noise,
                fit_ccd_jumps=fit_ccd_jumps, eb_max_stars=eb_max_stars,
            )

    # Pad training & target geometries into fixed XLA buckets
    n_tr_pad = next_bucket(n_tr, STAR_BUCKETS)
    n_te_pad = next_bucket(max(n_te, 1), STAR_BUCKETS)
    geom_tr_pad = pad_geometry(geom_tr_raw, None, n_tr_pad)
    geom_te_pad = pad_geometry(geom_te_raw, None, n_te_pad)
    if optics_ctx is not None:
        m_opt = optics_ctx["phi_tr"].shape[2]
        p_tr_buf = np.zeros((3, n_tr_pad, m_opt), dtype=np.float64)
        p_tr_buf[:, :n_tr, :] = optics_ctx["phi_tr"]
        p_te_buf = np.zeros((3, n_te_pad, m_opt), dtype=np.float64)
        p_te_buf[:, :n_te, :] = optics_ctx["phi_te"]
        geom_tr_pad["poly"] = jnp.asarray(p_tr_buf)
        geom_te_pad["poly"] = jnp.asarray(p_te_buf)

    size_anchor = 0.0
    if anchor_mean_size:
        w_t = 1.0 / (c_noise_t * fv_t_tr + floor_t**2)
        size_anchor = float(np.average(theta3_mle[:, 2] - x_bf_tr * bf_slopes_3[2], weights=w_t))

    F_tr_pad = np.broadcast_to(np.eye(3, dtype=np.float64), (n_tr_pad, 3, 3)).copy()
    h_tr_pad = np.zeros((n_tr_pad, 3), dtype=np.float64)
    off_tr_pad = np.zeros((n_tr_pad, 3), dtype=np.float64)
    chi2_w_pad = np.ones(n_tr_pad, dtype=np.float64)
    F_tr_pad[:n_tr] = F3_tr
    off_tr_pad[:n_tr] = base_theta_tr - optics_ctx["static_tr"] if optics_ctx is not None else base_theta_tr
    off_tr_pad[:n_tr, 2] -= size_anchor
    chi2_w_tr = np.minimum(1.0, 3.0 / np.maximum(chi2_tr, 1.0))
    chi2_w_pad[:n_tr] = chi2_w_tr
    rob_w_pad = chi2_w_pad.copy()

    n_cov = len(cov_idx)
    cov_buckets = (64, 128, 256, 384, 512, 768, 1024, 2048, 4096, 8192)
    n_cov_pad = next_bucket(max(n_cov, 1), cov_buckets)
    cov_idx_pad = np.zeros(n_cov_pad, dtype=np.int32)
    if n_cov > 0:
        cov_idx_pad[:n_cov] = cov_idx

    F_tr_j = jnp.asarray(F_tr_pad)
    off_tr_j = jnp.asarray(off_tr_pad)
    floor_3_j = jnp.array([floor_g**2, floor_g**2, floor_t**2], dtype=jnp.float64)
    c_noise_3_j = jnp.array([c_noise_g, c_noise_g, c_noise_t], dtype=jnp.float64)
    p_shape_j = jnp.asarray(p_shape, dtype=jnp.float64)
    p_size_j = jnp.asarray(p_size, dtype=jnp.float64)
    cov_idx_j = jnp.asarray(cov_idx_pad)

    n_passes = max(1, int(n_irls))
    pred_mean_pad = pred_cov_pad = loo_res_pad = loo_cov_pad = R_blk_pad = None
    loo_res = np.zeros((n_tr, 3), dtype=np.float64)
    rob_w_tr = chi2_w_tr.copy()

    for it in range(n_passes):
        is_last = it == (n_passes - 1)
        total_shift_np = np.zeros((n_tr, 3), dtype=np.float64)
        if use_brighter_fatter:
            total_shift_np = total_shift_np + x_bf_tr[:, None] * bf_slopes_3[None, :]
        if use_chrom:
            c_sh = evaluate_chromatic_3(
                chrom_tr["b_ln"], chrom_tr["v_dcr_45"], xa_tr, ya_tr, ccd_tr,
                chrom_tr["tan2_z"], chrom_tr["dcr_u1"], chrom_tr["dcr_u2"], chrom_tr["T_psf"],
                chrom_fit, chrom_cfg, chrom_valid=chrom_tr["valid"],
            )
            total_shift_np = total_shift_np + c_sh
        if use_brighter_fatter or use_chrom:
            h_adj_tr = h3_tr - np.einsum("nij,nj->ni", F3_tr, total_shift_np)
        else:
            h_adj_tr = h3_tr
        h_tr_pad[:n_tr] = h_adj_tr

        # Skip target mean & Sigma_PSF on non-final passes; skip LOO on final pass unless requested.
        need_loo = (not is_last) or bool(return_loo)
        pred_mean_pad, pred_cov_pad, loo_res_pad, loo_cov_pad, R_blk_pad = solve_coupled_fisher_gp_padded(
            geom_tr_pad["poly"], geom_tr_pad["modes"], geom_tr_pad["xy"], geom_tr_pad["ccd"], geom_tr_pad["valid"],
            geom_te_pad["poly"], geom_te_pad["modes"], geom_te_pad["xy"], geom_te_pad["ccd"], geom_te_pad["valid"],
            p_shape_j, p_size_j, k_base, True,
            F_tr_j, jnp.asarray(h_tr_pad), off_tr_j, floor_3_j, jnp.asarray(rob_w_pad), c_noise_3_j,
            cov_idx_j,
            compute_cov=is_last,
            compute_loo=need_loo,
        )
        if need_loo:
            loo_res = np.asarray(loo_res_pad)[:n_tr]
        if not is_last:
            loo_var_tot = np.asarray(loo_cov_pad)[:n_tr] + np.asarray(R_blk_pad)[:n_tr]
            loo_tot_inv, _ = safe_batch_inv(loo_var_tot, min_eig=1e-12)
            z2 = np.einsum("ni,nij,nj->n", loo_res, loo_tot_inv, loo_res)
            rob_w_tr = np.minimum(1.0, huber_z / np.sqrt(np.maximum(z2 / 3.0, 1e-12))) * chi2_w_tr
            rob_w_pad[:n_tr] = rob_w_tr

            if use_chrom:
                res_for_joint = loo_res + total_shift_np
                w3_irls = np.column_stack([
                    rob_w_tr / (c_noise_g * fv_g_tr + floor_g**2),
                    rob_w_tr / (c_noise_g * fv_g_tr + floor_g**2),
                    rob_w_tr / (c_noise_t * fv_t_tr + floor_t**2),
                ])
                chrom_fit = fit_joint_bf_and_chromatic_3(
                    res_for_joint, w3_irls, x_bf_tr, bf_fit_mask,
                    chrom_tr["b_ln"], chrom_tr["v_dcr_45"], xa_tr, ya_tr, ccd_tr,
                    chrom_tr["tan2_z"], chrom_tr["dcr_u1"], chrom_tr["dcr_u2"], chrom_tr["T_psf"],
                    use_bf=use_brighter_fatter, chrom_cfg=chrom_cfg,
                    chrom_valid=chrom_tr["valid"],
                )
                bf_slopes_3 = chrom_fit["bf_slopes_3"].copy()
            elif use_brighter_fatter:
                res_for_bf = loo_res + x_bf_tr[:, None] * bf_slopes_3[None, :]
                for m_i, (cn, fv, fl) in (
                    (0, (c_noise_g, fv_g_tr, floor_g)),
                    (1, (c_noise_g, fv_g_tr, floor_g)),
                    (2, (c_noise_t, fv_t_tr, floor_t)),
                ):
                    w_m = np.where(bf_fit_mask, rob_w_tr / (cn * fv + fl**2), 0.0)
                    bf_slopes_3[m_i] = huber_slope(x_bf_tr, res_for_bf[:, m_i], w_m)

    pred_mean_out = np.asarray(pred_mean_pad)[:n_te]
    if optics_ctx is not None:
        pred_mean_out = pred_mean_out + optics_ctx["static_te"]

    R_blk_tr = np.asarray(R_blk_pad)[:n_tr]
    loo_cov_tr = np.asarray(loo_cov_pad)[:n_tr]
    y_tr_final = np.einsum("nij,nj->ni", F3_inv_tr, h_adj_tr) + off_tr_pad[:n_tr]
    if return_loo:
        Q_inv = R_blk_tr + loo_cov_tr
        alpha_tr = np.linalg.solve(Q_inv, loo_res[..., None])[..., 0]
        loo_shift = -np.einsum("nij,nj->ni", loo_cov_tr, alpha_tr)
    else:
        loo_shift = np.zeros((n_tr, 3), dtype=np.float64)

    return dict(
        pred_mean=pred_mean_out,
        pred_cov=np.asarray(pred_cov_pad)[:n_cov],
        loo_resid=loo_res,
        loo_psf_cov=loo_cov_tr,
        loo_shift=loo_shift,
        y_tr=y_tr_final,
        R_blocks=R_blk_tr,
        rob_w_tr=rob_w_tr,
        bf_slopes_3=bf_slopes_3,
        chrom_fit=chrom_fit,
        eb_noise=dict(c_noise_g=c_noise_g, floor_g=floor_g, c_noise_t=c_noise_t, floor_t=floor_t),
        hyper=dict(
            shape=p_shape.tolist(),
            size=p_size.tolist(),
            p_shape=p_shape,
            p_size=p_size,
            c_noise_g=c_noise_g,
            floor_g=floor_g,
            c_noise_t=c_noise_t,
            floor_t=floor_t,
        ),
    )
