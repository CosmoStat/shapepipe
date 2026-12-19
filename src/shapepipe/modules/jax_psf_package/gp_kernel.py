"""40-CCD FOCAL-PLANE GAUSSIAN PROCESS KERNELS AND EXACT LOO IN JAX.

Implements the focal-plane polynomial + per-CCD Legendre jump + cross-CCD
atmospheric GP (isotropic exponential, Matérn-3/2, or smooth wind-anisotropic)
in float64 JAX, with:
- Exact Empirical Bayes marginal negative log-likelihood (and gradients),
- Exact multi-mode Fisher-information / Schur-complement GP solves,
- Exact closed-form Leave-One-Star-Out (LOO) residuals and predictive variances,
- Exact per-target posterior covariance Sigma_PSF(x).
"""

from functools import partial
import os

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

import jax
import jax.numpy as jnp
import numpy as np

from shapepipe.modules.psfex_reg_package import psfex_reg as R

jax.config.update("jax_enable_x64", True)


def build_geometry_arrays(fx, fy, u_fp, v_fp, ccd, xa, ya):
    """Precompute numpy design arrays for GP covariance construction."""
    poly = (R.focal_plane_poly(fx, fy) * R.JOINT_FP_RMS).astype(np.float64)
    modes = R.ortho_design(u_fp, v_fp).astype(np.float64)
    xy = np.column_stack([xa, ya]).astype(np.float64)
    return dict(
        poly=poly,
        modes=modes,
        xy=xy,
        ccd=np.asarray(ccd, dtype=np.int32),
    )


def _aniso_distance(xy_a: jnp.ndarray, xy_b: jnp.ndarray, log_theta: jnp.ndarray, a1: jnp.ndarray, a2: jnp.ndarray) -> jnp.ndarray:
    """Smooth wind-anisotropic dimensionless separation r_aniso(x_a - x_b).

    Uses M = exp(A) for traceless symmetric A = [[a1, a2], [a2, -a1]],
    which is smooth at a1=a2=0, strictly SPD with det(M)=1, and has no
    angle wraparound discontinuity.
    """
    dx = xy_a[:, 0:1] - xy_b[None, :, 0]
    dy = xy_a[:, 1:2] - xy_b[None, :, 1]
    rho = jnp.sqrt(a1 * a1 + a2 * a2 + 1e-16)
    ch = jnp.cosh(rho)
    sh_over_rho = jnp.where(rho > 1e-6, jnp.sinh(rho) / rho, 1.0 + rho * rho / 6.0)
    m00 = ch + sh_over_rho * a1
    m11 = ch - sh_over_rho * a1
    m01 = sh_over_rho * a2
    q = m00 * dx * dx + 2.0 * m01 * dx * dy + m11 * dy * dy
    inv_theta = jnp.exp(-log_theta)
    return jnp.sqrt(jnp.maximum(q, 0.0) + 1e-14) * inv_theta


def gp_covariance(
    geom_a: dict,
    geom_b: dict,
    params: jnp.ndarray,
    kernel: str = "exp",
    include_poly: bool = True,
) -> jnp.ndarray:
    """Prior covariance matrix K(a, b) between two sets of focal-plane points.

    ``params`` is an unconstrained log-parameter vector of length 7:
      ``[log_c, log_l, log_q, log_amp, log_theta, a1, a2]``
    where ``(c, l, q)`` are per-CCD const/lin/quad jump rms, ``(amp, theta)``
    are cross-CCD atmosphere amplitude and length [arcmin], and ``(a1, a2)``
    are optional wind anisotropy parameters (0 for isotropic).
    """
    c = jnp.exp(params[0])
    l = jnp.exp(params[1])
    q = jnp.exp(params[2])
    amp = jnp.exp(params[3])
    log_theta = params[4]
    a1 = params[5]
    a2 = params[6]

    rms2 = jnp.array([c * c, l * l, l * l, q * q, q * q, q * q])
    same = (geom_a["ccd"][:, None] == geom_b["ccd"][None, :]).astype(jnp.float64)
    K = same * ((geom_a["modes"] * rms2[None, :]) @ geom_b["modes"].T)
    if include_poly:
        K = K + geom_a["poly"] @ geom_b["poly"].T

    s = _aniso_distance(geom_a["xy"], geom_b["xy"], log_theta, a1, a2)
    if kernel == "exp":
        K_atm = (amp * amp) * jnp.exp(-s)
    elif kernel == "matern32":
        u = jnp.sqrt(3.0) * s
        K_atm = (amp * amp) * (1.0 + u) * jnp.exp(-u)
    elif kernel == "matern52":
        u = jnp.sqrt(5.0) * s
        K_atm = (amp * amp) * (1.0 + u + u * u / 3.0) * jnp.exp(-u)
    else:
        raise ValueError(f"Unknown kernel {kernel!r}")
    return K + K_atm


def _jacobi_cholesky(C: jnp.ndarray, jitter: float = 1e-11):
    """Symmetric Jacobi-scaled Cholesky: C = D (L_sc L_sc^T) D with unit diagonal.

    Eliminates float64 conditioning blowups when downweighted outliers (large R_s)
    coexist with bright stars (tiny R_s), preventing silent cuSOLVER NaNs on GPU.
    """
    n = C.shape[0]
    C_sym = 0.5 * (C + C.T)
    d = jnp.sqrt(jnp.maximum(jnp.diag(C_sym), 1e-18))
    C_sc = (C_sym / d[:, None]) / d[None, :]
    C_sc = 0.5 * (C_sc + C_sc.T) + jitter * jnp.eye(n, dtype=jnp.float64)
    L_sc = jnp.linalg.cholesky(C_sc)
    return L_sc, d


def gp_marginal_nll(
    K: jnp.ndarray,
    y: jnp.ndarray,
    noise_var: jnp.ndarray,
) -> jnp.ndarray:
    """Exact GP marginal negative log-likelihood for ``y`` ``(N, D)`` and diagonal ``noise_var`` ``(N,)``."""
    C = K + jnp.diag(jnp.maximum(noise_var, 1e-12))
    L_sc, d = _jacobi_cholesky(C)
    alpha = jax.scipy.linalg.cho_solve((L_sc, True), y / d[:, None]) / d[:, None]
    quad = 0.5 * jnp.sum(y * alpha)
    logdet = y.shape[1] * (jnp.sum(jnp.log(jnp.diag(L_sc))) + jnp.sum(jnp.log(d)))
    return quad + logdet


def gp_predict_and_loo(
    K_tr_tr: jnp.ndarray,
    K_te_tr: jnp.ndarray,
    K_te_te_diag: jnp.ndarray,
    y_tr: jnp.ndarray,
    noise_var_tr: jnp.ndarray,
):
    """GP posterior mean & variance at targets PLUS exact closed-form LOO on training stars."""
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
    """Safely invert a batch of symmetric ``(N, M, M)`` Fisher matrices.

    Returns ``(F_inv, spd_mask)`` where ``spd_mask`` is True for finite matrices
    whose minimum eigenvalue exceeds ``min_eig``.
    """
    M = F.shape[-1]
    finite = np.all(np.isfinite(F), axis=(1, 2))
    eye = np.eye(M, dtype=np.float64)[None, :, :]
    F_clean = np.where(finite[:, None, None], 0.5 * (F + np.swapaxes(F, -1, -2)), eye)
    w, V = np.linalg.eigh(F_clean)
    spd = finite & (w[:, 0] > min_eig)
    w_safe = np.maximum(w, min_eig)
    F_inv = np.einsum("nij,nj,nkj->nik", V, 1.0 / w_safe, V)
    return F_inv, spd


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
):
    """Exact coupled multi-mode Fisher-information GP solve across all N stars & M modes.

    Solves the exact linear-Gaussian posterior when each star ``s`` has an ``(M, M)``
    Schur-complement pixel Fisher matrix ``F_s`` and score ``h_s`` for residual
    ``theta_s - offset_s``:
      ``R_s = (c_noise * F_s^{-1} + diag(floor_var)) / rob_w_s``
      ``y_s = F_s^{-1} h_s + offset_s``
    Handles rank-deficient ``F_s`` cleanly via ridge-stabilized information form.

    Parameters
    ----------
    K_modes : (M, N_tr, N_tr)
        Prior covariance matrix for each of the M modes.
    K_te_modes : (M, N_te, N_tr)
        Cross-covariance between target points and training stars.
    K_te_diag_modes : (M, N_te)
        Prior diagonal variance at target points.
    F_tr : (N_tr, M, M)
        Per-star Schur-complement pixel Fisher matrix.
    h_tr : (N_tr, M)
        Per-star Schur-complement pixel score vector.
    floor_var : (M,)
        Unmodelled per-star scatter variance floor per mode.
    rob_w : (N_tr,)
        Robust IRLS/Huber weights in (0, 1].
    c_noise : float
        Overall noise variance scale factor (fitted or 1.0).
    offset_tr : (N_tr, M), optional
        Base model offset relative to exposure mean (added so GP estimates total
        field relative to exposure mean, avoiding in-sample base overfitting).

    Returns
    -------
    dict with ``pred_mean`` (N_te, M), ``pred_cov`` (N_te, M, M),
    ``loo_resid`` (N_tr, M), ``loo_psf_cov`` (N_tr, M, M).
    """
    M, N_tr, _ = K_modes.shape
    N_te = K_te_modes.shape[1]
    eye_M = jnp.eye(M, dtype=jnp.float64)

    # Regularize tiny/rank-deficient Fisher blocks safely via symmetric eigendecomposition.
    # Supports scalar or per-mode c_noise vector of shape (M,).
    c_vec = jnp.broadcast_to(jnp.asarray(c_noise, dtype=jnp.float64), (M,))
    c_sqrt = jnp.sqrt(jnp.maximum(c_vec, 1e-6))
    F_sym = 0.5 * (F_tr + jnp.swapaxes(F_tr, -1, -2))
    w_f, V_f = jnp.linalg.eigh(F_sym)
    w_safe = jnp.maximum(w_f, 1e-4)
    F_inv_raw = jnp.einsum("nij,nj,nkj->nik", V_f, 1.0 / w_safe, V_f)
    theta_hat = jnp.einsum("nij,nj->ni", F_inv_raw, h_tr)
    if offset_tr is not None:
        theta_hat = theta_hat + offset_tr

    # Scale F_inv by per-mode noise variance multiplier: diag(sqrt(c)) @ F_inv @ diag(sqrt(c))
    F_inv = F_inv_raw * (c_sqrt[None, :, None] * c_sqrt[None, None, :])
    R_blocks = (F_inv + jnp.diag(floor_var)[None, :, :]) / jnp.maximum(rob_w, 1e-4)[:, None, None]

    # Assemble full (N_tr * M, N_tr * M) system and solve via Jacobi-scaled Cholesky.
    C = jnp.zeros((N_tr, M, N_tr, M), dtype=jnp.float64)
    idx_m = jnp.arange(M)
    C = C.at[:, idx_m, :, idx_m].set(K_modes)
    idx_n = jnp.arange(N_tr)
    C = C.at[idx_n, :, idx_n, :].add(R_blocks)
    C_flat = C.reshape(N_tr * M, N_tr * M)

    L_sc, d_sc = _jacobi_cholesky(C_flat)
    y_flat = theta_hat.reshape(N_tr * M)
    alpha_flat = jax.scipy.linalg.cho_solve((L_sc, True), y_flat / d_sc) / d_sc
    alpha = alpha_flat.reshape(N_tr, M)

    pred_mean = jnp.einsum("mtn,nm->tm", K_te_modes, alpha)

    def _target_cov_chunk(K_te_chunk, K_diag_chunk):
        nt = K_te_chunk.shape[1]
        Kt = jnp.zeros((nt, M, N_tr, M), dtype=jnp.float64)
        Kt = Kt.at[:, idx_m, :, idx_m].set(K_te_chunk)
        Kt_flat = Kt.reshape(nt * M, N_tr * M)
        V = jax.scipy.linalg.solve_triangular(L_sc, (Kt_flat / d_sc[None, :]).T, lower=True)
        V_blk = V.reshape(N_tr * M, nt, M)
        red = jnp.einsum("ktm,ktn->tmn", V_blk, V_blk)
        prior_blk = jnp.einsum("mt,mn->tmn", K_diag_chunk, eye_M)
        return prior_blk - red

    if cov_idx is not None:
        pred_cov = _target_cov_chunk(K_te_modes[:, cov_idx, :], K_te_diag_modes[:, cov_idx])
    else:
        pred_cov = _target_cov_chunk(K_te_modes, K_te_diag_modes)

    # Exact closed-form block LOO: Z = L_sc^{-1} D^{-1}, Q = Z^T Z
    L_sc_inv = jax.scipy.linalg.solve_triangular(
        L_sc, jnp.eye(N_tr * M, dtype=jnp.float64), lower=True
    )
    Z_blk = (L_sc_inv / d_sc[None, :]).reshape(N_tr * M, N_tr, M)
    Q_diag = jnp.einsum("knm,knj->nmj", Z_blk, Z_blk)  # (N_tr, M, M)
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
