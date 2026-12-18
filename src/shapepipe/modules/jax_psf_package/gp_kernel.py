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


def gp_marginal_nll(
    K: jnp.ndarray,
    y: jnp.ndarray,
    noise_var: jnp.ndarray,
) -> jnp.ndarray:
    """Exact GP marginal negative log-likelihood for ``y`` ``(N, D)`` and diagonal ``noise_var`` ``(N,)``."""
    N = K.shape[0]
    C = K + jnp.diag(noise_var + 1e-12)
    L = jnp.linalg.cholesky(C)
    alpha = jax.scipy.linalg.cho_solve((L, True), y)
    quad = 0.5 * jnp.sum(y * alpha)
    logdet = y.shape[1] * jnp.sum(jnp.log(jnp.diag(L)))
    return quad + logdet


def gp_predict_and_loo(
    K_tr_tr: jnp.ndarray,
    K_te_tr: jnp.ndarray,
    K_te_te_diag: jnp.ndarray,
    y_tr: jnp.ndarray,
    noise_var_tr: jnp.ndarray,
):
    """GP posterior mean & variance at targets PLUS exact closed-form LOO on training stars.

    Returns dict with:
      ``pred_mean``: (N_te, D)
      ``pred_var``:  (N_te,) posterior variance of the latent PSF field
      ``loo_resid``: (N_tr, D) exact leave-one-out residual (y_tr - mu_LOO)
      ``loo_var``:   (N_tr,) exact LOO predictive variance (including noise_var_tr)
      ``loo_psf_var``: (N_tr,) exact LOO latent PSF variance (loo_var - noise_var_tr)
      ``nll``:       scalar marginal NLL
    """
    N = K_tr_tr.shape[0]
    C = K_tr_tr + jnp.diag(noise_var_tr + 1e-12)
    L = jnp.linalg.cholesky(C)
    alpha = jax.scipy.linalg.cho_solve((L, True), y_tr)
    pred_mean = K_te_tr @ alpha

    # Posterior variance at targets: diag(K_te_te - K_te_tr C^{-1} K_tr_te)
    V = jax.scipy.linalg.solve_triangular(L, K_te_tr.T, lower=True)
    pred_var = jnp.maximum(K_te_te_diag - jnp.sum(V * V, axis=0), 0.0)

    # Exact closed-form LOO: Q = C^{-1} = L^{-T} L^{-1}, diag(Q) = sum((L^{-1})^2, axis=0)
    L_inv = jax.scipy.linalg.solve_triangular(L, jnp.eye(N, dtype=jnp.float64), lower=True)
    q_diag = jnp.sum(L_inv * L_inv, axis=0)
    loo_resid = alpha / q_diag[:, None]
    loo_var = 1.0 / q_diag
    loo_psf_var = jnp.maximum(loo_var - noise_var_tr, 0.0)

    nll = 0.5 * jnp.sum(y_tr * alpha) + y_tr.shape[1] * jnp.sum(jnp.log(jnp.diag(L)))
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
    # For a star with masked core, eigenvalues near 0 get huge variance -> effectively ignored!
    F_sym = 0.5 * (F_tr + jnp.swapaxes(F_tr, -1, -2)) / c_noise
    w_f, V_f = jnp.linalg.eigh(F_sym)
    w_safe = jnp.maximum(w_f, 1e-4)
    F_inv = jnp.einsum("nij,nj,nkj->nik", V_f, 1.0 / w_safe, V_f)
    theta_hat = jnp.einsum("nij,nj->ni", F_inv, h_tr / c_noise)
    if offset_tr is not None:
        theta_hat = theta_hat + offset_tr

    # Per-star observation covariance R_s = (c_noise * F_s^{-1} + diag(floor_var)) / rob_w_s
    R_blocks = (F_inv + jnp.diag(floor_var)[None, :, :]) / jnp.maximum(rob_w, 1e-6)[:, None, None]

    # Assemble full (N_tr * M, N_tr * M) system in star-major order [s0_m0..s0_mM, s1_m0..].
    # K has block (s, t) = diag(K_modes[:, s, t]).
    # Efficiently construct C of shape (N_tr, M, N_tr, M) -> reshape (N_tr*M, N_tr*M).
    C = jnp.zeros((N_tr, M, N_tr, M), dtype=jnp.float64)
    idx_m = jnp.arange(M)
    C = C.at[:, idx_m, :, idx_m].set(K_modes)
    idx_n = jnp.arange(N_tr)
    C = C.at[idx_n, :, idx_n, :].add(R_blocks)
    C_flat = C.reshape(N_tr * M, N_tr * M)

    L = jnp.linalg.cholesky(C_flat)
    y_flat = theta_hat.reshape(N_tr * M)
    alpha_flat = jax.scipy.linalg.cho_solve((L, True), y_flat)
    alpha = alpha_flat.reshape(N_tr, M)

    # Predictions at targets: for mode m, pred[:, m] = K_te_modes[m] @ alpha[:, m]
    pred_mean = jnp.einsum("mtn,nm->tm", K_te_modes, alpha)

    # Posterior covariance at targets (N_te, M, M)
    # Build K_te_flat of shape (N_te, M, N_tr, M) diagonal in M -> solve L V = K_te^T
    # To keep memory light for large N_te, compute mode-block columns via vmap over M:
    # Actually N_te <= 500 typically (reserve stars or 171 grid nodes/CCD), so compute diagonal
    # variance cleanly and full (M, M) cov for N_te <= 1000.
    def _target_cov_chunk(K_te_chunk, K_diag_chunk):
        nt = K_te_chunk.shape[1]
        Kt = jnp.zeros((nt, M, N_tr, M), dtype=jnp.float64)
        Kt = Kt.at[:, idx_m, :, idx_m].set(K_te_chunk)
        Kt_flat = Kt.reshape(nt * M, N_tr * M)
        V = jax.scipy.linalg.solve_triangular(L, Kt_flat.T, lower=True)  # (N_tr*M, nt*M)
        V_blk = V.reshape(N_tr * M, nt, M)
        # For each target t, reduction is V_blk[:, t, :].T @ V_blk[:, t, :] -> (nt, M, M)
        red = jnp.einsum("ktm,ktn->tmn", V_blk, V_blk)
        prior_blk = jnp.einsum("mt,mn->tmn", K_diag_chunk, eye_M)
        return prior_blk - red

    if cov_idx is not None:
        pred_cov = _target_cov_chunk(K_te_modes[:, cov_idx, :], K_te_diag_modes[:, cov_idx])
    else:
        pred_cov = _target_cov_chunk(K_te_modes, K_te_diag_modes)

    # Exact closed-form block LOO: Q = L^{-T} L^{-1}, diagonal M x M blocks Q_ss
    L_inv = jax.scipy.linalg.solve_triangular(
        L, jnp.eye(N_tr * M, dtype=jnp.float64), lower=True
    )
    L_inv_blk = L_inv.reshape(N_tr * M, N_tr, M)
    Q_diag = jnp.einsum("knm,knj->nmj", L_inv_blk, L_inv_blk)  # (N_tr, M, M)
    Q_diag_inv = jnp.linalg.inv(Q_diag)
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
