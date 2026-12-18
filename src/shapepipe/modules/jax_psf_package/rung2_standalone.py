"""RUNG 2: STANDALONE PIXEL-LEVEL & HYBRID OPTICAL+ATMOSPHERIC JAX PSF MODELS.

Zero PSFEx dependency — fits directly to raw 51x51 star vignets across all 40
MegaCam CCDs jointly in float64 JAX:

Architecture 2A (JaxPixelPSF):
  - 0.5-px oversampled (101x101) nonparametric exposure-mean PSF P_0 solved
    across all ~2,400 stars via matrix-free Conjugate Gradient (exact Lanczos-5
    forward/adjoint operators), or native 51x51 exact zero-padded Fourier shift,
  - Exact nonlinear affine shear+dilation warp (g1, g2, ln T) to all orders
    (eliminating 1st-order Taylor error at focal-plane corners),
  - Direct 2D pixel-level brighter-fatter image B_BF solved via matrix-free CG
    across all ~2,400 stars,
  - 7 physical higher-order pixel modes (radial kurtosis rho4, spin-2 M4_1/M4_2,
    coma c1/c2, trefoil t1/t2) + K data-driven weighted PCA pixel modes,
  - Exact Schur-complement pixel Fisher sufficient statistics + 40-CCD
    focal-plane + per-CCD + wind-anisotropic cross-CCD atmospheric GP with
    Empirical-Bayes hyperparameters, Huber IRLS, exact LOO, and Sigma_PSF(x).

Architecture 2B (JaxOpticalPSF):
  - Differentiable physical pupil-plane optical wavefront model (MegaCam 3.58m
    annular pupil, 42% central obscuration, Noll Zernikes Z_4..Z_15 varying as a
    smooth focal-plane polynomial across all 40 CCDs + per-CCD defocus piston
    jump) convolved in Fourier space with an anisotropic Kolmogorov/Moffat
    atmospheric OTF exp(-(k^T Sigma_atm k)^(beta/2)), exact detector pixel sinc,
    and brighter-fatter diffusion kernel,
  - Evaluated both pure (optical+atmosphere only) and hybrid (+ Fisher-optimal
    cross-CCD pixel GP & higher-order residual layer).
"""

from dataclasses import dataclass
from functools import partial
import os
import time
from typing import Optional

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

import jax
import jax.numpy as jnp
import numpy as np
from scipy.optimize import minimize

from shapepipe.modules.jax_psf_package.data import ExposureData
from shapepipe.modules.jax_psf_package.gp_kernel import (
    build_geometry_arrays,
    gp_covariance,
    gp_predict_and_loo,
    gp_predict_coupled_fisher,
    safe_batch_inv,
)
from shapepipe.modules.jax_psf_package.render import (
    _lanczos_kernel,
    _resample_matrix_1d,
    fourier_shift_2d,
    render_lanczos_batch,
    stamp_lie_derivatives,
)
from shapepipe.modules.jax_psf_package.rung1_fisher import (
    STAR_FIELD_SHAPE_PARAMS,
    STAR_FIELD_SIZE_PARAMS,
    _calibrate_empirical_noise,
    _fit_eb_gp_hyper,
    _schur_fisher_and_score_jax,
)

jax.config.update("jax_enable_x64", True)

MEGACAM_PIX_ARCSEC = 0.187
MEGACAM_D_M = 3.58
MEGACAM_OBSC = 0.42
MEGACAM_LAMBDA_M = 640e-9  # r-band effective wavelength
# Optical cutoff D / lambda in cycles per native pixel:
OPTICAL_CUTOFF_CYC_PER_PIX = (MEGACAM_D_M / MEGACAM_LAMBDA_M) * (MEGACAM_PIX_ARCSEC / 206264.806)


@dataclass
class Rung2PixelConfig:
    """Configuration for Architecture 2A: Standalone JaxPixelPSF (no PSFEx)."""

    sampling: float = 0.5          # 0.5 px (101x101) or 1.0 px (51x51 Fourier)
    lanczos_a: int = 5             # Lanczos-5 for 0.5-px grid
    use_fourier_native: bool = False  # if True, use native 51x51 exact zero-padded FFT
    laplacian_reg: float = 5e-4    # gentle smoothness on 0.5-px sub-pixel grid
    outer_reg: float = 5e-2        # gentle damping at r > 20 px
    n_cg_mean: int = 35            # CG iterations for exposure-mean P_0
    n_outer_passes: int = 2        # Gauss-Newton outer passes (re-linearize around nonlinear warp)
    use_phys_modes: bool = True    # 7 physical higher-order modes (rho4, M4, coma, trefoil)
    n_pca_modes: int = 4           # additional data-driven weighted PCA pixel modes
    use_bf_pixel: bool = True      # direct 2D pixel brighter-fatter stamp + moment BF
    kernel: str = "aniso_matern32" # cross-CCD atmospheric GP kernel
    fit_gp_hyper: bool = True      # Empirical-Bayes per-exposure GP hyperparameters
    coupled_fisher: bool = True
    n_irls: int = 2
    huber_z: float = 3.5
    shape_floor: float = 0.0020
    size_floor: float = 0.0100
    higher_floor: float = 0.008
    aperture_radius: float = 18.0
    eval_bf_at_star_flux: bool = True


@dataclass
class Rung2OpticalConfig:
    """Configuration for Architecture 2B: Physical WaveDiff Optical + Atmospheric JAX PSF."""

    pupil_n: int = 64              # pupil FFT grid size
    pupil_radius_px: float = 18.0  # pupil radius in grid pixels (zero-pad > 3.5x -> zero alias)
    otf_grid_n: int = 128          # 0.5-px oversampled image grid (covers 64 native px)
    fp_zernike_deg: int = 2        # degree of focal-plane polynomial for Zernikes Z_4..Z_11
    n_zernikes: int = 8            # Z_4..Z_11 (defocus, astig x2, coma x2, trefoil x2, spherical)
    per_ccd_defocus: bool = True   # allow per-CCD focus-height piston jump in Z_4
    maxiter_opt: int = 45          # L-BFGS iterations for joint optical + atmosphere fit
    add_pixel_gp: bool = True      # hybrid mode: add Fisher-optimal cross-CCD pixel GP on top
    add_higher_modes: bool = True  # in hybrid mode, also add physical + PCA pixel residual modes
    n_pca_modes: int = 4
    use_bf: bool = True
    kernel: str = "aniso_matern32"
    fit_gp_hyper: bool = True
    eval_bf_at_star_flux: bool = True


# =============================================================================
# Core 2D Affine-Warped Lanczos-5 Renderer & Matrix-Free CG Mean/BF Solvers
# =============================================================================

@partial(jax.jit, static_argnums=(5, 6, 7))
def render_warped_lanczos_batch(
    P_mod: jnp.ndarray,
    g1: jnp.ndarray,
    g2: jnp.ndarray,
    dlnT: jnp.ndarray,
    offsets: jnp.ndarray,
    sampling: float = 0.5,
    n_native: int = 51,
    a: int = 5,
) -> jnp.ndarray:
    """Render a centred oversampled model ``P_mod`` ``(n_mod, n_mod)`` onto native
    ``(N, n_native, n_native)`` stamps with EXACT nonlinear shear ``(g1, g2)``,
    dilation ``exp(dlnT/2)``, and sub-pixel shift ``offsets`` ``(N, 2)``.
    """
    n_mod = P_mod.shape[-1]
    c_mod = float(n_mod // 2)
    c_nat = float(n_native // 2)
    yy, xx = jnp.mgrid[:n_native, :n_native]
    rx0 = xx.astype(jnp.float64) - c_nat
    ry0 = yy.astype(jnp.float64) - c_nat
    taps = jnp.arange(-a + 1, a + 1, dtype=jnp.float64)  # length 2a (e.g. 10 for a=5)

    def _one(g1_i, g2_i, dlnT_i, off_i):
        rx = rx0 - off_i[0]
        ry = ry0 - off_i[1]
        g2_sq = jnp.minimum(g1_i * g1_i + g2_i * g2_i, 0.25)
        scale = jnp.exp(-0.5 * dlnT_i) / jnp.sqrt(1.0 - g2_sq)
        ux = scale * ((1.0 - g1_i) * rx - g2_i * ry)
        uy = scale * (-g2_i * rx + (1.0 + g1_i) * ry)
        mx = c_mod + ux / sampling
        my = c_mod + uy / sampling

        ix0 = jnp.floor(mx).astype(jnp.int32)
        iy0 = jnp.floor(my).astype(jnp.int32)
        fx = mx - ix0
        fy = my - iy0

        wx = _lanczos_kernel(fx[:, :, None] - taps[None, None, :], a=a)
        wy = _lanczos_kernel(fy[:, :, None] - taps[None, None, :], a=a)
        wx = wx / jnp.maximum(jnp.sum(wx, axis=-1, keepdims=True), 1e-30)
        wy = wy / jnp.maximum(jnp.sum(wy, axis=-1, keepdims=True), 1e-30)

        ix_idx = ix0[:, :, None] + taps.astype(jnp.int32)[None, None, :]
        iy_idx = iy0[:, :, None] + taps.astype(jnp.int32)[None, None, :]
        in_x = (ix_idx >= 0) & (ix_idx < n_mod)
        in_y = (iy_idx >= 0) & (iy_idx < n_mod)
        ix_c = jnp.clip(ix_idx, 0, n_mod - 1)
        iy_c = jnp.clip(iy_idx, 0, n_mod - 1)

        # Gather (n_nat, n_nat, 2a, 2a) via vectorized indexing
        vals = P_mod[iy_c[:, :, :, None], ix_c[:, :, None, :]]
        valid_tap = in_y[:, :, :, None] & in_x[:, :, None, :]
        vals = jnp.where(valid_tap, vals, 0.0)
        out = jnp.einsum("hwij,hwi,hwj->hw", vals, wy, wx)
        return out * jnp.exp(-dlnT_i)

    return jax.vmap(_one)(g1, g2, dlnT, offsets)


@partial(jax.jit, static_argnums=(6, 7, 8, 9))
def _solve_weighted_pixel_image_cg(
    residuals: jnp.ndarray,
    weights: jnp.ndarray,
    scales: jnp.ndarray,
    offsets: jnp.ndarray,
    lap_reg: float,
    outer_reg: float,
    n_mod: int,
    sampling: float,
    a: int,
    maxiter: int,
) -> jnp.ndarray:
    """Solve min_P 0.5 sum_s ||w_s^{1/2} (res_s - scales_s * R_s P)||^2 + reg(P)
    on the oversampled (n_mod, n_mod) grid via matrix-free Conjugate Gradient.
    """
    n_nat = residuals.shape[-1]

    # Precompute separable 1D resampling matrices kx, ky for all N stars: (N, n_nat, n_mod)
    kx = jax.vmap(lambda dx: _resample_matrix_1d(n_mod, n_nat, sampling, dx, a=a))(offsets[:, 0])
    ky = jax.vmap(lambda dy: _resample_matrix_1d(n_mod, n_nat, sampling, dy, a=a))(offsets[:, 1])

    # Precompute outer radial damping weight on model grid (only outside r > 18 native px)
    yy, xx = jnp.mgrid[:n_mod, :n_mod]
    rr_nat = jnp.hypot(xx - n_mod // 2, yy - n_mod // 2) * sampling
    outer_w = jnp.where(rr_nat > 18.0, ((rr_nat - 18.0) / 5.0) ** 2, 0.0)

    # Normalize weights by median total information so reg hyperparameters are dimensionless
    eff_w = weights * (scales[:, None, None] ** 2)
    info_scale = jnp.maximum(jnp.sum(eff_w) / (n_nat * n_nat), 1.0)
    lam_lap = lap_reg * info_scale
    lam_out = outer_reg * info_scale

    # RHS b = sum_s R_s^T (w_s * scales_s * res_s)
    rhs_nat = weights * scales[:, None, None] * residuals
    b = jnp.einsum("nij,njk,nkl->il", jnp.swapaxes(ky, -1, -2), rhs_nat, kx)

    def _laplacian(P):
        up = jnp.pad(P[:-1, :], ((1, 0), (0, 0)), mode="edge")
        dn = jnp.pad(P[1:, :], ((0, 1), (0, 0)), mode="edge")
        lf = jnp.pad(P[:, :-1], ((0, 0), (1, 0)), mode="edge")
        rt = jnp.pad(P[:, 1:], ((0, 0), (0, 1)), mode="edge")
        return 4.0 * P - up - dn - lf - rt

    def _matvec(P):
        # Forward: R_s P = ky @ P @ kx^T
        fwd = jnp.einsum("nij,jk,nlk->nil", ky, P, kx)
        wf = eff_w * fwd
        # Adjoint: sum_s ky^T @ wf @ kx
        adj = jnp.einsum("nji,njk,nkl->il", ky, wf, kx)
        # Biharmonic (L^T L) smoothness + outer damping + tiny ridge
        lap = _laplacian(P)
        return adj + lam_lap * _laplacian(lap) + lam_out * outer_w * P + 1e-8 * info_scale * P

    P_sol, _ = jax.scipy.sparse.linalg.cg(_matvec, b, maxiter=maxiter, tol=1e-6)
    return P_sol


def _initial_mean_psf(exp: ExposureData, tr_sel: np.ndarray, sampling: float, n_mod: int, a: int) -> np.ndarray:
    """Robust median-stacked initial exposure-mean PSF on the oversampled grid (no PSFEx!)."""
    n_nat = exp.stamp_size
    yy, xx = np.mgrid[:n_nat, :n_nat]
    core = np.hypot(xx - n_nat // 2, yy - n_nat // 2) < 10.0
    v_tr = exp.vignets[tr_sel]
    m_tr = exp.masks[tr_sel]
    # Use clean core sum as initial flux
    f0 = np.sum(v_tr * m_tr * core[None], axis=(1, 2))
    good = (f0 > 500.0) & (exp.snr[tr_sel] > 30.0)
    if good.sum() < 20:
        good = f0 > 100.0
    normed = (v_tr[good] * m_tr[good]) / f0[good, None, None]
    shifted = np.asarray(
        fourier_shift_2d(jnp.asarray(normed), 12, jnp.asarray(-exp.offsets_fp[tr_sel][good]))
    )
    med_nat = np.median(shifted, axis=0)
    med_nat = np.maximum(med_nat, 0.0)
    med_nat /= max(float(med_nat.sum()), 1e-12)
    if sampling == 1.0 and n_mod == n_nat:
        return med_nat
    # Upsample onto oversampled model grid and normalize so native-rendered sum == 1
    up = np.array(
        render_lanczos_batch(
            jnp.asarray(med_nat)[None], jnp.zeros((1, 2)), 1.0 / sampling, n_mod, a
        )[0],
        dtype=np.float64,
        copy=True,
    )
    up = np.maximum(up, 0.0)
    ren_nat = np.asarray(
        render_lanczos_batch(jnp.asarray(up)[None], jnp.zeros((1, 2)), sampling, n_nat, a)[0]
    )
    up /= max(float(ren_nat.sum()), 1e-12)
    return up


def _build_phys7_modes_oversampled(P0: np.ndarray, sampling: float) -> np.ndarray:
    """7 physical higher-order pixel templates on oversampled grid (strictly orthogonal to
    [P0, d/dx, d/dy, d/dg1, d/dg2, d/dlnT]):
      rho4, M4_1, M4_2, coma_x, coma_y, trefoil_1, trefoil_2.
    """
    n_mod = P0.shape[-1]
    yy, xx = np.mgrid[:n_mod, :n_mod]
    x = (xx - n_mod // 2) * sampling
    y = (yy - n_mod // 2) * sampling
    r2 = x * x + y * y
    w = np.maximum(P0, 0.0) * (r2 < 100.0)
    sig2 = max(float(np.sum(w * r2) / max(np.sum(w), 1e-12)) / 2.0, 1.0)
    u = x / np.sqrt(sig2)
    v = y / np.sqrt(sig2)
    rho2 = u * u + v * v
    env = P0 * np.exp(-0.02 * rho2)

    raw = np.stack([
        (rho2 * rho2) * env,
        (u**4 - v**4) * env,
        2.0 * (u**3 * v + u * v**3) * env,
        (rho2 * u) * env,
        (rho2 * v) * env,
        (u**3 - 3.0 * u * v * v) * env,
        (3.0 * u * u * v - v**3) * env,
    ], axis=0)

    d_dx, d_dy, d_g1, d_g2, d_T = stamp_lie_derivatives(
        jnp.asarray(P0), jnp.zeros((2,), dtype=jnp.float64)
    )
    base6 = np.stack([
        P0, np.asarray(d_dx), np.asarray(d_dy),
        np.asarray(d_g1), np.asarray(d_g2), np.asarray(d_T),
    ], axis=0).reshape(6, -1)
    Q_base, _ = np.linalg.qr(base6.T)
    g1_norm = float(np.linalg.norm(np.asarray(d_g1)))

    out = []
    for k in range(raw.shape[0]):
        vec = raw[k].ravel()
        vec = vec - Q_base @ (Q_base.T @ vec)
        for prev in out:
            p = prev.ravel()
            vec = vec - (np.dot(vec, p) / max(np.dot(p, p), 1e-30)) * p
        nrm = float(np.linalg.norm(vec))
        if nrm > 1e-12:
            vec *= g1_norm / nrm
        out.append(vec.reshape(n_mod, n_mod))
    return np.stack(out, axis=0)


@partial(jax.jit, static_argnums=(10, 11, 12))
def _refine_centroids_warped_jax(
    vignets: jnp.ndarray,
    masks: jnp.ndarray,
    P_mod: jnp.ndarray,
    g1: jnp.ndarray,
    g2: jnp.ndarray,
    dlnT: jnp.ndarray,
    offsets_init: jnp.ndarray,
    sky_var: jnp.ndarray,
    inv_gain_eff: float,
    c_sys: float,
    sampling: float,
    a: int = 5,
    n_iters: int = 2,
):
    """Gauss-Newton refinement of (f_s, dx_s, dy_s) against nonlinearly warped P_mod."""
    n_nat = vignets.shape[-1]
    yy, xx = jnp.mgrid[:n_nat, :n_nat]
    ap = (jnp.hypot(xx - n_nat // 2, yy - n_nat // 2) <= 18.0).astype(jnp.float64)
    m_ap = masks.astype(jnp.float64) * ap[None, :, :]

    def _step(offsets, _):
        s0 = render_warped_lanczos_batch(P_mod, g1, g2, dlnT, offsets, sampling, n_nat, a)
        dS_ddx, dS_ddy, _, _, _ = stamp_lie_derivatives(s0, offsets)
        f0 = jnp.maximum(
            jnp.sum(m_ap * vignets * s0, axis=(1, 2))
            / jnp.maximum(jnp.sum(m_ap * s0 * s0, axis=(1, 2)), 1e-12),
            1.0,
        )
        mod_pos = jnp.maximum(f0[:, None, None] * s0, 0.0)
        var = sky_var[:, None, None] + mod_pos * inv_gain_eff + (c_sys * mod_pos) ** 2
        w = m_ap / var
        U = jnp.stack([s0, dS_ddx, dS_ddy], axis=-1).reshape(vignets.shape[0], -1, 3)
        wf = w.reshape(vignets.shape[0], -1)
        vf = vignets.reshape(vignets.shape[0], -1)
        Uw = U * wf[:, :, None]
        A = jnp.einsum("npi,npj->nij", U, Uw) + 1e-10 * jnp.eye(3)[None, :, :]
        b = jnp.einsum("npi,np->ni", Uw, vf)
        sol = jnp.linalg.solve(A, b[..., None])[..., 0]
        f_new = jnp.maximum(sol[:, 0], 1.0)
        ddx = jnp.clip(sol[:, 1] / f_new, -0.35, 0.35)
        ddy = jnp.clip(sol[:, 2] / f_new, -0.35, 0.35)
        return offsets + jnp.stack([ddx, ddy], axis=-1), None

    offsets_opt, _ = jax.lax.scan(_step, offsets_init, None, length=n_iters)
    s0 = render_warped_lanczos_batch(P_mod, g1, g2, dlnT, offsets_opt, sampling, n_nat, a)
    f0 = jnp.maximum(
        jnp.sum(m_ap * vignets * s0, axis=(1, 2))
        / jnp.maximum(jnp.sum(m_ap * s0 * s0, axis=(1, 2)), 1e-12),
        1.0,
    )
    mod_pos = jnp.maximum(f0[:, None, None] * s0, 0.0)
    var = sky_var[:, None, None] + mod_pos * inv_gain_eff + (c_sys * mod_pos) ** 2
    w = m_ap / var
    f_hat = jnp.maximum(
        jnp.sum(w * vignets * s0, axis=(1, 2))
        / jnp.maximum(jnp.sum(w * s0 * s0, axis=(1, 2)), 1e-12),
        1.0,
    )
    mod_pos = jnp.maximum(f_hat[:, None, None] * s0, 0.0)
    var = sky_var[:, None, None] + mod_pos * inv_gain_eff + (c_sys * mod_pos) ** 2
    return offsets_opt, f_hat, s0, var


def fit_rung2_pixel_exposure(exp: ExposureData, cfg: Rung2PixelConfig) -> dict:
    """Fit Architecture 2A (standalone JaxPixelPSF, ZERO PSFEx dependency) on one exposure."""
    t0 = time.time()
    n_nat = exp.stamp_size
    sampling = 1.0 if cfg.use_fourier_native else float(cfg.sampling)
    n_mod = n_nat if cfg.use_fourier_native else int(round((n_nat - 1) / sampling)) + 1
    a = int(cfg.lanczos_a)

    tr_base = (~exp.reserve) & exp.acc & (exp.mag > 18.0) & (exp.mag < 22.5) & (exp.snr > 10.0)
    te_idx = np.flatnonzero(exp.reserve)

    vig_j = jnp.asarray(exp.vignets, dtype=jnp.float64)
    msk_j = jnp.asarray(exp.masks, dtype=jnp.bool_)
    sky_var_j = jnp.asarray(exp.sky_std**2, dtype=jnp.float64)
    off_j = jnp.asarray(exp.offsets_fp, dtype=jnp.float64)

    # Step 1: Robust initial exposure-mean PSF P0 directly from raw training vignets
    P0 = jnp.asarray(_initial_mean_psf(exp, tr_base, sampling, n_mod, a), dtype=jnp.float64)
    inv_g_eff = 1.0 / float(np.median(exp.gain))
    c_sys = 0.008

    # Initial flux & centroid refinement against P0
    zeros_N = jnp.zeros((exp.n_stars,), dtype=jnp.float64)
    offsets_opt, f_hat, s0, var = _refine_centroids_warped_jax(
        vig_j, msk_j, P0, zeros_N, zeros_N, zeros_N, off_j, sky_var_j,
        inv_g_eff, c_sys, sampling, a, 2,
    )
    inv_g_eff, c_sys = _calibrate_empirical_noise(
        exp.vignets, exp.masks, np.asarray(s0), np.asarray(f_hat),
        exp.sky_std, exp.gain, tr_base,
    )

    # Solve exact exposure-mean PSF P0 on oversampled grid via matrix-free CG
    yy, xx = np.mgrid[:n_nat, :n_nat]
    ap_mask = (np.hypot(xx - n_nat // 2, yy - n_nat // 2) <= 22.0)
    tr_init_idx = np.flatnonzero(tr_base & (np.asarray(f_hat) > 100.0))
    w_cg = (msk_j[tr_init_idx].astype(jnp.float64) * jnp.asarray(ap_mask)[None]) / var[tr_init_idx]
    # Clip extreme outlier stars before P0 solve
    r2_init = np.mean(
        ((exp.vignets[tr_init_idx] - np.asarray(f_hat[tr_init_idx])[:, None, None] * np.asarray(s0[tr_init_idx])) ** 2)
        / np.asarray(var[tr_init_idx]),
        axis=(1, 2),
    )
    clean_cg = r2_init < np.percentile(r2_init, 92)
    cg_idx = tr_init_idx[clean_cg]
    P0 = _solve_weighted_pixel_image_cg(
        vig_j[cg_idx],
        (msk_j[cg_idx].astype(jnp.float64) * jnp.asarray(ap_mask)[None]) / var[cg_idx],
        f_hat[cg_idx],
        offsets_opt[cg_idx],
        cfg.laplacian_reg,
        cfg.outer_reg,
        n_mod,
        sampling,
        a,
        cfg.n_cg_mean,
    )
    # Normalize P0 so native-rendered centred stamp integrates to 1
    p0_nat_sum = float(jnp.sum(render_lanczos_batch(P0[None], jnp.zeros((1, 2)), sampling, n_nat, a)))
    P0 = P0 / max(p0_nat_sum, 1e-12)

    # Step 2: Outer Gauss-Newton loop: fit nonlinear (g1, g2, dlnT) 40-CCD GP + refine P0!
    geom_all = build_geometry_arrays(exp.fx, exp.fy, exp.u_fp, exp.v_fp, exp.ccd, exp.xa, exp.ya)
    geom_all_j = {k: jnp.asarray(v) for k, v in geom_all.items()}
    k_base = cfg.kernel.replace("aniso_", "")
    aniso = cfg.kernel.startswith("aniso_")

    pred_g1 = np.zeros(exp.n_stars, dtype=np.float64)
    pred_g2 = np.zeros(exp.n_stars, dtype=np.float64)
    pred_dlnT = np.zeros(exp.n_stars, dtype=np.float64)
    bf_slopes_3 = np.zeros(3, dtype=np.float64)
    p_shape = STAR_FIELD_SHAPE_PARAMS.copy()
    p_size = STAR_FIELD_SIZE_PARAMS.copy()

    for outer in range(max(1, cfg.n_outer_passes)):
        offsets_opt, f_hat, s0, var = _refine_centroids_warped_jax(
            vig_j, msk_j, P0,
            jnp.asarray(pred_g1), jnp.asarray(pred_g2), jnp.asarray(pred_dlnT),
            offsets_opt, sky_var_j, inv_g_eff, c_sys, sampling, a, 2 if outer == 0 else 1,
        )
        if outer == 1:
            inv_g_eff, c_sys = _calibrate_empirical_noise(
                exp.vignets, exp.masks, np.asarray(s0), np.asarray(f_hat),
                exp.sky_std, exp.gain, tr_base,
            )

        # Compute exact Schur-complement Fisher (F3, h3) around current nonlinear warped stamp s0!
        _, _, dg1, dg2, dlnT = stamp_lie_derivatives(s0, offsets_opt)
        basis_3 = jnp.stack([dg1, dg2, dlnT], axis=1)
        F3, h3, chi2_core = _schur_fisher_and_score_jax(
            vig_j, msk_j, s0, f_hat, var, basis_3, offsets_opt, False, float(cfg.aperture_radius),
        )
        F3_np = np.asarray(F3)
        h3_np = np.asarray(h3)
        chi2_np = np.asarray(chi2_core)
        f_hat_np = np.asarray(f_hat)

        F3_inv, f3_spd = safe_batch_inv(F3_np, min_eig=1e-4)
        F3_inv_diag = np.diagonal(F3_inv, axis1=1, axis2=2)
        dtheta3_mle = np.einsum("nij,nj->ni", F3_inv, h3_np)
        cur_theta3 = np.column_stack([pred_g1, pred_g2, pred_dlnT])
        tot_theta3_mle = cur_theta3 + dtheta3_mle

        tr_ok = (
            tr_base
            & f3_spd
            & np.isfinite(chi2_np)
            & (chi2_np < 15.0)
            & (f_hat_np > 100.0)
            & np.all(np.isfinite(tot_theta3_mle), axis=1)
            & (np.abs(dtheta3_mle[:, 0]) < 0.12)
            & (np.abs(dtheta3_mle[:, 1]) < 0.12)
            & (np.abs(dtheta3_mle[:, 2]) < 0.40)
        )
        tr_idx = np.flatnonzero(tr_ok)
        geom_tr = {k: jnp.asarray(v[tr_idx]) for k, v in geom_all.items()}

        peak_scale = float(np.max(np.asarray(s0[tr_idx]).mean(axis=0)))
        peak_flux = f_hat_np * peak_scale
        peak_ref = float(np.median(peak_flux[tr_idx]))
        x_bf_all = (peak_flux - peak_ref) / 10000.0
        x_bf_zero = (0.0 - peak_ref) / 10000.0

        var_g_tr = 0.5 * (F3_inv_diag[tr_idx, 0] + F3_inv_diag[tr_idx, 1]) + cfg.shape_floor**2
        var_t_tr = F3_inv_diag[tr_idx, 2] + cfg.size_floor**2

        if cfg.fit_gp_hyper and outer == cfg.n_outer_passes - 1:
            y_eb = tot_theta3_mle[tr_idx] - (x_bf_all[tr_idx, None] * bf_slopes_3[None, :] if cfg.use_bf_pixel else 0.0)
            p_shape = _fit_eb_gp_hyper(
                geom_tr, jnp.asarray(y_eb[:, :2]), jnp.asarray(var_g_tr),
                p_shape, kernel=cfg.kernel, aniso=aniso, include_poly=True,
            )
            p_size = _fit_eb_gp_hyper(
                geom_tr, jnp.asarray(y_eb[:, 2:3] - np.mean(y_eb[:, 2:3])), jnp.asarray(var_t_tr),
                p_size, kernel=cfg.kernel, aniso=aniso, include_poly=True,
            )

        K_g_tr = gp_covariance(geom_tr, geom_tr, jnp.asarray(p_shape), kernel=k_base, include_poly=True)
        K_t_tr = gp_covariance(geom_tr, geom_tr, jnp.asarray(p_size), kernel=k_base, include_poly=True)
        K_g_all = gp_covariance(geom_all_j, geom_tr, jnp.asarray(p_shape), kernel=k_base, include_poly=True)
        K_t_all = gp_covariance(geom_all_j, geom_tr, jnp.asarray(p_size), kernel=k_base, include_poly=True)

        def _diag_k(geom, p):
            c, l, q, amp = np.exp(p[:4])
            rms2 = np.array([c**2, l**2, l**2, q**2, q**2, q**2])
            return np.sum(geom["poly"] ** 2, axis=1) + np.sum((geom["modes"] ** 2) * rms2[None, :], axis=1) + amp**2

        K_modes_3 = jnp.stack([K_g_tr, K_g_tr, K_t_tr], axis=0)
        K_te_3 = jnp.stack([K_g_all, K_g_all, K_t_all], axis=0)
        K_diag_3 = jnp.stack([jnp.asarray(_diag_k(geom_all, p_shape)),
                              jnp.asarray(_diag_k(geom_all, p_shape)),
                              jnp.asarray(_diag_k(geom_all, p_size))], axis=0)
        floor_3 = jnp.array([cfg.shape_floor**2, cfg.shape_floor**2, cfg.size_floor**2])
        chi2_w = jnp.minimum(1.0, 3.0 / jnp.maximum(jnp.asarray(chi2_np[tr_idx]), 1.0))
        rob_w = chi2_w

        n_irls = cfg.n_irls if outer == cfg.n_outer_passes - 1 else 1
        for _irls in range(n_irls):
            h3_adj = h3[tr_idx]
            if cfg.use_bf_pixel:
                bf_shift = jnp.asarray(x_bf_all[tr_idx, None] * bf_slopes_3[None, :])
                h3_adj = h3_adj - jnp.einsum("nij,nj->ni", F3[tr_idx], bf_shift)
            gp3 = gp_predict_coupled_fisher(
                K_modes_3, K_te_3, K_diag_3,
                F3[tr_idx], h3_adj, floor_3, rob_w,
                c_noise=1.0, offset_tr=jnp.asarray(cur_theta3[tr_idx]),
                cov_idx=jnp.asarray(te_idx),
            )
            loo_res = np.asarray(gp3["loo_resid"])
            loo_var_tot = np.asarray(gp3["loo_psf_cov"] + gp3["R_blocks"])
            loo_tot_inv, _ = safe_batch_inv(loo_var_tot, min_eig=1e-12)
            z2 = np.einsum("ni,nij,nj->n", loo_res, loo_tot_inv, loo_res)
            z = np.sqrt(np.maximum(z2 / 3.0, 1e-12))
            rob_w = jnp.asarray(np.minimum(1.0, cfg.huber_z / np.maximum(z, 1e-6))) * chi2_w

            if cfg.use_bf_pixel:
                res_for_bf = loo_res + x_bf_all[tr_idx, None] * bf_slopes_3[None, :]
                rw = np.asarray(rob_w)
                xb = x_bf_all[tr_idx]
                for m_i, v_m in ((0, var_g_tr), (1, var_g_tr), (2, var_t_tr)):
                    w_m = rw / v_m
                    xb_bar = np.average(xb, weights=w_m)
                    r_bar = np.average(res_for_bf[:, m_i], weights=w_m)
                    bf_slopes_3[m_i] = float(
                        np.sum(w_m * (xb - xb_bar) * (res_for_bf[:, m_i] - r_bar))
                        / np.maximum(np.sum(w_m * (xb - xb_bar) ** 2), 1e-12)
                    )

        pred3_spatial = np.asarray(gp3["pred_mean"])
        # Keep P0 centered in mean (g1, g2, dlnT) after Pass 0, and refine P0 from unwarped residuals!
        pred_g1 = pred3_spatial[:, 0]
        pred_g2 = pred3_spatial[:, 1]
        pred_dlnT = pred3_spatial[:, 2]
        if cfg.use_bf_pixel and outer == 0:
            # Apply BF during Pass 0 -> Pass 1 so P0 residual is BF-free!
            pass_g1 = pred_g1 + x_bf_all * bf_slopes_3[0]
            pass_g2 = pred_g2 + x_bf_all * bf_slopes_3[1]
            pass_dlnT = pred_dlnT + x_bf_all * bf_slopes_3[2]
        else:
            pass_g1, pass_g2, pass_dlnT = pred_g1, pred_g2, pred_dlnT

        if outer == 0 and cfg.n_outer_passes > 1:
            # Refine P0 by solving CG on the residual (I - f * S_warped) -> removes the slight
            # smearing of P0 caused by averaging stars of different sizes/ellipticities!
            s_cur = render_warped_lanczos_batch(
                P0, jnp.asarray(pass_g1), jnp.asarray(pass_g2), jnp.asarray(pass_dlnT),
                offsets_opt, sampling, n_nat, a,
            )
            res_p0 = vig_j[tr_idx] - f_hat[tr_idx, None, None] * s_cur[tr_idx]
            w_p0 = (msk_j[tr_idx].astype(jnp.float64) * jnp.asarray(ap_mask)[None] * rob_w[:, None, None]) / var[tr_idx]
            dP0 = _solve_weighted_pixel_image_cg(
                res_p0, w_p0, f_hat[tr_idx], offsets_opt[tr_idx],
                cfg.laplacian_reg * 2.0, cfg.outer_reg, n_mod, sampling, a, 25,
            )
            P0 = P0 + dP0
            p0_nat_sum = float(jnp.sum(render_lanczos_batch(P0[None], jnp.zeros((1, 2)), sampling, n_nat, a)))
            P0 = P0 / max(p0_nat_sum, 1e-12)

    # Evaluate final warped base stamps at original offsets_fp
    x_eval = x_bf_all if cfg.eval_bf_at_star_flux else np.full_like(x_bf_all, x_bf_zero)
    g1_fin = pred_g1 + (x_eval * bf_slopes_3[0] if cfg.use_bf_pixel else 0.0)
    g2_fin = pred_g2 + (x_eval * bf_slopes_3[1] if cfg.use_bf_pixel else 0.0)
    dlnT_fin = pred_dlnT + (x_eval * bf_slopes_3[2] if cfg.use_bf_pixel else 0.0)

    # Stamps at converged offsets_opt (for higher-order residual extraction)
    s_base_opt = render_warped_lanczos_batch(
        P0, jnp.asarray(pred_g1 + (x_bf_all * bf_slopes_3[0] if cfg.use_bf_pixel else 0.0)),
        jnp.asarray(pred_g2 + (x_bf_all * bf_slopes_3[1] if cfg.use_bf_pixel else 0.0)),
        jnp.asarray(pred_dlnT + (x_bf_all * bf_slopes_3[2] if cfg.use_bf_pixel else 0.0)),
        offsets_opt, sampling, n_nat, a,
    )
    # Stamps at original offsets_fp (for exact reserve-star evaluation!)
    pred_native_fp = np.asarray(
        render_warped_lanczos_batch(
            P0, jnp.asarray(g1_fin), jnp.asarray(g2_fin), jnp.asarray(dlnT_fin),
            off_j, sampling, n_nat, a,
        )
    )

    # Step 3: Direct 2D pixel brighter-fatter residual stamp B_BF (captures kurtosis/wing BF!)
    B_bf_mod = None
    if cfg.use_bf_pixel:
        res_bf = vig_j[tr_idx] - f_hat[tr_idx, None, None] * s_base_opt[tr_idx]
        w_bf_cg = (msk_j[tr_idx].astype(jnp.float64) * jnp.asarray(ap_mask)[None] * rob_w[:, None, None]) / var[tr_idx]
        scales_bf = f_hat[tr_idx] * jnp.asarray(x_bf_all[tr_idx])
        B_bf_mod = _solve_weighted_pixel_image_cg(
            res_bf, w_bf_cg, scales_bf, offsets_opt[tr_idx],
            cfg.laplacian_reg * 10.0, cfg.outer_reg * 5.0, n_mod, sampling, a, 20,
        )
        # Zero-sum so BF stamp strictly preserves flux
        bf_nat_ref = render_lanczos_batch(B_bf_mod[None], jnp.zeros((1, 2)), sampling, n_nat, a)[0]
        # Render BF residual at offsets_opt and offsets_fp
        bf_nat_opt = render_lanczos_batch(
            jnp.broadcast_to(B_bf_mod[None], (exp.n_stars, n_mod, n_mod)),
            offsets_opt, sampling, n_nat, a,
        )
        bf_nat_fp = np.asarray(
            render_lanczos_batch(
                jnp.broadcast_to(B_bf_mod[None], (exp.n_stars, n_mod, n_mod)),
                off_j, sampling, n_nat, a,
            )
        )
        s_base_opt = s_base_opt + jnp.asarray(x_bf_all)[:, None, None] * bf_nat_opt
        pred_native_fp = pred_native_fp + x_eval[:, None, None] * bf_nat_fp

    # Step 4: Higher-order pixel modes (7 physical + K PCA) with EB cross-CCD GP!
    extra_mod_list = []
    P0_np = np.asarray(P0)
    if cfg.use_phys_modes:
        extra_mod_list.append(_build_phys7_modes_oversampled(P0_np, sampling))
    if cfg.n_pca_modes > 0:
        from shapepipe.modules.jax_psf_package.rung1_fisher import _extract_pca_higher_modes
        extra_nat = None
        if extra_mod_list:
            extra_nat = np.asarray(
                render_lanczos_batch(
                    jnp.asarray(extra_mod_list[0]),
                    jnp.zeros((len(extra_mod_list[0]), 2)), sampling, n_nat, a,
                )
            )
        pca_mod = _extract_pca_higher_modes(
            exp.vignets, exp.masks, np.asarray(s_base_opt), f_hat_np, np.asarray(var),
            np.asarray(offsets_opt), tr_ok, P0_np, sampling,
            cfg.n_pca_modes, extra_ortho_native=extra_nat,
        )
        extra_mod_list.append(pca_mod)

    if extra_mod_list:
        hi_mod = np.concatenate(extra_mod_list, axis=0)
        K_hi = hi_mod.shape[0]
        hi_nat_opt = jnp.stack([
            render_lanczos_batch(
                jnp.broadcast_to(jnp.asarray(hi_mod[k])[None], (exp.n_stars, n_mod, n_mod)),
                offsets_opt, sampling, n_nat, a,
            )
            for k in range(K_hi)
        ], axis=1)
        _, _, dg1_a, dg2_a, dlnT_a = stamp_lie_derivatives(s_base_opt, offsets_opt)
        full_basis = jnp.concatenate([jnp.stack([dg1_a, dg2_a, dlnT_a], axis=1), hi_nat_opt], axis=1)
        F_full, h_full, _ = _schur_fisher_and_score_jax(
            vig_j, msk_j, s_base_opt, f_hat, var, full_basis, offsets_opt, False, float(cfg.aperture_radius),
        )
        F_aa = F_full[:, :3, :3] + 1e-8 * jnp.eye(3)[None]
        F_ab = F_full[:, :3, 3:]
        F_bb = F_full[:, 3:, 3:]
        X_ab = jnp.linalg.solve(F_aa, F_ab)
        u_a = jnp.linalg.solve(F_aa, h_full[:, :3, None])[..., 0]
        F_hi = np.asarray(F_bb - jnp.einsum("nki,nkj->nij", F_ab, X_ab))[tr_idx]
        h_hi = np.asarray(h_full[:, 3:] - jnp.einsum("nki,nk->ni", F_ab, u_a))[tr_idx]

        F_hi_inv, _ = safe_batch_inv(F_hi, min_eig=1e-4)
        c_hi_mle = np.einsum("nij,nj->ni", F_hi_inv, h_hi)
        var_hi_diag = np.diagonal(F_hi_inv, axis1=1, axis2=2) + cfg.higher_floor**2
        rw_np = np.asarray(rob_w)

        pred_hi = np.zeros((exp.n_stars, K_hi), dtype=np.float64)
        p_hi_init = np.array([np.log(0.005), np.log(0.002), np.log(0.001), np.log(0.01), np.log(30.0), 0.0, 0.0])
        for k in range(K_hi):
            ck = c_hi_mle[:, k]
            med_k = float(np.median(ck))
            mad_k = 1.4826 * float(np.median(np.abs(ck - med_k))) + 1e-6
            in_k = np.abs(ck - med_k) < 5.0 * mad_k
            wk_in = (rw_np / var_hi_diag[:, k]) * in_k
            mean_k = float(np.average(ck, weights=np.maximum(wk_in, 1e-12)))
            ck_cent = ck - mean_k
            noise_k = jnp.asarray(var_hi_diag[:, k] / np.maximum(rw_np * np.where(in_k, 1.0, 0.01), 1e-4))
            red_chi2_k = float(np.mean((ck_cent[in_k] ** 2) / var_hi_diag[in_k, k]))
            if red_chi2_k > 1.02:
                pk = _fit_eb_gp_hyper(
                    geom_tr, jnp.asarray(ck_cent[:, None]), noise_k,
                    p_hi_init, kernel="exp", aniso=False, include_poly=True,
                    prior_sigma=1.2, maxiter=25,
                )
                Kk_tr = gp_covariance(geom_tr, geom_tr, jnp.asarray(pk), kernel="exp", include_poly=True)
                Kk_all = gp_covariance(geom_all_j, geom_tr, jnp.asarray(pk), kernel="exp", include_poly=True)
                Kk_diag = jnp.full((exp.n_stars,), float(np.exp(2 * pk[0]) + np.exp(2 * pk[3]) + 0.01))
                out_k = gp_predict_and_loo(Kk_tr, Kk_all, Kk_diag, jnp.asarray(ck_cent[:, None]), noise_k)
                spatial_k = np.asarray(out_k["pred_mean"][:, 0])
            else:
                spatial_k = np.zeros(exp.n_stars, dtype=np.float64)
            pred_hi[:, k] = mean_k + spatial_k

        # Render higher-order modes at original offsets_fp and add
        hi_nat_fp = np.stack([
            np.asarray(
                render_lanczos_batch(
                    jnp.broadcast_to(jnp.asarray(hi_mod[k])[None], (exp.n_stars, n_mod, n_mod)),
                    off_j, sampling, n_nat, a,
                )
            )
            for k in range(K_hi)
        ], axis=1)
        pred_native_fp = pred_native_fp + np.einsum("nk,nkhw->nhw", pred_hi, hi_nat_fp)

    return dict(
        pred_native_fp=pred_native_fp,
        P0_mod=P0_np,
        pred_theta_cov=np.asarray(gp3["pred_cov"]),
        loo_resid=np.asarray(gp3["loo_resid"]),
        bf_slopes_3=bf_slopes_3,
        inv_g_eff=inv_g_eff,
        c_sys=c_sys,
        hyper=dict(shape=p_shape.tolist(), size=p_size.tolist()),
        seconds=round(time.time() - t0, 3),
    )


# =============================================================================
# Architecture 2B: Physical WaveDiff Pupil-Plane Zernike + Anisotropic Atmosphere
# =============================================================================

def _noll_zernikes_on_pupil(n_pup: int, r_pup: float, obsc: float, n_modes: int = 8):
    """Precompute MegaCam annular pupil mask and Noll Zernike polynomials Z_4..Z_{3+n_modes}."""
    yy, xx = np.mgrid[:n_pup, :n_pup]
    u = (xx - n_pup / 2.0) / r_pup
    v = (yy - n_pup / 2.0) / r_pup
    r = np.hypot(u, v)
    th = np.arctan2(v, u)
    mask = ((r <= 1.0) & (r >= obsc)).astype(np.float64)

    # Noll Zernike modes j = 4..11 (defocus, astig2, coma2, trefoil2, spherical)
    r2 = r * r
    r3 = r2 * r
    r4 = r2 * r2
    Z_all = [
        np.sqrt(3.0) * (2.0 * r2 - 1.0),                           # Z4  defocus
        np.sqrt(6.0) * r2 * np.sin(2.0 * th),                      # Z5  oblique astig
        np.sqrt(6.0) * r2 * np.cos(2.0 * th),                      # Z6  vertical astig
        np.sqrt(8.0) * (3.0 * r3 - 2.0 * r) * np.sin(th),          # Z7  vertical coma
        np.sqrt(8.0) * (3.0 * r3 - 2.0 * r) * np.cos(th),          # Z8  horiz coma
        np.sqrt(8.0) * r3 * np.sin(3.0 * th),                      # Z9  trefoil y
        np.sqrt(8.0) * r3 * np.cos(3.0 * th),                      # Z10 trefoil x
        np.sqrt(5.0) * (6.0 * r4 - 6.0 * r2 + 1.0),                # Z11 primary spherical
        np.sqrt(10.0) * (4.0 * r4 - 3.0 * r2) * np.cos(2.0 * th),  # Z12 sec astig
        np.sqrt(10.0) * (4.0 * r4 - 3.0 * r2) * np.sin(2.0 * th),  # Z13 sec astig
        np.sqrt(10.0) * r4 * np.cos(4.0 * th),                     # Z14 quadrafoil
        np.sqrt(10.0) * r4 * np.sin(4.0 * th),                     # Z15 quadrafoil
    ]
    Z = np.stack([z * mask for z in Z_all[:n_modes]], axis=0)
    return mask, Z


def _fp_poly_low(fx: np.ndarray, fy: np.ndarray, deg: int) -> np.ndarray:
    x = (fx - 1024.5) / 1e4
    y = (fy + 200.0) / 1e4
    return np.column_stack([x**i * y ** (d - i) for d in range(deg + 1) for i in range(d + 1)])


def fit_rung2_optical_exposure(exp: ExposureData, cfg: Rung2OpticalConfig) -> dict:
    """Fit Architecture 2B (Physical WaveDiff Zernike + Anisotropic Kolmogorov/Moffat OTF
    + optional hybrid Fisher-optimal pixel GP) directly to raw 51x51 star vignets (NO PSFEx).
    """
    t0 = time.time()
    n_nat = exp.stamp_size
    N_otf = cfg.otf_grid_n  # 128 -> 0.5-px grid spanning 64 native px
    sampling = 0.5
    pupil_mask_np, Z_np = _noll_zernikes_on_pupil(
        cfg.pupil_n, cfg.pupil_radius_px, MEGACAM_OBSC, cfg.n_zernikes
    )
    pupil_mask_j = jnp.asarray(pupil_mask_np, dtype=jnp.float64)
    Z_j = jnp.asarray(Z_np, dtype=jnp.float64)  # (n_z, n_pup, n_pup)

    # Frequency grid on 128x128 0.5-px oversampled image grid (in cyc / native px)
    # Pixel spacing dx_os = 0.5 native px -> frequency spacing df = 1 / (N_otf * 0.5) = 1/64 cyc/native px
    ky_os = jnp.fft.fftfreq(N_otf, d=sampling)  # [-1.0, 1.0) cyc/native px
    kx_os = jnp.fft.fftfreq(N_otf, d=sampling)
    KY, KX = jnp.meshgrid(ky_os, kx_os, indexing="ij")

    # Map (KX, KY) [cyc/native px] to continuous pixel coordinates on the shifted pupil-OTF grid!
    # On pupil FFT grid of size n_pup with diameter 2*r_pup:
    # autocorrelation lag in pupil pixels = 2 * r_pup * (k / OPTICAL_CUTOFF_CYC_PER_PIX)
    lag_scale = (2.0 * cfg.pupil_radius_px) / OPTICAL_CUTOFF_CYC_PER_PIX
    otf_cx = cfg.pupil_n / 2.0 + KX * lag_scale
    otf_cy = cfg.pupil_n / 2.0 + KY * lag_scale
    ix0 = jnp.floor(otf_cx).astype(jnp.int32)
    iy0 = jnp.floor(otf_cy).astype(jnp.int32)
    wx1 = otf_cx - ix0
    wy1 = otf_cy - iy0
    ix0_c = jnp.clip(ix0, 0, cfg.pupil_n - 2)
    iy0_c = jnp.clip(iy0, 0, cfg.pupil_n - 2)

    # Exact detector pixel boxcar OTF: sinc(kx) * sinc(ky)
    otf_pix = jnp.sinc(KX) * jnp.sinc(KY)

    # Training mask & initial fluxes/offsets via quick median stack
    tr_base = (~exp.reserve) & exp.acc & (exp.mag > 18.0) & (exp.mag < 22.5) & (exp.snr > 10.0)
    P_init = _initial_mean_psf(exp, tr_base, 1.0, n_nat, 3)
    vig_j = jnp.asarray(exp.vignets, dtype=jnp.float64)
    msk_j = jnp.asarray(exp.masks, dtype=jnp.bool_)
    sky_var_j = jnp.asarray(exp.sky_std**2, dtype=jnp.float64)
    off_j = jnp.asarray(exp.offsets_fp, dtype=jnp.float64)
    zeros_N = jnp.zeros((exp.n_stars,), dtype=jnp.float64)
    inv_g_eff = 1.0 / float(np.median(exp.gain))
    offsets_opt, f_hat, s0_init, var_init = _refine_centroids_warped_jax(
        vig_j, msk_j, jnp.asarray(P_init), zeros_N, zeros_N, zeros_N,
        off_j, sky_var_j, inv_g_eff, 0.008, 1.0, 3, 2,
    )
    inv_g_eff, c_sys = _calibrate_empirical_noise(
        exp.vignets, exp.masks, np.asarray(s0_init), np.asarray(f_hat),
        exp.sky_std, exp.gain, tr_base,
    )
    tr_ok = tr_base & (np.asarray(f_hat) > 100.0)
    # Trim worst 5% outlier stars for clean optical wavefront fit
    r2_0 = np.mean(((exp.vignets - np.asarray(f_hat)[:, None, None] * np.asarray(s0_init)) ** 2) / np.asarray(var_init), axis=(1, 2))
    tr_opt_idx = np.flatnonzero(tr_ok & (r2_0 < np.percentile(r2_0[tr_ok], 94)))

    # Focal-plane polynomial basis for Zernikes and smooth atmospheric parameters
    # Evaluate optical PSF on 40 CCD centres (plus 4 corners = 40*1 or per-CCD centre!)
    # Even better: evaluate at 5 nodes per CCD (center + 4 quadrants -> 200 nodes total, <0.5 ms on GPU!)
    # and bilinearly interpolate the 0.5-px PSF across each CCD, OR evaluate directly per-CCD center + linear!
    # Actually: evaluate optical+atm OTF directly at each of the ~40 CCD centres + 2 linear gradients -> 40*3 = 120 FFTs!
    # Wait: 40 CCDs x 4 nodes (u, v in {-0.6, +0.6}) = 160 nodes! Super clean bilinear interpolation per CCD!
    ccds = sorted(np.unique(exp.ccd).tolist())
    ccd_to_idx = {c: i for i, c in enumerate(ccds)}
    n_ccds = len(ccds)
    star_ccd_idx = np.array([ccd_to_idx[int(c)] for c in exp.ccd], dtype=np.int32)

    from shapepipe.modules.psfex_reg_package import psfex_reg as R
    node_uv = np.array([[-0.65, -0.65], [0.65, -0.65], [-0.65, 0.65], [0.65, 0.65]])
    node_fx, node_fy, node_ccd_i = [], [], []
    for ci, c in enumerate(ccds):
        cx, cy = R.ccd_center_fp(c)
        for u0, v0 in node_uv:
            node_fx.append(cx + u0 * R.LX)
            node_fy.append(cy + v0 * R.LY)
            node_ccd_i.append(ci)
    node_fx = np.asarray(node_fx)
    node_fy = np.asarray(node_fy)
    node_ccd_i = np.asarray(node_ccd_i, dtype=np.int32)  # (4*n_ccds,)
    Phi_nodes = jnp.asarray(_fp_poly_low(node_fx, node_fy, cfg.fp_zernike_deg))  # (4*n_ccds, n_poly)
    n_poly = Phi_nodes.shape[1]

    # Bilinear interpolation weights from 4 CCD nodes to every star
    wx_s = np.clip((exp.u_fp + 0.65) / 1.30, -0.3, 1.3)
    wy_s = np.clip((exp.v_fp + 0.65) / 1.30, -0.3, 1.3)
    b_w = np.stack([
        (1.0 - wx_s) * (1.0 - wy_s),
        wx_s * (1.0 - wy_s),
        (1.0 - wx_s) * wy_s,
        wx_s * wy_s,
    ], axis=1)  # (N, 4)
    b_w_j = jnp.asarray(b_w, dtype=jnp.float64)
    star_ccd_idx_j = jnp.asarray(star_ccd_idx, dtype=jnp.int32)

    # Brighter-fatter peak regressor
    f_hat_np = np.asarray(f_hat)
    peak_scale = float(np.max(P_init))
    peak_ref = float(np.median(f_hat_np[tr_opt_idx] * peak_scale))
    x_bf_all = (f_hat_np * peak_scale - peak_ref) / 10000.0
    x_bf_zero = (0.0 - peak_ref) / 10000.0

    # Precompute star sub-pixel Lanczos-5 matrices on central 101x101 crop of 128x128 0.5-px grid
    n_crop = 101
    c0 = (N_otf - n_crop) // 2  # = 13 (center at 64 -> crop [13:114] has center 64-13 = 51? Wait: fftshift puts dc at 64!)
    # Check exact center of fftshift on N_otf=128: index 64!
    # Crop [64-50 : 64+51] = [14 : 115] -> length 101, center index 50!
    c_start = N_otf // 2 - (n_crop // 2)  # 64 - 50 = 14
    c_end = c_start + n_crop              # 115

    kx_opt = jax.vmap(lambda dx: _resample_matrix_1d(n_crop, n_nat, sampling, dx, a=5))(offsets_opt[:, 0])
    ky_opt = jax.vmap(lambda dy: _resample_matrix_1d(n_crop, n_nat, sampling, dy, a=5))(offsets_opt[:, 1])

    # Parameter vector layout:
    #   [0]: log_sigma_atm (global log atmospheric scale [pix])
    #   [1]: logit_beta (atmospheric OTF power beta in [1.1, 2.0], init ~ 5/3 = 1.667)
    #   [2]: c_bf (brighter-fatter Fourier diffusion coeff)
    #   [3 : 3 + 3*n_poly]: focal-plane poly for atmospheric (d_log_sigma, g1_atm, g2_atm)
    #   [3 + 3*n_poly : 3 + (3 + n_z)*n_poly]: focal-plane poly for optical Zernikes Z_4..Z_{3+n_z} [radians]
    #   [last n_ccds]: per-CCD defocus piston jump dz4_c [radians]
    n_z = cfg.n_zernikes
    n_p_atm = 3 * n_poly
    n_p_z = n_z * n_poly
    n_p_ccd = n_ccds if cfg.per_ccd_defocus else 0
    n_params = 3 + n_p_atm + n_p_z + n_p_ccd

    # Estimate initial atmospheric sigma from P_init FWHM
    yy_n, xx_n = np.mgrid[:n_nat, :n_nat]
    r2_n = (xx_n - n_nat // 2) ** 2 + (yy_n - n_nat // 2) ** 2
    sig_init = np.sqrt(max(float(np.sum(P_init * (r2_n < 36) * r2_n) / max(np.sum(P_init * (r2_n < 36)), 1e-12)) / 2.0, 0.8))

    def _unpack_and_build_node_psfs(theta):
        log_sig0 = theta[0]
        # Smoothly map beta into (1.1, 2.0)
        beta = 1.1 + 0.9 * jax.nn.sigmoid(theta[1])
        c_bf = theta[2]

        atm_coef = theta[3 : 3 + n_p_atm].reshape(n_poly, 3)
        z_coef = theta[3 + n_p_atm : 3 + n_p_atm + n_p_z].reshape(n_poly, n_z)
        atm_nodes = Phi_nodes @ atm_coef  # (4*n_ccds, 3): (d_log_sig, g1, g2)
        z_nodes = Phi_nodes @ z_coef      # (4*n_ccds, n_z)
        if cfg.per_ccd_defocus:
            dz4_ccd = theta[3 + n_p_atm + n_p_z :]
            z_nodes = z_nodes.at[:, 0].add(dz4_ccd[node_ccd_i])

        def _one_node(atm_v, z_v):
            # 1. Optical OTF via pupil FFT
            phase = jnp.einsum("z,zij->ij", z_v, Z_j)
            E = pupil_mask_j * jnp.exp(1j * phase)
            psf_pup = jnp.abs(jnp.fft.fft2(E)) ** 2
            otf_pup = jnp.fft.fftshift(jnp.fft.ifft2(psf_pup))
            otf_pup = otf_pup / jnp.maximum(jnp.abs(otf_pup[cfg.pupil_n // 2, cfg.pupil_n // 2]), 1e-30)

            # Bilinear sample of optical OTF onto 128x128 0.5-px frequency grid
            o00 = otf_pup[iy0_c, ix0_c]
            o10 = otf_pup[iy0_c, ix0_c + 1]
            o01 = otf_pup[iy0_c + 1, ix0_c]
            o11 = otf_pup[iy0_c + 1, ix0_c + 1]
            otf_opt = (
                (1.0 - wx1) * (1.0 - wy1) * o00
                + wx1 * (1.0 - wy1) * o10
                + (1.0 - wx1) * wy1 * o01
                + wx1 * wy1 * o11
            )

            # 2. Anisotropic Kolmogorov / Moffat atmospheric OTF
            sig = jnp.exp(jnp.clip(log_sig0 + atm_v[0], -1.0, 2.5))
            g1 = jnp.clip(atm_v[1], -0.25, 0.25)
            g2 = jnp.clip(atm_v[2], -0.25, 0.25)
            # Elliptical k-space quadratic form (matches Gaussian e^{-2 pi^2 sig^2 k^2} when beta=2)
            # For general beta: exp(-(2 pi^2 sig^2 * q)^(beta/2))
            kx_s = (1.0 + g1) * KX + g2 * KY
            ky_s = g2 * KX + (1.0 - g1) * KY
            q = (2.0 * jnp.pi * sig) ** 2 * 0.5 * (kx_s * kx_s + ky_s * ky_s)
            otf_atm = jnp.exp(-jnp.power(q + 1e-14, 0.5 * beta))

            otf_tot = otf_opt * otf_atm * otf_pix
            psf_os = jnp.fft.fftshift(jnp.fft.ifft2(otf_tot).real)
            psf_crop = psf_os[c_start:c_end, c_start:c_end]
            # Normalize so native-sampled integral == 1 (1/sampling^2 in 0.5-px sum)
            return psf_crop / jnp.maximum(jnp.sum(psf_crop) * (sampling**2), 1e-30)

        node_psfs = jax.vmap(_one_node)(atm_nodes, z_nodes)  # (4*n_ccds, 101, 101)
        return node_psfs.reshape(n_ccds, 4, n_crop, n_crop), c_bf

    # Pre-slice training data for fast L-BFGS optical fit (cap aperture at r<=14 px for speed/SNR)
    ap14 = (np.hypot(xx_n - n_nat // 2, yy_n - n_nat // 2) <= 14.0).astype(np.float64)
    vig_tr = vig_j[tr_opt_idx]
    w_tr = (msk_j[tr_opt_idx].astype(jnp.float64) * jnp.asarray(ap14)[None]) / var_init[tr_opt_idx]
    f_tr = f_hat[tr_opt_idx]
    kx_tr = kx_opt[tr_opt_idx]
    ky_tr = ky_opt[tr_opt_idx]
    ccd_tr_j = star_ccd_idx_j[tr_opt_idx]
    bw_tr_j = b_w_j[tr_opt_idx]
    xbf_tr_j = jnp.asarray(x_bf_all[tr_opt_idx])

    def _render_stars_from_nodes(node_psfs, c_bf, ccd_i, bw, kx_s, ky_s, xbf_s):
        # Interpolate 4 CCD nodes to each star -> (N_s, 101, 101)
        P_s = jnp.einsum("ni,nihw->nhw", bw, node_psfs[ccd_i])
        S_nat = jnp.einsum("nij,njk,nlk->nil", ky_s, P_s, kx_s)
        # First-order BF dilation kernel in real space: S + c_bf * x_bf * (dS/dlnT)
        if cfg.use_bf:
            # Fast approximate radial Laplacian / dilation for BF during optimization:
            # Use exact Fourier-space Gaussian diffusion on native stamp? Simpler: Lie dS/dlnT!
            # Since S_nat is centred at offsets, approximate dilation using centred Laplacian:
            # Actually exact BF in Fourier OTF is exp(-c_bf * x_bf * k^2) ≈ 1 + c_bf * x_bf * laplacian!
            up = jnp.pad(S_nat[:, :-1, :], ((0, 0), (1, 0), (0, 0)), mode="edge")
            dn = jnp.pad(S_nat[:, 1:, :], ((0, 0), (0, 1), (0, 0)), mode="edge")
            lf = jnp.pad(S_nat[:, :, :-1], ((0, 0), (0, 0), (1, 0)), mode="edge")
            rt = jnp.pad(S_nat[:, :, 1:], ((0, 0), (0, 0), (0, 1)), mode="edge")
            lap = up + dn + lf + rt - 4.0 * S_nat
            S_nat = S_nat + (c_bf * xbf_s)[:, None, None] * lap
        return S_nat

    @jax.jit
    def _loss_and_grad(theta):
        node_psfs, c_bf = _unpack_and_build_node_psfs(theta)
        S_nat = _render_stars_from_nodes(node_psfs, c_bf, ccd_tr_j, bw_tr_j, kx_tr, ky_tr, xbf_tr_j)
        # Optimal flux per star inside loss (concentrated / variable projection!)
        f_opt = jnp.sum(w_tr * vig_tr * S_nat, axis=(1, 2)) / jnp.maximum(
            jnp.sum(w_tr * S_nat * S_nat, axis=(1, 2)), 1e-12
        )
        res = vig_tr - f_opt[:, None, None] * S_nat
        chi2 = 0.5 * jnp.sum(w_tr * res * res) / float(len(tr_opt_idx))
        # Gentle physical priors on Zernikes (~1 rad rms) and per-CCD defocus (~0.5 rad rms)
        z_part = theta[3 + n_p_atm : 3 + n_p_atm + n_p_z]
        reg = 1e-3 * jnp.sum(z_part**2) + 1e-3 * jnp.sum(theta[3 : 3 + n_p_atm] ** 2)
        if cfg.per_ccd_defocus:
            reg = reg + 2e-3 * jnp.sum(theta[3 + n_p_atm + n_p_z :] ** 2)
        return chi2 + reg

    vg = jax.jit(jax.value_and_grad(_loss_and_grad))

    theta0 = np.zeros(n_params, dtype=np.float64)
    theta0[0] = np.log(sig_init)
    theta0[1] = 0.5  # sigmoid(0.5)=0.622 -> beta ~ 1.66 (Kolmogorov 5/3!)
    # Small nonzero initial defocus to break quadratic Z_4 symmetry at 0!
    theta0[3 + n_p_atm] = 0.25

    def _scipy_fg(v):
        val, g = vg(jnp.asarray(v, dtype=jnp.float64))
        vf, gf = float(val), np.asarray(g, dtype=np.float64)
        if not np.isfinite(vf) or not np.all(np.isfinite(gf)):
            return 1e12, np.zeros_like(v)
        return vf, gf

    res_opt = minimize(
        _scipy_fg, theta0, method="L-BFGS-B", jac=True,
        options=dict(maxiter=cfg.maxiter_opt, ftol=1e-7),
    )
    theta_hat = jnp.asarray(res_opt.x, dtype=jnp.float64)
    node_psfs, c_bf_hat = _unpack_and_build_node_psfs(theta_hat)

    # Render pure physical WaveDiff optical+atm model at all stars (both offsets_fp and offsets_opt)
    kx_fp = jax.vmap(lambda dx: _resample_matrix_1d(n_crop, n_nat, sampling, dx, a=5))(off_j[:, 0])
    ky_fp = jax.vmap(lambda dy: _resample_matrix_1d(n_crop, n_nat, sampling, dy, a=5))(off_j[:, 1])
    x_eval = x_bf_all if cfg.eval_bf_at_star_flux else np.full_like(x_bf_all, x_bf_zero)
    pure_native_fp = np.asarray(
        _render_stars_from_nodes(node_psfs, c_bf_hat, star_ccd_idx_j, b_w_j, kx_fp, ky_fp, jnp.asarray(x_eval))
    )

    beta_fit = float(1.1 + 0.9 / (1.0 + np.exp(-res_opt.x[1])))
    sig_fit = float(np.exp(res_opt.x[0]))
    opt_meta = dict(
        sigma_atm_pix=sig_fit,
        beta_atm=beta_fit,
        c_bf=float(c_bf_hat),
        final_loss=float(res_opt.fun),
        nit=int(res_opt.nit),
    )

    if not cfg.add_pixel_gp:
        return dict(
            pred_native_fp=pure_native_fp,
            pure_native_fp=pure_native_fp,
            opt_meta=opt_meta,
            seconds=round(time.time() - t0, 3),
        )

    # Hybrid Stage 2: Add Fisher-optimal cross-CCD pixel GP + higher-order pixel residuals
    # ON TOP of our physical WaveDiff optical+atm base!
    # Build per-star model-grid stamps (N, 101, 101) from fitted optical+atm nodes
    opt_model_all = np.asarray(jnp.einsum("ni,nihw->nhw", b_w_j, node_psfs[star_ccd_idx_j]))
    mean_opt_mod = np.mean(opt_model_all[tr_opt_idx], axis=0)

    # Refine per-star (f, dx, dy) against the fitted optical model
    s_opt_cur = _render_stars_from_nodes(
        node_psfs, c_bf_hat, star_ccd_idx_j, b_w_j, kx_opt, ky_opt, jnp.asarray(x_bf_all)
    )
    # One-step centroid refinement + variance update
    dS_ddx, dS_ddy, dg1, dg2, dlnT = stamp_lie_derivatives(s_opt_cur, offsets_opt)
    ap18 = (np.hypot(xx_n - n_nat // 2, yy_n - n_nat // 2) <= 18.0).astype(np.float64)
    m_ap = msk_j.astype(jnp.float64) * jnp.asarray(ap18)[None]
    f_hat = jnp.maximum(
        jnp.sum(m_ap * vig_j * s_opt_cur, axis=(1, 2))
        / jnp.maximum(jnp.sum(m_ap * s_opt_cur * s_opt_cur, axis=(1, 2)), 1e-12),
        1.0,
    )
    mod_pos = jnp.maximum(f_hat[:, None, None] * s_opt_cur, 0.0)
    var = sky_var_j[:, None, None] + mod_pos * inv_g_eff + (c_sys * mod_pos) ** 2

    # Compute exact Schur-complement Fisher for residual (dg1, dg2, dlnT) + optional higher modes
    extra_mod_list = []
    if cfg.add_higher_modes:
        extra_mod_list.append(_build_phys7_modes_oversampled(mean_opt_mod, sampling))
    hi_mod = np.concatenate(extra_mod_list, axis=0) if extra_mod_list else np.zeros((0, n_crop, n_crop))
    K_hi = hi_mod.shape[0]
    if K_hi > 0:
        hi_nat_opt = jnp.stack([
            render_lanczos_batch(
                jnp.broadcast_to(jnp.asarray(hi_mod[k])[None], (exp.n_stars, n_crop, n_crop)),
                offsets_opt, sampling, n_nat, 5,
            )
            for k in range(K_hi)
        ], axis=1)
        basis_all = jnp.concatenate([jnp.stack([dg1, dg2, dlnT], axis=1), hi_nat_opt], axis=1)
    else:
        basis_all = jnp.stack([dg1, dg2, dlnT], axis=1)

    F_all, h_all, chi2_core = _schur_fisher_and_score_jax(
        vig_j, msk_j, s_opt_cur, f_hat, var, basis_all, offsets_opt, False, 18.0
    )
    F3 = F_all[:, :3, :3]
    h3 = h_all[:, :3]
    F3_np = np.asarray(F3)
    h3_np = np.asarray(h3)
    chi2_np = np.asarray(chi2_core)
    F3_inv, f3_spd = safe_batch_inv(F3_np, min_eig=1e-4)
    F3_inv_diag = np.diagonal(F3_inv, axis1=1, axis2=2)
    theta3_res = np.einsum("nij,nj->ni", F3_inv, h3_np)

    tr_ok = (
        tr_base
        & f3_spd
        & np.isfinite(chi2_np)
        & (chi2_np < 15.0)
        & (np.asarray(f_hat) > 100.0)
        & (np.abs(theta3_res[:, 0]) < 0.12)
        & (np.abs(theta3_res[:, 1]) < 0.12)
        & (np.abs(theta3_res[:, 2]) < 0.40)
    )
    tr_idx = np.flatnonzero(tr_ok)
    te_idx = np.flatnonzero(exp.reserve)
    geom_all = build_geometry_arrays(exp.fx, exp.fy, exp.u_fp, exp.v_fp, exp.ccd, exp.xa, exp.ya)
    geom_tr = {k: jnp.asarray(v[tr_idx]) for k, v in geom_all.items()}
    geom_all_j = {k: jnp.asarray(v) for k, v in geom_all.items()}

    # Fit cross-CCD GP directly to residuals on top of the low-DOF physical optical+atm model!
    # (Unlike per-CCD PSFEx, the optical model only has ~48 focal-plane params across 2400 stars,
    # so it CANNOT overfit individual training stars -> zero in-sample overfitting bias!)
    k_base = cfg.kernel.replace("aniso_", "")
    aniso = cfg.kernel.startswith("aniso_")
    var_g_tr = 0.5 * (F3_inv_diag[tr_idx, 0] + F3_inv_diag[tr_idx, 1]) + 0.0020**2
    var_t_tr = F3_inv_diag[tr_idx, 2] + 0.0100**2
    p_shape = STAR_FIELD_SHAPE_PARAMS.copy()
    p_size = STAR_FIELD_SIZE_PARAMS.copy()
    if cfg.fit_gp_hyper:
        p_shape = _fit_eb_gp_hyper(
            geom_tr, jnp.asarray(theta3_res[tr_idx, :2]), jnp.asarray(var_g_tr),
            p_shape, kernel=cfg.kernel, aniso=aniso, include_poly=True,
        )
        p_size = _fit_eb_gp_hyper(
            geom_tr, jnp.asarray(theta3_res[tr_idx, 2:3]), jnp.asarray(var_t_tr),
            p_size, kernel=cfg.kernel, aniso=aniso, include_poly=True,
        )

    K_g_tr = gp_covariance(geom_tr, geom_tr, jnp.asarray(p_shape), kernel=k_base, include_poly=True)
    K_t_tr = gp_covariance(geom_tr, geom_tr, jnp.asarray(p_size), kernel=k_base, include_poly=True)
    K_g_all = gp_covariance(geom_all_j, geom_tr, jnp.asarray(p_shape), kernel=k_base, include_poly=True)
    K_t_all = gp_covariance(geom_all_j, geom_tr, jnp.asarray(p_size), kernel=k_base, include_poly=True)

    def _diag_k(geom, p):
        c, l, q, amp = np.exp(p[:4])
        rms2 = np.array([c**2, l**2, l**2, q**2, q**2, q**2])
        return np.sum(geom["poly"] ** 2, axis=1) + np.sum((geom["modes"] ** 2) * rms2[None, :], axis=1) + amp**2

    K_modes_3 = jnp.stack([K_g_tr, K_g_tr, K_t_tr], axis=0)
    K_te_3 = jnp.stack([K_g_all, K_g_all, K_t_all], axis=0)
    K_diag_3 = jnp.stack([jnp.asarray(_diag_k(geom_all, p_shape)),
                          jnp.asarray(_diag_k(geom_all, p_shape)),
                          jnp.asarray(_diag_k(geom_all, p_size))], axis=0)
    floor_3 = jnp.array([0.0020**2, 0.0020**2, 0.0100**2])
    chi2_w = jnp.minimum(1.0, 3.0 / jnp.maximum(jnp.asarray(chi2_np[tr_idx]), 1.0))
    rob_w = chi2_w
    for _ in range(2):
        gp3 = gp_predict_coupled_fisher(
            K_modes_3, K_te_3, K_diag_3, F3[tr_idx], h3[tr_idx], floor_3, rob_w,
            c_noise=1.0, offset_tr=None, cov_idx=jnp.asarray(te_idx),
        )
        loo_res = np.asarray(gp3["loo_resid"])
        loo_var_tot = np.asarray(gp3["loo_psf_cov"] + gp3["R_blocks"])
        z2 = np.einsum("ni,nij,nj->n", loo_res, np.linalg.inv(loo_var_tot + 1e-12 * np.eye(3)[None]), loo_res)
        rob_w = jnp.asarray(np.minimum(1.0, 3.5 / np.sqrt(np.maximum(z2 / 3.0, 1e-12)))) * chi2_w

    delta_3 = np.asarray(gp3["pred_mean"])
    # Apply delta_3 via Lie derivatives at original offsets_fp
    _, _, dg1_fp, dg2_fp, dlnT_fp = stamp_lie_derivatives(jnp.asarray(pure_native_fp), off_j)
    hybrid_native_fp = (
        pure_native_fp
        + delta_3[:, 0, None, None] * np.asarray(dg1_fp)
        + delta_3[:, 1, None, None] * np.asarray(dg2_fp)
        + delta_3[:, 2, None, None] * np.asarray(dlnT_fp)
    )

    # Also apply higher-order pixel modes (mean + EB spatial GP) if enabled
    if K_hi > 0:
        F_aa = F_all[:, :3, :3] + 1e-8 * jnp.eye(3)[None]
        F_ab = F_all[:, :3, 3:]
        F_bb = F_all[:, 3:, 3:]
        X_ab = jnp.linalg.solve(F_aa, F_ab)
        u_a = jnp.linalg.solve(F_aa, h_all[:, :3, None])[..., 0]
        F_hi = np.asarray(F_bb - jnp.einsum("nki,nkj->nij", F_ab, X_ab))[tr_idx]
        h_hi = np.asarray(h_all[:, 3:] - jnp.einsum("nki,nk->ni", F_ab, u_a))[tr_idx]
        F_hi_inv, _ = safe_batch_inv(F_hi, min_eig=1e-4)
        c_hi = np.einsum("nij,nj->ni", F_hi_inv, h_hi)
        var_hi = np.diagonal(F_hi_inv, axis1=1, axis2=2) + 0.008**2
        rw_np = np.asarray(rob_w)
        pred_hi = np.zeros((exp.n_stars, K_hi), dtype=np.float64)
        p_hi_init = np.array([np.log(0.005), np.log(0.002), np.log(0.001), np.log(0.01), np.log(30.0), 0.0, 0.0])
        for k in range(K_hi):
            ck = c_hi[:, k]
            med_k = float(np.median(ck))
            mad_k = 1.4826 * float(np.median(np.abs(ck - med_k))) + 1e-6
            in_k = np.abs(ck - med_k) < 5.0 * mad_k
            wk_in = (rw_np / var_hi[:, k]) * in_k
            mean_k = float(np.average(ck, weights=np.maximum(wk_in, 1e-12)))
            ck_cent = ck - mean_k
            noise_k = jnp.asarray(var_hi[:, k] / np.maximum(rw_np * np.where(in_k, 1.0, 0.01), 1e-4))
            if float(np.mean((ck_cent[in_k] ** 2) / var_hi[in_k, k])) > 1.02:
                pk = _fit_eb_gp_hyper(
                    geom_tr, jnp.asarray(ck_cent[:, None]), noise_k,
                    p_hi_init, kernel="exp", aniso=False, include_poly=True,
                    prior_sigma=1.2, maxiter=20,
                )
                Kk_tr = gp_covariance(geom_tr, geom_tr, jnp.asarray(pk), kernel="exp", include_poly=True)
                Kk_all = gp_covariance(geom_all_j, geom_tr, jnp.asarray(pk), kernel="exp", include_poly=True)
                Kk_diag = jnp.full((exp.n_stars,), float(np.exp(2 * pk[0]) + np.exp(2 * pk[3]) + 0.01))
                out_k = gp_predict_and_loo(Kk_tr, Kk_all, Kk_diag, jnp.asarray(ck_cent[:, None]), noise_k)
                spatial_k = np.asarray(out_k["pred_mean"][:, 0])
            else:
                spatial_k = np.zeros(exp.n_stars, dtype=np.float64)
            pred_hi[:, k] = mean_k + spatial_k
        hi_nat_fp = np.stack([
            np.asarray(
                render_lanczos_batch(
                    jnp.broadcast_to(jnp.asarray(hi_mod[k])[None], (exp.n_stars, n_crop, n_crop)),
                    off_j, sampling, n_nat, 5,
                )
            )
            for k in range(K_hi)
        ], axis=1)
        hybrid_native_fp = hybrid_native_fp + np.einsum("nk,nkhw->nhw", pred_hi, hi_nat_fp)

    return dict(
        pred_native_fp=hybrid_native_fp,
        pure_native_fp=pure_native_fp,
        pred_theta_cov=np.asarray(gp3["pred_cov"]),
        opt_meta=opt_meta,
        seconds=round(time.time() - t0, 3),
    )
