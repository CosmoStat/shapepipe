"""RUNG 1: FISHER-OPTIMAL PIXEL-LEVEL LINEAR-GAUSSIAN PSF LAYER IN JAX.

Replaces star_field.py's noisy per-star HSM FindAdaptiveMom measurements with
exact pixel-level Schur-complement Fisher sufficient statistics (F_s, h_s)
around the psfex_reg joint base stamp, with:
- Exact per-pixel sky + Poisson (+ optional systematic floor) inverse variance,
- Per-star flux and sub-pixel centroid (dx, dy) optimized via Gauss-Newton and
  analytically marginalized via exact Schur complement,
- Robust IRLS/Huber outlier downweighting of unflagged binaries / bad stars,
- Optional explicit 4th-moment / radial-wing / coma / trefoil AND data-driven
  weighted PCA residual pixel modes,
- Optional flux-linear brighter-fatter mode (fitted jointly across the exposure;
  evaluated at star flux for reserve validation and f->0 for faint galaxies),
- 40-CCD focal-plane + per-CCD + cross-CCD GP solve in float64 JAX with exact
  closed-form LOO and per-target posterior covariance Sigma_PSF(x).
"""

from dataclasses import dataclass
from functools import partial
import os
import time
from typing import Dict, Optional

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

import jax
import jax.numpy as jnp
import numpy as np
from scipy.optimize import minimize

from shapepipe.modules.jax_psf_package.data import ExposureData
from shapepipe.modules.jax_psf_package.gp_kernel import (
    build_geometry_arrays,
    gp_covariance,
    gp_marginal_nll,
    gp_predict_and_loo,
    gp_predict_coupled_fisher,
    safe_batch_inv,
)
from shapepipe.modules.jax_psf_package.render import (
    fourier_shift_2d,
    model_basis_derivatives,
    render_lanczos_batch,
    stamp_lie_derivatives,
)
from shapepipe.modules.psfex_interp_package.psfex_interp import on_ccd_grid
from shapepipe.modules.psfex_reg_package import psfex_reg as R
from shapepipe.modules.psfex_reg_package import star_field as sf

jax.config.update("jax_enable_x64", True)

# Exact star_field.py log-hyperparameters: [log_c, log_l, log_q, log_amp, log_theta, a1, a2]
STAR_FIELD_SHAPE_PARAMS = np.array(
    [np.log(0.0023), np.log(0.00093), np.log(0.0002), np.log(0.0095), np.log(30.0), 0.0, 0.0],
    dtype=np.float64,
)
STAR_FIELD_SIZE_PARAMS = np.array(
    [np.log(0.0215), np.log(0.0001), np.log(0.0028), np.log(0.0465), np.log(30.0), 0.0, 0.0],
    dtype=np.float64,
)


@dataclass
class Rung1Config:
    """Configuration for Rung 1 pixel-level Fisher PSF fit."""

    # Noise model: var = sky_std^2 + max(f*S, 0)/gain_eff + (c_sys * max(f*S, 0))^2
    gain_scale: float = 1.0         # multiplier on 1/gain (calibrated or 1.0)
    c_sys: float = 0.005            # fractional pixel systematic floor
    fit_noise_model: bool = True    # empirically calibrate gain_eff & c_sys on training stars
    marginalize_bg: bool = False    # marginalize a free constant pedestal per star
    n_centroid_iters: int = 2       # Gauss-Newton iterations for (f, dx, dy) per star
    aperture_radius: float = 18.0   # pixel radius used in Fisher accumulation

    # Higher-order modes beyond (g1, g2, ln T)
    use_phys_higher_modes: bool = False   # add 5 physical modes: rho4, M4_1, M4_2, coma1, coma2
    n_pca_modes: int = 0                  # add K data-driven weighted PCA pixel modes
    use_brighter_fatter: bool = False     # add flux-linear brighter-fatter (T, g1, g2, rho4)

    # GP & robustness
    kernel: str = "exp"             # "exp" | "matern32" | "aniso_exp" | "aniso_matern32"
    fit_gp_hyper: bool = False      # Empirical-Bayes per-exposure GP hyperparameters
    coupled_fisher: bool = True     # exact 3x3 (or MxM) coupled Fisher GP solve
    n_irls: int = 2                 # robust Huber IRLS iterations
    huber_z: float = 3.5            # Huber threshold on LOO Mahalanobis residual
    anchor_mean_size: bool = False  # if True, keep exposure-mean T equal to PSFEx (like rc.2)
    shape_floor: float = 0.0022     # unmodelled per-star g scatter floor
    size_floor: float = 0.0115      # unmodelled per-star dT/T scatter floor
    higher_floor: float = 0.01      # per-star scatter floor for higher-order modes
    eval_bf_at_star_flux: bool = True  # True for reserve stars, False (f->0) for faint galaxies


def render_base_and_rc2_stamps(exp: ExposureData, held_out: bool = True):
    """Render both psfex_joint base stamps and exact rc.2 stamps in FP frame for all stars.

    Returns dict with:
      ``base_model``: (N, n_mod, n_mod) on PSFEx oversampled grid (FP frame)
      ``base_native``: (N, 51, 51) native pixel grid at star offsets_fp (FP frame)
      ``rc2_native``: (N, 51, 51) exact rc.2 native stamps at star offsets_fp (FP frame)
      ``sampling``: float (0.7)
      ``mean_model``: (n_mod, n_mod) exposure-mean constant stamp (FP frame)
      ``base_theta``: (N, 3) pixel-frame (g1, g2, ln T) of base model relative to mean_model
    """
    ccds = sorted(exp.ccd_info.keys())
    sampling = exp.ccd_info[ccds[0]]["sampling"]
    n_mod = exp.ccd_info[ccds[0]]["L_glob"].shape[-1]
    n_nat = exp.stamp_size

    # Exposure-mean constant stamp in FP frame (same definition as star_field.py).
    mean_model = np.mean([exp.ccd_info[c]["L_glob"][0] for c in ccds], axis=0)

    N = exp.n_stars
    base_model = np.empty((N, n_mod, n_mod), dtype=np.float64)
    rc2_model = np.empty((N, n_mod, n_mod), dtype=np.float64)

    for c in ccds:
        sel = exp.ccd == c
        if not np.any(sel):
            continue
        info = exp.ccd_info[c]
        psi_fp = R.ortho_design(exp.u_fp[sel], exp.v_fp[sel])
        bm = np.tensordot(psi_fp, info["L_glob"], axes=(1, 0))
        base_model[sel] = bm
        rm = bm.copy()
        if info["star_field"] is not None and info["star_field_stamps"] is not None:
            grid = info["star_field"][int(held_out)]
            stamps_loc = info["star_field_stamps"]
            stamps_fp = stamps_loc[:, ::-1, ::-1] if R.is_top_ccd(c) else stamps_loc
            # Note: on_ccd_grid uses CCD-frame pos_ccd, matching psfex_interp.star_field_stamps!
            vals = on_ccd_grid(grid, exp.pos_ccd[sel])
            rm = rm + np.tensordot(vals, stamps_fp, axes=(1, 0))
        rc2_model[sel] = rm

    base_native = np.asarray(
        render_lanczos_batch(
            jnp.asarray(base_model), jnp.asarray(exp.offsets_fp), float(sampling), n_nat, 3
        )
    )
    rc2_native = np.asarray(
        render_lanczos_batch(
            jnp.asarray(rc2_model), jnp.asarray(exp.offsets_fp), float(sampling), n_nat, 3
        )
    )

    # Compute exact base_theta (g1, g2, ln T) of base_model relative to mean_model
    # using pixel-level Gauss-Newton matching on the noiseless CCD grid (fast, exact,
    # pure JAX, and strictly in the exact Lie-derivative coordinates of Rung 1!).
    base_theta = _compute_base_theta_vs_mean(exp, mean_model, sampling, n_nat)

    return dict(
        base_model=base_model,
        base_native=base_native,
        rc2_native=rc2_native,
        sampling=sampling,
        mean_model=mean_model,
        base_theta=base_theta,
    )


def _compute_base_theta_vs_mean(
    exp: ExposureData, mean_model: np.ndarray, sampling: float, n_nat: int
) -> np.ndarray:
    """Measure noiseless (dg1, dg2, dlnT) of each CCD's base model relative to mean_model.

    Evaluates on the 9x19 CCD grid in the FP frame using galsim.hsm.FindAdaptiveMom
    (identical to star_field.py so base_theta matches star_field.py's exact definition,
    with bilinear interpolation to star positions).
    """
    u_g, v_g = sf.grid_nodes()
    design_loc = R.ortho_design(u_g, v_g)
    zero_off = jnp.zeros((len(u_g) + 1, 2), dtype=jnp.float64)
    mean_j = jnp.asarray(mean_model)[None, :, :]

    base_theta = np.zeros((exp.n_stars, 3), dtype=np.float64)
    for c, info in exp.ccd_info.items():
        sel = exp.ccd == c
        if not np.any(sel):
            continue
        # Evaluate L_loc on CCD grid, rotate to FP frame for uniform sign convention.
        psfs_loc = np.tensordot(design_loc, info["L_loc"], axes=(1, 0))
        psfs_fp = psfs_loc[:, ::-1, ::-1] if R.is_top_ccd(c) else psfs_loc
        all_m = jnp.concatenate([jnp.asarray(psfs_fp), mean_j], axis=0)
        nat = np.asarray(render_lanczos_batch(all_m, zero_off, float(sampling), n_nat, 3))
        moms = sf.moments(nat)
        rel = sf.relative(moms[:-1], moms[-1:])
        # Convert dT/T to ln(1 + dT/T) so it matches d/d(ln T) exactly even for large shifts!
        rel[:, 2] = np.log1p(np.clip(rel[:, 2], -0.9, 5.0))
        rel = sf.fill_failed(rel, design_loc)
        if rel is None:
            continue
        grid_3 = rel.T.reshape(3, sf.GRID_NY, sf.GRID_NX)
        base_theta[sel] = on_ccd_grid(grid_3, exp.pos_ccd[sel])
    return base_theta


@partial(jax.jit, static_argnums=(7, 8))
def _refine_centroids_and_flux_jax(
    vignets: jnp.ndarray,
    masks: jnp.ndarray,
    base_model: jnp.ndarray,
    offsets_init: jnp.ndarray,
    sky_var: jnp.ndarray,
    inv_gain_eff: jnp.ndarray,
    c_sys: float,
    sampling: float,
    n_iters: int,
):
    """Vectorized Gauss-Newton optimization of per-star (flux, dx, dy) across all N stars."""
    n_nat = vignets.shape[-1]
    yy, xx = jnp.mgrid[:n_nat, :n_nat]
    ap = (jnp.hypot(xx - n_nat // 2, yy - n_nat // 2) <= 18.0).astype(jnp.float64)
    m_ap = masks.astype(jnp.float64) * ap[None, :, :]

    def _step(carry, _):
        offsets = carry
        s0 = render_lanczos_batch(base_model, offsets, sampling, n_nat, 3)
        dS_ddx, dS_ddy, _, _, _ = stamp_lie_derivatives(s0, offsets)

        # Initial OLS flux
        num0 = jnp.sum(m_ap * vignets * s0, axis=(1, 2))
        den0 = jnp.maximum(jnp.sum(m_ap * s0 * s0, axis=(1, 2)), 1e-12)
        f0 = jnp.maximum(num0 / den0, 1.0)

        # Model-based inverse variance (no Neyman bias)
        mod_pos = jnp.maximum(f0[:, None, None] * s0, 0.0)
        var = (
            sky_var[:, None, None]
            + mod_pos * inv_gain_eff[:, None, None]
            + (c_sys * mod_pos) ** 2
        )
        w = m_ap / var

        # 3x3 normal equations for (df, ddx, ddy) where model = f0*S + df*S + f0*ddx*dS_ddx + f0*ddy*dS_ddy
        # Better: solve directly for (f_new, f0*ddx, f0*ddy) with columns [s0, dS_ddx, dS_ddy]
        U = jnp.stack([s0, dS_ddx, dS_ddy], axis=-1).reshape(vignets.shape[0], -1, 3)
        w_f = w.reshape(vignets.shape[0], -1)
        v_f = vignets.reshape(vignets.shape[0], -1)
        Uw = U * w_f[:, :, None]
        A = jnp.einsum("npi,npj->nij", U, Uw) + 1e-10 * jnp.eye(3)[None, :, :]
        b = jnp.einsum("npi,np->ni", Uw, v_f)
        sol = jnp.linalg.solve(A, b[..., None])[..., 0]
        f_new = jnp.maximum(sol[:, 0], 1.0)
        ddx = jnp.clip(sol[:, 1] / f_new, -0.35, 0.35)
        ddy = jnp.clip(sol[:, 2] / f_new, -0.35, 0.35)
        return offsets + jnp.stack([ddx, ddy], axis=-1), (f_new, s0, var)

    offsets_opt, _ = jax.lax.scan(_step, offsets_init, None, length=n_iters)
    # Final flux & stamps at converged offsets
    s0 = render_lanczos_batch(base_model, offsets_opt, sampling, n_nat, 3)
    num0 = jnp.sum(m_ap * vignets * s0, axis=(1, 2))
    den0 = jnp.maximum(jnp.sum(m_ap * s0 * s0, axis=(1, 2)), 1e-12)
    f0 = jnp.maximum(num0 / den0, 1.0)
    mod_pos = jnp.maximum(f0[:, None, None] * s0, 0.0)
    var = (
        sky_var[:, None, None]
        + mod_pos * inv_gain_eff[:, None, None]
        + (c_sys * mod_pos) ** 2
    )
    w = m_ap / var
    f_hat = jnp.maximum(
        jnp.sum(w * vignets * s0, axis=(1, 2)) / jnp.maximum(jnp.sum(w * s0 * s0, axis=(1, 2)), 1e-12),
        1.0,
    )
    mod_pos = jnp.maximum(f_hat[:, None, None] * s0, 0.0)
    var = (
        sky_var[:, None, None]
        + mod_pos * inv_gain_eff[:, None, None]
        + (c_sys * mod_pos) ** 2
    )
    return offsets_opt, f_hat, s0, var


@partial(jax.jit, static_argnums=(7, 8))
def _schur_fisher_and_score_jax(
    vignets: jnp.ndarray,
    masks: jnp.ndarray,
    s0: jnp.ndarray,
    f_hat: jnp.ndarray,
    var: jnp.ndarray,
    basis_stamps: jnp.ndarray,
    offsets_opt: jnp.ndarray,
    marginalize_bg: bool,
    aperture_radius: float,
):
    """Compute exact per-star Schur-complement Fisher matrix F_s (N, M, M) and score h_s (N, M).

    Analytically marginalizes per-star nuisance parameters:
      ``(flux, dx, dy)`` (and optional constant sky pedestal ``bg``).
    """
    N, H, W = vignets.shape
    M = basis_stamps.shape[1]
    yy, xx = jnp.mgrid[:H, :W]
    ap = (jnp.hypot(xx - W // 2, yy - H // 2) <= aperture_radius).astype(jnp.float64)
    w_pix = (masks.astype(jnp.float64) * ap[None, :, :]) * (f_hat[:, None, None] ** 2) / var

    # Normalized residual r = (I - f_hat * S0) / f_hat
    r = (vignets - f_hat[:, None, None] * s0) / f_hat[:, None, None]

    # Nuisance Jacobian U: [S0, dS/ddx, dS/ddy (, 1)]
    dS_ddx, dS_ddy, _, _, _ = stamp_lie_derivatives(s0, offsets_opt)
    if marginalize_bg:
        ones = jnp.ones_like(s0)
        U = jnp.stack([s0, dS_ddx, dS_ddy, ones], axis=-1).reshape(N, H * W, 4)
        k_nuis = 4
    else:
        U = jnp.stack([s0, dS_ddx, dS_ddy], axis=-1).reshape(N, H * W, 3)
        k_nuis = 3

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

    # Schur complement: F_schur = F_JJ - F_JU @ F_UU^{-1} @ F_JU^T
    #                   h_schur = h_J  - F_JU @ F_UU^{-1} @ h_U
    # Solve F_UU X = F_JU^T  and  F_UU u = h_U
    X = jnp.linalg.solve(F_UU, jnp.swapaxes(F_JU, -1, -2))  # (N, k_nuis, M)
    u = jnp.linalg.solve(F_UU, h_U[..., None])[..., 0]      # (N, k_nuis)

    F_schur = F_JJ - jnp.einsum("nik,nkj->nij", F_JU, X)
    F_schur = 0.5 * (F_schur + jnp.swapaxes(F_schur, -1, -2))
    h_schur = h_J - jnp.einsum("nik,nk->ni", F_JU, u)

    # Core reduced chi2 per star (for outlier flagging)
    core = (jnp.hypot(xx - W // 2, yy - H // 2) < 6.0).astype(jnp.float64)[None, :, :] * masks.astype(jnp.float64)
    res2_norm = ((vignets - f_hat[:, None, None] * s0) ** 2) / var
    chi2_core = jnp.sum(res2_norm * core, axis=(1, 2)) / jnp.maximum(jnp.sum(core, axis=(1, 2)), 1.0)
    return F_schur, h_schur, chi2_core


def _calibrate_empirical_noise(vignets, masks, s0, f_hat, sky_std, gain_hdr, train_sel):
    """Calibrate effective inverse gain (1/G_eff) and fractional systematic floor c_sys
    robustly from training star residuals.
    """
    m = masks[train_sel]
    mod = np.maximum(f_hat[train_sel, None, None] * s0[train_sel], 0.0)
    res = vignets[train_sel] - f_hat[train_sel, None, None] * s0[train_sel]
    sv = (sky_std[train_sel] ** 2)[:, None, None]
    mod_flat = mod[m]
    res_flat = res[m]
    sv_flat = np.broadcast_to(sv, mod.shape)[m]

    # Bin by model intensity to separate linear Poisson term (1/G_eff)*M from quadratic (c_sys*M)^2.
    bins = [(50, 200), (200, 600), (600, 1800), (1800, 5000), (5000, 15000)]
    ms, exs = [], []
    for lo, hi in bins:
        sel = (mod_flat >= lo) & (mod_flat < hi)
        if sel.sum() >= 200:
            r_std = 1.4826 * float(np.median(np.abs(res_flat[sel])))
            ex = max(r_std**2 - float(np.median(sv_flat[sel])), 0.0)
            ms.append(float(np.median(mod_flat[sel])))
            exs.append(ex)
    if len(ms) < 2:
        return 1.0 / float(np.median(gain_hdr)), 0.005

    ms = np.asarray(ms)
    exs = np.asarray(exs)
    # Weighted fit of exs / ms = a + b * ms, with a = 1/G_eff >= 0.3/G_hdr, b = c_sys^2 >= 0
    y = exs / ms
    w = np.ones_like(ms)
    A = np.column_stack([np.ones_like(ms), ms])
    coef = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)[0]
    inv_g_hdr = 1.0 / float(np.median(gain_hdr))
    inv_g_eff = float(np.clip(coef[0], 0.5 * inv_g_hdr, 3.0 * inv_g_hdr))
    c_sys = float(np.sqrt(np.clip(coef[1], 0.0, 0.03**2)))
    return inv_g_eff, c_sys


def _build_physical_higher_modes(mean_model: np.ndarray, sampling: float) -> np.ndarray:
    """Build 5 physical higher-order pixel templates on the oversampled model grid,
    strictly orthogonalized against [S, dS/dx, dS/dy, dS/dg1, dS/dg2, dS/d(ln T)]:
      0: radial kurtosis / wing mode (spin-0, ~ r^4 S)
      1: spin-2 4th moment M4_1 (~ (x^4 - y^4) S)
      2: spin-2 4th moment M4_2 (~ 2(x^3 y + x y^3) S)
      3: spin-1 coma x (~ r^2 x S)
      4: spin-1 coma y (~ r^2 y S)
    """
    n_mod = mean_model.shape[-1]
    yy, xx = np.mgrid[:n_mod, :n_mod]
    x = (xx - n_mod // 2) * sampling
    y = (yy - n_mod // 2) * sampling
    r2 = x * x + y * y
    # Characteristic width sigma^2 from mean_model core
    w_pos = np.maximum(mean_model, 0.0)
    w_pos = w_pos * (r2 < 100.0)
    sig2 = max(float(np.sum(w_pos * r2) / max(np.sum(w_pos), 1e-12)) / 2.0, 1.0)
    u = x / np.sqrt(sig2)
    v = y / np.sqrt(sig2)
    rho2 = u * u + v * v

    # Smooth Gaussian-damped envelope so templates stay localized inside the stamp
    env = mean_model * np.exp(-0.02 * rho2)
    raw = np.stack([
        (rho2 * rho2) * env,
        (u**4 - v**4) * env,
        2.0 * (u**3 * v + u * v**3) * env,
        (rho2 * u) * env,
        (rho2 * v) * env,
    ], axis=0)

    # Orthogonalize against base 6 modes [S, dS/dx, dS/dy, dS/dg1, dS/dg2, dS/dlnT]
    d_dx, d_dy, d_g1, d_g2, d_T = stamp_lie_derivatives(
        jnp.asarray(mean_model), jnp.zeros((2,), dtype=jnp.float64)
    )
    base6 = np.stack([
        mean_model,
        np.asarray(d_dx),
        np.asarray(d_dy),
        np.asarray(d_g1),
        np.asarray(d_g2),
        np.asarray(d_T),
    ], axis=0).reshape(6, -1)
    # Gram-Schmidt orthonormal basis of base6
    Q_base, _ = np.linalg.qr(base6.T)

    # Project out base6 and normalize each mode to unit L2 norm matching dS/dg1 scale
    g1_norm = float(np.linalg.norm(np.asarray(d_g1)))
    out = []
    for k in range(raw.shape[0]):
        vec = raw[k].ravel()
        vec = vec - Q_base @ (Q_base.T @ vec)
        # Also orthogonalize against previously accepted higher modes
        for prev in out:
            p = prev.ravel()
            vec = vec - (np.dot(vec, p) / max(np.dot(p, p), 1e-30)) * p
        nrm = float(np.linalg.norm(vec))
        if nrm > 1e-12:
            vec = vec * (g1_norm / nrm)
        out.append(vec.reshape(n_mod, n_mod))
    return np.stack(out, axis=0)


def _extract_pca_higher_modes(
    vignets: np.ndarray,
    masks: np.ndarray,
    s0_r1a: np.ndarray,
    f_hat: np.ndarray,
    var: np.ndarray,
    offsets_opt: np.ndarray,
    train_sel: np.ndarray,
    mean_model: np.ndarray,
    sampling: float,
    n_pca: int,
    extra_ortho_native: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Extract top-K weighted PCA residual pixel modes from training stars ONLY,
    returned on the oversampled model grid ``(n_pca, n_mod, n_mod)``."""
    n_nat = vignets.shape[-1]
    n_mod = mean_model.shape[-1]
    # Shift normalized training residuals back to sub-pixel center (0, 0)
    res_tr = (vignets[train_sel] - f_hat[train_sel, None, None] * s0_r1a[train_sel]) / f_hat[train_sel, None, None]
    # Zero out masked pixels & outer region r > 14 px to keep PCA focused on PSF signal
    yy, xx = np.mgrid[:n_nat, :n_nat]
    rr = np.hypot(xx - n_nat // 2, yy - n_nat // 2)
    win = np.exp(-0.5 * np.maximum(rr - 10.0, 0.0) ** 2 / 3.0**2) * (rr <= 16.0)
    res_tr = res_tr * masks[train_sel] * win[None, :, :]
    res_cen = np.asarray(
        fourier_shift_2d(jnp.asarray(res_tr), 12, jnp.asarray(-offsets_opt[train_sel]))
    )

    # Weight each star by its total S/N (capped to avoid 1 bright star dominating PCA)
    star_w = np.clip(f_hat[train_sel] / np.median(f_hat[train_sel]), 0.1, 3.0)
    # Also reject stars with huge residual norm (outliers)
    rnorm = np.sqrt(np.mean(res_cen**2, axis=(1, 2)))
    good = rnorm < np.percentile(rnorm, 95)
    X = (res_cen[good] * star_w[good, None, None]).reshape(int(good.sum()), -1)

    # Project out native base6 [mean_nat, d/dx, d/dy, d/dg1, d/dg2, d/dlnT] (+ any physical modes)
    mean_nat = np.asarray(
        render_lanczos_batch(
            jnp.asarray(mean_model)[None], jnp.zeros((1, 2)), float(sampling), n_nat, 3
        )[0]
    )
    d_dx, d_dy, d_g1, d_g2, d_T = stamp_lie_derivatives(
        jnp.asarray(mean_nat), jnp.zeros((2,), dtype=jnp.float64)
    )
    ortho_list = [
        mean_nat,
        np.asarray(d_dx),
        np.asarray(d_dy),
        np.asarray(d_g1),
        np.asarray(d_g2),
        np.asarray(d_T),
    ]
    if extra_ortho_native is not None:
        ortho_list.extend(list(extra_ortho_native))
    Q_base, _ = np.linalg.qr(np.stack(ortho_list, axis=0).reshape(len(ortho_list), -1).T)
    X = X - (X @ Q_base) @ Q_base.T

    # Top-K right singular vectors (native grid)
    _, _, Vt = np.linalg.svd(X, full_matrices=False)
    modes_nat = Vt[:n_pca].reshape(n_pca, n_nat, n_nat)

    # Lift native-grid PCA modes onto oversampled model grid via Lanczos-3 interpolation
    g1_mod = model_basis_derivatives(jnp.asarray(mean_model))[0]
    g1_norm = float(np.linalg.norm(np.asarray(g1_mod)))
    modes_mod = np.array(
        render_lanczos_batch(
            jnp.asarray(modes_nat),
            jnp.zeros((n_pca, 2)),
            1.0 / float(sampling),
            n_mod,
            3,
        ),
        dtype=np.float64,
        copy=True,
    )
    # Normalize each mode on model grid to match dS/dg1 norm
    for k in range(n_pca):
        nrm = float(np.linalg.norm(modes_mod[k]))
        if nrm > 1e-12:
            modes_mod[k] *= g1_norm / nrm
    return modes_mod


def _fit_eb_gp_hyper(
    geom_tr_j: dict,
    y_tr_j: jnp.ndarray,
    noise_var_tr_j: jnp.ndarray,
    init_params: np.ndarray,
    kernel: str = "exp",
    aniso: bool = False,
    include_poly: bool = True,
    prior_sigma: float = 0.8,
    maxiter: int = 35,
) -> np.ndarray:
    """Empirical-Bayes MAP optimization of GP hyperparameters via JAX value_and_grad."""
    p0 = jnp.asarray(init_params, dtype=jnp.float64)
    k_base = kernel.replace("aniso_", "")
    free_idx = [0, 1, 2, 3, 4, 5, 6] if aniso else [0, 1, 2, 3, 4]
    # Weak log-normal prior around init_params prevents degenerate runs on sparse exposures
    prior_w = jnp.array([1.0, 1.0, 1.0, 0.5, 0.6, 1.5, 1.5], dtype=jnp.float64) / (prior_sigma**2)

    @jax.jit
    def _loss_and_grad(v_free):
        params = p0.at[jnp.array(free_idx)].set(v_free)
        # Soft clamp to keep Cholesky well-conditioned
        params_c = jnp.concatenate([
            jnp.clip(params[:4], -12.0, 0.0),
            jnp.clip(params[4:5], np.log(1.0), np.log(120.0)),
            jnp.clip(params[5:7], -1.2, 1.2),
        ])
        K = gp_covariance(geom_tr_j, geom_tr_j, params_c, kernel=k_base, include_poly=include_poly)
        nll = gp_marginal_nll(K, y_tr_j, noise_var_tr_j)
        reg = 0.5 * jnp.sum(prior_w * (params - p0) ** 2)
        return nll + reg

    vg = jax.jit(jax.value_and_grad(_loss_and_grad))

    def _scipy_fn(v):
        val, g = vg(jnp.asarray(v, dtype=jnp.float64))
        val_f = float(val)
        g_f = np.asarray(g, dtype=np.float64)
        if not np.isfinite(val_f) or not np.all(np.isfinite(g_f)):
            return 1e12, np.zeros_like(v)
        return val_f, g_f

    res = minimize(
        _scipy_fn,
        init_params[free_idx],
        method="L-BFGS-B",
        jac=True,
        options=dict(maxiter=maxiter, ftol=1e-6),
    )
    out = init_params.copy()
    out[free_idx] = res.x
    out[:4] = np.clip(out[:4], -12.0, 0.0)
    out[4] = np.clip(out[4], np.log(1.0), np.log(120.0))
    out[5:7] = np.clip(out[5:7], -1.2, 1.2)
    return out


def fit_rung1_exposure(
    exp: ExposureData,
    cfg: Rung1Config,
    precomp: Optional[dict] = None,
) -> dict:
    """Fit Rung 1 Fisher-optimal pixel-level PSF model on training stars of one exposure
    and predict native 51x51 stamps at all stars (with held-out reserve stars strictly unseen).

    Returns dict with:
      ``pred_native_fp``: (N, 51, 51) predicted native stamps in FP frame
      ``base_native_fp``: (N, 51, 51) psfex_joint base native stamps
      ``rc2_native_fp``:  (N, 51, 51) exact rc.2 native stamps
      ``pred_theta_cov``: (N_res, M, M) exact PSF-model posterior covariance at reserve stars
      ``loo_resid``:      (N_tr, M) exact closed-form LOO residuals on training stars
      ``loo_psf_cov``:    (N_tr, M, M) exact LOO PSF-model covariance on training stars
      ``fisher_var_ratio``: dict comparing per-star pixel-Fisher variance vs HSM variance
      ``bf_slopes``:      array of fitted brighter-fatter slopes (if enabled)
      ``hyper``:          fitted GP hyperparameters
      ``seconds``:        fit wall time
    """
    t0 = time.time()
    if precomp is None:
        precomp = render_base_and_rc2_stamps(exp, held_out=True)

    base_model = precomp["base_model"]
    sampling = float(precomp["sampling"])
    mean_model = precomp["mean_model"]
    base_theta = precomp["base_theta"]
    n_nat = exp.stamp_size

    # Training selection (matches guard_fit.py training pool: non-reserve & PSFEx-accepted & mag/snr)
    tr_mask = (~exp.reserve) & exp.acc & (exp.mag > 18.0) & (exp.mag < 22.5) & (exp.snr > 10.0)
    tr_idx = np.flatnonzero(tr_mask)
    te_idx = np.flatnonzero(exp.reserve)
    all_idx = np.arange(exp.n_stars)

    # Step 1: Initial per-star (f, dx, dy) optimization using header gain
    vig_j = jnp.asarray(exp.vignets, dtype=jnp.float64)
    msk_j = jnp.asarray(exp.masks, dtype=jnp.bool_)
    bm_j = jnp.asarray(base_model, dtype=jnp.float64)
    off_j = jnp.asarray(exp.offsets_fp, dtype=jnp.float64)
    sky_var_j = jnp.asarray(exp.sky_std**2, dtype=jnp.float64)
    inv_gain_j = jnp.asarray(cfg.gain_scale / exp.gain, dtype=jnp.float64)

    offsets_opt, f_hat, s0, var = _refine_centroids_and_flux_jax(
        vig_j, msk_j, bm_j, off_j, sky_var_j, inv_gain_j, float(cfg.c_sys), sampling, cfg.n_centroid_iters
    )

    # Empirical noise calibration on training stars only
    c_sys = cfg.c_sys
    if cfg.fit_noise_model:
        inv_g_eff, c_sys = _calibrate_empirical_noise(
            exp.vignets, exp.masks, np.asarray(s0), np.asarray(f_hat),
            exp.sky_std, exp.gain, tr_mask,
        )
        inv_gain_j = jnp.full_like(inv_gain_j, inv_g_eff)
        offsets_opt, f_hat, s0, var = _refine_centroids_and_flux_jax(
            vig_j, msk_j, bm_j, offsets_opt, sky_var_j, inv_gain_j, float(c_sys), sampling, 1
        )
    else:
        inv_g_eff = float(np.median(cfg.gain_scale / exp.gain))

    # Step 2: Build 3 core Lie-derivative templates (dS/dg1, dS/dg2, dS/d(ln T))
    # on each star's native stamp (exact around s0 at offsets_opt)
    _, _, dg1, dg2, dlnT = stamp_lie_derivatives(s0, offsets_opt)
    basis_3_native = jnp.stack([dg1, dg2, dlnT], axis=1)  # (N, 3, 51, 51)

    # Also build model-grid 3 derivatives per CCD (for exact rendering at targets)
    ccd_deriv3_mod = {}
    for c, info in exp.ccd_info.items():
        ccd_deriv3_mod[c] = np.asarray(model_basis_derivatives(jnp.asarray(info["L_glob"][0])))

    # Step 3: Compute exact Schur-complement Fisher F_s (N, 3, 3) & score h_s (N, 3)
    F3, h3, chi2_core = _schur_fisher_and_score_jax(
        vig_j, msk_j, s0, f_hat, var, basis_3_native, offsets_opt,
        cfg.marginalize_bg, float(cfg.aperture_radius),
    )

    # Filter out pathological training stars (huge initial pixel chi2 or NaN)
    F3_np = np.asarray(F3)
    h3_np = np.asarray(h3)
    chi2_np = np.asarray(chi2_core)
    f_hat_np = np.asarray(f_hat)
    tr_ok = (
        tr_mask
        & np.isfinite(chi2_np)
        & (chi2_np < 15.0)
        & (f_hat_np > 100.0)
        & np.all(np.isfinite(F3_np), axis=(1, 2))
        & np.all(np.isfinite(h3_np), axis=1)
    )
    # Safely invert per-star Fisher matrices & filter out singular/masked/outlier stars
    F3_inv, f3_spd = safe_batch_inv(F3_np, min_eig=1e-4)
    F3_inv_diag = np.diagonal(F3_inv, axis1=1, axis2=2)
    theta3_mle = np.einsum("nij,nj->ni", F3_inv, h3_np)
    tr_ok &= f3_spd & (np.abs(theta3_mle[:, 0]) < 0.12) & (np.abs(theta3_mle[:, 1]) < 0.12) & (np.abs(theta3_mle[:, 2]) < 0.40)
    tr_idx = np.flatnonzero(tr_ok)

    # Build geometry arrays for GP
    geom_all = build_geometry_arrays(exp.fx, exp.fy, exp.u_fp, exp.v_fp, exp.ccd, exp.xa, exp.ya)
    geom_tr = {k: jnp.asarray(v[tr_idx]) for k, v in geom_all.items()}
    geom_all_j = {k: jnp.asarray(v) for k, v in geom_all.items()}

    # Step 4: Brighter-fatter flux regressor (centered at median training star peak flux)
    peak_scale = float(np.max(s0[tr_idx].mean(axis=0)))
    peak_flux = f_hat_np * peak_scale  # approx peak pixel ADU
    peak_ref = float(np.median(peak_flux[tr_idx]))
    # Dimensionless centered peak brightness x_bf = (peak - peak_ref) / 10000 ADU
    x_bf_all = (peak_flux - peak_ref) / 10000.0
    x_bf_zero = (0.0 - peak_ref) / 10000.0

    # Step 5: Optional Empirical-Bayes GP hyperparameter fit on (g1, g2) and ln T
    k_base = cfg.kernel.replace("aniso_", "")
    aniso = cfg.kernel.startswith("aniso_")
    p_shape = STAR_FIELD_SHAPE_PARAMS.copy()
    p_size = STAR_FIELD_SIZE_PARAMS.copy()

    # Initial total field observations y_tot = theta_mle + base_theta
    y3_tr = theta3_mle[tr_idx] + base_theta[tr_idx]
    var_g_tr = 0.5 * (F3_inv_diag[tr_idx, 0] + F3_inv_diag[tr_idx, 1]) + cfg.shape_floor**2
    var_t_tr = F3_inv_diag[tr_idx, 2] + cfg.size_floor**2

    # Remove initial BF slope from y3_tr before EB hyper fit if BF enabled
    bf_slopes_3 = np.zeros(3, dtype=np.float64)
    if cfg.use_brighter_fatter:
        w_t = 1.0 / var_t_tr
        xb = x_bf_all[tr_idx]
        xb_m = np.average(xb, weights=w_t)
        for m_i, w_m in ((0, 1.0 / var_g_tr), (1, 1.0 / var_g_tr), (2, w_t)):
            # Use residual theta3_mle (base already removed!) for clean BF slope estimate
            r_m = theta3_mle[tr_idx, m_i]
            rm_bar = np.average(r_m, weights=w_m)
            xb_bar = np.average(xb, weights=w_m)
            bf_slopes_3[m_i] = float(
                np.sum(w_m * (xb - xb_bar) * (r_m - rm_bar))
                / np.maximum(np.sum(w_m * (xb - xb_bar) ** 2), 1e-12)
            )
        y3_tr_nobf = y3_tr - x_bf_all[tr_idx, None] * bf_slopes_3[None, :]
    else:
        y3_tr_nobf = y3_tr

    if cfg.fit_gp_hyper:
        p_shape = _fit_eb_gp_hyper(
            geom_tr, jnp.asarray(y3_tr_nobf[:, :2]), jnp.asarray(var_g_tr),
            p_shape, kernel=cfg.kernel, aniso=aniso,
        )
        p_size = _fit_eb_gp_hyper(
            geom_tr, jnp.asarray(y3_tr_nobf[:, 2:3] - np.mean(y3_tr_nobf[:, 2:3])),
            jnp.asarray(var_t_tr), p_size, kernel=cfg.kernel, aniso=aniso,
        )

    # Step 6: Build GP covariance matrices & run IRLS-weighted coupled Fisher GP solve for (g1, g2, ln T)
    K_g_tr = gp_covariance(geom_tr, geom_tr, jnp.asarray(p_shape), kernel=k_base, include_poly=True)
    K_t_tr = gp_covariance(geom_tr, geom_tr, jnp.asarray(p_size), kernel=k_base, include_poly=True)
    K_g_all = gp_covariance(geom_all_j, geom_tr, jnp.asarray(p_shape), kernel=k_base, include_poly=True)
    K_t_all = gp_covariance(geom_all_j, geom_tr, jnp.asarray(p_size), kernel=k_base, include_poly=True)
    # Prior diagonal at all points
    def _diag_k(geom, p):
        c, l, q, amp = np.exp(p[:4])
        rms2 = np.array([c**2, l**2, l**2, q**2, q**2, q**2])
        return np.sum(geom["poly"] ** 2, axis=1) + np.sum((geom["modes"] ** 2) * rms2[None, :], axis=1) + amp**2
    K_g_diag = jnp.asarray(_diag_k(geom_all, p_shape))
    K_t_diag = jnp.asarray(_diag_k(geom_all, p_size))

    K_modes_3 = jnp.stack([K_g_tr, K_g_tr, K_t_tr], axis=0)
    K_te_3 = jnp.stack([K_g_all, K_g_all, K_t_all], axis=0)
    K_diag_3 = jnp.stack([K_g_diag, K_g_diag, K_t_diag], axis=0)
    floor_3 = jnp.array([cfg.shape_floor**2, cfg.shape_floor**2, cfg.size_floor**2], dtype=jnp.float64)

    # Subtract BF contribution from h3 on training stars before GP solve
    rob_w = jnp.ones((len(tr_idx),), dtype=jnp.float64)
    # Also softly downweight stars with elevated core chi2 (>3)
    chi2_w = jnp.minimum(1.0, 3.0 / jnp.maximum(jnp.asarray(chi2_np[tr_idx]), 1.0))
    rob_w = chi2_w

    # Mean size offset anchoring (optional, like star_field.py)
    size_anchor = 0.0
    if cfg.anchor_mean_size:
        w_t = 1.0 / var_t_tr
        size_anchor = float(np.average(theta3_mle[tr_idx, 2] - x_bf_all[tr_idx] * bf_slopes_3[2], weights=w_t))

    offset_tr_3 = base_theta[tr_idx].copy()
    offset_tr_3[:, 2] -= size_anchor

    for _irls in range(max(1, cfg.n_irls)):
        # Update BF slopes jointly using GP LOO residuals if BF enabled and _irls > 0
        h3_tr_adj = F3[tr_idx] @ jnp.zeros((3,))  # placeholder shape
        if cfg.use_brighter_fatter:
            bf_shift = jnp.asarray(x_bf_all[tr_idx, None] * bf_slopes_3[None, :])
            h3_tr_adj = h3[tr_idx] - jnp.einsum("nij,nj->ni", F3[tr_idx], bf_shift)
        else:
            h3_tr_adj = h3[tr_idx]

        if cfg.coupled_fisher:
            gp3 = gp_predict_coupled_fisher(
                K_modes_3, K_te_3, K_diag_3,
                F3[tr_idx], h3_tr_adj, floor_3, rob_w,
                c_noise=1.0, offset_tr=jnp.asarray(offset_tr_3),
                cov_idx=jnp.asarray(te_idx),
            )
            loo_res = np.asarray(gp3["loo_resid"])
            loo_var_tot = np.asarray(gp3["loo_psf_cov"] + gp3["R_blocks"])
            # Mahalanobis z-score per star for Huber reweighting
            loo_tot_inv, _ = safe_batch_inv(loo_var_tot, min_eig=1e-12)
            z2 = np.einsum("ni,nij,nj->n", loo_res, loo_tot_inv, loo_res)
            z = np.sqrt(np.maximum(z2 / 3.0, 1e-12))
        else:
            # Fast decoupled fallback
            theta_adj = theta3_mle[tr_idx] - (x_bf_all[tr_idx, None] * bf_slopes_3[None, :] if cfg.use_brighter_fatter else 0.0)
            y_adj = theta_adj + offset_tr_3
            g_out = gp_predict_and_loo(K_g_tr, K_g_all, K_g_diag, jnp.asarray(y_adj[:, :2]), jnp.asarray(var_g_tr) / rob_w)
            t_out = gp_predict_and_loo(K_t_tr, K_t_all, K_t_diag, jnp.asarray(y_adj[:, 2:3]), jnp.asarray(var_t_tr) / rob_w)
            pred_cov_dec = (
                jnp.diag(jnp.array([1.0, 0.0, 0.0])) * g_out["pred_var"][te_idx, None, None]
                + jnp.diag(jnp.array([0.0, 1.0, 0.0])) * g_out["pred_var"][te_idx, None, None]
                + jnp.diag(jnp.array([0.0, 0.0, 1.0])) * t_out["pred_var"][te_idx, None, None]
            )
            gp3 = dict(
                pred_mean=jnp.concatenate([g_out["pred_mean"], t_out["pred_mean"]], axis=1),
                pred_cov=pred_cov_dec,
                loo_resid=jnp.concatenate([g_out["loo_resid"], t_out["loo_resid"]], axis=1),
                loo_psf_cov=jnp.zeros((len(tr_idx), 3, 3)),
            )
            loo_res = np.asarray(gp3["loo_resid"])
            z = np.sqrt(
                (loo_res[:, 0]**2 + loo_res[:, 1]**2) / (2.0 * np.asarray(g_out["loo_var"]))
                + loo_res[:, 2]**2 / np.asarray(t_out["loo_var"])
            ) / np.sqrt(3.0)

        huber_w = np.minimum(1.0, cfg.huber_z / np.maximum(z, 1e-6))
        rob_w = jnp.asarray(huber_w) * chi2_w

        # Refine BF slopes against GP LOO spatial prediction (removes spatial field confounding!)
        if cfg.use_brighter_fatter:
            # Spatial field LOO prediction = (theta_mle - bf_old + offset) - loo_res
            # So star_residual_minus_spatial_field = loo_res + bf_old!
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

    pred_tot_3 = np.asarray(gp3["pred_mean"])  # (N, 3) total field relative to mean (without BF)
    delta_3 = pred_tot_3 - base_theta         # (N, 3) correction to add to base_model
    if cfg.use_brighter_fatter:
        x_eval = x_bf_all if cfg.eval_bf_at_star_flux else np.full_like(x_bf_all, x_bf_zero)
        delta_3 = delta_3 + x_eval[:, None] * bf_slopes_3[None, :]

    # Assemble Rung 1a model stamps on PSFEx oversampled grid
    pred_model = base_model.copy()
    for c in exp.ccd_info:
        sel = exp.ccd == c
        if not np.any(sel):
            continue
        pred_model[sel] += np.tensordot(delta_3[sel], ccd_deriv3_mod[c], axes=(1, 0))

    # Step 7: Optional higher-order modes (physical 4th-moment/wing + weighted PCA)
    extra_modes_mod = []
    if cfg.use_phys_higher_modes:
        extra_modes_mod.append(_build_physical_higher_modes(mean_model, sampling))

    if cfg.n_pca_modes > 0:
        s0_r1a = np.asarray(
            render_lanczos_batch(jnp.asarray(pred_model), offsets_opt, sampling, n_nat, 3)
        )
        extra_nat = None
        if extra_modes_mod:
            em0 = extra_modes_mod[0]
            extra_nat = np.asarray(
                render_lanczos_batch(
                    jnp.asarray(em0), jnp.zeros((len(em0), 2)), sampling, n_nat, 3
                )
            )
        pca_mod = _extract_pca_higher_modes(
            exp.vignets, exp.masks, s0_r1a, f_hat_np, np.asarray(var),
            np.asarray(offsets_opt), tr_ok, mean_model, sampling,
            cfg.n_pca_modes, extra_ortho_native=extra_nat,
        )
        extra_modes_mod.append(pca_mod)

    bf_slopes_hi = np.zeros(0, dtype=np.float64)
    if extra_modes_mod:
        hi_mod = np.concatenate(extra_modes_mod, axis=0)  # (K_hi, n_mod, n_mod)
        K_hi = hi_mod.shape[0]
        # Render higher-order modes at every star's converged sub-pixel offset
        # Vectorize over K_hi modes (fast: each mode rendered for all N stars)
        hi_nat_list = []
        for k in range(K_hi):
            mk = jnp.broadcast_to(jnp.asarray(hi_mod[k])[None], (exp.n_stars, hi_mod.shape[1], hi_mod.shape[2]))
            hi_nat_list.append(render_lanczos_batch(mk, offsets_opt, sampling, n_nat, 3))
        hi_nat = jnp.stack(hi_nat_list, axis=1)  # (N, K_hi, 51, 51)

        # Compute exact Schur-complement Fisher for ALL (3 + K_hi) modes jointly around Rung 1a stamp!
        # Wait: marginalizing (f, dx, dy) AND projecting jointly with (dg1, dg2, dlnT) prevents
        # any higher-order mode from leaking into (g1, g2, T)!
        s0_r1a_j = render_lanczos_batch(jnp.asarray(pred_model), offsets_opt, sampling, n_nat, 3)
        _, _, dg1_a, dg2_a, dlnT_a = stamp_lie_derivatives(s0_r1a_j, offsets_opt)
        full_basis = jnp.concatenate([jnp.stack([dg1_a, dg2_a, dlnT_a], axis=1), hi_nat], axis=1)
        F_full, h_full, _ = _schur_fisher_and_score_jax(
            vig_j, msk_j, s0_r1a_j, f_hat, var, full_basis, offsets_opt,
            cfg.marginalize_bg, float(cfg.aperture_radius),
        )
        # Marginalize out the 3 core modes via Schur complement to get pure higher-order (F_hi, h_hi)
        F_aa = F_full[:, :3, :3] + 1e-8 * jnp.eye(3)[None]
        F_ab = F_full[:, :3, 3:]
        F_bb = F_full[:, 3:, 3:]
        h_a = h_full[:, :3]
        h_b = h_full[:, 3:]
        X_ab = jnp.linalg.solve(F_aa, F_ab)
        u_a = jnp.linalg.solve(F_aa, h_a[..., None])[..., 0]
        F_hi = F_bb - jnp.einsum("nki,nkj->nij", F_ab, X_ab)
        h_hi = h_b - jnp.einsum("nki,nk->ni", F_ab, u_a)

        F_hi_np = np.asarray(F_hi[tr_idx])
        h_hi_np = np.asarray(h_hi[tr_idx])
        F_hi_inv, _ = safe_batch_inv(F_hi_np, min_eig=1e-4)
        c_hi_mle = np.einsum("nij,nj->ni", F_hi_inv, h_hi_np)
        var_hi_diag = np.diagonal(F_hi_inv, axis1=1, axis2=2) + cfg.higher_floor**2
        rw_np = np.asarray(rob_w)

        # Fit each higher-order mode: constant exposure-mean bias + optional BF + EB spatial GP!
        # Using EB automatically shrinks spatially noisy modes to zero while keeping real mean/spatial wings!
        bf_slopes_hi = np.zeros(K_hi, dtype=np.float64)
        pred_hi = np.zeros((exp.n_stars, K_hi), dtype=np.float64)
        p_hi_init = np.array([np.log(0.005), np.log(0.002), np.log(0.001), np.log(0.01), np.log(30.0), 0.0, 0.0])

        for k in range(K_hi):
            wk = rw_np / var_hi_diag[:, k]
            # Clip wild stars in mode k
            ck = np.where(np.isfinite(c_hi_mle[:, k]), c_hi_mle[:, k], 0.0)
            med_k = float(np.median(ck))
            mad_k = 1.4826 * float(np.median(np.abs(ck - med_k))) + 1e-6
            in_k = np.isfinite(c_hi_mle[:, k]) & (np.abs(ck - med_k) < 5.0 * mad_k)
            if not np.any(in_k):
                continue
            wk_in = wk * in_k
            mean_k = float(np.average(ck, weights=np.maximum(wk_in, 1e-12)))
            ck_cent = ck - mean_k

            if cfg.use_brighter_fatter:
                xb = x_bf_all[tr_idx]
                xb_bar = float(np.average(xb, weights=np.maximum(wk_in, 1e-12)))
                bf_slopes_hi[k] = float(
                    np.sum(wk_in * (xb - xb_bar) * ck_cent)
                    / np.maximum(np.sum(wk_in * (xb - xb_bar) ** 2), 1e-12)
                )
                ck_cent = ck_cent - (xb - xb_bar) * bf_slopes_hi[k]

            # Fit spatial GP with EB on residual higher-order mode k (no broad deg-8 poly to prevent wing overfit)
            noise_k = jnp.asarray(var_hi_diag[:, k] / np.maximum(rw_np * np.where(in_k, 1.0, 0.01), 1e-4))
            # Check if spatial variance is statistically present (chi2/dof > 1.02) before fitting GP
            red_chi2_k = float(np.mean((ck_cent[in_k] ** 2) / var_hi_diag[in_k, k]))
            if red_chi2_k > 1.02:
                pk = _fit_eb_gp_hyper(
                    geom_tr, jnp.asarray(ck_cent[:, None]), noise_k,
                    p_hi_init, kernel="exp", aniso=False, include_poly=False,
                    prior_sigma=1.2, maxiter=25,
                )
                Kk_tr = gp_covariance(geom_tr, geom_tr, jnp.asarray(pk), kernel="exp", include_poly=False)
                Kk_all = gp_covariance(geom_all_j, geom_tr, jnp.asarray(pk), kernel="exp", include_poly=False)
                Kk_diag = jnp.full((exp.n_stars,), float(np.exp(2 * pk[0]) + np.exp(2 * pk[3])))
                out_k = gp_predict_and_loo(Kk_tr, Kk_all, Kk_diag, jnp.asarray(ck_cent[:, None]), noise_k)
                spatial_k = np.asarray(out_k["pred_mean"][:, 0])
            else:
                spatial_k = np.zeros(exp.n_stars, dtype=np.float64)

            pred_hi[:, k] = mean_k + spatial_k
            if cfg.use_brighter_fatter:
                x_eval = x_bf_all if cfg.eval_bf_at_star_flux else np.full_like(x_bf_all, x_bf_zero)
                pred_hi[:, k] += x_eval * bf_slopes_hi[k]

        pred_model = pred_model + np.tensordot(pred_hi, hi_mod, axes=(1, 0))

    # Render final native stamps at ORIGINAL star offsets (exact comparison with rc.2!)
    pred_native_fp = np.asarray(
        render_lanczos_batch(jnp.asarray(pred_model), jnp.asarray(exp.offsets_fp), sampling, n_nat, 3)
    )

    # Diagnostic: per-star pixel-Fisher noise variance on g vs star_field.py HSM noise model
    sf_var_g = (0.0022**2) + (0.985 / np.clip(exp.snr[tr_idx], 5.0, None)) ** 2
    fisher_var_g = 0.5 * (F3_inv_diag[tr_idx, 0] + F3_inv_diag[tr_idx, 1])

    return dict(
        pred_native_fp=pred_native_fp,
        base_native_fp=precomp["base_native"],
        rc2_native_fp=precomp["rc2_native"],
        pred_theta_cov=np.asarray(gp3["pred_cov"]),
        loo_resid=np.asarray(gp3["loo_resid"]),
        loo_psf_cov=np.asarray(gp3["loo_psf_cov"]),
        train_idx=tr_idx,
        reserve_idx=te_idx,
        bf_slopes_3=bf_slopes_3,
        bf_slopes_hi=bf_slopes_hi,
        inv_g_eff=inv_g_eff,
        c_sys=c_sys,
        hyper=dict(shape=p_shape.tolist(), size=p_size.tolist()),
        fisher_diag=dict(
            med_pixel_fisher_var_g_1e6=float(np.median(fisher_var_g) * 1e6),
            med_sf_hsm_var_g_1e6=float(np.median(sf_var_g) * 1e6),
            ratio_hsm_over_fisher=float(np.median(sf_var_g) / np.maximum(np.median(fisher_var_g), 1e-12)),
            frac_downweighted=float(np.mean(np.asarray(rob_w) < 0.99)),
        ),
        seconds=round(time.time() - t0, 3),
    )
