"""RUNG 1: FISHER-OPTIMAL PIXEL-LEVEL LINEAR-GAUSSIAN PSF LAYER IN JAX.

Replaces star_field.py's noisy per-star HSM FindAdaptiveMom measurements with
exact pixel-level Schur-complement Fisher sufficient statistics (F_s, h_s)
around the psfex_reg joint base stamp, with:
- Exact per-pixel sky + physical Poisson inverse variance (header GAIN, no
  bright-star c_sys distortion) inside DATASEC-cleaned star vignets,
- Joint Empirical-Bayes marginal-likelihood fitting of GP hyperparameters AND
  empirical noise scaling (c_noise, floor) so the GP never overfits training stars,
- Per-star flux and sub-pixel centroid (dx, dy) optimized via Gauss-Newton and
  analytically marginalized via exact Schur complement,
- Robust IRLS/Huber outlier downweighting + Jacobi-scaled Cholesky,
- Optional direct exposure-mean 2D pixel residual correction dP_0 via matrix-free
  CG (eliminating PSFEx's exposure-mean size and radial wing / kurtosis bias),
- Optional physical 4th-moment/wing/coma modes + clean noise-debiased split-half
  PCA modes + Huber-robust magnitude-linear brighter-fatter (T, g1, g2, rho4).
"""

from dataclasses import dataclass, field
from functools import partial
import os
import time
from typing import Optional

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

import jax
import jax.numpy as jnp
import numpy as np
from scipy.optimize import minimize

from shapepipe.modules.jax_psf_package.chromatic import (
    V_DCR_REF_ARCSEC2,
    ChromaticConfig,
    evaluate_chromatic_3,
    fit_chromatic_pixel_mode_cg,
    fit_joint_bf_and_chromatic_3,
    predict_physical_chromatic_moments,
    spectral_moments_from_colours,
)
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
    solve_weighted_pixel_image_cg,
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

    # Noise model inside pixel Fisher: var = sky_std^2 + max(f*S, 0)/gain + (c_sys*f*S)^2
    gain_scale: float = 1.0         # 1.0 = exact header GAIN (verified to 2% on faint stars)
    c_sys: float = 0.0              # 0.0 preserves bright-star Fisher information; floor lives in GP
    fit_noise_model: bool = False   # False: use exact header gain + joint GP EB (c_noise, floor)
    marginalize_bg: bool = False    # marginalize a free constant pedestal per star
    marginalize_centroid: bool = True  # marginalize (dx, dy) in Schur complement
    n_centroid_iters: int = 0       # 0 = fixed SExtractor XWIN_IMAGE origin (eliminates centroid-noise bias)
    aperture_radius: float = 10.0   # pixel radius used in Fisher accumulation (ignored if aperture_sigma_mult > 0)
    aperture_sigma_mult: float = 0.0  # if >0, adaptive r_ap = clip(mult * sigma_psf, 5.0, 12.0)

    # Exposure-mean pixel residual & higher-order modes
    fit_mean_pixel_resid: bool = False    # direct CG fit of exposure-mean 2D pixel residual dP_0 BEFORE Fisher
    use_phys_higher_modes: bool = False   # 5 physical modes: rho4, M4_1, M4_2, coma1, coma2
    n_pca_modes: int = 0                  # per-exposure weighted PCA pixel modes
    external_pca_npz: str = ""            # optional path to clean split-half PCA modes .npz
    n_ext_pca: int = 4                    # number of external PCA modes to include
    use_brighter_fatter: bool = False     # Huber magnitude-linear BF (g1, g2, ln T + higher modes)

    # GP & robustness
    kernel: str = "exp"             # "exp" | "matern32" | "aniso_exp" | "aniso_matern32"
    fit_gp_hyper: bool = True       # Empirical-Bayes per-exposure GP hyperparameters
    fit_gp_noise: bool = True       # Jointly fit (c_noise, floor) in GP marginal likelihood
    gp_eb_mode: str = "atm_and_noise"  # "noise_only" | "atm_and_noise" | "full"
    coupled_fisher: bool = True     # exact 3x3 coupled Fisher GP solve
    n_irls: int = 2                 # robust Huber IRLS iterations
    huber_z: float = 3.5            # Huber threshold on LOO Mahalanobis residual
    anchor_mean_size: bool = False  # if True, keep exposure-mean T equal to PSFEx
    shape_floor: float = 0.0022     # initial per-star g scatter floor
    size_floor: float = 0.0115      # initial per-star dT/T scatter floor
    higher_floor: float = 0.008     # per-star scatter floor for higher-order modes
    eval_bf_at_star_flux: bool = True  # True for reserve stars, False (mag_faint=23) for galaxies
    chromatic: ChromaticConfig = field(default_factory=ChromaticConfig)


def render_base_and_rc2_stamps(exp: ExposureData, held_out: bool = True):
    """Render both psfex_joint base stamps and exact rc.2 stamps in FP frame for all stars."""
    ccds = sorted(exp.ccd_info.keys())
    sampling = exp.ccd_info[ccds[0]]["sampling"]
    n_mod = exp.ccd_info[ccds[0]]["L_glob"].shape[-1]
    n_nat = exp.stamp_size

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
    """Measure noiseless (dg1, dg2, dlnT) of each CCD's base model relative to mean_model."""
    u_g, v_g = sf.grid_nodes()
    design_loc = R.ortho_design(u_g, v_g)
    zero_off = jnp.zeros((len(u_g) + 1, 2), dtype=jnp.float64)
    mean_j = jnp.asarray(mean_model)[None, :, :]

    base_theta = np.zeros((exp.n_stars, 3), dtype=np.float64)
    for c, info in exp.ccd_info.items():
        sel = exp.ccd == c
        if not np.any(sel):
            continue
        psfs_loc = np.tensordot(design_loc, info["L_loc"], axes=(1, 0))
        psfs_fp = psfs_loc[:, ::-1, ::-1] if R.is_top_ccd(c) else psfs_loc
        all_m = jnp.concatenate([jnp.asarray(psfs_fp), mean_j], axis=0)
        nat = np.asarray(render_lanczos_batch(all_m, zero_off, float(sampling), n_nat, 3))
        moms = sf.moments(nat)
        rel = sf.relative(moms[:-1], moms[-1:])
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
    ap = (jnp.hypot(xx - n_nat // 2, yy - n_nat // 2) <= 16.0).astype(jnp.float64)
    m_ap = masks.astype(jnp.float64) * ap[None, :, :]

    def _step(carry, _):
        offsets = carry
        s0 = render_lanczos_batch(base_model, offsets, sampling, n_nat, 3)
        dS_ddx, dS_ddy, _, _, _ = stamp_lie_derivatives(s0, offsets)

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


@partial(jax.jit, static_argnums=(7, 8, 9))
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
    marginalize_centroid: bool = True,
):
    """Exact per-star Schur-complement Fisher F_s (N, M, M) and score h_s (N, M)."""
    N, H, W = vignets.shape
    M = basis_stamps.shape[1]
    yy, xx = jnp.mgrid[:H, :W]
    ap = (jnp.hypot(xx - W // 2, yy - H // 2) <= aperture_radius).astype(jnp.float64)
    w_pix = (masks.astype(jnp.float64) * ap[None, :, :]) * (f_hat[:, None, None] ** 2) / var

    r = (vignets - f_hat[:, None, None] * s0) / f_hat[:, None, None]

    nuis_list = [s0]
    if marginalize_centroid:
        dS_ddx, dS_ddy, _, _, _ = stamp_lie_derivatives(s0, offsets_opt)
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
    res2_norm = ((vignets - f_hat[:, None, None] * s0) ** 2) / var
    chi2_core = jnp.sum(res2_norm * core, axis=(1, 2)) / jnp.maximum(jnp.sum(core, axis=(1, 2)), 1.0)
    return F_schur, h_schur, chi2_core


def _huber_slope(x: np.ndarray, y: np.ndarray, w: np.ndarray, huber_k: float = 2.5, n_iter: int = 5) -> float:
    """Huber-robust weighted linear regression slope dy/dx (immune to saturated outliers)."""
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


def _build_physical_higher_modes(mean_model: np.ndarray, sampling: float) -> np.ndarray:
    """5 physical higher-order pixel templates on oversampled grid, strictly orthogonalized
    against [S, dS/dx, dS/dy, dS/dg1, dS/dg2, dS/d(ln T)]:
      rho4, M4_1, M4_2, coma_x, coma_y.
    """
    n_mod = mean_model.shape[-1]
    yy, xx = np.mgrid[:n_mod, :n_mod]
    x = (xx - n_mod // 2) * sampling
    y = (yy - n_mod // 2) * sampling
    r2 = x * x + y * y
    w_pos = np.maximum(mean_model, 0.0) * (r2 < 100.0)
    sig2 = max(float(np.sum(w_pos * r2) / max(np.sum(w_pos), 1e-12)) / 2.0, 1.0)
    u = x / np.sqrt(sig2)
    v = y / np.sqrt(sig2)
    rho2 = u * u + v * v

    env = mean_model * np.exp(-0.02 * rho2)
    raw = np.stack([
        (rho2 * rho2) * env,
        (u**4 - v**4) * env,
        2.0 * (u**3 * v + u * v**3) * env,
        (rho2 * u) * env,
        (rho2 * v) * env,
    ], axis=0)

    d_dx, d_dy, d_g1, d_g2, d_T = stamp_lie_derivatives(
        jnp.asarray(mean_model), jnp.zeros((2,), dtype=jnp.float64)
    )
    base6 = np.stack([
        mean_model, np.asarray(d_dx), np.asarray(d_dy),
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
            vec = vec * (g1_norm / nrm)
        out.append(vec.reshape(n_mod, n_mod))
    return np.stack(out, axis=0)


def _load_external_pca_modes(
    npz_path: str,
    n_modes: int,
    mean_model: np.ndarray,
    sampling: float,
    n_nat: int,
    extra_ortho_mod: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Load clean split-half PCA modes (25x25 native) from fourth-moment-and-bin4-leakage,
    zero-pad to n_nat, lift to oversampled model grid, and orthogonalize against base 6.
    """
    z = np.load(npz_path)
    key = "ccd_modes_top6" if "ccd_modes_top6" in z.files else "exp_modes_top6"
    raw = np.asarray(z[key], dtype=np.float64)[:n_modes]
    k_in, h0, w0 = raw.shape
    pad_y = (n_nat - h0) // 2
    pad_x = (n_nat - w0) // 2
    modes_nat = np.zeros((k_in, n_nat, n_nat), dtype=np.float64)
    modes_nat[:, pad_y : pad_y + h0, pad_x : pad_x + w0] = raw

    n_mod = mean_model.shape[-1]
    modes_mod = np.array(
        render_lanczos_batch(
            jnp.asarray(modes_nat),
            jnp.zeros((k_in, 2)),
            1.0 / float(sampling),
            n_mod,
            3,
        ),
        dtype=np.float64,
        copy=True,
    )
    d_dx, d_dy, d_g1, d_g2, d_T = stamp_lie_derivatives(
        jnp.asarray(mean_model), jnp.zeros((2,), dtype=jnp.float64)
    )
    ortho_list = [
        mean_model, np.asarray(d_dx), np.asarray(d_dy),
        np.asarray(d_g1), np.asarray(d_g2), np.asarray(d_T),
    ]
    if extra_ortho_mod is not None:
        ortho_list.extend(list(extra_ortho_mod))
    Q_base, _ = np.linalg.qr(np.stack(ortho_list, axis=0).reshape(len(ortho_list), -1).T)
    g1_norm = float(np.linalg.norm(np.asarray(d_g1)))

    out = []
    for k in range(k_in):
        vec = modes_mod[k].ravel()
        vec = vec - Q_base @ (Q_base.T @ vec)
        for prev in out:
            p = prev.ravel()
            vec = vec - (np.dot(vec, p) / max(np.dot(p, p), 1e-30)) * p
        nrm = float(np.linalg.norm(vec))
        if nrm > 1e-12:
            vec *= g1_norm / nrm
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
    """Extract top-K weighted PCA residual pixel modes from clean training stars ONLY."""
    n_nat = vignets.shape[-1]
    n_mod = mean_model.shape[-1]
    res_tr = (vignets[train_sel] - f_hat[train_sel, None, None] * s0_r1a[train_sel]) / f_hat[train_sel, None, None]
    yy, xx = np.mgrid[:n_nat, :n_nat]
    rr = np.hypot(xx - n_nat // 2, yy - n_nat // 2)
    win = np.exp(-0.5 * np.maximum(rr - 10.0, 0.0) ** 2 / 3.0**2) * (rr <= 16.0)
    res_tr = res_tr * masks[train_sel] * win[None, :, :]
    res_cen = np.asarray(
        fourier_shift_2d(jnp.asarray(res_tr), 12, jnp.asarray(-offsets_opt[train_sel]))
    )

    star_w = np.clip(f_hat[train_sel] / np.median(f_hat[train_sel]), 0.1, 3.0)
    rnorm = np.sqrt(np.mean(res_cen**2, axis=(1, 2)))
    good = rnorm < np.percentile(rnorm, 95)
    X = (res_cen[good] * star_w[good, None, None]).reshape(int(good.sum()), -1)

    mean_nat = np.asarray(
        render_lanczos_batch(
            jnp.asarray(mean_model)[None], jnp.zeros((1, 2)), float(sampling), n_nat, 3
        )[0]
    )
    d_dx, d_dy, d_g1, d_g2, d_T = stamp_lie_derivatives(
        jnp.asarray(mean_nat), jnp.zeros((2,), dtype=jnp.float64)
    )
    ortho_list = [
        mean_nat, np.asarray(d_dx), np.asarray(d_dy),
        np.asarray(d_g1), np.asarray(d_g2), np.asarray(d_T),
    ]
    if extra_ortho_native is not None:
        ortho_list.extend(list(extra_ortho_native))
    Q_base, _ = np.linalg.qr(np.stack(ortho_list, axis=0).reshape(len(ortho_list), -1).T)
    X = X - (X @ Q_base) @ Q_base.T

    _, _, Vt = np.linalg.svd(X, full_matrices=False)
    modes_nat = Vt[:n_pca].reshape(n_pca, n_nat, n_nat)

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
    for k in range(n_pca):
        nrm = float(np.linalg.norm(modes_mod[k]))
        if nrm > 1e-12:
            modes_mod[k] *= g1_norm / nrm
    return modes_mod


def _fit_eb_gp_and_noise(
    geom_tr_j: dict,
    y_tr_j: jnp.ndarray,
    fisher_var_tr_j: jnp.ndarray,
    init_params: np.ndarray,
    init_c_noise: float = 1.0,
    init_floor: float = 0.0022,
    kernel: str = "exp",
    aniso: bool = False,
    include_poly: bool = True,
    fit_signal: bool = True,
    fit_noise: bool = True,
    fit_ccd_jumps: bool = True,
    prior_sigma: float = 0.9,
    maxiter: int = 35,
):
    """Joint Empirical-Bayes MAP optimization of GP signal hyperparams AND (c_noise, floor).

    Parameter vector length 9:
      ``[log_c, log_l, log_q, log_amp, log_theta, a1, a2, log_c_noise, log_floor]``
    where ``noise_var = exp(log_c_noise) * fisher_var_tr + exp(2 * log_floor)``.
    """
    full0 = np.concatenate([init_params, [np.log(max(init_c_noise, 1e-3)), np.log(max(init_floor, 1e-5))]])
    p0 = jnp.asarray(full0, dtype=jnp.float64)
    k_base = kernel.replace("aniso_", "")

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

    prior_w = jnp.array([2.5, 2.5, 4.0, 0.5, 0.6, 1.5, 1.5, 0.5, 0.5], dtype=jnp.float64) / (prior_sigma**2)
    free_idx_j = jnp.array(free_idx)

    @jax.jit
    def _loss_and_grad(v_free):
        vec = p0.at[free_idx_j].set(v_free)
        sig_p = jnp.concatenate([
            jnp.clip(vec[:4], -12.0, 0.0),
            jnp.clip(vec[4:5], np.log(1.0), np.log(120.0)),
            jnp.clip(vec[5:7], -1.2, 1.2),
        ])
        c_n = jnp.exp(jnp.clip(vec[7], np.log(0.25), np.log(6.0)))
        fl = jnp.exp(jnp.clip(vec[8], np.log(1e-4), np.log(0.15)))
        noise_var = c_n * fisher_var_tr_j + fl * fl
        K = gp_covariance(geom_tr_j, geom_tr_j, sig_p, kernel=k_base, include_poly=include_poly)
        nll = gp_marginal_nll(K, y_tr_j, noise_var)
        reg = 0.5 * jnp.sum(prior_w * (vec - p0) ** 2)
        return nll + reg

    vg = jax.jit(jax.value_and_grad(_loss_and_grad))

    def _scipy_fn(v):
        val, g = vg(jnp.asarray(v, dtype=jnp.float64))
        vf, gf = float(val), np.asarray(g, dtype=np.float64)
        if not np.isfinite(vf) or not np.all(np.isfinite(gf)):
            return 1e12, np.zeros_like(v)
        return vf, gf

    res = minimize(
        _scipy_fn,
        full0[free_idx],
        method="L-BFGS-B",
        jac=True,
        options=dict(maxiter=maxiter, ftol=1e-6),
    )
    out = full0.copy()
    out[free_idx] = res.x
    out[:4] = np.clip(out[:4], -12.0, 0.0)
    out[4] = np.clip(out[4], np.log(1.0), np.log(120.0))
    out[5:7] = np.clip(out[5:7], -1.2, 1.2)
    c_noise = float(np.exp(np.clip(out[7], np.log(0.25), np.log(6.0))))
    floor = float(np.exp(np.clip(out[8], np.log(1e-4), np.log(0.15))))
    return out[:7], c_noise, floor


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
    """Compatibility wrapper fitting GP signal hyperparams at fixed noise_var."""
    params, _, _ = _fit_eb_gp_and_noise(
        geom_tr_j, y_tr_j, noise_var_tr_j, init_params,
        init_c_noise=1.0, init_floor=1e-6,
        kernel=kernel, aniso=aniso, include_poly=include_poly,
        fit_signal=True, fit_noise=False, prior_sigma=prior_sigma, maxiter=maxiter,
    )
    return params


def _resolve_exposure_chromatic(
    exp: ExposureData,
    mean_model: np.ndarray,
    sampling: float,
    n_nat: int,
    chrom_cfg: ChromaticConfig,
) -> dict:
    """Resolve per-star spectral moments ``(b_ln, v_dcr_45, chrom_valid)``, exposure
    observing geometry ``(tan2_z, dcr_u1, dcr_u2)``, and median HSM ``T_psf_arcsec2``.
    """
    N = exp.n_stars
    if exp.b_ln is not None and exp.v_dcr_45 is not None:
        b_ln = np.asarray(exp.b_ln, dtype=np.float64)
        v_dcr = np.asarray(exp.v_dcr_45, dtype=np.float64)
        valid = (
            np.asarray(exp.chrom_valid, dtype=bool)
            if exp.chrom_valid is not None
            else (np.isfinite(b_ln) & np.isfinite(v_dcr))
        )
    elif exp.r_i is not None or exp.g_r is not None or exp.g_i is not None:
        moms = spectral_moments_from_colours(r_i=exp.r_i, g_r=exp.g_r, g_i=exp.g_i)
        b_ln = moms["b_ln"]
        v_dcr = moms["v_dcr_45"]
        valid = np.zeros(N, dtype=bool)
        for arr in (exp.r_i, exp.g_r, exp.g_i):
            if arr is not None:
                valid |= np.isfinite(arr)
        if exp.chrom_valid is not None:
            valid &= np.asarray(exp.chrom_valid, dtype=bool)
    else:
        b_ln = np.full(N, chrom_cfg.ref_b_ln, dtype=np.float64)
        v_dcr = np.full(N, chrom_cfg.ref_v_dcr_45, dtype=np.float64)
        valid = np.zeros(N, dtype=bool)

    b_ln = np.where(valid, b_ln, chrom_cfg.ref_b_ln)
    v_dcr = np.where(valid, v_dcr, chrom_cfg.ref_v_dcr_45)

    # Exposure observing geometry (defaults to zenith=0 if unavailable)
    geom = exp.obs_geom or {}
    tan2_z = float(geom.get("tan2_z", 0.0))
    dcr_u1 = float(geom.get("dcr_u1", 0.0))
    dcr_u2 = float(geom.get("dcr_u2", 0.0))

    # Measure exposure-mean HSM T_psf [arcsec^2] from mean_model
    mean_nat = np.asarray(
        render_lanczos_batch(jnp.asarray(mean_model)[None], jnp.zeros((1, 2)), sampling, n_nat, 3)[0]
    )
    T_psf = 0.18
    try:
        import galsim
        m = galsim.hsm.FindAdaptiveMom(galsim.Image(np.ascontiguousarray(mean_nat, dtype=np.float64)), strict=False)
        if not m.error_message and np.isfinite(m.moments_sigma):
            T_psf = float(2.0 * (m.moments_sigma * 0.187) ** 2)
    except Exception:
        yy0, xx0 = np.mgrid[:n_nat, :n_nat]
        r2_0 = (xx0 - n_nat // 2) ** 2 + (yy0 - n_nat // 2) ** 2
        w0 = np.maximum(mean_nat, 0.0) * (r2_0 < 36.0)
        sig_px = np.sqrt(max(float(np.sum(w0 * r2_0) / max(np.sum(w0), 1e-12)) / 2.0, 0.8))
        T_psf = float(2.0 * (sig_px * 0.187) ** 2)

    return dict(
        b_ln=b_ln,
        v_dcr_45=v_dcr,
        valid=valid,
        tan2_z=tan2_z,
        dcr_u1=dcr_u1,
        dcr_u2=dcr_u2,
        T_psf=max(T_psf, 0.03),
    )


def fit_rung1_exposure(
    exp: ExposureData,
    cfg: Rung1Config,
    precomp: Optional[dict] = None,
    train_subset: Optional[np.ndarray] = None,
) -> dict:
    """Fit Rung 1 Fisher-optimal pixel-level PSF model on training stars of one exposure.

    If ``train_subset`` (boolean mask of length ``exp.n_stars``) is provided,
    training is restricted to ``train_subset`` (e.g. a disjoint star-split half
    A or B) while still predicting at all stars and returning posterior
    covariances at ``exp.reserve``.
    """
    t0 = time.time()
    if precomp is None:
        precomp = render_base_and_rc2_stamps(exp, held_out=True)

    base_model = precomp["base_model"].copy()
    sampling = float(precomp["sampling"])
    mean_model = precomp["mean_model"].copy()
    base_theta = precomp["base_theta"]
    n_nat = exp.stamp_size
    n_mod = base_model.shape[-1]

    tr_mask = (~exp.reserve) & exp.acc & (exp.mag > 18.0) & (exp.mag < 22.5) & (exp.snr > 10.0)
    if train_subset is not None:
        tr_mask = tr_mask & np.asarray(train_subset, dtype=bool)
    te_idx = np.flatnonzero(exp.reserve)

    # Seeing-adaptive aperture radius (if configured) from exposure-mean PSF sigma
    r_ap = float(cfg.aperture_radius)
    if cfg.aperture_sigma_mult > 0.0:
        mean_nat0 = np.asarray(
            render_lanczos_batch(jnp.asarray(mean_model)[None], jnp.zeros((1, 2)), sampling, n_nat, 3)[0]
        )
        yy0, xx0 = np.mgrid[:n_nat, :n_nat]
        r2_0 = (xx0 - n_nat // 2) ** 2 + (yy0 - n_nat // 2) ** 2
        w0 = np.maximum(mean_nat0, 0.0) * (r2_0 < 36.0)
        sig_psf = np.sqrt(max(float(np.sum(w0 * r2_0) / max(np.sum(w0), 1e-12)) / 2.0, 0.8))
        r_ap = float(np.clip(cfg.aperture_sigma_mult * sig_psf, 5.0, 12.0))

    # Step 1: Per-star (f, dx, dy) optimization with exact header gain
    vig_j = jnp.asarray(exp.vignets, dtype=jnp.float64)
    msk_j = jnp.asarray(exp.masks, dtype=jnp.bool_)
    bm_j = jnp.asarray(base_model, dtype=jnp.float64)
    off_j = jnp.asarray(exp.offsets_fp, dtype=jnp.float64)
    sky_var_j = jnp.asarray(exp.sky_std**2, dtype=jnp.float64)
    inv_gain_j = jnp.asarray(cfg.gain_scale / exp.gain, dtype=jnp.float64)
    inv_g_eff = float(np.median(cfg.gain_scale / exp.gain))
    c_sys = float(cfg.c_sys)

    offsets_opt, f_hat, s0, var = _refine_centroids_and_flux_jax(
        vig_j, msk_j, bm_j, off_j, sky_var_j, inv_gain_j, c_sys, sampling, cfg.n_centroid_iters
    )

    # Optional Step 1b: Direct CG exposure-mean 2D pixel residual dP_0 BEFORE Fisher!
    # Removes PSFEx's exposure-mean radial wing, kurtosis, and size bias up front so
    # s0 matches the real star radial profile before (g1, g2, lnT) Fisher is accumulated,
    # and never perturbs the post-GP ellipticity solution.
    dP0_np = np.zeros((n_mod, n_mod), dtype=np.float64)
    if cfg.fit_mean_pixel_resid:
        yy, xx = np.mgrid[:n_nat, :n_nat]
        ap_cg = (np.hypot(xx - n_nat // 2, yy - n_nat // 2) <= 18.0)
        tr_cg0 = np.flatnonzero(tr_mask & (np.asarray(f_hat) > 100.0))
        r2_0 = np.mean(
            ((exp.vignets[tr_cg0] - np.asarray(f_hat[tr_cg0])[:, None, None] * np.asarray(s0[tr_cg0])) ** 2)
            / np.asarray(var[tr_cg0]),
            axis=(1, 2),
        )
        tr_cg = tr_cg0[r2_0 < np.percentile(r2_0, 92)]
        w_tr_cg = (msk_j[tr_cg].astype(jnp.float64) * jnp.asarray(ap_cg)[None]) / var[tr_cg]
        res_tr_cg = vig_j[tr_cg] - f_hat[tr_cg, None, None] * s0[tr_cg]
        dP0 = solve_weighted_pixel_image_cg(
            res_tr_cg, w_tr_cg, f_hat[tr_cg], offsets_opt[tr_cg],
            lap_reg=2e-3, outer_reg=5e-2, n_mod=n_mod, sampling=sampling, a=3, maxiter=25,
        )
        # Strictly orthogonalize dP0 against [mean_model, d/dx, d/dy, d/dg1, d/dg2, d/dlnT]
        # so dP0 is pure radial-wing/higher-order profile correction with zero (flux, centroid, g1, g2, T) shift
        d_dx0, d_dy0, d_g10, d_g20, d_T0 = stamp_lie_derivatives(
            jnp.asarray(mean_model), jnp.zeros((2,), dtype=jnp.float64)
        )
        Q_b6, _ = np.linalg.qr(
            np.stack([
                mean_model, np.asarray(d_dx0), np.asarray(d_dy0),
                np.asarray(d_g10), np.asarray(d_g20), np.asarray(d_T0),
            ], axis=0).reshape(6, -1).T
        )
        v_dp = np.asarray(dP0).ravel()
        dP0_np = (v_dp - Q_b6 @ (Q_b6.T @ v_dp)).reshape(n_mod, n_mod)
        base_model = base_model + dP0_np[None, :, :]
        mean_model = mean_model + dP0_np
        bm_j = jnp.asarray(base_model, dtype=jnp.float64)
        offsets_opt, f_hat, s0, var = _refine_centroids_and_flux_jax(
            vig_j, msk_j, bm_j, off_j, sky_var_j, inv_gain_j, c_sys, sampling, cfg.n_centroid_iters
        )

    # Step 2: Core 3 Lie derivatives + exact Schur-complement Fisher F_s, h_s
    _, _, dg1, dg2, dlnT = stamp_lie_derivatives(s0, offsets_opt)
    basis_3_native = jnp.stack([dg1, dg2, dlnT], axis=1)

    ccd_deriv3_mod = {
        c: np.asarray(model_basis_derivatives(jnp.asarray(info["L_glob"][0] + dP0_np)))
        for c, info in exp.ccd_info.items()
    }

    F3, h3, chi2_core = _schur_fisher_and_score_jax(
        vig_j, msk_j, s0, f_hat, var, basis_3_native, offsets_opt,
        cfg.marginalize_bg, r_ap, cfg.marginalize_centroid,
    )

    F3_np = np.asarray(F3)
    h3_np = np.asarray(h3)
    chi2_np = np.asarray(chi2_core)
    f_hat_np = np.asarray(f_hat)

    F3_inv, f3_spd = safe_batch_inv(F3_np, min_eig=1e-4)
    F3_inv_diag = np.diagonal(F3_inv, axis1=1, axis2=2)
    theta3_mle = np.einsum("nij,nj->ni", F3_inv, h3_np)

    tr_ok = (
        tr_mask
        & f3_spd
        & np.isfinite(chi2_np)
        & (chi2_np < 15.0)
        & (f_hat_np > 100.0)
        & np.all(np.isfinite(theta3_mle), axis=1)
        & (np.abs(theta3_mle[:, 0]) < 0.10)
        & (np.abs(theta3_mle[:, 1]) < 0.10)
        & (np.abs(theta3_mle[:, 2]) < 0.35)
    )
    tr_idx = np.flatnonzero(tr_ok)

    geom_all = build_geometry_arrays(exp.fx, exp.fy, exp.u_fp, exp.v_fp, exp.ccd, exp.xa, exp.ya)
    geom_tr = {k: jnp.asarray(v[tr_idx]) for k, v in geom_all.items()}
    geom_all_j = {k: jnp.asarray(v) for k, v in geom_all.items()}

    # Flux-linear brighter-fatter regressor normalized to per-mag slope units at mag_ref = 20.0:
    #   x_bf(mag) = (1 - 10^{-0.4 * (mag - mag_ref)}) / (0.4 * ln 10)
    # Near mag_ref, dx_bf/dmag = +1; as flux F -> 0 (faint galaxies), x_bf -> +1 / (0.4 ln 10) = +1.0857
    # rather than diverging linearly in magnitude (which overshoots F -> 0 by ~2.8x at mag = 23).
    mag_ref = 20.0
    bf_norm = 0.4 * np.log(10.0)
    x_bf_all = (1.0 - np.power(10.0, -0.4 * np.clip(exp.mag - mag_ref, -2.5, 10.0))) / bf_norm
    x_bf_faint = 1.0 / bf_norm  # exact physical zero-flux (F -> 0) asymptote (+1.0857)
    bf_fit_mask = (exp.mag[tr_idx] > 18.3) & (exp.mag[tr_idx] < 22.3)

    fisher_var_g_tr = 0.5 * (F3_inv_diag[tr_idx, 0] + F3_inv_diag[tr_idx, 1])
    fisher_var_t_tr = F3_inv_diag[tr_idx, 2]

    use_chrom = cfg.chromatic.mode != "none"
    chrom_ctx = (
        _resolve_exposure_chromatic(exp, mean_model, sampling, n_nat, cfg.chromatic)
        if use_chrom
        else None
    )
    chrom_fit = dict(
        bf_slopes_3=np.zeros(3, dtype=np.float64),
        chrom_delta_coef=np.zeros((3, 3 if cfg.chromatic.fit_fp_wedge else 1), dtype=np.float64),
        chrom_ccd_coef={},
    )

    # Initial Huber-robust BF (and optional joint chromatic) slopes
    bf_slopes_3 = np.zeros(3, dtype=np.float64)
    if use_chrom:
        w3_init = np.column_stack([
            1.0 / (fisher_var_g_tr + cfg.shape_floor**2),
            1.0 / (fisher_var_g_tr + cfg.shape_floor**2),
            1.0 / (fisher_var_t_tr + cfg.size_floor**2),
        ])
        chrom_fit = fit_joint_bf_and_chromatic_3(
            theta3_mle[tr_idx], w3_init, x_bf_all[tr_idx], bf_fit_mask,
            chrom_ctx["b_ln"][tr_idx], chrom_ctx["v_dcr_45"][tr_idx],
            exp.xa[tr_idx], exp.ya[tr_idx], exp.ccd[tr_idx],
            chrom_ctx["tan2_z"], chrom_ctx["dcr_u1"], chrom_ctx["dcr_u2"], chrom_ctx["T_psf"],
            use_bf=cfg.use_brighter_fatter, chrom_cfg=cfg.chromatic,
            chrom_valid=chrom_ctx["valid"][tr_idx],
        )
        bf_slopes_3 = chrom_fit["bf_slopes_3"].copy()
    elif cfg.use_brighter_fatter:
        for m_i, fv in ((0, fisher_var_g_tr), (1, fisher_var_g_tr), (2, fisher_var_t_tr)):
            fl0 = cfg.shape_floor if m_i < 2 else cfg.size_floor
            w_m = np.where(bf_fit_mask, 1.0 / (fv + fl0**2), 0.0)
            bf_slopes_3[m_i] = _huber_slope(x_bf_all[tr_idx], theta3_mle[tr_idx, m_i], w_m)

    # Step 3: Joint Empirical-Bayes fit of GP signal hyperparams AND (c_noise, floor)!
    k_base = cfg.kernel.replace("aniso_", "")
    aniso = cfg.kernel.startswith("aniso_")
    p_shape = STAR_FIELD_SHAPE_PARAMS.copy()
    p_size = STAR_FIELD_SIZE_PARAMS.copy()
    c_noise_g, floor_g = 1.0, float(cfg.shape_floor)
    c_noise_t, floor_t = 1.0, float(cfg.size_floor)

    y3_tr_nobf = theta3_mle[tr_idx] + base_theta[tr_idx]
    if cfg.use_brighter_fatter:
        y3_tr_nobf = y3_tr_nobf - x_bf_all[tr_idx, None] * bf_slopes_3[None, :]
    if use_chrom:
        chrom_tr_init = evaluate_chromatic_3(
            chrom_ctx["b_ln"][tr_idx], chrom_ctx["v_dcr_45"][tr_idx],
            exp.xa[tr_idx], exp.ya[tr_idx], exp.ccd[tr_idx],
            chrom_ctx["tan2_z"], chrom_ctx["dcr_u1"], chrom_ctx["dcr_u2"], chrom_ctx["T_psf"],
            chrom_fit, cfg.chromatic, chrom_valid=chrom_ctx["valid"][tr_idx],
        )
        y3_tr_nobf = y3_tr_nobf - chrom_tr_init

    if cfg.fit_gp_hyper or cfg.fit_gp_noise:
        fit_sig = cfg.fit_gp_hyper and (cfg.gp_eb_mode != "noise_only")
        fit_ccd = cfg.gp_eb_mode == "full"
        p_shape, c_noise_g, floor_g = _fit_eb_gp_and_noise(
            geom_tr, jnp.asarray(y3_tr_nobf[:, :2]), jnp.asarray(fisher_var_g_tr),
            p_shape, init_c_noise=1.0, init_floor=cfg.shape_floor,
            kernel=cfg.kernel, aniso=aniso, include_poly=True,
            fit_signal=fit_sig, fit_noise=cfg.fit_gp_noise, fit_ccd_jumps=fit_ccd,
        )
        p_size, c_noise_t, floor_t = _fit_eb_gp_and_noise(
            geom_tr, jnp.asarray(y3_tr_nobf[:, 2:3] - np.mean(y3_tr_nobf[:, 2:3])),
            jnp.asarray(fisher_var_t_tr),
            p_size, init_c_noise=1.0, init_floor=cfg.size_floor,
            kernel=cfg.kernel, aniso=aniso, include_poly=True,
            fit_signal=fit_sig, fit_noise=cfg.fit_gp_noise, fit_ccd_jumps=fit_ccd,
        )

    # Step 4: Coupled 3-mode Fisher GP solve with Jacobi-scaled Cholesky + Huber IRLS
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
    K_diag_3 = jnp.stack([
        jnp.asarray(_diag_k(geom_all, p_shape)),
        jnp.asarray(_diag_k(geom_all, p_shape)),
        jnp.asarray(_diag_k(geom_all, p_size)),
    ], axis=0)
    floor_3 = jnp.array([floor_g**2, floor_g**2, floor_t**2], dtype=jnp.float64)
    c_noise_3 = jnp.array([c_noise_g, c_noise_g, c_noise_t], dtype=jnp.float64)

    chi2_w = jnp.minimum(1.0, 3.0 / jnp.maximum(jnp.asarray(chi2_np[tr_idx]), 1.0))
    rob_w = chi2_w

    size_anchor = 0.0
    if cfg.anchor_mean_size:
        w_t = 1.0 / (c_noise_t * fisher_var_t_tr + floor_t**2)
        size_anchor = float(np.average(theta3_mle[tr_idx, 2] - x_bf_all[tr_idx] * bf_slopes_3[2], weights=w_t))

    offset_tr_3 = base_theta[tr_idx].copy()
    offset_tr_3[:, 2] -= size_anchor

    for _irls in range(max(1, cfg.n_irls)):
        total_shift_np = np.zeros((len(tr_idx), 3), dtype=np.float64)
        if cfg.use_brighter_fatter:
            total_shift_np = total_shift_np + x_bf_all[tr_idx, None] * bf_slopes_3[None, :]
        if use_chrom:
            chrom_shift_tr = evaluate_chromatic_3(
                chrom_ctx["b_ln"][tr_idx], chrom_ctx["v_dcr_45"][tr_idx],
                exp.xa[tr_idx], exp.ya[tr_idx], exp.ccd[tr_idx],
                chrom_ctx["tan2_z"], chrom_ctx["dcr_u1"], chrom_ctx["dcr_u2"], chrom_ctx["T_psf"],
                chrom_fit, cfg.chromatic, chrom_valid=chrom_ctx["valid"][tr_idx],
            )
            total_shift_np = total_shift_np + chrom_shift_tr
        if cfg.use_brighter_fatter or use_chrom:
            h3_tr_adj = h3[tr_idx] - jnp.einsum("nij,nj->ni", F3[tr_idx], jnp.asarray(total_shift_np))
        else:
            h3_tr_adj = h3[tr_idx]

        gp3 = gp_predict_coupled_fisher(
            K_modes_3, K_te_3, K_diag_3,
            F3[tr_idx], h3_tr_adj, floor_3, rob_w,
            c_noise=c_noise_3, offset_tr=jnp.asarray(offset_tr_3),
            cov_idx=jnp.asarray(te_idx),
        )
        loo_res = np.asarray(gp3["loo_resid"])
        loo_var_tot = np.asarray(gp3["loo_psf_cov"] + gp3["R_blocks"])
        loo_tot_inv, _ = safe_batch_inv(loo_var_tot, min_eig=1e-12)
        z2 = np.einsum("ni,nij,nj->n", loo_res, loo_tot_inv, loo_res)
        z = np.sqrt(np.maximum(z2 / 3.0, 1e-12))
        rob_w = jnp.asarray(np.minimum(1.0, cfg.huber_z / np.maximum(z, 1e-6))) * chi2_w

        if use_chrom:
            res_for_joint = loo_res + total_shift_np
            rw = np.asarray(rob_w)
            w3_irls = np.column_stack([
                rw / (c_noise_g * fisher_var_g_tr + floor_g**2),
                rw / (c_noise_g * fisher_var_g_tr + floor_g**2),
                rw / (c_noise_t * fisher_var_t_tr + floor_t**2),
            ])
            chrom_fit = fit_joint_bf_and_chromatic_3(
                res_for_joint, w3_irls, x_bf_all[tr_idx], bf_fit_mask,
                chrom_ctx["b_ln"][tr_idx], chrom_ctx["v_dcr_45"][tr_idx],
                exp.xa[tr_idx], exp.ya[tr_idx], exp.ccd[tr_idx],
                chrom_ctx["tan2_z"], chrom_ctx["dcr_u1"], chrom_ctx["dcr_u2"], chrom_ctx["T_psf"],
                use_bf=cfg.use_brighter_fatter, chrom_cfg=cfg.chromatic,
                chrom_valid=chrom_ctx["valid"][tr_idx],
            )
            bf_slopes_3 = chrom_fit["bf_slopes_3"].copy()
        elif cfg.use_brighter_fatter:
            res_for_bf = loo_res + x_bf_all[tr_idx, None] * bf_slopes_3[None, :]
            rw = np.asarray(rob_w)
            for m_i, (cn, fv, fl) in (
                (0, (c_noise_g, fisher_var_g_tr, floor_g)),
                (1, (c_noise_g, fisher_var_g_tr, floor_g)),
                (2, (c_noise_t, fisher_var_t_tr, floor_t)),
            ):
                w_m = np.where(bf_fit_mask, rw / (cn * fv + fl**2), 0.0)
                bf_slopes_3[m_i] = _huber_slope(x_bf_all[tr_idx], res_for_bf[:, m_i], w_m)

    pred_tot_3 = np.asarray(gp3["pred_mean"])
    delta_3 = pred_tot_3 - base_theta
    if cfg.use_brighter_fatter:
        x_eval = x_bf_all if cfg.eval_bf_at_star_flux else np.full_like(x_bf_all, x_bf_faint)
        delta_3 = delta_3 + x_eval[:, None] * bf_slopes_3[None, :]
    if use_chrom:
        delta_chrom_all = evaluate_chromatic_3(
            chrom_ctx["b_ln"], chrom_ctx["v_dcr_45"],
            exp.xa, exp.ya, exp.ccd,
            chrom_ctx["tan2_z"], chrom_ctx["dcr_u1"], chrom_ctx["dcr_u2"], chrom_ctx["T_psf"],
            chrom_fit, cfg.chromatic, chrom_valid=chrom_ctx["valid"],
        )
        delta_3 = delta_3 + delta_chrom_all

    pred_model = base_model.copy()
    for c in exp.ccd_info:
        sel = exp.ccd == c
        if not np.any(sel):
            continue
        pred_model[sel] += np.tensordot(delta_3[sel], ccd_deriv3_mod[c], axes=(1, 0))

    # Optional regularized 2D pixel-space chromatic basis mode dP/d(b_ln) (strictly orthogonalized!)
    chrom_dP_dc = np.zeros((n_mod, n_mod), dtype=np.float64)
    if use_chrom and (cfg.chromatic.mode == "phys_pixel" or cfg.chromatic.fit_pixel_mode):
        s_cur_tr = np.asarray(
            render_lanczos_batch(jnp.asarray(pred_model[tr_idx]), offsets_opt[tr_idx], sampling, n_nat, 3)
        )
        db_all = chrom_ctx["b_ln"] - cfg.chromatic.ref_b_ln
        chrom_dP_dc = fit_chromatic_pixel_mode_cg(
            exp.vignets[tr_idx], exp.masks[tr_idx], s_cur_tr,
            f_hat_np[tr_idx], np.asarray(var[tr_idx]), np.asarray(offsets_opt[tr_idx]),
            db_all[tr_idx], chrom_ctx["valid"][tr_idx],
            mean_model, sampling, cfg.chromatic,
        )
        db_eff = np.where(chrom_ctx["valid"], db_all, 0.0)
        pred_model = pred_model + db_eff[:, None, None] * chrom_dP_dc[None, :, :]

    # Step 6: Optional higher-order modes (physical 4th-moment/wing + clean split-half/per-exp PCA)
    extra_modes_mod = []
    if cfg.use_phys_higher_modes:
        extra_modes_mod.append(_build_physical_higher_modes(mean_model, sampling))

    if cfg.external_pca_npz and os.path.exists(cfg.external_pca_npz) and cfg.n_ext_pca > 0:
        cur_extra = np.concatenate(extra_modes_mod, axis=0) if extra_modes_mod else None
        extra_modes_mod.append(
            _load_external_pca_modes(
                cfg.external_pca_npz, cfg.n_ext_pca, mean_model, sampling, n_nat, extra_ortho_mod=cur_extra
            )
        )

    if cfg.n_pca_modes > 0:
        s0_r1a = np.asarray(render_lanczos_batch(jnp.asarray(pred_model), offsets_opt, sampling, n_nat, 3))
        extra_nat = None
        if extra_modes_mod:
            em = np.concatenate(extra_modes_mod, axis=0)
            extra_nat = np.asarray(
                render_lanczos_batch(jnp.asarray(em), jnp.zeros((len(em), 2)), sampling, n_nat, 3)
            )
        extra_modes_mod.append(
            _extract_pca_higher_modes(
                exp.vignets, exp.masks, s0_r1a, f_hat_np, np.asarray(var),
                np.asarray(offsets_opt), tr_ok, mean_model, sampling,
                cfg.n_pca_modes, extra_ortho_native=extra_nat,
            )
        )

    bf_slopes_hi = np.zeros(0, dtype=np.float64)
    chrom_slopes_hi = np.zeros(0, dtype=np.float64)
    if extra_modes_mod:
        hi_mod = np.concatenate(extra_modes_mod, axis=0)
        K_hi = hi_mod.shape[0]
        hi_nat = jnp.stack([
            render_lanczos_batch(
                jnp.broadcast_to(jnp.asarray(hi_mod[k])[None], (exp.n_stars, n_mod, n_mod)),
                offsets_opt, sampling, n_nat, 3,
            )
            for k in range(K_hi)
        ], axis=1)

        s0_r1a_j = render_lanczos_batch(jnp.asarray(pred_model), offsets_opt, sampling, n_nat, 3)
        _, _, dg1_a, dg2_a, dlnT_a = stamp_lie_derivatives(s0_r1a_j, offsets_opt)
        full_basis = jnp.concatenate([jnp.stack([dg1_a, dg2_a, dlnT_a], axis=1), hi_nat], axis=1)
        F_full, h_full, _ = _schur_fisher_and_score_jax(
            vig_j, msk_j, s0_r1a_j, f_hat, var, full_basis, offsets_opt,
            cfg.marginalize_bg, max(r_ap, 14.0), cfg.marginalize_centroid,
        )
        F_aa = F_full[:, :3, :3] + 1e-8 * jnp.eye(3)[None]
        F_ab = F_full[:, :3, 3:]
        F_bb = F_full[:, 3:, 3:]
        X_ab = jnp.linalg.solve(F_aa, F_ab)
        u_a = jnp.linalg.solve(F_aa, h_full[:, :3, None])[..., 0]
        F_hi_np = np.asarray(F_bb - jnp.einsum("nki,nkj->nij", F_ab, X_ab))[tr_idx]
        h_hi_np = np.asarray(h_full[:, 3:] - jnp.einsum("nki,nk->ni", F_ab, u_a))[tr_idx]

        F_hi_inv, _ = safe_batch_inv(F_hi_np, min_eig=1e-4)
        c_hi_mle = np.einsum("nij,nj->ni", F_hi_inv, h_hi_np)
        var_hi_diag = np.diagonal(F_hi_inv, axis1=1, axis2=2) + cfg.higher_floor**2
        rw_np = np.asarray(rob_w)

        bf_slopes_hi = np.zeros(K_hi, dtype=np.float64)
        chrom_slopes_hi = np.zeros(K_hi, dtype=np.float64)
        pred_hi = np.zeros((exp.n_stars, K_hi), dtype=np.float64)
        p_hi_init = np.array([np.log(0.005), np.log(0.002), np.log(0.001), np.log(0.01), np.log(30.0), 0.0, 0.0])

        for k in range(K_hi):
            ck = np.where(np.isfinite(c_hi_mle[:, k]), c_hi_mle[:, k], 0.0)
            med_k = float(np.median(ck))
            mad_k = 1.4826 * float(np.median(np.abs(ck - med_k))) + 1e-6
            in_k = np.isfinite(c_hi_mle[:, k]) & (np.abs(ck - med_k) < 5.0 * mad_k)
            if not np.any(in_k):
                continue
            wk_in = (rw_np / var_hi_diag[:, k]) * in_k
            mean_k = float(np.average(ck, weights=np.maximum(wk_in, 1e-12)))
            ck_cent = ck - mean_k

            if cfg.use_brighter_fatter:
                w_bf_k = np.where(bf_fit_mask & in_k, rw_np / var_hi_diag[:, k], 0.0)
                bf_slopes_hi[k] = _huber_slope(x_bf_all[tr_idx], ck_cent, w_bf_k)
                ck_cent = ck_cent - x_bf_all[tr_idx] * bf_slopes_hi[k]

            if use_chrom and cfg.chromatic.fit_higher_chrom:
                db_tr_k = chrom_ctx["b_ln"][tr_idx] - cfg.chromatic.ref_b_ln
                w_ch_k = np.where(chrom_ctx["valid"][tr_idx] & in_k, rw_np / var_hi_diag[:, k], 0.0)
                # Regularized EB shrinkage on higher-mode chromatic slope (prior sigma = 0.25)
                num_k = float(np.sum(w_ch_k * db_tr_k * ck_cent))
                den_k = float(np.sum(w_ch_k * db_tr_k * db_tr_k)) + 1.0 / (0.25**2)
                chrom_slopes_hi[k] = num_k / max(den_k, 1e-12)
                ck_cent = ck_cent - np.where(chrom_ctx["valid"][tr_idx], db_tr_k, 0.0) * chrom_slopes_hi[k]

            noise_k = jnp.asarray(var_hi_diag[:, k] / np.maximum(rw_np * np.where(in_k, 1.0, 0.01), 1e-4))
            red_chi2_k = float(np.mean((ck_cent[in_k] ** 2) / var_hi_diag[in_k, k]))
            if red_chi2_k > 1.03:
                pk, cn_k, fl_k = _fit_eb_gp_and_noise(
                    geom_tr, jnp.asarray(ck_cent[:, None]), noise_k,
                    p_hi_init, init_c_noise=1.0, init_floor=cfg.higher_floor,
                    kernel="exp", aniso=False, include_poly=False,
                    fit_signal=True, fit_noise=True, prior_sigma=1.2, maxiter=25,
                )
                Kk_tr = gp_covariance(geom_tr, geom_tr, jnp.asarray(pk), kernel="exp", include_poly=False)
                Kk_all = gp_covariance(geom_all_j, geom_tr, jnp.asarray(pk), kernel="exp", include_poly=False)
                Kk_diag = jnp.full((exp.n_stars,), float(np.exp(2 * pk[0]) + np.exp(2 * pk[3])))
                out_k = gp_predict_and_loo(
                    Kk_tr, Kk_all, Kk_diag, jnp.asarray(ck_cent[:, None]), cn_k * noise_k + fl_k**2
                )
                spatial_k = np.asarray(out_k["pred_mean"][:, 0])
            else:
                spatial_k = np.zeros(exp.n_stars, dtype=np.float64)

            pred_hi[:, k] = mean_k + spatial_k
            if cfg.use_brighter_fatter:
                x_eval = x_bf_all if cfg.eval_bf_at_star_flux else np.full_like(x_bf_all, x_bf_faint)
                pred_hi[:, k] += x_eval * bf_slopes_hi[k]
            if use_chrom and cfg.chromatic.fit_higher_chrom:
                db_eval = np.where(chrom_ctx["valid"], chrom_ctx["b_ln"] - cfg.chromatic.ref_b_ln, 0.0)
                pred_hi[:, k] += db_eval * chrom_slopes_hi[k]

        pred_model = pred_model + np.tensordot(pred_hi, hi_mod, axes=(1, 0))

    pred_native_fp = np.asarray(
        render_lanczos_batch(jnp.asarray(pred_model), jnp.asarray(exp.offsets_fp), sampling, n_nat, 3)
    )

    sf_var_g = (0.0022**2) + (0.985 / np.clip(exp.snr[tr_idx], 5.0, None)) ** 2
    fisher_var_g = 0.5 * (F3_inv_diag[tr_idx, 0] + F3_inv_diag[tr_idx, 1])

    return dict(
        pred_native_fp=pred_native_fp,
        base_native_fp=precomp["base_native"],
        rc2_native_fp=precomp["rc2_native"],
        pred_tot_3=pred_tot_3,
        pred_theta_cov=np.asarray(gp3["pred_cov"]),
        r_blocks_diag=np.diagonal(np.asarray(gp3["R_blocks"]), axis1=1, axis2=2),
        loo_resid=np.asarray(gp3["loo_resid"]),
        loo_psf_cov=np.asarray(gp3["loo_psf_cov"]),
        train_idx=tr_idx,
        reserve_idx=te_idx,
        bf_slopes_3=bf_slopes_3,
        bf_slopes_hi=bf_slopes_hi,
        chrom_fit=chrom_fit,
        chrom_dP_dc=chrom_dP_dc,
        chrom_slopes_hi=chrom_slopes_hi,
        chrom_T_psf=chrom_ctx["T_psf"] if chrom_ctx is not None else np.nan,
        inv_g_eff=inv_g_eff,
        c_sys=c_sys,
        eb_noise=dict(c_noise_g=c_noise_g, floor_g=floor_g, c_noise_t=c_noise_t, floor_t=floor_t),
        hyper=dict(shape=p_shape.tolist(), size=p_size.tolist()),
        fisher_diag=dict(
            med_pixel_fisher_var_g_1e6=float(np.median(fisher_var_g) * 1e6),
            med_sf_hsm_var_g_1e6=float(np.median(sf_var_g) * 1e6),
            ratio_hsm_over_fisher=float(np.median(sf_var_g) / np.maximum(np.median(fisher_var_g), 1e-12)),
            frac_downweighted=float(np.mean(np.asarray(rob_w) < 0.99)),
        ),
        seconds=round(time.time() - t0, 3),
    )
