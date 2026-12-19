"""RUNG 1: FISHER-OPTIMAL PIXEL-LEVEL LINEAR-GAUSSIAN PSF LAYER IN JAX.

Replaces ``star_field.py``'s per-star HSM ``FindAdaptiveMom`` measurements with
exact pixel-level Schur-complement Fisher sufficient statistics ``(F_s, h_s)``
around the ``psfex_reg`` joint base stamp, sharing the unified bucket-padded
Stage-2 Fisher GP, Empirical Bayes, brighter-fatter, and chromatic engine from
``gp_kernel.py`` and ``chromatic.py``.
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

from shapepipe.modules.jax_psf_package.chromatic import (
    ChromaticConfig,
    evaluate_chromatic_3,
    fit_chromatic_pixel_mode_cg,
    resolve_exposure_chromatic,
)
from shapepipe.modules.jax_psf_package.data import ExposureData
from shapepipe.modules.jax_psf_package.gp_kernel import (
    BF_X_FAINT,
    STAR_FIELD_SHAPE_PARAMS,
    STAR_FIELD_SIZE_PARAMS,
    build_geometry_arrays,
    fit_eb_gp,
    flux_and_smooth_var_jax,
    flux_linear_bf_coord,
    gp_covariance,
    gp_predict_mean_only,
    huber_slope,
    safe_batch_inv,
    schur_fisher_and_score_jax,
    solve_stage2_fisher_gp,
)
from shapepipe.modules.jax_psf_package.render import (
    fourier_shift_2d,
    jax_adaptive_moments,
    model_basis_derivatives,
    orthogonalize_against_base6,
    precompute_lanczos_1d,
    render_lanczos_batch,
    render_modes_with_mats,
    solve_weighted_pixel_image_cg,
    stamp_lie_derivatives,
)
from shapepipe.modules.psfex_interp_package.psfex_interp import on_ccd_grid
from shapepipe.modules.psfex_reg_package import psfex_reg as R
from shapepipe.modules.psfex_reg_package import star_field as sf

jax.config.update("jax_enable_x64", True)

# Re-exported helper aliases for external scripts / tests
_huber_slope = huber_slope
_schur_fisher_and_score_jax = schur_fisher_and_score_jax


@dataclass
class Rung1Config:
    """Configuration for Rung 1 pixel-level Fisher PSF fit on top of PSFEx."""

    gain_scale: float = 1.0
    c_sys: float = 0.0
    fit_noise_model: bool = False
    marginalize_bg: bool = False
    marginalize_centroid: bool = True
    n_centroid_iters: int = 0
    aperture_radius: float = 10.0
    aperture_sigma_mult: float = 0.0

    fit_mean_pixel_resid: bool = False
    use_phys_higher_modes: bool = False
    n_pca_modes: int = 0
    external_pca_npz: str = ""
    n_ext_pca: int = 4
    use_brighter_fatter: bool = False

    kernel: str = "exp"
    fit_gp_hyper: bool = True
    fit_gp_noise: bool = True
    gp_eb_mode: str = "atm_and_noise"
    eb_max_stars: int = 1024
    coupled_fisher: bool = True
    n_irls: int = 2
    huber_z: float = 3.5
    anchor_mean_size: bool = False
    shape_floor: float = 0.0022
    size_floor: float = 0.0115
    higher_floor: float = 0.008
    eval_bf_at_star_flux: bool = True
    chromatic: ChromaticConfig = field(default_factory=ChromaticConfig)


def compute_base_theta_vs_mean(
    exp: ExposureData,
    mean_model: np.ndarray,
    sampling: float,
    n_nat: int,
) -> tuple[np.ndarray, dict[int, np.ndarray]]:
    """Measure noiseless ``(dg1, dg2, dlnT)`` of each CCD's base model relative to ``mean_model``
    using pure-JAX adaptive moments (zero GalSim HSM failures).

    Returns ``(base_theta_stars, node_base_theta_by_ccd)``.
    """
    u_g, v_g = sf.grid_nodes()
    design_loc = R.ortho_design(u_g, v_g)
    zero_off = jnp.zeros((len(u_g), 2), dtype=jnp.float64)

    mean_nat = render_lanczos_batch(
        jnp.asarray(mean_model, dtype=jnp.float64)[None],
        jnp.zeros((1, 2), dtype=jnp.float64),
        float(sampling), int(n_nat), 3,
    )
    g1_0, g2_0, T_0 = jax_adaptive_moments(mean_nat)
    g1_ref, g2_ref, T_ref = float(g1_0[0]), float(g2_0[0]), max(float(T_0[0]), 1e-6)

    base_theta = np.zeros((exp.n_stars, 3), dtype=np.float64)
    node_theta: dict[int, np.ndarray] = {}
    for c, info in exp.ccd_info.items():
        psfs_loc = np.tensordot(design_loc, info["L_loc"], axes=(1, 0))
        psfs_fp = psfs_loc[:, ::-1, ::-1] if R.is_top_ccd(c) else psfs_loc
        nat = render_lanczos_batch(jnp.asarray(psfs_fp, dtype=jnp.float64), zero_off, float(sampling), int(n_nat), 3)
        g1, g2, T = jax_adaptive_moments(nat)
        rel = np.column_stack([
            np.asarray(g1) - g1_ref,
            np.asarray(g2) - g2_ref,
            np.log(np.clip(np.asarray(T) / T_ref, 0.25, 4.0)),
        ])
        node_theta[c] = rel
        sel = exp.ccd == c
        if np.any(sel):
            base_theta[sel] = on_ccd_grid(rel.T.reshape(3, sf.GRID_NY, sf.GRID_NX), exp.pos_ccd[sel])
    return base_theta, node_theta


def render_base_and_rc2_stamps(exp: ExposureData, held_out: bool = True, include_rc2: bool = True) -> dict:
    """Render ``psfex_reg`` base stamps (and optional ``rc.2`` stamps) in FP frame for all stars."""
    ccds = sorted(exp.ccd_info.keys())
    sampling = float(exp.ccd_info[ccds[0]]["sampling"])
    n_mod = exp.ccd_info[ccds[0]]["L_glob"].shape[-1]
    n_nat = exp.stamp_size
    mean_model = np.mean([exp.ccd_info[c]["L_glob"][0] for c in ccds], axis=0)

    N = exp.n_stars
    base_model = np.empty((N, n_mod, n_mod), dtype=np.float64)
    rc2_model = np.empty((N, n_mod, n_mod), dtype=np.float64) if include_rc2 else None

    for c in ccds:
        sel = exp.ccd == c
        if not np.any(sel):
            continue
        info = exp.ccd_info[c]
        bm = np.tensordot(R.ortho_design(exp.u_fp[sel], exp.v_fp[sel]), info["L_glob"], axes=(1, 0))
        base_model[sel] = bm
        if include_rc2:
            rm = bm.copy()
            if info.get("star_field") is not None and info.get("star_field_stamps") is not None:
                grid = info["star_field"][int(held_out)]
                stamps_loc = info["star_field_stamps"]
                stamps_fp = stamps_loc[:, ::-1, ::-1] if R.is_top_ccd(c) else stamps_loc
                rm = rm + np.tensordot(on_ccd_grid(grid, exp.pos_ccd[sel]), stamps_fp, axes=(1, 0))
            rc2_model[sel] = rm

    off_j = jnp.asarray(exp.offsets_fp, dtype=jnp.float64)
    base_native = np.asarray(render_lanczos_batch(jnp.asarray(base_model), off_j, sampling, n_nat, 3))
    rc2_native = (
        np.asarray(render_lanczos_batch(jnp.asarray(rc2_model), off_j, sampling, n_nat, 3))
        if include_rc2
        else None
    )
    base_theta, _ = compute_base_theta_vs_mean(exp, mean_model, sampling, n_nat)
    return dict(
        base_model=base_model,
        base_native=base_native,
        rc2_native=rc2_native,
        sampling=sampling,
        mean_model=mean_model,
        base_theta=base_theta,
    )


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
    """Vectorized Gauss-Newton optimization of per-star ``(flux, dx, dy)`` (no-op on ``dx,dy`` when ``n_iters=0``)."""
    n_nat = vignets.shape[-1]
    yy, xx = jnp.mgrid[:n_nat, :n_nat]
    ap = (jnp.hypot(xx - n_nat // 2, yy - n_nat // 2) <= 16.0).astype(jnp.float64)
    m_ap = masks.astype(jnp.float64) * ap[None, :, :]

    def _step(offsets, _):
        s0 = render_lanczos_batch(base_model, offsets, sampling, n_nat, 3)
        dS_ddx, dS_ddy, _, _, _ = stamp_lie_derivatives(s0, offsets)
        f0 = jnp.maximum(
            jnp.sum(m_ap * vignets * s0, axis=(1, 2))
            / jnp.maximum(jnp.sum(m_ap * s0 * s0, axis=(1, 2)), 1e-12),
            1.0,
        )
        mod_pos = jnp.maximum(f0[:, None, None] * s0, 0.0)
        var = sky_var[:, None, None] + mod_pos * inv_gain_eff[:, None, None] + (c_sys * mod_pos) ** 2
        w = m_ap / var
        U = jnp.stack([s0, dS_ddx, dS_ddy], axis=-1).reshape(vignets.shape[0], -1, 3)
        Uw = U * w.reshape(vignets.shape[0], -1)[:, :, None]
        A = jnp.einsum("npi,npj->nij", U, Uw) + 1e-10 * jnp.eye(3)[None, :, :]
        b = jnp.einsum("npi,np->ni", Uw, vignets.reshape(vignets.shape[0], -1))
        sol = jnp.linalg.solve(A, b[..., None])[..., 0]
        f_new = jnp.maximum(sol[:, 0], 1.0)
        return offsets + jnp.stack([
            jnp.clip(sol[:, 1] / f_new, -0.35, 0.35),
            jnp.clip(sol[:, 2] / f_new, -0.35, 0.35),
        ], axis=-1), None

    if n_iters > 0:
        offsets_opt, _ = jax.lax.scan(_step, offsets_init, None, length=n_iters)
    else:
        offsets_opt = offsets_init
    s0 = render_lanczos_batch(base_model, offsets_opt, sampling, n_nat, 3)
    f_hat, var, _ = flux_and_smooth_var_jax(vignets, masks, s0, sky_var, inv_gain_eff, c_sys, 16.0)
    return offsets_opt, f_hat, s0, var


def build_physical_higher_modes(mean_model: np.ndarray, sampling: float) -> np.ndarray:
    """5 physical higher-order pixel templates ``(rho4, M4_1, M4_2, coma_x, coma_y)``,
    strictly orthogonalized against the 6 base modes.
    """
    n_mod = mean_model.shape[-1]
    yy, xx = np.mgrid[:n_mod, :n_mod]
    x = (xx - n_mod // 2) * sampling
    y = (yy - n_mod // 2) * sampling
    r2 = x * x + y * y
    w_pos = np.maximum(mean_model, 0.0) * (r2 < 100.0)
    sig2 = max(float(np.sum(w_pos * r2) / max(np.sum(w_pos), 1e-12)) / 2.0, 1.0)
    u, v = x / np.sqrt(sig2), y / np.sqrt(sig2)
    rho2 = u * u + v * v
    env = mean_model * np.exp(-0.02 * rho2)
    raw = np.stack([
        (rho2 * rho2) * env,
        (u**4 - v**4) * env,
        2.0 * (u**3 * v + u * v**3) * env,
        (rho2 * u) * env,
        (rho2 * v) * env,
    ], axis=0)
    return orthogonalize_against_base6(raw, mean_model, match_g1_norm=True)


def load_external_pca_modes(
    npz_path: str,
    n_modes: int,
    mean_model: np.ndarray,
    sampling: float,
    n_nat: int,
    extra_ortho_mod: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Load split-half PCA modes from ``.npz``, lift to oversampled grid, and orthogonalize."""
    with np.load(npz_path) as z:
        key = "ccd_modes_top6" if "ccd_modes_top6" in z.files else "exp_modes_top6"
        raw = np.asarray(z[key], dtype=np.float64)[:n_modes]
    k_in, h0, w0 = raw.shape
    pad_y, pad_x = (n_nat - h0) // 2, (n_nat - w0) // 2
    modes_nat = np.zeros((k_in, n_nat, n_nat), dtype=np.float64)
    modes_nat[:, pad_y : pad_y + h0, pad_x : pad_x + w0] = raw

    n_mod = mean_model.shape[-1]
    modes_mod = np.array(
        render_lanczos_batch(jnp.asarray(modes_nat), jnp.zeros((k_in, 2)), 1.0 / float(sampling), n_mod, 3),
        dtype=np.float64,
        copy=True,
    )
    return orthogonalize_against_base6(modes_mod, mean_model, extra_ortho=extra_ortho_mod, match_g1_norm=True)


def _extract_pca_higher_modes(
    vignets: np.ndarray,
    masks: np.ndarray,
    s0_r1a: np.ndarray,
    f_hat: np.ndarray,
    offsets_opt: np.ndarray,
    train_sel: np.ndarray,
    mean_model: np.ndarray,
    sampling: float,
    n_pca: int,
    extra_ortho_native: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Extract top-K weighted PCA residual pixel modes from clean training stars only."""
    n_nat = vignets.shape[-1]
    n_mod = mean_model.shape[-1]
    res_tr = (vignets[train_sel] - f_hat[train_sel, None, None] * s0_r1a[train_sel]) / f_hat[train_sel, None, None]
    yy, xx = np.mgrid[:n_nat, :n_nat]
    rr = np.hypot(xx - n_nat // 2, yy - n_nat // 2)
    win = np.exp(-0.5 * np.maximum(rr - 10.0, 0.0) ** 2 / 3.0**2) * (rr <= 16.0)
    res_cen = np.asarray(
        fourier_shift_2d(jnp.asarray(res_tr * masks[train_sel] * win[None]), 12, jnp.asarray(-offsets_opt[train_sel]))
    )
    star_w = np.clip(f_hat[train_sel] / np.median(f_hat[train_sel]), 0.1, 3.0)
    rnorm = np.sqrt(np.mean(res_cen**2, axis=(1, 2)))
    good = rnorm < np.percentile(rnorm, 95)
    X = (res_cen[good] * star_w[good, None, None]).reshape(int(good.sum()), -1)

    mean_nat = np.asarray(render_lanczos_batch(jnp.asarray(mean_model)[None], jnp.zeros((1, 2)), float(sampling), n_nat, 3)[0])
    d_dx, d_dy, d_g1, d_g2, d_T = stamp_lie_derivatives(jnp.asarray(mean_nat), jnp.zeros((2,), dtype=jnp.float64))
    ortho_list = [mean_nat, np.asarray(d_dx), np.asarray(d_dy), np.asarray(d_g1), np.asarray(d_g2), np.asarray(d_T)]
    if extra_ortho_native is not None:
        ortho_list.extend(list(extra_ortho_native))
    Q_base, _ = np.linalg.qr(np.stack(ortho_list, axis=0).reshape(len(ortho_list), -1).T)
    X = X - (X @ Q_base) @ Q_base.T
    _, _, Vt = np.linalg.svd(X, full_matrices=False)
    modes_nat = Vt[:n_pca].reshape(n_pca, n_nat, n_nat)

    modes_mod = np.array(
        render_lanczos_batch(jnp.asarray(modes_nat), jnp.zeros((n_pca, 2)), 1.0 / float(sampling), n_mod, 3),
        dtype=np.float64,
        copy=True,
    )
    return orthogonalize_against_base6(modes_mod, mean_model, match_g1_norm=True)


def fit_higher_order_modes(
    *,
    vig_tr_j: jnp.ndarray,
    msk_tr_j: jnp.ndarray,
    s_cur_tr_j: jnp.ndarray,
    f_hat_tr_j: jnp.ndarray,
    var_tr_j: jnp.ndarray,
    off_tr_j: jnp.ndarray,
    hi_nat_tr_j: jnp.ndarray,
    geom_tr_raw: dict,
    geom_te_raw: dict,
    rob_w_tr: np.ndarray,
    mag_tr: np.ndarray,
    x_bf_eval: np.ndarray,
    cfg: Rung1Config,
    r_ap: float,
    chrom_tr: Optional[dict] = None,
    db_eval: Optional[np.ndarray] = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Fit spatial GP + BF + optional chromatic coefficients for ``K_hi`` higher-order modes.

    Uses module-level JIT ``fit_eb_gp`` and fast ``gp_predict_mean_only`` (zero
    XLA recompiles and zero wasted LOO matrix inversions).
    """
    K_hi = hi_nat_tr_j.shape[1]
    n_te = len(geom_te_raw["ccd"])
    _, _, dg1_a, dg2_a, dlnT_a = stamp_lie_derivatives(s_cur_tr_j, off_tr_j)
    full_basis = jnp.concatenate([jnp.stack([dg1_a, dg2_a, dlnT_a], axis=1), hi_nat_tr_j], axis=1)
    F_full, h_full, _ = schur_fisher_and_score_jax(
        vig_tr_j, msk_tr_j, s_cur_tr_j, f_hat_tr_j, var_tr_j,
        full_basis, off_tr_j, cfg.marginalize_bg, max(r_ap, 14.0), cfg.marginalize_centroid,
    )
    F_aa = F_full[:, :3, :3] + 1e-8 * jnp.eye(3)[None]
    F_ab = F_full[:, :3, 3:]
    X_ab = jnp.linalg.solve(F_aa, F_ab)
    u_a = jnp.linalg.solve(F_aa, h_full[:, :3, None])[..., 0]
    F_hi_np = np.asarray(F_full[:, 3:, 3:] - jnp.einsum("nki,nkj->nij", F_ab, X_ab))
    h_hi_np = np.asarray(h_full[:, 3:] - jnp.einsum("nki,nk->ni", F_ab, u_a))

    F_hi_inv, _ = safe_batch_inv(F_hi_np, min_eig=1e-4)
    c_hi_mle = np.einsum("nij,nj->ni", F_hi_inv, h_hi_np)
    var_hi_diag = np.diagonal(F_hi_inv, axis1=1, axis2=2) + cfg.higher_floor**2

    x_bf_tr = flux_linear_bf_coord(mag_tr)
    bf_fit_mask = (mag_tr > 18.3) & (mag_tr < 22.3)
    geom_tr_j = {k: jnp.asarray(v) for k, v in geom_tr_raw.items()}
    geom_te_j = {k: jnp.asarray(v) for k, v in geom_te_raw.items()}

    bf_slopes_hi = np.zeros(K_hi, dtype=np.float64)
    chrom_slopes_hi = np.zeros(K_hi, dtype=np.float64)
    pred_hi = np.zeros((n_te, K_hi), dtype=np.float64)
    p_hi_init = np.array([np.log(0.005), np.log(0.002), np.log(0.001), np.log(0.01), np.log(30.0), 0.0, 0.0])
    use_chrom_hi = chrom_tr is not None and cfg.chromatic.mode != "none" and cfg.chromatic.fit_higher_chrom

    for k in range(K_hi):
        ck = np.where(np.isfinite(c_hi_mle[:, k]), c_hi_mle[:, k], 0.0)
        med_k = float(np.median(ck))
        mad_k = 1.4826 * float(np.median(np.abs(ck - med_k))) + 1e-6
        in_k = np.isfinite(c_hi_mle[:, k]) & (np.abs(ck - med_k) < 5.0 * mad_k)
        if not np.any(in_k):
            continue
        wk_in = (rob_w_tr / var_hi_diag[:, k]) * in_k
        mean_k = float(np.average(ck, weights=np.maximum(wk_in, 1e-12)))
        ck_cent = ck - mean_k

        if cfg.use_brighter_fatter:
            w_bf_k = np.where(bf_fit_mask & in_k, rob_w_tr / var_hi_diag[:, k], 0.0)
            bf_slopes_hi[k] = huber_slope(x_bf_tr, ck_cent, w_bf_k)
            ck_cent = ck_cent - x_bf_tr * bf_slopes_hi[k]

        if use_chrom_hi:
            db_tr_k = chrom_tr["b_ln"] - cfg.chromatic.ref_b_ln
            w_ch_k = np.where(chrom_tr["valid"] & in_k, rob_w_tr / var_hi_diag[:, k], 0.0)
            chrom_slopes_hi[k] = float(np.sum(w_ch_k * db_tr_k * ck_cent)) / max(
                float(np.sum(w_ch_k * db_tr_k * db_tr_k)) + 1.0 / (0.25**2), 1e-12
            )
            ck_cent = ck_cent - np.where(chrom_tr["valid"], db_tr_k, 0.0) * chrom_slopes_hi[k]

        noise_k_np = var_hi_diag[:, k] / np.maximum(rob_w_tr * np.where(in_k, 1.0, 0.01), 1e-4)
        red_chi2_k = float(np.mean((ck_cent[in_k] ** 2) / var_hi_diag[in_k, k]))
        if red_chi2_k > 1.03:
            pk, cn_k, fl_k = fit_eb_gp(
                geom_tr_raw, ck_cent[:, None], noise_k_np, p_hi_init,
                init_c_noise=1.0, init_floor=cfg.higher_floor, kernel="exp",
                include_poly=False, fit_signal=True, fit_noise=True,
                fit_ccd_jumps=True, prior_sigma=1.2, maxiter=20,
                eb_max_stars=cfg.eb_max_stars,
            )
            Kk_tr = gp_covariance(geom_tr_j, geom_tr_j, jnp.asarray(pk), kernel="exp", include_poly=False)
            Kk_te = gp_covariance(geom_te_j, geom_tr_j, jnp.asarray(pk), kernel="exp", include_poly=False)
            spatial_k = np.asarray(
                gp_predict_mean_only(Kk_tr, Kk_te, jnp.asarray(ck_cent[:, None]), cn_k * jnp.asarray(noise_k_np) + fl_k**2)[:, 0]
            )
        else:
            spatial_k = np.zeros(n_te, dtype=np.float64)

        pred_hi[:, k] = mean_k + spatial_k
        if cfg.use_brighter_fatter:
            pred_hi[:, k] += x_bf_eval * bf_slopes_hi[k]
        if use_chrom_hi and db_eval is not None:
            pred_hi[:, k] += db_eval * chrom_slopes_hi[k]

    return pred_hi, bf_slopes_hi, chrom_slopes_hi


def fit_rung1_exposure(
    exp: ExposureData,
    cfg: Rung1Config,
    precomp: Optional[dict] = None,
) -> dict:
    """Fit Rung 1 Fisher-optimal pixel-level PSF model on training stars of one exposure."""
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
    te_idx = np.flatnonzero(exp.reserve)

    r_ap = float(cfg.aperture_radius)
    if cfg.aperture_sigma_mult > 0.0:
        mean_nat0 = render_lanczos_batch(jnp.asarray(mean_model)[None], jnp.zeros((1, 2)), sampling, n_nat, 3)
        _, _, T_m = jax_adaptive_moments(mean_nat0)
        r_ap = float(np.clip(cfg.aperture_sigma_mult * np.sqrt(max(float(T_m[0]) / 2.0, 0.8)), 5.0, 12.0))

    vig_j = jnp.asarray(exp.vignets, dtype=jnp.float64)
    msk_j = jnp.asarray(exp.masks, dtype=jnp.bool_)
    bm_j = jnp.asarray(base_model, dtype=jnp.float64)
    off_j = jnp.asarray(exp.offsets_fp, dtype=jnp.float64)
    sky_var_j = jnp.asarray(exp.sky_std**2, dtype=jnp.float64)
    inv_gain_j = jnp.asarray(cfg.gain_scale / exp.gain, dtype=jnp.float64)
    c_sys = float(cfg.c_sys)

    offsets_opt, f_hat, s0, var = _refine_centroids_and_flux_jax(
        vig_j, msk_j, bm_j, off_j, sky_var_j, inv_gain_j, c_sys, sampling, cfg.n_centroid_iters
    )

    dP0_np = np.zeros((n_mod, n_mod), dtype=np.float64)
    if cfg.fit_mean_pixel_resid:
        yy, xx = np.mgrid[:n_nat, :n_nat]
        ap_cg = np.hypot(xx - n_nat // 2, yy - n_nat // 2) <= 18.0
        tr_cg0 = np.flatnonzero(tr_mask & (np.asarray(f_hat) > 100.0))
        r2_0 = np.mean(
            ((exp.vignets[tr_cg0] - np.asarray(f_hat[tr_cg0])[:, None, None] * np.asarray(s0[tr_cg0])) ** 2)
            / np.asarray(var[tr_cg0]),
            axis=(1, 2),
        )
        tr_cg = tr_cg0[r2_0 < np.percentile(r2_0, 92)]
        dP0 = solve_weighted_pixel_image_cg(
            vig_j[tr_cg] - f_hat[tr_cg, None, None] * s0[tr_cg],
            (msk_j[tr_cg].astype(jnp.float64) * jnp.asarray(ap_cg)[None]) / var[tr_cg],
            f_hat[tr_cg], offsets_opt[tr_cg],
            lap_reg=2e-3, outer_reg=5e-2, n_mod=n_mod, sampling=sampling, a=3, maxiter=25,
        )
        dP0_np = orthogonalize_against_base6(np.asarray(dP0), mean_model)
        base_model = base_model + dP0_np[None, :, :]
        mean_model = mean_model + dP0_np
        offsets_opt, f_hat, s0, var = _refine_centroids_and_flux_jax(
            vig_j, msk_j, jnp.asarray(base_model), off_j, sky_var_j, inv_gain_j, c_sys, sampling, cfg.n_centroid_iters
        )

    _, _, dg1, dg2, dlnT = stamp_lie_derivatives(s0, offsets_opt)
    F3, h3, chi2_core = schur_fisher_and_score_jax(
        vig_j, msk_j, s0, f_hat, var, jnp.stack([dg1, dg2, dlnT], axis=1), offsets_opt,
        cfg.marginalize_bg, r_ap, cfg.marginalize_centroid,
    )
    F3_np, h3_np, chi2_np, f_hat_np = np.asarray(F3), np.asarray(h3), np.asarray(chi2_core), np.asarray(f_hat)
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
    geom_tr_raw = {k: v[tr_idx] for k, v in geom_all.items()}
    use_chrom = cfg.chromatic.mode != "none"
    chrom_ctx = resolve_exposure_chromatic(exp, mean_model, sampling, n_nat, cfg.chromatic, lanczos_a=3) if use_chrom else None
    chrom_tr = (
        dict(
            b_ln=chrom_ctx["b_ln"][tr_idx],
            v_dcr_45=chrom_ctx["v_dcr_45"][tr_idx],
            valid=chrom_ctx["valid"][tr_idx],
            tan2_z=chrom_ctx["tan2_z"],
            dcr_u1=chrom_ctx["dcr_u1"],
            dcr_u2=chrom_ctx["dcr_u2"],
            T_psf=chrom_ctx["T_psf"],
        )
        if use_chrom
        else None
    )

    fit_sig = cfg.fit_gp_hyper and (cfg.gp_eb_mode != "noise_only")
    fit_ccd = cfg.gp_eb_mode == "full"
    s2 = solve_stage2_fisher_gp(
        geom_tr_raw=geom_tr_raw,
        geom_te_raw=geom_all,
        F3_tr=F3_np[tr_idx],
        h3_tr=h3_np[tr_idx],
        base_theta_tr=base_theta[tr_idx],
        chi2_tr=chi2_np[tr_idx],
        mag_tr=exp.mag[tr_idx],
        xa_tr=exp.xa[tr_idx],
        ya_tr=exp.ya[tr_idx],
        ccd_tr=exp.ccd[tr_idx],
        cov_idx=te_idx,
        kernel=cfg.kernel,
        fit_gp_hyper=fit_sig,
        fit_gp_noise=cfg.fit_gp_noise,
        fit_ccd_jumps=fit_ccd,
        shape_floor=cfg.shape_floor,
        size_floor=cfg.size_floor,
        n_irls=cfg.n_irls,
        huber_z=cfg.huber_z,
        anchor_mean_size=cfg.anchor_mean_size,
        use_brighter_fatter=cfg.use_brighter_fatter,
        chrom_cfg=cfg.chromatic,
        chrom_tr=chrom_tr,
        eb_max_stars=cfg.eb_max_stars,
    )

    bf_slopes_3 = s2["bf_slopes_3"]
    chrom_fit = s2["chrom_fit"]
    x_bf_all = flux_linear_bf_coord(exp.mag)
    x_eval = x_bf_all if cfg.eval_bf_at_star_flux else np.full_like(x_bf_all, BF_X_FAINT)

    delta_3 = s2["pred_mean"] - base_theta
    if cfg.use_brighter_fatter:
        delta_3 = delta_3 + x_eval[:, None] * bf_slopes_3[None, :]
    if use_chrom:
        delta_3 = delta_3 + evaluate_chromatic_3(
            chrom_ctx["b_ln"], chrom_ctx["v_dcr_45"],
            exp.xa, exp.ya, exp.ccd,
            chrom_ctx["tan2_z"], chrom_ctx["dcr_u1"], chrom_ctx["dcr_u2"], chrom_ctx["T_psf"],
            chrom_fit, cfg.chromatic, chrom_valid=chrom_ctx["valid"],
        )

    ccd_deriv3_mod = {
        c: np.asarray(model_basis_derivatives(jnp.asarray(info["L_glob"][0] + dP0_np)))
        for c, info in exp.ccd_info.items()
    }
    pred_model = base_model.copy()
    for c in exp.ccd_info:
        sel = exp.ccd == c
        if np.any(sel):
            pred_model[sel] += np.tensordot(delta_3[sel], ccd_deriv3_mod[c], axes=(1, 0))

    chrom_dP_dc = np.zeros((n_mod, n_mod), dtype=np.float64)
    if use_chrom and (cfg.chromatic.mode == "phys_pixel" or cfg.chromatic.fit_pixel_mode):
        s_cur_tr = np.asarray(render_lanczos_batch(jnp.asarray(pred_model[tr_idx]), offsets_opt[tr_idx], sampling, n_nat, 3))
        db_all = chrom_ctx["b_ln"] - cfg.chromatic.ref_b_ln
        chrom_dP_dc = fit_chromatic_pixel_mode_cg(
            exp.vignets[tr_idx], exp.masks[tr_idx], s_cur_tr,
            f_hat_np[tr_idx], np.asarray(var[tr_idx]), np.asarray(offsets_opt[tr_idx]),
            db_all[tr_idx], chrom_ctx["valid"][tr_idx],
            mean_model, sampling, cfg.chromatic, lanczos_a=3,
        )
        pred_model = pred_model + np.where(chrom_ctx["valid"], db_all, 0.0)[:, None, None] * chrom_dP_dc[None]

    extra_modes_mod = []
    if cfg.use_phys_higher_modes:
        extra_modes_mod.append(build_physical_higher_modes(mean_model, sampling))
    if cfg.external_pca_npz and os.path.exists(cfg.external_pca_npz) and cfg.n_ext_pca > 0:
        cur_extra = np.concatenate(extra_modes_mod, axis=0) if extra_modes_mod else None
        extra_modes_mod.append(
            load_external_pca_modes(cfg.external_pca_npz, cfg.n_ext_pca, mean_model, sampling, n_nat, extra_ortho_mod=cur_extra)
        )
    s0_r1a_j = None
    if cfg.n_pca_modes > 0:
        s0_r1a_j = render_lanczos_batch(jnp.asarray(pred_model), offsets_opt, sampling, n_nat, 3)
        extra_nat = (
            np.asarray(render_lanczos_batch(jnp.asarray(np.concatenate(extra_modes_mod, axis=0)), jnp.zeros((sum(len(m) for m in extra_modes_mod), 2)), sampling, n_nat, 3))
            if extra_modes_mod
            else None
        )
        extra_modes_mod.append(
            _extract_pca_higher_modes(
                exp.vignets, exp.masks, np.asarray(s0_r1a_j), f_hat_np,
                np.asarray(offsets_opt), tr_ok, mean_model, sampling,
                cfg.n_pca_modes, extra_ortho_native=extra_nat,
            )
        )

    bf_slopes_hi = np.zeros(0, dtype=np.float64)
    chrom_slopes_hi = np.zeros(0, dtype=np.float64)
    if extra_modes_mod:
        hi_mod = np.concatenate(extra_modes_mod, axis=0)
        kx_tr, ky_tr = precompute_lanczos_1d(offsets_opt[tr_idx], n_mod, n_nat, sampling, 3)
        hi_nat_tr = render_modes_with_mats(jnp.asarray(hi_mod, dtype=jnp.float64), kx_tr, ky_tr)
        s_cur_tr_j = (
            s0_r1a_j[tr_idx]
            if s0_r1a_j is not None
            else render_lanczos_batch(jnp.asarray(pred_model[tr_idx]), offsets_opt[tr_idx], sampling, n_nat, 3)
        )
        db_eval = np.where(chrom_ctx["valid"], chrom_ctx["b_ln"] - cfg.chromatic.ref_b_ln, 0.0) if use_chrom else None
        pred_hi, bf_slopes_hi, chrom_slopes_hi = fit_higher_order_modes(
            vig_tr_j=vig_j[tr_idx],
            msk_tr_j=msk_j[tr_idx],
            s_cur_tr_j=s_cur_tr_j,
            f_hat_tr_j=f_hat[tr_idx],
            var_tr_j=var[tr_idx],
            off_tr_j=offsets_opt[tr_idx],
            hi_nat_tr_j=hi_nat_tr,
            geom_tr_raw=geom_tr_raw,
            geom_te_raw=geom_all,
            rob_w_tr=s2["rob_w_tr"],
            mag_tr=exp.mag[tr_idx],
            x_bf_eval=x_eval,
            cfg=cfg,
            r_ap=r_ap,
            chrom_tr=chrom_tr,
            db_eval=db_eval,
        )
        pred_model = pred_model + np.tensordot(pred_hi, hi_mod, axes=(1, 0))

    pred_native_fp = np.asarray(render_lanczos_batch(jnp.asarray(pred_model), off_j, sampling, n_nat, 3))
    sf_var_g = (0.0022**2) + (0.985 / np.clip(exp.snr[tr_idx], 5.0, None)) ** 2
    fisher_var_g = 0.5 * (F3_inv_diag[tr_idx, 0] + F3_inv_diag[tr_idx, 1])

    return dict(
        pred_native_fp=pred_native_fp,
        base_native_fp=precomp["base_native"],
        rc2_native_fp=precomp["rc2_native"],
        pred_theta_cov=s2["pred_cov"],
        loo_resid=s2["loo_resid"],
        loo_psf_cov=s2["loo_psf_cov"],
        train_idx=tr_idx,
        reserve_idx=te_idx,
        bf_slopes_3=bf_slopes_3,
        bf_slopes_hi=bf_slopes_hi,
        chrom_fit=chrom_fit,
        chrom_dP_dc=chrom_dP_dc,
        chrom_slopes_hi=chrom_slopes_hi,
        chrom_T_psf=chrom_ctx["T_psf"] if chrom_ctx is not None else np.nan,
        inv_g_eff=float(np.median(cfg.gain_scale / exp.gain)),
        c_sys=c_sys,
        eb_noise=s2["eb_noise"],
        hyper=dict(shape=s2["hyper"]["shape"], size=s2["hyper"]["size"]),
        fisher_diag=dict(
            med_pixel_fisher_var_g_1e6=float(np.median(fisher_var_g) * 1e6),
            med_sf_hsm_var_g_1e6=float(np.median(sf_var_g) * 1e6),
            ratio_hsm_over_fisher=float(np.median(sf_var_g) / np.maximum(np.median(fisher_var_g), 1e-12)),
            frac_downweighted=float(np.mean(s2["rob_w_tr"] < 0.99)),
        ),
        seconds=round(time.time() - t0, 3),
    )
