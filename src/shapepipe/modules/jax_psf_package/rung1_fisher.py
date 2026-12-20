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
    build_geometry_arrays,
    flux_and_smooth_var_jax,
    flux_linear_bf_coord,
    huber_slope,
    safe_batch_inv,
    schur_fisher_and_score_jax,
    solve_stage2_fisher_gp,
)
from shapepipe.modules.jax_psf_package.render import (
    jax_adaptive_moments,
    model_basis_derivatives,
    orthogonalize_against_base6,
    render_lanczos_batch,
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
        chrom_fit=chrom_fit,
        chrom_dP_dc=chrom_dP_dc,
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
