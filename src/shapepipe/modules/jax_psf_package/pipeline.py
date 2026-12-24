"""AN EXPOSURE'S PIXEL PSF, FROM STAR CATALOGUES TO ``.psf`` FILES.

Fits the 40-CCD non-affine pixel PSF (``rung2_nonaffine``), its Stage-2 Gaussian
process between the stars, a flux-linear brighter-fatter term and, for the models with
a colour term, the MegaCam WFC's chromatic optics and Maunakea's differential
refraction, and writes one PSFEx-compatible ``.psf`` file a CCD: ``PSF_DATA``,
``STAR_FIELD``, ``STAR_FIELD_STAMPS``, ``STAR_FIT`` and the ``JPSF_*`` headers that
``psfex_interp`` reads. ``PRIORS`` holds the models, by their ``psfex_reg_prior``.
"""

import os
import time
from pathlib import Path
from typing import Dict, Optional, Sequence

from shapepipe.utilities import threads

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
if os.environ.get("SP_NGMIX_SERVER") or not threads.jax_gpu_visible():
    os.environ.setdefault("JAX_PLATFORMS", "cpu")

import jax
import jax.numpy as jnp
import numpy as np
from astropy.io import fits

from shapepipe.modules.jax_psf_package.chromatic import (
    REF_BLN_MEAN_PSF_STAR,
    REF_VDCR_MEAN_PSF_STAR,
    V_DCR_REF_ARCSEC2,
    ChromaticConfig,
    evaluate_chromatic_3,
    resolve_exposure_chromatic,
)
from shapepipe.modules.jax_psf_package.data import (
    EmptyExposureError,
    ExposureData,
    load_exposure_from_files,
)
from shapepipe.modules.jax_psf_package.gp_kernel import (
    BF_X_FAINT,
    build_geometry_arrays,
    flux_and_smooth_var_jax,
    flux_linear_bf_coord,
    safe_batch_inv,
    schur_fisher_core3_padded,
    solve_stage2_fisher_gp,
)
from shapepipe.modules.jax_psf_package.optics_prior import (
    load_optics_prior,
    prepare_stage2_optics_context,
)
from shapepipe.modules.jax_psf_package.render import (
    N_CCDS_FULL,
    jax_adaptive_moments,
    model_basis_derivatives,
    render_ccd_basis_with_mats,
    render_single_stamp_with_mats,
    render_stage2_with_mats,
)
from shapepipe.modules.jax_psf_package.rung2_nonaffine import (
    Rung2NonAffineConfig,
    fit_2d_bf_stamp_stage1,
    fit_rung2_stage1,
    without_leftover_sky,
)
from shapepipe.modules.psfex_interp_package.psfex_interp import (
    GALAXY_REFERENCE_FLUX_SLOT,
    GALAXY_SLOT,
    HELD_OUT_SLOT,
    HELD_OUT_ZERO_FLUX_SLOT,
    N_STAR_FIELD_SLOTS,
    on_ccd_grid,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R
from shapepipe.modules.psfex_reg_package import star_field as sf
from shapepipe.modules.psfex_reg_package import star_fit as sf_fit
from shapepipe.utilities import threads

jax.config.update("jax_enable_x64", True)

# Exact MegaCam native CCD polynomial standardization matching R.ccd_coordinates
MEGACAM_POLZERO1: float = R.XC
MEGACAM_POLSCAL1: float = R.LX
MEGACAM_POLZERO2: float = R.YC
MEGACAM_POLSCAL2: float = R.LY

# psfex_reg_prior: (reduced-DOF shared optics, chromatic mode)
PRIORS = {
    "rung2_nonaffine": (False, "none"),
    "stack5": (False, "phys_prior"),
    "jax_nonaffine_shared_optics": (True, "none"),
    "stack5_shared_optics": (True, "phys_prior"),
}


def default_nonaffine_config(chromatic_mode: str = "none") -> Rung2NonAffineConfig:
    """The configuration of ``rung2_nonaffine`` and ``stack5``."""
    return Rung2NonAffineConfig(chromatic=ChromaticConfig(mode=chromatic_mode))


def default_shared_optics_config(chromatic_mode: str = "none") -> Rung2NonAffineConfig:
    """Return the reduced-DOF shared-optics + Von Karman standalone non-affine configuration.

    Tightens Stage 1 to degree-4 focal-plane and linear-only per-CCD non-affine terms
    (suppressing spin-2 4th-moment fit noise) and replaces Stage 2's per-exposure
    degree-8 polynomial and full CCD jumps with a scalable 40-CCD static optical surface,
    16 coupled dynamic optical eigenmodes, a degree-4 global polynomial, shrunk linear-only
    per-CCD residuals, and a wind-anisotropic Von Karman turbulence GP.
    """
    return Rung2NonAffineConfig(
        fp_poly_deg_s1=4,
        prior_scale_shape=0.5,
        prior_scale_size=0.7,
        ccd_rms_shape=(0.0020, 0.0006, 0.0),
        ccd_rms_size=(0.020, 0.0040, 0.0),
        kernel="aniso_vonkarman",
        use_shared_optics=True,
        optics_k_dyn=16,
        optics_poly_deg=4,
        optics_ccd_res_scale=0.4,
        chromatic=ChromaticConfig(mode=chromatic_mode),
    )


def _chrom_reference_for_stars(
    chrom_ctx: Optional[dict], chrom_cfg: ChromaticConfig, use_chrom: bool
) -> tuple[float, float]:
    """Return ``(ref_b_ln, ref_v_dcr_45)`` on the 644.20 nm scale for downstream galaxy headers.

    When >= 20 stars carry colours, star chromaticity is subtracted during fitting so
    the stored PSF sits at ``(chrom_cfg.ref_b_ln, chrom_cfg.ref_v_dcr_45)`` (default
    ``LAM_REF_NM = 644.20 nm``). When fewer than 20 stars carry colours, Stage 2 leaves
    star chromaticity unsubtracted and records the mean UNIONS PSF star so galaxies
    matching the mean star receive exact zero chromatic shift.
    """
    if not use_chrom or chrom_ctx is None:
        return 0.0, V_DCR_REF_ARCSEC2
    if int(np.sum(chrom_ctx["valid"])) >= 20:
        return float(chrom_cfg.ref_b_ln), float(chrom_cfg.ref_v_dcr_45)
    return REF_BLN_MEAN_PSF_STAR, REF_VDCR_MEAN_PSF_STAR


def _evaluated_slots(which: int, single_pass: bool, use_brighter_fatter: bool) -> list:
    """``(STAR_FIELD slot, brighter-fatter coordinate)`` pairs the fit of pass
    ``which`` fills: pass 0 the slots fitted to every star, pass 1 those fitted
    without the reserve stars, and a fit without a reserve all of them."""
    x_faint = BF_X_FAINT if use_brighter_fatter else 0.0
    every_star = [(GALAXY_SLOT, x_faint), (GALAXY_REFERENCE_FLUX_SLOT, 0.0)]
    without_reserve = [(HELD_OUT_SLOT, 0.0), (HELD_OUT_ZERO_FLUX_SLOT, x_faint)]
    if single_pass:
        return every_star + without_reserve
    return every_star if which == 0 else without_reserve


def _build_ccd_meta(
    s2: dict,
    sig_c: np.ndarray,
    *,
    model_name: str,
    lanczos_a: int,
    n_train_ccd: int,
    use_chrom: bool,
    chrom_cfg: ChromaticConfig,
    chrom_ctx: Optional[dict],
    star_colour_table: str = "",
) -> dict:
    bf3 = s2["bf_slopes_3"]
    meta = dict(
        model=model_name,
        lanczos_a=int(lanczos_a),
        n_train_ccd=int(n_train_ccd),
        c_noise_g=float(s2["eb_noise"]["c_noise_g"]),
        floor_g=float(s2["eb_noise"]["floor_g"]),
        bf_g1=float(bf3[0]),
        bf_g2=float(bf3[1]),
        bf_t=float(bf3[2]),
        sig_g1=float(np.median(sig_c[:, 0])),
        sig_g2=float(np.median(sig_c[:, 1])),
        sig_t=float(np.median(sig_c[:, 2])),
    )
    if use_chrom and chrom_ctx is not None:
        ref_b_ln, ref_v_dcr = _chrom_reference_for_stars(chrom_ctx, chrom_cfg, use_chrom)
        c_coef = s2["chrom_fit"]["chrom_delta_coef"]
        n_chrom_valid = int(np.sum(chrom_ctx["valid"]))
        meta.update(
            chrom_mode=str(chrom_cfg.mode),
            n_chrom_valid=n_chrom_valid,
            star_colour_table="none" if n_chrom_valid < 20 else str(star_colour_table or "attached"),
            p_see=float(chrom_cfg.phys.p_see),
            tan2_z=float(chrom_ctx["tan2_z"]),
            dcr_u1=float(chrom_ctx["dcr_u1"]),
            dcr_u2=float(chrom_ctx["dcr_u2"]),
            T_psf=float(chrom_ctx["T_psf"]),
            chrom_dg1=float(c_coef[0, 0]),
            chrom_dg2=float(c_coef[1, 0]),
            chrom_dT=float(c_coef[2, 0]),
            ref_b_ln=float(ref_b_ln),
            ref_v_dcr=float(ref_v_dcr),
        )
    return meta


def jax_nonaffine_star_fields(
    exp: ExposureData, cfg: Rung2NonAffineConfig, star_colour_table: str = ""
) -> Dict[int, dict]:
    """Fit standalone zero-PSFEx non-affine 40-CCD PSF + Stage-2 GP grids for all 40 CCDs.

    Returns a dict keyed by CCD id ``0..39``, each holding:
      - ``L_glob``: ``(6, n_mod, n_mod)`` sky-aligned Legendre basis,
      - ``L_loc``: ``(6, n_mod, n_mod)`` CCD-local Legendre basis,
      - ``B_loc``: ``(6, n_mod, n_mod)`` PSFEx degree-2 monomial basis,
      - ``grid``: ``(4, M, 19, 9)`` ``STAR_FIELD`` (slot 0: full + F->0 BF; slot 1: train-only at the BF reference magnitude; slot 2: full at that magnitude; slot 3: train-only + F->0 BF),
      - ``stamps``: ``(3, n_mod, n_mod)`` CCD-local ``STAR_FIELD_STAMPS``,
      - ``sampling``, ``lanczos_a``, ``n_train``, ``chi2``, ``meta``, ``seconds``.
    """
    t0 = time.time()

    # When no reserve stars are present, both Stage 1 and Stage 2 fit every
    # selected star in a single pass. With a reserve, Stage 1 leaves the reserve
    # out and Stage 2 fits pass 1 (train-only) then pass 0 (all stars for galaxies).
    has_reserve = bool(np.any(exp.reserve))
    single_pass = not has_reserve
    tr_base_all = exp.acc & (exp.mag > 18.0) & (exp.mag < 22.5) & (exp.snr > 10.0)
    tr_base_s1 = tr_base_all if single_pass else (tr_base_all & (~exp.reserve))
    if int(np.sum(tr_base_s1)) < 20:
        return {}

    exp = without_leftover_sky(exp, cfg, tr_base_s1)
    s1 = fit_rung2_stage1(exp, cfg, tr_base_s1)
    L_glob_40 = s1["L_glob_40"]
    P0 = s1["P0"]
    s0_s1 = s1["s0_s1"]
    sampling = s1["sampling"]
    a = s1["lanczos_a"]
    n_nat = s1["n_nat"]
    n_mod = s1["n_mod"]
    N_pad = s1["N_pad"]
    N = exp.n_stars

    f_hat, var, chi2_s1 = flux_and_smooth_var_jax(
        s1["vig_j"], s1["msk_j"], s0_s1, s1["sky_var_j"], s1["inv_gain_j"]
    )
    kx_z_all = jnp.broadcast_to(s1["kx_zero"], (N_pad, n_nat, n_mod))
    ky_z_all = jnp.broadcast_to(s1["ky_zero"], (N_pad, n_nat, n_mod))
    s0_centered = render_ccd_basis_with_mats(L_glob_40, s1["ccd_j"], s1["psi_j"], kx_z_all, ky_z_all)
    g1_b, g2_b, T_b = jax_adaptive_moments(s0_centered)
    p0_nat_c = render_single_stamp_with_mats(P0, s1["kx_zero"], s1["ky_zero"])
    g1_0, g2_0, T_0 = jax_adaptive_moments(p0_nat_c)
    g1_ref, g2_ref, T_ref = float(g1_0[0]), float(g2_0[0]), max(float(T_0[0]), 1e-6)

    base_theta_stars = np.column_stack([
        np.asarray(g1_b)[:N] - g1_ref,
        np.asarray(g2_b)[:N] - g2_ref,
        np.log(np.clip(np.asarray(T_b)[:N] / T_ref, 0.25, 4.0)),
    ])
    sig_psf = np.sqrt(max(T_ref / 2.0, 0.6))
    r_ap = float(np.clip(cfg.aperture_sigma_mult * sig_psf, 5.0, 12.0)) if cfg.aperture_sigma_mult > 0 else float(cfg.aperture_radius)

    F3_pad, h3_pad = schur_fisher_core3_padded(
        s1["vig_j"], s1["msk_j"], s0_s1, f_hat, var, s1["off_j"], r_ap, True
    )
    F3_np, h3_np = np.asarray(F3_pad)[:N], np.asarray(h3_pad)[:N]
    chi2_np, f_np = np.asarray(chi2_s1)[:N], np.asarray(f_hat)[:N]
    F3_inv, f3_spd = safe_batch_inv(F3_np, min_eig=1e-4)
    theta3_mle = np.einsum("nij,nj->ni", F3_inv, h3_np)

    good_star = (
        tr_base_all
        & f3_spd
        & np.isfinite(chi2_np)
        & (chi2_np < 15.0)
        & (f_np > 100.0)
        & np.all(np.isfinite(theta3_mle), axis=1)
        & (np.abs(theta3_mle[:, 0]) < 0.10)
        & (np.abs(theta3_mle[:, 1]) < 0.10)
        & (np.abs(theta3_mle[:, 2]) < 0.35)
    )

    # Evaluate Stage-1 noiseless base moments on the 19x9 grid nodes of all 40 CCDs in one batch
    u_g, v_g = sf.grid_nodes()
    n_grid = len(u_g)
    L_glob_np = np.asarray(L_glob_40)

    node_ccds = list(range(N_CCDS_FULL))
    node_geom_parts = [sf.points(c, u_g, v_g) for c in node_ccds]
    geom_nodes = {k: np.concatenate([g[k] for g in node_geom_parts], axis=0) for k in node_geom_parts[0]}

    # Compute node base_theta for all 40 CCDs via pure-JAX adaptive moments (zero HSM!)
    n_nodes_tot = N_CCDS_FULL * n_grid
    node_ccd_arr = np.repeat(np.arange(N_CCDS_FULL, dtype=np.int32), n_grid)
    node_psi_fp = np.empty((n_nodes_tot, 6), dtype=np.float64)
    node_u_fp = np.empty(n_nodes_tot, dtype=np.float64)
    node_v_fp = np.empty(n_nodes_tot, dtype=np.float64)
    node_fx = np.empty(n_nodes_tot, dtype=np.float64)
    node_fy = np.empty(n_nodes_tot, dtype=np.float64)
    for c in node_ccds:
        sign = -1.0 if R.is_top_ccd(c) else 1.0
        cx, cy = R.ccd_center_fp(c)
        uc, vc = sign * u_g, sign * v_g
        sl = slice(c * n_grid, (c + 1) * n_grid)
        node_u_fp[sl], node_v_fp[sl] = uc, vc
        node_fx[sl], node_fy[sl] = cx + uc * R.LX, cy + vc * R.LY
        node_psi_fp[sl] = R.ortho_design(uc, vc)
    optics_prior = load_optics_prior(cfg.optics_prior_path) if cfg.use_shared_optics else None
    kx_zn = jnp.broadcast_to(s1["kx_zero"], (n_nodes_tot, n_nat, n_mod))
    ky_zn = jnp.broadcast_to(s1["ky_zero"], (n_nodes_tot, n_nat, n_mod))
    node_nat = render_ccd_basis_with_mats(
        L_glob_40, jnp.asarray(node_ccd_arr), jnp.asarray(node_psi_fp), kx_zn, ky_zn
    )
    g1_n, g2_n, T_n = jax_adaptive_moments(node_nat)
    node_base_theta_all = np.column_stack([
        np.asarray(g1_n) - g1_ref,
        np.asarray(g2_n) - g2_ref,
        np.log(np.clip(np.asarray(T_n) / T_ref, 0.25, 4.0)),
    ])

    geom_all = build_geometry_arrays(exp.fx, exp.fy, exp.u_fp, exp.v_fp, exp.ccd, exp.xa, exp.ya)
    use_chrom = cfg.chromatic.mode != "none"
    chrom_ctx = (
        resolve_exposure_chromatic(exp, np.asarray(P0), sampling, n_nat, cfg.chromatic, lanczos_a=a)
        if use_chrom
        else None
    )
    apply_star_chrom = bool(use_chrom and chrom_ctx is not None and int(np.sum(chrom_ctx["valid"])) >= 20)

    ccd_deriv3_fp_j = jax.vmap(model_basis_derivatives)(L_glob_40[:, 0])
    ccd_deriv3_fp = np.asarray(ccd_deriv3_fp_j)
    use_bf_2d = bool(cfg.use_brighter_fatter and cfg.bf_2d_stage1)
    M_tot = 4 if use_bf_2d else 3
    bf_2d_ortho = np.zeros((n_mod, n_mod), dtype=np.float64)
    x_bf_all = flux_linear_bf_coord(exp.mag)

    # 3 representative nodes per CCD (120 -> padded 128 on both passes; avoids 8192-node VRAM & 2nd JIT)
    cov_idx_sample = np.concatenate([
        np.array([ci * n_grid, ci * n_grid + n_grid // 2, (ci + 1) * n_grid - 1], dtype=np.int32)
        for ci in range(len(node_ccds))
    ])

    grids = {c: np.zeros((N_STAR_FIELD_SLOTS, M_tot, sf.GRID_NY, sf.GRID_NX), dtype=np.float64) for c in node_ccds}
    meta_by_ccd = {}
    star_fit_by_ccd = {}
    star_fit_meta = None
    pre_hyper = None

    # Fit strictly train-only slot 1 first so EB hyperparameters never leak reserve stars.
    passes = (
        [(0, good_star)]
        if single_pass
        else [(1, good_star & (~exp.reserve)), (0, good_star)]
    )
    bf_2d_pass = 0 if single_pass else 1
    fitted = False
    for which, use_mask in passes:
        tr_idx = np.flatnonzero(use_mask)
        if len(tr_idx) < 20:
            continue
        fitted = True
        chrom_tr = (
            dict(
                b_ln=chrom_ctx["b_ln"][tr_idx],
                v_dcr_45=chrom_ctx["v_dcr_45"][tr_idx],
                valid=(
                    chrom_ctx["valid"][tr_idx]
                    if apply_star_chrom
                    else np.zeros(len(tr_idx), dtype=bool)
                ),
                tan2_z=chrom_ctx["tan2_z"],
                dcr_u1=chrom_ctx["dcr_u1"],
                dcr_u2=chrom_ctx["dcr_u2"],
                T_psf=chrom_ctx["T_psf"],
            )
            if use_chrom
            else None
        )
        optics_ctx = (
            prepare_stage2_optics_context(
                optics_prior,
                ccd_tr=exp.ccd[tr_idx], u_tr=exp.u_fp[tr_idx], v_tr=exp.v_fp[tr_idx],
                fx_tr=exp.fx[tr_idx], fy_tr=exp.fy[tr_idx],
                ccd_te=node_ccd_arr, u_te=node_u_fp, v_te=node_v_fp,
                fx_te=node_fx, fy_te=node_fy,
                k_dyn=cfg.optics_k_dyn, poly_deg=cfg.optics_poly_deg,
                ccd_res_scale=cfg.optics_ccd_res_scale,
            )
            if optics_prior is not None
            else None
        )
        s2 = solve_stage2_fisher_gp(
            geom_tr_raw={k: v[tr_idx] for k, v in geom_all.items()},
            geom_te_raw=geom_nodes,
            F3_tr=F3_np[tr_idx],
            h3_tr=h3_np[tr_idx],
            base_theta_tr=base_theta_stars[tr_idx],
            chi2_tr=chi2_np[tr_idx],
            mag_tr=exp.mag[tr_idx],
            xa_tr=exp.xa[tr_idx],
            ya_tr=exp.ya[tr_idx],
            ccd_tr=exp.ccd[tr_idx],
            cov_idx=cov_idx_sample,
            kernel=cfg.kernel,
            fit_gp_hyper=cfg.fit_gp_hyper,
            fit_gp_noise=cfg.fit_gp_hyper,
            fit_ccd_jumps=cfg.fit_ccd_jumps,
            shape_floor=cfg.shape_floor,
            size_floor=cfg.size_floor,
            n_irls=cfg.n_irls,
            huber_z=cfg.huber_z,
            use_brighter_fatter=cfg.use_brighter_fatter,
            chrom_cfg=cfg.chromatic,
            chrom_tr=chrom_tr,
            eb_max_stars=cfg.eb_max_stars,
            pre_hyper=pre_hyper,
            return_loo=(which == 0),
            optics_ctx=optics_ctx,
        )
        if pre_hyper is None:
            pre_hyper = s2["hyper"]

        pred_nodes_3 = s2["pred_mean"]
        bf3 = s2["bf_slopes_3"]
        pred_cov_nodes = s2["pred_cov"] if which == 0 else None

        if which == 0:
            r_diag = np.diagonal(s2["R_blocks"], axis1=1, axis2=2)
            y_tr_all = s2["y_tr"]
            loo_shift_all = s2["loo_shift"]
            star_fit_meta = sf_fit.make_kernel_meta(
                kernel=cfg.kernel,
                p_shape=s2["hyper"]["p_shape"],
                p_size=s2["hyper"]["p_size"],
                has_reserve=has_reserve,
                n_stars=len(tr_idx),
                shared_optics=cfg.use_shared_optics,
                k_dyn=cfg.optics_k_dyn,
                poly_deg=cfg.optics_poly_deg,
                optics_file=str(cfg.optics_prior_path or ""),
                t_ref=float(T_ref * (0.187**2)),
            )
            for c in node_ccds:
                sel_c = exp.ccd[tr_idx] == c
                idx_c = tr_idx[sel_c]
                star_fit_by_ccd[c] = sf_fit.make_star_fit_table(
                    x=exp.pos_ccd[idx_c, 0],
                    y=exp.pos_ccd[idx_c, 1],
                    ra=exp.ra[idx_c],
                    dec=exp.dec[idx_c],
                    snr=exp.snr[idx_c],
                    mag=exp.mag[idx_c],
                    y_val=y_tr_all[sel_c],
                    n_var=r_diag[sel_c],
                    loo_shift=loo_shift_all[sel_c],
                )

        slots = _evaluated_slots(which, single_pass, cfg.use_brighter_fatter)
        for ci, c in enumerate(node_ccds):
            sl = slice(ci * n_grid, (ci + 1) * n_grid)
            base_c = node_base_theta_all[sl]
            for slot, x_ev in slots:
                delta_c = pred_nodes_3[sl] - base_c + x_ev * bf3[None, :]
                grids[c][slot, :3] = delta_c.T.reshape(3, sf.GRID_NY, sf.GRID_NX)
            if which == 0 and pred_cov_nodes is not None:
                sig_c = np.sqrt(
                    np.maximum(np.diagonal(pred_cov_nodes[3 * ci : 3 * (ci + 1)], axis1=1, axis2=2), 0.0)
                )
                n_c_tr = int(np.sum((exp.ccd == c) & tr_base_s1))
                meta_by_ccd[c] = _build_ccd_meta(
                    s2, sig_c,
                    model_name="rung2_nonaffine_shared_optics" if cfg.use_shared_optics else "rung2_nonaffine",
                    lanczos_a=a,
                    n_train_ccd=n_c_tr,
                    use_chrom=use_chrom,
                    chrom_cfg=cfg.chromatic,
                    chrom_ctx=chrom_ctx,
                    star_colour_table=star_colour_table,
                )

        if use_bf_2d and which == bf_2d_pass:
            slot_ref, x_ref_slot = slots[0]
            d3_star_tr = np.zeros((len(tr_idx), 3), dtype=np.float64)
            for c in node_ccds:
                sel_c = exp.ccd[tr_idx] == c
                if not np.any(sel_c):
                    continue
                vals_3 = on_ccd_grid(grids[c][slot_ref, :3], exp.pos_ccd[tr_idx[sel_c]])
                d3_star_tr[sel_c] = vals_3 + (x_bf_all[tr_idx[sel_c]] - x_ref_slot)[:, None] * bf3[None, :]
            if apply_star_chrom:
                d3_star_tr = d3_star_tr + evaluate_chromatic_3(
                    chrom_ctx["b_ln"][tr_idx], chrom_ctx["v_dcr_45"][tr_idx],
                    exp.xa[tr_idx], exp.ya[tr_idx], exp.ccd[tr_idx],
                    chrom_ctx["tan2_z"], chrom_ctx["dcr_u1"], chrom_ctx["dcr_u2"], chrom_ctx["T_psf"],
                    s2["chrom_fit"], cfg.chromatic, chrom_valid=chrom_ctx["valid"][tr_idx],
                )
            d3_star_pad = np.zeros((N_pad, 3), dtype=np.float64)
            d3_star_pad[tr_idx] = d3_star_tr
            pred_star_pad = render_stage2_with_mats(
                L_glob_40, ccd_deriv3_fp_j, s1["ccd_j"], s1["psi_j"],
                jnp.asarray(d3_star_pad), s1["kx_all"], s1["ky_all"],
            )
            bf_2d_ortho, x_bar = fit_2d_bf_stamp_stage1(
                exp, s1, pred_star_pad, f_hat, var, f_np, tr_idx, s2["rob_w_tr"], cfg
            )
            for c in node_ccds:
                grids[c][:, 3, :, :] = -x_bar
                grids[c][[GALAXY_SLOT, HELD_OUT_ZERO_FLUX_SLOT], 3, :, :] += BF_X_FAINT

    if not fitted:
        return {}

    M_inv = np.linalg.inv(
        R.psfex_to_ortho_matrix(MEGACAM_POLZERO1, MEGACAM_POLSCAL1, MEGACAM_POLZERO2, MEGACAM_POLSCAL2)
    )
    elapsed = round(time.time() - t0, 3)

    # Effective per-star reduced pixel chi2 over r<=10 with 0.3% model scatter floor
    # (matches PSFEx CHI2 ~ 1.0 scale for downstream CHI2_THRESH quality gates)
    s0_s1_np = np.asarray(s0_s1)[:N]
    var_np = np.asarray(var)[:N]
    var_eff = var_np + (cfg.star_floor_s1 * f_np[:, None, None] * np.maximum(s0_s1_np, 0.0)) ** 2
    yy_c, xx_c = np.mgrid[:n_nat, :n_nat]
    ap10 = np.hypot(xx_c - n_nat // 2, yy_c - n_nat // 2) <= 10.0
    m_core = exp.masks & ap10[None, :, :]
    res2_core = ((exp.vignets.astype(np.float64) - f_np[:, None, None] * s0_s1_np) ** 2) / np.maximum(var_eff, 1e-12)
    star_chi2_eff = np.sum(np.where(m_core, res2_core, 0.0), axis=(1, 2)) / np.maximum(np.sum(m_core, axis=(1, 2)) - 1.0, 1.0)

    fwhm_pix_ref = float(2.3548200450309493 * np.sqrt(max(T_ref / 2.0, 0.25)))
    out = {}
    for c in node_ccds:
        L_glob_c = L_glob_np[c]
        L_loc_c = R.local_to_global(L_glob_c, c)
        B_loc_c = np.tensordot(M_inv, L_loc_c, axes=(1, 0))
        stamps_fp = (
            np.concatenate([ccd_deriv3_fp[c], bf_2d_ortho[None]], axis=0)
            if use_bf_2d
            else ccd_deriv3_fp[c]
        )
        stamps_loc = stamps_fp[:, ::-1, ::-1].copy() if R.is_top_ccd(c) else stamps_fp.copy()
        sel_c = (exp.ccd == c) & tr_base_s1
        n_c_tr = int(np.sum(sel_c))
        ok_c = sel_c & np.isfinite(star_chi2_eff) & (f_np > 100.0)
        chi2_c = float(np.median(star_chi2_eff[ok_c])) if np.any(ok_c) else 1.0
        out[c] = dict(
            ccd=c,
            L_glob=L_glob_c,
            L_loc=L_loc_c,
            B_loc=B_loc_c,
            grid=grids[c],
            stamps=stamps_loc,
            star_fit=star_fit_by_ccd.get(c),
            star_fit_meta=(
                {**star_fit_meta, "has_reserve": True}
                if (star_fit_meta is not None and c in exp.external_reserve_ccds)
                else star_fit_meta
            ),
            sampling=float(sampling),
            lanczos_a=int(a),
            fwhm_pix=fwhm_pix_ref,
            n_train=n_c_tr,
            n_acc=n_c_tr,
            chi2=chi2_c,
            meta=meta_by_ccd.get(c, {}),
            seconds=elapsed,
        )
    return out


def _write_jpsf_headers(hdr, m: dict) -> None:
    if not m:
        return
    if "model" in m:
        hdr["JPSF_MOD"] = (str(m["model"]), "JAX pixel PSF model family")
    if "lanczos_a" in m:
        hdr["JPSF_LA"] = (int(m["lanczos_a"]), "JAX pixel PSF Lanczos resampling order")
    if "n_train_ccd" in m:
        hdr["JPSF_NTR"] = (int(m["n_train_ccd"]), "CCD training stars used in JAX PSF")
    hdr["JPSF_CNG"] = (round(m["c_noise_g"], 4), "JAX pixel PSF EB shape noise scale")
    hdr["JPSF_FLG"] = (round(m["floor_g"], 6), "JAX pixel PSF EB shape scatter floor")
    hdr["JPSF_BFT"] = (round(m["bf_t"], 6), "JAX pixel PSF BF d(ln T)/dmag")
    hdr["JPSF_BG1"] = (round(m["bf_g1"], 6), "JAX pixel PSF BF d(g1)/dmag")
    hdr["JPSF_SG1"] = (round(m["sig_g1"], 6), "JAX pixel PSF median posterior sigma(g1)")
    hdr["JPSF_ST"] = (round(m["sig_t"], 6), "JAX pixel PSF median posterior sigma(ln T)")
    if "chrom_mode" in m:
        hdr["JPSF_CM"] = (m["chrom_mode"], "JAX pixel PSF chromatic mode")
        if "n_chrom_valid" in m:
            hdr["JPSF_NCV"] = (int(m["n_chrom_valid"]), "Training stars with valid colour")
        if "star_colour_table" in m:
            hdr["JPSF_SCT"] = (str(m["star_colour_table"]), "Star colour table used for chromatic PSF")
        if "p_see" in m:
            hdr["JPSF_PSE"] = (round(float(m["p_see"]), 4), "Chromatic seeing exponent p_see")
        hdr["JPSF_TZ2"] = (round(m["tan2_z"], 6), "Exposure tan^2(zenith) for DCR")
        hdr["JPSF_DU1"] = (round(m["dcr_u1"], 6), "Exposure DCR unit vector u1 = -cos(2q)")
        hdr["JPSF_DU2"] = (round(m["dcr_u2"], 6), "Exposure DCR unit vector u2 = -sin(2q)")
        hdr["JPSF_TPS"] = (round(m["T_psf"], 6), "Exposure median HSM T_psf [arcsec^2]")
        hdr["JPSF_CDT"] = (round(m["chrom_dT"], 5), "EB delta p_see per b_ln")
        hdr["JPSF_CG1"] = (round(m["chrom_dg1"], 5), "EB delta dg1 per b_ln")
        hdr["JPSF_CG2"] = (round(m["chrom_dg2"], 5), "EB delta dg2 per b_ln")
        hdr["JPSF_RBL"] = (round(m.get("ref_b_ln", 0.0), 6), "Reference b_ln (644.20 nm scale) of stored PSF")
        hdr["JPSF_RVD"] = (round(m.get("ref_v_dcr", V_DCR_REF_ARCSEC2), 7), "Reference V_DCR [arcsec^2] of stored PSF")


def write_jax_star_field(hdul, entry: dict) -> None:
    """Append ``STAR_FIELD``, ``STAR_FIELD_STAMPS``, ``STAR_FIT``, and ``JPSF_*`` headers to an open ``.psf`` HDUList."""
    for name in ("STAR_FIELD", "STAR_FIELD_STAMPS", sf_fit.STAR_FIT_HDU):
        if name in hdul:
            del hdul[name]
    hdul.append(fits.ImageHDU(entry["grid"].astype(np.float32), name="STAR_FIELD"))
    hdul.append(fits.ImageHDU(entry["stamps"].astype(np.float32), name="STAR_FIELD_STAMPS"))
    if entry.get("star_fit") is not None and entry.get("star_fit_meta") is not None:
        sf_fit.write_star_fit(hdul, entry["star_fit"], entry["star_fit_meta"], entry["ccd"])
    _write_jpsf_headers(hdul[1].header, entry.get("meta", {}))


def _psf_table(stamps, sampling: float, n_stars: int, chi2: float, prior_mode: str):
    """The ``PSF_DATA`` table of PSFEx's format, for a basis of model stamps."""
    n_basis, n_mod, _ = stamps.shape
    col = fits.Column(
        name="PSF_MASK",
        format=f"{stamps.size}E",
        dim=f"({n_mod},{n_mod},{n_basis})",
        array=stamps[None, ...],
    )
    tbl = fits.BinTableHDU.from_columns([col], name="PSF_DATA")
    hdr = tbl.header
    hdr["POLNAXIS"] = (2, "Number of context parameters")
    hdr["POLNGRP"] = (1, "Number of context groups")
    hdr["POLDEG1"] = (2, "Polynomial degree for group 1")
    hdr["POLGRP1"] = (1, "Polynomial group for axis 1")
    hdr["POLGRP2"] = (1, "Polynomial group for axis 2")
    hdr["POLNAME1"] = ("XWIN_IMAGE", "Name of context parameter 1")
    hdr["POLNAME2"] = ("YWIN_IMAGE", "Name of context parameter 2")
    hdr["POLZERO1"] = (MEGACAM_POLZERO1, "Zero point for axis 1")
    hdr["POLSCAL1"] = (MEGACAM_POLSCAL1, "Scale factor for axis 1")
    hdr["POLZERO2"] = (MEGACAM_POLZERO2, "Zero point for axis 2")
    hdr["POLSCAL2"] = (MEGACAM_POLSCAL2, "Scale factor for axis 2")
    hdr["PSF_SAMP"] = (sampling, "Sampling step of the PSF data [native px]")
    hdr["PSF_NAX1"] = (n_mod, "PSF stamp width")
    hdr["PSF_NAX2"] = (n_mod, "PSF stamp height")
    hdr["PSF_NAX3"] = (n_basis, "Number of PSF basis components")
    hdr["LOADED"] = (n_stars, "Training stars loaded on CCD")
    hdr["ACCEPTED"] = (n_stars, "Training stars used on CCD")
    hdr["CHI2"] = (round(chi2, 4), "Median core reduced chi2 on CCD")
    hdr["PSFREG_P"] = (prior_mode, "JAX standalone non-affine 40-CCD model")
    return tbl


def _write_psf(hdul: fits.HDUList, out_path: str | Path) -> None:
    out_p = Path(out_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(f"{out_p}.tmp.{os.getpid()}")
    hdul.writeto(tmp, overwrite=True)
    os.replace(tmp, out_p)


def write_nonaffine_psf(out_path: str | Path, entry: dict, prior_mode: str) -> None:
    """Write a CCD's entry of :func:`jax_nonaffine_star_fields` as a PSFEx-compatible ``.psf`` file."""
    tbl = _psf_table(
        np.asarray(entry["B_loc"], dtype=np.float32), float(entry["sampling"]),
        int(entry["n_train"]), float(entry["chi2"]), prior_mode,
    )
    tbl.header["PSF_FWHM"] = (round(float(entry["fwhm_pix"]), 4), "Median PSF FWHM [native px]")
    hdul = fits.HDUList([fits.PrimaryHDU(), tbl])
    write_jax_star_field(hdul, entry)
    _write_psf(hdul, out_path)


def write_rejected_psf(out_path: str | Path, prior_mode: str) -> None:
    """Write a minimal PSFEx-compatible ``.psf`` file with ``ACCEPTED = 0``.

    Emitted when an exposure has too few usable PSF stars to fit a model, so
    ``psfex_interp`` rejects each CCD through its star-count gate and the
    workflow drops the exposure cleanly instead of failing the stage.
    """
    tbl = _psf_table(np.zeros((1, 1, 1), dtype=np.float32), 1.0, 0, 0.0, prior_mode)
    _write_psf(fits.HDUList([fits.PrimaryHDU(), tbl]), out_path)


def resolve_jax_device(backend: str = "auto"):
    """Resolve ``backend`` (``auto``, ``gpu``, ``cpu``) to ``(name, jax.Device)``.

    ``gpu`` fails loudly if no CUDA/GPU JAX device is visible; ``cpu`` selects
    the host CPU device explicitly even on GPU nodes; ``auto`` uses GPU when
    present and CPU otherwise.
    """
    norm = str(backend or "auto").strip().lower()
    if norm not in ("auto", "gpu", "cpu"):
        raise ValueError(
            f"Unsupported JAX PSF backend={backend!r}; expected 'auto', 'gpu', or 'cpu'"
        )
    if norm == "cpu" or not threads.jax_gpu_visible():
        threads.start_jax_on_cpu()
    if norm == "cpu":
        return "cpu", jax.devices("cpu")[0]
    try:
        gpus = jax.devices("gpu")
    except RuntimeError:
        gpus = []
    if gpus:
        return "gpu", gpus[0]
    if norm == "gpu":
        raise RuntimeError(
            "JAX PSF backend='gpu' requested, but no GPU device is available to JAX."
        )
    return "cpu", jax.devices("cpu")[0]


def fit_and_write_nonaffine_exposure(
    train_paths: Sequence[str | Path],
    reserve_paths: Sequence[str | Path],
    out_psf_paths_by_ccd: Dict[int, str | Path],
    *,
    cfg: Rung2NonAffineConfig,
    prior_mode: str,
    bpz_dir: str = "",
    gaia_cat: str = "",
    own_star_cat: str = "",
    backend: str = "auto",
) -> Dict[int, dict]:
    """Load an exposure's star catalogues, fit its PSF and write the ``.psf`` files."""
    _, dev = resolve_jax_device(backend)
    eff_cm = cfg.chromatic.mode
    try:
        exp = load_exposure_from_files(train_paths, reserve_paths)
    except EmptyExposureError:
        exp = None

    if exp is None:
        entries: Dict[int, dict] = {}
    else:
        star_colour_table = ""
        if eff_cm != "none":
            if own_star_cat:
                from shapepipe.modules.jax_psf_package.bpz_chromatic import (
                    GAIA_STAR_COLOUR_TABLE,
                    OWN_STAR_COLOUR_TABLE,
                    gaia_star_spectral_moments,
                    load_exposure_gaia_colours,
                    load_exposure_own_star_colours,
                    star_spectral_moments,
                )

                scols = load_exposure_own_star_colours(own_star_cat, exp.ra, exp.dec)
                for col in ("r_i", "g_r", "g_i"):
                    prev = getattr(exp, col)
                    new_arr = scols[col]
                    setattr(
                        exp,
                        col,
                        np.where(np.isfinite(new_arr), new_arr, prev)
                        if prev is not None
                        else new_arr,
                    )
                b_ln, v_dcr, valid = star_spectral_moments(
                    r_i=scols["r_i"], g_r=scols["g_r"], g_i=scols["g_i"]
                )
                used_gaia_fill = False
                if gaia_cat and not np.all(valid):
                    bp_rp = load_exposure_gaia_colours(gaia_cat, exp.ra, exp.dec)
                    gb, gv, gok = gaia_star_spectral_moments(bp_rp, mag_r=exp.mag)
                    fill = (~valid) & gok
                    used_gaia_fill = bool(np.any(fill))
                    b_ln = np.where(fill, gb, b_ln)
                    v_dcr = np.where(fill, gv, v_dcr)
                    valid = valid | fill
                if np.any(valid):
                    exp.b_ln = b_ln
                    exp.v_dcr_45 = v_dcr
                    exp.chrom_valid = valid
                    star_colour_table = (
                        f"{OWN_STAR_COLOUR_TABLE}+{GAIA_STAR_COLOUR_TABLE}"
                        if used_gaia_fill
                        else OWN_STAR_COLOUR_TABLE
                    )
            elif gaia_cat:
                from shapepipe.modules.jax_psf_package.bpz_chromatic import (
                    GAIA_STAR_COLOUR_TABLE,
                    gaia_star_spectral_moments,
                    load_exposure_gaia_colours,
                )

                bp_rp = load_exposure_gaia_colours(gaia_cat, exp.ra, exp.dec)
                b_ln, v_dcr, valid = gaia_star_spectral_moments(bp_rp, mag_r=exp.mag)
                if np.any(valid):
                    exp.b_ln = b_ln
                    exp.v_dcr_45 = v_dcr
                    exp.chrom_valid = valid
                    star_colour_table = GAIA_STAR_COLOUR_TABLE
            elif bpz_dir:
                from shapepipe.modules.jax_psf_package.bpz_chromatic import (
                    load_exposure_star_colours,
                )

                scols = load_exposure_star_colours(bpz_dir, exp.ra, exp.dec)
                for col in ("r_i", "g_r", "g_i"):
                    prev = getattr(exp, col)
                    new_arr = scols[col]
                    setattr(
                        exp,
                        col,
                        np.where(np.isfinite(new_arr), new_arr, prev) if prev is not None else new_arr,
                    )
                from shapepipe.modules.jax_psf_package.data import (
                    _finalize_exposure_colours,
                )

                _finalize_exposure_colours(exp)
                if exp.chrom_valid is not None and np.any(exp.chrom_valid):
                    star_colour_table = "photopipe_desi"

        with jax.default_device(dev):
            entries = jax_nonaffine_star_fields(exp, cfg, star_colour_table)
    for c, out_path in out_psf_paths_by_ccd.items():
        if c in entries:
            write_nonaffine_psf(out_path, entries[c], prior_mode)
        else:
            write_rejected_psf(out_path, prior_mode)
    return entries


def _star_colour_source(own_star_cat, gaia_cat, bpz_dir, n_chrom_valid) -> str:
    """Where :func:`fit_and_write_nonaffine_exposure` took the stars' colours."""
    if own_star_cat:
        return f"own_star_colour_cat {own_star_cat}" + (
            f", then gaia_colour_cat {gaia_cat}" if gaia_cat else "")
    if gaia_cat:
        return f"gaia_colour_cat {gaia_cat}"
    if bpz_dir:
        return f"bpz_dir {bpz_dir}"
    if n_chrom_valid:
        return "the star catalogues' own columns"
    return "none: every star has the mean UNIONS star's colour"


def run_standalone_rung2_exposure(
    train_paths: Sequence[str | Path],
    reserve_paths: Sequence[str | Path],
    out_psf_dir: str | Path,
    *,
    prior_mode: str,
    bpz_dir: str = "",
    gaia_cat: str = "",
    own_star_cat: str = "",
    backend: str = "auto",
) -> dict:
    """Fit the PSF ``prior_mode`` (``PRIORS``) of an exposure, write its ``.psf`` files
    and return a JSON-ready summary."""
    t0 = time.time()
    resolved_backend, _ = resolve_jax_device(backend)
    shared_optics, chromatic_mode = PRIORS[prior_mode]
    config = default_shared_optics_config if shared_optics else default_nonaffine_config
    out_psf_paths_by_ccd = {
        R._ccd_id_from_path(str(p)): Path(out_psf_dir) / f"{Path(p).stem}.psf"
        for p in train_paths
    }
    entries = fit_and_write_nonaffine_exposure(
        train_paths=train_paths,
        reserve_paths=reserve_paths,
        out_psf_paths_by_ccd=out_psf_paths_by_ccd,
        cfg=config(chromatic_mode),
        bpz_dir=bpz_dir,
        gaia_cat=gaia_cat,
        own_star_cat=own_star_cat,
        prior_mode=prior_mode,
        backend=resolved_backend,
    )
    written = [entries[c] for c in out_psf_paths_by_ccd if c in entries]
    if not written:
        return {"status": "no_valid_ccds", "prior_mode": prior_mode, "n_regularized": 0}

    n_acc_med = float(np.median([e["n_train"] for e in written]))
    chi2_med = float(np.median([e["chi2"] for e in written]))
    first_meta = written[0].get("meta", {})
    n_chrom_valid = int(first_meta.get("n_chrom_valid", 0))
    return {
        "status": "ok",
        "backend": resolved_backend,
        "prior_mode": prior_mode,
        "chromatic_mode": chromatic_mode,
        "n_chrom_valid": n_chrom_valid,
        "star_colour_table": first_meta.get("star_colour_table", "none"),
        "p_see": first_meta.get("p_see"),
        "star_colour_source": (
            "none: the model has no colour term"
            if chromatic_mode == "none"
            else _star_colour_source(
                own_star_cat, gaia_cat, bpz_dir, n_chrom_valid)
        ),
        "n_regularized": len(written),
        "n_skipped": len(out_psf_paths_by_ccd) - len(written),
        "median_n_acc": n_acc_med,
        "median_chi2": round(chi2_med, 4),
        "seconds": round(time.time() - t0, 3),
    }
