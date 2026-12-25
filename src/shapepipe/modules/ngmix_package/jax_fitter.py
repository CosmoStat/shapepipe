"""Batched JAX multi-epoch / multi-band Gaussian Levenberg-Marquardt fitter.

Fused analytic-Jacobian Levenberg-Marquardt for multi-epoch, multi-band
``gauss`` (1 ``exp()`` per pixel, scalar-reduced normal equations with zero
Jacobian HBM materialization, exact ngmix ``PriorSimpleSep``), with active-lane
masking inside ``jax.lax.while_loop`` so converged and padded lanes freeze
immediately.
"""

from __future__ import annotations

import jax
import jax.numpy as jnp
import numpy as np

from .batches import (
    DET_MIN,
    FLUX_INIT_MAX,
    FLUX_INIT_MIN,
    G_MAX,
    LM_PARS,
    LM_STEP_PARS,
    PRIOR_PARS,
)


def make_sky_coords(
    n: int,
    jacobs: jax.Array,   # (..., 2, 2) [[dudx, dudy], [dvdx, dvdy]]
    offsets: jax.Array,  # (..., 2) [off_row, off_col]
) -> tuple[jax.Array, jax.Array, jax.Array]:
    """Compute (v, u, area) sky coordinates on an (N, N) stamp matching ngmix.Jacobian."""
    cen = (n - 1.0) / 2.0
    grid_1d = jnp.arange(n, dtype=jnp.float64) - cen
    rg, cg = jnp.meshgrid(grid_1d, grid_1d, indexing="ij")  # (N, N)
    drow = rg - offsets[..., 0, None, None]
    dcol = cg - offsets[..., 1, None, None]
    u = jacobs[..., 0, 0, None, None] * dcol + jacobs[..., 0, 1, None, None] * drow
    v = jacobs[..., 1, 0, None, None] * dcol + jacobs[..., 1, 1, None, None] * drow
    area = jnp.abs(
        jacobs[..., 0, 0] * jacobs[..., 1, 1] - jacobs[..., 0, 1] * jacobs[..., 1, 0]
    )
    return v, u, area


def _gprior_ba_resid_and_jac(
    g1: jax.Array, g2: jax.Array, sigma_g: float
) -> tuple[jax.Array, jax.Array, jax.Array, jax.Array, jax.Array, jax.Array]:
    """Smooth 2-component exact residual for ngmix.priors.GPriorBA(sigma_g).

    r1^2 + r2^2 = g^2/sigma_g^2 - 4*log(1 - g^2) == -2 * ln P_BA(g1, g2) identically,
    and is C^infinity smooth at g = (0, 0).
    Returns (r1, r2, dr1_dg1, dr1_dg2, dr2_dg1, dr2_dg2).
    """
    gsq = g1 * g1 + g2 * g2
    inv_sig2 = 1.0 / (sigma_g * sigma_g)
    # Safe ratio -log1p(-x)/x and its derivative w.r.t. x (Taylor for tiny x)
    small = gsq < 1e-6
    x_safe = jnp.where(small, 0.5, jnp.minimum(gsq, 0.999999))
    ratio = jnp.where(
        small,
        1.0 + gsq * (0.5 + gsq * (1.0 / 3.0 + 0.25 * gsq)),
        -jnp.log1p(-x_safe) / x_safe,
    )
    dratio_dx = jnp.where(
        small,
        0.5 + gsq * (2.0 / 3.0 + gsq * 0.75),
        (1.0 / (1.0 - x_safe) + jnp.log1p(-x_safe) / x_safe) / x_safe,
    )
    alpha = inv_sig2 + 4.0 * ratio
    dalpha_dgsq = 4.0 * dratio_dx
    s = jnp.sqrt(alpha)
    ds_dgsq = dalpha_dgsq / (2.0 * s)

    r1 = s * g1
    r2 = s * g2
    dr1_dg1 = s + 2.0 * g1 * g1 * ds_dgsq
    dr1_dg2 = 2.0 * g1 * g2 * ds_dgsq
    dr2_dg1 = dr1_dg2
    dr2_dg2 = s + 2.0 * g2 * g2 * ds_dgsq
    return r1, r2, dr1_dg1, dr1_dg2, dr2_dg1, dr2_dg2


def _gauss_normal_eqs_single(
    pars: jax.Array,          # (5 + n_bands,)
    images: jax.Array,        # (E, N, N)
    ierrs: jax.Array,         # (E, N, N) = sqrt(max(wt, 0))
    vs: jax.Array,            # (E, N, N)
    us: jax.Array,            # (E, N, N)
    areas: jax.Array,         # (E,)
    psf_irr: jax.Array,       # (E,)
    psf_irc: jax.Array,       # (E,)
    psf_icc: jax.Array,       # (E,)
    band_ids: jax.Array,      # (E,) int32
    n_bands: int,
    cen_sigma: float,
    g_sigma: float,
    use_prior: bool = True,
) -> tuple[jax.Array, jax.Array, jax.Array, jax.Array, jax.Array, jax.Array, jax.Array]:
    """Evaluate exact cost, J^T J, J^T r, valid flag, and s2n sums for 1 galaxy (ZERO Jacobian HBM).

    Uses 1 exp() per pixel and fuses pixel-level gradient accumulation directly into
    (P, P) normal matrix H and (P,) gradient vector grad.
    """
    P = 5 + n_bands
    cen_v, cen_u, g1, g2, T = pars[0], pars[1], pars[2], pars[3], pars[4]
    fluxes = pars[5:]  # (n_bands,)

    gsq = g1 * g1 + g2 * g2
    denom = 1.0 + gsq
    denom2 = denom * denom
    e1 = 2.0 * g1 / denom
    e2 = 2.0 * g2 / denom
    de1_dg1 = 2.0 * (1.0 - g1 * g1 + g2 * g2) / denom2
    de1_dg2 = -4.0 * g1 * g2 / denom2
    de2_dg1 = de1_dg2
    de2_dg2 = 2.0 * (1.0 + g1 * g1 - g2 * g2) / denom2

    # Convolved per-epoch covariances (E,)
    irr = 0.5 * T * (1.0 - e1) + psf_irr
    irc = 0.5 * T * e2 + psf_irc
    icc = 0.5 * T * (1.0 + e1) + psf_icc
    det = irr * icc - irc * irc
    valid_det = jnp.all((det > DET_MIN) & (irr + icc > DET_MIN))

    det_safe = jnp.maximum(det, DET_MIN)
    idet = 1.0 / det_safe
    drr = irr * idet
    drc = irc * idet
    dcc = icc * idet
    norm = 1.0 / (2.0 * np.pi * jnp.sqrt(det_safe))

    def scan_epoch(carry, ep):
        H_acc, g_acc, c_acc, num_acc, den_acc = carry
        im, ierr, v, u, area, drr_e, drc_e, dcc_e, norm_e, flux_e, b_id = ep
        dv = v - cen_v
        du = u - cen_u
        chi2 = dcc_e * dv * dv + drr_e * du * du - 2.0 * drc_e * dv * du
        # Exact single exp() per pixel
        phi = area * norm_e * jnp.exp(-0.5 * jnp.clip(chi2, 0.0, 200.0))
        m = flux_e * phi
        r = (m - im) * ierr

        # Exact analytic derivatives of r = (m - im) * ierr
        mi = m * ierr
        qv = dcc_e * dv - drc_e * du
        qu = drr_e * du - drc_e * dv

        j_cv = mi * qv
        j_cu = mi * qu
        j_irr = 0.5 * mi * (qv * qv - dcc_e)
        j_icc = 0.5 * mi * (qu * qu - drr_e)
        j_irc = mi * (qv * qu + drc_e)

        j_e1 = 0.5 * T * (j_icc - j_irr)
        j_e2 = 0.5 * T * j_irc
        j_g1 = j_e1 * de1_dg1 + j_e2 * de2_dg1
        j_g2 = j_e1 * de1_dg2 + j_e2 * de2_dg2
        j_T = 0.5 * (1.0 - e1) * j_irr + 0.5 * e2 * j_irc + 0.5 * (1.0 + e1) * j_icc
        j_F = phi * ierr

        # Scan over epochs keeps working HBM O(1) in E (1 epoch at a time in L2/HBM)
        J6 = jnp.stack([j_cv, j_cu, j_g1, j_g2, j_T, j_F], axis=0).reshape(6, -1)
        r_flat = r.reshape(-1)
        H6 = J6 @ J6.T
        g6 = J6 @ r_flat
        c_data_e = jnp.sum(r_flat * r_flat)
        mw = m * (ierr * ierr)
        s2n_num_e = jnp.sum(im * mw)
        s2n_den_e = jnp.sum(m * mw)

        if n_bands == 1:
            H_new = H_acc + H6
            g_new = g_acc + g6
            num_new = num_acc + s2n_num_e
            den_new = den_acc + s2n_den_e
        else:
            H_new = H_acc.at[:5, :5].add(H6[:5, :5])
            g_new = g_acc.at[:5].add(g6[:5])
            H_new = H_new.at[:5, 5 + b_id].add(H6[:5, 5])
            H_new = H_new.at[5 + b_id, :5].add(H6[:5, 5])
            H_new = H_new.at[5 + b_id, 5 + b_id].add(H6[5, 5])
            g_new = g_new.at[5 + b_id].add(g6[5])
            num_new = num_acc.at[b_id].add(s2n_num_e)
            den_new = den_acc.at[b_id].add(s2n_den_e)

        return (H_new, g_new, c_acc + c_data_e, num_new, den_new), None

    ep_fluxes = fluxes[band_ids]
    init_carry = (
        jnp.zeros((P, P), dtype=jnp.float64),
        jnp.zeros((P,), dtype=jnp.float64),
        jnp.float64(0.0),
        jnp.zeros((n_bands,), dtype=jnp.float64),
        jnp.zeros((n_bands,), dtype=jnp.float64),
    )
    (H, grad, chi2_data, s2n_num, s2n_den), _ = jax.lax.scan(
        scan_epoch,
        init_carry,
        (images, ierrs, vs, us, areas, drr, drc, dcc, norm, ep_fluxes, band_ids),
    )
    cost = 0.5 * chi2_data

    if use_prior:
        # CenPrior(0, 0, cen_sigma, cen_sigma)
        inv_cs2 = 1.0 / (cen_sigma * cen_sigma)
        H = H.at[0, 0].add(inv_cs2)
        H = H.at[1, 1].add(inv_cs2)
        grad = grad.at[0].add(cen_v * inv_cs2)
        grad = grad.at[1].add(cen_u * inv_cs2)
        cost = cost + 0.5 * (cen_v * cen_v + cen_u * cen_u) * inv_cs2

        # Smooth exact GPriorBA(g_sigma)
        r1, r2, dr1_dg1, dr1_dg2, dr2_dg1, dr2_dg2 = _gprior_ba_resid_and_jac(g1, g2, g_sigma)
        Jg = jnp.array([[dr1_dg1, dr1_dg2], [dr2_dg1, dr2_dg2]], dtype=jnp.float64)
        rg = jnp.array([r1, r2], dtype=jnp.float64)
        H = H.at[2:4, 2:4].add(Jg.T @ Jg)
        grad = grad.at[2:4].add(Jg.T @ rg)
        cost = cost + 0.5 * (r1 * r1 + r2 * r2)

    return cost, H, grad, valid_det, chi2_data, s2n_num, s2n_den


def _gauss_cost_only_single(
    pars: jax.Array,
    images: jax.Array,
    ierrs: jax.Array,
    vs: jax.Array,
    us: jax.Array,
    areas: jax.Array,
    psf_irr: jax.Array,
    psf_irc: jax.Array,
    psf_icc: jax.Array,
    band_ids: jax.Array,
    cen_sigma: float,
    g_sigma: float,
    T_min: float,
    T_max: float,
    F_min: float,
    F_max: float,
    use_prior: bool = True,
) -> tuple[jax.Array, jax.Array]:
    """Fast trial-step cost & validity check (no Jacobian work needed for rejected steps!)."""
    cen_v, cen_u, g1, g2, T = pars[0], pars[1], pars[2], pars[3], pars[4]
    fluxes = pars[5:]
    gsq = g1 * g1 + g2 * g2
    in_bounds = (
        (gsq < G_MAX * G_MAX)
        & (T >= T_min)
        & (T <= T_max)
        & jnp.all((fluxes >= F_min) & (fluxes <= F_max))
        & jnp.all(jnp.isfinite(pars))
    )

    denom = 1.0 + jnp.minimum(gsq, 0.999)
    e1 = 2.0 * g1 / denom
    e2 = 2.0 * g2 / denom
    irr = 0.5 * T * (1.0 - e1) + psf_irr
    irc = 0.5 * T * e2 + psf_irc
    icc = 0.5 * T * (1.0 + e1) + psf_icc
    det = irr * icc - irc * irc
    valid = in_bounds & jnp.all((det > DET_MIN) & (irr + icc > DET_MIN))

    det_safe = jnp.maximum(det, DET_MIN)
    idet = 1.0 / det_safe
    drr = irr * idet
    drc = irc * idet
    dcc = icc * idet
    norm = 1.0 / (2.0 * np.pi * jnp.sqrt(det_safe))

    def ep_chi2(c_acc, ep):
        im, ierr, v, u, area, drr_e, drc_e, dcc_e, norm_e, flux_e = ep
        dv = v - cen_v
        du = u - cen_u
        chi2 = dcc_e * dv * dv + drr_e * du * du - 2.0 * drc_e * dv * du
        m = flux_e * area * norm_e * jnp.exp(-0.5 * jnp.clip(chi2, 0.0, 200.0))
        r = (m - im) * ierr
        return c_acc + jnp.sum(r * r), None

    c_data, _ = jax.lax.scan(
        ep_chi2,
        jnp.float64(0.0),
        (images, ierrs, vs, us, areas, drr, drc, dcc, norm, fluxes[band_ids]),
    )
    cost = 0.5 * c_data
    if use_prior:
        cost = cost + 0.5 * (cen_v * cen_v + cen_u * cen_u) / (cen_sigma * cen_sigma)
        g2_s = jnp.minimum(gsq, 0.9999)
        cost = cost + 0.5 * (g2_s / (g_sigma * g_sigma) - 4.0 * jnp.log1p(-g2_s))
    return jnp.where(valid, cost, jnp.inf), valid


def psf_template_flux_init(
    images: jax.Array,      # (E, N, N)
    weights: jax.Array,     # (E, N, N)
    vs: jax.Array,          # (E, N, N)
    us: jax.Array,          # (E, N, N)
    areas: jax.Array,       # (E,)
    psf_irr: jax.Array,     # (E,)
    psf_irc: jax.Array,     # (E,)
    psf_icc: jax.Array,     # (E,)
    band_ids: jax.Array,    # (E,)
    n_bands: int,
) -> jax.Array:
    """Exact linear PSF-template flux estimate per band (replaces ngmix PSFFluxFitter)."""
    det = jnp.maximum(psf_irr * psf_icc - psf_irc * psf_irc, DET_MIN)
    idet = 1.0 / det
    drr = psf_irr * idet
    drc = psf_irc * idet
    dcc = psf_icc * idet
    norm = 1.0 / (2.0 * np.pi * jnp.sqrt(det))

    def ep_sums(im, wt, v, u, area, drr_e, drc_e, dcc_e, norm_e):
        chi2 = dcc_e * v * v + drr_e * u * u - 2.0 * drc_e * v * u
        tpl = area * norm_e * jnp.exp(-0.5 * jnp.clip(chi2, 0.0, 200.0))
        return jnp.sum(tpl * im * wt), jnp.sum(tpl * tpl * wt)

    xc, m2 = jax.vmap(ep_sums)(images, weights, vs, us, areas, drr, drc, dcc, norm)
    fluxes = []
    for b in range(n_bands):
        mb = (band_ids == b).astype(jnp.float64)
        f_b = jnp.sum(xc * mb) / jnp.maximum(jnp.sum(m2 * mb), 1e-30)
        fluxes.append(jnp.clip(f_b, FLUX_INIT_MIN, FLUX_INIT_MAX))
    return jnp.stack(fluxes, axis=0)


def fit_gauss_lm_batch(
    images: jax.Array,       # (M, E, N, N)
    weights: jax.Array,      # (M, E, N, N)
    vs: jax.Array,           # (M, E, N, N)
    us: jax.Array,           # (M, E, N, N)
    areas: jax.Array,        # (M, E)
    psf_irr: jax.Array,      # (M, E)
    psf_irc: jax.Array,      # (M, E)
    psf_icc: jax.Array,      # (M, E)
    band_ids: jax.Array,     # (E,) or (M, E) int32
    n_bands: int,
    init_pars: jax.Array,    # (M, 5 + n_bands)
    cen_sigma: float,
    g_sigma: float = PRIOR_PARS["g_sigma"],
    T_min: float = PRIOR_PARS["T_min"],
    T_max: float = PRIOR_PARS["T_max"],
    F_min: float = PRIOR_PARS["F_min"],
    F_max: float = PRIOR_PARS["F_max"],
    use_prior: bool = True,
    max_iter: int = LM_PARS["max_iter"],
    ftol: float = LM_PARS["ftol"],
    xtol: float = LM_PARS["xtol"],
    accept_tol: float = LM_PARS["accept_tol"],
    active_mask: jax.Array | None = None,
    compact: bool = True,
) -> dict[str, jax.Array]:
    """Batched Levenberg-Marquardt with active-lane compaction & Marquardt diagonal damping.

    Converged and masked-out lanes freeze immediately; slow outliers are compacted
    into smaller sub-batches at iterations 25 and 60 so they cannot stall converged
    lanes. A lane still active at max_iter counts as converged if its last accepted
    step met ``accept_tol`` (relative cost or step change).
    """
    M, E = images.shape[:2]
    P = 5 + n_bands
    ierrs = jnp.sqrt(jnp.maximum(weights, 0.0))
    n_valid_pix = jnp.sum(weights > 0.0, axis=(1, 2, 3)).astype(jnp.float64)

    cs = jnp.broadcast_to(jnp.asarray(cen_sigma, dtype=jnp.float64), (M,))
    bids = jnp.broadcast_to(jnp.asarray(band_ids, dtype=jnp.int32), (M, E))
    eye_P = jnp.eye(P, dtype=jnp.float64)[None, :, :]

    v_normal = jax.vmap(
        lambda p, im, ie, v, u, a, pr, px, pc, bid, c: _gauss_normal_eqs_single(
            p, im, ie, v, u, a, pr, px, pc, bid, n_bands, c, g_sigma, use_prior
        )
    )
    v_cost = jax.vmap(
        lambda p, im, ie, v, u, a, pr, px, pc, bid, c: _gauss_cost_only_single(
            p, im, ie, v, u, a, pr, px, pc, bid,
            c, g_sigma, T_min, T_max, F_min, F_max, use_prior,
        )
    )

    def _run_stage(state, data, limit):
        im_d, ie_d, v_d, u_d, a_d, pr_d, px_d, pc_d, bid_d, cs_d = data

        def cond_fn(st):
            it, _, _, _, _, _, _, _, _, _, active, _, _, _ = st
            return (it < limit) & jnp.any(active)

        def body_fn(st):
            (
                it, pars, cost, H, grad, valid, chi2_d, s2n_n, s2n_d,
                lam, active, converged, lane_iters, loose,
            ) = st

            diag_H = jnp.diagonal(H, axis1=-2, axis2=-1)
            scale_diag = jnp.maximum(diag_H, LM_STEP_PARS["diag_floor"])
            A = (
                H
                + (lam[:, None] * scale_diag)[:, :, None] * eye_P
                + LM_STEP_PARS["diag_reg"] * eye_P
            )
            dp = jnp.linalg.solve(A, -grad[..., None])[..., 0]
            dp = jnp.where(jnp.all(jnp.isfinite(dp), axis=-1, keepdims=True), dp, 0.0)

            trial_pars = pars + dp
            trial_cost, trial_valid = v_cost(
                trial_pars, im_d, ie_d, v_d, u_d, a_d, pr_d, px_d, pc_d, bid_d, cs_d,
            )

            improved = active & trial_valid & (trial_cost < cost)

            def _eval_improved(_):
                return v_normal(
                    jnp.where(improved[:, None], trial_pars, pars),
                    im_d, ie_d, v_d, u_d, a_d, pr_d, px_d, pc_d, bid_d, cs_d,
                )

            def _keep_cached(_):
                return cost, H, grad, valid, chi2_d, s2n_n, s2n_d

            (
                new_cost_ev, new_H_ev, new_grad_ev, new_valid_ev,
                new_chi2_ev, new_s2n_n_ev, new_s2n_d_ev,
            ) = jax.lax.cond(jnp.any(improved), _eval_improved, _keep_cached, None)

            rel_df = jnp.abs(cost - trial_cost) / jnp.maximum(cost, 1.0e-12)
            rel_dx = jnp.linalg.norm(dp, axis=-1) / jnp.maximum(jnp.linalg.norm(pars, axis=-1), 1.0e-6)
            step_conv = improved & ((rel_df < ftol) | (rel_dx < xtol))
            next_loose = jnp.where(
                improved, (rel_df < accept_tol) | (rel_dx < accept_tol), loose)
            lam_exhausted = active & (~improved) & (lam >= LM_STEP_PARS["lam_exhausted"])

            next_pars = jnp.where(improved[:, None], trial_pars, pars)
            next_cost = jnp.where(improved, new_cost_ev, cost)
            next_H = jnp.where(improved[:, None, None], new_H_ev, H)
            next_grad = jnp.where(improved[:, None], new_grad_ev, grad)
            next_valid = jnp.where(improved, new_valid_ev, valid)
            next_chi2 = jnp.where(improved, new_chi2_ev, chi2_d)
            next_s2n_n = jnp.where(improved[:, None], new_s2n_n_ev, s2n_n)
            next_s2n_d = jnp.where(improved[:, None], new_s2n_d_ev, s2n_d)
            next_lam = jnp.where(
                active,
                jnp.where(
                    improved,
                    jnp.maximum(lam * LM_STEP_PARS["lam_down"], LM_STEP_PARS["lam_min"]),
                    jnp.minimum(lam * LM_STEP_PARS["lam_up"], LM_STEP_PARS["lam_max"]),
                ),
                lam,
            )
            next_conv = (
                converged
                | step_conv
                | (lam_exhausted & (jnp.linalg.norm(grad, axis=-1) < LM_STEP_PARS["grad_tol"]))
            )
            next_active = active & (~next_conv) & (~lam_exhausted)
            next_lane_iters = lane_iters + active.astype(jnp.int32)
            return (
                it + 1,
                next_pars,
                next_cost,
                next_H,
                next_grad,
                next_valid,
                next_chi2,
                next_s2n_n,
                next_s2n_d,
                next_lam,
                next_active,
                next_conv,
                next_lane_iters,
                next_loose,
            )

        return jax.lax.while_loop(cond_fn, body_fn, state)

    def _run_compacted(state, full_data, K, limit):
        active = state[10]
        n_act = jnp.sum(active)

        def _do_work(st):
            def _sub(st_in):
                idx = jnp.nonzero(st_in[10], size=K, fill_value=0)[0]
                slot_ok = jnp.arange(K) < jnp.sum(st_in[10])
                sub_st = (st_in[0],) + tuple(x[idx] for x in st_in[1:])
                sub_st = sub_st[:10] + (sub_st[10] & slot_ok,) + sub_st[11:]
                sub_data = tuple(x[idx] for x in full_data)
                sub_out = _run_stage(sub_st, sub_data, limit)
                sc_idx = jnp.where(slot_ok, idx, M)
                return (sub_out[0],) + tuple(
                    orig.at[sc_idx].set(upd, mode="drop")
                    for orig, upd in zip(st_in[1:], sub_out[1:])
                )

            def _full(st_in):
                return _run_stage(st_in, full_data, limit)

            return jax.lax.cond(n_act <= K, _sub, _full, st)

        return jax.lax.cond((state[0] < limit) & (n_act > 0), _do_work, lambda st: st, state)

    full_data = (images, ierrs, vs, us, areas, psf_irr, psf_irc, psf_icc, bids, cs)
    cost0, H0, grad0, valid0, chi2_0, s2n_num0, s2n_den0 = v_normal(
        init_pars, *full_data
    )
    lam0 = jnp.full((M,), LM_STEP_PARS["init_lam"], dtype=jnp.float64)
    active0 = valid0 & jnp.isfinite(cost0) & (n_valid_pix > P)
    if active_mask is not None:
        active0 = active0 & jnp.asarray(active_mask, dtype=jnp.bool_)
    converged0 = jnp.zeros((M,), dtype=jnp.bool_)
    iters0 = jnp.zeros((M,), dtype=jnp.int32)

    state = (
        jnp.int32(0), init_pars, cost0, H0, grad0, valid0, chi2_0, s2n_num0, s2n_den0,
        lam0, active0, converged0, iters0, converged0,
    )
    if compact and M >= 64 and max_iter > 25:
        state = _run_stage(state, full_data, 25)
        if max_iter > 60:
            state = _run_compacted(state, full_data, max(M // 4, 16), 60)
            state = _run_compacted(state, full_data, max(M // 8, 16), max_iter)
        else:
            state = _run_compacted(state, full_data, max(M // 4, 16), max_iter)
    else:
        state = _run_stage(state, full_data, max_iter)

    (
        _, pars, _, H_ev, _, valid_fin, chi2_data, s2n_num, s2n_den,
        _, active, converged, lane_iters, loose,
    ) = state
    converged = converged | (active & loose)

    # Final exact stats & covariance matching ngmix leastsqbound (pcov = inv(J^T J) * chi2_data / dof)
    dof = jnp.maximum(n_valid_pix - P, 1.0)
    s_sq = chi2_data / dof
    pcov0 = jnp.linalg.inv(H_ev + LM_STEP_PARS["cov_reg"] * eye_P)
    pcov = pcov0 * s_sq[:, None, None]
    diag_cov = jnp.diagonal(pcov, axis1=-2, axis2=-1)
    good_cov = jnp.all(jnp.isfinite(pcov), axis=(1, 2)) & jnp.all(diag_cov > 0.0, axis=1)
    ok = converged & valid_fin & good_cov & (n_valid_pix > P)
    flags = jnp.where(ok, jnp.int32(0), jnp.int32(1))

    tot_num = jnp.sum(s2n_num, axis=-1)
    tot_den = jnp.sum(s2n_den, axis=-1)
    s2n = jnp.where(tot_den > 0.0, tot_num / jnp.sqrt(jnp.maximum(tot_den, 1e-300)), 0.0)
    s2n_band = jnp.where(s2n_den > 0.0, s2n_num / jnp.sqrt(jnp.maximum(s2n_den, 1e-300)), 0.0)
    perr = jnp.sqrt(jnp.maximum(diag_cov, 0.0))

    return {
        "pars": pars,
        "pars_err": perr,
        "pars_cov": pcov,
        "g": pars[:, 2:4],
        "g_err": perr[:, 2:4],
        "T": pars[:, 4],
        "T_err": perr[:, 4],
        "flux": pars[:, 5:],
        "flux_err": perr[:, 5:],
        "s2n": s2n,
        "s2n_band": s2n_band,
        "chi2per": s_sq,
        "flags": flags,
        "niter": lane_iters,
    }
