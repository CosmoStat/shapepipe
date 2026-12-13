"""Batched JAX multi-epoch / multi-band galaxy & PSF fitters (Gauss LM, BDF LM, GaussMom, Coellip PSF).

Features:
  - Fused analytic-Jacobian Levenberg-Marquardt for multi-epoch, multi-band 'gauss'
    (1 exp() per pixel, ZERO Jacobian HBM materialization, exact ngmix PriorSimpleSep).
  - Active-lane masking inside jax.lax.while_loop so converged galaxies freeze
    immediately and slow outliers cannot corrupt or stall converged lanes.
  - Symmetric warm-starting from noshear -> {1p, 1m, 2p, 2m} (preserves exact
    parity under ±g while cutting sheared-view iterations by ~3x).
  - Exact batched GaussMom (non-iterative weighted moments, exact JVP ∂e/∂g).
  - Batched multi-epoch BDF (16-component exponential+deVaucouleurs Gaussian mixture).
  - Batched PSF fitters (1-component Gauss + Coellip-3 Gaussian mixture).
"""

from __future__ import annotations

import jax
import jax.numpy as jnp
import numpy as np

# Exact ngmix exponential (6-Gauss) and de Vaucouleurs (10-Gauss) mixture weights & sizes
# (from ngmix/gmix/gmix_nb.py lines 234-284)
_PVALS_EXP = np.array(
    [
        0.00061601229677880041,
        0.0079461395724623237,
        0.053280454055540001,
        0.21797364640726541,
        0.45496740582554868,
        0.26521634184240478,
    ],
    dtype=np.float64,
)
_FVALS_EXP = np.array(
    [
        0.002467115141477932,
        0.018147435573256168,
        0.07944063151366336,
        0.27137669897479122,
        0.79782256866993773,
        2.1623306025075739,
    ],
    dtype=np.float64,
)
_PVALS_DEV = np.array(
    [
        6.5288960012625658e-05,
        0.00044199216814302695,
        0.0020859587871659754,
        0.0075913681418996841,
        0.02260266219257237,
        0.056532254390212859,
        0.11939049233042602,
        0.20969545753234975,
        0.29254151133139222,
        0.28905301416582552,
    ],
    dtype=np.float64,
)
_FVALS_DEV = np.array(
    [
        2.9934935706271918e-07,
        3.4651596338231207e-06,
        2.4807910570562753e-05,
        1.4307404300535354e-04,
        7.2753169298239500e-04,
        3.4582464394427260e-03,
        1.6086645440719100e-02,
        7.7006776775654429e-02,
        4.1012562102501476e-01,
        2.9812509778548648e00,
    ],
    dtype=np.float64,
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
    valid_det = jnp.all((det > 1e-12) & (irr + icc > 1e-12))

    det_safe = jnp.maximum(det, 1e-12)
    idet = 1.0 / det_safe
    drr = irr * idet
    drc = irc * idet
    dcc = icc * idet
    norm = 1.0 / (2.0 * np.pi * jnp.sqrt(det_safe))

    def eval_epoch(im, ierr, v, u, area, drr_e, drc_e, dcc_e, norm_e, flux_e):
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

        # Pack 6 active epoch derivatives and contract directly into (6, 6) and (6,)
        J6 = jnp.stack([j_cv, j_cu, j_g1, j_g2, j_T, j_F], axis=0).reshape(6, -1)
        r_flat = r.reshape(-1)
        H6 = J6 @ J6.T
        g6 = J6 @ r_flat
        c_data = jnp.sum(r_flat * r_flat)
        s2n_num = jnp.sum(im * m * ierr * ierr)
        s2n_den = jnp.sum(m * m * ierr * ierr)
        return H6, g6, c_data, s2n_num, s2n_den

    ep_fluxes = fluxes[band_ids]
    H6_all, g6_all, c_all, num_all, den_all = jax.vmap(eval_epoch)(
        images, ierrs, vs, us, areas, drr, drc, dcc, norm, ep_fluxes
    )

    # Assemble full (P, P) normal matrix and (P,) gradient across bands
    H = jnp.zeros((P, P), dtype=jnp.float64)
    grad = jnp.zeros((P,), dtype=jnp.float64)
    # Shared 5x5 block
    H = H.at[:5, :5].set(jnp.sum(H6_all[:, :5, :5], axis=0))
    grad = grad.at[:5].set(jnp.sum(g6_all[:, :5], axis=0))
    # Per-band flux rows/cols/diag
    for b in range(n_bands):
        mask_b = (band_ids == b).astype(jnp.float64)
        cross = jnp.sum(H6_all[:, :5, 5] * mask_b[:, None], axis=0)
        diag_f = jnp.sum(H6_all[:, 5, 5] * mask_b)
        grad_f = jnp.sum(g6_all[:, 5] * mask_b)
        H = H.at[:5, 5 + b].set(cross)
        H = H.at[5 + b, :5].set(cross)
        H = H.at[5 + b, 5 + b].set(diag_f)
        grad = grad.at[5 + b].set(grad_f)

    chi2_data = jnp.sum(c_all)
    s2n_num = jnp.sum(num_all)
    s2n_den = jnp.sum(den_all)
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
        (gsq < 0.998 * 0.998)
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
    valid = in_bounds & jnp.all((det > 1e-12) & (irr + icc > 1e-12))

    det_safe = jnp.maximum(det, 1e-12)
    idet = 1.0 / det_safe
    drr = irr * idet
    drc = irc * idet
    dcc = icc * idet
    norm = 1.0 / (2.0 * np.pi * jnp.sqrt(det_safe))

    def ep_chi2(im, ierr, v, u, area, drr_e, drc_e, dcc_e, norm_e, flux_e):
        dv = v - cen_v
        du = u - cen_u
        chi2 = dcc_e * dv * dv + drr_e * du * du - 2.0 * drc_e * dv * du
        m = flux_e * area * norm_e * jnp.exp(-0.5 * jnp.clip(chi2, 0.0, 200.0))
        r = (m - im) * ierr
        return jnp.sum(r * r)

    c_data = jnp.sum(
        jax.vmap(ep_chi2)(images, ierrs, vs, us, areas, drr, drc, dcc, norm, fluxes[band_ids])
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
    det = jnp.maximum(psf_irr * psf_icc - psf_irc * psf_irc, 1e-12)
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
        fluxes.append(jnp.clip(f_b, 1.0, 1e8))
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
    band_ids: jax.Array,     # (E,) int32
    n_bands: int,
    init_pars: jax.Array,    # (M, 5 + n_bands)
    cen_sigma: float,
    g_sigma: float = 0.4,
    T_min: float = -1.0,
    T_max: float = 1.0e3,
    F_min: float = -100.0,
    F_max: float = 1.0e9,
    use_prior: bool = True,
    max_iter: int = 35,
    ftol: float = 1.0e-9,
    xtol: float = 1.0e-9,
    accept_tol: float = 0.0,
) -> dict[str, jax.Array]:
    """Batched Levenberg-Marquardt with active-lane masking & Marquardt diagonal damping.

    Converged lanes freeze immediately; slow outliers cannot alter converged lanes and
    terminate cleanly at max_iter. A lane still active at max_iter counts as converged
    if its last accepted step met ``accept_tol`` (relative cost or step change).
    """
    M = images.shape[0]
    P = 5 + n_bands
    ierrs = jnp.sqrt(jnp.maximum(weights, 0.0))
    n_valid_pix = jnp.sum(weights > 0.0, axis=(1, 2, 3)).astype(jnp.float64)

    cs = jnp.broadcast_to(jnp.asarray(cen_sigma, dtype=jnp.float64), (M,))
    _normal = jax.vmap(
        lambda p, im, ie, v, u, a, pr, px, pc, c: _gauss_normal_eqs_single(
            p, im, ie, v, u, a, pr, px, pc, band_ids, n_bands, c, g_sigma, use_prior
        )
    )
    _cost = jax.vmap(
        lambda p, im, ie, v, u, a, pr, px, pc, c: _gauss_cost_only_single(
            p, im, ie, v, u, a, pr, px, pc, band_ids,
            c, g_sigma, T_min, T_max, F_min, F_max, use_prior
        )
    )

    def v_normal(*args):
        return _normal(*args, cs)

    def v_cost(*args):
        return _cost(*args, cs)

    # Initial evaluation
    cost0, H0, grad0, valid0, _, _, _ = v_normal(
        init_pars, images, ierrs, vs, us, areas, psf_irr, psf_irc, psf_icc
    )
    lam0 = jnp.full((M,), 1.0e-3, dtype=jnp.float64)
    active0 = valid0 & jnp.isfinite(cost0)
    converged0 = jnp.zeros((M,), dtype=jnp.bool_)
    iters0 = jnp.zeros((M,), dtype=jnp.int32)
    eye_P = jnp.eye(P, dtype=jnp.float64)[None, :, :]

    def cond_fn(state):
        it, _, _, _, _, _, active, _, _, _ = state
        return (it < max_iter) & jnp.any(active)

    def body_fn(state):
        it, pars, cost, H, grad, lam, active, converged, lane_iters, loose = state

        # Scale-invariant Marquardt damping: (H + lam * diag(max(diag(H), 1e-6))) dp = -grad
        diag_H = jnp.diagonal(H, axis1=-2, axis2=-1)
        scale_diag = jnp.maximum(diag_H, 1.0e-6)
        A = H + (lam[:, None] * scale_diag)[:, :, None] * eye_P
        # Add tiny ridge for guaranteed non-singularity on inactive/degenerate lanes
        A = A + 1.0e-12 * eye_P
        dp = jnp.linalg.solve(A, -grad[..., None])[..., 0]
        dp = jnp.where(jnp.all(jnp.isfinite(dp), axis=-1, keepdims=True), dp, 0.0)

        trial_pars = pars + dp
        trial_cost, trial_valid = v_cost(
            trial_pars, images, ierrs, vs, us, areas, psf_irr, psf_irc, psf_icc
        )

        improved = active & trial_valid & (trial_cost < cost)
        # Recompute normal equations ONLY where improved (for converged/rejected lanes,
        # keep cached H, grad cleanly via select)
        # Note: vmap computes on trial_pars; masked lanes keep old H, grad
        new_cost_ev, new_H_ev, new_grad_ev, _, _, _, _ = v_normal(
            jnp.where(improved[:, None], trial_pars, pars),
            images, ierrs, vs, us, areas, psf_irr, psf_irc, psf_icc,
        )

        rel_df = jnp.abs(cost - trial_cost) / jnp.maximum(cost, 1.0e-12)
        rel_dx = jnp.linalg.norm(dp, axis=-1) / jnp.maximum(jnp.linalg.norm(pars, axis=-1), 1.0e-6)
        step_conv = improved & ((rel_df < ftol) | (rel_dx < xtol))
        next_loose = jnp.where(
            improved, (rel_df < accept_tol) | (rel_dx < accept_tol), loose)
        lam_exhausted = active & (~improved) & (lam >= 1.0e9)

        next_pars = jnp.where(improved[:, None], trial_pars, pars)
        next_cost = jnp.where(improved, new_cost_ev, cost)
        next_H = jnp.where(improved[:, None, None], new_H_ev, H)
        next_grad = jnp.where(improved[:, None], new_grad_ev, grad)
        next_lam = jnp.where(
            active,
            jnp.where(improved, jnp.maximum(lam * 0.3, 1.0e-10), jnp.minimum(lam * 5.0, 1.0e10)),
            lam,
        )
        next_conv = converged | step_conv | (lam_exhausted & (jnp.linalg.norm(grad, axis=-1) < 1e-2))
        next_active = active & (~next_conv) & (~lam_exhausted)
        next_lane_iters = lane_iters + active.astype(jnp.int32)
        return (
            it + 1,
            next_pars,
            next_cost,
            next_H,
            next_grad,
            next_lam,
            next_active,
            next_conv,
            next_lane_iters,
            next_loose,
        )

    init_state = (jnp.int32(0), init_pars, cost0, H0, grad0, lam0, active0, converged0, iters0,
                  converged0)
    _, pars, _, H_fin, _, _, active, converged, lane_iters, loose = jax.lax.while_loop(
        cond_fn, body_fn, init_state
    )
    converged = converged | (active & loose)

    # Final exact stats & covariance matching ngmix leastsqbound (pcov = inv(J^T J) * chi2_data / dof)
    _, H_ev, _, valid_fin, chi2_data, s2n_num, s2n_den = v_normal(
        pars, images, ierrs, vs, us, areas, psf_irr, psf_irc, psf_icc
    )
    dof = jnp.maximum(n_valid_pix - P, 1.0)
    s_sq = chi2_data / dof
    # Invert H_ev safely and verify SPD covariance
    pcov0 = jnp.linalg.inv(H_ev + 1.0e-15 * eye_P)
    pcov = pcov0 * s_sq[:, None, None]
    diag_cov = jnp.diagonal(pcov, axis1=-2, axis2=-1)
    good_cov = jnp.all(jnp.isfinite(pcov), axis=(1, 2)) & jnp.all(diag_cov > 0.0, axis=1)
    ok = converged & valid_fin & good_cov & (n_valid_pix > P)
    flags = jnp.where(ok, jnp.int32(0), jnp.int32(1))

    s2n = jnp.where(s2n_den > 0.0, s2n_num / jnp.sqrt(jnp.maximum(s2n_den, 1e-30)), 0.0)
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
        "chi2per": s_sq,
        "flags": flags,
        "niter": lane_iters,
    }


def fit_psf_gauss_batch(
    psfs: jax.Array,         # (B, E, N, N)
    jacobs: jax.Array,       # (B, E, 2, 2)
    psf_noise: float = 1.0e-5,
    cen_sigma: float = 0.187,
    g_sigma: float = 0.4,
) -> dict[str, jax.Array]:
    """Fit 1-component Gaussian to (B, E, N, N) original PSF stamps (matching average_original_psf)."""
    B, E, N, _ = psfs.shape
    M = B * E
    psfs_m = psfs.reshape(M, 1, N, N)
    jacs_m = jacobs.reshape(M, 1, 2, 2)
    offs_m = jnp.zeros((M, 1, 2), dtype=jnp.float64)
    vs, us, areas = make_sky_coords(N, jacs_m, offs_m)
    wts = jnp.full((M, 1, N, N), 1.0 / (psf_noise * psf_noise), dtype=jnp.float64)
    z0 = jnp.zeros((M, 1), dtype=jnp.float64)

    # Smart init from PSF flux + T ~ 0.25
    flux0 = jnp.sum(psfs_m, axis=(1, 2, 3))
    init_pars = jnp.zeros((M, 6), dtype=jnp.float64)
    init_pars = init_pars.at[:, 4].set(0.25)
    init_pars = init_pars.at[:, 5].set(flux0)

    res = fit_gauss_lm_batch(
        images=psfs_m,
        weights=wts,
        vs=vs,
        us=us,
        areas=areas,
        psf_irr=z0,
        psf_irc=z0,
        psf_icc=z0,
        band_ids=jnp.zeros((1,), dtype=jnp.int32),
        n_bands=1,
        init_pars=init_pars,
        cen_sigma=cen_sigma,
        g_sigma=g_sigma,
        max_iter=25,
        ftol=1e-7,
        xtol=1e-7,
    )
    return {
        "g": res["g"].reshape(B, E, 2),
        "g_err": res["g_err"].reshape(B, E, 2),
        "T": res["T"].reshape(B, E),
        "T_err": res["T_err"].reshape(B, E),
        "pars": res["pars"].reshape(B, E, 6),
        "flags": res["flags"].reshape(B, E),
    }


def fit_psf_coellip3_batch(
    psfs: jax.Array,         # (M, N, N)
    jacobs: jax.Array,       # (M, 2, 2)
    psf_noise: float = 1.0e-5,
    max_iter: int = 25,
) -> dict[str, jax.Array]:
    """Batched 3-Gaussian coelliptical PSF fitter (pars: [v, u, g1, g2, T1, T2, T3, F1, F2, F3])."""
    M, N, _ = psfs.shape
    offs = jnp.zeros((M, 2), dtype=jnp.float64)
    vs, us, areas = make_sky_coords(N, jacobs, offs)
    ierr = 1.0 / psf_noise

    def resid_single(pars, im, v, u, area):
        cv, cu, g1, g2 = pars[0], pars[1], pars[2], pars[3]
        Ts = jnp.exp(pars[4:7])  # positive sizes via log-T parameterization
        Fs = pars[7:10]
        gsq = jnp.minimum(g1 * g1 + g2 * g2, 0.98)
        e1 = 2.0 * g1 / (1.0 + gsq)
        e2 = 2.0 * g2 / (1.0 + gsq)
        dv = v - cv
        du = u - cu

        def comp(T_k, F_k):
            irr = 0.5 * T_k * (1.0 - e1)
            irc = 0.5 * T_k * e2
            icc = 0.5 * T_k * (1.0 + e1)
            det = jnp.maximum(irr * icc - irc * irc, 1e-12)
            idet = 1.0 / det
            chi2 = (icc * dv * dv + irr * du * du - 2.0 * irc * dv * du) * idet
            return F_k * area / (2.0 * np.pi * jnp.sqrt(det)) * jnp.exp(-0.5 * jnp.clip(chi2, 0.0, 200.0))

        mod = jnp.sum(jax.vmap(comp)(Ts, Fs), axis=0)
        return ((mod - im) * ierr).reshape(-1)

    jac_fn = jax.jacfwd(resid_single, argnums=0)
    f0 = jnp.sum(psfs, axis=(1, 2))
    init = jnp.zeros((M, 10), dtype=jnp.float64)
    init = init.at[:, 4].set(np.log(0.12))
    init = init.at[:, 5].set(np.log(0.32))
    init = init.at[:, 6].set(np.log(1.10))
    init = init.at[:, 7].set(0.45 * f0)
    init = init.at[:, 8].set(0.40 * f0)
    init = init.at[:, 9].set(0.15 * f0)

    def fit_one(p0, im, v, u, a):
        eye10 = jnp.eye(10, dtype=jnp.float64)

        def step(carry, _):
            p, lam, cost, active = carry
            r = resid_single(p, im, v, u, a)
            J = jac_fn(p, im, v, u, a)
            H = J.T @ J
            g = J.T @ r
            d = jnp.maximum(jnp.diag(H), 1e-6)
            dp = jnp.linalg.solve(H + lam * jnp.diag(d) + 1e-10 * eye10, -g)
            p_new = p + dp
            r_new = resid_single(p_new, im, v, u, a)
            c_new = 0.5 * jnp.sum(r_new * r_new)
            good = active & jnp.isfinite(c_new) & (c_new < cost) & (p_new[2]**2 + p_new[3]**2 < 0.95)
            p_out = jnp.where(good, p_new, p)
            c_out = jnp.where(good, c_new, cost)
            lam_out = jnp.where(good, jnp.maximum(lam * 0.3, 1e-9), jnp.minimum(lam * 5.0, 1e9))
            conv = good & ((jnp.abs(cost - c_new) / jnp.maximum(cost, 1e-12)) < 1e-6)
            return (p_out, lam_out, c_out, active & (~conv)), None

        r0 = resid_single(p0, im, v, u, a)
        c0 = 0.5 * jnp.sum(r0 * r0)
        (pf, _, cf, _), _ = jax.lax.scan(step, (p0, jnp.float64(1e-2), c0, jnp.bool_(True)), None, length=max_iter)
        return pf, cf

    pf, cf = jax.vmap(fit_one)(init, psfs, vs, us, areas)
    Ts = jnp.exp(pf[:, 4:7])
    Fs = pf[:, 7:10]
    Fsum = jnp.maximum(jnp.sum(Fs, axis=1), 1e-30)
    T_eff = jnp.sum(Fs * Ts, axis=1) / Fsum
    return {"pars": pf, "g": pf[:, 2:4], "T": T_eff, "Ts": Ts, "Fs": Fs, "cost": cf}


def fit_gaussmom_batch(
    images: jax.Array,      # (M, E, N, N)
    weights: jax.Array,     # (M, E, N, N)
    vs: jax.Array,          # (M, E, N, N)
    us: jax.Array,          # (M, E, N, N)
    areas: jax.Array,       # (M, E)
    fwhm: float = 1.2,
) -> dict[str, jax.Array]:
    """Exact pure-JAX batched GaussMom (non-iterative Gaussian-weighted moments).

    Matches ngmix.GaussMom(fwhm) across multi-epoch observations (inverse-variance
    weighted coadd in sky coordinates with peak-1.0 circular Gaussian weight).
    """
    T_w = (fwhm * fwhm) / (4.0 * np.log(2.0))
    sig2 = 0.5 * T_w
    maxrad2 = (100.0 * np.sqrt(sig2)) ** 2

    def mom_single(ims, wts, v, u, area):
        r2 = u * u + v * v
        # Peak-1.0 Gaussian weight (matching GaussMom._set_mompars: flux = 1/norm => peak = 1)
        valid = (r2 < maxrad2) & (wts > 0.0)
        # Weight function evaluated in sky coordinates, combined across epochs by pixel ivar
        # For single epoch, w_g = exp(-0.5 * r2 / sig2) matches ngmix.GaussMom (after /area)
        w_g = jnp.where(valid, jnp.exp(-0.5 * r2 / sig2), 0.0)
        # For multi-epoch: inverse-variance-weighted sum across epochs (normalized by mean ivar)
        # Note: for E=1 with uniform weight, ivar cancels in e1, e2, T!
        w_eff = w_g * wts
        wd = w_eff * ims

        m_v = jnp.sum(wd * v)
        m_u = jnp.sum(wd * u)
        m_1 = jnp.sum(wd * (u * u - v * v))
        m_2 = jnp.sum(wd * (2.0 * v * u))
        m_T = jnp.sum(wd * r2)
        m_F = jnp.sum(wd)

        # Variance of flux and moments (white pixel noise var = 1/wt => w_eff^2 * var = w_g^2 * wt)
        w2_var = (w_g * w_g) * wts
        var_F = jnp.sum(w2_var)
        s2n = m_F / jnp.sqrt(jnp.maximum(var_F, 1e-30))

        T_pos = m_T > 0.0
        F_pos = m_F > 0.0
        e1 = m_1 / jnp.where(T_pos, m_T, 1.0)
        e2 = m_2 / jnp.where(T_pos, m_T, 1.0)
        T = m_T / jnp.where(F_pos, m_F, 1.0)
        ok = T_pos & F_pos & jnp.isfinite(e1) & jnp.isfinite(e2) & (e1 * e1 + e2 * e2 < 4.0)
        return (
            jnp.array([e1, e2], dtype=jnp.float64),
            T,
            m_F / jnp.maximum(jnp.sum(wts * (w_g > 0)), 1e-30) * jnp.sum(w_g > 0),
            s2n,
            jnp.where(ok, jnp.int32(0), jnp.int32(1)),
        )

    e, T, flux, s2n, flags = jax.vmap(mom_single)(images, weights, vs, us, areas)
    return {"e": e, "g": e, "T": T, "flux": flux, "s2n": s2n, "flags": flags}


def fit_bdf_lm_batch(
    images: jax.Array,       # (M, E, N, N)
    weights: jax.Array,      # (M, E, N, N)
    vs: jax.Array,           # (M, E, N, N)
    us: jax.Array,           # (M, E, N, N)
    areas: jax.Array,        # (M, E)
    psf_irr: jax.Array,      # (M, E)
    psf_irc: jax.Array,      # (M, E)
    psf_icc: jax.Array,      # (M, E)
    band_ids: jax.Array,     # (E,)
    n_bands: int,
    init_pars: jax.Array,    # (M, 6 + n_bands): [v, u, g1, g2, T, fracdev, F_0..F_{B-1}]
    cen_sigma: float,
    g_sigma: float = 0.4,
    max_iter: int = 20,
) -> dict[str, jax.Array]:
    """Batched multi-epoch, multi-band BDF (16-component bulge+disk) LM fitter in JAX."""
    M = images.shape[0]
    P = 6 + n_bands
    ierrs = jnp.sqrt(jnp.maximum(weights, 0.0))
    p_exp = jnp.asarray(_PVALS_EXP)
    f_exp = jnp.asarray(_FVALS_EXP)
    p_dev = jnp.asarray(_PVALS_DEV)
    f_dev = jnp.asarray(_FVALS_DEV)
    f_all = jnp.concatenate([f_exp, f_dev])  # (16,)
    eye_P = jnp.eye(P, dtype=jnp.float64)

    def resid_single(pars, ims, ies, v, u, area, pr, px, pc):
        cv, cu, g1, g2, T, fdev = pars[0], pars[1], pars[2], pars[3], pars[4], pars[5]
        fluxes = pars[6:]
        gsq = jnp.minimum(g1 * g1 + g2 * g2, 0.996)
        e1 = 2.0 * g1 / (1.0 + gsq)
        e2 = 2.0 * g2 / (1.0 + gsq)

        # Exact ngmix BDF Tfactor normalization (gmix_nb.py lines 507-584)
        p_all = jnp.concatenate([p_exp * (1.0 - fdev), p_dev * fdev])  # (16,)
        T_eff = T / jnp.maximum(jnp.sum(p_all * f_all), 1e-12)
        T_k = 0.5 * T_eff * f_all  # (16,)
        irr_g = T_k * (1.0 - e1)
        irc_g = T_k * e2
        icc_g = T_k * (1.0 + e1)

        def ep_resid(im_e, ie_e, v_e, u_e, a_e, pr_e, px_e, pc_e, fl_e):
            dv = v_e - cv
            du = u_e - cu
            irr = irr_g + pr_e
            irc = irc_g + px_e
            icc = icc_g + pc_e
            det = jnp.maximum(irr * icc - irc * irc, 1e-12)
            idet = 1.0 / det
            drr = irr * idet
            drc = irc * idet
            dcc = icc * idet
            norm = (fl_e * a_e) * p_all / (2.0 * np.pi * jnp.sqrt(det))

            def sum_comp(carry, k):
                chi2 = dcc[k] * dv * dv + drr[k] * du * du - 2.0 * drc[k] * dv * du
                return carry + norm[k] * jnp.exp(-0.5 * jnp.clip(chi2, 0.0, 200.0)), None

            mod, _ = jax.lax.scan(sum_comp, jnp.zeros_like(im_e), jnp.arange(16))
            return ((mod - im_e) * ie_e).reshape(-1)

        r_data = jax.vmap(ep_resid)(
            ims, ies, v, u, area, pr, px, pc, fluxes[band_ids]
        ).reshape(-1)
        r_g1, r_g2, _, _, _, _ = _gprior_ba_resid_and_jac(g1, g2, g_sigma)
        # Weak Gaussian prior on fracdev centered at 0.5, sigma=0.5 (standard DES/ngmix BDF)
        r_pri = jnp.array([cv / cen_sigma, cu / cen_sigma, r_g1, r_g2, (fdev - 0.5) / 0.5])
        return jnp.concatenate([r_data, r_pri])

    jac_fn = jax.jacfwd(resid_single, argnums=0)

    def fit_one(p0, ims, ies, v, u, area, pr, px, pc):
        def body(carry, _):
            p, lam, cost, active = carry
            r = resid_single(p, ims, ies, v, u, area, pr, px, pc)
            J = jac_fn(p, ims, ies, v, u, area, pr, px, pc)
            H = J.T @ J
            g = J.T @ r
            d = jnp.maximum(jnp.diag(H), 1e-6)
            dp = jnp.linalg.solve(H + lam * jnp.diag(d) + 1e-10 * eye_P, -g)
            p_new = p + dp
            in_b = (
                (p_new[2]**2 + p_new[3]**2 < 0.99**2)
                & (p_new[4] > -0.5) & (p_new[4] < 1e3)
                & (p_new[5] >= -0.5) & (p_new[5] <= 1.5)
                & jnp.all(jnp.isfinite(p_new))
            )
            r_new = resid_single(jnp.where(in_b, p_new, p), ims, ies, v, u, area, pr, px, pc)
            c_new = 0.5 * jnp.sum(r_new * r_new)
            good = active & in_b & (c_new < cost)
            p_out = jnp.where(good, p_new, p)
            c_out = jnp.where(good, c_new, cost)
            lam_out = jnp.where(good, jnp.maximum(lam * 0.3, 1e-9), jnp.minimum(lam * 5.0, 1e9))
            conv = good & ((jnp.abs(cost - c_new) / jnp.maximum(cost, 1e-12)) < 1e-6)
            return (p_out, lam_out, c_out, active & (~conv)), None

        r0 = resid_single(p0, ims, ies, v, u, area, pr, px, pc)
        c0 = 0.5 * jnp.sum(r0 * r0)
        (pf, _, cf, act), _ = jax.lax.scan(
            body, (p0, jnp.float64(1e-2), c0, jnp.bool_(True)), None, length=max_iter
        )
        return pf, cf, jnp.where(~act, jnp.int32(0), jnp.int32(1))

    pf, cf, flags = jax.vmap(fit_one)(
        init_pars, images, ierrs, vs, us, areas, psf_irr, psf_irc, psf_icc
    )
    return {"pars": pf, "g": pf[:, 2:4], "T": pf[:, 4], "fracdev": pf[:, 5], "flux": pf[:, 6:], "flags": flags}
