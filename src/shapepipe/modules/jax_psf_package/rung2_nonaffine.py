"""STANDALONE ZERO-PSFEX NON-AFFINE 40-CCD PIXEL PSF MODEL IN JAX.

Eliminates PSFEx and GalSim HSM completely from PSF estimation while capturing
arbitrary non-affine optical aberrations across all 40 MegaCam CCDs (critical
below 0.60 arcsec seeing where 23-32% of focal-plane pixel PSF variance is
strictly non-affine):

Each star's leftover sky, measured on its own outskirts, is taken off first
(``without_leftover_sky``).

Stage 1 (Exact Joint 40-CCD Bayesian Non-Affine Pixel Field):
  - Solves exposure-mean PSF P_0 on an oversampled (0.7-px or 0.5-px) grid via
    matrix-free Conjugate Gradient using DATASEC-masked vignets, fixed
    SExtractor XWIN_IMAGE offsets, exact header-gain smooth-Poisson variance,
    and boundary-safe separable Lanczos-a resampling.
  - Solves the joint 40-CCD non-affine Legendre pixel field Delta L_{c,m}(x, y)
    = W_env(r) * u_{c,m}(x, y) (40 CCDs x 6 orthonormal Legendre modes) in two
    Huber-reweighted Kronecker-Fourier preconditioned CG passes with:
      * Exact 40-CCD spatial prior (degree-8 focal-plane polynomial + per-CCD
        const/lin/quad jumps), split orthogonally into spin-2 and non-spin-2,
      * Smooth bell-shaped radial envelope W_env(r) tapering cleanly to zero in
        outer sky-dominated wings and seeing-adaptive Fourier OTF bandlimit,
      * Scalar per-star spatial scatter cap preserving exact core-to-wing
        smooth-Poisson weighting inside every star.

Stage 2 (Unified Fisher-Optimal Cross-CCD GP + Brighter-Fatter + Chromatic):
  - Delegates to the shared ``gp_kernel.solve_stage2_fisher_gp`` engine (pure-JAX
    adaptive moments, Schur-complement 3x3 pixel Fisher, zero-recompilation
    Empirical Bayes, fast 3x(N x N) Block-Jacobi PCG coupled Fisher GP,
    flux-linear brighter-fatter with exact F -> 0 asymptote, optional 12-param
    MegaCam WFC chromatic + Maunakea DCR layer, exact LOO, and Sigma_PSF(x)).
"""

from dataclasses import dataclass, field, replace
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
    safe_batch_inv,
    schur_fisher_core3_padded,
    solve_stage2_fisher_gp,
)
from shapepipe.modules.jax_psf_package.optics_prior import (
    fp_poly_design,
    load_optics_prior,
    prepare_stage2_optics_context,
)
from shapepipe.modules.jax_psf_package.render import (
    CCD_STAR_BUCKETS,
    N_CCDS_FULL,
    STAR_BUCKETS,
    _resample_matrix_1d,
    fourier_shift_2d,
    jax_adaptive_moments,
    model_basis_derivatives,
    next_bucket,
    orthogonalize_against_base6,
    precompute_lanczos_1d,
    render_ccd_basis_with_mats,
    render_lanczos_batch,
    render_single_stamp_with_mats,
    render_stage2_with_mats,
    solve_weighted_pixel_image_cg_with_mats,
    stamp_lie_derivatives,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R
from shapepipe.modules.psfex_reg_package import star_fit

jax.config.update("jax_enable_x64", True)


@dataclass
class Rung2NonAffineConfig:
    """Configuration for standalone zero-PSFEx non-affine 40-CCD JAX pixel PSF."""

    # Oversampled pixel grid & rendering
    sampling: float = 0.7           # 0.7 px (73x73) or 0.5 px (101x101)
    lanczos_a: int = 7              # separable 1D Lanczos-a resampling
    n_nat_var: int = 35             # native crop size for Stage-1 spatial variation (<= 51)
    lap_reg_p0: float = 1e-5        # minimal smoothness on high-SNR exposure-mean P_0
    outer_reg_p0: float = 5e-2      # gentle damping at r > 18 px on P_0
    n_cg_p0: int = 30               # CG iterations for exposure-mean P_0

    # Stage 1: Joint 40-CCD non-affine pixel field
    prior_scale_shape: float = 1.0  # multiplier on analytical spin-2 pixel prior variance
    prior_scale_size: float = 1.0   # multiplier on analytical non-spin-2 pixel prior variance
    kappa_fft: float = 0.3          # seeing-adaptive Fourier OTF bandlimit weight (0 disables)
    fft_eta: float = 0.75           # dimensionless OTF bandwidth scale (eta * sigma_psf)
    fft_wmax: float = 1e4           # cap on Fourier penalty for crisp PCG conditioning
    r_env_taper: float = 8.0        # native px radius where outer variation envelope tapers
    r_env_sigma_mult: float = 4.0   # if >0, adaptive r_env_taper = clip(mult * sigma_psf, 5.5, 11.0)
    star_floor_s1: float = 0.0030   # per-star scatter cap in Stage 1 (preserves radial ratio)
    n_pcg_pass1: int = 35           # Pass-1 PCG iterations (all training stars)
    n_pcg_pass2: int = 25           # Pass-2 warm-started PCG iterations (Huber-weighted)
    refine_p0_pass2: bool = True    # refine full-stamp exposure-mean P_0 after Pass 1
    ccd_rms_shape: tuple = (0.0027, 0.0015, 0.00088)
    ccd_rms_size: tuple = (0.023, 0.0080, 0.0047)
    fp_poly_rms: float = 0.10       # focal-plane polynomial prior rms
    fp_poly_deg_s1: int = 8         # Stage-1 focal-plane polynomial degree (8 default; 4 reduced-DOF)

    # Stage 2: Unified Fisher-optimal cross-CCD GP + brighter-fatter + chromatic
    use_stage2_gp: bool = True      # False evaluates pure Stage-1 non-affine base
    kernel: str = "aniso_exp"       # "exp" | "aniso_exp" | "vonkarman" | "aniso_vonkarman" | "matern32" | "aniso_matern32"
    use_shared_optics: bool = False # True replaces per-exposure poly8+CCD jumps with shared 40-CCD optics prior
    optics_prior_path: Optional[str] = None
    optics_k_dyn: int = 16
    optics_poly_deg: int = 4
    optics_ccd_res_scale: float = 0.4
    fit_gp_hyper: bool = True       # Empirical-Bayes GP + (c_noise, floor)
    fit_ccd_jumps: bool = False     # False anchors per-CCD residual jumps to the starting values
    eb_max_stars: int = 1024        # CCD-stratified EB subsample size (0 uses all training stars)
    aperture_radius: float = 10.0
    aperture_sigma_mult: float = 4.5
    n_irls: int = 2
    huber_z: float = 3.5
    shape_floor: float = 0.0022
    size_floor: float = 0.0115
    use_brighter_fatter: bool = True
    eval_bf_at_star_flux: bool = True
    bf_2d_stage1: bool = True       # orthogonalized 2D pixel BF residual stamp on top of Stage 2
    chromatic: ChromaticConfig = field(default_factory=ChromaticConfig)


def _ellipticity_part_jax(x: jnp.ndarray) -> jnp.ndarray:
    """Exact orthogonal projection onto the 90-degree antisymmetric (spin-2) subspace."""
    r1 = jnp.rot90(x, 1, axes=(-2, -1))
    r2 = jnp.rot90(x, 2, axes=(-2, -1))
    r3 = jnp.rot90(x, 3, axes=(-2, -1))
    return 0.25 * (x - r1 + r2 - r3)


@partial(jax.jit, static_argnums=(16, 17, 18, 19))
def _solve_joint_40ccd_pcg(
    res_c: jnp.ndarray,
    w_eff_c: jnp.ndarray,
    f_c: jnp.ndarray,
    psi_c: jnp.ndarray,
    offsets_c: jnp.ndarray,
    V_sh: jnp.ndarray,
    lam_sh_sp: jnp.ndarray,
    V_sz: jnp.ndarray,
    lam_sz_sp: jnp.ndarray,
    W_env: jnp.ndarray,
    s_shape: float,
    W_fft_shape: jnp.ndarray,
    s_size: float,
    W_fft_size: jnp.ndarray,
    u_init: jnp.ndarray,
    valid_c: jnp.ndarray,
    n_v: int,
    sampling: float,
    a: int,
    maxiter: int,
):
    """Exact Kronecker-Fourier preconditioned CG for the joint 40-CCD non-affine pixel field."""
    n_c = res_c.shape[-1]

    def _ccd_mats(off_k):
        kx = jax.vmap(lambda dx: _resample_matrix_1d(n_v, n_c, sampling, dx, a=a))(off_k[:, 0])
        ky = jax.vmap(lambda dy: _resample_matrix_1d(n_v, n_c, sampling, dy, a=a))(off_k[:, 1])
        return kx, ky

    kx_c, ky_c = jax.vmap(_ccd_mats)(offsets_c)

    inv_f = jnp.where(f_c > 1.0, 1.0 / jnp.maximum(f_c, 1.0), 0.0)
    w_res_c = w_eff_c * (inv_f[:, :, None, None] * res_c)
    W_env2 = W_env * W_env

    def _ccd_rhs_and_diag(psi_k, kx_k, ky_k, w_res_k, w_eff_k):
        tmp = jnp.einsum("kpi,kpq->kiq", ky_k, w_res_k)
        adj = jnp.einsum("kiq,kqj->kij", tmp, kx_k)
        rhs = jnp.einsum("km,kij->mij", psi_k, adj) * W_env[None, :, :]
        tmp_d = jnp.einsum("kpi,kpq->kiq", ky_k * ky_k, w_eff_k)
        diag_k = jnp.einsum("kiq,kqj->kij", tmp_d, kx_k * kx_k)
        diag = jnp.einsum("km,kij->mij", psi_k * psi_k, diag_k) * W_env2[None, :, :]
        return rhs, diag

    b, diag_data = jax.vmap(_ccd_rhs_and_diag)(psi_c, kx_c, ky_c, w_res_c, w_eff_c)

    d_bar = jnp.maximum(0.25 * jnp.mean(jnp.max(diag_data, axis=(-2, -1))), 1e-6)
    eig_sh = lam_sh_sp[:, None, None] * (s_shape + W_fft_shape)[None, :, :]
    eig_sz = lam_sz_sp[:, None, None] * (s_size + W_fft_size)[None, :, :]
    inv_prec_sh = 1.0 / (d_bar + eig_sh)
    inv_prec_sz = 1.0 / (d_bar + eig_sz)

    def _apply_kron_fourier(x_40, V, mult_k):
        x_eig = jnp.einsum("ba,bij->aij", V, x_40.reshape(N_CCDS_FULL * 6, n_v, n_v))
        F_eig = jnp.fft.rfft2(x_eig, axes=(-2, -1))
        y_eig = jnp.fft.irfft2(F_eig * mult_k, s=(n_v, n_v), axes=(-2, -1))
        return jnp.einsum("ab,bij->aij", V, y_eig).reshape(N_CCDS_FULL, 6, n_v, n_v)

    def _precond(r):
        r_sh = _ellipticity_part_jax(r)
        r_sz = r - r_sh
        z_sh = _ellipticity_part_jax(_apply_kron_fourier(r_sh, V_sh, inv_prec_sh))
        z_sz = _apply_kron_fourier(r_sz, V_sz, inv_prec_sz)
        return z_sh + (z_sz - _ellipticity_part_jax(z_sz))

    def _ccd_data_hv(u_ccd, psi_k, kx_k, ky_k, w_eff_k):
        dL_ccd = u_ccd * W_env[None, :, :]
        M = jnp.einsum("km,mij->kij", psi_k, dL_ccd)
        fwd = jnp.einsum("kpi,kiq->kpq", ky_k, jnp.einsum("kij,kqj->kiq", M, kx_k))
        wf = w_eff_k * fwd
        adj = jnp.einsum("kiq,kqj->kij", jnp.einsum("kpi,kpq->kiq", ky_k, wf), kx_k)
        return jnp.einsum("km,kij->mij", psi_k, adj) * W_env[None, :, :]

    def _matvec(u):
        hv_data = jax.vmap(_ccd_data_hv)(u, psi_c, kx_c, ky_c, w_eff_c)
        u_sh = _ellipticity_part_jax(u)
        u_sz = u - u_sh
        p_sh = _ellipticity_part_jax(_apply_kron_fourier(u_sh, V_sh, eig_sh))
        p_sz = _apply_kron_fourier(u_sz, V_sz, eig_sz)
        return hv_data + p_sh + (p_sz - _ellipticity_part_jax(p_sz))

    r0 = b - _matvec(u_init)
    z0 = _precond(r0)
    rz0 = jnp.sum(r0 * z0)
    b_norm = jnp.sqrt(jnp.maximum(jnp.sum(b * b), 1e-30))

    def _cg_step(carry, _):
        x, r, z, p, rz = carry
        Ap = _matvec(p)
        pAp = jnp.sum(p * Ap)
        alpha = jnp.where(pAp > 1e-30, rz / jnp.maximum(pAp, 1e-30), 0.0)
        x_new = x + alpha * p
        r_new = r - alpha * Ap
        z_new = _precond(r_new)
        rz_new = jnp.sum(r_new * z_new)
        beta = jnp.where(rz > 1e-30, rz_new / jnp.maximum(rz, 1e-30), 0.0)
        return (x_new, r_new, z_new, z_new + beta * p, rz_new), None

    (u_sol, r_fin, _, _, _), _ = jax.lax.scan(
        _cg_step, (u_init, r0, z0, z0, rz0), None, length=maxiter
    )
    rel_res = jnp.sqrt(jnp.sum(r_fin * r_fin)) / b_norm
    return u_sol * W_env[None, None, :, :], u_sol, rel_res


_SPATIAL_PRIOR_CACHE = {}


def _get_spatial_prior_eig(
    ccd_rms_shape: tuple,
    ccd_rms_size: tuple,
    fp_poly_rms: float,
    fp_poly_deg: int = 8,
):
    """Precompute and cache exact eigendecompositions ``(V, 1/w)`` of 240x240 spatial priors."""
    key = (tuple(ccd_rms_shape), tuple(ccd_rms_size), float(fp_poly_rms), int(fp_poly_deg))
    if key in _SPATIAL_PRIOR_CACHE:
        return _SPATIAL_PRIOR_CACHE[key]

    nodes, weights = np.polynomial.legendre.leggauss(4)
    u, v = (a.ravel() for a in np.meshgrid(nodes, nodes))
    project = R.ortho_design(u, v) * (np.outer(weights, weights).ravel() / 4.0)[:, None]
    modes = []
    for c in range(N_CCDS_FULL):
        cx, cy = R.ccd_center_fp(c)
        fx_c, fy_c = cx + R.LX * u, cy + R.LY * v
        poly_c = R.focal_plane_poly(fx_c, fy_c) if fp_poly_deg == 8 else fp_poly_design(fx_c, fy_c, fp_poly_deg)
        modes.append(project.T @ poly_c)
    Phi = np.concatenate(modes, axis=0) * float(fp_poly_rms)
    K_fp = Phi @ Phi.T

    def _eig_inv(ccd_rms):
        c0, l0, q0 = ccd_rms
        rms = np.tile([c0, l0, l0, q0, q0, q0], N_CCDS_FULL)
        P = K_fp + np.diag(rms**2) + 1e-10 * np.eye(N_CCDS_FULL * 6)
        w, V = np.linalg.eigh(0.5 * (P + P.T))
        return jnp.asarray(V, dtype=jnp.float64), jnp.asarray(1.0 / np.maximum(w, 1e-12), dtype=jnp.float64)

    out = (*_eig_inv(ccd_rms_shape), *_eig_inv(ccd_rms_size))
    _SPATIAL_PRIOR_CACHE[key] = out
    return out


def _radial_smooth_envelope(img2d: np.ndarray, sampling: float, r_taper: float, floor_rel: float) -> np.ndarray:
    """90-degree invariant smooth radial envelope of a nonnegative 2D power map."""
    n = img2d.shape[-1]
    yy, xx = np.mgrid[:n, :n]
    rr = np.hypot(xx - n // 2, yy - n // 2) * sampling
    n_bins = int(np.ceil(float(rr.max()) / 0.5)) + 2
    edges = np.linspace(0.0, n_bins * 0.5, n_bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    prof = np.zeros(n_bins, dtype=np.float64)
    for b in range(n_bins):
        m = (rr >= edges[b]) & (rr < edges[b + 1])
        if np.any(m):
            prof[b] = float(np.mean(img2d[m]))
    for _ in range(2):
        p_pad = np.pad(prof, 1, mode="edge")
        prof = 0.25 * p_pad[:-2] + 0.5 * p_pad[1:-1] + 0.25 * p_pad[2:]
    env = np.interp(rr, centers, prof)
    p_max = max(float(np.max(env)), 1e-20)
    taper = np.where(rr > r_taper, np.exp(-0.5 * ((rr - r_taper) / 2.5) ** 2), 1.0)
    return np.maximum(env * taper, floor_rel * p_max)


def _calibrate_pixel_priors(P0_var: np.ndarray, sigma_psf_nat: float, cfg: Rung2NonAffineConfig):
    """Build smooth radial envelope ``W_env`` and calibrated whitened prior scalars + Fourier OTF."""
    n_v = P0_var.shape[-1]
    _, _, dg1, dg2, dlnT = stamp_lie_derivatives(
        jnp.asarray(P0_var, dtype=jnp.float64), jnp.zeros((2,), dtype=jnp.float64)
    )
    dg1_np, dg2_np, dlnT_np = np.asarray(dg1), np.asarray(dg2), np.asarray(dlnT)

    r_taper = (
        float(np.clip(cfg.r_env_sigma_mult * sigma_psf_nat, 5.5, 11.0))
        if cfg.r_env_sigma_mult > 0.0
        else float(cfg.r_env_taper)
    )
    pow_tot = dlnT_np**2 + 0.5 * (dg1_np**2 + dg2_np**2)
    E_raw = _radial_smooth_envelope(pow_tot, cfg.sampling, 1e6, 1e-4)

    yy, xx = np.mgrid[:n_v, :n_v]
    rr_nat = np.hypot(xx - n_v // 2, yy - n_v // 2) * cfg.sampling
    taper = np.where(rr_nat > r_taper, np.exp(-0.5 * ((rr_nat - r_taper) / 2.2) ** 2), 1.0)
    W_env = np.sqrt(np.maximum(E_raw * taper, 0.0))

    core_cal = rr_nat <= r_taper
    Z_sh = 0.5 * (
        float(np.sum((dg1_np[core_cal] ** 2) / E_raw[core_cal]))
        + float(np.sum((dg2_np[core_cal] ** 2) / E_raw[core_cal]))
    )
    Z_sz = float(np.sum((dlnT_np[core_cal] ** 2) / E_raw[core_cal]))

    ky = np.fft.fftfreq(n_v, d=cfg.sampling)[:, None]
    kx = np.fft.rfftfreq(n_v, d=cfg.sampling)[None, :]
    bw = cfg.fft_eta * max(float(sigma_psf_nat), 0.8)
    otf_pen = np.expm1(np.minimum(2.0 * (np.pi * bw) ** 2 * (kx * kx + ky * ky), 20.0))
    W_base = np.minimum(cfg.kappa_fft * otf_pen, float(cfg.fft_wmax))

    s_sh = float(1.0 / (cfg.prior_scale_shape * max(Z_sh, 1e-20)))
    s_sz = float(1.0 / (cfg.prior_scale_size * max(Z_sz, 1e-20)))
    return (
        jnp.asarray(W_env, dtype=jnp.float64),
        s_sh,
        jnp.asarray(s_sh * W_base, dtype=jnp.float64),
        s_sz,
        jnp.asarray(s_sz * W_base, dtype=jnp.float64),
    )


def _initial_mean_psf_fast(exp: ExposureData, tr_sel: np.ndarray, sampling: float, n_mod: int, a: int) -> np.ndarray:
    """Robust median-stacked initial exposure-mean PSF on the oversampled grid (zero PSFEx)."""
    n_nat = exp.stamp_size
    yy, xx = np.mgrid[:n_nat, :n_nat]
    core = np.hypot(xx - n_nat // 2, yy - n_nat // 2) < 10.0
    v_tr, m_tr = exp.vignets[tr_sel], exp.masks[tr_sel]
    f0 = np.sum(v_tr * m_tr * core[None], axis=(1, 2))
    good = (f0 > 500.0) & (exp.snr[tr_sel] > 30.0)
    if good.sum() < 20:
        good = f0 > 100.0
    normed = (v_tr[good] * m_tr[good]) / f0[good, None, None]
    n_g = len(normed)
    n_b = next_bucket(n_g, STAR_BUCKETS)
    norm_pad = np.zeros((n_b, n_nat, n_nat), dtype=np.float64)
    off_pad = np.zeros((n_b, 2), dtype=np.float64)
    norm_pad[:n_g] = normed
    off_pad[:n_g] = -exp.offsets_fp[tr_sel][good]
    shifted = np.asarray(fourier_shift_2d(jnp.asarray(norm_pad), 12, jnp.asarray(off_pad)))[:n_g]
    med_nat = np.maximum(np.median(shifted, axis=0), 0.0)
    med_nat /= max(float(med_nat.sum()), 1e-12)
    if sampling == 1.0 and n_mod == n_nat:
        return med_nat
    up = np.maximum(
        np.asarray(render_lanczos_batch(jnp.asarray(med_nat)[None], jnp.zeros((1, 2)), 1.0 / sampling, n_mod, a)[0]),
        0.0,
    )
    ren_nat = np.asarray(render_lanczos_batch(jnp.asarray(up)[None], jnp.zeros((1, 2)), sampling, n_nat, a)[0])
    return up / max(float(ren_nat.sum()), 1e-12)


def _pack_ccd_tensors(
    exp: ExposureData,
    tr_idx: np.ndarray,
    f_hat_np: np.ndarray,
    var_np: np.ndarray,
    rob_w_np: np.ndarray,
    s0_p0_np: np.ndarray,
    n_c: int,
    star_floor_s1: float,
):
    """Pack training stars into fixed-bucket ``(40, K_max, ...)`` tensors for CCD-parallel PCG."""
    n_nat = exp.stamp_size
    c0 = (n_nat - n_c) // 2
    sl = slice(c0, c0 + n_c)

    ccd_tr = exp.ccd[tr_idx]
    k_max = next_bucket(int(np.max(np.bincount(ccd_tr, minlength=N_CCDS_FULL))), CCD_STAR_BUCKETS)

    res_c = np.zeros((N_CCDS_FULL, k_max, n_c, n_c), dtype=np.float64)
    w_eff_c = np.zeros((N_CCDS_FULL, k_max, n_c, n_c), dtype=np.float64)
    f_c = np.ones((N_CCDS_FULL, k_max), dtype=np.float64)
    psi_c = np.zeros((N_CCDS_FULL, k_max, 6), dtype=np.float64)
    off_c = np.zeros((N_CCDS_FULL, k_max, 2), dtype=np.float64)
    valid_c = np.zeros((N_CCDS_FULL, k_max), dtype=np.float64)

    psi_all = R.ortho_design(exp.u_fp[tr_idx], exp.v_fp[tr_idx])
    alpha_tr = 1.0 / (1.0 + (np.clip(exp.snr[tr_idx], 1.0, 2000.0) * star_floor_s1) ** 2)

    vig_crop = exp.vignets[tr_idx][:, sl, sl].astype(np.float64)
    msk_crop = exp.masks[tr_idx][:, sl, sl].astype(np.float64)
    s0_crop = s0_p0_np[tr_idx][:, sl, sl]
    var_crop = var_np[tr_idx][:, sl, sl]

    for c in range(N_CCDS_FULL):
        loc = np.flatnonzero(ccd_tr == c)
        k = len(loc)
        if k == 0:
            continue
        f_k = f_hat_np[tr_idx[loc]]
        res_c[c, :k] = vig_crop[loc] - f_k[:, None, None] * s0_crop[loc]
        wt_scale = rob_w_np[loc] * alpha_tr[loc] * (f_k**2)
        w_eff_c[c, :k] = msk_crop[loc] * (wt_scale[:, None, None] / np.maximum(var_crop[loc], 1e-12))
        f_c[c, :k] = f_k
        psi_c[c, :k] = psi_all[loc]
        off_c[c, :k] = exp.offsets_fp[tr_idx[loc]]
        valid_c[c, :k] = 1.0

    return (
        jnp.asarray(res_c),
        jnp.asarray(w_eff_c),
        jnp.asarray(f_c),
        jnp.asarray(psi_c),
        jnp.asarray(off_c),
        jnp.asarray(valid_c),
    )


def _fit_mean_psf(exp: ExposureData, cfg: Rung2NonAffineConfig, tr_base: np.ndarray) -> dict:
    """Exposure-mean PSF ``P0`` on the oversampled grid, with the padded arrays it is fitted from."""
    n_nat = exp.stamp_size
    sampling = float(cfg.sampling)
    a = int(cfg.lanczos_a)
    n_mod = int(round((n_nat - 1) / sampling)) + 1
    if n_mod % 2 == 0:
        n_mod += 1

    N = exp.n_stars
    N_pad = next_bucket(N, STAR_BUCKETS)

    vig_pad = np.zeros((N_pad, n_nat, n_nat), dtype=np.float64)
    msk_pad = np.zeros((N_pad, n_nat, n_nat), dtype=bool)
    sky_var_pad = np.ones(N_pad, dtype=np.float64)
    inv_gain_pad = np.full(N_pad, 1.0 / float(np.median(exp.gain)), dtype=np.float64)
    off_pad = np.zeros((N_pad, 2), dtype=np.float64)
    ccd_pad = np.zeros(N_pad, dtype=np.int32)
    psi_pad = np.zeros((N_pad, 6), dtype=np.float64)

    vig_pad[:N] = exp.vignets.astype(np.float64)
    msk_pad[:N] = exp.masks
    sky_var_pad[:N] = exp.sky_std**2
    inv_gain_pad[:N] = 1.0 / exp.gain
    off_pad[:N] = exp.offsets_fp
    ccd_pad[:N] = exp.ccd
    psi_pad[:N] = R.ortho_design(exp.u_fp, exp.v_fp)

    vig_j = jnp.asarray(vig_pad)
    msk_j = jnp.asarray(msk_pad)
    sky_var_j = jnp.asarray(sky_var_pad)
    inv_gain_j = jnp.asarray(inv_gain_pad)
    off_j = jnp.asarray(off_pad)
    ccd_j = jnp.asarray(ccd_pad)
    psi_j = jnp.asarray(psi_pad)

    # Precompute 1D separable Lanczos matrices ONCE for all N_pad stars (reused 5x!)
    kx_all, ky_all = precompute_lanczos_1d(off_j, n_mod, n_nat, sampling, a)
    kx_zero, ky_zero = precompute_lanczos_1d(jnp.zeros((1, 2), dtype=jnp.float64), n_mod, n_nat, sampling, a)

    # Stage 1a: Exposure-mean oversampled PSF P_0 (zero PSFEx)
    P0_init = jnp.asarray(_initial_mean_psf_fast(exp, tr_base, sampling, n_mod, a), dtype=jnp.float64)
    s0_init = render_single_stamp_with_mats(P0_init, kx_all, ky_all)
    f_hat, var, chi2_init = flux_and_smooth_var_jax(vig_j, msk_j, s0_init, sky_var_j, inv_gain_j)

    f_np = np.asarray(f_hat)[:N]
    chi2_init_np = np.asarray(chi2_init)[:N]
    tr_p0_ok = tr_base & (f_np > 100.0) & np.isfinite(chi2_init_np)
    r2_cut = np.percentile(chi2_init_np[tr_p0_ok], 92) if np.any(tr_p0_ok) else 1e6
    alpha_all = 1.0 / (1.0 + (np.clip(exp.snr, 1.0, 2000.0) * cfg.star_floor_s1) ** 2)
    val_p0 = np.zeros(N_pad, dtype=np.float64)
    val_p0[:N] = (tr_p0_ok & (chi2_init_np <= r2_cut)).astype(np.float64) * alpha_all

    yy, xx = np.mgrid[:n_nat, :n_nat]
    ap20 = jnp.asarray((np.hypot(xx - n_nat // 2, yy - n_nat // 2) <= 20.0).astype(np.float64))
    w_p0 = (msk_j.astype(jnp.float64) * ap20[None]) / var

    P0 = solve_weighted_pixel_image_cg_with_mats(
        vig_j, w_p0, f_hat, kx_all, ky_all, jnp.asarray(val_p0),
        cfg.lap_reg_p0, cfg.outer_reg_p0, sampling, cfg.n_cg_p0,
    )
    p0_nat0 = render_single_stamp_with_mats(P0, kx_zero, ky_zero)
    p0_sum = float(jnp.sum(p0_nat0))
    P0 = P0 / max(p0_sum, 1e-12)

    return dict(
        P0=P0, p0_nat=p0_nat0 / max(p0_sum, 1e-12), sampling=sampling, lanczos_a=a, n_nat=n_nat, n_mod=n_mod,
        N_pad=N_pad, vig_j=vig_j, msk_j=msk_j, sky_var_j=sky_var_j, inv_gain_j=inv_gain_j, off_j=off_j,
        ccd_j=ccd_j, psi_j=psi_j, kx_all=kx_all, ky_all=ky_all, kx_zero=kx_zero, ky_zero=ky_zero,
        alpha_all=alpha_all, ap20=ap20,
    )


# @sc [decision:star_selection_psf.psf_star_background]
SKY_MIN_RADIUS = 18.0  # native px: where a star's leftover sky is measured


def without_leftover_sky(exp: ExposureData, cfg: Rung2NonAffineConfig, tr_base: np.ndarray) -> ExposureData:
    """The exposure with each star's leftover sky taken off its stamp.

    The sky is the star's own: the 3-sigma clipped mean, beyond
    ``SKY_MIN_RADIUS``, of the stamp minus the exposure's mean PSF at the star's
    flux. It does not depend on how the image's background was made.
    """
    m = _fit_mean_psf(exp, cfg, tr_base)
    N = exp.n_stars
    model = render_single_stamp_with_mats(m["P0"], m["kx_all"], m["ky_all"])
    flux, _, _ = flux_and_smooth_var_jax(m["vig_j"], m["msk_j"], model, m["sky_var_j"], m["inv_gain_j"])
    rest = exp.vignets - np.asarray(flux[:, None, None] * model)[:N]
    x = np.arange(exp.stamp_size) - exp.stamp_size // 2
    outskirts = exp.masks & (np.hypot(x[None, :], x[:, None]) > SKY_MIN_RADIUS)
    sky = np.zeros((N, 1, 1))
    for _ in range(6):
        k = outskirts & (np.abs(rest - sky) < 3.0 * exp.sky_std[:, None, None])
        sky = np.sum(rest * k, axis=(1, 2), keepdims=True) / np.maximum(np.sum(k, axis=(1, 2), keepdims=True), 1)
    return replace(exp, vignets=np.where(exp.masks, exp.vignets - sky, 0.0).astype(np.float32))


def fit_rung2_stage1(exp: ExposureData, cfg: Rung2NonAffineConfig, tr_base: np.ndarray) -> dict:
    """Run Stage 1 of standalone zero-PSFEx non-affine 40-CCD pixel PSF (``P_0`` + ``L_glob_40``).

    Returns padded exposure arrays, precomputed Lanczos ``(kx, ky)``, ``L_glob_40``,
    ``P0``, Stage-1 native predictions ``s0_s1``, ``f_hat``, ``var``, ``chi2_s1``,
    ``base_theta_np``, and Stage-1 diagnostics.
    """
    t0 = time.time()
    m = _fit_mean_psf(exp, cfg, tr_base)
    P0, sampling, a, n_nat, n_mod, N_pad = (m[k] for k in ("P0", "sampling", "lanczos_a", "n_nat", "n_mod", "N_pad"))
    vig_j, msk_j, sky_var_j, inv_gain_j = (m[k] for k in ("vig_j", "msk_j", "sky_var_j", "inv_gain_j"))
    off_j, ccd_j, psi_j, ap20 = (m[k] for k in ("off_j", "ccd_j", "psi_j", "ap20"))
    kx_all, ky_all, kx_zero, ky_zero = (m[k] for k in ("kx_all", "ky_all", "kx_zero", "ky_zero"))
    alpha_all = m["alpha_all"]
    N = exp.n_stars
    n_c = min(int(cfg.n_nat_var), n_nat)
    if n_c % 2 == 0:
        n_c += 1
    n_v = min(n_mod, int(np.ceil((n_c - 1 + 2 * a) / sampling)) + 1)
    if n_v % 2 == 0:
        n_v = min(n_mod, n_v + 1)
    if n_v % 2 == 0:
        n_v -= 1
    v_start = (n_mod - n_v) // 2
    v_end = v_start + n_v

    _, _, T_p0_init = jax_adaptive_moments(m["p0_nat"])
    sigma_psf_nat = float(np.sqrt(max(float(T_p0_init[0]) / 2.0, 0.7)))

    s0_p0 = render_single_stamp_with_mats(P0, kx_all, ky_all)
    f_hat, var, _ = flux_and_smooth_var_jax(vig_j, msk_j, s0_p0, sky_var_j, inv_gain_j)
    t_p0 = time.time() - t0

    # Stage 1b: Joint 40-CCD Bayesian non-affine pixel field Delta L_{c,m}
    P0_np = np.asarray(P0)
    W_env, s_sh, W_fft_sh, s_sz, W_fft_sz = _calibrate_pixel_priors(
        P0_np[v_start:v_end, v_start:v_end], sigma_psf_nat, cfg
    )
    V_sh, lam_sh_sp, V_sz, lam_sz_sp = _get_spatial_prior_eig(
        cfg.ccd_rms_shape, cfg.ccd_rms_size, cfg.fp_poly_rms, cfg.fp_poly_deg_s1
    )

    f_np = np.asarray(f_hat)[:N]
    var_np = np.asarray(var)[:N]
    s0_p0_np = np.asarray(s0_p0)[:N]
    tr_s1_idx = np.flatnonzero(tr_base & (f_np > 100.0) & np.all(np.isfinite(var_np), axis=(1, 2)))

    rob_w_s1 = np.ones(len(tr_s1_idx), dtype=np.float64)
    res_c, w_eff_c, f_c, psi_c, off_c, valid_c = _pack_ccd_tensors(
        exp, tr_s1_idx, f_np, var_np, rob_w_s1, s0_p0_np, n_c, cfg.star_floor_s1
    )
    u_zero = jnp.zeros((N_CCDS_FULL, 6, n_v, n_v), dtype=jnp.float64)
    dL_1, u_1, rel_res_1 = _solve_joint_40ccd_pcg(
        res_c, w_eff_c, f_c, psi_c, off_c,
        V_sh, lam_sh_sp, V_sz, lam_sz_sp, W_env, s_sh, W_fft_sh, s_sz, W_fft_sz,
        u_zero, valid_c, n_v, sampling, a, cfg.n_pcg_pass1,
    )

    L_p0 = jnp.zeros((N_CCDS_FULL, 6, n_mod, n_mod), dtype=jnp.float64).at[:, 0].set(P0[None])
    L_glob_1 = L_p0.at[:, :, v_start:v_end, v_start:v_end].add(dL_1)
    piston_nat_1 = render_lanczos_batch(L_glob_1[:, 0], jnp.zeros((N_CCDS_FULL, 2)), sampling, n_nat, a)
    L_glob_1 = L_glob_1 / jnp.maximum(jnp.sum(piston_nat_1, axis=(1, 2)), 0.5)[:, None, None, None]

    s0_1 = render_ccd_basis_with_mats(L_glob_1, ccd_j, psi_j, kx_all, ky_all)
    f_hat, var, chi2_1 = flux_and_smooth_var_jax(vig_j, msk_j, s0_1, sky_var_j, inv_gain_j)

    chi2_1_np = np.asarray(chi2_1)[:N]
    f_np = np.asarray(f_hat)[:N]
    var_np = np.asarray(var)[:N]
    rob_w_s1 = np.minimum(1.0, 3.0 / np.maximum(chi2_1_np[tr_s1_idx], 1.0)) * (
        (chi2_1_np[tr_s1_idx] < 25.0) & np.isfinite(chi2_1_np[tr_s1_idx])
    )

    if cfg.refine_p0_pass2:
        val_p0_2 = np.zeros(N_pad, dtype=np.float64)
        val_p0_2[tr_s1_idx] = rob_w_s1 * alpha_all[tr_s1_idx]
        dP0 = solve_weighted_pixel_image_cg_with_mats(
            vig_j - f_hat[:, None, None] * s0_1,
            (msk_j.astype(jnp.float64) * ap20[None]) / var,
            f_hat, kx_all, ky_all, jnp.asarray(val_p0_2),
            cfg.lap_reg_p0 * 2.0, cfg.outer_reg_p0, sampling, 20,
        )
        u1_mean0 = jnp.mean(u_1[:, 0], axis=0)
        P0 = (P0 + dP0).at[v_start:v_end, v_start:v_end].add(u1_mean0 * W_env)
        p0_sum = float(jnp.sum(render_single_stamp_with_mats(P0, kx_zero, ky_zero)))
        P0 = P0 / max(p0_sum, 1e-12)
        u_1_warm = u_1.at[:, 0].add(-u1_mean0[None])
        L_p0 = jnp.zeros((N_CCDS_FULL, 6, n_mod, n_mod), dtype=jnp.float64).at[:, 0].set(P0[None])
        s0_p0_np = np.asarray(render_single_stamp_with_mats(P0, kx_all, ky_all))[:N]
    else:
        u_1_warm = u_1

    if cfg.n_pcg_pass2 > 0:
        res_c2, w_eff_c2, f_c2, psi_c2, off_c2, valid_c2 = _pack_ccd_tensors(
            exp, tr_s1_idx, f_np, var_np, rob_w_s1, s0_p0_np, n_c, cfg.star_floor_s1
        )
        dL_2, _, rel_res_2 = _solve_joint_40ccd_pcg(
            res_c2, w_eff_c2, f_c2, psi_c2, off_c2,
            V_sh, lam_sh_sp, V_sz, lam_sz_sp, W_env, s_sh, W_fft_sh, s_sz, W_fft_sz,
            u_1_warm, valid_c2, n_v, sampling, a, cfg.n_pcg_pass2,
        )
    else:
        dL_2, rel_res_2 = u_1_warm * W_env[None, None, :, :], rel_res_1

    L_glob_40 = L_p0.at[:, :, v_start:v_end, v_start:v_end].add(dL_2)
    piston_nat_2 = render_lanczos_batch(L_glob_40[:, 0], jnp.zeros((N_CCDS_FULL, 2)), sampling, n_nat, a)
    L_glob_40 = L_glob_40 / jnp.maximum(jnp.sum(piston_nat_2, axis=(1, 2)), 0.5)[:, None, None, None]
    s0_s1 = render_ccd_basis_with_mats(L_glob_40, ccd_j, psi_j, kx_all, ky_all)
    t_s1 = time.time() - t0

    return dict(
        L_glob_40=L_glob_40,
        P0=P0,
        s0_s1=s0_s1,
        vig_j=vig_j,
        msk_j=msk_j,
        sky_var_j=sky_var_j,
        inv_gain_j=inv_gain_j,
        off_j=off_j,
        ccd_j=ccd_j,
        psi_j=psi_j,
        kx_all=kx_all,
        ky_all=ky_all,
        kx_zero=kx_zero,
        ky_zero=ky_zero,
        ap20=ap20,
        n_mod=n_mod,
        n_nat=n_nat,
        N_pad=N_pad,
        sampling=sampling,
        lanczos_a=a,
        stage1_diag=dict(
            rel_res_1=float(rel_res_1),
            rel_res_2=float(rel_res_2),
            t_p0=round(t_p0, 3),
            t_s1=round(t_s1, 3),
        ),
    )


def fit_2d_bf_stamp_stage1(
    exp: ExposureData,
    s1: dict,
    pred_star_pad: jnp.ndarray,
    f_hat: jnp.ndarray,
    var: jnp.ndarray,
    f_np: np.ndarray,
    tr_idx: np.ndarray,
    rob_w_tr: np.ndarray,
    cfg: Rung2NonAffineConfig,
) -> tuple[np.ndarray, float]:
    """Fit the FWL-centered 2D pixel brighter-fatter residual stamp orthogonal to base 6.

    Centers ``x_bf`` on the information-weighted Stage-1 mean ``x_bar`` absorbed into
    ``L_glob_40`` so evaluating ``(x_eval - x_bar) * bf_2d_ortho`` recovers the exact
    flux-linear higher-order shape correction at ``x_eval``.
    """
    N = exp.n_stars
    N_pad = s1["N_pad"]
    x_bf_all = flux_linear_bf_coord(exp.mag)
    bf_fit_mask = (exp.mag[tr_idx] > 18.3) & (exp.mag[tr_idx] < 22.3)
    bf_tr_idx = tr_idx[bf_fit_mask]
    if len(bf_tr_idx) < 10:
        return np.zeros((s1["n_mod"], s1["n_mod"]), dtype=np.float64), 0.0

    val_bf = np.zeros(N_pad, dtype=np.float64)
    val_bf[bf_tr_idx] = rob_w_tr[bf_fit_mask]
    alpha_bf = 1.0 / (1.0 + (np.clip(exp.snr[bf_tr_idx], 1.0, 2000.0) * cfg.star_floor_s1) ** 2)
    info_bf = rob_w_tr[bf_fit_mask] * alpha_bf * (f_np[bf_tr_idx] ** 2) / np.maximum(
        exp.sky_std[bf_tr_idx] ** 2 * 60.0 + f_np[bf_tr_idx] / exp.gain[bf_tr_idx], 1.0
    )
    x_bar = float(np.sum(info_bf * x_bf_all[bf_tr_idx]) / max(float(np.sum(info_bf)), 1e-12))
    xbf_pad = np.zeros(N_pad, dtype=np.float64)
    xbf_pad[:N] = x_bf_all - x_bar
    B_bf = solve_weighted_pixel_image_cg_with_mats(
        s1["vig_j"] - f_hat[:, None, None] * pred_star_pad,
        (s1["msk_j"].astype(jnp.float64) * s1["ap20"][None]) / var,
        f_hat * jnp.asarray(xbf_pad),
        s1["kx_all"], s1["ky_all"], jnp.asarray(val_bf),
        cfg.lap_reg_p0 * 25.0, cfg.outer_reg_p0 * 10.0, s1["sampling"], 20,
    )
    mean_stage1_p0 = np.mean(np.asarray(s1["L_glob_40"])[:, 0], axis=0)
    bf_2d_ortho = orthogonalize_against_base6(np.asarray(B_bf), mean_stage1_p0)
    return bf_2d_ortho, x_bar


def fit_rung2_nonaffine_exposure(
    exp: ExposureData,
    cfg: Optional[Rung2NonAffineConfig] = None,
) -> dict:
    """Fit standalone zero-PSFEx non-affine 40-CCD JAX pixel PSF on one exposure."""
    if cfg is None:
        cfg = Rung2NonAffineConfig()
    t0 = time.time()

    tr_base = (~exp.reserve) & exp.acc & (exp.mag > 18.0) & (exp.mag < 22.5) & (exp.snr > 10.0)
    te_idx = np.flatnonzero(exp.reserve)
    N = exp.n_stars

    exp = without_leftover_sky(exp, cfg, tr_base)
    s1 = fit_rung2_stage1(exp, cfg, tr_base)
    L_glob_40 = s1["L_glob_40"]
    P0 = s1["P0"]
    s0_s1 = s1["s0_s1"]
    sampling = s1["sampling"]
    a = s1["lanczos_a"]
    n_nat = s1["n_nat"]
    n_mod = s1["n_mod"]
    N_pad = s1["N_pad"]

    if not cfg.use_stage2_gp:
        return dict(
            pred_native_fp=np.asarray(s0_s1)[:N],
            stage1_native_fp=np.asarray(s0_s1)[:N],
            L_glob_40=np.asarray(L_glob_40),
            P0_mod=np.asarray(P0),
            pred_theta_cov=np.zeros((len(te_idx), 3, 3), dtype=np.float64),
            bf_slopes_3=np.zeros(3, dtype=np.float64),
            stage1_diag=s1["stage1_diag"],
            seconds=round(time.time() - t0, 3),
        )

    # Stage 2: Exact Fisher-Optimal Cross-CCD Atmospheric GP + Brighter-Fatter + Chromatic
    f_hat, var, chi2_s1 = flux_and_smooth_var_jax(
        s1["vig_j"], s1["msk_j"], s0_s1, s1["sky_var_j"], s1["inv_gain_j"]
    )

    # Pure-JAX noiseless base_theta (dg1, dg2, dlnT) of Stage-1 base relative to P_0 (zero HSM!)
    kx_z_all = jnp.broadcast_to(s1["kx_zero"], (N_pad, n_nat, n_mod))
    ky_z_all = jnp.broadcast_to(s1["ky_zero"], (N_pad, n_nat, n_mod))
    s0_centered = render_ccd_basis_with_mats(L_glob_40, s1["ccd_j"], s1["psi_j"], kx_z_all, ky_z_all)
    g1_b, g2_b, T_b = jax_adaptive_moments(s0_centered)
    p0_nat_c = render_single_stamp_with_mats(P0, s1["kx_zero"], s1["ky_zero"])
    g1_0, g2_0, T_0 = jax_adaptive_moments(p0_nat_c)

    base_theta_np = np.column_stack([
        np.asarray(g1_b)[:N] - float(g1_0[0]),
        np.asarray(g2_b)[:N] - float(g2_0[0]),
        np.log(np.clip(np.asarray(T_b)[:N] / max(float(T_0[0]), 1e-6), 0.25, 4.0)),
    ])

    sig_psf = np.sqrt(max(float(T_0[0]) / 2.0, 0.6))
    r_ap = float(np.clip(cfg.aperture_sigma_mult * sig_psf, 5.0, 12.0)) if cfg.aperture_sigma_mult > 0 else float(cfg.aperture_radius)

    F3_pad, h3_pad = schur_fisher_core3_padded(
        s1["vig_j"], s1["msk_j"], s0_s1, f_hat, var, s1["off_j"], r_ap, True
    )
    F3_np = np.asarray(F3_pad)[:N]
    h3_np = np.asarray(h3_pad)[:N]
    chi2_np = np.asarray(chi2_s1)[:N]
    f_np = np.asarray(f_hat)[:N]

    F3_inv, f3_spd = safe_batch_inv(F3_np, min_eig=1e-4)
    theta3_mle = np.einsum("nij,nj->ni", F3_inv, h3_np)

    tr_ok = (
        tr_base
        & f3_spd
        & np.isfinite(chi2_np)
        & (chi2_np < 15.0)
        & (f_np > 100.0)
        & np.all(np.isfinite(theta3_mle), axis=1)
        & (np.abs(theta3_mle[:, 0]) < 0.10)
        & (np.abs(theta3_mle[:, 1]) < 0.10)
        & (np.abs(theta3_mle[:, 2]) < 0.35)
    )
    tr_idx = np.flatnonzero(tr_ok)

    geom_all = build_geometry_arrays(exp.fx, exp.fy, exp.u_fp, exp.v_fp, exp.ccd, exp.xa, exp.ya)
    geom_tr_raw = {k: v[tr_idx] for k, v in geom_all.items()}

    use_chrom = cfg.chromatic.mode != "none"
    P0_np = np.asarray(P0)
    chrom_ctx = (
        resolve_exposure_chromatic(exp, P0_np, sampling, n_nat, cfg.chromatic, lanczos_a=a)
        if use_chrom
        else None
    )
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

    optics_ctx = None
    if cfg.use_shared_optics:
        optics_prior = load_optics_prior(cfg.optics_prior_path)
        optics_ctx = prepare_stage2_optics_context(
            optics_prior,
            ccd_tr=exp.ccd[tr_idx], u_tr=exp.u_fp[tr_idx], v_tr=exp.v_fp[tr_idx],
            fx_tr=exp.fx[tr_idx], fy_tr=exp.fy[tr_idx],
            ccd_te=exp.ccd, u_te=exp.u_fp, v_te=exp.v_fp, fx_te=exp.fx, fy_te=exp.fy,
            k_dyn=cfg.optics_k_dyn, poly_deg=cfg.optics_poly_deg,
            ccd_res_scale=cfg.optics_ccd_res_scale,
        )

    s2 = solve_stage2_fisher_gp(
        geom_tr_raw=geom_tr_raw,
        geom_te_raw=geom_all,
        F3_tr=F3_np[tr_idx],
        h3_tr=h3_np[tr_idx],
        base_theta_tr=base_theta_np[tr_idx],
        chi2_tr=chi2_np[tr_idx],
        mag_tr=exp.mag[tr_idx],
        xa_tr=exp.xa[tr_idx],
        ya_tr=exp.ya[tr_idx],
        ccd_tr=exp.ccd[tr_idx],
        cov_idx=te_idx,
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
        optics_ctx=optics_ctx,
    )

    pred_tot_3 = s2["pred_mean"]
    bf_slopes_3 = s2["bf_slopes_3"]
    chrom_fit = s2["chrom_fit"]
    rob_w_tr = s2["rob_w_tr"]

    x_bf_all = flux_linear_bf_coord(exp.mag)
    delta_3 = pred_tot_3 - base_theta_np
    if cfg.use_brighter_fatter:
        x_eval = x_bf_all if cfg.eval_bf_at_star_flux else np.full_like(x_bf_all, BF_X_FAINT)
        delta_3 = delta_3 + x_eval[:, None] * bf_slopes_3[None, :]
    if use_chrom:
        delta_chrom_all = evaluate_chromatic_3(
            chrom_ctx["b_ln"], chrom_ctx["v_dcr_45"],
            exp.xa, exp.ya, exp.ccd,
            chrom_ctx["tan2_z"], chrom_ctx["dcr_u1"], chrom_ctx["dcr_u2"], chrom_ctx["T_psf"],
            chrom_fit, cfg.chromatic, chrom_valid=chrom_ctx["valid"],
        )
        delta_3 = delta_3 + delta_chrom_all

    ccd_deriv3_40 = jax.vmap(model_basis_derivatives)(L_glob_40[:, 0])
    delta_3_pad = np.zeros((N_pad, 3), dtype=np.float64)
    delta_3_pad[:N] = delta_3
    pred_native_pad = render_stage2_with_mats(
        L_glob_40, ccd_deriv3_40, s1["ccd_j"], s1["psi_j"],
        jnp.asarray(delta_3_pad), s1["kx_all"], s1["ky_all"],
    )
    pred_native_fp = np.asarray(pred_native_pad)[:N]

    # Optional 2D pixel brighter-fatter residual stamp (orthogonalized against base 6)
    bf_2d_ortho = np.zeros((n_mod, n_mod), dtype=np.float64)
    if cfg.use_brighter_fatter and cfg.bf_2d_stage1:
        if cfg.eval_bf_at_star_flux:
            pred_star_pad = pred_native_pad
        else:
            d3_star = pred_tot_3 - base_theta_np + x_bf_all[:, None] * bf_slopes_3[None, :]
            if use_chrom:
                d3_star = d3_star + delta_chrom_all
            d3_star_pad = np.zeros((N_pad, 3), dtype=np.float64)
            d3_star_pad[:N] = d3_star
            pred_star_pad = render_stage2_with_mats(
                L_glob_40, ccd_deriv3_40, s1["ccd_j"], s1["psi_j"],
                jnp.asarray(d3_star_pad), s1["kx_all"], s1["ky_all"],
            )
        bf_2d_ortho, x_bar = fit_2d_bf_stamp_stage1(
            exp, s1, pred_star_pad, f_hat, var, f_np, tr_idx, rob_w_tr, cfg
        )
        bf_nat_fp = np.asarray(
            render_single_stamp_with_mats(jnp.asarray(bf_2d_ortho), s1["kx_all"], s1["ky_all"])
        )[:N]
        x_eval = x_bf_all if cfg.eval_bf_at_star_flux else np.full_like(x_bf_all, BF_X_FAINT)
        pred_native_fp = pred_native_fp + (x_eval - x_bar)[:, None, None] * bf_nat_fp

    # Optional 2D pixel chromatic mode dP/d(b_ln) (orthogonalized against base 6)
    chrom_dP_dc = np.zeros((n_mod, n_mod), dtype=np.float64)
    if use_chrom and (cfg.chromatic.mode == "phys_pixel" or cfg.chromatic.fit_pixel_mode):
        db_all = chrom_ctx["b_ln"] - cfg.chromatic.ref_b_ln
        chrom_dP_dc = fit_chromatic_pixel_mode_cg(
            exp.vignets[tr_idx], exp.masks[tr_idx], pred_native_fp[tr_idx],
            f_np[tr_idx], np.asarray(var)[:N][tr_idx], exp.offsets_fp[tr_idx],
            db_all[tr_idx], chrom_ctx["valid"][tr_idx],
            P0_np, sampling, cfg.chromatic, lanczos_a=a,
        )
        c_nat_fp = np.asarray(
            render_single_stamp_with_mats(jnp.asarray(chrom_dP_dc), s1["kx_all"], s1["ky_all"])
        )[:N]
        db_eff = np.where(chrom_ctx["valid"], db_all, 0.0)
        pred_native_fp = pred_native_fp + db_eff[:, None, None] * c_nat_fp

    # What star_fit.rebuild_exposure_precision takes: the fitted stars and the kernel
    r_diag = np.diagonal(s2["R_blocks"], axis1=1, axis2=2)
    star_table = dict(
        CCD_NB=exp.ccd[tr_idx], X=exp.pos_ccd[tr_idx, 0], Y=exp.pos_ccd[tr_idx, 1],
        **{f"Y_{k}": v for k, v in zip(("G1", "G2", "T"), s2["y_tr"].T)},
        **{f"N_{k}": v for k, v in zip(("G1", "G2", "T"), r_diag.T)},
    )
    star_meta = star_fit.make_kernel_meta(
        kernel=cfg.kernel, p_shape=s2["hyper"]["p_shape"], p_size=s2["hyper"]["p_size"],
        has_reserve=bool(np.any(exp.reserve)), n_stars=len(tr_idx),
        shared_optics=cfg.use_shared_optics, k_dyn=cfg.optics_k_dyn,
        poly_deg=cfg.optics_poly_deg, optics_file=str(cfg.optics_prior_path or ""),
    )

    t_tot = time.time() - t0
    diag = dict(s1["stage1_diag"], t_tot=round(t_tot, 3), r_ap=round(r_ap, 2))
    return dict(
        pred_native_fp=pred_native_fp,
        stage1_native_fp=np.asarray(s0_s1)[:N],
        L_glob_40=np.asarray(L_glob_40),
        P0_mod=P0_np,
        ccd_deriv3_40=np.asarray(ccd_deriv3_40),
        pred_theta_cov=s2["pred_cov"],
        star_fit=(star_table, star_meta),
        loo_resid=s2["loo_resid"],
        loo_psf_cov=s2["loo_psf_cov"],
        train_idx=tr_idx,
        reserve_idx=te_idx,
        bf_slopes_3=bf_slopes_3,
        bf_2d_ortho=bf_2d_ortho,
        chrom_fit=chrom_fit,
        chrom_dP_dc=chrom_dP_dc,
        chrom_T_psf=chrom_ctx["T_psf"] if chrom_ctx is not None else np.nan,
        eb_noise=s2["eb_noise"],
        hyper=dict(shape=s2["hyper"]["shape"], size=s2["hyper"]["size"]),
        stage1_diag=diag,
        seconds=round(t_tot, 3),
    )
