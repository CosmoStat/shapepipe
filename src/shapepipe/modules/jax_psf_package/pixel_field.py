"""NON-AFFINE 40-CCD PIXEL PSF FIELD (STAGE 1 AND SHARED STAGE-2 SETUP).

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
from shapepipe.modules.jax_psf_package.render import (
    CCD_STAR_BUCKETS,
    N_CCDS_FULL,
    STAR_BUCKETS,
    _resample_matrix_1d,
    centered_real_dft_matrix,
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
    resample_basis_zero_offset,
    solve_weighted_pixel_image_cg_with_mats,
    stamp_lie_derivatives,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R
from shapepipe.modules.psfex_reg_package import star_fit
from shapepipe.modules.psfex_reg_package.camera import MEGACAM, CameraGeometry

jax.config.update("jax_enable_x64", True)


# Added to the variance of ln T of a star that is not certainly single when
# per-magnitude-bin added-star size offsets are disabled.
# @sc [decision:star_selection_psf.star_selection_box]
UNSURE_SIZE_VAR = 100.0
# Magnitude-bin edges for per-exposure added-star size offsets; golden single stars
# anchor the zero point while added stars constrain spatial size variation.
ADDED_SIZE_OFFSET_BINS = (18.0, 20.5, 21.5, 22.0, 22.5, 23.0)
# Minimum isolated golden training stars on a CCD to apply two-pass vetting; CCDs below
# this fall back to single-pass selection (18 < r < 22.5, non-single stars for shape alone).
# @sc [decision:star_selection_psf.star_selection_box]
MIN_GOLDEN_PER_CCD = 5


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
    r_env_sigma_mult: float = 4.0   # adaptive envelope taper radius = clip(mult * sigma_psf, 5.5, 11.0)
    star_floor_s1: float = 0.0030   # per-star scatter cap in Stage 1 (preserves radial ratio)
    n_pcg_pass1: int = 35           # Pass-1 PCG iterations (all training stars)
    n_pcg_pass2: int = 25           # Pass-2 warm-started PCG iterations (Huber-weighted)
    ccd_rms_shape: tuple = (0.0027, 0.0015, 0.00088)
    ccd_rms_size: tuple = (0.023, 0.0080, 0.0047)
    fp_poly_rms: float = 0.10       # focal-plane polynomial prior rms

    # Stage 2: Unified Fisher-optimal cross-CCD GP + brighter-fatter + chromatic
    kernel: str = "aniso_exp"       # "exp" | "aniso_exp"
    eb_max_stars: int = 1024        # CCD-stratified EB subsample size (0 uses all training stars)
    aperture_sigma_mult: float = 4.5
    n_irls: int = 2
    huber_z: float = 3.5
    shape_floor: float = 0.0022
    size_floor: float = 0.0115
    use_brighter_fatter: bool = True
    eval_bf_at_star_flux: bool = True
    bf_2d_stage1: bool = True       # orthogonalized 2D pixel BF residual stamp on top of Stage 2
    mag_min: float = 18.0
    mag_max: float = 23.0
    snr_min: float = 10.0
    added_snr_min: float = 20.0
    max_stars_per_ccd: int = 200
    min_golden_per_ccd: int = MIN_GOLDEN_PER_CCD
    added_size_offset_bins: Optional[tuple] = ADDED_SIZE_OFFSET_BINS
    two_pass_selection: bool = True
    chromatic: ChromaticConfig = field(default_factory=ChromaticConfig)
    camera: CameraGeometry = field(default_factory=lambda: MEGACAM)


def _ellipticity_part_jax(x: jnp.ndarray) -> jnp.ndarray:
    """Exact orthogonal projection onto the 90-degree antisymmetric (spin-2) subspace."""
    r1 = jnp.rot90(x, 1, axes=(-2, -1))
    r2 = jnp.rot90(x, 2, axes=(-2, -1))
    r3 = jnp.rot90(x, 3, axes=(-2, -1))
    return 0.25 * (x - r1 + r2 - r3)


_Q_DFT_CACHE = {}


def _get_real_dft(n_v: int):
    if n_v not in _Q_DFT_CACHE:
        Q, freq, par = centered_real_dft_matrix(n_v)
        _Q_DFT_CACHE[n_v] = (jnp.asarray(Q), freq, jnp.asarray(par))
    return _Q_DFT_CACHE[n_v]


@partial(jax.jit, static_argnums=(1, 2, 3, 4))
def _precompute_ccd_lanczos(
    offsets_c: jnp.ndarray,
    n_v: int,
    n_c: int,
    sampling: float,
    a: int,
):
    """Precompute 1D separable Lanczos matrices ``(kx_c, ky_c)`` for packed 40-CCD tensors."""
    def _ccd_mats(off_k):
        kx = jax.vmap(lambda dx: _resample_matrix_1d(n_v, n_c, sampling, dx, a=a))(off_k[:, 0])
        ky = jax.vmap(lambda dy: _resample_matrix_1d(n_v, n_c, sampling, dy, a=a))(off_k[:, 1])
        return kx, ky

    return jax.vmap(_ccd_mats)(offsets_c)


@partial(jax.jit, static_argnums=(16,))
def _solve_joint_40ccd_pcg(
    res_c: jnp.ndarray,
    w_eff_c: jnp.ndarray,
    f_c: jnp.ndarray,
    psi_c: jnp.ndarray,
    kx_c: jnp.ndarray,
    ky_c: jnp.ndarray,
    V_sh: jnp.ndarray,
    lam_sh_sp: jnp.ndarray,
    V_sz: jnp.ndarray,
    lam_sz_sp: jnp.ndarray,
    W_env: jnp.ndarray,
    s_shape: float,
    s_size: float,
    W_base_real: jnp.ndarray,
    Q_dft: jnp.ndarray,
    par: jnp.ndarray,
    n_v: int,
    u_init: jnp.ndarray,
    maxiter: int,
):
    """Exact Kronecker-Fourier preconditioned CG for the joint 40-CCD non-affine pixel field.

    Uses the centered orthonormal real DFT ``Q_dft`` (avoiding prime-length FFTs), fused
    spin-2/non-spin-2 splitting, spectral spatial precision in ``_matvec``, precomputed
    CCD Lanczos matrices, and dynamic ``maxiter`` for single XLA compilation.
    """
    inv_f = jnp.where(f_c > 1.0, 1.0 / jnp.maximum(f_c, 1.0), 0.0)
    n_ccds = int(res_c.shape[0])
    w_res_c = w_eff_c * (inv_f[:, :, None, None] * res_c)
    W_env2 = W_env * W_env
    kx_cT = jnp.swapaxes(kx_c, -2, -1)
    ky_cT = jnp.swapaxes(ky_c, -2, -1)

    def _ccd_rhs_and_diag(psi_k, kx_k, ky_k, ky_kT, w_res_k, w_eff_k):
        adj = jnp.matmul(jnp.matmul(ky_kT, w_res_k), kx_k)
        rhs = jnp.einsum("km,kij->mij", psi_k, adj) * W_env[None, :, :]
        diag_k = jnp.matmul(jnp.matmul(ky_kT * ky_kT, w_eff_k), kx_k * kx_k)
        diag = jnp.einsum("km,kij->mij", psi_k * psi_k, diag_k) * W_env2[None, :, :]
        return rhs, diag

    b, diag_data = jax.vmap(_ccd_rhs_and_diag)(psi_c, kx_c, ky_c, ky_cT, w_res_c, w_eff_c)

    d_bar = jnp.maximum(0.25 * jnp.mean(jnp.max(diag_data, axis=(-2, -1))), 1e-6)
    one_p_W = 1.0 + W_base_real
    inv_prec_sh = 1.0 / (d_bar + (s_shape * lam_sh_sp)[:, None, None] * one_p_W[None, :, :])
    inv_prec_sz = 1.0 / (d_bar + (s_size * lam_sz_sp)[:, None, None] * one_p_W[None, :, :])
    same_par = 0.5 * (1.0 + par[:, None] * par[None, :])
    par_col = par[:, None]
    QT = Q_dft.T

    def _q_fwd(x240):
        return jnp.matmul(jnp.matmul(Q_dft, x240), QT)

    def _q_inv(xh240):
        return jnp.matmul(jnp.matmul(QT, xh240), Q_dft)

    def _split_dft(xh):
        xh_sh = 0.5 * same_par * (xh - par_col * jnp.swapaxes(xh, -2, -1))
        return xh_sh, xh - xh_sh

    def _precond(r):
        rh = _q_fwd(r.reshape(n_ccds * 6, n_v, n_v))
        rh_sh, rh_sz = _split_dft(rh)
        e_sh = (V_sh.T @ rh_sh.reshape(n_ccds * 6, -1)).reshape(n_ccds * 6, n_v, n_v) * inv_prec_sh
        z_sh = (V_sh @ e_sh.reshape(n_ccds * 6, -1)).reshape(n_ccds * 6, n_v, n_v)
        e_sz = (V_sz.T @ rh_sz.reshape(n_ccds * 6, -1)).reshape(n_ccds * 6, n_v, n_v) * inv_prec_sz
        z_sz = (V_sz @ e_sz.reshape(n_ccds * 6, -1)).reshape(n_ccds * 6, n_v, n_v)
        return _q_inv(z_sh + z_sz).reshape(n_ccds, 6, n_v, n_v)

    def _apply_spectral(x_flat, V, lam, scale):
        return V @ ((scale * lam)[:, None] * (V.T @ x_flat))

    def _ccd_data_hv(u_ccd, psi_k, kx_k, kx_kT, ky_k, ky_kT, w_eff_k):
        dL_ccd = u_ccd * W_env[None, :, :]
        M = jnp.einsum("km,mij->kij", psi_k, dL_ccd)
        fwd = jnp.matmul(jnp.matmul(ky_k, M), kx_kT)
        adj = jnp.matmul(jnp.matmul(ky_kT, w_eff_k * fwd), kx_k)
        return jnp.einsum("km,kij->mij", psi_k, adj) * W_env[None, :, :]

    def _matvec(u):
        hv_data = jax.vmap(_ccd_data_hv)(u, psi_c, kx_c, kx_cT, ky_c, ky_cT, w_eff_c)
        uh = _q_fwd(u.reshape(n_ccds * 6, n_v, n_v)) * one_p_W[None, :, :]
        uh_sh, uh_sz = _split_dft(uh)
        p_sh = _apply_spectral(uh_sh.reshape(n_ccds * 6, -1), V_sh, lam_sh_sp, s_shape).reshape(n_ccds * 6, n_v, n_v)
        p_sz = _apply_spectral(uh_sz.reshape(n_ccds * 6, -1), V_sz, lam_sz_sp, s_size).reshape(n_ccds * 6, n_v, n_v)
        return hv_data + _q_inv(p_sh + p_sz).reshape(n_ccds, 6, n_v, n_v)

    r0 = b - _matvec(u_init)
    z0 = _precond(r0)
    rz0 = jnp.sum(r0 * z0)
    b_norm = jnp.sqrt(jnp.maximum(jnp.sum(b * b), 1e-30))

    def _body(state):
        i, x, r, z, p, rz = state
        Ap = _matvec(p)
        pAp = jnp.sum(p * Ap)
        alpha = jnp.where(pAp > 1e-30, rz / jnp.maximum(pAp, 1e-30), 0.0)
        x_new = x + alpha * p
        r_new = r - alpha * Ap
        z_new = _precond(r_new)
        rz_new = jnp.sum(r_new * z_new)
        beta = jnp.where(rz > 1e-30, rz_new / jnp.maximum(rz, 1e-30), 0.0)
        return (i + 1, x_new, r_new, z_new, z_new + beta * p, rz_new)

    _, u_sol, r_fin, _, _, _ = jax.lax.while_loop(
        lambda s: s[0] < maxiter, _body, (0, u_init, r0, z0, z0, rz0)
    )
    rel_res = jnp.sqrt(jnp.sum(r_fin * r_fin)) / b_norm
    return u_sol * W_env[None, None, :, :], u_sol, rel_res


_SPATIAL_PRIOR_CACHE = {}


def _get_spatial_prior_eig(
    ccd_rms_shape: tuple,
    ccd_rms_size: tuple,
    fp_poly_rms: float,
    camera: CameraGeometry = MEGACAM,
):
    """Precompute and cache eigendecompositions of the (6*N_CCD)x(6*N_CCD) spatial priors."""
    key = (camera.name, int(camera.fp_poly_degree), tuple(ccd_rms_shape), tuple(ccd_rms_size), float(fp_poly_rms))
    if key in _SPATIAL_PRIOR_CACHE:
        return _SPATIAL_PRIOR_CACHE[key]

    nodes, weights = np.polynomial.legendre.leggauss(4)
    u, v = (a.ravel() for a in np.meshgrid(nodes, nodes))
    project = R.ortho_design(u, v) * (np.outer(weights, weights).ravel() / 4.0)[:, None]
    modes = []
    for c in range(camera.n_ccds):
        cx, cy = camera.ccd_center_fp(c)
        lx_fp, ly_fp = camera.ccd_half_size_fp(c)
        fx_c, fy_c = cx + lx_fp * u, cy + ly_fp * v
        poly_c = camera.focal_plane_poly(fx_c, fy_c)
        modes.append(project.T @ poly_c)
    Phi = np.concatenate(modes, axis=0) * float(fp_poly_rms)
    K_fp = Phi @ Phi.T

    def _eig(ccd_rms):
        c0, l0, q0 = ccd_rms
        d_diag = np.tile([c0, l0, l0, q0, q0, q0], camera.n_ccds) ** 2 + 1e-10
        P = K_fp + np.diag(d_diag)
        w, V = np.linalg.eigh(0.5 * (P + P.T))
        return (
            jnp.asarray(V, dtype=jnp.float64),
            jnp.asarray(1.0 / np.maximum(w, 1e-12), dtype=jnp.float64),
        )

    out = (*_eig(ccd_rms_shape), *_eig(ccd_rms_size))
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

    r_taper = float(np.clip(cfg.r_env_sigma_mult * sigma_psf_nat, 5.5, 11.0))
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

    Q_dft, freq, par = _get_real_dft(n_v)
    bw = cfg.fft_eta * max(float(sigma_psf_nat), 0.8)
    f_phys = freq.astype(np.float64) / (n_v * cfg.sampling)
    otf_pen = np.expm1(np.minimum(2.0 * (np.pi * bw) ** 2 * (f_phys[:, None] ** 2 + f_phys[None, :] ** 2), 20.0))
    W_base_real = np.minimum(cfg.kappa_fft * otf_pen, float(cfg.fft_wmax))

    s_sh = float(1.0 / (cfg.prior_scale_shape * max(Z_sh, 1e-20)))
    s_sz = float(1.0 / (cfg.prior_scale_size * max(Z_sz, 1e-20)))
    return (
        jnp.asarray(W_env, dtype=jnp.float64),
        s_sh,
        s_sz,
        jnp.asarray(W_base_real, dtype=jnp.float64),
        Q_dft,
        par,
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
    n_ccds: int = N_CCDS_FULL,
):
    """Pack training stars into fixed-bucket ``(n_ccds, K_max, ...)`` tensors for CCD-parallel PCG."""
    n_nat = exp.stamp_size
    c0 = (n_nat - n_c) // 2
    sl = slice(c0, c0 + n_c)

    ccd_tr = exp.ccd[tr_idx]
    k_max = next_bucket(int(np.max(np.bincount(ccd_tr, minlength=n_ccds))), CCD_STAR_BUCKETS)

    res_c = np.zeros((n_ccds, k_max, n_c, n_c), dtype=np.float64)
    w_eff_c = np.zeros((n_ccds, k_max, n_c, n_c), dtype=np.float64)
    f_c = np.ones((n_ccds, k_max), dtype=np.float64)
    psi_c = np.zeros((n_ccds, k_max, 6), dtype=np.float64)
    off_c = np.zeros((n_ccds, k_max, 2), dtype=np.float64)
    valid_c = np.zeros((n_ccds, k_max), dtype=np.float64)

    psi_all = R.ortho_design(exp.u_fp[tr_idx], exp.v_fp[tr_idx])
    alpha_tr = 1.0 / (1.0 + (np.clip(exp.snr[tr_idx], 1.0, 2000.0) * star_floor_s1) ** 2)

    vig_crop = exp.vignets[tr_idx][:, sl, sl].astype(np.float64)
    msk_crop = exp.masks[tr_idx][:, sl, sl].astype(np.float64)
    s0_crop = s0_p0_np[tr_idx][:, sl, sl]
    var_crop = var_np[tr_idx][:, sl, sl]

    for c in range(n_ccds):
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


def _prepare_padded_arrays(exp: ExposureData, cfg: Rung2NonAffineConfig) -> dict:
    """Build padded exposure arrays and precomputed 1D Lanczos matrices once per exposure."""
    n_nat = exp.stamp_size
    sampling = float(cfg.sampling)
    a = int(cfg.lanczos_a)
    n_mod = int(round((n_nat - 1) / sampling)) + 1
    if n_mod % 2 == 0:
        n_mod += 1

    N = exp.n_stars
    N_pad = next_bucket(N, STAR_BUCKETS)

    msk_pad = np.zeros((N_pad, n_nat, n_nat), dtype=bool)
    sky_var_pad = np.ones(N_pad, dtype=np.float64)
    inv_gain_pad = np.full(N_pad, 1.0 / float(np.median(exp.gain)), dtype=np.float64)
    off_pad = np.zeros((N_pad, 2), dtype=np.float64)
    ccd_pad = np.zeros(N_pad, dtype=np.int32)
    psi_pad = np.zeros((N_pad, 6), dtype=np.float64)

    msk_pad[:N] = exp.masks
    sky_var_pad[:N] = exp.sky_std**2
    inv_gain_pad[:N] = 1.0 / exp.gain
    off_pad[:N] = exp.offsets_fp
    ccd_pad[:N] = exp.ccd
    psi_pad[:N] = R.ortho_design(exp.u_fp, exp.v_fp)

    off_j = jnp.asarray(off_pad)
    kx_all, ky_all = precompute_lanczos_1d(off_j, n_mod, n_nat, sampling, a)
    kx_zero, ky_zero = precompute_lanczos_1d(jnp.zeros((1, 2), dtype=jnp.float64), n_mod, n_nat, sampling, a)
    yy, xx = np.mgrid[:n_nat, :n_nat]
    ap20 = jnp.asarray((np.hypot(xx - n_nat // 2, yy - n_nat // 2) <= 20.0).astype(np.float64))
    alpha_all = 1.0 / (1.0 + (np.clip(exp.snr, 1.0, 2000.0) * cfg.star_floor_s1) ** 2)

    return dict(
        sampling=sampling, lanczos_a=a, n_nat=n_nat, n_mod=n_mod, N_pad=N_pad,
        msk_j=jnp.asarray(msk_pad), sky_var_j=jnp.asarray(sky_var_pad),
        inv_gain_j=jnp.asarray(inv_gain_pad), off_j=off_j,
        ccd_j=jnp.asarray(ccd_pad), psi_j=jnp.asarray(psi_pad),
        kx_all=kx_all, ky_all=ky_all, kx_zero=kx_zero, ky_zero=ky_zero,
        alpha_all=alpha_all, ap20=ap20,
    )


def _fit_mean_psf(
    exp: ExposureData,
    cfg: Rung2NonAffineConfig,
    tr_base: np.ndarray,
    pre: Optional[dict] = None,
) -> dict:
    """Exposure-mean PSF ``P0`` on the oversampled grid, with the padded arrays it is fitted from."""
    base = _prepare_padded_arrays(exp, cfg) if pre is None else pre
    N, n_nat, n_mod, N_pad = exp.n_stars, base["n_nat"], base["n_mod"], base["N_pad"]
    sampling, a = base["sampling"], base["lanczos_a"]

    vig_pad = np.zeros((N_pad, n_nat, n_nat), dtype=np.float64)
    vig_pad[:N] = exp.vignets.astype(np.float64)
    vig_j = jnp.asarray(vig_pad)

    P0_init = jnp.asarray(_initial_mean_psf_fast(exp, tr_base, sampling, n_mod, a), dtype=jnp.float64)
    s0_init = render_single_stamp_with_mats(P0_init, base["kx_all"], base["ky_all"])
    f_hat, var, chi2_init = flux_and_smooth_var_jax(
        vig_j, base["msk_j"], s0_init, base["sky_var_j"], base["inv_gain_j"]
    )

    f_np = np.asarray(f_hat)[:N]
    chi2_init_np = np.asarray(chi2_init)[:N]
    tr_p0_ok = tr_base & (f_np > 100.0) & np.isfinite(chi2_init_np)
    r2_cut = np.percentile(chi2_init_np[tr_p0_ok], 92) if np.any(tr_p0_ok) else 1e6
    val_p0 = np.zeros(N_pad, dtype=np.float64)
    val_p0[:N] = (tr_p0_ok & (chi2_init_np <= r2_cut)).astype(np.float64) * base["alpha_all"]

    w_p0 = (base["msk_j"].astype(jnp.float64) * base["ap20"][None]) / var
    P0 = solve_weighted_pixel_image_cg_with_mats(
        vig_j, w_p0, f_hat, base["kx_all"], base["ky_all"], jnp.asarray(val_p0),
        cfg.lap_reg_p0, cfg.outer_reg_p0, sampling, cfg.n_cg_p0,
    )
    p0_nat0 = render_single_stamp_with_mats(P0, base["kx_zero"], base["ky_zero"])
    p0_sum = float(jnp.sum(p0_nat0))
    P0 = P0 / max(p0_sum, 1e-12)
    return dict(base, P0=P0, p0_nat=p0_nat0 / max(p0_sum, 1e-12), vig_j=vig_j)


# @sc [decision:star_selection_psf.psf_star_background]
SKY_MIN_RADIUS = 18.0  # native px: where a star's leftover sky is measured


def without_leftover_sky(
    exp: ExposureData,
    cfg: Rung2NonAffineConfig,
    tr_base: np.ndarray,
    *,
    _return_pre: bool = False,
):
    """The exposure with each star's leftover sky taken off its stamp.

    The sky is the star's own: the 3-sigma clipped mean, beyond
    ``SKY_MIN_RADIUS``, of the stamp minus the exposure's mean PSF at the star's
    flux. The mean PSF is fitted within 20 pixels, so that mean also holds the
    star's own light farther out, which grows with its flux: a straight line in
    flux over the exposure's fitted stars gives it, and it stays in the stamp.
    The sky does not depend on how the image's background was made. ``sky`` of the
    returned exposure holds it, for the held-out stars' own shapes.
    """
    pre = _prepare_padded_arrays(exp, cfg)
    m = _fit_mean_psf(exp, cfg, tr_base, pre=pre)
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
    level, flux = sky[:, 0, 0], np.asarray(flux)[:N]
    pool = tr_base & (np.sum(k, axis=(1, 2)) > 0)
    wing, use = 0.0, pool
    for _ in range(6):
        if int(np.sum(use)) < 2:
            wing = 0.0
            break
        wing, const = np.polyfit(flux[use], level[use], 1)
        off = np.abs(level - wing * flux - const)
        use = pool & (off < 4.0 * np.median(off[use]))
    sky = sky - wing * flux[:, None, None]
    out_exp = replace(
        exp, vignets=np.where(exp.masks, exp.vignets - sky, 0.0).astype(np.float32), sky=sky[:, 0, 0],
    )
    return (out_exp, pre) if _return_pre else out_exp


def fit_rung2_stage1(
    exp: ExposureData,
    cfg: Rung2NonAffineConfig,
    tr_base: np.ndarray,
    *,
    pre: Optional[dict] = None,
) -> dict:
    """Run Stage 1 of standalone zero-PSFEx non-affine 40-CCD pixel PSF (``P_0`` + ``L_glob_40``).

    Returns padded exposure arrays, precomputed Lanczos ``(kx, ky)``, ``L_glob_40``,
    ``P0``, Stage-1 native predictions ``s0_s1``, and Stage-1 diagnostics.
    """
    t0 = time.time()
    m = _fit_mean_psf(exp, cfg, tr_base, pre=pre)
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

    # Stage 1b: Joint multi-CCD Bayesian non-affine pixel field Delta L_{c,m}
    cam = cfg.camera
    n_ccds = cam.n_ccds
    P0_np = np.asarray(P0)
    W_env, s_sh, s_sz, W_base_real, Q_dft, par = _calibrate_pixel_priors(
        P0_np[v_start:v_end, v_start:v_end], sigma_psf_nat, cfg
    )
    V_sh, lam_sh_sp, V_sz, lam_sz_sp = _get_spatial_prior_eig(
        cfg.ccd_rms_shape, cfg.ccd_rms_size, cfg.fp_poly_rms, camera=cam
    )

    f_np = np.asarray(f_hat)[:N]
    var_np = np.asarray(var)[:N]
    s0_p0_np = np.asarray(s0_p0)[:N]
    tr_s1_idx = np.flatnonzero(tr_base & (f_np > 100.0) & np.all(np.isfinite(var_np), axis=(1, 2)))

    rob_w_s1 = np.ones(len(tr_s1_idx), dtype=np.float64)
    res_c, w_eff_c, f_c, psi_c, off_c, _ = _pack_ccd_tensors(
        exp, tr_s1_idx, f_np, var_np, rob_w_s1, s0_p0_np, n_c, cfg.star_floor_s1, n_ccds=n_ccds
    )
    kx_c, ky_c = _precompute_ccd_lanczos(off_c, n_v, n_c, sampling, a)
    u_zero = jnp.zeros((n_ccds, 6, n_v, n_v), dtype=jnp.float64)
    dL_1, u_1, rel_res_1 = _solve_joint_40ccd_pcg(
        res_c, w_eff_c, f_c, psi_c, kx_c, ky_c,
        V_sh, lam_sh_sp, V_sz, lam_sz_sp,
        W_env, s_sh, s_sz, W_base_real, Q_dft, par, n_v, u_zero, cfg.n_pcg_pass1,
    )

    L_p0 = jnp.zeros((n_ccds, 6, n_mod, n_mod), dtype=jnp.float64).at[:, 0].set(P0[None])
    L_glob_1 = L_p0.at[:, :, v_start:v_end, v_start:v_end].add(dL_1)
    piston_nat_1 = render_lanczos_batch(L_glob_1[:, 0], jnp.zeros((n_ccds, 2)), sampling, n_nat, a)
    L_glob_1 = L_glob_1 / jnp.maximum(jnp.sum(piston_nat_1, axis=(1, 2)), 0.5)[:, None, None, None]

    s0_1 = render_ccd_basis_with_mats(L_glob_1, ccd_j, psi_j, kx_all, ky_all)
    f_hat, var, chi2_1 = flux_and_smooth_var_jax(vig_j, msk_j, s0_1, sky_var_j, inv_gain_j)

    chi2_1_np = np.asarray(chi2_1)[:N]
    f_np = np.asarray(f_hat)[:N]
    var_np = np.asarray(var)[:N]
    rob_w_s1 = np.minimum(1.0, 3.0 / np.maximum(chi2_1_np[tr_s1_idx], 1.0)) * (
        (chi2_1_np[tr_s1_idx] < 25.0) & np.isfinite(chi2_1_np[tr_s1_idx])
    )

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
    L_p0 = jnp.zeros((n_ccds, 6, n_mod, n_mod), dtype=jnp.float64).at[:, 0].set(P0[None])
    s0_p0_np = np.asarray(render_single_stamp_with_mats(P0, kx_all, ky_all))[:N]

    res_c2, w_eff_c2, f_c2, psi_c2, _, _ = _pack_ccd_tensors(
        exp, tr_s1_idx, f_np, var_np, rob_w_s1, s0_p0_np, n_c, cfg.star_floor_s1, n_ccds=n_ccds
    )
    dL_2, _, rel_res_2 = _solve_joint_40ccd_pcg(
        res_c2, w_eff_c2, f_c2, psi_c2, kx_c, ky_c,
        V_sh, lam_sh_sp, V_sz, lam_sz_sp,
        W_env, s_sh, s_sz, W_base_real, Q_dft, par, n_v, u_1_warm, cfg.n_pcg_pass2,
    )

    L_glob_40 = L_p0.at[:, :, v_start:v_end, v_start:v_end].add(dL_2)
    piston_nat_2 = render_lanczos_batch(L_glob_40[:, 0], jnp.zeros((n_ccds, 2)), sampling, n_nat, a)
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


def _basis_moments_chunked(
    L_nat_40: jnp.ndarray,
    ccd: np.ndarray,
    psi: np.ndarray,
    chunk_size: int = 256,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute adaptive moments of linear combinations of ``L_nat_40`` in fixed chunks.

    Avoids materializing ``(N, 6, H, W)`` or ``(6840, H, W)`` stamp tensors and keeps a
    single fixed XLA batch shape across star and grid-node evaluations.
    """
    n = len(ccd)
    H, W = int(L_nat_40.shape[-2]), int(L_nat_40.shape[-1])
    L_np = np.asarray(L_nat_40)
    g1_out = np.empty(n, dtype=np.float64)
    g2_out = np.empty(n, dtype=np.float64)
    T_out = np.empty(n, dtype=np.float64)
    buf = np.zeros((chunk_size, H, W), dtype=np.float64)
    for i0 in range(0, n, chunk_size):
        i1 = min(i0 + chunk_size, n)
        k = i1 - i0
        st = np.einsum("nm,nmij->nij", psi[i0:i1], L_np[ccd[i0:i1]])
        buf[:k] = st
        if k < chunk_size:
            buf[k:] = st[0]
        g1_c, g2_c, T_c = jax_adaptive_moments(jnp.asarray(buf))
        g1_out[i0:i1] = np.asarray(g1_c)[:k]
        g2_out[i0:i1] = np.asarray(g2_c)[:k]
        T_out[i0:i1] = np.asarray(T_c)[:k]
    return g1_out, g2_out, T_out


def prepare_stage2_inputs(
    exp: ExposureData,
    s1: dict,
    cfg: Rung2NonAffineConfig,
    tr_base_all: np.ndarray,
    fallback_ccds: frozenset[int] = frozenset(),
) -> dict:
    """Compute Stage-1 star flux/variance, base moments, Schur Fisher, star quality cut,
    geometry, and chromatic context shared by exposure fitting and ``.psf`` grid export."""
    N = exp.n_stars
    L_glob_40 = s1["L_glob_40"]
    P0 = s1["P0"]
    s0_s1 = s1["s0_s1"]
    n_nat = s1["n_nat"]

    f_hat, var, chi2_s1 = flux_and_smooth_var_jax(
        s1["vig_j"], s1["msk_j"], s0_s1, s1["sky_var_j"], s1["inv_gain_j"]
    )
    L_nat_40 = resample_basis_zero_offset(L_glob_40, s1["kx_zero"], s1["ky_zero"])
    psi_np = np.asarray(s1["psi_j"])[:N]
    g1_b, g2_b, T_b = _basis_moments_chunked(L_nat_40, exp.ccd, psi_np)
    p0_nat_c = render_single_stamp_with_mats(P0, s1["kx_zero"], s1["ky_zero"])
    g1_0, g2_0, T_0 = jax_adaptive_moments(p0_nat_c)
    g1_ref, g2_ref, T_ref = float(g1_0[0]), float(g2_0[0]), max(float(T_0[0]), 1e-6)

    base_theta = np.column_stack([
        g1_b - g1_ref,
        g2_b - g2_ref,
        np.log(np.clip(T_b / T_ref, 0.25, 4.0)),
    ])
    sig_psf = np.sqrt(max(T_ref / 2.0, 0.6))
    r_ap = float(np.clip(cfg.aperture_sigma_mult * sig_psf, 5.0, 12.0))

    F3_pad, h3_pad = schur_fisher_core3_padded(
        s1["vig_j"], s1["msk_j"], s0_s1, f_hat, var, s1["off_j"], r_ap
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
    # Inflate size variance on non-single stars so they constrain shape alone when
    # added-star size offsets are disabled or on CCDs that fell back for lack of golden stars.
    if cfg.added_size_offset_bins is None:
        k = good_star & ~exp.single
    elif fallback_ccds:
        k = good_star & (~exp.single) & np.isin(exp.ccd, list(fallback_ccds))
    else:
        k = None
    if k is not None and np.any(k):
        F3_inv[k, 2, 2] += UNSURE_SIZE_VAR
        F3_np, h3_np = F3_np.copy(), h3_np.copy()
        F3_np[k] = np.linalg.inv(F3_inv[k])
        h3_np[k] = np.einsum("nij,nj->ni", F3_np[k], theta3_mle[k])
    cam = cfg.camera
    geom_all = build_geometry_arrays(
        exp.fx, exp.fy, exp.u_fp, exp.v_fp, exp.ccd, exp.xa, exp.ya, camera=cam
    )
    use_chrom = cfg.chromatic.mode != "none"
    P0_np = np.asarray(P0)
    if use_chrom:
        ccd_mean_nat = render_lanczos_batch(
            L_glob_40[:, 0],
            jnp.zeros((cam.n_ccds, 2), dtype=jnp.float64),
            float(s1["sampling"]),
            int(n_nat),
            int(s1["lanczos_a"]),
        )
        g1_c40, g2_c40, _ = jax_adaptive_moments(ccd_mean_nat)
        g_ccd_40 = np.column_stack([np.asarray(g1_c40), np.asarray(g2_c40)])
        chrom_ctx = resolve_exposure_chromatic(
            exp,
            P0_np,
            s1["sampling"],
            n_nat,
            cfg.chromatic,
            lanczos_a=s1["lanczos_a"],
            T_psf_arcsec2=T_ref * (cam.pixel_scale_arcsec**2),
            g_psf_by_ccd=g_ccd_40,
        )
    else:
        chrom_ctx = None
    return dict(
        f_hat=f_hat, var=var, f_np=f_np, chi2_np=chi2_np, L_nat_40=L_nat_40,
        g1_ref=g1_ref, g2_ref=g2_ref, T_ref=T_ref, r_ap=r_ap,
        base_theta=base_theta, F3_np=F3_np, h3_np=h3_np,
        good_star=good_star, geom_all=geom_all,
        use_chrom=use_chrom, chrom_ctx=chrom_ctx, P0_np=P0_np,
    )


def fit_rung2_nonaffine_exposure(
    exp: ExposureData,
    cfg: Optional[Rung2NonAffineConfig] = None,
) -> dict:
    """Fit standalone zero-PSFEx non-affine 40-CCD JAX pixel PSF on one exposure."""
    if cfg is None:
        cfg = Rung2NonAffineConfig()
    t0 = time.time()

    tr_base = (~exp.reserve) & exp.acc & (exp.mag > cfg.mag_min) & (exp.mag < cfg.mag_max) & (exp.snr > cfg.snr_min)
    te_idx = np.flatnonzero(exp.reserve)
    N = exp.n_stars

    exp, pre = without_leftover_sky(exp, cfg, tr_base, _return_pre=True)
    s1 = fit_rung2_stage1(exp, cfg, tr_base, pre=pre)
    L_glob_40 = s1["L_glob_40"]
    s0_s1 = s1["s0_s1"]
    n_mod, N_pad = s1["n_mod"], s1["N_pad"]

    st2 = prepare_stage2_inputs(exp, s1, cfg, tr_base)
    tr_idx = np.flatnonzero(st2["good_star"])
    geom_all = st2["geom_all"]
    geom_tr_raw = {k: v[tr_idx] for k, v in geom_all.items()}
    use_chrom, chrom_ctx = st2["use_chrom"], st2["chrom_ctx"]

    s2 = solve_stage2_fisher_gp(
        geom_tr_raw=geom_tr_raw,
        geom_te_raw=geom_all,
        F3_tr=st2["F3_np"][tr_idx],
        h3_tr=st2["h3_np"][tr_idx],
        base_theta_tr=st2["base_theta"][tr_idx],
        chi2_tr=st2["chi2_np"][tr_idx],
        mag_tr=exp.mag[tr_idx],
        cov_idx=te_idx,
        kernel=cfg.kernel,
        shape_floor=cfg.shape_floor,
        size_floor=cfg.size_floor,
        n_irls=cfg.n_irls,
        huber_z=cfg.huber_z,
        use_brighter_fatter=cfg.use_brighter_fatter,
        chrom_shift_tr=chrom_ctx["shift"][tr_idx] if use_chrom else None,
        eb_max_stars=cfg.eb_max_stars,
        single_tr=exp.single[tr_idx],
        added_size_offset_bins=cfg.added_size_offset_bins,
    )

    pred_tot_3 = s2["pred_mean"]
    bf_slopes_3 = s2["bf_slopes_3"]
    rob_w_tr = s2["rob_w_tr"]
    base_theta_np = st2["base_theta"]

    x_bf_all = flux_linear_bf_coord(exp.mag)
    delta_3 = pred_tot_3 - base_theta_np
    if cfg.use_brighter_fatter:
        x_eval = x_bf_all if cfg.eval_bf_at_star_flux else np.full_like(x_bf_all, BF_X_FAINT)
        delta_3 = delta_3 + x_eval[:, None] * bf_slopes_3[None, :]
    if use_chrom:
        delta_3 = delta_3 + chrom_ctx["shift"]

    ccd_deriv3_40 = jax.vmap(model_basis_derivatives)(L_glob_40[:, 0])
    delta_3_pad = np.zeros((N_pad, 3), dtype=np.float64)
    delta_3_pad[:N] = delta_3
    pred_native_pad = render_stage2_with_mats(
        L_glob_40, ccd_deriv3_40, s1["ccd_j"], s1["psi_j"],
        jnp.asarray(delta_3_pad), s1["kx_all"], s1["ky_all"],
    )
    pred_native_fp = np.asarray(pred_native_pad)[:N]

    bf_2d_ortho = np.zeros((n_mod, n_mod), dtype=np.float64)
    if cfg.use_brighter_fatter and cfg.bf_2d_stage1:
        if cfg.eval_bf_at_star_flux:
            pred_star_pad = pred_native_pad
        else:
            d3_star = pred_tot_3 - base_theta_np + x_bf_all[:, None] * bf_slopes_3[None, :]
            if use_chrom:
                d3_star = d3_star + chrom_ctx["shift"]
            d3_star_pad = np.zeros((N_pad, 3), dtype=np.float64)
            d3_star_pad[:N] = d3_star
            pred_star_pad = render_stage2_with_mats(
                L_glob_40, ccd_deriv3_40, s1["ccd_j"], s1["psi_j"],
                jnp.asarray(d3_star_pad), s1["kx_all"], s1["ky_all"],
            )
        bf_2d_ortho, x_bar = fit_2d_bf_stamp_stage1(
            exp, s1, pred_star_pad, st2["f_hat"], st2["var"], st2["f_np"], tr_idx, rob_w_tr, cfg
        )
        bf_nat_fp = np.asarray(
            render_single_stamp_with_mats(jnp.asarray(bf_2d_ortho), s1["kx_all"], s1["ky_all"])
        )[:N]
        x_eval = x_bf_all if cfg.eval_bf_at_star_flux else np.full_like(x_bf_all, BF_X_FAINT)
        pred_native_fp = pred_native_fp + (x_eval - x_bar)[:, None, None] * bf_nat_fp

    r_diag = np.diagonal(s2["R_blocks"], axis1=1, axis2=2)
    star_table = dict(
        CCD_NB=exp.ccd[tr_idx], X=exp.pos_ccd[tr_idx, 0], Y=exp.pos_ccd[tr_idx, 1],
        **{f"Y_{k}": v for k, v in zip(("G1", "G2", "T"), s2["y_tr"].T)},
        **{f"N_{k}": v for k, v in zip(("G1", "G2", "T"), r_diag.T)},
    )
    star_meta = star_fit.make_kernel_meta(
        kernel=cfg.kernel, p_shape=s2["hyper"]["p_shape"], p_size=s2["hyper"]["p_size"],
        has_reserve=bool(np.any(exp.reserve)), n_stars=len(tr_idx),
    )

    t_tot = time.time() - t0
    diag = dict(s1["stage1_diag"], t_tot=round(t_tot, 3), r_ap=round(st2["r_ap"], 2))
    return dict(
        pred_native_fp=pred_native_fp,
        stage1_native_fp=np.asarray(s0_s1)[:N],
        L_glob_40=np.asarray(L_glob_40),
        P0_mod=st2["P0_np"],
        ccd_deriv3_40=np.asarray(ccd_deriv3_40),
        pred_theta_cov=s2["pred_cov"],
        star_fit=(star_table, star_meta),
        loo_resid=s2["loo_resid"],
        loo_psf_cov=s2["loo_psf_cov"],
        train_idx=tr_idx,
        reserve_idx=te_idx,
        bf_slopes_3=bf_slopes_3,
        added_size_offsets=s2["added_size_offsets"],
        clean_vignets=exp.vignets,
        bf_2d_ortho=bf_2d_ortho,
        eb_noise=s2["eb_noise"],
        hyper=dict(shape=s2["hyper"]["shape"], size=s2["hyper"]["size"]),
        stage1_diag=diag,
        seconds=round(t_tot, 3),
    )


def mag_calibrated_chi2_pass(
    mag: np.ndarray, chi2_pix: np.ndarray, ref_gold_mask: np.ndarray
) -> np.ndarray:
    """Scale the pixel chi2 threshold by the distribution of golden stars at each magnitude."""
    edges = np.array([17.0, 18.0, 18.5, 19.0, 19.5, 20.5, 21.5, 22.5, 23.5])
    xc = 0.5 * (edges[:-1] + edges[1:])
    cut_pts = []
    xc_pts = []
    for a, b, c in zip(edges[:-1], edges[1:], xc):
        m = (
            ref_gold_mask
            & (mag >= a)
            & (mag < b)
            & np.isfinite(chi2_pix)
            & (chi2_pix > 0.0)
        )
        if int(np.sum(m)) >= 10:
            med = float(np.median(chi2_pix[m]))
            mad = max(1.4826 * float(np.median(np.abs(chi2_pix[m] - med))), 0.15 * med)
            cut_pts.append(max(1.8 * med, med + 4.0 * mad))
            xc_pts.append(c)
    if len(cut_pts) < 2:
        return chi2_pix < 2.2
    thresh = np.interp(mag, xc_pts, cut_pts)
    return chi2_pix <= thresh


def cap_stars_per_ccd_golden_first(
    eid: int,
    ccd: np.ndarray,
    keep_mask: np.ndarray,
    gold_mask: np.ndarray,
    max_per_ccd: int,
) -> np.ndarray:
    """Cap selected training stars to at most ``max_per_ccd`` per CCD, keeping golden stars first."""
    if max_per_ccd <= 0:
        return keep_mask.copy()
    out = np.zeros(len(ccd), dtype=bool)
    for c in np.unique(ccd[keep_mask]):
        mc = (ccd == c) & keep_mask
        g_idx = np.flatnonzero(mc & gold_mask)
        a_idx = np.flatnonzero(mc & (~gold_mask))
        if len(g_idx) > max_per_ccd:
            rng = np.random.RandomState((int(eid) * 100 + int(c)) % (2**32))
            g_idx = np.sort(rng.choice(g_idx, size=max_per_ccd, replace=False))
        rem = max(0, max_per_ccd - len(g_idx))
        if len(a_idx) > rem:
            if rem > 0:
                rng = np.random.RandomState((int(eid) * 100 + int(c) + 2000) % (2**32))
                a_idx = np.sort(rng.choice(a_idx, size=rem, replace=False))
            else:
                a_idx = np.array([], dtype=int)
        out[g_idx] = True
        out[a_idx] = True
    return out


def select_stars_against_golden_psf(
    exp: ExposureData,
    cfg: Rung2NonAffineConfig,
    train_gold_mask: np.ndarray,
    cand_mask: np.ndarray,
) -> tuple[np.ndarray, frozenset[int]]:
    """Fit a first PSF to isolated golden stars alone, vet candidates against it in
    size, ellipticity, and pixel residual, and cap training stars golden-first.

    CCDs with fewer than ``cfg.min_golden_per_ccd`` isolated golden training stars
    fall back to single-pass selection (``18 < r < 22.5``, capped golden-first) and
    are returned in ``fallback_ccds``. Held-out reserve stars never enter this fit
    or its cuts.
    """
    gold_tr = train_gold_mask & (~exp.reserve)
    cand_tr = cand_mask & (~exp.reserve) & (~gold_tr)
    active_ccds = np.unique(exp.ccd[gold_tr | cand_tr])
    n_gold_ccd = np.bincount(exp.ccd[gold_tr], minlength=cfg.camera.n_ccds)
    fallback_ccds = frozenset(
        int(c) for c in active_ccds if int(n_gold_ccd[int(c)]) < cfg.min_golden_per_ccd
    )
    if int(np.sum(gold_tr)) < 20 or not np.any(cand_tr):
        all_fb = frozenset(int(c) for c in active_ccds)
        fb_mask = gold_tr | (cand_tr & (exp.mag > cfg.mag_min) & (exp.mag < 22.5))
        return (
            cap_stars_per_ccd_golden_first(
                exp.eid, exp.ccd, fb_mask, gold_tr, cfg.max_stars_per_ccd
            ),
            all_fb,
        )

    keep = gold_tr | cand_tr
    idx_keep = np.flatnonzero(keep)
    is_gold_sub = gold_tr[idx_keep]

    sub1 = exp.slice(keep)
    sub1.reserve = ~is_gold_sub
    sub1.single = np.ones(sub1.n_stars, dtype=bool)
    sub1.acc = np.ones(sub1.n_stars, dtype=bool)

    cfg_p1 = replace(
        cfg,
        mag_max=22.5,
        added_size_offset_bins=None,
        two_pass_selection=False,
    )
    r_p1 = fit_rung2_nonaffine_exposure(sub1, cfg_p1)

    n_sub = sub1.n_stars
    pred = r_p1["pred_native_fp"]
    clean_vig = r_p1["clean_vignets"]
    pred_j = jnp.asarray(pred, dtype=jnp.float64)
    vig_j = jnp.asarray(clean_vig, dtype=jnp.float64)
    msk_j = jnp.asarray(sub1.masks)
    sky_var_j = jnp.asarray(sub1.sky_std**2, dtype=jnp.float64)
    inv_gain_j = jnp.asarray(1.0 / np.maximum(sub1.gain, 1e-6), dtype=jnp.float64)
    off_j = jnp.asarray(sub1.offsets_fp, dtype=jnp.float64)

    f_hat, var, _ = flux_and_smooth_var_jax(vig_j, msk_j, pred_j, sky_var_j, inv_gain_j)
    r_ap = float(r_p1["stage1_diag"]["r_ap"])
    F3_j, h3_j = schur_fisher_core3_padded(vig_j, msk_j, pred_j, f_hat, var, off_j, r_ap)
    F3_np, h3_np = np.asarray(F3_j)[:n_sub], np.asarray(h3_j)[:n_sub]
    F3_inv, f3_spd = safe_batch_inv(F3_np, min_eig=1e-4)
    theta3 = np.einsum("nij,nj->ni", F3_inv, h3_np)

    f_np = np.asarray(f_hat)[:n_sub]
    var_np = np.asarray(var)[:n_sub]
    ny, nx = clean_vig.shape[1:]
    yy, xx = np.mgrid[:ny, :nx]
    core = ((xx - nx // 2) ** 2 + (yy - ny // 2) ** 2) <= (r_ap**2)
    model = f_np[:, None, None] * pred
    var_eff = var_np + (0.0035 * np.maximum(model, 0.0)) ** 2
    cmask = sub1.masks & core[None, :, :]
    ncore = np.maximum(cmask.sum(axis=(1, 2)), 1)
    chi2_pix = (
        np.where(cmask, (clean_vig - model) ** 2 / np.maximum(var_eff, 1e-12), 0.0).sum(
            axis=(1, 2)
        )
        / ncore
    )

    psf_cov = np.zeros((n_sub, 3, 3), dtype=np.float64)
    psf_cov[r_p1["reserve_idx"]] = r_p1["pred_theta_cov"]
    psf_cov[r_p1["train_idx"]] = r_p1["loo_psf_cov"]
    floor_cov = np.diag([cfg.shape_floor**2, cfg.shape_floor**2, cfg.size_floor**2])
    tot_cov = F3_inv + psf_cov + floor_cov[None, :, :]

    z_t = theta3[:, 2] / np.sqrt(np.maximum(tot_cov[:, 2, 2], 1e-12))
    cov_e = tot_cov[:, :2, :2]
    det_e = np.maximum(cov_e[:, 0, 0] * cov_e[:, 1, 1] - cov_e[:, 0, 1] ** 2, 1e-18)
    chi2_e = (
        theta3[:, 0] ** 2 * (cov_e[:, 1, 1] / det_e)
        + theta3[:, 1] ** 2 * (cov_e[:, 0, 0] / det_e)
        - 2.0 * theta3[:, 0] * theta3[:, 1] * (cov_e[:, 0, 1] / det_e)
    )
    ok = (
        f3_spd
        & np.isfinite(z_t)
        & np.isfinite(chi2_e)
        & np.isfinite(chi2_pix)
        & (f_np > 100.0)
    )
    ref_gold_sub = np.zeros(n_sub, dtype=bool)
    ref_gold_sub[r_p1["train_idx"]] = True
    c2_ok = mag_calibrated_chi2_pass(sub1.mag, chi2_pix, ref_gold_sub)
    snr_ok = np.where(is_gold_sub, sub1.snr > cfg.snr_min, sub1.snr >= cfg.added_snr_min)
    mag_ok = np.where(
        is_gold_sub,
        (sub1.mag > cfg.mag_min) & (sub1.mag < 22.5),
        (sub1.mag > cfg.mag_min) & (sub1.mag < cfg.mag_max),
    )
    step_b_sub = (
        ok
        & c2_ok
        & (np.abs(z_t) < 3.0)
        & (np.abs(theta3[:, 2]) < 0.12)
        & (chi2_e < 11.83)
        & snr_ok
        & mag_ok
    )

    selected = np.zeros(exp.n_stars, dtype=bool)
    selected[idx_keep[step_b_sub]] = True
    if fallback_ccds:
        in_fb = np.isin(exp.ccd, list(fallback_ccds))
        fb_keep = in_fb & (gold_tr | (cand_tr & (exp.mag > cfg.mag_min) & (exp.mag < 22.5)))
        selected = np.where(in_fb, fb_keep, selected)
    if int(np.sum(selected & gold_tr)) < 20:
        selected = gold_tr | (cand_tr & (exp.mag > cfg.mag_min) & (exp.mag < 22.5))
        fallback_ccds = frozenset(int(c) for c in active_ccds)
    return (
        cap_stars_per_ccd_golden_first(
            exp.eid, exp.ccd, selected, gold_tr, cfg.max_stars_per_ccd
        ),
        fallback_ccds,
    )
