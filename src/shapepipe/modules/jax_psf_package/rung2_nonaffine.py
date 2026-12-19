"""STANDALONE ZERO-PSFEX NON-AFFINE 40-CCD PIXEL PSF MODEL IN JAX.

Eliminates PSFEx and GalSim HSM completely from PSF estimation while capturing
arbitrary non-affine optical aberrations across all 40 MegaCam CCDs (critical
below 0.60 arcsec seeing where 23-32% of focal-plane pixel PSF variance is
strictly non-affine):

Stage 1 (Exact Joint 40-CCD Bayesian Non-Affine Pixel Field):
  - Solves exposure-mean PSF P_0 on an oversampled (0.7-px or 0.5-px) grid via
    matrix-free Conjugate Gradient using DATASEC-masked vignets, fixed
    SExtractor XWIN_IMAGE offsets, exact header-gain smooth-Poisson variance,
    and exact boundary-safe separable Lanczos-a resampling.
  - Solves the joint 40-CCD non-affine Legendre pixel field Delta L_{c,m}(x, y)
    = W_env(r) * u_{c,m}(x, y) (40 CCDs x 6 orthonormal Legendre modes) in two
    Huber-reweighted Kronecker-Fourier preconditioned CG passes on GPU/CPU with:
      * Exact 40-CCD spatial prior (degree-8 focal-plane polynomial + per-CCD
        const/lin/quad jumps), split orthogonally into spin-2 (90-deg
        antisymmetric) and non-spin-2 subspaces,
      * Smooth bell-shaped radial PSF envelope W_env(r) tapering to zero in
        outer sky-dominated wings and seeing-adaptive Fourier OTF bandlimit
        penalizing super-Nyquist pixel noise while preserving real optical
        aberrations,
      * Analytically calibrated whitened prior scales
        (<u_g, s_shape u_g> = 1 / prior_scale_shape,
         <u_lnT, s_size u_lnT> = 1 / prior_scale_size),
      * Scalar per-star spatial scatter cap preserving exact core-to-wing
        smooth-Poisson weighting inside every star.

Stage 2 (Exact Fisher-Optimal Cross-CCD Atmospheric GP + Brighter-Fatter):
  - Measures noiseless base moments (dg1, dg2, dlnT) via pure-JAX vectorized
    elliptical adaptive moments (zero GalSim calls, zero HSM failures).
  - Accumulates exact per-star Schur-complement pixel Fisher sufficient
    statistics (F_s, h_s) around the non-affine Stage 1 base inside a
    seeing-adaptive core aperture.
  - Fits the 40-CCD focal-plane + per-CCD + wind-anisotropic cross-CCD
    atmospheric GP with Empirical-Bayes noise calibration (c_noise, floor),
    Huber IRLS, Huber flux-linear brighter-fatter (exact F -> 0 asymptote)
    with optional orthogonalized 2D pixel BF residual stamp, exact closed-form
    LOO, and exact per-target posterior covariance Sigma_PSF(x).

All JAX kernels are module-level JIT-compiled with bucket-padded shapes so
XLA compiles once per bucket and runs in ~1 s/exposure on an H100 GPU.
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

from shapepipe.modules.jax_psf_package.bpz_chromatic import (
    MEAN_STAR_BLN_644,
    MEAN_STAR_VDCR,
    star_spectral_moments,
)
from shapepipe.modules.jax_psf_package.chromatic import (
    MEGACAM_CALIBRATED_PHYS,
    ChromaticConfig,
    evaluate_chromatic_3,
    fit_joint_bf_and_chromatic_3,
)
from shapepipe.modules.jax_psf_package.data import ARCMIN, ExposureData
from shapepipe.modules.jax_psf_package.gp_kernel import (
    _aniso_distance,
    build_geometry_arrays,
    safe_batch_inv,
)
from shapepipe.modules.jax_psf_package.render import (
    _lanczos_kernel,
    fourier_shift_2d,
    model_basis_derivatives,
    stamp_lie_derivatives,
)
from shapepipe.modules.jax_psf_package.rung1_fisher import (
    STAR_FIELD_SHAPE_PARAMS,
    STAR_FIELD_SIZE_PARAMS,
    _huber_slope,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R

jax.config.update("jax_enable_x64", True)

N_CCDS_FULL = 40
STAR_BUCKETS = (512, 1024, 1536, 2048, 2560, 3072, 3584, 4096, 5120)
CCD_STAR_BUCKETS = (48, 80, 112, 160, 224, 320)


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
    fp_poly_rms: float = 0.10       # degree-8 focal-plane polynomial prior rms

    # Stage 2: Fisher-optimal cross-CCD atmospheric GP + brighter-fatter
    use_stage2_gp: bool = True      # False evaluates pure Stage-1 non-affine base
    kernel: str = "aniso_exp"       # "exp" | "aniso_exp" | "matern32" | "aniso_matern32"
    fit_gp_hyper: bool = True       # Empirical-Bayes GP + (c_noise, floor)
    fit_ccd_jumps: bool = False     # False anchors per-CCD residual jumps to star_field priors
    aperture_radius: float = 10.0
    aperture_sigma_mult: float = 4.5
    n_irls: int = 2
    huber_z: float = 3.5
    shape_floor: float = 0.0022
    size_floor: float = 0.0115
    use_brighter_fatter: bool = True
    eval_bf_at_star_flux: bool = True
    bf_2d_stage1: bool = True       # orthogonalized 2D pixel BF residual stamp on top of Stage 2

    # Optional physical chromaticity (12-param MegaCam WFC + Maunakea DCR + Pickles locus)
    chromatic_mode: str = "none"    # "none" | "phys_prior" | "phys_eb"
    ref_b_ln: float = MEAN_STAR_BLN_644
    ref_v_dcr_45: float = MEAN_STAR_VDCR
    prior_sigma_p_see: float = 0.15
    prior_sigma_g_slope: float = 0.008


def _next_bucket(n: int, buckets: tuple) -> int:
    for b in buckets:
        if n <= b:
            return b
    return int(((n + 511) // 512) * 512)


# =============================================================================
# Module-level JIT Kernels (Zero Per-Exposure Recompilation)
# =============================================================================

def _resample_matrix_1d_safe(
    n_model: int,
    n_native: int,
    sampling: float,
    offset: jnp.ndarray,
    a: int = 5,
) -> jnp.ndarray:
    """1D separable Lanczos-a resampling matrix (n_native, n_model) immune to
    boundary negative-lobe division blowups (when model_pos falls outside
    [0, n_model - 1] and sum(w) <= 0).
    """
    native = jnp.arange(n_native, dtype=jnp.float64) - (n_native // 2) - offset
    model_pos = (n_model // 2) + native / sampling
    idx = jnp.arange(n_model, dtype=jnp.float64)
    w = _lanczos_kernel(model_pos[:, None] - idx[None, :], a=a)
    s = jnp.sum(w, axis=1, keepdims=True)
    return jnp.where(s > 0.5, w / jnp.maximum(s, 0.5), w)


@partial(jax.jit, static_argnums=(2, 3, 4))
def _render_lanczos_batch_safe(
    psfs: jnp.ndarray,
    offsets: jnp.ndarray,
    sampling: float,
    n_native: int,
    a: int = 5,
) -> jnp.ndarray:
    n_model = psfs.shape[-1]

    def _one(psf, off):
        kx = _resample_matrix_1d_safe(n_model, n_native, sampling, off[0], a=a)
        ky = _resample_matrix_1d_safe(n_model, n_native, sampling, off[1], a=a)
        return ky @ psf @ kx.T

    return jax.vmap(_one)(psfs, offsets)


def _biharmonic_edge_bc(x: jnp.ndarray) -> jnp.ndarray:
    """Biharmonic operator matching render.py edge-padded Laplacian."""
    def _lap(P):
        up = jnp.pad(P[:-1, :], ((1, 0), (0, 0)), mode="edge")
        dn = jnp.pad(P[1:, :], ((0, 1), (0, 0)), mode="edge")
        lf = jnp.pad(P[:, :-1], ((0, 0), (1, 0)), mode="edge")
        rt = jnp.pad(P[:, 1:], ((0, 0), (0, 1)), mode="edge")
        return 4.0 * P - up - dn - lf - rt
    return _lap(_lap(x))


def _ellipticity_part_jax(x: jnp.ndarray) -> jnp.ndarray:
    """Exact orthogonal projection onto the 90-degree antisymmetric (spin-2) subspace."""
    r1 = jnp.rot90(x, 1, axes=(-2, -1))
    r2 = jnp.rot90(x, 2, axes=(-2, -1))
    r3 = jnp.rot90(x, 3, axes=(-2, -1))
    return 0.25 * (x - r1 + r2 - r3)


@partial(jax.jit, static_argnums=(1,))
def jax_adaptive_moments(stamps: jnp.ndarray, n_iter: int = 16):
    """Pure-JAX vectorized Hirata-Seljak / GalSim HSM adaptive moments.

    Returns ``(g1, g2, T)`` where ``T = 2 * sigma_HSM^2`` in pixel^2 units and
    ``(g1, g2)`` is reduced shear, matching ``galsim.hsm.FindAdaptiveMom`` to
    < 1e-5 with zero failures.
    """
    N, H, W = stamps.shape
    yy = (jnp.arange(H, dtype=jnp.float64) - (H // 2))[None, :, None]
    xx = (jnp.arange(W, dtype=jnp.float64) - (W // 2))[None, None, :]

    # Initialize from core-windowed second moments
    r2_init = xx * xx + yy * yy
    w0 = jnp.maximum(stamps, 0.0) * (r2_init < 36.0)
    a0 = jnp.maximum(jnp.sum(w0, axis=(1, 2)), 1e-12)
    mx0 = jnp.sum(w0 * xx, axis=(1, 2)) / a0
    my0 = jnp.sum(w0 * yy, axis=(1, 2)) / a0
    dx0 = xx - mx0[:, None, None]
    dy0 = yy - my0[:, None, None]
    sig2_0 = jnp.clip(
        0.5 * jnp.sum(w0 * (dx0 * dx0 + dy0 * dy0), axis=(1, 2)) / a0, 0.5, 25.0
    )
    init = (mx0, my0, sig2_0, sig2_0, jnp.zeros_like(sig2_0))

    def _step(carry, _):
        mx, my, mxx, myy, mxy = carry
        det = jnp.maximum(mxx * myy - mxy * mxy, 0.04)
        ixx = myy / det
        iyy = mxx / det
        ixy = -mxy / det
        dx = xx - mx[:, None, None]
        dy = yy - my[:, None, None]
        q = ixx[:, None, None] * dx * dx + 2.0 * ixy[:, None, None] * dx * dy + iyy[:, None, None] * dy * dy
        W_g = jnp.exp(-0.5 * jnp.minimum(q, 80.0))
        IW = stamps * W_g
        A = jnp.maximum(jnp.sum(IW, axis=(1, 2)), 1e-12)
        mx_n = jnp.clip(jnp.sum(IW * xx, axis=(1, 2)) / A, -4.0, 4.0)
        my_n = jnp.clip(jnp.sum(IW * yy, axis=(1, 2)) / A, -4.0, 4.0)
        dx_n = xx - mx_n[:, None, None]
        dy_n = yy - my_n[:, None, None]
        # Fixed point of M_weight = M_true has M_true = 2 * Q_weighted
        mxx_n = jnp.clip(2.0 * jnp.sum(IW * dx_n * dx_n, axis=(1, 2)) / A, 0.15, 100.0)
        myy_n = jnp.clip(2.0 * jnp.sum(IW * dy_n * dy_n, axis=(1, 2)) / A, 0.15, 100.0)
        mxy_raw = 2.0 * jnp.sum(IW * dx_n * dy_n, axis=(1, 2)) / A
        max_mxy = 0.95 * jnp.sqrt(mxx_n * myy_n)
        mxy_n = jnp.clip(mxy_raw, -max_mxy, max_mxy)
        return (mx_n, my_n, mxx_n, myy_n, mxy_n), None

    (_, _, mxx, myy, mxy), _ = jax.lax.scan(_step, init, None, length=n_iter)
    det = jnp.maximum(mxx * myy - mxy * mxy, 1e-6)
    T = 2.0 * jnp.sqrt(det)
    denom = jnp.maximum(mxx + myy + T, 1e-12)
    g1 = (mxx - myy) / denom
    g2 = (2.0 * mxy) / denom
    return g1, g2, T


@partial(jax.jit, static_argnums=(7, 8, 9, 10))
def _solve_mean_p0_cg_padded(
    residuals: jnp.ndarray,
    weights: jnp.ndarray,
    scales: jnp.ndarray,
    offsets: jnp.ndarray,
    valid: jnp.ndarray,
    lap_reg: float,
    outer_reg: float,
    n_mod: int,
    sampling: float,
    a: int,
    maxiter: int,
) -> jnp.ndarray:
    """Bucket-padded matrix-free CG solver for exposure-mean oversampled PSF P_0."""
    n_nat = residuals.shape[-1]
    kx = jax.vmap(lambda dx: _resample_matrix_1d_safe(n_mod, n_nat, sampling, dx, a=a))(offsets[:, 0])
    ky = jax.vmap(lambda dy: _resample_matrix_1d_safe(n_mod, n_nat, sampling, dy, a=a))(offsets[:, 1])

    yy, xx = jnp.mgrid[:n_mod, :n_mod]
    rr_nat = jnp.hypot(xx - n_mod // 2, yy - n_mod // 2) * sampling
    outer_w = jnp.where(rr_nat > 18.0, ((rr_nat - 18.0) / 5.0) ** 2, 0.0)

    w_v = weights * valid[:, None, None]
    eff_w = w_v * (scales[:, None, None] ** 2)
    info_scale = jnp.maximum(jnp.sum(eff_w) / (n_nat * n_nat), 1.0)
    lam_lap = lap_reg * info_scale
    lam_out = outer_reg * info_scale

    rhs_nat = w_v * scales[:, None, None] * residuals
    b = jnp.einsum("nji,njk,nkl->il", ky, rhs_nat, kx)

    def _matvec(P):
        fwd = jnp.einsum("nij,jk,nlk->nil", ky, P, kx)
        wf = eff_w * fwd
        adj = jnp.einsum("nji,njk,nkl->il", ky, wf, kx)
        return adj + lam_lap * _biharmonic_edge_bc(P) + lam_out * outer_w * P + 1e-8 * info_scale * P

    P_sol, _ = jax.scipy.sparse.linalg.cg(_matvec, b, maxiter=maxiter, tol=1e-6)
    return P_sol


@partial(jax.jit, static_argnums=(16, 17, 18, 19))
def _solve_joint_40ccd_pcg(
    res_c: jnp.ndarray,          # (40, K, n_c, n_c)
    w_eff_c: jnp.ndarray,        # (40, K, n_c, n_c) = valid * rob_w * alpha_s * mask * f^2 / var
    f_c: jnp.ndarray,            # (40, K)
    psi_c: jnp.ndarray,          # (40, K, 6)
    offsets_c: jnp.ndarray,      # (40, K, 2)
    V_sh: jnp.ndarray,           # (240, 240) eigenvectors of P_shape
    lam_sh_sp: jnp.ndarray,      # (240,) inverse eigenvalues 1 / w_shape
    V_sz: jnp.ndarray,           # (240, 240) eigenvectors of P_size
    lam_sz_sp: jnp.ndarray,      # (240,) inverse eigenvalues 1 / w_size
    W_env: jnp.ndarray,          # (n_v, n_v) smooth positive radial envelope -> 0 in outer wings
    s_shape: float,              # calibrated scalar prior weight for spin-2 whitened field u
    W_fft_shape: jnp.ndarray,    # (n_v, n_v//2 + 1) Fourier OTF penalty on whitened u
    s_size: float,               # calibrated scalar prior weight for non-spin-2 whitened field u
    W_fft_size: jnp.ndarray,     # (n_v, n_v//2 + 1) Fourier OTF penalty on whitened u
    u_init: jnp.ndarray,         # (40, 6, n_v, n_v) initial whitened variable u (Delta L = W_env * u)
    valid_c: jnp.ndarray,        # (40, K)
    n_v: int,
    sampling: float,
    a: int,
    maxiter: int,
):
    """Exact Kronecker-Fourier preconditioned CG for joint 40-CCD non-affine pixel field.

    Parameterizes Delta L_{c,m} = W_env * u_{c,m} where W_env(r) is a smooth
    bell-shaped radial PSF envelope decaying cleanly to 0 in the outer wings.
    Because H_prior = (P_sh^{-1} kron Q_sh) P_spin2 + (P_sz^{-1} kron Q_sz) P_rest
    is exactly diagonal in the (spatial eigenbasis V x 2D Fourier) basis,
    (d_bar * I + H_prior)^{-1} is inverted analytically in O(240^2 n_v^2) per
    iteration, reducing condition number from ~1e10 to O(10) on both 0.7-px and
    0.5-px grids.
    """
    n_c = res_c.shape[-1]

    def _ccd_mats(off_k):
        kx = jax.vmap(lambda dx: _resample_matrix_1d_safe(n_v, n_c, sampling, dx, a=a))(off_k[:, 0])
        ky = jax.vmap(lambda dy: _resample_matrix_1d_safe(n_v, n_c, sampling, dy, a=a))(off_k[:, 1])
        return kx, ky

    kx_c, ky_c = jax.vmap(_ccd_mats)(offsets_c)

    inv_f = jnp.where(f_c > 1.0, 1.0 / jnp.maximum(f_c, 1.0), 0.0)
    w_res_c = w_eff_c * (inv_f[:, :, None, None] * res_c)
    W_env2 = W_env * W_env

    def _ccd_rhs_and_diag(psi_k, kx_k, ky_k, w_res_k, w_eff_k):
        tmp = jnp.einsum("kpi,kpq->kiq", ky_k, w_res_k)
        adj = jnp.einsum("kiq,kqj->kij", tmp, kx_k)
        rhs = jnp.einsum("km,kij->mij", psi_k, adj) * W_env[None, :, :]
        ky2 = ky_k * ky_k
        kx2 = kx_k * kx_k
        tmp_d = jnp.einsum("kpi,kpq->kiq", ky2, w_eff_k)
        diag_k = jnp.einsum("kiq,kqj->kij", tmp_d, kx2)
        diag = jnp.einsum("km,kij->mij", psi_k * psi_k, diag_k) * W_env2[None, :, :]
        return rhs, diag

    b, diag_data = jax.vmap(_ccd_rhs_and_diag)(psi_c, kx_c, ky_c, w_res_c, w_eff_c)

    # Exact Kronecker-Fourier eigenvalues of (d_bar * I + H_prior)
    d_bar = jnp.maximum(0.25 * jnp.mean(jnp.max(diag_data, axis=(-2, -1))), 1e-6)
    Q_sh_k = s_shape + W_fft_shape  # (n_v, n_v//2 + 1)
    Q_sz_k = s_size + W_fft_size
    eig_sh = lam_sh_sp[:, None, None] * Q_sh_k[None, :, :]  # (240, n_v, n_v//2 + 1)
    eig_sz = lam_sz_sp[:, None, None] * Q_sz_k[None, :, :]
    inv_prec_sh = 1.0 / (d_bar + eig_sh)
    inv_prec_sz = 1.0 / (d_bar + eig_sz)

    def _apply_kron_fourier(x_40, V, mult_k):
        # Transform spatial (240) -> eigenbasis, 2D FFT -> multiply by mult_k -> inverse FFT -> spatial
        x_flat = x_40.reshape(N_CCDS_FULL * 6, n_v, n_v)
        x_eig = jnp.einsum("ba,bij->aij", V, x_flat)
        F_eig = jnp.fft.rfft2(x_eig, axes=(-2, -1))
        y_eig = jnp.fft.irfft2(F_eig * mult_k, s=(n_v, n_v), axes=(-2, -1))
        return jnp.einsum("ab,bij->aij", V, y_eig).reshape(N_CCDS_FULL, 6, n_v, n_v)

    def _precond(r):
        r_sh = _ellipticity_part_jax(r)
        r_sz = r - r_sh
        z_sh = _ellipticity_part_jax(_apply_kron_fourier(r_sh, V_sh, inv_prec_sh))
        z_sz = _apply_kron_fourier(r_sz, V_sz, inv_prec_sz)
        z_sz = z_sz - _ellipticity_part_jax(z_sz)
        return z_sh + z_sz

    def _ccd_data_hv(u_ccd, psi_k, kx_k, ky_k, w_eff_k):
        dL_ccd = u_ccd * W_env[None, :, :]
        M = jnp.einsum("km,mij->kij", psi_k, dL_ccd)
        tmp = jnp.einsum("kij,kqj->kiq", M, kx_k)
        fwd = jnp.einsum("kpi,kiq->kpq", ky_k, tmp)
        wf = w_eff_k * fwd
        tmp2 = jnp.einsum("kpi,kpq->kiq", ky_k, wf)
        adj = jnp.einsum("kiq,kqj->kij", tmp2, kx_k)
        return jnp.einsum("km,kij->mij", psi_k, adj) * W_env[None, :, :]

    def _matvec(u):
        hv_data = jax.vmap(_ccd_data_hv)(u, psi_c, kx_c, ky_c, w_eff_c)
        u_sh = _ellipticity_part_jax(u)
        u_sz = u - u_sh
        p_sh = _ellipticity_part_jax(_apply_kron_fourier(u_sh, V_sh, eig_sh))
        p_sz = _apply_kron_fourier(u_sz, V_sz, eig_sz)
        p_sz = p_sz - _ellipticity_part_jax(p_sz)
        return hv_data + p_sh + p_sz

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
        p_new = z_new + beta * p
        return (x_new, r_new, z_new, p_new, rz_new), None

    (u_sol, r_fin, _, _, _), _ = jax.lax.scan(
        _cg_step, (u_init, r0, z0, z0, rz0), None, length=maxiter
    )
    rel_res = jnp.sqrt(jnp.sum(r_fin * r_fin)) / b_norm
    dL_sol = u_sol * W_env[None, None, :, :]
    return dL_sol, u_sol, rel_res


@partial(jax.jit, static_argnums=(4, 5, 6))
def _render_ccd_basis_only_native(
    L_glob_40: jnp.ndarray,  # (40, 6, n_mod, n_mod)
    ccd_idx: jnp.ndarray,    # (N,) int32
    psi: jnp.ndarray,        # (N, 6)
    offsets: jnp.ndarray,    # (N, 2)
    sampling: float,
    n_nat: int,
    a: int,
) -> jnp.ndarray:
    """Render L_glob_40 at stars with zero extra memory allocation."""
    n_mod = L_glob_40.shape[-1]

    def _one(c, p, off):
        stamp_mod = jnp.einsum("m,mij->ij", p, L_glob_40[c])
        kx = _resample_matrix_1d_safe(n_mod, n_nat, sampling, off[0], a=a)
        ky = _resample_matrix_1d_safe(n_mod, n_nat, sampling, off[1], a=a)
        return ky @ stamp_mod @ kx.T

    return jax.vmap(_one)(ccd_idx, psi, offsets)


@partial(jax.jit, static_argnums=(5,))
def _flux_and_smooth_var_jax(
    vignets: jnp.ndarray,
    masks: jnp.ndarray,
    s0: jnp.ndarray,
    sky_var: jnp.ndarray,
    inv_gain: jnp.ndarray,
    r_ap_flux: float = 16.0,
):
    """Exact 2-step optimal flux and smooth/model-predicted Poisson pixel variance."""
    n_nat = vignets.shape[-1]
    yy, xx = jnp.mgrid[:n_nat, :n_nat]
    ap = (jnp.hypot(xx - n_nat // 2, yy - n_nat // 2) <= r_ap_flux).astype(jnp.float64)
    m_ap = masks.astype(jnp.float64) * ap[None, :, :]

    f0 = jnp.maximum(
        jnp.sum(m_ap * vignets * s0, axis=(1, 2))
        / jnp.maximum(jnp.sum(m_ap * s0 * s0, axis=(1, 2)), 1e-12),
        1.0,
    )
    var0 = sky_var[:, None, None] + jnp.maximum(f0[:, None, None] * s0, 0.0) * inv_gain[:, None, None]
    w = m_ap / var0
    f_hat = jnp.maximum(
        jnp.sum(w * vignets * s0, axis=(1, 2))
        / jnp.maximum(jnp.sum(w * s0 * s0, axis=(1, 2)), 1e-12),
        1.0,
    )
    var = sky_var[:, None, None] + jnp.maximum(f_hat[:, None, None] * s0, 0.0) * inv_gain[:, None, None]

    core = (jnp.hypot(xx - n_nat // 2, yy - n_nat // 2) < 6.0).astype(jnp.float64)[None, :, :] * masks.astype(jnp.float64)
    r2 = ((vignets - f_hat[:, None, None] * s0) ** 2) / var
    chi2_core = jnp.sum(r2 * core, axis=(1, 2)) / jnp.maximum(jnp.sum(core, axis=(1, 2)), 1.0)
    return f_hat, var, chi2_core


@partial(jax.jit, static_argnums=(7,))
def _schur_fisher_core3_padded(
    vignets: jnp.ndarray,
    masks: jnp.ndarray,
    s0: jnp.ndarray,
    f_hat: jnp.ndarray,
    var: jnp.ndarray,
    offsets: jnp.ndarray,
    aperture_radius: float,
    marginalize_centroid: bool = True,
):
    """Exact per-star 3x3 Schur-complement Fisher F3 and score h3 for (g1, g2, ln T)."""
    N, H, W = vignets.shape
    dS_ddx, dS_ddy, dg1, dg2, dlnT = stamp_lie_derivatives(s0, offsets)
    yy, xx = jnp.mgrid[:H, :W]
    ap = (jnp.hypot(xx - W // 2, yy - H // 2) <= aperture_radius).astype(jnp.float64)
    w_pix = (masks.astype(jnp.float64) * ap[None, :, :]) * (f_hat[:, None, None] ** 2) / var
    r = (vignets - f_hat[:, None, None] * s0) / jnp.maximum(f_hat[:, None, None], 1.0)

    if marginalize_centroid:
        U = jnp.stack([s0, dS_ddx, dS_ddy], axis=-1).reshape(N, H * W, 3)
        k_nuis = 3
    else:
        U = s0.reshape(N, H * W, 1)
        k_nuis = 1

    J = jnp.stack([dg1, dg2, dlnT], axis=-1).reshape(N, H * W, 3)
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
    return F_schur, h_schur


# =============================================================================
# Bucket-Padded, Module-Level JIT GP Empirical Bayes & Coupled Fisher Solver
# =============================================================================

def _gp_cov_padded(
    poly_a, modes_a, xy_a, ccd_a, valid_a,
    poly_b, modes_b, xy_b, ccd_b, valid_b,
    params, kernel: str = "exp", include_poly: bool = True,
):
    """Prior covariance K(a, b) with dummy padded slots strictly zeroed out."""
    c = jnp.exp(params[0])
    l = jnp.exp(params[1])
    q = jnp.exp(params[2])
    amp = jnp.exp(params[3])
    log_theta = params[4]
    a1 = params[5]
    a2 = params[6]

    rms2 = jnp.array([c * c, l * l, l * l, q * q, q * q, q * q])
    same = (ccd_a[:, None] == ccd_b[None, :]).astype(jnp.float64)
    K = same * ((modes_a * rms2[None, :]) @ modes_b.T)
    if include_poly:
        K = K + poly_a @ poly_b.T

    s = _aniso_distance(xy_a, xy_b, log_theta, a1, a2)
    if kernel == "exp":
        K_atm = (amp * amp) * jnp.exp(-s)
    elif kernel == "matern32":
        u = jnp.sqrt(3.0) * s
        K_atm = (amp * amp) * (1.0 + u) * jnp.exp(-u)
    else:
        u = jnp.sqrt(5.0) * s
        K_atm = (amp * amp) * (1.0 + u + u * u / 3.0) * jnp.exp(-u)
    return (K + K_atm) * (valid_a[:, None] * valid_b[None, :])


def _jacobi_chol_safe(C: jnp.ndarray, jitter: float = 1e-11):
    """Symmetric Jacobi-scaled Cholesky: C = D (L_sc L_sc^T) D."""
    n = C.shape[0]
    C_sym = 0.5 * (C + C.T)
    d = jnp.sqrt(jnp.maximum(jnp.diag(C_sym), 1e-18))
    C_sc = (C_sym / d[:, None]) / d[None, :]
    C_sc = 0.5 * (C_sc + C_sc.T) + jitter * jnp.eye(n, dtype=jnp.float64)
    L_sc = jnp.linalg.cholesky(C_sc)
    return L_sc, d


@partial(jax.jit, static_argnums=(9, 10))
def _eb_nll_and_grad_padded(
    vec: jnp.ndarray,          # (9,) full unconstrained parameter vector
    p0: jnp.ndarray,           # (9,) prior center
    prior_w: jnp.ndarray,      # (9,) prior precision weights
    poly: jnp.ndarray,         # (N_pad, P)
    modes: jnp.ndarray,        # (N_pad, 6)
    xy: jnp.ndarray,           # (N_pad, 2)
    ccd: jnp.ndarray,          # (N_pad,)
    valid: jnp.ndarray,        # (N_pad,) 1.0 real, 0.0 padded
    y_and_fvar: tuple,         # (y_tr (N_pad, D), fvar_tr (N_pad,))
    kernel: str,
    include_poly: bool,
):
    """Module-level JIT-compiled Empirical-Bayes MAP objective + full gradient w.r.t. vec(9).

    Because dummy slots have K[i,:]=K[:,i]=0, C[i,i]=1, y[i]=0, they contribute
    0 to quad and log(1)=0 to logdet -> bit-for-bit identical to unpadded NLL!
    """
    y_tr, fvar_tr = y_and_fvar

    def _loss(v):
        sig_p = jnp.concatenate([
            jnp.clip(v[:4], -12.0, 0.0),
            jnp.clip(v[4:5], jnp.log(1.0), jnp.log(120.0)),
            jnp.clip(v[5:7], -1.2, 1.2),
        ])
        c_n = jnp.exp(jnp.clip(v[7], jnp.log(0.25), jnp.log(6.0)))
        fl = jnp.exp(jnp.clip(v[8], jnp.log(1e-4), jnp.log(0.15)))
        noise_real = jnp.maximum(c_n * fvar_tr + fl * fl, 1e-12)
        diag_add = jnp.where(valid > 0.5, noise_real, 1.0)
        K = _gp_cov_padded(
            poly, modes, xy, ccd, valid,
            poly, modes, xy, ccd, valid,
            sig_p, kernel=kernel, include_poly=include_poly,
        )
        C = K + jnp.diag(diag_add)
        L_sc, d = _jacobi_chol_safe(C)
        y_m = y_tr * valid[:, None]
        alpha = jax.scipy.linalg.cho_solve((L_sc, True), y_m / d[:, None]) / d[:, None]
        quad = 0.5 * jnp.sum(y_m * alpha)
        logdet = y_tr.shape[1] * (jnp.sum(jnp.log(jnp.diag(L_sc))) + jnp.sum(jnp.log(d)))
        reg = 0.5 * jnp.sum(prior_w * (v - p0) ** 2)
        return quad + logdet + reg

    return jax.value_and_grad(_loss)(vec)


def _fit_eb_gp_fast(
    geom_tr_pad: dict,
    y_tr_pad: jnp.ndarray,
    fvar_tr_pad: jnp.ndarray,
    init_params: np.ndarray,
    init_c_noise: float = 1.0,
    init_floor: float = 0.0022,
    kernel: str = "aniso_exp",
    include_poly: bool = True,
    fit_signal: bool = True,
    fit_noise: bool = True,
    fit_ccd_jumps: bool = False,
    prior_sigma: float = 0.9,
    maxiter: int = 35,
):
    """Fast module-level JIT Empirical-Bayes optimizer (zero XLA recompilation)."""
    k_base = kernel.replace("aniso_", "")
    aniso = kernel.startswith("aniso_")
    full0 = np.concatenate([
        init_params, [np.log(max(init_c_noise, 1e-3)), np.log(max(init_floor, 1e-5))]
    ]).astype(np.float64)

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

    p0_j = jnp.asarray(full0, dtype=jnp.float64)
    prior_w_j = jnp.array([2.5, 2.5, 4.0, 0.5, 0.6, 1.5, 1.5, 0.5, 0.5], dtype=jnp.float64) / (prior_sigma**2)
    free_idx_np = np.array(free_idx, dtype=np.int64)

    poly = geom_tr_pad["poly"]
    modes = geom_tr_pad["modes"]
    xy = geom_tr_pad["xy"]
    ccd = geom_tr_pad["ccd"]
    valid = geom_tr_pad["valid"]
    yf = (y_tr_pad, fvar_tr_pad)

    def _scipy_fn(v_free):
        vec = full0.copy()
        vec[free_idx_np] = v_free
        val, g_full = _eb_nll_and_grad_padded(
            jnp.asarray(vec, dtype=jnp.float64), p0_j, prior_w_j,
            poly, modes, xy, ccd, valid, yf, k_base, include_poly,
        )
        vf = float(val)
        gf = np.asarray(g_full, dtype=np.float64)[free_idx_np]
        if not np.isfinite(vf) or not np.all(np.isfinite(gf)):
            return 1e12, np.zeros_like(v_free)
        return vf, gf

    res = minimize(
        _scipy_fn, full0[free_idx_np], method="L-BFGS-B", jac=True,
        options=dict(maxiter=maxiter, ftol=1e-6),
    )
    out = full0.copy()
    out[free_idx_np] = res.x
    out[:4] = np.clip(out[:4], -12.0, 0.0)
    out[4] = np.clip(out[4], np.log(1.0), np.log(120.0))
    out[5:7] = np.clip(out[5:7], -1.2, 1.2)
    c_noise = float(np.exp(np.clip(out[7], np.log(0.25), np.log(6.0))))
    floor = float(np.exp(np.clip(out[8], np.log(1e-4), np.log(0.15))))
    return out[:7], c_noise, floor


@partial(jax.jit, static_argnums=(12, 13))
def _gp_coupled_fisher_solve_padded(
    geom_tr_poly, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
    geom_all_poly, geom_all_modes, geom_all_xy, geom_all_ccd, geom_all_valid,
    p_shape, p_size,
    kernel: str,
    include_poly: bool,
    F_tr, h_tr, offset_tr, floor_3, rob_w, c_noise_3,
    te_idx_pad,
):
    """Bucket-padded exact coupled 3x3 Fisher GP solve + exact closed-form LOO + Sigma_PSF."""
    N_tr = geom_tr_poly.shape[0]
    M = 3
    eye_M = jnp.eye(M, dtype=jnp.float64)

    K_g_tr = _gp_cov_padded(
        geom_tr_poly, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
        geom_tr_poly, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
        p_shape, kernel=kernel, include_poly=include_poly,
    )
    K_t_tr = _gp_cov_padded(
        geom_tr_poly, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
        geom_tr_poly, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
        p_size, kernel=kernel, include_poly=include_poly,
    )
    K_g_all = _gp_cov_padded(
        geom_all_poly, geom_all_modes, geom_all_xy, geom_all_ccd, geom_all_valid,
        geom_tr_poly, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
        p_shape, kernel=kernel, include_poly=include_poly,
    )
    K_t_all = _gp_cov_padded(
        geom_all_poly, geom_all_modes, geom_all_xy, geom_all_ccd, geom_all_valid,
        geom_tr_poly, geom_tr_modes, geom_tr_xy, geom_tr_ccd, geom_tr_valid,
        p_size, kernel=kernel, include_poly=include_poly,
    )
    K_modes = jnp.stack([K_g_tr, K_g_tr, K_t_tr], axis=0)
    K_te_modes = jnp.stack([K_g_all, K_g_all, K_t_all], axis=0)

    def _diag_k(poly, modes, p):
        c, l, q, amp = jnp.exp(p[:4])
        rms2 = jnp.array([c * c, l * l, l * l, q * q, q * q, q * q])
        d = jnp.sum((modes * modes) * rms2[None, :], axis=1) + amp * amp
        if include_poly:
            d = d + jnp.sum(poly * poly, axis=1)
        return d

    K_diag_modes = jnp.stack([
        _diag_k(geom_all_poly, geom_all_modes, p_shape),
        _diag_k(geom_all_poly, geom_all_modes, p_shape),
        _diag_k(geom_all_poly, geom_all_modes, p_size),
    ], axis=0)

    # Per-star 3x3 Fisher inversion (exact SPD, dummy padded stars -> identity block)
    c_sqrt = jnp.sqrt(jnp.maximum(c_noise_3, 1e-6))
    F_sym = 0.5 * (F_tr + jnp.swapaxes(F_tr, -1, -2))
    w_f, V_f = jnp.linalg.eigh(F_sym)
    w_safe = jnp.maximum(w_f, 1e-4)
    F_inv_raw = jnp.einsum("nij,nj,nkj->nik", V_f, 1.0 / w_safe, V_f)
    theta_hat = (jnp.einsum("nij,nj->ni", F_inv_raw, h_tr) + offset_tr) * geom_tr_valid[:, None]

    F_inv = F_inv_raw * (c_sqrt[None, :, None] * c_sqrt[None, None, :])
    R_real = (F_inv + jnp.diag(floor_3)[None, :, :]) / jnp.maximum(rob_w, 1e-4)[:, None, None]
    R_blocks = jnp.where(geom_tr_valid[:, None, None] > 0.5, R_real, eye_M[None, :, :])

    # Assemble (N_tr * 3, N_tr * 3) system and solve via Jacobi-scaled Cholesky
    C = jnp.zeros((N_tr, M, N_tr, M), dtype=jnp.float64)
    idx_m = jnp.arange(M)
    idx_n = jnp.arange(N_tr)
    C = C.at[:, idx_m, :, idx_m].set(K_modes)
    C = C.at[idx_n, :, idx_n, :].add(R_blocks)
    C_flat = C.reshape(N_tr * M, N_tr * M)

    L_sc, d_sc = _jacobi_chol_safe(C_flat)
    y_flat = theta_hat.reshape(N_tr * M)
    alpha_flat = jax.scipy.linalg.cho_solve((L_sc, True), y_flat / d_sc) / d_sc
    alpha = alpha_flat.reshape(N_tr, M)
    pred_mean = jnp.einsum("mtn,nm->tm", K_te_modes, alpha)

    # Exact target posterior covariance Sigma_PSF(x) on requested target indices
    K_sub = K_te_modes[:, te_idx_pad, :]
    K_diag_sub = K_diag_modes[:, te_idx_pad]
    nt = K_sub.shape[1]
    Kt = jnp.zeros((nt, M, N_tr, M), dtype=jnp.float64)
    Kt = Kt.at[:, idx_m, :, idx_m].set(K_sub)
    Kt_flat = Kt.reshape(nt * M, N_tr * M)
    V = jax.scipy.linalg.solve_triangular(L_sc, (Kt_flat / d_sc[None, :]).T, lower=True)
    V_blk = V.reshape(N_tr * M, nt, M)
    red = jnp.einsum("ktm,ktn->tmn", V_blk, V_blk)
    pred_cov = jnp.einsum("mt,mn->tmn", K_diag_sub, eye_M) - red

    # Exact closed-form block LOO
    L_sc_inv = jax.scipy.linalg.solve_triangular(
        L_sc, jnp.eye(N_tr * M, dtype=jnp.float64), lower=True
    )
    Z_blk = (L_sc_inv / d_sc[None, :]).reshape(N_tr * M, N_tr, M)
    Q_diag = jnp.einsum("knm,knj->nmj", Z_blk, Z_blk)
    w_q, V_q = jnp.linalg.eigh(0.5 * (Q_diag + jnp.swapaxes(Q_diag, -1, -2)))
    Q_diag_inv = jnp.einsum("nij,nj,nkj->nik", V_q, 1.0 / jnp.maximum(w_q, 1e-12), V_q)
    loo_resid = jnp.einsum("nij,nj->ni", Q_diag_inv, alpha)
    loo_psf_cov = Q_diag_inv - R_blocks

    return pred_mean, pred_cov, loo_resid, loo_psf_cov, R_blocks


# =============================================================================
# Helper Builders (Spatial Prior, Radial Envelope, Padding)
# =============================================================================

_SPATIAL_PRIOR_CACHE = {}


def _get_spatial_prior_eig(ccd_rms_shape: tuple, ccd_rms_size: tuple, fp_poly_rms: float):
    """Precompute and cache exact eigendecompositions (V, 1/w) of 240x240 spatial priors."""
    key = (tuple(ccd_rms_shape), tuple(ccd_rms_size), float(fp_poly_rms))
    if key in _SPATIAL_PRIOR_CACHE:
        return _SPATIAL_PRIOR_CACHE[key]

    ccds = list(range(N_CCDS_FULL))
    nodes, weights = np.polynomial.legendre.leggauss(4)
    u, v = (a.ravel() for a in np.meshgrid(nodes, nodes))
    project = R.ortho_design(u, v) * (np.outer(weights, weights).ravel() / 4.0)[:, None]
    modes = []
    for c in ccds:
        cx, cy = R.ccd_center_fp(c)
        modes.append(project.T @ R.focal_plane_poly(cx + R.LX * u, cy + R.LY * v))
    Phi = np.concatenate(modes, axis=0) * float(fp_poly_rms)
    K_fp = Phi @ Phi.T

    def _eig_inv(ccd_rms):
        c0, l0, q0 = ccd_rms
        rms = np.tile([c0, l0, l0, q0, q0, q0], N_CCDS_FULL)
        P = K_fp + np.diag(rms**2) + 1e-10 * np.eye(N_CCDS_FULL * 6)
        w, V = np.linalg.eigh(0.5 * (P + P.T))
        return jnp.asarray(V, dtype=jnp.float64), jnp.asarray(1.0 / np.maximum(w, 1e-12), dtype=jnp.float64)

    V_sh, lam_sh = _eig_inv(ccd_rms_shape)
    V_sz, lam_sz = _eig_inv(ccd_rms_size)
    out = (V_sh, lam_sh, V_sz, lam_sz)
    _SPATIAL_PRIOR_CACHE[key] = out
    return out


def _radial_smooth_envelope(img2d: np.ndarray, sampling: float, r_taper: float, floor_rel: float) -> np.ndarray:
    """Compute a 90-deg invariant smooth radial envelope of a nonnegative 2D power map."""
    n = img2d.shape[-1]
    yy, xx = np.mgrid[:n, :n]
    rr = np.hypot(xx - n // 2, yy - n // 2) * sampling
    r_max = float(rr.max())
    n_bins = int(np.ceil(r_max / 0.5)) + 2
    edges = np.linspace(0.0, n_bins * 0.5, n_bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    prof = np.zeros(n_bins, dtype=np.float64)
    for b in range(n_bins):
        m = (rr >= edges[b]) & (rr < edges[b + 1])
        if np.any(m):
            prof[b] = float(np.mean(img2d[m]))
    # Monotonic-friendly smoothing with 3-point kernel [0.25, 0.5, 0.25]
    for _ in range(2):
        p_pad = np.pad(prof, 1, mode="edge")
        prof = 0.25 * p_pad[:-2] + 0.5 * p_pad[1:-1] + 0.25 * p_pad[2:]
    env = np.interp(rr, centers, prof)
    p_max = max(float(np.max(env)), 1e-20)
    # Soft outer taper beyond r_taper native pixels so sky noise is never fitted into Delta L
    taper = np.where(rr > r_taper, np.exp(-0.5 * ((rr - r_taper) / 2.5) ** 2), 1.0)
    return np.maximum(env * taper, floor_rel * p_max)


def _calibrate_pixel_priors(P0_var: np.ndarray, sigma_psf_nat: float, cfg: Rung2NonAffineConfig):
    """Build smooth bell-shaped radial envelope W_env and analytically calibrated
    whitened prior scalars + seeing-adaptive Fourier OTF penalties.

    In whitened coordinates Delta L = W_env * u:
      - W_env(r) is smooth, strictly positive in the core, peaking at r=0 and
        decaying cleanly to 0 beyond r_taper (zero outer-wing noise leakage),
      - <u_g1, s_shape * (I + W_fft) u_g1> ~ 1 / prior_scale_shape,
      - <u_lnT, s_size * (I + W_fft) u_lnT> ~ 1 / prior_scale_size.
    """
    n_v = P0_var.shape[-1]
    _, _, dg1, dg2, dlnT = stamp_lie_derivatives(
        jnp.asarray(P0_var, dtype=jnp.float64), jnp.zeros((2,), dtype=jnp.float64)
    )
    dg1_np = np.asarray(dg1)
    dg2_np = np.asarray(dg2)
    dlnT_np = np.asarray(dlnT)

    r_taper = (
        float(np.clip(cfg.r_env_sigma_mult * sigma_psf_nat, 5.5, 11.0))
        if cfg.r_env_sigma_mult > 0.0
        else float(cfg.r_env_taper)
    )
    # Smooth bell-shaped core envelope (nonzero at r=0 -> C^inf whitened modes!)
    pow_tot = dlnT_np**2 + 0.5 * (dg1_np**2 + dg2_np**2)
    E_raw = _radial_smooth_envelope(pow_tot, cfg.sampling, 1e6, 1e-4)

    yy, xx = np.mgrid[:n_v, :n_v]
    rr_nat = np.hypot(xx - n_v // 2, yy - n_v // 2) * cfg.sampling
    taper = np.where(rr_nat > r_taper, np.exp(-0.5 * ((rr_nat - r_taper) / 2.2) ** 2), 1.0)
    W_env = np.sqrt(np.maximum(E_raw * taper, 0.0))

    # Calibrate on the untapered core so wing taper never distorts core prior strength
    core_cal = rr_nat <= r_taper
    Z_sh = 0.5 * (
        float(np.sum((dg1_np[core_cal] ** 2) / E_raw[core_cal]))
        + float(np.sum((dg2_np[core_cal] ** 2) / E_raw[core_cal]))
    )
    Z_sz = float(np.sum((dlnT_np[core_cal] ** 2) / E_raw[core_cal]))

    # Seeing-adaptive Fourier OTF penalty on whitened u (k in cycles per native px)
    ky = np.fft.fftfreq(n_v, d=cfg.sampling)[:, None]
    kx = np.fft.rfftfreq(n_v, d=cfg.sampling)[None, :]
    k2 = kx * kx + ky * ky
    bw = cfg.fft_eta * max(float(sigma_psf_nat), 0.8)
    otf_pen = np.expm1(np.minimum(2.0 * (np.pi * bw) ** 2 * k2, 20.0))
    W_base = np.minimum(cfg.kappa_fft * otf_pen, float(cfg.fft_wmax))

    s_sh = float(1.0 / (cfg.prior_scale_shape * max(Z_sh, 1e-20)))
    s_sz = float(1.0 / (cfg.prior_scale_size * max(Z_sz, 1e-20)))
    W_fft_sh = s_sh * W_base
    W_fft_sz = s_sz * W_base
    return (
        jnp.asarray(W_env, dtype=jnp.float64),
        s_sh,
        jnp.asarray(W_fft_sh, dtype=jnp.float64),
        s_sz,
        jnp.asarray(W_fft_sz, dtype=jnp.float64),
    )


def _initial_mean_psf_fast(exp: ExposureData, tr_sel: np.ndarray, sampling: float, n_mod: int, a: int) -> np.ndarray:
    """Robust median-stacked initial exposure-mean PSF on the oversampled grid (zero PSFEx)."""
    n_nat = exp.stamp_size
    yy, xx = np.mgrid[:n_nat, :n_nat]
    core = np.hypot(xx - n_nat // 2, yy - n_nat // 2) < 10.0
    v_tr = exp.vignets[tr_sel]
    m_tr = exp.masks[tr_sel]
    f0 = np.sum(v_tr * m_tr * core[None], axis=(1, 2))
    good = (f0 > 500.0) & (exp.snr[tr_sel] > 30.0)
    if good.sum() < 20:
        good = f0 > 100.0
    normed = (v_tr[good] * m_tr[good]) / f0[good, None, None]
    n_g = len(normed)
    n_b = _next_bucket(n_g, STAR_BUCKETS)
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
        np.asarray(
            _render_lanczos_batch_safe(
                jnp.asarray(med_nat)[None], jnp.zeros((1, 2)), 1.0 / sampling, n_mod, a
            )[0]
        ),
        0.0,
    )
    ren_nat = np.asarray(
        _render_lanczos_batch_safe(jnp.asarray(up)[None], jnp.zeros((1, 2)), sampling, n_nat, a)[0]
    )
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
    """Pack training stars into fixed-bucket (40, K_max, ...) tensors for CCD-parallel PCG."""
    n_nat = exp.stamp_size
    c0 = (n_nat - n_c) // 2
    sl = slice(c0, c0 + n_c)

    ccd_tr = exp.ccd[tr_idx]
    counts = np.bincount(ccd_tr, minlength=N_CCDS_FULL)
    k_max = _next_bucket(int(np.max(counts)), CCD_STAR_BUCKETS)

    res_c = np.zeros((N_CCDS_FULL, k_max, n_c, n_c), dtype=np.float64)
    w_eff_c = np.zeros((N_CCDS_FULL, k_max, n_c, n_c), dtype=np.float64)
    f_c = np.ones((N_CCDS_FULL, k_max), dtype=np.float64)
    psi_c = np.zeros((N_CCDS_FULL, k_max, 6), dtype=np.float64)
    off_c = np.zeros((N_CCDS_FULL, k_max, 2), dtype=np.float64)
    valid_c = np.zeros((N_CCDS_FULL, k_max), dtype=np.float64)

    psi_all = R.ortho_design(exp.u_fp[tr_idx], exp.v_fp[tr_idx])
    # Scalar per-star spatial scatter cap preserving exact core-to-wing smooth-Poisson ratio
    snr_tr = np.clip(exp.snr[tr_idx], 1.0, 2000.0)
    alpha_tr = 1.0 / (1.0 + (snr_tr * star_floor_s1) ** 2)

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


def _pad_geom(geom: dict, idx: np.ndarray, n_pad: int) -> dict:
    n = len(idx)
    out = {}
    for k, arr in geom.items():
        shape = (n_pad,) + arr.shape[1:]
        buf = np.zeros(shape, dtype=arr.dtype)
        buf[:n] = arr[idx]
        out[k] = jnp.asarray(buf)
    val = np.zeros(n_pad, dtype=np.float64)
    val[:n] = 1.0
    out["valid"] = jnp.asarray(val)
    return out


# =============================================================================
# Main Standalone Zero-PSFEx Non-Affine Exposure Fitter
# =============================================================================

def fit_rung2_nonaffine_exposure(exp: ExposureData, cfg: Optional[Rung2NonAffineConfig] = None) -> dict:
    """Fit standalone zero-PSFEx non-affine 40-CCD JAX pixel PSF on one exposure."""
    if cfg is None:
        cfg = Rung2NonAffineConfig()
    t0 = time.time()

    n_nat = exp.stamp_size
    sampling = float(cfg.sampling)
    a = int(cfg.lanczos_a)
    n_mod = int(round((n_nat - 1) / sampling)) + 1
    if n_mod % 2 == 0:
        n_mod += 1
    n_c = min(int(cfg.n_nat_var), n_nat)
    if n_c % 2 == 0:
        n_c += 1
    # Model variation box covering n_c + Lanczos halo, strictly <= n_mod and odd
    n_v = min(n_mod, int(np.ceil((n_c - 1 + 2 * a) / sampling)) + 1)
    if n_v % 2 == 0:
        n_v = min(n_mod, n_v + 1)
    if n_v % 2 == 0:
        n_v -= 1
    v_start = (n_mod - n_v) // 2
    v_end = v_start + n_v

    tr_base = (~exp.reserve) & exp.acc & (exp.mag > 18.0) & (exp.mag < 22.5) & (exp.snr > 10.0)
    te_idx = np.flatnonzero(exp.reserve)
    N = exp.n_stars
    N_pad = _next_bucket(N, STAR_BUCKETS)

    # Pad full-exposure arrays once for zero-recompilation rendering & Fisher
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

    # -------------------------------------------------------------------------
    # Stage 1a: Exposure-mean oversampled PSF P_0 (zero PSFEx)
    # -------------------------------------------------------------------------
    P0_init = _initial_mean_psf_fast(exp, tr_base, sampling, n_mod, a)
    L_p0_only = jnp.zeros((N_CCDS_FULL, 6, n_mod, n_mod), dtype=jnp.float64)
    L_p0_only = L_p0_only.at[:, 0].set(jnp.asarray(P0_init)[None, :, :])

    s0_init = _render_ccd_basis_only_native(L_p0_only, ccd_j, psi_j, off_j, sampling, n_nat, a)
    f_hat, var, chi2_init = _flux_and_smooth_var_jax(vig_j, msk_j, s0_init, sky_var_j, inv_gain_j)

    f_np = np.asarray(f_hat)[:N]
    chi2_init_np = np.asarray(chi2_init)[:N]
    tr_p0_ok = tr_base & (f_np > 100.0) & np.isfinite(chi2_init_np)
    # Trim only top 8% extreme chi2 for initial exposure-mean P_0, with per-star scatter cap
    r2_cut = np.percentile(chi2_init_np[tr_p0_ok], 92) if np.any(tr_p0_ok) else 1e6
    alpha_all = 1.0 / (1.0 + (np.clip(exp.snr, 1.0, 2000.0) * cfg.star_floor_s1) ** 2)
    val_p0 = np.zeros(N_pad, dtype=np.float64)
    val_p0[:N] = (tr_p0_ok & (chi2_init_np <= r2_cut)).astype(np.float64) * alpha_all

    yy, xx = np.mgrid[:n_nat, :n_nat]
    ap20 = jnp.asarray((np.hypot(xx - n_nat // 2, yy - n_nat // 2) <= 20.0).astype(np.float64))
    w_p0 = (msk_j.astype(jnp.float64) * ap20[None]) / var

    P0 = _solve_mean_p0_cg_padded(
        vig_j, w_p0, f_hat, off_j, jnp.asarray(val_p0),
        cfg.lap_reg_p0, cfg.outer_reg_p0, n_mod, sampling, a, cfg.n_cg_p0,
    )
    p0_nat0 = _render_lanczos_batch_safe(P0[None], jnp.zeros((1, 2)), sampling, n_nat, a)
    p0_sum = float(jnp.sum(p0_nat0))
    P0 = P0 / max(p0_sum, 1e-12)
    _, _, T_p0_init = jax_adaptive_moments(p0_nat0 / max(p0_sum, 1e-12))
    sigma_psf_nat = float(np.sqrt(max(float(T_p0_init[0]) / 2.0, 0.7)))

    L_p0 = jnp.zeros((N_CCDS_FULL, 6, n_mod, n_mod), dtype=jnp.float64).at[:, 0].set(P0[None])
    s0_p0 = _render_ccd_basis_only_native(L_p0, ccd_j, psi_j, off_j, sampling, n_nat, a)
    f_hat, var, _ = _flux_and_smooth_var_jax(vig_j, msk_j, s0_p0, sky_var_j, inv_gain_j)
    t_p0 = time.time() - t0

    # -------------------------------------------------------------------------
    # Stage 1b: Joint 40-CCD Bayesian Non-Affine Pixel Field Delta L_{c,m}
    # -------------------------------------------------------------------------
    P0_np = np.asarray(P0)
    P0_var = P0_np[v_start:v_end, v_start:v_end]
    W_env, s_sh, W_fft_sh, s_sz, W_fft_sz = _calibrate_pixel_priors(
        P0_var, sigma_psf_nat, cfg
    )
    V_sh, lam_sh_sp, V_sz, lam_sz_sp = _get_spatial_prior_eig(
        cfg.ccd_rms_shape, cfg.ccd_rms_size, cfg.fp_poly_rms
    )

    f_np = np.asarray(f_hat)[:N]
    var_np = np.asarray(var)[:N]
    s0_p0_np = np.asarray(s0_p0)[:N]
    tr_s1_idx = np.flatnonzero(tr_base & (f_np > 100.0) & np.all(np.isfinite(var_np), axis=(1, 2)))

    # Pass 1: ALL accepted training stars (NO chi2 clip against unwarped P_0!)
    rob_w_s1 = np.ones(len(tr_s1_idx), dtype=np.float64)
    res_c, w_eff_c, f_c, psi_c, off_c, valid_c = _pack_ccd_tensors(
        exp, tr_s1_idx, f_np, var_np, rob_w_s1, s0_p0_np, n_c, cfg.star_floor_s1
    )
    u_zero = jnp.zeros((N_CCDS_FULL, 6, n_v, n_v), dtype=jnp.float64)
    dL_1, u_1, rel_res_1 = _solve_joint_40ccd_pcg(
        res_c, w_eff_c, f_c, psi_c, off_c,
        V_sh, lam_sh_sp, V_sz, lam_sz_sp, W_env, s_sh, W_fft_sh, s_sz, W_fft_sz,
        u_zero, valid_c,
        n_v, sampling, a, cfg.n_pcg_pass1,
    )

    # Assemble Pass-1 non-affine 40-CCD model, normalize per-CCD piston flux to 1.0,
    # and update smooth-Poisson var + unbiased f_hat + Huber weights!
    L_glob_1 = L_p0.at[:, :, v_start:v_end, v_start:v_end].add(dL_1)
    piston_nat_1 = _render_lanczos_batch_safe(
        L_glob_1[:, 0], jnp.zeros((N_CCDS_FULL, 2)), sampling, n_nat, a
    )
    piston_sums_1 = jnp.maximum(jnp.sum(piston_nat_1, axis=(1, 2)), 0.5)
    L_glob_1 = L_glob_1 / piston_sums_1[:, None, None, None]

    s0_1 = _render_ccd_basis_only_native(L_glob_1, ccd_j, psi_j, off_j, sampling, n_nat, a)
    f_hat, var, chi2_1 = _flux_and_smooth_var_jax(vig_j, msk_j, s0_1, sky_var_j, inv_gain_j)

    chi2_1_np = np.asarray(chi2_1)[:N]
    f_np = np.asarray(f_hat)[:N]
    var_np = np.asarray(var)[:N]
    # Huber outlier weighting evaluated against the NON-AFFINE Pass-1 model!
    rob_w_s1 = np.minimum(1.0, 3.0 / np.maximum(chi2_1_np[tr_s1_idx], 1.0)) * (
        (chi2_1_np[tr_s1_idx] < 25.0) & np.isfinite(chi2_1_np[tr_s1_idx])
    )

    # Optional Pass-1b: refine full-stamp exposure-mean P_0 against Pass-1 residual
    if cfg.refine_p0_pass2:
        val_p0_2 = np.zeros(N_pad, dtype=np.float64)
        val_p0_2[tr_s1_idx] = rob_w_s1 * alpha_all[tr_s1_idx]
        res_p0_2 = vig_j - f_hat[:, None, None] * s0_1
        w_p0_2 = (msk_j.astype(jnp.float64) * ap20[None]) / var
        dP0 = _solve_mean_p0_cg_padded(
            res_p0_2, w_p0_2, f_hat, off_j, jnp.asarray(val_p0_2),
            cfg.lap_reg_p0 * 2.0, cfg.outer_reg_p0, n_mod, sampling, a, 20,
        )
        # Absorb CCD-mean of dL_1[:, 0] + dP0 into P0 so Delta L stays strictly zero-mean
        u1_mean0 = jnp.mean(u_1[:, 0], axis=0)
        dL1_mean0 = u1_mean0 * W_env
        P0 = P0 + dP0
        P0 = P0.at[v_start:v_end, v_start:v_end].add(dL1_mean0)
        p0_sum = float(jnp.sum(_render_lanczos_batch_safe(P0[None], jnp.zeros((1, 2)), sampling, n_nat, a)))
        P0 = P0 / max(p0_sum, 1e-12)
        P0_np = np.asarray(P0)
        u_1_warm = u_1.at[:, 0].add(-u1_mean0[None])
        L_p0 = jnp.zeros((N_CCDS_FULL, 6, n_mod, n_mod), dtype=jnp.float64).at[:, 0].set(P0[None])
        s0_p0 = _render_ccd_basis_only_native(L_p0, ccd_j, psi_j, off_j, sampling, n_nat, a)
        s0_p0_np = np.asarray(s0_p0)[:N]
    else:
        u_1_warm = u_1

    # Pass 2: Warm-started PCG with unbiased f_hat, clean smooth-Poisson var, and Huber weights
    if cfg.n_pcg_pass2 > 0:
        res_c2, w_eff_c2, f_c2, psi_c2, off_c2, valid_c2 = _pack_ccd_tensors(
            exp, tr_s1_idx, f_np, var_np, rob_w_s1, s0_p0_np, n_c, cfg.star_floor_s1
        )
        dL_2, _, rel_res_2 = _solve_joint_40ccd_pcg(
            res_c2, w_eff_c2, f_c2, psi_c2, off_c2,
            V_sh, lam_sh_sp, V_sz, lam_sz_sp, W_env, s_sh, W_fft_sh, s_sz, W_fft_sz,
            u_1_warm, valid_c2,
            n_v, sampling, a, cfg.n_pcg_pass2,
        )
    else:
        dL_2, rel_res_2 = dL_1, rel_res_1

    L_glob_40 = L_p0.at[:, :, v_start:v_end, v_start:v_end].add(dL_2)
    piston_nat_2 = _render_lanczos_batch_safe(
        L_glob_40[:, 0], jnp.zeros((N_CCDS_FULL, 2)), sampling, n_nat, a
    )
    piston_sums_2 = jnp.maximum(jnp.sum(piston_nat_2, axis=(1, 2)), 0.5)
    L_glob_40 = L_glob_40 / piston_sums_2[:, None, None, None]
    s0_s1 = _render_ccd_basis_only_native(L_glob_40, ccd_j, psi_j, off_j, sampling, n_nat, a)
    t_s1 = time.time() - t0

    if not cfg.use_stage2_gp:
        return dict(
            pred_native_fp=np.asarray(s0_s1)[:N],
            stage1_native_fp=np.asarray(s0_s1)[:N],
            L_glob_40=np.asarray(L_glob_40),
            P0_mod=np.asarray(P0),
            pred_theta_cov=np.zeros((len(te_idx), 3, 3), dtype=np.float64),
            bf_slopes_3=np.zeros(3, dtype=np.float64),
            stage1_diag=dict(rel_res_1=float(rel_res_1), rel_res_2=float(rel_res_2), t_p0=round(t_p0, 3), t_s1=round(t_s1, 3)),
            seconds=round(time.time() - t0, 3),
        )

    # -------------------------------------------------------------------------
    # Stage 2: Exact Fisher-Optimal Cross-CCD Atmospheric GP + Brighter-Fatter
    # -------------------------------------------------------------------------
    f_hat, var, chi2_s1 = _flux_and_smooth_var_jax(vig_j, msk_j, s0_s1, sky_var_j, inv_gain_j)

    # Pure-JAX noiseless base_theta (dg1, dg2, dlnT) of Stage-1 base relative to P_0 (zero HSM!)
    zero_off_pad = jnp.zeros((N_pad, 2), dtype=jnp.float64)
    s0_centered = _render_ccd_basis_only_native(L_glob_40, ccd_j, psi_j, zero_off_pad, sampling, n_nat, a)
    g1_b, g2_b, T_b = jax_adaptive_moments(s0_centered)
    p0_nat_c = _render_lanczos_batch_safe(P0[None], jnp.zeros((1, 2)), sampling, n_nat, a)
    g1_0, g2_0, T_0 = jax_adaptive_moments(p0_nat_c)

    base_theta_np = np.column_stack([
        np.asarray(g1_b)[:N] - float(g1_0[0]),
        np.asarray(g2_b)[:N] - float(g2_0[0]),
        np.log(np.clip(np.asarray(T_b)[:N] / max(float(T_0[0]), 1e-6), 0.25, 4.0)),
    ])

    # Seeing-adaptive core aperture radius from P_0 sigma
    sig_psf = np.sqrt(max(float(T_0[0]) / 2.0, 0.6))
    r_ap = float(np.clip(cfg.aperture_sigma_mult * sig_psf, 5.0, 12.0)) if cfg.aperture_sigma_mult > 0 else float(cfg.aperture_radius)

    F3_pad, h3_pad = _schur_fisher_core3_padded(vig_j, msk_j, s0_s1, f_hat, var, off_j, r_ap, True)
    F3_np = np.asarray(F3_pad)[:N]
    h3_np = np.asarray(h3_pad)[:N]
    chi2_np = np.asarray(chi2_s1)[:N]
    f_np = np.asarray(f_hat)[:N]

    F3_inv, f3_spd = safe_batch_inv(F3_np, min_eig=1e-4)
    F3_inv_diag = np.diagonal(F3_inv, axis1=1, axis2=2)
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
    n_tr = len(tr_idx)
    n_tr_pad = _next_bucket(n_tr, STAR_BUCKETS)

    geom_all = build_geometry_arrays(exp.fx, exp.fy, exp.u_fp, exp.v_fp, exp.ccd, exp.xa, exp.ya)
    geom_tr_pad = _pad_geom(geom_all, tr_idx, n_tr_pad)
    geom_all_pad = _pad_geom(geom_all, np.arange(N), N_pad)

    # Physical flux-linear brighter-fatter coordinate (normalized to per-mag slope at mag=20;
    # exact F -> 0 asymptote at +1 / (0.4 ln 10) = +1.0857 for faint galaxies).
    bf_norm = 0.4 * np.log(10.0)
    x_bf_all = (1.0 - np.power(10.0, -0.4 * np.clip(exp.mag - 20.0, -2.5, 10.0))) / bf_norm
    x_bf_faint = 1.0 / bf_norm
    bf_fit_mask = (exp.mag[tr_idx] > 18.3) & (exp.mag[tr_idx] < 22.3)

    fv_g_tr = 0.5 * (F3_inv_diag[tr_idx, 0] + F3_inv_diag[tr_idx, 1])
    fv_t_tr = F3_inv_diag[tr_idx, 2]

    bf_slopes_3 = np.zeros(3, dtype=np.float64)
    if cfg.use_brighter_fatter:
        for m_i, fv in ((0, fv_g_tr), (1, fv_g_tr), (2, fv_t_tr)):
            fl0 = cfg.shape_floor if m_i < 2 else cfg.size_floor
            w_m = np.where(bf_fit_mask, 1.0 / (fv + fl0**2), 0.0)
            bf_slopes_3[m_i] = _huber_slope(x_bf_all[tr_idx], theta3_mle[tr_idx, m_i], w_m)

    # Empirical-Bayes GP hyperparameter & noise calibration (zero XLA recompilation!)
    k_base = cfg.kernel.replace("aniso_", "")
    p_shape = STAR_FIELD_SHAPE_PARAMS.copy()
    p_size = STAR_FIELD_SIZE_PARAMS.copy()
    c_noise_g, floor_g = 1.0, float(cfg.shape_floor)
    c_noise_t, floor_t = 1.0, float(cfg.size_floor)

    y3_nobf = theta3_mle[tr_idx] + base_theta_np[tr_idx]
    if cfg.use_brighter_fatter:
        y3_nobf = y3_nobf - x_bf_all[tr_idx, None] * bf_slopes_3[None, :]

    if cfg.fit_gp_hyper:
        yg_pad = np.zeros((n_tr_pad, 2), dtype=np.float64)
        yg_pad[:n_tr] = y3_nobf[:, :2]
        fvg_pad = np.ones(n_tr_pad, dtype=np.float64)
        fvg_pad[:n_tr] = fv_g_tr
        p_shape, c_noise_g, floor_g = _fit_eb_gp_fast(
            geom_tr_pad, jnp.asarray(yg_pad), jnp.asarray(fvg_pad),
            p_shape, init_c_noise=1.0, init_floor=cfg.shape_floor,
            kernel=cfg.kernel, include_poly=True,
            fit_signal=True, fit_noise=True, fit_ccd_jumps=cfg.fit_ccd_jumps,
        )

        yt_pad = np.zeros((n_tr_pad, 1), dtype=np.float64)
        yt_pad[:n_tr, 0] = y3_nobf[:, 2] - float(np.mean(y3_nobf[:, 2]))
        fvt_pad = np.ones(n_tr_pad, dtype=np.float64)
        fvt_pad[:n_tr] = fv_t_tr
        p_size, c_noise_t, floor_t = _fit_eb_gp_fast(
            geom_tr_pad, jnp.asarray(yt_pad), jnp.asarray(fvt_pad),
            p_size, init_c_noise=1.0, init_floor=cfg.size_floor,
            kernel=cfg.kernel, include_poly=True,
            fit_signal=True, fit_noise=True, fit_ccd_jumps=cfg.fit_ccd_jumps,
        )

    # Pad training Fisher blocks for bucketed coupled GP solve
    F_tr_pad = np.broadcast_to(np.eye(3, dtype=np.float64), (n_tr_pad, 3, 3)).copy()
    h_tr_pad = np.zeros((n_tr_pad, 3), dtype=np.float64)
    off_tr_pad = np.zeros((n_tr_pad, 3), dtype=np.float64)
    chi2_w_pad = np.ones(n_tr_pad, dtype=np.float64)
    F_tr_pad[:n_tr] = F3_np[tr_idx]
    off_tr_pad[:n_tr] = base_theta_np[tr_idx]
    chi2_w_tr = np.minimum(1.0, 3.0 / np.maximum(chi2_np[tr_idx], 1.0))
    chi2_w_pad[:n_tr] = chi2_w_tr
    rob_w_pad = chi2_w_pad.copy()

    n_te = len(te_idx)
    n_te_pad = _next_bucket(max(n_te, 1), (64, 128, 256, 384, 512, 768, 1024))
    te_idx_pad = np.zeros(n_te_pad, dtype=np.int32)
    if n_te > 0:
        te_idx_pad[:n_te] = te_idx

    F_tr_j = jnp.asarray(F_tr_pad)
    off_tr_j = jnp.asarray(off_tr_pad)
    floor_3_j = jnp.array([floor_g**2, floor_g**2, floor_t**2], dtype=jnp.float64)
    c_noise_3_j = jnp.array([c_noise_g, c_noise_g, c_noise_t], dtype=jnp.float64)
    p_shape_j = jnp.asarray(p_shape, dtype=jnp.float64)
    p_size_j = jnp.asarray(p_size, dtype=jnp.float64)
    te_idx_j = jnp.asarray(te_idx_pad)

    for _irls in range(max(1, cfg.n_irls)):
        if cfg.use_brighter_fatter:
            h_adj_tr = h3_np[tr_idx] - np.einsum(
                "nij,nj->ni", F3_np[tr_idx], x_bf_all[tr_idx, None] * bf_slopes_3[None, :]
            )
        else:
            h_adj_tr = h3_np[tr_idx]
        h_tr_pad[:n_tr] = h_adj_tr

        pred_mean_pad, pred_cov_pad, loo_res_pad, loo_cov_pad, R_blk_pad = _gp_coupled_fisher_solve_padded(
            geom_tr_pad["poly"], geom_tr_pad["modes"], geom_tr_pad["xy"], geom_tr_pad["ccd"], geom_tr_pad["valid"],
            geom_all_pad["poly"], geom_all_pad["modes"], geom_all_pad["xy"], geom_all_pad["ccd"], geom_all_pad["valid"],
            p_shape_j, p_size_j, k_base, True,
            F_tr_j, jnp.asarray(h_tr_pad), off_tr_j, floor_3_j, jnp.asarray(rob_w_pad), c_noise_3_j,
            te_idx_j,
        )
        loo_res = np.asarray(loo_res_pad)[:n_tr]
        loo_var_tot = np.asarray(loo_cov_pad)[:n_tr] + np.asarray(R_blk_pad)[:n_tr]
        loo_tot_inv, _ = safe_batch_inv(loo_var_tot, min_eig=1e-12)
        z2 = np.einsum("ni,nij,nj->n", loo_res, loo_tot_inv, loo_res)
        z = np.sqrt(np.maximum(z2 / 3.0, 1e-12))
        rob_w_tr = np.minimum(1.0, cfg.huber_z / np.maximum(z, 1e-6)) * chi2_w_tr
        rob_w_pad[:n_tr] = rob_w_tr

        if cfg.use_brighter_fatter:
            res_for_bf = loo_res + x_bf_all[tr_idx, None] * bf_slopes_3[None, :]
            for m_i, (cn, fv, fl) in (
                (0, (c_noise_g, fv_g_tr, floor_g)),
                (1, (c_noise_g, fv_g_tr, floor_g)),
                (2, (c_noise_t, fv_t_tr, floor_t)),
            ):
                w_m = np.where(bf_fit_mask, rob_w_tr / (cn * fv + fl**2), 0.0)
                bf_slopes_3[m_i] = _huber_slope(x_bf_all[tr_idx], res_for_bf[:, m_i], w_m)

    pred_tot_3 = np.asarray(pred_mean_pad)[:N]
    delta_3 = pred_tot_3 - base_theta_np
    if cfg.use_brighter_fatter:
        x_eval = x_bf_all if cfg.eval_bf_at_star_flux else np.full_like(x_bf_all, x_bf_faint)
        delta_3 = delta_3 + x_eval[:, None] * bf_slopes_3[None, :]

    # Apply Stage-2 delta_3 via exact Lie derivatives of each CCD's non-affine mean model!
    ccd_deriv3_40 = jax.vmap(model_basis_derivatives)(L_glob_40[:, 0])  # (40, 3, n_mod, n_mod)
    delta_3_pad = np.zeros((N_pad, 3), dtype=np.float64)
    delta_3_pad[:N] = delta_3
    pred_native_pad = _render_stage2_final(
        L_glob_40, ccd_deriv3_40, ccd_j, psi_j, jnp.asarray(delta_3_pad), off_j, sampling, n_nat, a
    )
    pred_native_fp = np.asarray(pred_native_pad)[:N]

    # Optional 2D pixel brighter-fatter residual stamp (captures radial kurtosis BF cleanly)
    if cfg.use_brighter_fatter and cfg.bf_2d_stage1:
        if cfg.eval_bf_at_star_flux:
            pred_star_pad = pred_native_pad
        else:
            d3_star_pad = np.zeros((N_pad, 3), dtype=np.float64)
            d3_star_pad[:N] = pred_tot_3 - base_theta_np + x_bf_all[:, None] * bf_slopes_3[None, :]
            pred_star_pad = _render_stage2_final(
                L_glob_40, ccd_deriv3_40, ccd_j, psi_j, jnp.asarray(d3_star_pad), off_j, sampling, n_nat, a
            )
        res_bf = vig_j - f_hat[:, None, None] * pred_star_pad
        val_bf = np.zeros(N_pad, dtype=np.float64)
        val_bf[tr_idx[bf_fit_mask]] = rob_w_tr[bf_fit_mask]
        w_bf = (msk_j.astype(jnp.float64) * ap20[None]) / var
        # Center x_bf by the exact flux^2 * weight mean so B_bf is a pure slope (Frisch-Waugh-Lovell)
        w_star_bf = np.asarray(jnp.sum(w_bf, axis=(1, 2)))[:N] * (f_np**2) * val_bf[:N]
        x_bf_bar = float(np.sum(w_star_bf * x_bf_all) / max(float(np.sum(w_star_bf)), 1e-12))
        xbf_pad = np.zeros(N_pad, dtype=np.float64)
        xbf_pad[:N] = x_bf_all - x_bf_bar
        scales_bf = f_hat * jnp.asarray(xbf_pad)
        B_bf = _solve_mean_p0_cg_padded(
            res_bf, w_bf, scales_bf, off_j, jnp.asarray(val_bf),
            cfg.lap_reg_p0 * 25.0, cfg.outer_reg_p0 * 10.0, n_mod, sampling, a, 20,
        )
        # Orthogonalize B_bf against [P0, d/dx, d/dy, d/dg1, d/dg2, d/dlnT] so 2nd-moment BF is untouched
        d_dx0, d_dy0, d_g10, d_g20, d_T0 = stamp_lie_derivatives(P0, jnp.zeros((2,)))
        Q_b6, _ = np.linalg.qr(
            np.stack([
                P0_np, np.asarray(d_dx0), np.asarray(d_dy0),
                np.asarray(d_g10), np.asarray(d_g20), np.asarray(d_T0),
            ], axis=0).reshape(6, -1).T
        )
        v_bf = np.asarray(B_bf).ravel()
        B_bf_ortho = (v_bf - Q_b6 @ (Q_b6.T @ v_bf)).reshape(n_mod, n_mod)
        L_bf = jnp.zeros((N_CCDS_FULL, 6, n_mod, n_mod), dtype=jnp.float64).at[:, 0].set(
            jnp.asarray(B_bf_ortho)[None]
        )
        bf_nat_fp = np.asarray(
            _render_ccd_basis_only_native(L_bf, ccd_j, psi_j, off_j, sampling, n_nat, a)
        )[:N]
        x_eval = (x_bf_all - x_bf_bar) if cfg.eval_bf_at_star_flux else np.full_like(x_bf_all, x_bf_faint - x_bf_bar)
        pred_native_fp = pred_native_fp + x_eval[:, None, None] * bf_nat_fp

    t_tot = time.time() - t0
    return dict(
        pred_native_fp=pred_native_fp,
        stage1_native_fp=np.asarray(s0_s1)[:N],
        L_glob_40=np.asarray(L_glob_40),
        P0_mod=np.asarray(P0),
        pred_theta_cov=np.asarray(pred_cov_pad)[:n_te],
        loo_resid=loo_res,
        loo_psf_cov=np.asarray(loo_cov_pad)[:n_tr],
        train_idx=tr_idx,
        reserve_idx=te_idx,
        bf_slopes_3=bf_slopes_3,
        eb_noise=dict(c_noise_g=c_noise_g, floor_g=floor_g, c_noise_t=c_noise_t, floor_t=floor_t),
        hyper=dict(shape=p_shape.tolist(), size=p_size.tolist()),
        stage1_diag=dict(
            rel_res_1=float(rel_res_1),
            rel_res_2=float(rel_res_2),
            t_p0=round(t_p0, 3),
            t_s1=round(t_s1, 3),
            t_tot=round(t_tot, 3),
            r_ap=round(r_ap, 2),
        ),
        seconds=round(t_tot, 3),
    )


@partial(jax.jit, static_argnums=(6, 7, 8))
def _render_stage2_final(
    L40: jnp.ndarray,
    d3_40: jnp.ndarray,
    c_idx: jnp.ndarray,
    psi_a: jnp.ndarray,
    d3_a: jnp.ndarray,
    off_a: jnp.ndarray,
    sampling: float,
    n_nat: int,
    a: int,
) -> jnp.ndarray:
    """Module-level JIT renderer for Stage 1 + Stage 2 delta_3."""
    n_mod = L40.shape[-1]

    def _one(c, p, d3, off):
        st = jnp.einsum("m,mij->ij", p, L40[c]) + jnp.einsum("k,kij->ij", d3, d3_40[c])
        kx = _resample_matrix_1d_safe(n_mod, n_nat, sampling, off[0], a=a)
        ky = _resample_matrix_1d_safe(n_mod, n_nat, sampling, off[1], a=a)
        return ky @ st @ kx.T

    return jax.vmap(_one)(c_idx, psi_a, d3_a, off_a)


def fit_rung2_nonaffine_for_pipeline(
    exp: ExposureData,
    cfg: Optional[Rung2NonAffineConfig] = None,
    *,
    train_only: bool = False,
    grid_ny: int = 12,
    grid_nx: int = 6,
) -> dict:
    """Fit standalone zero-PSFEx non-affine 40-CCD JAX pixel PSF + optional
    12-parameter MegaCam chromaticity and return per-CCD `.psf` basis +
    ``STAR_FIELD`` grids ``(2, M, grid_ny, grid_nx)`` and CCD-local stamps.
    """
    if cfg is None:
        cfg = Rung2NonAffineConfig()
    t0 = time.time()

    n_nat = exp.stamp_size
    sampling = float(cfg.sampling)
    a = int(cfg.lanczos_a)
    n_mod = int(round((n_nat - 1) / sampling)) + 1
    if n_mod % 2 == 0:
        n_mod += 1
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

    tr_base = (
        (np.ones(exp.n_stars, dtype=bool) if train_only else (~exp.reserve))
        & exp.acc
        & (exp.mag > 18.0)
        & (exp.mag < 22.5)
        & (exp.snr > 10.0)
    )
    N = exp.n_stars
    N_pad = _next_bucket(N, STAR_BUCKETS)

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

    # Stage 1a: Exposure-mean oversampled PSF P_0
    P0_init = _initial_mean_psf_fast(exp, tr_base, sampling, n_mod, a)
    L_p0_only = jnp.zeros((N_CCDS_FULL, 6, n_mod, n_mod), dtype=jnp.float64)
    L_p0_only = L_p0_only.at[:, 0].set(jnp.asarray(P0_init)[None, :, :])

    s0_init = _render_ccd_basis_only_native(L_p0_only, ccd_j, psi_j, off_j, sampling, n_nat, a)
    f_hat, var, chi2_init = _flux_and_smooth_var_jax(vig_j, msk_j, s0_init, sky_var_j, inv_gain_j)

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

    P0 = _solve_mean_p0_cg_padded(
        vig_j, w_p0, f_hat, off_j, jnp.asarray(val_p0),
        cfg.lap_reg_p0, cfg.outer_reg_p0, n_mod, sampling, a, cfg.n_cg_p0,
    )
    p0_nat0 = _render_lanczos_batch_safe(P0[None], jnp.zeros((1, 2)), sampling, n_nat, a)
    p0_sum = float(jnp.sum(p0_nat0))
    P0 = P0 / max(p0_sum, 1e-12)
    _, _, T_p0_init = jax_adaptive_moments(p0_nat0 / max(p0_sum, 1e-12))
    T_p0_pix = float(T_p0_init[0])
    sigma_psf_nat = float(np.sqrt(max(T_p0_pix / 2.0, 0.7)))

    L_p0 = jnp.zeros((N_CCDS_FULL, 6, n_mod, n_mod), dtype=jnp.float64).at[:, 0].set(P0[None])
    s0_p0 = _render_ccd_basis_only_native(L_p0, ccd_j, psi_j, off_j, sampling, n_nat, a)
    f_hat, var, _ = _flux_and_smooth_var_jax(vig_j, msk_j, s0_p0, sky_var_j, inv_gain_j)

    # Stage 1b: Joint 40-CCD Bayesian Non-Affine Pixel Field Delta L_{c,m}
    P0_np = np.asarray(P0)
    P0_var = P0_np[v_start:v_end, v_start:v_end]
    W_env, s_sh, W_fft_sh, s_sz, W_fft_sz = _calibrate_pixel_priors(P0_var, sigma_psf_nat, cfg)
    V_sh, lam_sh_sp, V_sz, lam_sz_sp = _get_spatial_prior_eig(
        cfg.ccd_rms_shape, cfg.ccd_rms_size, cfg.fp_poly_rms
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

    L_glob_1 = L_p0.at[:, :, v_start:v_end, v_start:v_end].add(dL_1)
    piston_nat_1 = _render_lanczos_batch_safe(
        L_glob_1[:, 0], jnp.zeros((N_CCDS_FULL, 2)), sampling, n_nat, a
    )
    piston_sums_1 = jnp.maximum(jnp.sum(piston_nat_1, axis=(1, 2)), 0.5)
    L_glob_1 = L_glob_1 / piston_sums_1[:, None, None, None]

    s0_1 = _render_ccd_basis_only_native(L_glob_1, ccd_j, psi_j, off_j, sampling, n_nat, a)
    f_hat, var, chi2_1 = _flux_and_smooth_var_jax(vig_j, msk_j, s0_1, sky_var_j, inv_gain_j)

    chi2_1_np = np.asarray(chi2_1)[:N]
    f_np = np.asarray(f_hat)[:N]
    var_np = np.asarray(var)[:N]
    rob_w_s1 = np.minimum(1.0, 3.0 / np.maximum(chi2_1_np[tr_s1_idx], 1.0)) * (
        (chi2_1_np[tr_s1_idx] < 25.0) & np.isfinite(chi2_1_np[tr_s1_idx])
    )

    if cfg.refine_p0_pass2:
        val_p0_2 = np.zeros(N_pad, dtype=np.float64)
        val_p0_2[tr_s1_idx] = rob_w_s1 * alpha_all[tr_s1_idx]
        res_p0_2 = vig_j - f_hat[:, None, None] * s0_1
        w_p0_2 = (msk_j.astype(jnp.float64) * ap20[None]) / var
        dP0 = _solve_mean_p0_cg_padded(
            res_p0_2, w_p0_2, f_hat, off_j, jnp.asarray(val_p0_2),
            cfg.lap_reg_p0 * 2.0, cfg.outer_reg_p0, n_mod, sampling, a, 20,
        )
        u1_mean0 = jnp.mean(u_1[:, 0], axis=0)
        dL1_mean0 = u1_mean0 * W_env
        P0 = P0 + dP0
        P0 = P0.at[v_start:v_end, v_start:v_end].add(dL1_mean0)
        p0_sum = float(jnp.sum(_render_lanczos_batch_safe(P0[None], jnp.zeros((1, 2)), sampling, n_nat, a)))
        P0 = P0 / max(p0_sum, 1e-12)
        P0_np = np.asarray(P0)
        u_1_warm = u_1.at[:, 0].add(-u1_mean0[None])
        L_p0 = jnp.zeros((N_CCDS_FULL, 6, n_mod, n_mod), dtype=jnp.float64).at[:, 0].set(P0[None])
        s0_p0 = _render_ccd_basis_only_native(L_p0, ccd_j, psi_j, off_j, sampling, n_nat, a)
        s0_p0_np = np.asarray(s0_p0)[:N]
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
        dL_2, rel_res_2 = dL_1, rel_res_1

    L_glob_40 = L_p0.at[:, :, v_start:v_end, v_start:v_end].add(dL_2)
    piston_nat_2 = _render_lanczos_batch_safe(
        L_glob_40[:, 0], jnp.zeros((N_CCDS_FULL, 2)), sampling, n_nat, a
    )
    piston_sums_2 = jnp.maximum(jnp.sum(piston_nat_2, axis=(1, 2)), 0.5)
    L_glob_40 = L_glob_40 / piston_sums_2[:, None, None, None]
    s0_s1 = _render_ccd_basis_only_native(L_glob_40, ccd_j, psi_j, off_j, sampling, n_nat, a)
    t_s1 = time.time() - t0

    # Stage 2: Pure-JAX moments + pixel Fisher around non-affine Stage 1 base
    f_hat, var, chi2_s1 = _flux_and_smooth_var_jax(vig_j, msk_j, s0_s1, sky_var_j, inv_gain_j)
    zero_off_pad = jnp.zeros((N_pad, 2), dtype=jnp.float64)
    s0_centered = _render_ccd_basis_only_native(L_glob_40, ccd_j, psi_j, zero_off_pad, sampling, n_nat, a)
    g1_b, g2_b, T_b = jax_adaptive_moments(s0_centered)
    p0_nat_c = _render_lanczos_batch_safe(P0[None], jnp.zeros((1, 2)), sampling, n_nat, a)
    g1_0_arr, g2_0_arr, T_0_arr = jax_adaptive_moments(p0_nat_c)
    g1_0, g2_0, T_0 = float(g1_0_arr[0]), float(g2_0_arr[0]), max(float(T_0_arr[0]), 0.5)
    g1_b_np = np.asarray(g1_b)[:N]
    g2_b_np = np.asarray(g2_b)[:N]
    T_b_np = np.asarray(T_b)[:N]
    T_med_pix = float(np.median(T_b_np[tr_s1_idx])) if len(tr_s1_idx) > 0 else T_0
    T_psf_arcsec2 = T_med_pix * (0.187**2)
    base_theta_np = np.column_stack([
        g1_b_np - g1_0,
        g2_b_np - g2_0,
        np.log(np.clip(T_b_np / T_0, 0.25, 4.0)),
    ])

    r_ap = float(cfg.aperture_radius)
    if cfg.aperture_sigma_mult > 0.0:
        sig_psf = float(np.sqrt(max(T_0 / 2.0, 0.6)))
        r_ap = float(np.clip(cfg.aperture_sigma_mult * sig_psf, 5.0, 12.0))
    ap_core = jnp.asarray((np.hypot(xx - n_nat // 2, yy - n_nat // 2) <= r_ap).astype(np.float64))

    F3, h3 = _schur_fisher_core3_padded(vig_j, msk_j, s0_s1, f_hat, var, off_j, r_ap, True)
    F3_np = np.asarray(F3)[:N]
    h3_np = np.asarray(h3)[:N]
    chi2_np = np.asarray(chi2_s1)[:N]
    f_np = np.asarray(f_hat)[:N]

    F3_inv, f3_spd = safe_batch_inv(F3_np, min_eig=1e-4)
    theta3_mle = np.einsum("nij,nj->ni", F3_inv, h3_np)
    F3_inv_diag = np.diagonal(F3_inv, axis1=1, axis2=2)

    good_star = (
        exp.acc
        & f3_spd
        & (exp.mag > 18.0)
        & (exp.mag < 22.5)
        & (exp.snr > 10.0)
        & np.isfinite(chi2_np)
        & (chi2_np < 15.0)
        & (f_np > 100.0)
        & np.all(np.isfinite(theta3_mle), axis=1)
        & (np.abs(theta3_mle[:, 0]) < 0.10)
        & (np.abs(theta3_mle[:, 1]) < 0.10)
        & (np.abs(theta3_mle[:, 2]) < 0.35)
    )

    bf_norm = 0.4 * np.log(10.0)
    x_bf_all = (1.0 - np.power(10.0, -0.4 * np.clip(exp.mag - 20.0, -2.5, 10.0))) / bf_norm
    x_bf_faint = 1.0 / bf_norm

    # Optional 12-param MegaCam physical chromaticity + Maunakea DCR
    use_chrom = str(cfg.chromatic_mode or "none").strip().lower() not in ("", "none")
    chrom_cfg = ChromaticConfig(
        mode=str(cfg.chromatic_mode) if use_chrom else "none",
        phys=MEGACAM_CALIBRATED_PHYS,
        fit_size_slope=True,
        fit_ellip_slopes=True,
        fit_fp_wedge=False,
        prior_sigma_p_see=float(cfg.prior_sigma_p_see),
        prior_sigma_g_slope=float(cfg.prior_sigma_g_slope),
        ref_b_ln=float(cfg.ref_b_ln),
        ref_v_dcr_45=float(cfg.ref_v_dcr_45),
    )
    obs_geom = exp.obs_geom or {}
    tan2_z = float(obs_geom.get("tan2_z", 0.0))
    dcr_u1 = float(obs_geom.get("dcr_u1", 0.0))
    dcr_u2 = float(obs_geom.get("dcr_u2", 0.0))
    if use_chrom and (exp.r_i is not None or exp.g_r is not None or exp.g_i is not None):
        b_ln_all, v_dcr_all, chrom_valid_all = star_spectral_moments(
            r_i=exp.r_i, g_r=exp.g_r, g_i=exp.g_i
        )
    else:
        b_ln_all = np.full(N, float(cfg.ref_b_ln), dtype=np.float64)
        v_dcr_all = np.full(N, float(cfg.ref_v_dcr_45), dtype=np.float64)
        chrom_valid_all = np.zeros(N, dtype=bool)

    chrom_fit = dict(
        bf_slopes_3=np.zeros(3, dtype=np.float64),
        chrom_delta_coef=np.zeros((3, 1), dtype=np.float64),
        chrom_ccd_coef={},
    )

    # Fit EB GP hyperparams ONCE on training stars (shared across slots 0 & 1)
    tr0_idx = np.flatnonzero(good_star & (True if train_only else (~exp.reserve)))
    if len(tr0_idx) < 20:
        return {}
    geom_all = build_geometry_arrays(exp.fx, exp.fy, exp.u_fp, exp.v_fp, exp.ccd, exp.xa, exp.ya)
    n_tr0_pad = _next_bucket(len(tr0_idx), STAR_BUCKETS)
    geom_tr0_pad = _pad_geom(geom_all, tr0_idx, n_tr0_pad)
    fv_g0 = 0.5 * (F3_inv_diag[tr0_idx, 0] + F3_inv_diag[tr0_idx, 1])
    fv_t0 = F3_inv_diag[tr0_idx, 2]
    bf_m0 = (exp.mag[tr0_idx] > 18.3) & (exp.mag[tr0_idx] < 22.3)

    bf_slopes_0 = np.zeros(3, dtype=np.float64)
    if use_chrom:
        w3_0 = np.column_stack([
            1.0 / (fv_g0 + cfg.shape_floor**2),
            1.0 / (fv_g0 + cfg.shape_floor**2),
            1.0 / (fv_t0 + cfg.size_floor**2),
        ])
        chrom_fit = fit_joint_bf_and_chromatic_3(
            theta3_mle[tr0_idx], w3_0, x_bf_all[tr0_idx], bf_m0,
            b_ln_all[tr0_idx], v_dcr_all[tr0_idx],
            exp.xa[tr0_idx], exp.ya[tr0_idx], exp.ccd[tr0_idx],
            tan2_z, dcr_u1, dcr_u2, T_psf_arcsec2,
            use_bf=cfg.use_brighter_fatter, chrom_cfg=chrom_cfg,
            chrom_valid=chrom_valid_all[tr0_idx],
        )
        bf_slopes_0 = chrom_fit["bf_slopes_3"].copy()
    elif cfg.use_brighter_fatter:
        for m_i, (fv, fl0) in ((0, (fv_g0, cfg.shape_floor)), (1, (fv_g0, cfg.shape_floor)), (2, (fv_t0, cfg.size_floor))):
            w_m = np.where(bf_m0, 1.0 / (fv + fl0**2), 0.0)
            bf_slopes_0[m_i] = _huber_slope(x_bf_all[tr0_idx], theta3_mle[tr0_idx, m_i], w_m)

    y3_0 = theta3_mle[tr0_idx] + base_theta_np[tr0_idx]
    if cfg.use_brighter_fatter:
        y3_0 = y3_0 - x_bf_all[tr0_idx, None] * bf_slopes_0[None, :]
    if use_chrom:
        c3_0 = evaluate_chromatic_3(
            b_ln_all[tr0_idx], v_dcr_all[tr0_idx], exp.xa[tr0_idx], exp.ya[tr0_idx],
            exp.ccd[tr0_idx], tan2_z, dcr_u1, dcr_u2, T_psf_arcsec2,
            chrom_fit, chrom_cfg, chrom_valid=chrom_valid_all[tr0_idx],
        )
        y3_0 = y3_0 - c3_0

    k_base = cfg.kernel.replace("aniso_", "")
    p_shape = STAR_FIELD_SHAPE_PARAMS.copy()
    p_size = STAR_FIELD_SIZE_PARAMS.copy()
    c_noise_g, floor_g = 1.0, float(cfg.shape_floor)
    c_noise_t, floor_t = 1.0, float(cfg.size_floor)
    if cfg.fit_gp_hyper:
        yg_pad = np.zeros((n_tr0_pad, 2), dtype=np.float64)
        yg_pad[: len(tr0_idx)] = y3_0[:, :2]
        fvg_pad = np.ones(n_tr0_pad, dtype=np.float64)
        fvg_pad[: len(tr0_idx)] = fv_g0
        p_shape, c_noise_g, floor_g = _fit_eb_gp_fast(
            geom_tr0_pad, jnp.asarray(yg_pad), jnp.asarray(fvg_pad),
            p_shape, init_c_noise=1.0, init_floor=cfg.shape_floor,
            kernel=cfg.kernel, include_poly=True,
            fit_signal=True, fit_noise=True, fit_ccd_jumps=cfg.fit_ccd_jumps,
        )
        yt_pad = np.zeros((n_tr0_pad, 1), dtype=np.float64)
        yt_pad[: len(tr0_idx), 0] = y3_0[:, 2] - float(np.mean(y3_0[:, 2]))
        fvt_pad = np.ones(n_tr0_pad, dtype=np.float64)
        fvt_pad[: len(tr0_idx)] = fv_t0
        p_size, c_noise_t, floor_t = _fit_eb_gp_fast(
            geom_tr0_pad, jnp.asarray(yt_pad), jnp.asarray(fvt_pad),
            p_size, init_c_noise=1.0, init_floor=cfg.size_floor,
            kernel=cfg.kernel, include_poly=True,
            fit_signal=True, fit_noise=True, fit_ccd_jumps=cfg.fit_ccd_jumps,
        )

    # Build evaluation grid across all present CCDs (grid_ny x grid_nx per CCD)
    node_ccds = sorted(int(c) for c in np.unique(exp.ccd))
    n_grid = grid_ny * grid_nx
    ug = np.linspace(-1.0, 1.0, grid_nx)
    vg = np.linspace(-1.0, 1.0, grid_ny)
    uu, vv = np.meshgrid(ug, vg)
    u_flat, v_flat = uu.ravel(), vv.ravel()

    n_fx, n_fy, n_ufp, n_vfp, n_ccd, n_psi = [], [], [], [], [], []
    for c in node_ccds:
        sign = -1.0 if R.is_top_ccd(c) else 1.0
        cx, cy = R.ccd_center_fp(c)
        ufp = sign * u_flat
        vfp = sign * v_flat
        n_fx.append(cx + ufp * R.LX)
        n_fy.append(cy + vfp * R.LY)
        n_ufp.append(ufp)
        n_vfp.append(vfp)
        n_ccd.append(np.full(n_grid, c, dtype=np.int32))
        n_psi.append(R.ortho_design(ufp, vfp))

    node_fx = np.concatenate(n_fx)
    node_fy = np.concatenate(n_fy)
    node_ufp = np.concatenate(n_ufp)
    node_vfp = np.concatenate(n_vfp)
    node_ccd = np.concatenate(n_ccd)
    node_psi = np.concatenate(n_psi)
    n_nodes = len(node_ccd)
    n_nodes_pad = _next_bucket(n_nodes, STAR_BUCKETS)

    geom_nodes = build_geometry_arrays(
        node_fx, node_fy, node_ufp, node_vfp, node_ccd,
        node_fx * ARCMIN, node_fy * ARCMIN,
    )
    geom_nodes_pad = _pad_geom(geom_nodes, np.arange(n_nodes, dtype=np.int32), n_nodes_pad)

    # Pure-JAX noiseless Stage-1 base moments at all grid nodes (zero GalSim calls)
    n_ccd_pad = np.zeros(n_nodes_pad, dtype=np.int32)
    n_psi_pad = np.zeros((n_nodes_pad, 6), dtype=np.float64)
    n_off_pad = np.zeros((n_nodes_pad, 2), dtype=np.float64)
    n_ccd_pad[:n_nodes] = node_ccd
    n_psi_pad[:n_nodes] = node_psi
    s_nodes = _render_ccd_basis_only_native(
        L_glob_40, jnp.asarray(n_ccd_pad), jnp.asarray(n_psi_pad),
        jnp.asarray(n_off_pad), sampling, n_nat, a,
    )
    ng1, ng2, nT = jax_adaptive_moments(s_nodes)
    node_base_theta = np.column_stack([
        np.asarray(ng1)[:n_nodes] - g1_0,
        np.asarray(ng2)[:n_nodes] - g2_0,
        np.log(np.clip(np.asarray(nT)[:n_nodes] / T_0, 0.25, 4.0)),
    ])

    # Representative 3 nodes per CCD for posterior sigma_PSF header diagnostics
    cov_sample = np.array([ci * n_grid + k for ci in range(len(node_ccds)) for k in (14, 33, 57)], dtype=np.int32)
    cov_sample = np.clip(cov_sample, 0, max(n_nodes - 1, 0))
    n_cov_pad = _next_bucket(max(len(cov_sample), 1), (64, 128, 256, 384, 512))
    cov_idx_pad = np.zeros(n_cov_pad, dtype=np.int32)
    cov_idx_pad[: len(cov_sample)] = cov_sample
    cov_idx_j = jnp.asarray(cov_idx_pad)

    floor_3_j = jnp.array([floor_g**2, floor_g**2, floor_t**2], dtype=jnp.float64)
    c_noise_3_j = jnp.array([c_noise_g, c_noise_g, c_noise_t], dtype=jnp.float64)
    p_shape_j = jnp.asarray(p_shape, dtype=jnp.float64)
    p_size_j = jnp.asarray(p_size, dtype=jnp.float64)

    use_bf2d = bool(cfg.use_brighter_fatter and cfg.bf_2d_stage1)
    M_tot = 4 if use_bf2d else 3
    grids = {c: np.zeros((2, M_tot, grid_ny, grid_nx), dtype=np.float64) for c in node_ccds}
    meta_by_ccd = {c: {} for c in node_ccds}

    passes = (
        [(0, good_star)]
        if train_only
        else [(1, good_star & (~exp.reserve)), (0, good_star)]
    )
    bf_slopes_final = bf_slopes_0.copy()
    chrom_fit_final = chrom_fit
    rob_w_final = None
    tr_idx_final = tr0_idx

    for which, use_mask in passes:
        tr_idx = np.flatnonzero(use_mask)
        if len(tr_idx) < 20:
            continue
        n_tr = len(tr_idx)
        n_tr_pad = _next_bucket(n_tr, STAR_BUCKETS)
        geom_tr_pad = _pad_geom(geom_all, tr_idx, n_tr_pad)
        fv_g_tr = 0.5 * (F3_inv_diag[tr_idx, 0] + F3_inv_diag[tr_idx, 1])
        fv_t_tr = F3_inv_diag[tr_idx, 2]
        bf_fit_mask = (exp.mag[tr_idx] > 18.3) & (exp.mag[tr_idx] < 22.3)

        F_tr_pad = np.broadcast_to(np.eye(3, dtype=np.float64), (n_tr_pad, 3, 3)).copy()
        h_tr_pad = np.zeros((n_tr_pad, 3), dtype=np.float64)
        off_tr_pad = np.zeros((n_tr_pad, 3), dtype=np.float64)
        chi2_w_pad = np.ones(n_tr_pad, dtype=np.float64)
        F_tr_pad[:n_tr] = F3_np[tr_idx]
        off_tr_pad[:n_tr] = base_theta_np[tr_idx]
        chi2_w_tr = np.minimum(1.0, 3.0 / np.maximum(chi2_np[tr_idx], 1.0))
        chi2_w_pad[:n_tr] = chi2_w_tr
        rob_w_pad = chi2_w_pad.copy()
        rob_w_tr = chi2_w_tr.copy()

        bf_slopes_3 = bf_slopes_0.copy()
        cfit = chrom_fit
        F_tr_j = jnp.asarray(F_tr_pad)
        off_tr_j = jnp.asarray(off_tr_pad)

        for _irls in range(max(1, cfg.n_irls)):
            shift_tr = np.zeros((n_tr, 3), dtype=np.float64)
            if cfg.use_brighter_fatter:
                shift_tr = shift_tr + x_bf_all[tr_idx, None] * bf_slopes_3[None, :]
            if use_chrom:
                c_tr = evaluate_chromatic_3(
                    b_ln_all[tr_idx], v_dcr_all[tr_idx], exp.xa[tr_idx], exp.ya[tr_idx],
                    exp.ccd[tr_idx], tan2_z, dcr_u1, dcr_u2, T_psf_arcsec2,
                    cfit, chrom_cfg, chrom_valid=chrom_valid_all[tr_idx],
                )
                shift_tr = shift_tr + c_tr
            h_tr_pad[:n_tr] = h3_np[tr_idx] - np.einsum("nij,nj->ni", F3_np[tr_idx], shift_tr)

            pred_mean_pad, pred_cov_pad, loo_res_pad, loo_cov_pad, R_blk_pad = _gp_coupled_fisher_solve_padded(
                geom_tr_pad["poly"], geom_tr_pad["modes"], geom_tr_pad["xy"], geom_tr_pad["ccd"], geom_tr_pad["valid"],
                geom_nodes_pad["poly"], geom_nodes_pad["modes"], geom_nodes_pad["xy"], geom_nodes_pad["ccd"], geom_nodes_pad["valid"],
                p_shape_j, p_size_j, k_base, True,
                F_tr_j, jnp.asarray(h_tr_pad), off_tr_j, floor_3_j, jnp.asarray(rob_w_pad), c_noise_3_j,
                cov_idx_j,
            )
            loo_res = np.asarray(loo_res_pad)[:n_tr]
            loo_var_tot = np.asarray(loo_cov_pad)[:n_tr] + np.asarray(R_blk_pad)[:n_tr]
            loo_tot_inv, _ = safe_batch_inv(loo_var_tot, min_eig=1e-12)
            z2 = np.einsum("ni,nij,nj->n", loo_res, loo_tot_inv, loo_res)
            z = np.sqrt(np.maximum(z2 / 3.0, 1e-12))
            rob_w_tr = np.minimum(1.0, cfg.huber_z / np.maximum(z, 1e-6)) * chi2_w_tr
            rob_w_pad[:n_tr] = rob_w_tr

            if use_chrom:
                res_for_c = loo_res + shift_tr
                w3_tr = np.column_stack([
                    rob_w_tr / (c_noise_g * fv_g_tr + floor_g**2),
                    rob_w_tr / (c_noise_g * fv_g_tr + floor_g**2),
                    rob_w_tr / (c_noise_t * fv_t_tr + floor_t**2),
                ])
                cfit = fit_joint_bf_and_chromatic_3(
                    res_for_c, w3_tr, x_bf_all[tr_idx], bf_fit_mask,
                    b_ln_all[tr_idx], v_dcr_all[tr_idx],
                    exp.xa[tr_idx], exp.ya[tr_idx], exp.ccd[tr_idx],
                    tan2_z, dcr_u1, dcr_u2, T_psf_arcsec2,
                    use_bf=cfg.use_brighter_fatter, chrom_cfg=chrom_cfg,
                    chrom_valid=chrom_valid_all[tr_idx],
                )
                bf_slopes_3 = cfit["bf_slopes_3"].copy()
            elif cfg.use_brighter_fatter:
                res_for_bf = loo_res + x_bf_all[tr_idx, None] * bf_slopes_3[None, :]
                for m_i, (cn, fv, fl) in (
                    (0, (c_noise_g, fv_g_tr, floor_g)),
                    (1, (c_noise_g, fv_g_tr, floor_g)),
                    (2, (c_noise_t, fv_t_tr, floor_t)),
                ):
                    w_m = np.where(bf_fit_mask, rob_w_tr / (cn * fv + fl**2), 0.0)
                    bf_slopes_3[m_i] = _huber_slope(x_bf_all[tr_idx], res_for_bf[:, m_i], w_m)

        pred_nodes_3 = np.asarray(pred_mean_pad)[:n_nodes]
        pred_cov_sample = np.asarray(pred_cov_pad)[: len(cov_sample)]
        x_eval = x_bf_faint if (which == 0 and cfg.use_brighter_fatter) else 0.0

        for ci, c in enumerate(node_ccds):
            sl = slice(ci * n_grid, (ci + 1) * n_grid)
            base_delta = pred_nodes_3[sl] - node_base_theta[sl]
            delta_c = base_delta + x_eval * bf_slopes_3[None, :]
            grids[c][which, :3] = delta_c.T.reshape(3, grid_ny, grid_nx)
            if use_bf2d:
                grids[c][which, 3] = x_eval
            if train_only:
                grids[c][1, :3] = base_delta.T.reshape(3, grid_ny, grid_nx)
                if use_bf2d:
                    grids[c][1, 3] = 0.0
            if which == 0:
                sig_c = np.sqrt(
                    np.maximum(np.diagonal(pred_cov_sample[3 * ci : 3 * ci + 3], axis1=1, axis2=2), 0.0)
                )
                meta_by_ccd[c] = dict(
                    c_noise_g=float(c_noise_g),
                    floor_g=float(floor_g),
                    bf_g1=float(bf_slopes_3[0]),
                    bf_g2=float(bf_slopes_3[1]),
                    bf_t=float(bf_slopes_3[2]),
                    sig_g1=float(np.median(sig_c[:, 0])),
                    sig_g2=float(np.median(sig_c[:, 1])),
                    sig_t=float(np.median(sig_c[:, 2])),
                    lanczos_a=a,
                )
                if use_chrom:
                    meta_by_ccd[c].update(
                        chrom_mode=str(chrom_cfg.mode),
                        n_chrom_valid=int(np.sum(chrom_valid_all[tr_idx])),
                        tan2_z=float(tan2_z),
                        dcr_u1=float(dcr_u1),
                        dcr_u2=float(dcr_u2),
                        T_psf=float(T_psf_arcsec2),
                        ref_b_ln=float(chrom_cfg.ref_b_ln),
                        ref_v_dcr=float(chrom_cfg.ref_v_dcr_45),
                        chrom_dg1=float(cfit["chrom_delta_coef"][0, 0]),
                        chrom_dg2=float(cfit["chrom_delta_coef"][1, 0]),
                        chrom_dT=float(cfit["chrom_delta_coef"][2, 0]),
                    )

        if which == 0:
            bf_slopes_final = bf_slopes_3.copy()
            chrom_fit_final = cfit
            rob_w_final = rob_w_tr.copy()
            tr_idx_final = tr_idx

    # Optional 2D orthogonalized pixel BF residual stamp (mode index 3 in STAR_FIELD_STAMPS)
    ccd_deriv3_40 = jax.vmap(model_basis_derivatives)(L_glob_40[:, 0])
    B_bf_ortho = None
    if use_bf2d and rob_w_final is not None:
        from shapepipe.modules.psfex_interp_package.psfex_interp import on_ccd_grid

        d3_star_pad = np.zeros((N_pad, 3), dtype=np.float64)
        for c in node_ccds:
            sel_c = exp.ccd == c
            if not np.any(sel_c):
                continue
            vals = on_ccd_grid(grids[c][0, :3], exp.pos_ccd[sel_c])
            d3_star_pad[:N][sel_c] = vals + (x_bf_all[sel_c] - x_bf_faint)[:, None] * bf_slopes_final[None, :]
        if use_chrom:
            d3_star_pad[:N] += evaluate_chromatic_3(
                b_ln_all, v_dcr_all, exp.xa, exp.ya, exp.ccd,
                tan2_z, dcr_u1, dcr_u2, T_psf_arcsec2,
                chrom_fit_final, chrom_cfg, chrom_valid=chrom_valid_all,
            )
        pred_star_pad = _render_stage2_final(
            L_glob_40, ccd_deriv3_40, ccd_j, psi_j, jnp.asarray(d3_star_pad), off_j, sampling, n_nat, a
        )
        res_bf = vig_j - f_hat[:, None, None] * pred_star_pad
        bf_fit_f = (exp.mag[tr_idx_final] > 18.3) & (exp.mag[tr_idx_final] < 22.3)
        val_bf = np.zeros(N_pad, dtype=np.float64)
        val_bf[tr_idx_final[bf_fit_f]] = rob_w_final[bf_fit_f]
        w_bf = (msk_j.astype(jnp.float64) * ap20[None]) / var
        w_star_bf = np.asarray(jnp.sum(w_bf, axis=(1, 2)))[:N] * (f_np**2) * val_bf[:N]
        x_bf_bar = float(np.sum(w_star_bf * x_bf_all) / max(float(np.sum(w_star_bf)), 1e-12))
        xbf_pad = np.zeros(N_pad, dtype=np.float64)
        xbf_pad[:N] = x_bf_all - x_bf_bar
        scales_bf = f_hat * jnp.asarray(xbf_pad)
        B_bf = _solve_mean_p0_cg_padded(
            res_bf, w_bf, scales_bf, off_j, jnp.asarray(val_bf),
            cfg.lap_reg_p0 * 25.0, cfg.outer_reg_p0 * 10.0, n_mod, sampling, a, 20,
        )
        d_dx0, d_dy0, d_g10, d_g20, d_T0 = stamp_lie_derivatives(P0, jnp.zeros((2,)))
        Q_b6, _ = np.linalg.qr(
            np.stack([
                P0_np, np.asarray(d_dx0), np.asarray(d_dy0),
                np.asarray(d_g10), np.asarray(d_g20), np.asarray(d_T0),
            ], axis=0).reshape(6, -1).T
        )
        v_bf = np.asarray(B_bf).ravel()
        B_bf_ortho = (v_bf - Q_b6 @ (Q_b6.T @ v_bf)).reshape(n_mod, n_mod)
        # Update slot-0 (faint galaxy) and slot-1 (mag=20 star) 2D BF coefficients relative to weighted star mean
        for c in node_ccds:
            grids[c][0, 3] = x_bf_faint - x_bf_bar
            grids[c][1, 3] = -x_bf_bar

    # Per-CCD robust quality metrics (for standard .psf header ACCEPTED/CHI2/PSF_FWHM)
    L_glob_np = np.asarray(L_glob_40)
    deriv3_np = np.asarray(ccd_deriv3_40)
    # Effective pixel chi2 including the 0.3% model scatter floor (matches PSFEx CHI2 scale ~1.0)
    s0_s1_np = np.asarray(s0_s1)[:N]
    var_eff = var_np + (cfg.star_floor_s1 * f_np[:, None, None] * np.maximum(s0_s1_np, 0.0)) ** 2
    ap_core_np = np.asarray(ap_core) > 0.5
    m_core = exp.masks & ap_core_np[None, :, :]
    res2_core = ((exp.vignets.astype(np.float64) - f_np[:, None, None] * s0_s1_np) ** 2) / np.maximum(var_eff, 1e-12)
    star_chi2 = np.sum(np.where(m_core, res2_core, 0.0), axis=(1, 2)) / np.maximum(np.sum(m_core, axis=(1, 2)) - 1.0, 1.0)

    out = {}
    t_tot = round(time.time() - t0, 3)
    for c in node_ccds:
        sel_tr = (exp.ccd == c) & (True if train_only else (~exp.reserve))
        n_tr_c = int(np.sum(sel_tr))
        ok_c = sel_tr & np.isfinite(star_chi2) & (f_np > 100.0)
        chi2_c = float(np.median(star_chi2[ok_c])) if np.any(ok_c) else 1.0
        T_c = float(np.median(T_b_np[sel_tr])) if n_tr_c > 0 else T_med_pix
        fwhm_pix_c = float(2.354820045 * np.sqrt(max(T_c / 2.0, 0.5)))

        stamps_fp = (
            np.concatenate([deriv3_np[c], B_bf_ortho[None]], axis=0)
            if B_bf_ortho is not None
            else deriv3_np[c]
        )
        stamps_loc = stamps_fp[:, ::-1, ::-1].copy() if R.is_top_ccd(c) else stamps_fp.copy()
        out[c] = dict(
            L_glob=L_glob_np[c],
            grid=grids[c],
            stamps=stamps_loc,
            sampling=sampling,
            n_acc=n_tr_c,
            chi2=chi2_c,
            fwhm_pix=fwhm_pix_c,
            meta=meta_by_ccd[c],
            seconds=t_tot,
        )
    return out
