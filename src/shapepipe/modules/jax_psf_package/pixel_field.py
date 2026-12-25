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
  - Delegates to the shared ``gp_kernel.solve_stage2_fisher_gp`` engine (1D-marginal
    adaptive moments, Schur-complement 3x3 pixel Fisher, Empirical Bayes, fast
    3x(N x N) Block-Jacobi PCG coupled Fisher GP on CPU LAPACK or GPU JAX,
    flux-linear brighter-fatter with exact F -> 0 asymptote, optional 12-param
    MegaCam WFC chromatic + Maunakea DCR layer, exact LOO, and Sigma_PSF(x)).
"""

from dataclasses import dataclass, field, replace
import time
from types import SimpleNamespace
from typing import Optional

import numpy as np

from shapepipe.modules.jax_psf_package import cpu_kernels as ck
from shapepipe.modules.jax_psf_package.chromatic import (
    ChromaticConfig,
    resolve_exposure_chromatic,
)
from shapepipe.modules.jax_psf_package.cpu_kernels import (
    CCD_STAR_BUCKETS,
    N_CCDS_FULL,
    STAR_BUCKETS,
    centered_real_dft_matrix,
    next_bucket,
    orthogonalize_against_base6,
)
from shapepipe.modules.jax_psf_package.data import ExposureData
from shapepipe.modules.jax_psf_package.gp_kernel import (
    BF_X_FAINT,
    build_geometry_arrays,
    flux_linear_bf_coord,
    safe_batch_inv,
    solve_stage2_fisher_gp,
)
from shapepipe.modules.jax_psf_package.optics_prior import (
    fp_poly_design,
    load_optics_prior,
    prepare_stage2_optics_context,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R
from shapepipe.modules.psfex_reg_package import star_fit


def __getattr__(name: str):
    if name in ("_precompute_ccd_lanczos", "_solve_joint_40ccd_pcg"):
        from shapepipe.modules.jax_psf_package import render

        val = getattr(render, name)
        globals()[name] = val
        return val
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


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
    fp_poly_deg_s1: int = 8         # Stage-1 focal-plane polynomial degree (8 default; 4 reduced-DOF)

    # Stage 2: Unified Fisher-optimal cross-CCD GP + brighter-fatter + chromatic
    kernel: str = "aniso_exp"       # "exp" | "aniso_exp" | "vonkarman" | "aniso_vonkarman"
    use_shared_optics: bool = False # True replaces per-exposure poly8+CCD jumps with shared 40-CCD optics prior
    optics_prior_path: Optional[str] = None
    optics_k_dyn: int = 16
    optics_poly_deg: int = 4
    optics_ccd_res_scale: float = 0.4
    eb_max_stars: int = 1024        # CCD-stratified EB subsample size (0 uses all training stars)
    aperture_sigma_mult: float = 4.5
    n_irls: int = 2
    huber_z: float = 3.5
    shape_floor: float = 0.0022
    size_floor: float = 0.0115
    use_brighter_fatter: bool = True
    eval_bf_at_star_flux: bool = True
    bf_2d_stage1: bool = True       # orthogonalized 2D pixel BF residual stamp on top of Stage 2
    chromatic: ChromaticConfig = field(default_factory=ChromaticConfig)


def _ellipticity_part_jax(x):
    """Exact orthogonal projection onto the 90-degree antisymmetric (spin-2) subspace."""
    import jax.numpy as jnp

    r1 = jnp.rot90(x, 1, axes=(-2, -1))
    r2 = jnp.rot90(x, 2, axes=(-2, -1))
    r3 = jnp.rot90(x, 3, axes=(-2, -1))
    return 0.25 * (x - r1 + r2 - r3)


_Q_DFT_CACHE_NP = {}
_Q_DFT_CACHE_JAX = {}


def _get_real_dft(n_v: int, *, use_cpu: bool = False):
    if n_v not in _Q_DFT_CACHE_NP:
        _Q_DFT_CACHE_NP[n_v] = centered_real_dft_matrix(n_v)
    if use_cpu:
        return _Q_DFT_CACHE_NP[n_v]
    if n_v not in _Q_DFT_CACHE_JAX:
        import jax.numpy as jnp

        Q, freq, par = _Q_DFT_CACHE_NP[n_v]
        _Q_DFT_CACHE_JAX[n_v] = (jnp.asarray(Q), freq, jnp.asarray(par))
    return _Q_DFT_CACHE_JAX[n_v]


_SPATIAL_PRIOR_CACHE_NP = {}
_SPATIAL_PRIOR_CACHE_JAX = {}


def _get_spatial_prior_eig(
    ccd_rms_shape: tuple,
    ccd_rms_size: tuple,
    fp_poly_rms: float,
    fp_poly_deg: int = 8,
    *,
    use_cpu: bool = False,
):
    """Precompute and cache eigendecompositions and Woodbury factors of 240x240 spatial priors."""
    key = (tuple(ccd_rms_shape), tuple(ccd_rms_size), float(fp_poly_rms), int(fp_poly_deg))
    if key not in _SPATIAL_PRIOR_CACHE_NP:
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

        def _eig_and_woodbury(ccd_rms):
            c0, l0, q0 = ccd_rms
            d_diag = np.tile([c0, l0, l0, q0, q0, q0], N_CCDS_FULL) ** 2 + 1e-10
            P = K_fp + np.diag(d_diag)
            w, V = np.linalg.eigh(0.5 * (P + P.T))
            # Exact Woodbury: (D + Phi Phi^T)^{-1} = D^{-1} - U U^T with U = D^{-1} Phi L_W^{-T}
            d_inv = 1.0 / d_diag
            Dinv_Phi = d_inv[:, None] * Phi
            W_mat = np.eye(Phi.shape[1], dtype=np.float64) + Phi.T @ Dinv_Phi
            L_w = np.linalg.cholesky(0.5 * (W_mat + W_mat.T))
            U = np.linalg.solve(L_w, Dinv_Phi.T).T
            return (
                np.ascontiguousarray(V, dtype=np.float64),
                np.ascontiguousarray(1.0 / np.maximum(w, 1e-12), dtype=np.float64),
                np.ascontiguousarray(d_inv, dtype=np.float64),
                np.ascontiguousarray(U, dtype=np.float64),
            )

        _SPATIAL_PRIOR_CACHE_NP[key] = (*_eig_and_woodbury(ccd_rms_shape), *_eig_and_woodbury(ccd_rms_size))

    if use_cpu:
        return _SPATIAL_PRIOR_CACHE_NP[key]
    if key not in _SPATIAL_PRIOR_CACHE_JAX:
        import jax.numpy as jnp

        _SPATIAL_PRIOR_CACHE_JAX[key] = tuple(jnp.asarray(a, dtype=jnp.float64) for a in _SPATIAL_PRIOR_CACHE_NP[key])
    return _SPATIAL_PRIOR_CACHE_JAX[key]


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


def _calibrate_pixel_priors(
    P0_var: np.ndarray, sigma_psf_nat: float, cfg: Rung2NonAffineConfig, *, use_cpu: bool = False
):
    """Build smooth radial envelope ``W_env`` and calibrated whitened prior scalars + Fourier OTF."""
    n_v = P0_var.shape[-1]
    if use_cpu:
        _, _, dg1_np, dg2_np, dlnT_np = ck.stamp_lie_derivatives(
            np.asarray(P0_var, dtype=np.float64), np.zeros((2,), dtype=np.float64)
        )
    else:
        import jax.numpy as jnp
        from shapepipe.modules.jax_psf_package import render

        _, _, dg1, dg2, dlnT = render.stamp_lie_derivatives(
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

    Q_dft, freq, par = _get_real_dft(n_v, use_cpu=use_cpu)
    bw = cfg.fft_eta * max(float(sigma_psf_nat), 0.8)
    f_phys = freq.astype(np.float64) / (n_v * cfg.sampling)
    otf_pen = np.expm1(np.minimum(2.0 * (np.pi * bw) ** 2 * (f_phys[:, None] ** 2 + f_phys[None, :] ** 2), 20.0))
    W_base_real = np.minimum(cfg.kappa_fft * otf_pen, float(cfg.fft_wmax))

    s_sh = float(1.0 / (cfg.prior_scale_shape * max(Z_sh, 1e-20)))
    s_sz = float(1.0 / (cfg.prior_scale_size * max(Z_sz, 1e-20)))
    if use_cpu:
        return (
            np.asarray(W_env, dtype=np.float64),
            s_sh,
            s_sz,
            np.asarray(W_base_real, dtype=np.float64),
            Q_dft,
            par,
        )
    import jax.numpy as jnp

    return (
        jnp.asarray(W_env, dtype=jnp.float64),
        s_sh,
        s_sz,
        jnp.asarray(W_base_real, dtype=jnp.float64),
        Q_dft,
        par,
    )


def _initial_mean_psf_fast(
    exp: ExposureData, tr_sel: np.ndarray, sampling: float, n_mod: int, a: int, *, use_cpu: bool = False
) -> np.ndarray:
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
    if use_cpu:
        shifted = ck.fourier_shift_2d(normed, 12, -exp.offsets_fp[tr_sel][good])
        med_nat = np.maximum(np.median(shifted, axis=0), 0.0)
        med_nat /= max(float(med_nat.sum()), 1e-12)
        if sampling == 1.0 and n_mod == n_nat:
            return med_nat
        up = np.maximum(
            ck.render_lanczos_batch(med_nat[None], np.zeros((1, 2)), 1.0 / sampling, n_mod, a)[0], 0.0
        )
        ren_nat = ck.render_lanczos_batch(up[None], np.zeros((1, 2)), sampling, n_nat, a)[0]
        return up / max(float(ren_nat.sum()), 1e-12)

    import jax.numpy as jnp
    from shapepipe.modules.jax_psf_package import render

    n_g = len(normed)
    n_b = next_bucket(n_g, STAR_BUCKETS)
    norm_pad = np.zeros((n_b, n_nat, n_nat), dtype=np.float64)
    off_pad = np.zeros((n_b, 2), dtype=np.float64)
    norm_pad[:n_g] = normed
    off_pad[:n_g] = -exp.offsets_fp[tr_sel][good]
    shifted = np.asarray(render.fourier_shift_2d(jnp.asarray(norm_pad), 12, jnp.asarray(off_pad)))[:n_g]
    med_nat = np.maximum(np.median(shifted, axis=0), 0.0)
    med_nat /= max(float(med_nat.sum()), 1e-12)
    if sampling == 1.0 and n_mod == n_nat:
        return med_nat
    up = np.maximum(
        np.asarray(render.render_lanczos_batch(jnp.asarray(med_nat)[None], jnp.zeros((1, 2)), 1.0 / sampling, n_mod, a)[0]),
        0.0,
    )
    ren_nat = np.asarray(render.render_lanczos_batch(jnp.asarray(up)[None], jnp.zeros((1, 2)), sampling, n_nat, a)[0])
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

    vig_crop = exp.vignets[:, sl, sl][tr_idx].astype(np.float64)
    msk_crop = exp.masks[:, sl, sl][tr_idx].astype(np.float64)
    s0_crop = s0_p0_np[:, sl, sl][tr_idx]
    var_crop = var_np[:, sl, sl][tr_idx]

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

    import jax.numpy as jnp

    return (
        jnp.asarray(res_c),
        jnp.asarray(w_eff_c),
        jnp.asarray(f_c),
        jnp.asarray(psi_c),
        jnp.asarray(off_c),
        jnp.asarray(valid_c),
    )


def _prepare_padded_arrays(exp: ExposureData, cfg: Rung2NonAffineConfig, *, use_cpu: bool = False) -> dict:
    """Build exposure arrays and precomputed 1D Lanczos matrices once per exposure."""
    n_nat = exp.stamp_size
    sampling = float(cfg.sampling)
    a = int(cfg.lanczos_a)
    n_mod = int(round((n_nat - 1) / sampling)) + 1
    if n_mod % 2 == 0:
        n_mod += 1

    N = exp.n_stars
    yy, xx = np.mgrid[:n_nat, :n_nat]
    ap20_np = (np.hypot(xx - n_nat // 2, yy - n_nat // 2) <= 20.0).astype(np.float64)
    alpha_all = 1.0 / (1.0 + (np.clip(exp.snr, 1.0, 2000.0) * cfg.star_floor_s1) ** 2)

    if use_cpu:
        kx_all, ky_all = ck.precompute_lanczos_1d(exp.offsets_fp, n_mod, n_nat, sampling, a)
        kx_zero, ky_zero = ck.precompute_lanczos_1d(np.zeros((1, 2), dtype=np.float64), n_mod, n_nat, sampling, a)
        return dict(
            use_cpu=True, sampling=sampling, lanczos_a=a, n_nat=n_nat, n_mod=n_mod, N_pad=N,
            msk_j=np.asarray(exp.masks, dtype=bool),
            sky_var_j=np.asarray(exp.sky_std**2, dtype=np.float64),
            inv_gain_j=np.asarray(1.0 / exp.gain, dtype=np.float64),
            off_j=np.asarray(exp.offsets_fp, dtype=np.float64),
            ccd_j=np.asarray(exp.ccd, dtype=np.int32),
            psi_j=np.asarray(R.ortho_design(exp.u_fp, exp.v_fp), dtype=np.float64),
            kx_all=kx_all, ky_all=ky_all, kx_zero=kx_zero, ky_zero=ky_zero,
            alpha_all=alpha_all, ap20=ap20_np,
        )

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

    import jax.numpy as jnp
    from shapepipe.modules.jax_psf_package import render

    off_j = jnp.asarray(off_pad)
    kx_all, ky_all = render.precompute_lanczos_1d(off_j, n_mod, n_nat, sampling, a)
    kx_zero, ky_zero = render.precompute_lanczos_1d(jnp.zeros((1, 2), dtype=jnp.float64), n_mod, n_nat, sampling, a)

    return dict(
        use_cpu=False, sampling=sampling, lanczos_a=a, n_nat=n_nat, n_mod=n_mod, N_pad=N_pad,
        msk_j=jnp.asarray(msk_pad), sky_var_j=jnp.asarray(sky_var_pad),
        inv_gain_j=jnp.asarray(inv_gain_pad), off_j=off_j,
        ccd_j=jnp.asarray(ccd_pad), psi_j=jnp.asarray(psi_pad),
        kx_all=kx_all, ky_all=ky_all, kx_zero=kx_zero, ky_zero=ky_zero,
        alpha_all=alpha_all, ap20=jnp.asarray(ap20_np),
    )


def _backend_ops(use_cpu: bool) -> SimpleNamespace:
    """Backend dispatch table unifying CPU (NumPy/SciPy) and GPU (JAX) execution paths."""
    if use_cpu:
        def _build_L40(P0, dL, n_mod, v_start, v_end, sampling, n_nat, a):
            L = np.zeros((N_CCDS_FULL, 6, n_mod, n_mod), dtype=np.float64)
            L[:, 0] = P0[None]
            L[:, :, v_start:v_end, v_start:v_end] += dL
            piston = ck.render_lanczos_batch(L[:, 0], np.zeros((N_CCDS_FULL, 2)), sampling, n_nat, a)
            return L / np.maximum(np.sum(piston, axis=(1, 2)), 0.5)[:, None, None, None]

        def _update_p0_u1(P0, dP0, u_1, W_env, v_start, v_end, kx_zero, ky_zero):
            u1_mean0 = np.mean(u_1[:, 0], axis=0)
            P0_new = (P0 + dP0).copy()
            P0_new[v_start:v_end, v_start:v_end] += u1_mean0 * W_env
            p0_sum = float(np.sum(ck.render_single_stamp(P0_new, kx_zero, ky_zero)))
            u_warm = u_1.copy()
            u_warm[:, 0] -= u1_mean0[None]
            return P0_new / max(p0_sum, 1e-12), u_warm

        return SimpleNamespace(
            use_cpu=True,
            f64=np.float64,
            sum=lambda x: float(np.sum(x)),
            pad=lambda arr, n_pad: np.asarray(arr, dtype=np.float64),
            as_arr=lambda x: np.asarray(x, dtype=np.float64),
            to_np=lambda x, n=None: x if n is None else x[:n],
            render_single=ck.render_single_stamp,
            render_ccd=ck.render_ccd_basis,
            render_stage2=ck.render_stage2,
            flux_var=ck.flux_and_smooth_var,
            cg_img=ck.solve_weighted_pixel_image_cg,
            moments=ck.adaptive_moments,
            basis_moments=ck.basis_moments,
            resample_zero=ck.resample_basis_zero_offset,
            schur_fisher=ck.schur_fisher_core3_cpu,
            deriv3_40=lambda p40: ck.model_basis_derivatives_40(p40),
            build_L40=_build_L40,
            update_p0_u1=_update_p0_u1,
        )

    import jax
    import jax.numpy as jnp
    from shapepipe.modules.jax_psf_package import gp_jax, render

    def _pad_j(arr, n_pad):
        a = np.asarray(arr, dtype=np.float64)
        if a.shape[0] == n_pad:
            return jnp.asarray(a)
        buf = np.zeros((n_pad, *a.shape[1:]), dtype=np.float64)
        buf[: a.shape[0]] = a
        return jnp.asarray(buf)

    def _build_L40_j(P0, dL, n_mod, v_start, v_end, sampling, n_nat, a):
        L_p0 = jnp.zeros((N_CCDS_FULL, 6, n_mod, n_mod), dtype=jnp.float64).at[:, 0].set(P0[None])
        L = L_p0.at[:, :, v_start:v_end, v_start:v_end].add(dL)
        piston = render.render_lanczos_batch(L[:, 0], jnp.zeros((N_CCDS_FULL, 2)), sampling, n_nat, a)
        return L / jnp.maximum(jnp.sum(piston, axis=(1, 2)), 0.5)[:, None, None, None]

    def _update_p0_u1_j(P0, dP0, u_1, W_env, v_start, v_end, kx_zero, ky_zero):
        u1_mean0 = jnp.mean(u_1[:, 0], axis=0)
        P0_new = (P0 + dP0).at[v_start:v_end, v_start:v_end].add(u1_mean0 * W_env)
        p0_sum = float(jnp.sum(render.render_single_stamp_with_mats(P0_new, kx_zero, ky_zero)))
        return P0_new / max(p0_sum, 1e-12), u_1.at[:, 0].add(-u1_mean0[None])

    return SimpleNamespace(
        use_cpu=False,
        f64=jnp.float64,
        sum=lambda x: float(jnp.sum(x)),
        pad=_pad_j,
        as_arr=lambda x: jnp.asarray(x, dtype=jnp.float64),
        to_np=lambda x, n=None: np.asarray(x) if n is None else np.asarray(x)[:n],
        render_single=render.render_single_stamp_with_mats,
        render_ccd=render.render_ccd_basis_with_mats,
        render_stage2=render.render_stage2_with_mats,
        flux_var=gp_jax.flux_and_smooth_var_jax,
        cg_img=render.solve_weighted_pixel_image_cg_with_mats,
        moments=render.jax_adaptive_moments,
        basis_moments=_basis_moments_chunked,
        resample_zero=render.resample_basis_zero_offset,
        schur_fisher=gp_jax.schur_fisher_core3_padded,
        deriv3_40=lambda p40: jax.vmap(render.model_basis_derivatives)(p40),
        build_L40=_build_L40_j,
        update_p0_u1=_update_p0_u1_j,
    )


def _fit_mean_psf(
    exp: ExposureData,
    cfg: Rung2NonAffineConfig,
    tr_base: np.ndarray,
    pre: Optional[dict] = None,
    *,
    backend: str = "auto",
) -> dict:
    """Exposure-mean PSF ``P0`` on the oversampled grid, with the arrays it is fitted from."""
    use_cpu = pre["use_cpu"] if pre is not None else ck.use_cpu_backend(backend)
    base = _prepare_padded_arrays(exp, cfg, use_cpu=use_cpu) if pre is None else pre
    ops = _backend_ops(use_cpu)
    N, n_mod, N_pad = exp.n_stars, base["n_mod"], base["N_pad"]
    sampling, a = base["sampling"], base["lanczos_a"]

    vig_j = ops.pad(exp.vignets.astype(np.float64), N_pad)
    P0_init = ops.as_arr(_initial_mean_psf_fast(exp, tr_base, sampling, n_mod, a, use_cpu=use_cpu))
    s0_init = ops.render_single(P0_init, base["kx_all"], base["ky_all"])
    f_hat, var, chi2_init = ops.flux_var(vig_j, base["msk_j"], s0_init, base["sky_var_j"], base["inv_gain_j"])

    f_np, chi2_np = ops.to_np(f_hat, N), ops.to_np(chi2_init, N)
    tr_p0_ok = tr_base & (f_np > 100.0) & np.isfinite(chi2_np)
    r2_cut = np.percentile(chi2_np[tr_p0_ok], 92) if np.any(tr_p0_ok) else 1e6
    val_p0 = (tr_p0_ok & (chi2_np <= r2_cut)).astype(np.float64) * base["alpha_all"]

    w_p0 = (base["msk_j"].astype(ops.f64) * base["ap20"][None]) / var
    P0 = ops.cg_img(
        vig_j, w_p0, f_hat, base["kx_all"], base["ky_all"], ops.pad(val_p0, N_pad),
        cfg.lap_reg_p0, cfg.outer_reg_p0, sampling, cfg.n_cg_p0,
    )
    p0_nat0 = ops.render_single(P0, base["kx_zero"], base["ky_zero"])
    p0_sum = ops.sum(p0_nat0)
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
    backend: str = "auto",
):
    """The exposure with each star's leftover sky taken off its stamp.

    The sky is the star's own: the 3-sigma clipped mean, beyond
    ``SKY_MIN_RADIUS``, of the stamp minus the exposure's mean PSF at the star's
    flux. The mean PSF is fitted within 20 pixels, so that mean also holds the
    star's own light farther out, which grows with its flux: a straight line in
    flux over the exposure's fitted stars gives it, and it stays in the stamp.
    The sky does not depend on how the image's background was made.
    """
    use_cpu = ck.use_cpu_backend(backend)
    ops = _backend_ops(use_cpu)
    pre = _prepare_padded_arrays(exp, cfg, use_cpu=use_cpu)
    m = _fit_mean_psf(exp, cfg, tr_base, pre=pre)
    N = exp.n_stars
    model = ops.render_single(m["P0"], m["kx_all"], m["ky_all"])
    flux_all, _, _ = ops.flux_var(m["vig_j"], m["msk_j"], model, m["sky_var_j"], m["inv_gain_j"])
    rest = exp.vignets - ops.to_np(flux_all[:, None, None] * model, N)
    flux = ops.to_np(flux_all, N)
    x = np.arange(exp.stamp_size) - exp.stamp_size // 2
    outskirts = exp.masks & (np.hypot(x[None, :], x[:, None]) > SKY_MIN_RADIUS)
    sky = np.zeros((N, 1, 1))
    for _ in range(6):
        k = outskirts & (np.abs(rest - sky) < 3.0 * exp.sky_std[:, None, None])
        sky = np.sum(rest * k, axis=(1, 2), keepdims=True) / np.maximum(np.sum(k, axis=(1, 2), keepdims=True), 1)
    level = sky[:, 0, 0]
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
    out_exp = replace(exp, vignets=np.where(exp.masks, exp.vignets - sky, 0.0).astype(np.float32))
    return (out_exp, pre) if _return_pre else out_exp


def fit_rung2_stage1(
    exp: ExposureData,
    cfg: Rung2NonAffineConfig,
    tr_base: np.ndarray,
    *,
    pre: Optional[dict] = None,
    backend: str = "auto",
) -> dict:
    """Run Stage 1 of standalone zero-PSFEx non-affine 40-CCD pixel PSF (``P_0`` + ``L_glob_40``).

    Returns exposure arrays, precomputed Lanczos ``(kx, ky)``, ``L_glob_40``,
    ``P0``, Stage-1 native predictions ``s0_s1``, and Stage-1 diagnostics.
    """
    t0 = time.time()
    m = _fit_mean_psf(exp, cfg, tr_base, pre=pre, backend=backend)
    use_cpu = m["use_cpu"]
    ops = _backend_ops(use_cpu)
    P0, sampling, a, n_nat, n_mod, N_pad = (m[k] for k in ("P0", "sampling", "lanczos_a", "n_nat", "n_mod", "N_pad"))
    vig_j, msk_j, sky_var_j, inv_gain_j = (m[k] for k in ("vig_j", "msk_j", "sky_var_j", "inv_gain_j"))
    off_j, ccd_j, psi_j, ap20 = (m[k] for k in ("off_j", "ccd_j", "psi_j", "ap20"))
    kx_all, ky_all, kx_zero, ky_zero = (m[k] for k in ("kx_all", "ky_all", "kx_zero", "ky_zero"))
    alpha_all = m["alpha_all"]
    N = exp.n_stars
    n_c = min(int(cfg.n_nat_var), n_nat)
    n_c += (n_c % 2 == 0)
    n_v = min(n_mod, int(np.ceil((n_c - 1 + 2 * a) / sampling)) + 1)
    if n_v % 2 == 0:
        n_v = min(n_mod, n_v + 1)
    if n_v % 2 == 0:
        n_v -= 1
    v_start, v_end = (n_mod - n_v) // 2, (n_mod - n_v) // 2 + n_v

    _, _, T_p0_init = ops.moments(m["p0_nat"])
    sigma_psf_nat = float(np.sqrt(max(float(T_p0_init[0]) / 2.0, 0.7)))

    s0_p0 = ops.render_single(P0, kx_all, ky_all)
    f_hat, var, _ = ops.flux_var(vig_j, msk_j, s0_p0, sky_var_j, inv_gain_j)
    t_p0 = time.time() - t0

    # Stage 1b: Joint 40-CCD Bayesian non-affine pixel field Delta L_{c,m}
    P0_np = ops.to_np(P0)
    W_env, s_sh, s_sz, W_base_real, Q_dft, par = _calibrate_pixel_priors(
        P0_np[v_start:v_end, v_start:v_end], sigma_psf_nat, cfg, use_cpu=use_cpu
    )
    V_sh, lam_sh_sp, d_inv_sh, U_sh, V_sz, lam_sz_sp, d_inv_sz, U_sz = _get_spatial_prior_eig(
        cfg.ccd_rms_shape, cfg.ccd_rms_size, cfg.fp_poly_rms, cfg.fp_poly_deg_s1, use_cpu=use_cpu
    )
    f_np, var_np, s0_p0_np = ops.to_np(f_hat, N), ops.to_np(var, N), ops.to_np(s0_p0, N)
    tr_s1_idx = np.flatnonzero(tr_base & (f_np > 100.0) & np.all(np.isfinite(var_np), axis=(1, 2)))
    rob_w_s1 = np.ones(len(tr_s1_idx), dtype=np.float64)

    if use_cpu:
        ccd_lanczos = ck.prepare_ccd_lanczos_cpu(exp, tr_s1_idx, n_c, n_v, sampling, a)

        def _pcg_pass(f_cur, var_cur, rob_w, s0_cur, u_init, maxiter):
            return ck.solve_joint_40ccd_pcg_cpu(
                ccd_lanczos, exp, tr_s1_idx, f_cur, var_cur, rob_w, s0_cur, n_c, cfg.star_floor_s1,
                V_sh, lam_sh_sp, d_inv_sh, U_sh, V_sz, lam_sz_sp, d_inv_sz, U_sz,
                W_env, s_sh, s_sz, W_base_real, Q_dft, par, u_init, maxiter,
            )
    else:
        from shapepipe.modules.jax_psf_package import render

        kx_c = ky_c = None

        def _pcg_pass(f_cur, var_cur, rob_w, s0_cur, u_init, maxiter):
            nonlocal kx_c, ky_c
            res_c, w_eff_c, f_c, psi_c, off_c, _ = _pack_ccd_tensors(
                exp, tr_s1_idx, f_cur, var_cur, rob_w, s0_cur, n_c, cfg.star_floor_s1
            )
            if kx_c is None:
                kx_c, ky_c = render._precompute_ccd_lanczos(off_c, n_v, n_c, sampling, a)
            return render._solve_joint_40ccd_pcg(
                res_c, w_eff_c, f_c, psi_c, kx_c, ky_c,
                V_sh, lam_sh_sp, V_sz, lam_sz_sp,
                W_env, s_sh, s_sz, W_base_real, Q_dft, par, n_v, u_init, maxiter,
            )

    u_zero = ops.as_arr(np.zeros((N_CCDS_FULL, 6, n_v, n_v), dtype=np.float64))
    dL_1, u_1, rel_res_1 = _pcg_pass(f_np, var_np, rob_w_s1, s0_p0_np, u_zero, cfg.n_pcg_pass1)

    L_glob_1 = ops.build_L40(P0, dL_1, n_mod, v_start, v_end, sampling, n_nat, a)
    s0_1 = ops.render_ccd(L_glob_1, ccd_j, psi_j, kx_all, ky_all)
    f_hat, var, chi2_1 = ops.flux_var(vig_j, msk_j, s0_1, sky_var_j, inv_gain_j)

    chi2_1_np, f_np, var_np = ops.to_np(chi2_1, N), ops.to_np(f_hat, N), ops.to_np(var, N)
    rob_w_s1 = np.minimum(1.0, 3.0 / np.maximum(chi2_1_np[tr_s1_idx], 1.0)) * (
        (chi2_1_np[tr_s1_idx] < 25.0) & np.isfinite(chi2_1_np[tr_s1_idx])
    )
    val_p0_2 = np.zeros(N, dtype=np.float64)
    val_p0_2[tr_s1_idx] = rob_w_s1 * alpha_all[tr_s1_idx]
    dP0 = ops.cg_img(
        vig_j - f_hat[:, None, None] * s0_1,
        (msk_j.astype(ops.f64) * ap20[None]) / var,
        f_hat, kx_all, ky_all, ops.pad(val_p0_2, N_pad),
        cfg.lap_reg_p0 * 2.0, cfg.outer_reg_p0, sampling, 20,
    )
    P0, u_1_warm = ops.update_p0_u1(P0, dP0, u_1, W_env, v_start, v_end, kx_zero, ky_zero)
    s0_p0_2 = ops.to_np(ops.render_single(P0, kx_all, ky_all), N)

    dL_2, _, rel_res_2 = _pcg_pass(f_np, var_np, rob_w_s1, s0_p0_2, u_1_warm, cfg.n_pcg_pass2)
    L_glob_40 = ops.build_L40(P0, dL_2, n_mod, v_start, v_end, sampling, n_nat, a)
    s0_s1 = ops.render_ccd(L_glob_40, ccd_j, psi_j, kx_all, ky_all)
    t_s1 = time.time() - t0

    return dict(
        use_cpu=use_cpu, L_glob_40=L_glob_40, P0=P0, s0_s1=s0_s1,
        vig_j=vig_j, msk_j=msk_j, sky_var_j=sky_var_j, inv_gain_j=inv_gain_j,
        off_j=off_j, ccd_j=ccd_j, psi_j=psi_j,
        kx_all=kx_all, ky_all=ky_all, kx_zero=kx_zero, ky_zero=ky_zero,
        ap20=ap20, n_mod=n_mod, n_nat=n_nat, N_pad=N_pad, sampling=sampling, lanczos_a=a,
        stage1_diag=dict(
            rel_res_1=float(rel_res_1), rel_res_2=float(rel_res_2),
            t_p0=round(t_p0, 3), t_s1=round(t_s1, 3),
        ),
    )


def fit_2d_bf_stamp_stage1(
    exp: ExposureData,
    s1: dict,
    pred_star_pad,
    f_hat,
    var,
    f_np: np.ndarray,
    tr_idx: np.ndarray,
    rob_w_tr: np.ndarray,
    cfg: Rung2NonAffineConfig,
) -> tuple[np.ndarray, float]:
    """Fit the FWL-centered 2D pixel brighter-fatter residual stamp orthogonal to base 6."""
    use_cpu = bool(s1.get("use_cpu", False))
    ops = _backend_ops(use_cpu)
    x_bf_all = flux_linear_bf_coord(exp.mag)
    bf_fit_mask = (exp.mag[tr_idx] > 18.3) & (exp.mag[tr_idx] < 22.3)
    bf_tr_idx = tr_idx[bf_fit_mask]
    if len(bf_tr_idx) < 10:
        return np.zeros((s1["n_mod"], s1["n_mod"]), dtype=np.float64), 0.0

    val_bf = np.zeros(exp.n_stars, dtype=np.float64)
    val_bf[bf_tr_idx] = rob_w_tr[bf_fit_mask]
    alpha_bf = 1.0 / (1.0 + (np.clip(exp.snr[bf_tr_idx], 1.0, 2000.0) * cfg.star_floor_s1) ** 2)
    info_bf = rob_w_tr[bf_fit_mask] * alpha_bf * (f_np[bf_tr_idx] ** 2) / np.maximum(
        exp.sky_std[bf_tr_idx] ** 2 * 60.0 + f_np[bf_tr_idx] / exp.gain[bf_tr_idx], 1.0
    )
    x_bar = float(np.sum(info_bf * x_bf_all[bf_tr_idx]) / max(float(np.sum(info_bf)), 1e-12))
    B_bf = ops.cg_img(
        s1["vig_j"] - f_hat[:, None, None] * pred_star_pad,
        (s1["msk_j"].astype(ops.f64) * s1["ap20"][None]) / var,
        f_hat * ops.pad(x_bf_all - x_bar, s1["N_pad"]),
        s1["kx_all"], s1["ky_all"], ops.pad(val_bf, s1["N_pad"]),
        cfg.lap_reg_p0 * 25.0, cfg.outer_reg_p0 * 10.0, s1["sampling"], 20,
    )
    mean_stage1_p0 = np.mean(ops.to_np(s1["L_glob_40"])[:, 0], axis=0)
    return orthogonalize_against_base6(ops.to_np(B_bf), mean_stage1_p0, use_cpu=use_cpu), x_bar


def _basis_moments_chunked(
    L_nat_40,
    ccd: np.ndarray,
    psi: np.ndarray,
    chunk_size: int = 256,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute adaptive moments of linear combinations of ``L_nat_40`` in fixed chunks.

    Avoids materializing ``(N, 6, H, W)`` or ``(6840, H, W)`` stamp tensors and keeps a
    single fixed XLA batch shape across star and grid-node evaluations.
    """
    import jax.numpy as jnp
    from shapepipe.modules.jax_psf_package.render import jax_adaptive_moments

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
) -> dict:
    """Compute Stage-1 star flux/variance, base moments, Schur Fisher, star quality cut,
    geometry, and chromatic context shared by exposure fitting and ``.psf`` grid export."""
    N = exp.n_stars
    ops = _backend_ops(bool(s1.get("use_cpu", False)))
    L_glob_40, P0, s0_s1, n_nat = s1["L_glob_40"], s1["P0"], s1["s0_s1"], s1["n_nat"]

    f_hat, var, chi2_s1 = ops.flux_var(s1["vig_j"], s1["msk_j"], s0_s1, s1["sky_var_j"], s1["inv_gain_j"])
    L_nat_40 = ops.resample_zero(L_glob_40, s1["kx_zero"], s1["ky_zero"])
    g1_b, g2_b, T_b = ops.basis_moments(L_nat_40, exp.ccd, ops.to_np(s1["psi_j"], N))
    g1_0, g2_0, T_0 = ops.moments(ops.render_single(P0, s1["kx_zero"], s1["ky_zero"]))
    g1_ref, g2_ref, T_ref = float(g1_0[0]), float(g2_0[0]), max(float(T_0[0]), 1e-6)

    sig_psf = np.sqrt(max(T_ref / 2.0, 0.6))
    r_ap = float(np.clip(cfg.aperture_sigma_mult * sig_psf, 5.0, 12.0))
    F3_all, h3_all = ops.schur_fisher(s1["vig_j"], s1["msk_j"], s0_s1, f_hat, var, s1["off_j"], r_ap)
    F3_np, h3_np = ops.to_np(F3_all, N), ops.to_np(h3_all, N)
    chi2_np, f_np, P0_np = ops.to_np(chi2_s1, N), ops.to_np(f_hat, N), ops.to_np(P0)

    base_theta = np.column_stack([
        g1_b - g1_ref,
        g2_b - g2_ref,
        np.log(np.clip(T_b / T_ref, 0.25, 4.0)),
    ])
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
    geom_all = build_geometry_arrays(exp.fx, exp.fy, exp.u_fp, exp.v_fp, exp.ccd, exp.xa, exp.ya)
    use_chrom = cfg.chromatic.mode != "none"
    if use_chrom:
        g1_c40, g2_c40, _ = ops.moments(L_nat_40[:, 0])
        g_ccd_40 = np.column_stack([np.asarray(g1_c40), np.asarray(g2_c40)])
        chrom_ctx = resolve_exposure_chromatic(
            exp,
            P0_np,
            s1["sampling"],
            n_nat,
            cfg.chromatic,
            lanczos_a=s1["lanczos_a"],
            T_psf_arcsec2=T_ref * (0.187**2),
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
    *,
    backend: str = "auto",
) -> dict:
    """Fit standalone zero-PSFEx non-affine 40-CCD pixel PSF on one exposure."""
    if cfg is None:
        cfg = Rung2NonAffineConfig()
    t0 = time.time()
    use_cpu = ck.use_cpu_backend(backend)
    ops = _backend_ops(use_cpu)
    resolved_backend = "cpu" if use_cpu else "gpu"

    tr_base = (~exp.reserve) & exp.acc & (exp.mag > 18.0) & (exp.mag < 22.5) & (exp.snr > 10.0)
    te_idx = np.flatnonzero(exp.reserve)
    N = exp.n_stars

    exp, pre = without_leftover_sky(exp, cfg, tr_base, _return_pre=True, backend=resolved_backend)
    s1 = fit_rung2_stage1(exp, cfg, tr_base, pre=pre, backend=resolved_backend)
    L_glob_40, s0_s1 = s1["L_glob_40"], s1["s0_s1"]
    n_mod, N_pad = s1["n_mod"], s1["N_pad"]

    st2 = prepare_stage2_inputs(exp, s1, cfg, tr_base)
    tr_idx = np.flatnonzero(st2["good_star"])
    geom_all = st2["geom_all"]
    geom_tr_raw = {k: v[tr_idx] for k, v in geom_all.items()}
    use_chrom, chrom_ctx = st2["use_chrom"], st2["chrom_ctx"]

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
        optics_ctx=optics_ctx,
        backend=resolved_backend,
    )

    pred_tot_3, bf_slopes_3, rob_w_tr = s2["pred_mean"], s2["bf_slopes_3"], s2["rob_w_tr"]
    base_theta_np = st2["base_theta"]

    x_bf_all = flux_linear_bf_coord(exp.mag)
    delta_3 = pred_tot_3 - base_theta_np
    if cfg.use_brighter_fatter:
        x_eval = x_bf_all if cfg.eval_bf_at_star_flux else np.full_like(x_bf_all, BF_X_FAINT)
        delta_3 = delta_3 + x_eval[:, None] * bf_slopes_3[None, :]
    if use_chrom:
        delta_3 = delta_3 + chrom_ctx["shift"]

    ccd_deriv3_40 = ops.deriv3_40(L_glob_40[:, 0])
    pred_native_pad = ops.render_stage2(
        L_glob_40, ccd_deriv3_40, s1["ccd_j"], s1["psi_j"],
        ops.pad(delta_3, N_pad), s1["kx_all"], s1["ky_all"],
    )
    pred_native_fp = ops.to_np(pred_native_pad, N)

    bf_2d_ortho = np.zeros((n_mod, n_mod), dtype=np.float64)
    if cfg.use_brighter_fatter and cfg.bf_2d_stage1:
        if cfg.eval_bf_at_star_flux:
            pred_star_pad = pred_native_pad
        else:
            d3_star = pred_tot_3 - base_theta_np + x_bf_all[:, None] * bf_slopes_3[None, :]
            if use_chrom:
                d3_star = d3_star + chrom_ctx["shift"]
            pred_star_pad = ops.render_stage2(
                L_glob_40, ccd_deriv3_40, s1["ccd_j"], s1["psi_j"],
                ops.pad(d3_star, N_pad), s1["kx_all"], s1["ky_all"],
            )
        bf_2d_ortho, x_bar = fit_2d_bf_stamp_stage1(
            exp, s1, pred_star_pad, st2["f_hat"], st2["var"], st2["f_np"], tr_idx, rob_w_tr, cfg
        )
        bf_nat_fp = ops.to_np(ops.render_single(ops.as_arr(bf_2d_ortho), s1["kx_all"], s1["ky_all"]), N)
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
        shared_optics=cfg.use_shared_optics, k_dyn=cfg.optics_k_dyn,
        poly_deg=cfg.optics_poly_deg, optics_file=str(cfg.optics_prior_path or ""),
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
        bf_2d_ortho=bf_2d_ortho,
        eb_noise=s2["eb_noise"],
        hyper=dict(shape=s2["hyper"]["shape"], size=s2["hyper"]["size"]),
        stage1_diag=diag,
        seconds=round(t_tot, 3),
    )
