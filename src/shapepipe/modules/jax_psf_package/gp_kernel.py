"""40-CCD FOCAL-PLANE GAUSSIAN PROCESS, FISHER SUFFICIENT STATISTICS, AND STAGE-2 SOLVER.

Unified GP and Schur-complement pixel-Fisher engine shared across CPU (exact-size
LAPACK in ``cpu_kernels``) and GPU (bucket-padded JIT in ``gp_jax``):
- Focal-plane polynomial + per-CCD Legendre jumps + wind-anisotropic cross-CCD
  atmospheric GP kernels (exponential, von Karman),
- Empirical Bayes hyperparameter & noise calibration with precomputed fixed
  covariance blocks and deterministic CCD-stratified subsampling,
- Fast exact 3 x (N x N) Block-Jacobi Preconditioned CG coupled 3x3 Fisher GP
  solver (9x fewer flops and 3x lower memory than dense 3N x 3N Cholesky while
  matching coupled posterior means to < 1e-9),
- Unified Stage-2 solver composing Fisher GP + IRLS + flux-linear Brighter-Fatter
  (exact F -> 0 asymptote), given each star's chromatic shift.
"""

from concurrent.futures import ThreadPoolExecutor
from typing import Optional

import numpy as np
from scipy.optimize import minimize

from shapepipe.modules.jax_psf_package import cpu_kernels as ck
from shapepipe.modules.jax_psf_package.cpu_kernels import STAR_BUCKETS, next_bucket
from shapepipe.modules.psfex_reg_package import psfex_reg as R

_LAZY_JAX_EXPORTS = frozenset({
    "pad_geometry",
    "_aniso_distance",
    "_atm_kernel",
    "_gp_cov_padded",
    "_jacobi_cholesky",
    "_eb_nll_grad_fixed_k",
    "_build_k_fixed_padded",
    "solve_coupled_fisher_gp_padded",
    "flux_and_smooth_var_jax",
    "schur_fisher_core3_padded",
})


def __getattr__(name: str):
    if name in _LAZY_JAX_EXPORTS:
        from shapepipe.modules.jax_psf_package import gp_jax

        val = getattr(gp_jax, name)
        globals()[name] = val
        return val
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

# Starting log-hyperparameters, fitted by maximum likelihood to 246 exposures: [log_c, log_l, log_q, log_amp, log_theta, a1, a2]
STAR_FIELD_SHAPE_PARAMS = np.array(
    [np.log(0.0023), np.log(0.00093), np.log(0.0002), np.log(0.0095), np.log(30.0), 0.0, 0.0],
    dtype=np.float64,
)
STAR_FIELD_SIZE_PARAMS = np.array(
    [np.log(0.0215), np.log(0.0001), np.log(0.0028), np.log(0.0465), np.log(30.0), 0.0, 0.0],
    dtype=np.float64,
)

# Physical flux-linear brighter-fatter constants (normalized to per-mag slope at mag=20)
BF_MAG_REF: float = 20.0
BF_NORM: float = 0.4 * float(np.log(10.0))
BF_X_FAINT: float = 1.0 / BF_NORM  # exact zero-flux (F -> 0) asymptote (+1.0857)


def flux_linear_bf_coord(mag: np.ndarray) -> np.ndarray:
    """Physical flux-linear brighter-fatter coordinate ``x_bf(mag)`` with exact ``F -> 0`` asymptote.

    @sc [decision:star_selection_psf.psf_brighter_fatter]
    """
    dm = np.clip(np.asarray(mag, dtype=np.float64) - BF_MAG_REF, -2.5, 10.0)
    return (1.0 - np.power(10.0, -0.4 * dm)) / BF_NORM


def huber_slope(
    x: np.ndarray,
    y: np.ndarray,
    w: np.ndarray,
    huber_k: float = 2.5,
    n_iter: int = 5,
) -> float:
    """Huber-robust weighted linear regression slope ``dy/dx``."""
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


def huber_slopes_with_offset(
    x: np.ndarray,
    residuals_3: np.ndarray,
    weights_3: np.ndarray,
    huber_k: float = 2.5,
    n_iter: int = 5,
) -> np.ndarray:
    """Huber-robust slopes with ``x`` of each column of ``(g1, g2, ln T)``, beside a free
    offset, both under a wide Gaussian prior around zero."""
    slopes = np.zeros(3, dtype=np.float64)
    prior = np.diag([1e-4, 1e-4])
    for i, (y, w) in enumerate(zip(residuals_3.T, weights_3.T)):
        ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(w) & (w > 0)
        if ok.sum() < 10:
            continue
        X, y, w = np.column_stack([np.ones(ok.sum()), x[ok]]), y[ok], w[ok]
        rw = np.ones_like(w)
        for _ in range(n_iter):
            Xw = X * (w * rw)[:, None]
            beta = np.linalg.solve(X.T @ Xw + prior, Xw.T @ y)
            res = y - X @ beta
            sig = 1.4826 * float(np.median(np.abs(res))) + 1e-8
            rw = np.minimum(1.0, huber_k * sig / np.maximum(np.abs(res), 1e-12))
        slopes[i] = beta[1]
    return slopes


def build_geometry_arrays(fx, fy, u_fp, v_fp, ccd, xa, ya) -> dict:
    """Precompute numpy design arrays for focal-plane GP covariance construction."""
    return dict(
        poly=(R.focal_plane_poly(fx, fy) * R.JOINT_FP_RMS).astype(np.float64),
        modes=R.ortho_design(u_fp, v_fp).astype(np.float64),
        xy=np.column_stack([xa, ya]).astype(np.float64),
        ccd=np.asarray(ccd, dtype=np.int32),
    )


def stratified_subsample_indices(ccd: np.ndarray, max_n: int) -> np.ndarray:
    """Deterministic CCD-stratified subsample of at most ``max_n`` indices preserving spatial coverage."""
    n = len(ccd)
    if max_n <= 0 or n <= max_n:
        return np.arange(n, dtype=np.int64)
    # Sort by (ccd, local rank) and take evenly spaced stride so every CCD is represented proportionally
    order = np.argsort(ccd, kind="mergesort")
    pick = np.linspace(0, n - 1, max_n, dtype=np.int64)
    return np.sort(order[pick])


def safe_batch_inv(F: np.ndarray, min_eig: float = 1e-4):
    """Safely invert a batch of symmetric ``(N, M, M)`` matrices, returning ``(F_inv, spd_mask)``."""
    M = F.shape[-1]
    finite = np.all(np.isfinite(F), axis=(1, 2))
    eye = np.eye(M, dtype=np.float64)[None, :, :]
    F_clean = np.where(finite[:, None, None], 0.5 * (F + np.swapaxes(F, -1, -2)), eye)
    w, V = np.linalg.eigh(F_clean)
    spd = finite & (w[:, 0] > min_eig)
    F_inv = np.einsum("nij,nj,nkj->nik", V, 1.0 / np.maximum(w, min_eig), V)
    return F_inv, spd


def fit_eb_gp(
    geom_tr: dict,
    y_tr: np.ndarray,
    fvar_tr: np.ndarray,
    init_params: np.ndarray,
    *,
    init_c_noise: float = 1.0,
    init_floor: float = 0.0022,
    kernel: str = "aniso_exp",
    prior_sigma: float = 0.9,
    maxiter: int = 25,
    eb_max_stars: int = 1024,
    backend: str = "auto",
) -> tuple[np.ndarray, float, float]:
    """Empirical-Bayes MAP optimizer for GP atmospheric and noise hyperparameters.

    Uses exact analytic gradients via LAPACK ``dpotrf``/``dpotri`` on CPU (zero compile)
    and module-level JIT on GPU. When ``eb_max_stars > 0`` and ``len(y_tr) > eb_max_stars``,
    uses a deterministic CCD-stratified subsample of size ``eb_max_stars``.
    """
    use_cpu = ck.use_cpu_backend(backend)

    g_np = {k: np.asarray(v) for k, v in geom_tr.items() if k != "valid"}
    y_np = np.asarray(y_tr, dtype=np.float64)
    fv_np = np.asarray(fvar_tr, dtype=np.float64)
    if "valid" in geom_tr:
        n_real = int(np.sum(np.asarray(geom_tr["valid"]) > 0.5))
        g_np = {k: (v[:, :n_real] if k == "poly" and v.ndim == 3 else v[:n_real]) for k, v in g_np.items()}
        y_np, fv_np = y_np[:n_real], fv_np[:n_real]

    sub = stratified_subsample_indices(g_np["ccd"], eb_max_stars)
    if use_cpu:
        g_sub = {k: (v[:, sub, :] if k == "poly" and v.ndim == 3 else v[sub]) for k, v in g_np.items()}
        return ck.fit_eb_gp_cpu(
            g_sub, y_np[sub], fv_np[sub], init_params,
            init_c_noise=init_c_noise, init_floor=init_floor,
            kernel=kernel, prior_sigma=prior_sigma, maxiter=maxiter,
        )

    import jax.numpy as jnp
    from shapepipe.modules.jax_psf_package import gp_jax

    k_base = kernel.replace("aniso_", "")
    aniso = kernel.startswith("aniso_")
    full0 = np.concatenate([
        init_params, [np.log(max(init_c_noise, 1e-3)), np.log(max(init_floor, 1e-5))]
    ]).astype(np.float64)
    free_idx_np = np.array([3, 4, 5, 6, 7, 8] if aniso else [3, 4, 7, 8], dtype=np.int64)

    n_sub = len(sub)
    n_pad = int(eb_max_stars) if (eb_max_stars > 0 and n_sub <= eb_max_stars) else next_bucket(n_sub, STAR_BUCKETS)
    gp_pad = {}
    for k, arr in g_np.items():
        if k == "poly" and arr.ndim == 3:
            buf = np.zeros((arr.shape[0], n_pad, arr.shape[2]), dtype=arr.dtype)
            buf[:, :n_sub, :] = arr[:, sub, :]
        else:
            buf = np.zeros((n_pad,) + arr.shape[1:], dtype=arr.dtype)
            buf[:n_sub] = arr[sub]
        gp_pad[k] = jnp.asarray(buf)
    val = np.zeros(n_pad, dtype=np.float64)
    val[:n_sub] = 1.0
    gp_pad["valid"] = jnp.asarray(val)

    y_pad = np.zeros((n_pad, y_np.shape[1]), dtype=np.float64)
    y_pad[:n_sub] = y_np[sub]
    fv_pad = np.ones(n_pad, dtype=np.float64)
    fv_pad[:n_sub] = fv_np[sub]

    p0_j = jnp.asarray(full0, dtype=jnp.float64)
    prior_w_j = jnp.array([2.5, 2.5, 4.0, 0.5, 0.6, 1.5, 1.5, 0.5, 0.5], dtype=jnp.float64) / (prior_sigma**2)
    yf = (jnp.asarray(y_pad), jnp.asarray(fv_pad))
    K_fixed = gp_jax._build_k_fixed_padded(
        gp_pad["poly"], gp_pad["modes"], gp_pad["ccd"], gp_pad["valid"], p0_j
    )
    xy_j, val_j = gp_pad["xy"], gp_pad["valid"]

    def _scipy_fn(v_free):
        vec = full0.copy()
        vec[free_idx_np] = v_free
        v_out, g_full = gp_jax._eb_nll_grad_fixed_k(
            jnp.asarray(vec, dtype=jnp.float64), p0_j, prior_w_j,
            K_fixed, xy_j, val_j, yf, k_base,
        )
        vf, gf = float(v_out), np.asarray(g_full, dtype=np.float64)[free_idx_np]
        return (vf, gf) if (np.isfinite(vf) and np.all(np.isfinite(gf))) else (1e12, np.zeros_like(v_free))

    res = minimize(
        _scipy_fn, full0[free_idx_np], method="L-BFGS-B", jac=True,
        options=dict(maxiter=maxiter, ftol=1e-5),
    )
    out = full0.copy()
    out[free_idx_np] = res.x
    out[:4] = np.clip(out[:4], -12.0, 0.0)
    out[4] = np.clip(out[4], np.log(1.0), np.log(120.0))
    out[5:7] = np.clip(out[5:7], -1.2, 1.2)
    c_noise = float(np.exp(np.clip(out[7], np.log(0.25), np.log(6.0))))
    floor = float(np.exp(np.clip(out[8], np.log(1e-4), np.log(0.15))))
    return out[:7], c_noise, floor


_DEFAULT_FIT_EB_GP = fit_eb_gp


def solve_stage2_fisher_gp(
    *,
    geom_tr_raw: dict,
    geom_te_raw: dict,
    F3_tr: np.ndarray,
    h3_tr: np.ndarray,
    base_theta_tr: np.ndarray,
    chi2_tr: np.ndarray,
    mag_tr: np.ndarray,
    cov_idx: np.ndarray,
    kernel: str = "aniso_exp",
    shape_floor: float = 0.0022,
    size_floor: float = 0.0115,
    n_irls: int = 2,
    huber_z: float = 3.5,
    use_brighter_fatter: bool = True,
    chrom_shift_tr: Optional[np.ndarray] = None,
    eb_max_stars: int = 1024,
    pre_hyper: Optional[dict] = None,
    return_loo: bool = True,
    optics_ctx: Optional[dict] = None,
    backend: str = "auto",
) -> dict:
    """Unified Stage-2 Fisher GP solver (EB + IRLS + flux-linear BF).

    ``chrom_shift_tr`` is the change of each star's PSF with its colour, None for a model
    without a colour term. Used identically by ``rung2_nonaffine`` (at star targets) and ``pipeline`` (at CCD grid nodes).
    """
    use_cpu = ck.use_cpu_backend(backend)
    eb_backend = "cpu" if use_cpu else "gpu"
    n_tr = len(F3_tr)
    n_te = len(geom_te_raw["ccd"])
    k_base = kernel.replace("aniso_", "")
    use_chrom = chrom_shift_tr is not None

    F3_inv_tr, _ = safe_batch_inv(F3_tr, min_eig=1e-4)
    F3_inv_diag = np.diagonal(F3_inv_tr, axis1=1, axis2=2)
    theta3_mle = np.einsum("nij,nj->ni", F3_inv_tr, h3_tr)
    fv_g_tr = 0.5 * (F3_inv_diag[:, 0] + F3_inv_diag[:, 1])
    fv_t_tr = F3_inv_diag[:, 2]

    x_bf_tr = flux_linear_bf_coord(mag_tr)
    bf_fit_mask = (mag_tr > 18.3) & (mag_tr < 22.3)

    bf_slopes_3 = np.zeros(3, dtype=np.float64)

    if use_chrom and use_brighter_fatter:
        w3_init = np.column_stack([
            1.0 / (fv_g_tr + shape_floor**2),
            1.0 / (fv_g_tr + shape_floor**2),
            1.0 / (fv_t_tr + size_floor**2),
        ])
        bf_slopes_3 = huber_slopes_with_offset(
            x_bf_tr, theta3_mle - chrom_shift_tr, np.where(bf_fit_mask[:, None], w3_init, 0.0)
        )
    elif use_brighter_fatter:
        for m_i, (fv, fl0) in ((0, (fv_g_tr, shape_floor)), (1, (fv_g_tr, shape_floor)), (2, (fv_t_tr, size_floor))):
            w_m = np.where(bf_fit_mask, 1.0 / (fv + fl0**2), 0.0)
            bf_slopes_3[m_i] = huber_slope(x_bf_tr, theta3_mle[:, m_i], w_m)

    if pre_hyper is not None:
        p_shape = np.asarray(pre_hyper["p_shape"], dtype=np.float64)
        p_size = np.asarray(pre_hyper["p_size"], dtype=np.float64)
        c_noise_g = float(pre_hyper["c_noise_g"])
        floor_g = float(pre_hyper["floor_g"])
        c_noise_t = float(pre_hyper["c_noise_t"])
        floor_t = float(pre_hyper["floor_t"])
    else:
        if optics_ctx is not None:
            sc_c, sc_l, sc_q = optics_ctx["ccd_rms_shape"]
            sz_c, sz_l, sz_q = optics_ctx["ccd_rms_size"]
            p_shape = np.array(
                [np.log(sc_c), np.log(sc_l), np.log(sc_q), np.log(0.0033), np.log(6.0), 0.0, 0.0],
                dtype=np.float64,
            )
            p_size = np.array(
                [np.log(sz_c), np.log(sz_l), np.log(sz_q), np.log(0.015), np.log(6.0), 0.0, 0.0],
                dtype=np.float64,
            )
        else:
            p_shape = STAR_FIELD_SHAPE_PARAMS.copy()
            p_size = STAR_FIELD_SIZE_PARAMS.copy()

        y3_nobf = theta3_mle + base_theta_tr
        if optics_ctx is not None:
            y3_nobf = y3_nobf - optics_ctx["static_tr"]
        if use_brighter_fatter:
            y3_nobf = y3_nobf - x_bf_tr[:, None] * bf_slopes_3[None, :]
        if use_chrom:
            y3_nobf = y3_nobf - chrom_shift_tr
        if optics_ctx is not None:
            geom_eb_sh = dict(geom_tr_raw, poly=optics_ctx["phi_tr"][:2])
            geom_eb_sz = dict(geom_tr_raw, poly=optics_ctx["phi_tr"][2])
        else:
            geom_eb_sh = geom_tr_raw
            geom_eb_sz = geom_tr_raw

        # Run shape and size EB concurrently on CPU when fit_eb_gp is not monkeypatched
        if use_cpu and fit_eb_gp is _DEFAULT_FIT_EB_GP and ck._n_workers() > 1:
            with ThreadPoolExecutor(max_workers=2) as pool:
                f_sh = pool.submit(
                    fit_eb_gp, geom_eb_sh, y3_nobf[:, :2], fv_g_tr, p_shape,
                    init_c_noise=1.0, init_floor=shape_floor, kernel=kernel,
                    eb_max_stars=eb_max_stars, backend=eb_backend,
                )
                p_size, c_noise_t, floor_t = fit_eb_gp(
                    geom_eb_sz, y3_nobf[:, 2:3] - float(np.mean(y3_nobf[:, 2:3])), fv_t_tr, p_size,
                    init_c_noise=1.0, init_floor=size_floor, kernel=kernel,
                    eb_max_stars=eb_max_stars, backend=eb_backend,
                )
                p_shape, c_noise_g, floor_g = f_sh.result()
        else:
            p_shape, c_noise_g, floor_g = fit_eb_gp(
                geom_eb_sh, y3_nobf[:, :2], fv_g_tr, p_shape,
                init_c_noise=1.0, init_floor=shape_floor, kernel=kernel,
                eb_max_stars=eb_max_stars, backend=eb_backend,
            )
            p_size, c_noise_t, floor_t = fit_eb_gp(
                geom_eb_sz, y3_nobf[:, 2:3] - float(np.mean(y3_nobf[:, 2:3])), fv_t_tr, p_size,
                init_c_noise=1.0, init_floor=size_floor, kernel=kernel,
                eb_max_stars=eb_max_stars, backend=eb_backend,
            )

    off_tr_raw = base_theta_tr - optics_ctx["static_tr"] if optics_ctx is not None else base_theta_tr
    chi2_w_tr = np.minimum(1.0, 3.0 / np.maximum(chi2_tr, 1.0))
    n_passes = max(1, int(n_irls))
    loo_res = np.zeros((n_tr, 3), dtype=np.float64)
    rob_w_tr = chi2_w_tr.copy()
    floor_3_np = np.array([floor_g**2, floor_g**2, floor_t**2], dtype=np.float64)
    c_noise_3_np = np.array([c_noise_g, c_noise_g, c_noise_t], dtype=np.float64)

    if use_cpu:
        geom_tr_cpu = dict(geom_tr_raw, poly=optics_ctx["phi_tr"]) if optics_ctx is not None else geom_tr_raw
        geom_te_cpu = dict(geom_te_raw, poly=optics_ctx["phi_te"]) if optics_ctx is not None else geom_te_raw
        K_tr_tuple = ck.build_tr_kernels_cpu(geom_tr_cpu, p_shape, p_size, k_base)

        def _solve_once(h_adj_tr, rob_w_cur, is_last, need_loo):
            return ck.solve_coupled_fisher_gp_cpu(
                K_tr_tuple, geom_tr_cpu, geom_te_cpu, p_shape, p_size, k_base,
                F3_inv_tr, h_adj_tr, off_tr_raw, floor_3_np, rob_w_cur, c_noise_3_np, cov_idx,
                compute_cov=is_last, compute_loo=need_loo,
            )
    else:
        import jax.numpy as jnp
        from shapepipe.modules.jax_psf_package import gp_jax

        n_tr_pad = next_bucket(n_tr, STAR_BUCKETS)
        n_te_pad = next_bucket(max(n_te, 1), STAR_BUCKETS)
        geom_tr_pad = gp_jax.pad_geometry(geom_tr_raw, n_tr_pad)
        geom_te_pad = gp_jax.pad_geometry(geom_te_raw, n_te_pad)
        if optics_ctx is not None:
            m_opt = optics_ctx["phi_tr"].shape[2]
            p_tr_buf = np.zeros((3, n_tr_pad, m_opt), dtype=np.float64)
            p_tr_buf[:, :n_tr, :] = optics_ctx["phi_tr"]
            p_te_buf = np.zeros((3, n_te_pad, m_opt), dtype=np.float64)
            p_te_buf[:, :n_te, :] = optics_ctx["phi_te"]
            geom_tr_pad["poly"] = jnp.asarray(p_tr_buf)
            geom_te_pad["poly"] = jnp.asarray(p_te_buf)

        F_tr_pad = np.broadcast_to(np.eye(3, dtype=np.float64), (n_tr_pad, 3, 3)).copy()
        h_tr_pad = np.zeros((n_tr_pad, 3), dtype=np.float64)
        off_tr_pad = np.zeros((n_tr_pad, 3), dtype=np.float64)
        rob_w_pad = np.ones(n_tr_pad, dtype=np.float64)
        F_tr_pad[:n_tr], off_tr_pad[:n_tr] = F3_tr, off_tr_raw

        n_cov = len(cov_idx)
        n_cov_pad = next_bucket(max(n_cov, 1), (64, 128, 256, 384, 512, 768, 1024, 2048, 4096, 8192))
        cov_idx_pad = np.zeros(n_cov_pad, dtype=np.int32)
        if n_cov > 0:
            cov_idx_pad[:n_cov] = cov_idx

        F_tr_j, off_tr_j = jnp.asarray(F_tr_pad), jnp.asarray(off_tr_pad)
        floor_3_j, c_noise_3_j = jnp.asarray(floor_3_np), jnp.asarray(c_noise_3_np)
        p_shape_j, p_size_j = jnp.asarray(p_shape, dtype=jnp.float64), jnp.asarray(p_size, dtype=jnp.float64)
        cov_idx_j = jnp.asarray(cov_idx_pad)

        def _solve_once(h_adj_tr, rob_w_cur, is_last, need_loo):
            h_tr_pad[:n_tr], rob_w_pad[:n_tr] = h_adj_tr, rob_w_cur
            pm, pc, lr, lc, rb = gp_jax.solve_coupled_fisher_gp_padded(
                geom_tr_pad["poly"], geom_tr_pad["modes"], geom_tr_pad["xy"], geom_tr_pad["ccd"], geom_tr_pad["valid"],
                geom_te_pad["poly"], geom_te_pad["modes"], geom_te_pad["xy"], geom_te_pad["ccd"], geom_te_pad["valid"],
                p_shape_j, p_size_j, k_base,
                F_tr_j, jnp.asarray(h_tr_pad), off_tr_j, floor_3_j, jnp.asarray(rob_w_pad), c_noise_3_j,
                cov_idx_j, compute_cov=is_last, compute_loo=need_loo,
            )
            return np.asarray(pm)[:n_te], np.asarray(pc)[:n_cov], np.asarray(lr)[:n_tr], np.asarray(lc)[:n_tr], np.asarray(rb)[:n_tr]

    pred_mean_out = pred_cov_out = loo_cov_tr = R_blk_tr = None
    for it in range(n_passes):
        is_last = it == (n_passes - 1)
        total_shift_np = np.zeros((n_tr, 3), dtype=np.float64)
        if use_brighter_fatter:
            total_shift_np = total_shift_np + x_bf_tr[:, None] * bf_slopes_3[None, :]
        if use_chrom:
            total_shift_np = total_shift_np + chrom_shift_tr
        h_adj_tr = h3_tr - np.einsum("nij,nj->ni", F3_tr, total_shift_np) if (use_brighter_fatter or use_chrom) else h3_tr
        need_loo = (not is_last) or bool(return_loo)
        pred_mean_out, pred_cov_out, loo_res_it, loo_cov_tr, R_blk_tr = _solve_once(h_adj_tr, rob_w_tr, is_last, need_loo)
        if need_loo:
            loo_res = loo_res_it
        if not is_last:
            loo_tot_inv, _ = safe_batch_inv(loo_cov_tr + R_blk_tr, min_eig=1e-12)
            z2 = np.einsum("ni,nij,nj->n", loo_res, loo_tot_inv, loo_res)
            rob_w_tr = np.minimum(1.0, huber_z / np.sqrt(np.maximum(z2 / 3.0, 1e-12))) * chi2_w_tr
            if use_chrom and use_brighter_fatter:
                w3_irls = np.column_stack([
                    rob_w_tr / (c_noise_g * fv_g_tr + floor_g**2),
                    rob_w_tr / (c_noise_g * fv_g_tr + floor_g**2),
                    rob_w_tr / (c_noise_t * fv_t_tr + floor_t**2),
                ])
                bf_slopes_3 = huber_slopes_with_offset(
                    x_bf_tr, loo_res + total_shift_np - chrom_shift_tr,
                    np.where(bf_fit_mask[:, None], w3_irls, 0.0),
                )
            elif use_brighter_fatter:
                res_for_bf = loo_res + x_bf_tr[:, None] * bf_slopes_3[None, :]
                for m_i, (cn, fv, fl) in (
                    (0, (c_noise_g, fv_g_tr, floor_g)),
                    (1, (c_noise_g, fv_g_tr, floor_g)),
                    (2, (c_noise_t, fv_t_tr, floor_t)),
                ):
                    w_m = np.where(bf_fit_mask, rob_w_tr / (cn * fv + fl**2), 0.0)
                    bf_slopes_3[m_i] = huber_slope(x_bf_tr, res_for_bf[:, m_i], w_m)

    if optics_ctx is not None:
        pred_mean_out = pred_mean_out + optics_ctx["static_te"]

    y_tr_final = np.einsum("nij,nj->ni", F3_inv_tr, h_adj_tr) + off_tr_raw
    if return_loo:
        Q_inv = R_blk_tr + loo_cov_tr
        alpha_tr = np.linalg.solve(Q_inv, loo_res[..., None])[..., 0]
        loo_shift = -np.einsum("nij,nj->ni", loo_cov_tr, alpha_tr)
    else:
        loo_shift = np.zeros((n_tr, 3), dtype=np.float64)

    return dict(
        pred_mean=pred_mean_out,
        pred_cov=pred_cov_out,
        loo_resid=loo_res,
        loo_psf_cov=loo_cov_tr,
        loo_shift=loo_shift,
        y_tr=y_tr_final,
        R_blocks=R_blk_tr,
        rob_w_tr=rob_w_tr,
        bf_slopes_3=bf_slopes_3,
        eb_noise=dict(c_noise_g=c_noise_g, floor_g=floor_g, c_noise_t=c_noise_t, floor_t=floor_t),
        hyper=dict(
            shape=p_shape.tolist(),
            size=p_size.tolist(),
            p_shape=p_shape,
            p_size=p_size,
            c_noise_g=c_noise_g,
            floor_g=floor_g,
            c_noise_t=c_noise_t,
            floor_t=floor_t,
        ),
    )
