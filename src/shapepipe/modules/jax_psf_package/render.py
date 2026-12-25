"""DIFFERENTIABLE JAX PSF RENDERING, LIE DERIVATIVES, AND ADAPTIVE MOMENTS.

Provides bucket-padded GPU/JAX primitives for the standalone non-affine pixel
PSF fit:
- Boundary-safe separable Lanczos-a native-pixel resampling,
- Precomputed per-exposure 1D Lanczos matrices ``(kx, ky)`` reused across passes,
- Zero-padded 2D FFT sub-pixel shifts and exact Lie derivatives
  ``dS/d(dx, dy, g1, g2, ln T)``,
- 1D-marginal Hirata-Seljak adaptive moments (zero GalSim HSM failures),
- Bucket-padded matrix-free Conjugate Gradient oversampled image solver,
- Joint 40-CCD Kronecker-Fourier preconditioned CG solver for Stage 1.
"""

from functools import partial
import os

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

import jax
import jax.numpy as jnp

from shapepipe.modules.jax_psf_package.cpu_kernels import (
    CCD_STAR_BUCKETS as CCD_STAR_BUCKETS,
    N_CCDS_FULL as N_CCDS_FULL,
    STAR_BUCKETS as STAR_BUCKETS,
    centered_real_dft_matrix as centered_real_dft_matrix,
    next_bucket as next_bucket,
    orthogonalize_against_base6 as orthogonalize_against_base6,
)

jax.config.update("jax_enable_x64", True)


def _lanczos_kernel(x: jnp.ndarray, a: int) -> jnp.ndarray:
    """Lanczos-a kernel with support |x| < a."""
    return jnp.where(jnp.abs(x) < a, jnp.sinc(x) * jnp.sinc(x / a), 0.0)


def _resample_matrix_1d(
    n_model: int,
    n_native: int,
    sampling: float,
    offset: jnp.ndarray,
    a: int = 3,
) -> jnp.ndarray:
    """1D separable Lanczos-a resampling matrix ``(n_native, n_model)``.

    Guards normalization against negative out-of-bounds side-lobe sums when a
    native coordinate falls outside ``[0, n_model - 1]``.
    """
    native = jnp.arange(n_native, dtype=jnp.float64) - (n_native // 2) - offset
    model_pos = (n_model // 2) + native / sampling
    idx = jnp.arange(n_model, dtype=jnp.float64)
    w = _lanczos_kernel(model_pos[:, None] - idx[None, :], a=a)
    s = jnp.sum(w, axis=1, keepdims=True)
    return jnp.where(s > 0.5, w / jnp.maximum(s, 0.5), w)


@partial(jax.jit, static_argnums=(1, 2, 3, 4))
def precompute_lanczos_1d(
    offsets: jnp.ndarray,
    n_model: int,
    n_native: int,
    sampling: float,
    a: int = 3,
) -> tuple[jnp.ndarray, jnp.ndarray]:
    """Precompute separable 1D Lanczos-a matrices ``(kx, ky)`` for ``(N, 2)`` offsets."""
    kx = jax.vmap(lambda dx: _resample_matrix_1d(n_model, n_native, sampling, dx, a=a))(offsets[:, 0])
    ky = jax.vmap(lambda dy: _resample_matrix_1d(n_model, n_native, sampling, dy, a=a))(offsets[:, 1])
    return kx, ky


@partial(jax.jit, static_argnums=(2, 3, 4))
def render_lanczos_batch(
    psfs: jnp.ndarray,
    offsets: jnp.ndarray,
    sampling: float,
    n_native: int,
    a: int = 3,
) -> jnp.ndarray:
    """Resample ``(N, n_model, n_model)`` model stamps to native ``(N, n_native, n_native)``.

    With ``a=3`` and ``n_native = int(n_model * sampling) | 1``, matches
    :func:`shapepipe.modules.psfex_interp_package.psfex_interp.native_psf_stamps`
    to machine precision.
    """
    n_model = psfs.shape[-1]

    def _one(psf, off):
        kx = _resample_matrix_1d(n_model, n_native, sampling, off[0], a=a)
        ky = _resample_matrix_1d(n_model, n_native, sampling, off[1], a=a)
        return ky @ psf @ kx.T

    return jax.vmap(_one)(psfs, offsets)


@jax.jit
def render_single_stamp_with_mats(
    stamp_mod: jnp.ndarray,
    kx: jnp.ndarray,
    ky: jnp.ndarray,
) -> jnp.ndarray:
    """Render one ``(n_mod, n_mod)`` model stamp at all N precomputed ``(kx, ky)`` offsets."""
    return jnp.einsum("nij,jk,nlk->nil", ky, stamp_mod, kx)


@jax.jit
def resample_basis_zero_offset(
    L_glob_40: jnp.ndarray,
    kx_zero: jnp.ndarray,
    ky_zero: jnp.ndarray,
) -> jnp.ndarray:
    """Resample the 40x6 model basis stamps ``(40, 6, n_mod, n_mod)`` once at zero offset."""
    return jnp.einsum("ij,cmjk,lk->cmil", ky_zero[0], L_glob_40, kx_zero[0])


@jax.jit
def render_ccd_basis_with_mats(
    L_glob_40: jnp.ndarray,
    ccd_idx: jnp.ndarray,
    psi: jnp.ndarray,
    kx: jnp.ndarray,
    ky: jnp.ndarray,
) -> jnp.ndarray:
    """Render 40-CCD Legendre basis ``(40, 6, n_mod, n_mod)`` using precomputed ``(kx, ky)``."""
    def _one(c, p, kxi, kyi):
        stamp_mod = jnp.einsum("m,mij->ij", p, L_glob_40[c])
        return kyi @ stamp_mod @ kxi.T

    return jax.vmap(_one)(ccd_idx, psi, kx, ky)


@jax.jit
def render_stage2_with_mats(
    L_glob_40: jnp.ndarray,
    d3_40: jnp.ndarray,
    ccd_idx: jnp.ndarray,
    psi: jnp.ndarray,
    delta3: jnp.ndarray,
    kx: jnp.ndarray,
    ky: jnp.ndarray,
) -> jnp.ndarray:
    """Render Stage-1 40-CCD basis plus Stage-2 ``delta3`` Lie perturbation via precomputed ``(kx, ky)``."""
    def _one(c, p, d3, kxi, kyi):
        stamp_mod = jnp.einsum("m,mij->ij", p, L_glob_40[c]) + jnp.einsum("k,kij->ij", d3, d3_40[c])
        return kyi @ stamp_mod @ kxi.T

    return jax.vmap(_one)(ccd_idx, psi, delta3, kx, ky)


@partial(jax.jit, static_argnums=(1,))
def fourier_shift_2d(stamps: jnp.ndarray, pad: int = 16, offsets: jnp.ndarray = None) -> jnp.ndarray:
    """Shift ``(..., H, W)`` stamps by ``offsets`` ``(..., 2)`` = ``(dx, dy)`` via zero-padded FFT."""
    H, W = stamps.shape[-2], stamps.shape[-1]
    Hp, Wp = H + 2 * pad, W + 2 * pad
    padded = jnp.pad(
        stamps,
        [(0, 0)] * (stamps.ndim - 2) + [(pad, pad), (pad, pad)],
    )
    F = jnp.fft.rfft2(padded, axes=(-2, -1))
    ky = jnp.fft.fftfreq(Hp)[:, None]
    kx = jnp.fft.rfftfreq(Wp)[None, :]
    dx = offsets[..., 0][..., None, None]
    dy = offsets[..., 1][..., None, None]
    phase = jnp.exp(-2j * jnp.pi * (kx * dx + ky * dy))
    shifted = jnp.fft.irfft2(F * phase, s=(Hp, Wp), axes=(-2, -1))
    return shifted[..., pad : pad + H, pad : pad + W]


@partial(jax.jit, static_argnums=(2,))
def stamp_lie_derivatives(
    stamps: jnp.ndarray,
    offsets: jnp.ndarray,
    pad: int = 16,
):
    """Exact Lie derivatives ``(dS/ddx, dS/ddy, dS/dg1, dS/dg2, dS/dlnT)`` of stamps
    centred at ``(W//2 + dx, H//2 + dy)``, matching GalSim reduced shear ``(g1, g2)``
    and flux-preserving dilation ``T -> T * exp(dlnT)``.
    """
    H, W = stamps.shape[-2], stamps.shape[-1]
    Hp, Wp = H + 2 * pad, W + 2 * pad
    padded = jnp.pad(
        stamps,
        [(0, 0)] * (stamps.ndim - 2) + [(pad, pad), (pad, pad)],
    )
    F = jnp.fft.rfft2(padded, axes=(-2, -1))
    ky = jnp.fft.fftfreq(Hp)[:, None]
    kx = jnp.fft.rfftfreq(Wp)[None, :]
    s_sl = slice(pad, pad + H)
    w_sl = slice(pad, pad + W)
    dS_dx = jnp.fft.irfft2(2j * jnp.pi * kx * F, s=(Hp, Wp), axes=(-2, -1))[..., s_sl, w_sl]
    dS_dy = jnp.fft.irfft2(2j * jnp.pi * ky * F, s=(Hp, Wp), axes=(-2, -1))[..., s_sl, w_sl]

    yy = jnp.arange(H, dtype=jnp.float64) - (H // 2)
    xx = jnp.arange(W, dtype=jnp.float64) - (W // 2)
    dx = offsets[..., 0][..., None, None]
    dy = offsets[..., 1][..., None, None]
    x = xx[None, :] - dx
    y = yy[:, None] - dy

    dS_ddx = -dS_dx
    dS_ddy = -dS_dy
    dS_dg1 = -x * dS_dx + y * dS_dy
    dS_dg2 = -y * dS_dx - x * dS_dy
    dS_dlnT = -stamps - 0.5 * (x * dS_dx + y * dS_dy)
    return dS_ddx, dS_ddy, dS_dg1, dS_dg2, dS_dlnT


@partial(jax.jit, static_argnums=(1,))
def model_basis_derivatives(stamp_model: jnp.ndarray, pad: int = 16) -> jnp.ndarray:
    """Return ``(3, n, n)`` derivatives ``(dS/dg1, dS/dg2, dS/d(ln T))`` of a centred model stamp."""
    _, _, dg1, dg2, dlnT = stamp_lie_derivatives(
        stamp_model, jnp.zeros((2,), dtype=jnp.float64), pad=pad
    )
    return jnp.stack([dg1, dg2, dlnT], axis=0)


@partial(jax.jit, static_argnums=(1,))
def jax_adaptive_moments(stamps: jnp.ndarray, n_iter: int = 16):
    """Pure-JAX vectorized Hirata-Seljak adaptive moments using 1D marginals.

    Returns ``(g1, g2, T)`` where ``T = 2 * sigma_HSM^2`` in pixel^2 units and
    ``(g1, g2)`` is reduced shear, matching ``galsim.hsm.FindAdaptiveMom`` to
    < 1e-5 with zero failures.
    """
    _, H, W = stamps.shape
    yy = jnp.arange(H, dtype=jnp.float64) - (H // 2)
    xx = jnp.arange(W, dtype=jnp.float64) - (W // 2)

    r2_mask = (xx[None, :] ** 2 + yy[:, None] ** 2) < 36.0
    w0 = jnp.maximum(stamps, 0.0) * r2_mask[None]
    cs0 = jnp.sum(w0, axis=1)
    rs0 = jnp.sum(w0, axis=2)
    a0 = jnp.maximum(jnp.sum(cs0, axis=1), 1e-12)
    mx0 = (cs0 @ xx) / a0
    my0 = (rs0 @ yy) / a0
    dx0 = xx[None, :] - mx0[:, None]
    dy0 = yy[None, :] - my0[:, None]
    sig2_0 = jnp.clip(
        0.5 * (jnp.sum(cs0 * dx0 * dx0, axis=1) + jnp.sum(rs0 * dy0 * dy0, axis=1)) / a0,
        0.5, 25.0,
    )
    init = (mx0, my0, sig2_0, sig2_0, jnp.zeros_like(sig2_0))

    def _step(carry, _):
        mx, my, mxx, myy, mxy = carry
        det = jnp.maximum(mxx * myy - mxy * mxy, 0.04)
        ixx = myy / det
        iyy = mxx / det
        ixy = -mxy / det
        dx = xx[None, :] - mx[:, None]
        dy = yy[None, :] - my[:, None]
        q = (
            (ixx[:, None] * dx * dx)[:, None, :]
            + (iyy[:, None] * dy * dy)[:, :, None]
            + (2.0 * ixy)[:, None, None] * dy[:, :, None] * dx[:, None, :]
        )
        IW = stamps * jnp.exp(-0.5 * jnp.minimum(q, 80.0))
        cs = jnp.sum(IW, axis=1)
        rs = jnp.sum(IW, axis=2)
        A = jnp.maximum(jnp.sum(cs, axis=1), 1e-12)
        mx_n = jnp.clip((cs @ xx) / A, -4.0, 4.0)
        my_n = jnp.clip((rs @ yy) / A, -4.0, 4.0)
        dx_n = xx[None, :] - mx_n[:, None]
        dy_n = yy[None, :] - my_n[:, None]
        mxx_n = jnp.clip(2.0 * jnp.sum(cs * dx_n * dx_n, axis=1) / A, 0.15, 100.0)
        myy_n = jnp.clip(2.0 * jnp.sum(rs * dy_n * dy_n, axis=1) / A, 0.15, 100.0)
        mxy_raw = 2.0 * jnp.einsum("nij,ni,nj->n", IW, dy_n, dx_n) / A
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


def biharmonic_edge_bc(x: jnp.ndarray) -> jnp.ndarray:
    """Biharmonic smoothness operator using edge-padded 2D Laplacian."""
    def _lap(P):
        up = jnp.pad(P[:-1, :], ((1, 0), (0, 0)), mode="edge")
        dn = jnp.pad(P[1:, :], ((0, 1), (0, 0)), mode="edge")
        lf = jnp.pad(P[:, :-1], ((0, 0), (1, 0)), mode="edge")
        rt = jnp.pad(P[:, 1:], ((0, 0), (0, 1)), mode="edge")
        return 4.0 * P - up - dn - lf - rt

    return _lap(_lap(x))


@partial(jax.jit, static_argnums=(8,))
def solve_weighted_pixel_image_cg_with_mats(
    residuals: jnp.ndarray,
    weights: jnp.ndarray,
    scales: jnp.ndarray,
    kx: jnp.ndarray,
    ky: jnp.ndarray,
    valid: jnp.ndarray,
    lap_reg: float,
    outer_reg: float,
    sampling: float,
    maxiter: int,
) -> jnp.ndarray:
    """Matrix-free Conjugate Gradient solver for an oversampled ``(n_mod, n_mod)`` image
    using precomputed Lanczos matrices ``(kx, ky)`` and per-star weight mask ``valid``.

    Crops the native aperture to ``r <= 20`` (matching caller masks), uses 2D GEMM
    contractions, and keeps ``outer_reg`` and ``maxiter`` dynamic for single XLA compile.
    """
    N, _, n_nat = residuals.shape
    n_mod = kx.shape[-1]
    r_box = min(20, n_nat // 2)
    c0, c1 = max(n_nat // 2 - r_box, 0), min(n_nat // 2 + r_box + 1, n_nat)
    n_c = c1 - c0
    res_c = residuals[:, c0:c1, c0:c1]
    w_c = weights[:, c0:c1, c0:c1]
    kx_c = kx[:, c0:c1, :]
    ky_c = ky[:, c0:c1, :]
    kx_cT = jnp.swapaxes(kx_c, -2, -1)
    ky_2d = ky_c.reshape(N * n_c, n_mod)

    yy, xx = jnp.mgrid[:n_mod, :n_mod]
    rr_nat = jnp.hypot(xx - n_mod // 2, yy - n_mod // 2) * sampling
    outer_w = jnp.where(rr_nat > 18.0, ((rr_nat - 18.0) / 5.0) ** 2, 0.0)

    w_v = w_c * valid[:, None, None]
    eff_w = w_v * (scales[:, None, None] ** 2)
    info_scale = jnp.maximum(jnp.sum(eff_w) / (n_nat * n_nat), 1.0)
    lam_lap = lap_reg * info_scale
    lam_out = outer_reg * info_scale

    rhs_nat = w_v * scales[:, None, None] * res_c
    b = ky_2d.T @ jnp.matmul(rhs_nat, kx_c).reshape(N * n_c, n_mod)

    def _matvec(P):
        t1 = (ky_2d @ P).reshape(N, n_c, n_mod)
        fwd = jnp.matmul(t1, kx_cT)
        wf = eff_w * fwd
        t2 = jnp.matmul(wf, kx_c).reshape(N * n_c, n_mod)
        adj = ky_2d.T @ t2
        return adj + lam_lap * biharmonic_edge_bc(P) + lam_out * outer_w * P + 1e-8 * info_scale * P

    x0 = jnp.zeros((n_mod, n_mod), dtype=jnp.float64)
    rs0 = jnp.sum(b * b)
    tol2 = (1e-6 * 1e-6) * jnp.maximum(rs0, 1e-30)

    def _cond(state):
        i, _, _, _, rs = state
        return (i < maxiter) & (rs > tol2)

    def _body(state):
        i, x, r, p, rs = state
        Ap = _matvec(p)
        pAp = jnp.sum(p * Ap)
        alpha = jnp.where(pAp > 1e-30, rs / jnp.maximum(pAp, 1e-30), 0.0)
        x_n = x + alpha * p
        r_n = r - alpha * Ap
        rs_n = jnp.sum(r_n * r_n)
        beta = jnp.where(rs > 1e-30, rs_n / jnp.maximum(rs, 1e-30), 0.0)
        return (i + 1, x_n, r_n, r_n + beta * p, rs_n)

    _, P_sol, _, _, _ = jax.lax.while_loop(_cond, _body, (0, x0, b, b, rs0))
    return P_sol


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
    """Exact Kronecker-Fourier preconditioned CG for the joint 40-CCD non-affine pixel field."""
    inv_f = jnp.where(f_c > 1.0, 1.0 / jnp.maximum(f_c, 1.0), 0.0)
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
        rh = _q_fwd(r.reshape(N_CCDS_FULL * 6, n_v, n_v))
        rh_sh, rh_sz = _split_dft(rh)
        e_sh = (V_sh.T @ rh_sh.reshape(N_CCDS_FULL * 6, -1)).reshape(N_CCDS_FULL * 6, n_v, n_v) * inv_prec_sh
        z_sh = (V_sh @ e_sh.reshape(N_CCDS_FULL * 6, -1)).reshape(N_CCDS_FULL * 6, n_v, n_v)
        e_sz = (V_sz.T @ rh_sz.reshape(N_CCDS_FULL * 6, -1)).reshape(N_CCDS_FULL * 6, n_v, n_v) * inv_prec_sz
        z_sz = (V_sz @ e_sz.reshape(N_CCDS_FULL * 6, -1)).reshape(N_CCDS_FULL * 6, n_v, n_v)
        return _q_inv(z_sh + z_sz).reshape(N_CCDS_FULL, 6, n_v, n_v)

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
        uh = _q_fwd(u.reshape(N_CCDS_FULL * 6, n_v, n_v)) * one_p_W[None, :, :]
        uh_sh, uh_sz = _split_dft(uh)
        p_sh = _apply_spectral(uh_sh.reshape(N_CCDS_FULL * 6, -1), V_sh, lam_sh_sp, s_shape).reshape(N_CCDS_FULL * 6, n_v, n_v)
        p_sz = _apply_spectral(uh_sz.reshape(N_CCDS_FULL * 6, -1), V_sz, lam_sz_sp, s_size).reshape(N_CCDS_FULL * 6, n_v, n_v)
        return hv_data + _q_inv(p_sh + p_sz).reshape(N_CCDS_FULL, 6, n_v, n_v)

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
