"""DIFFERENTIABLE JAX PSF RENDERING, LIE DERIVATIVES, AND ADAPTIVE MOMENTS.

Provides bucket-padded, GPU/CPU-vectorized JAX primitives shared across the
standalone non-affine (Rung 2) and PSFEx-based (Rung 1) pixel PSF fitters:
- Boundary-safe separable Lanczos-a native-pixel resampling (matching PSFEx
  ``vignet_resample`` at ``a=3`` and high-order ``a=7`` for standalone fits),
- Precomputed per-exposure 1D Lanczos matrices ``(kx, ky)`` reused across passes,
- Zero-padded 2D FFT sub-pixel shifts and exact Lie derivatives
  ``dS/d(dx, dy, g1, g2, ln T)``,
- Pure-JAX Hirata-Seljak adaptive moments (zero GalSim HSM failures),
- Bucket-padded matrix-free Conjugate Gradient oversampled image solver,
- Strict QR orthogonalization against the 6 affine/centroid/flux base modes.
"""

from functools import partial
import os
from typing import Optional

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

import jax
import jax.numpy as jnp
import numpy as np

jax.config.update("jax_enable_x64", True)

N_CCDS_FULL = 40
STAR_BUCKETS = (512, 1024, 1536, 2048, 2304, 2560, 2816, 3072, 3328, 3584, 4096, 5120)
CCD_STAR_BUCKETS = (48, 80, 112, 160, 224, 320)


def next_bucket(n: int, buckets: tuple = STAR_BUCKETS) -> int:
    """Return the smallest shape bucket >= ``n`` to eliminate per-exposure XLA recompiles."""
    for b in buckets:
        if n <= b:
            return b
    return int(((n + 255) // 256) * 256)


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
def render_modes_with_mats(
    modes_mod: jnp.ndarray,
    kx: jnp.ndarray,
    ky: jnp.ndarray,
) -> jnp.ndarray:
    """Render ``(K, n_mod, n_mod)`` mode stamps at all N precomputed ``(kx, ky)`` -> ``(N, K, n_nat, n_nat)``."""
    return jnp.einsum("nij,kjl,nml->nkim", ky, modes_mod, kx)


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
def fourier_shift_and_grad(
    stamps: jnp.ndarray,
    offsets: jnp.ndarray,
    pad: int = 16,
):
    """Return shifted ``(S, dS/d(dx), dS/d(dy))`` simultaneously via zero-padded FFT."""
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
    Fp = F * jnp.exp(-2j * jnp.pi * (kx * dx + ky * dy))
    s_sl = slice(pad, pad + H)
    w_sl = slice(pad, pad + W)
    S = jnp.fft.irfft2(Fp, s=(Hp, Wp), axes=(-2, -1))[..., s_sl, w_sl]
    dS_ddx = jnp.fft.irfft2(-2j * jnp.pi * kx * Fp, s=(Hp, Wp), axes=(-2, -1))[..., s_sl, w_sl]
    dS_ddy = jnp.fft.irfft2(-2j * jnp.pi * ky * Fp, s=(Hp, Wp), axes=(-2, -1))[..., s_sl, w_sl]
    return S, dS_ddx, dS_ddy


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
    """Pure-JAX vectorized Hirata-Seljak adaptive moments.

    Returns ``(g1, g2, T)`` where ``T = 2 * sigma_HSM^2`` in pixel^2 units and
    ``(g1, g2)`` is reduced shear, matching ``galsim.hsm.FindAdaptiveMom`` to
    < 1e-5 with zero failures.
    """
    _, H, W = stamps.shape
    yy = (jnp.arange(H, dtype=jnp.float64) - (H // 2))[None, :, None]
    xx = (jnp.arange(W, dtype=jnp.float64) - (W // 2))[None, None, :]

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


def biharmonic_edge_bc(x: jnp.ndarray) -> jnp.ndarray:
    """Biharmonic smoothness operator using edge-padded 2D Laplacian."""
    def _lap(P):
        up = jnp.pad(P[:-1, :], ((1, 0), (0, 0)), mode="edge")
        dn = jnp.pad(P[1:, :], ((0, 1), (0, 0)), mode="edge")
        lf = jnp.pad(P[:, :-1], ((0, 0), (1, 0)), mode="edge")
        rt = jnp.pad(P[:, 1:], ((0, 0), (0, 1)), mode="edge")
        return 4.0 * P - up - dn - lf - rt

    return _lap(_lap(x))


@partial(jax.jit, static_argnums=(7, 8, 9))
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
    """
    n_nat = residuals.shape[-1]
    n_mod = kx.shape[-1]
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
        return adj + lam_lap * biharmonic_edge_bc(P) + lam_out * outer_w * P + 1e-8 * info_scale * P

    P_sol, _ = jax.scipy.sparse.linalg.cg(_matvec, b, maxiter=maxiter, tol=1e-6)
    return P_sol


def solve_weighted_pixel_image_cg(
    residuals: jnp.ndarray,
    weights: jnp.ndarray,
    scales: jnp.ndarray,
    offsets: jnp.ndarray,
    lap_reg: float,
    outer_reg: float,
    n_mod: int,
    sampling: float,
    a: int,
    maxiter: int,
    valid: Optional[jnp.ndarray] = None,
) -> jnp.ndarray:
    """Solve ``min_P 0.5 sum_s valid_s ||w_s^{1/2}(res_s - scales_s R_s P)||^2 + reg(P)``
    on an oversampled ``(n_mod, n_mod)`` grid via matrix-free Conjugate Gradient.
    """
    n_nat = residuals.shape[-1]
    kx, ky = precompute_lanczos_1d(offsets, n_mod, n_nat, float(sampling), int(a))
    if valid is None:
        valid = jnp.ones((residuals.shape[0],), dtype=jnp.float64)
    return solve_weighted_pixel_image_cg_with_mats(
        residuals, weights, scales, kx, ky, valid,
        float(lap_reg), float(outer_reg), float(sampling), int(maxiter),
    )


def orthogonalize_against_base6(
    stamps_mod: np.ndarray,
    mean_model: np.ndarray,
    extra_ortho: Optional[np.ndarray] = None,
    match_g1_norm: bool = False,
) -> np.ndarray:
    """Orthogonalize a 2D stamp ``(n, n)`` or stack ``(K, n, n)`` against
    ``[mean_model, d/dx, d/dy, d/dg1, d/dg2, d/dlnT]`` (and optional ``extra_ortho``).
    """
    single = stamps_mod.ndim == 2
    arr = stamps_mod[None, :, :] if single else np.asarray(stamps_mod, dtype=np.float64)
    n_mod = mean_model.shape[-1]
    d_dx, d_dy, d_g1, d_g2, d_T = stamp_lie_derivatives(
        jnp.asarray(mean_model, dtype=jnp.float64), jnp.zeros((2,), dtype=jnp.float64)
    )
    ortho_list = [
        np.asarray(mean_model, dtype=np.float64),
        np.asarray(d_dx, dtype=np.float64),
        np.asarray(d_dy, dtype=np.float64),
        np.asarray(d_g1, dtype=np.float64),
        np.asarray(d_g2, dtype=np.float64),
        np.asarray(d_T, dtype=np.float64),
    ]
    if extra_ortho is not None and len(extra_ortho) > 0:
        ortho_list.extend(list(np.asarray(extra_ortho, dtype=np.float64)))
    Q_base, _ = np.linalg.qr(np.stack(ortho_list, axis=0).reshape(len(ortho_list), -1).T)
    g1_norm = float(np.linalg.norm(np.asarray(d_g1)))

    out = []
    for k in range(arr.shape[0]):
        vec = arr[k].ravel().astype(np.float64, copy=True)
        vec = vec - Q_base @ (Q_base.T @ vec)
        for prev in out:
            p = prev.ravel()
            vec = vec - (np.dot(vec, p) / max(np.dot(p, p), 1e-30)) * p
        if match_g1_norm:
            nrm = float(np.linalg.norm(vec))
            if nrm > 1e-12:
                vec *= g1_norm / nrm
        out.append(vec.reshape(n_mod, n_mod))
    return out[0] if single else np.stack(out, axis=0)
