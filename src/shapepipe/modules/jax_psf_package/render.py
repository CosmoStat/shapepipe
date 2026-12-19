"""DIFFERENTIABLE JAX PSF RENDERING AND LIE DERIVATIVES.

Provides exact GPU-vectorized JAX implementations of:
- PSFEx's separable Lanczos-3 native-pixel resampling (matching psfex_interp),
- Lanczos-5 resampling for 0.5-px oversampled models,
- Zero-padded 2D FFT band-limited sub-pixel shifting and exact spatial gradients,
- Exact Lie derivatives dS/d(dx, dy, g1, g2, ln T) directly in JAX (no GalSim
  calls inside the fitting loop).
"""

from functools import partial
import os

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

import jax
import jax.numpy as jnp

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
    """1D separable Lanczos-a resampling matrix (n_native, n_model)."""
    native = jnp.arange(n_native, dtype=jnp.float64) - (n_native // 2) - offset
    model_pos = (n_model // 2) + native / sampling
    idx = jnp.arange(n_model, dtype=jnp.float64)
    w = _lanczos_kernel(model_pos[:, None] - idx[None, :], a=a)
    s = jnp.sum(w, axis=1, keepdims=True)
    return jnp.where(s > 0.5, w / jnp.maximum(s, 0.5), w)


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
    """Return shifted ``(S, dS/d(dx), dS/d(dy))`` simultaneously via zero-padded FFT.

    Sign convention: shifting a profile by ``+dx`` moves the peak to ``x + dx``,
    so ``S_shifted(x) = S(x - dx)`` and ``dS_shifted/d(dx) = -dS/dx``.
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
    dx = offsets[..., 0][..., None, None]
    dy = offsets[..., 1][..., None, None]
    Fp = F * jnp.exp(-2j * jnp.pi * (kx * dx + ky * dy))
    s_sl = slice(pad, pad + H)
    w_sl = slice(pad, pad + W)
    S = jnp.fft.irfft2(Fp, s=(Hp, Wp), axes=(-2, -1))[..., s_sl, w_sl]
    # d/d(dx) exp(-2pi i kx dx) = -2pi i kx exp(...)
    dS_ddx = jnp.fft.irfft2(-2j * jnp.pi * kx * Fp, s=(Hp, Wp), axes=(-2, -1))[..., s_sl, w_sl]
    dS_ddy = jnp.fft.irfft2(-2j * jnp.pi * ky * Fp, s=(Hp, Wp), axes=(-2, -1))[..., s_sl, w_sl]
    return S, dS_ddx, dS_ddy


@partial(jax.jit, static_argnums=(2,))
def stamp_lie_derivatives(
    stamps: jnp.ndarray,
    offsets: jnp.ndarray,
    pad: int = 16,
):
    """Exact derivatives of ``(..., H, W)`` stamps centred at ``(W//2 + dx, H//2 + dy)``.

    Returns tuple ``(dS_ddx, dS_ddy, dS_dg1, dS_dg2, dS_dlnT)`` matching the exact
    conventions of GalSim reduced shear ``g1, g2`` and flux-preserving dilation
    ``T -> T * exp(dlnT)`` (i.e. ``sigma -> sigma * exp(0.5 * dlnT)``).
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
    # Spatial derivatives dS/dx and dS/dy (NOTE: dS/d(shift_dx) = -dS/dx!)
    dS_dx = jnp.fft.irfft2(2j * jnp.pi * kx * F, s=(Hp, Wp), axes=(-2, -1))[..., s_sl, w_sl]
    dS_dy = jnp.fft.irfft2(2j * jnp.pi * ky * F, s=(Hp, Wp), axes=(-2, -1))[..., s_sl, w_sl]

    # Pixel coordinates relative to each stamp's true sub-pixel centre.
    yy = jnp.arange(H, dtype=jnp.float64) - (H // 2)
    xx = jnp.arange(W, dtype=jnp.float64) - (W // 2)
    dx = offsets[..., 0][..., None, None]
    dy = offsets[..., 1][..., None, None]
    x = xx[None, :] - dx
    y = yy[:, None] - dy

    # Infinitesimal area-preserving reduced shear (g1, g2) and flux-preserving dilation ln T:
    #   S_sheared(x, y) = S((1 - g1)x - g2 y, -g2 x + (1 + g1)y)
    #   => dS/dg1 = -x dS/dx + y dS/dy
    #   => dS/dg2 = -y dS/dx - x dS/dy
    #   S_dilated(x, y) = e^{-dlnT} S(e^{-dlnT/2} x, e^{-dlnT/2} y)
    #   => dS/d(ln T) = -S - 0.5 * (x dS/dx + y dS/dy)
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


@partial(jax.jit, static_argnums=(6, 7, 8, 9))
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
) -> jnp.ndarray:
    """Solve min_P 0.5 sum_s ||w_s^{1/2} (res_s - scales_s * R_s P)||^2 + reg(P)
    on an oversampled ``(n_mod, n_mod)`` grid via matrix-free Conjugate Gradient.
    """
    n_nat = residuals.shape[-1]
    kx = jax.vmap(lambda dx: _resample_matrix_1d(n_mod, n_nat, sampling, dx, a=a))(offsets[:, 0])
    ky = jax.vmap(lambda dy: _resample_matrix_1d(n_mod, n_nat, sampling, dy, a=a))(offsets[:, 1])

    yy, xx = jnp.mgrid[:n_mod, :n_mod]
    rr_nat = jnp.hypot(xx - n_mod // 2, yy - n_mod // 2) * sampling
    outer_w = jnp.where(rr_nat > 18.0, ((rr_nat - 18.0) / 5.0) ** 2, 0.0)

    eff_w = weights * (scales[:, None, None] ** 2)
    info_scale = jnp.maximum(jnp.sum(eff_w) / (n_nat * n_nat), 1.0)
    lam_lap = lap_reg * info_scale
    lam_out = outer_reg * info_scale

    rhs_nat = weights * scales[:, None, None] * residuals
    b = jnp.einsum("nij,njk,nkl->il", jnp.swapaxes(ky, -1, -2), rhs_nat, kx)

    def _laplacian(P):
        up = jnp.pad(P[:-1, :], ((1, 0), (0, 0)), mode="edge")
        dn = jnp.pad(P[1:, :], ((0, 1), (0, 0)), mode="edge")
        lf = jnp.pad(P[:, :-1], ((0, 0), (1, 0)), mode="edge")
        rt = jnp.pad(P[:, 1:], ((0, 0), (0, 1)), mode="edge")
        return 4.0 * P - up - dn - lf - rt

    def _matvec(P):
        fwd = jnp.einsum("nij,jk,nlk->nil", ky, P, kx)
        wf = eff_w * fwd
        adj = jnp.einsum("nji,njk,nkl->il", ky, wf, kx)
        lap = _laplacian(P)
        return adj + lam_lap * _laplacian(lap) + lam_out * outer_w * P + 1e-8 * info_scale * P

    P_sol, _ = jax.scipy.sparse.linalg.cg(_matvec, b, maxiter=maxiter, tol=1e-6)
    return P_sol
