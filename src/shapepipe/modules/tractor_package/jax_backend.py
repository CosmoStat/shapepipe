"""GPU/CPU BATCHED JAX TRACTOR BACKEND.

Forward-model multi-band Sersic photometry and exact pixel-PSF GAaP baseline
in JAX.

Key optimizations over the initial prototype:
- Analytic k-space derivatives of the bilinear Fourier-Hankel Sersic table
  (eliminates ``jax.jacfwd`` graph overhead and redundant primal FFTs).
- Zero-``fftshift`` stamp indexing (sources placed directly on ``[0:S, 0:S]``
  of the periodic ``2S x 2S`` FFT grid with identical wrap-around margin).
- Precomputed per-cell PSF spectra ``psf_k (C, B, F, F // 2 + 1)`` shared
  across all scenes in a tile and reused by the GAaP estimator.
- Exact Schur-complement shape-marginalized total-flux variance
  (``flux_var_tot``) alongside fixed-shape marginal Fisher inverse variance
  (``flux_ivar``) and fixed-shape sky significance (``skysig``).
- Persistent XLA compilation cache via ``SP_JAX_CACHE_DIR`` and canonical
  batch sizes per ``(S, K)`` bucket.

"""

from __future__ import annotations

import os
from functools import partial

import numpy as np

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
if not os.environ.get("CUDA_VISIBLE_DEVICES") and not os.path.exists("/dev/nvidia0"):
    os.environ.setdefault("JAX_PLATFORMS", "cpu")

import jax  # noqa: E402
import jax.numpy as jnp  # noqa: E402

jax.config.update("jax_enable_x64", True)
# Disable TF32 truncation on Ampere/Hopper GPUs so normal-matrix contractions
# (T^T W T and C^T W C) keep full IEEE float32 precision and match CPU parity.
jax.config.update("jax_default_matmul_precision", "highest")
if os.environ.get("SP_JAX_CACHE_DIR"):
    jax.config.update(
        "jax_compilation_cache_dir",
        os.environ["SP_JAX_CACHE_DIR"],
    )
    jax.config.update("jax_persistent_cache_min_compile_time_secs", 0.0)

from .constants import (  # noqa: E402
    DX_MAX_PIX,
    G_MAX,
    N_MAX,
    N_MIN,
    NPAR,
    PRIOR_SIG,
    RE_MAX_PIX,
    RE_MIN_PIX,
)
from .hankel import (  # noqa: E402
    HN_KNOTS,
    HN_MAX,
    HN_MIN,
    LOGQ_MAX,
    LOGQ_MIN,
    Q_KNOTS,
    hankel_table,
)

_INV_LN10 = np.float32(1.0 / np.log(10.0))
_DN = np.float32((HN_MAX - HN_MIN) / (HN_KNOTS - 1))
_DQ = np.float32((LOGQ_MAX - LOGQ_MIN) / (Q_KNOTS - 1))
_Q_MIN = np.float32(10.0**LOGQ_MIN)
_PRIOR_SIG = np.asarray(PRIOR_SIG, dtype=np.float32)
_THETA_LO = np.array(
    [-DX_MAX_PIX, -DX_MAX_PIX, np.log(RE_MIN_PIX), N_MIN, -G_MAX, -G_MAX],
    dtype=np.float32,
)
_THETA_HI = np.array(
    [DX_MAX_PIX, DX_MAX_PIX, np.log(RE_MAX_PIX), N_MAX, G_MAX, G_MAX],
    dtype=np.float32,
)

# A fit has converged once a full step promises to lower chi2 by less than
# CHI2_TOL (that step is still taken), or once its steps are damped by more than
# LAMBDA_STOP: rounding then hides any gain. Batches are fitted in rounds, the
# first of FIRST_ROUND steps and each next twice as long, and a round takes only
# the scenes that have not converged. A scene stops after MAX_STEPS in any case:
# those near bright stars, which the model does not describe, creep on for long.
CHI2_TOL = 0.1
LAMBDA_START = 1e-2
LAMBDA_STOP = 1e6
FIRST_ROUND = 8
MAX_STEPS = 40

_COMPILED_FIT: dict[tuple, object] = {}
_COMPILED_GAAP: dict[tuple, object] = {}


def fft_size(stamp_s: int) -> int:
    """Return the padded FFT side ``F = 2 * S`` for stamp size ``S``."""
    return 2 * int(stamp_s)


def kgrid(fft_n: int) -> tuple[jax.Array, jax.Array]:
    """Return ``(kx, ky)`` angular frequency grids for ``rfft2`` of size F."""
    ky = 2.0 * jnp.pi * jnp.fft.fftfreq(fft_n)
    kx = 2.0 * jnp.pi * jnp.fft.rfftfreq(fft_n)
    ky_g, kx_g = jnp.meshgrid(ky, kx, indexing="ij")
    return kx_g.astype(jnp.float32), ky_g.astype(jnp.float32)


def precompute_psf_k(psf: np.ndarray, fft_n: int) -> jax.Array:
    """Transform odd centred PSF stamps ``(..., P, P)`` to ``rfft2`` spectra.

    The PSF centre ``(P - 1) // 2`` is mapped to array index ``(0, 0)`` so
    that multiplying by ``exp(-i (kx * sx + ky * sy))`` and calling
    ``irfft2`` places the convolved source directly at ``(sx, sy)`` inside
    ``[0:S, 0:S]`` with no ``fftshift``.

    Parameters
    ----------
    psf : numpy.ndarray
        Unit-normalised (or positive) PSF stamps of shape ``(..., P, P)``.
    fft_n : int
        FFT grid side ``F``.

    Returns
    -------
    jax.Array
        Complex64 ``rfft2`` array of shape ``(..., F, F // 2 + 1)``.

    """
    p_arr = jnp.asarray(psf, dtype=jnp.float32)
    p_size = p_arr.shape[-1]
    p_arr = p_arr / jnp.maximum(
        jnp.sum(p_arr, axis=(-2, -1), keepdims=True),
        1e-30,
    )
    pad_lo = fft_n // 2 - p_size // 2
    pad_hi = fft_n - p_size - pad_lo
    pad_width = [(0, 0)] * (p_arr.ndim - 2) + [
        (pad_lo, pad_hi),
        (pad_lo, pad_hi),
    ]
    padded = jnp.pad(p_arr, pad_width)
    return jnp.fft.rfft2(
        jnp.fft.ifftshift(padded, axes=(-2, -1)),
        axes=(-2, -1),
    )


def _sersic_amp_only(kx, ky, logre, n, g1, g2, point, tbl):
    """Fourier amplitude of one Sersic or point source."""
    re = jnp.exp(logre)
    g_sq = g1 * g1 + g2 * g2
    inv = 1.0 / jnp.maximum(1.0 - g_sq, 1e-3)
    mxx = ((1.0 + g1) ** 2 + g2 * g2) * inv
    myy = ((1.0 - g1) ** 2 + g2 * g2) * inv
    mxy = 2.0 * g2 * inv

    u_raw = mxx * (kx * kx) + mxy * (2.0 * kx * ky) + myy * (ky * ky)
    q = re * jnp.sqrt(jnp.maximum(u_raw, 0.0) + 1e-30)
    logq = jnp.log10(jnp.maximum(q, _Q_MIN))

    pn = jnp.clip((n - HN_MIN) / _DN, 0.0, HN_KNOTS - 1.0001)
    i0 = jnp.floor(pn).astype(jnp.int32)
    fn = pn - i0.astype(jnp.float32)

    pq = jnp.clip((logq - LOGQ_MIN) / _DQ, 0.0, Q_KNOTS - 1.0001)
    j0 = jnp.floor(pq).astype(jnp.int32)
    fq = pq - j0.astype(jnp.float32)

    val = (1.0 - fn) * (
        (1.0 - fq) * tbl[i0, j0] + fq * tbl[i0, j0 + 1]
    ) + fn * ((1.0 - fq) * tbl[i0 + 1, j0] + fq * tbl[i0 + 1, j0 + 1])
    amp_sersic = jnp.where(
        q < _Q_MIN, 1.0, jnp.where(logq > LOGQ_MAX, 0.0, val)
    )
    return jnp.where(point, 1.0, amp_sersic)


def _sersic_amp_and_grad(kx, ky, logre, n, g1, g2, point, tbl):
    """Fourier amplitude and analytic derivatives in ``(logre, n, g1, g2)``."""
    re = jnp.exp(logre)
    g_sq = g1 * g1 + g2 * g2
    denom = jnp.maximum(1.0 - g_sq, 1e-3)
    inv = 1.0 / denom
    mxx = ((1.0 + g1) ** 2 + g2 * g2) * inv
    myy = ((1.0 - g1) ** 2 + g2 * g2) * inv
    mxy = 2.0 * g2 * inv

    kx2 = kx * kx
    ky2 = ky * ky
    two_kx_ky = 2.0 * kx * ky
    u_raw = mxx * kx2 + mxy * two_kx_ky + myy * ky2
    u_pos = jnp.maximum(u_raw, 0.0)
    u_safe = u_pos + 1e-30
    q = re * jnp.sqrt(u_safe)
    logq = jnp.log10(jnp.maximum(q, _Q_MIN))

    pn_raw = (n - HN_MIN) / _DN
    pn = jnp.clip(pn_raw, 0.0, HN_KNOTS - 1.0001)
    i0 = jnp.floor(pn).astype(jnp.int32)
    fn = pn - i0.astype(jnp.float32)

    pq_raw = (logq - LOGQ_MIN) / _DQ
    pq = jnp.clip(pq_raw, 0.0, Q_KNOTS - 1.0001)
    j0 = jnp.floor(pq).astype(jnp.int32)
    fq = pq - j0.astype(jnp.float32)

    v00 = tbl[i0, j0]
    v01 = tbl[i0, j0 + 1]
    v10 = tbl[i0 + 1, j0]
    v11 = tbl[i0 + 1, j0 + 1]

    val = (1.0 - fn) * ((1.0 - fq) * v00 + fq * v01) + fn * (
        (1.0 - fq) * v10 + fq * v11
    )
    in_q = (q >= _Q_MIN) & (logq <= LOGQ_MAX)
    in_n = (pn_raw >= 0.0) & (pn_raw <= HN_KNOTS - 1.0001)
    amp_sersic = jnp.where(
        q < _Q_MIN, 1.0, jnp.where(logq > LOGQ_MAX, 0.0, val)
    )
    amp = jnp.where(point, 1.0, amp_sersic)

    not_point = jnp.logical_not(point)
    damp_dn_raw = ((1.0 - fq) * (v10 - v00) + fq * (v11 - v01)) / _DN
    damp_dq_raw = ((1.0 - fn) * (v01 - v00) + fn * (v11 - v10)) / _DQ
    damp_dn = jnp.where(not_point & in_q & in_n, damp_dn_raw, 0.0)
    damp_dlogq = jnp.where(not_point & in_q, damp_dq_raw, 0.0)

    in_g = (1.0 - g_sq) > 1e-3
    dmxx_dg1 = jnp.where(in_g, (2.0 * (1.0 + g1) + 2.0 * g1 * mxx) * inv, 0.0)
    dmxx_dg2 = jnp.where(in_g, 2.0 * g2 * (1.0 + mxx) * inv, 0.0)
    dmyy_dg1 = jnp.where(in_g, (-2.0 * (1.0 - g1) + 2.0 * g1 * myy) * inv, 0.0)
    dmyy_dg2 = jnp.where(in_g, 2.0 * g2 * (1.0 + myy) * inv, 0.0)
    dmxy_dg1 = jnp.where(in_g, 2.0 * g1 * mxy * inv, 0.0)
    dmxy_dg2 = jnp.where(in_g, (2.0 + 2.0 * g2 * mxy) * inv, 0.0)

    du_dg1 = dmxx_dg1 * kx2 + dmxy_dg1 * two_kx_ky + dmyy_dg1 * ky2
    du_dg2 = dmxx_dg2 * kx2 + dmxy_dg2 * two_kx_ky + dmyy_dg2 * ky2
    half_inv_ln10 = np.float32(0.5) * _INV_LN10
    dlogq_dg1 = jnp.where(u_raw > 0.0, half_inv_ln10 * du_dg1 / u_safe, 0.0)
    dlogq_dg2 = jnp.where(u_raw > 0.0, half_inv_ln10 * du_dg2 / u_safe, 0.0)

    damp_dlogre = damp_dlogq * _INV_LN10
    damp_dg1 = damp_dlogq * dlogq_dg1
    damp_dg2 = damp_dlogq * dlogq_dg2
    return amp, damp_dlogre, damp_dn, damp_dg1, damp_dg2


def _template_only_one(
    theta, x0, y0, point, psf_k, kx, ky, tbl, stamp_s, fft_n
):
    """Unit-flux PSF-convolved image ``(B, S, S)`` of one source."""
    dx, dy, logre, n, g1, g2 = theta
    amp = _sersic_amp_only(kx, ky, logre, n, g1, g2, point, tbl)
    sx, sy = x0 + dx, y0 + dy
    ph = kx * sx + ky * sy
    phase = jnp.cos(ph) - 1j * jnp.sin(ph)
    gk = amp * phase
    im = jnp.fft.irfft2(
        gk[None] * psf_k,
        s=(fft_n, fft_n),
        axes=(-2, -1),
    )
    return im[:, :stamp_s, :stamp_s]


def _grad_only_one(
    theta, x0, y0, point, psf_k, kx, ky, tbl, stamp_s, fft_n
):
    """Shape Jacobian ``(6, B, S, S)`` of one source without its primal FFT."""
    dx, dy, logre, n, g1, g2 = theta
    amp, da_dl, da_dn, da_dg1, da_dg2 = _sersic_amp_and_grad(
        kx, ky, logre, n, g1, g2, point, tbl
    )
    sx, sy = x0 + dx, y0 + dy
    ph = kx * sx + ky * sy
    phase = jnp.cos(ph) - 1j * jnp.sin(ph)
    gk = amp * phase
    dk = jnp.stack(
        [
            (-1j * kx) * gk,
            (-1j * ky) * gk,
            da_dl * phase,
            da_dn * phase,
            da_dg1 * phase,
            da_dg2 * phase,
        ],
        axis=0,
    )
    return jnp.fft.irfft2(
        dk[:, None] * psf_k[None],
        s=(fft_n, fft_n),
        axes=(-2, -1),
    )[:, :, :stamp_s, :stamp_s]


def _template_and_grad_one(
    theta,
    x0,
    y0,
    point,
    psf_k,
    kx,
    ky,
    tbl,
    stamp_s,
    fft_n,
):
    """Unit-flux image ``(B, S, S)`` and Jacobian ``(6, B, S, S)``."""
    dx, dy, logre, n, g1, g2 = theta
    amp, da_dl, da_dn, da_dg1, da_dg2 = _sersic_amp_and_grad(
        kx, ky, logre, n, g1, g2, point, tbl
    )
    sx, sy = x0 + dx, y0 + dy
    ph = kx * sx + ky * sy
    phase = jnp.cos(ph) - 1j * jnp.sin(ph)
    gk = amp * phase
    all_k = jnp.stack(
        [
            gk,
            (-1j * kx) * gk,
            (-1j * ky) * gk,
            da_dl * phase,
            da_dn * phase,
            da_dg1 * phase,
            da_dg2 * phase,
        ],
        axis=0,
    )
    im = jnp.fft.irfft2(
        all_k[:, None] * psf_k[None],
        s=(fft_n, fft_n),
        axes=(-2, -1),
    )[:, :, :stamp_s, :stamp_s]
    return im[0], im[1:]


def _templates_for_scene(
    theta, x0, y0, point, active, psf_k, kx, ky, tbl, stamp_s, fft_n,
    skip_inactive: bool = False,
):
    """Render unit-flux templates ``(K, B, S, S)`` for one scene."""
    if skip_inactive and theta.shape[0] > 1:
        zero_t = jnp.zeros((psf_k.shape[0], stamp_s, stamp_s), dtype=jnp.float32)
        return jax.lax.map(
            lambda args: jax.lax.cond(
                args[4],
                lambda _: _template_only_one(
                    args[0], args[1], args[2], args[3],
                    psf_k, kx, ky, tbl, stamp_s, fft_n,
                ),
                lambda _: zero_t,
                None,
            ),
            (theta, x0, y0, point, active),
        )
    return jax.vmap(
        lambda th, a, b, p: _template_only_one(
            th, a, b, p, psf_k, kx, ky, tbl, stamp_s, fft_n
        )
    )(theta, x0, y0, point)


def _grads_for_scene(
    theta, x0, y0, point, mask, psf_k, kx, ky, tbl, stamp_s, fft_n,
    skip_inactive: bool = False,
):
    """Render shape Jacobians ``(K, 6, B, S, S)`` for one scene."""
    if skip_inactive and theta.shape[0] > 1:
        zero_dt = jnp.zeros(
            (NPAR, psf_k.shape[0], stamp_s, stamp_s), dtype=jnp.float32
        )
        return jax.lax.map(
            lambda args: jax.lax.cond(
                args[4],
                lambda _: _grad_only_one(
                    args[0], args[1], args[2], args[3],
                    psf_k, kx, ky, tbl, stamp_s, fft_n,
                ),
                lambda _: zero_dt,
                None,
            ),
            (theta, x0, y0, point, mask),
        )
    return jax.vmap(
        lambda th, a, b, p: _grad_only_one(
            th, a, b, p, psf_k, kx, ky, tbl, stamp_s, fft_n
        )
    )(theta, x0, y0, point)


def _templates_and_grads_for_scene(
    theta, x0, y0, point, active, psf_k, kx, ky, tbl, stamp_s, fft_n,
    skip_inactive: bool = False,
):
    """Render unit-flux templates and shape Jacobians for one scene."""
    if skip_inactive and theta.shape[0] > 1:
        zero_t = jnp.zeros((psf_k.shape[0], stamp_s, stamp_s), dtype=jnp.float32)
        zero_dt = jnp.zeros(
            (NPAR, psf_k.shape[0], stamp_s, stamp_s), dtype=jnp.float32
        )
        return jax.lax.map(
            lambda args: jax.lax.cond(
                args[4],
                lambda _: _template_and_grad_one(
                    args[0], args[1], args[2], args[3],
                    psf_k, kx, ky, tbl, stamp_s, fft_n,
                ),
                lambda _: (zero_t, zero_dt),
                None,
            ),
            (theta, x0, y0, point, active),
        )
    return jax.vmap(
        lambda th, a, b, p: _template_and_grad_one(
            th, a, b, p, psf_k, kx, ky, tbl, stamp_s, fft_n
        )
    )(theta, x0, y0, point)


def _solve_fluxes(templates, data, ivar, active):
    """Joint linear least-squares fluxes of K sources per band."""
    tw = templates * ivar[None]
    gram = jnp.einsum("kbp,lbp->bkl", tw, templates)
    rhs = jnp.einsum("kbp,bp->bk", tw, data)
    diag = jnp.diagonal(gram, axis1=1, axis2=2)
    dead = (~active)[None, :] | (diag <= 0.0)
    eye = jnp.eye(templates.shape[0], dtype=templates.dtype)
    gram_reg = gram + eye[None] * jnp.where(dead, 1.0, 1e-6 * diag)[:, :, None]
    flux = jnp.linalg.solve(
        gram_reg.astype(jnp.float64),
        rhs[..., None].astype(jnp.float64),
    )[..., 0].astype(templates.dtype)
    flux = jnp.where(dead, 0.0, flux)
    resid = data - jnp.einsum("bk,kbp->bp", flux, templates)
    chi2b = jnp.sum(ivar * resid * resid, axis=-1)
    return flux, gram_reg, resid, chi2b


def _augment_sky(templates_flat, active, sky_flag):
    """Append a constant sky template gated by runtime boolean ``sky_flag``.

    Keeping the augmented shape static across ``sky=False`` and ``sky=True``
    lets both passes share one compiled XLA graph while remaining algebraically
    identical when ``sky_flag`` is False (zero template and unit diagonal).
    """
    sky_b = jnp.asarray(sky_flag, dtype=jnp.bool_)
    ones_t = jnp.where(
        sky_b,
        jnp.ones((1,) + templates_flat.shape[1:], dtype=templates_flat.dtype),
        jnp.zeros((1,) + templates_flat.shape[1:], dtype=templates_flat.dtype),
    )
    ones_a = jnp.broadcast_to(sky_b, (1,))
    return jnp.concatenate([templates_flat, ones_t], axis=0), jnp.concatenate(
        [active, ones_a], axis=0
    )


def _clip_theta(theta):
    """Project shape parameters onto the physical parameter box."""
    clipped = jnp.clip(theta, _THETA_LO, _THETA_HI)
    g_abs = jnp.sqrt(clipped[..., 4] ** 2 + clipped[..., 5] ** 2)
    scale = jnp.where(g_abs > G_MAX, G_MAX / jnp.maximum(g_abs, 1e-6), 1.0)
    return clipped.at[..., 4].multiply(scale).at[..., 5].multiply(scale)


def _held_directions(theta, gradient):
    """Projector, over all parameters, onto the directions held at a bound.

    Held are each of position, size and index at an end of its range, and the
    ellipticity along its own direction at ``|g| = G_MAX``, where the data push
    them outwards.
    """
    box = (
        ((theta <= _THETA_LO) & (gradient < 0.0))
        | ((theta >= _THETA_HI) & (gradient > 0.0))
    ).at[:, 4:6].set(False)
    g = theta[:, 4:6].astype(jnp.float64)
    size = jnp.sqrt((g**2).sum(axis=1, keepdims=True))
    round_out = (size[:, 0] > G_MAX * (1.0 - 1e-5)) & (
        (g * gradient[:, 4:6]).sum(axis=1) > 0.0
    )
    radial = jnp.zeros(theta.shape, jnp.float64).at[:, 4:6].set(
        jnp.where(round_out[:, None], g / jnp.maximum(size, 1e-6), 0.0)
    )
    n_src = len(theta)
    rows = (jnp.eye(n_src)[:, :, None] * radial[:, None, :]).reshape(n_src, -1)
    return jnp.diag(box.reshape(-1).astype(jnp.float64)) + rows.T @ rows


def _bound_hit_target(theta0):
    """Return True if the target's shape sits on any parameter bound."""
    dx, dy, logre, n, g1, g2 = theta0
    g_abs = jnp.sqrt(g1 * g1 + g2 * g2)
    return (
        (jnp.abs(dx) >= DX_MAX_PIX - 1e-3)
        | (jnp.abs(dy) >= DX_MAX_PIX - 1e-3)
        | (logre <= np.log(RE_MIN_PIX) + 1e-3)
        | (logre >= np.log(RE_MAX_PIX) - 1e-3)
        | (n <= N_MIN + 1e-3)
        | (n >= N_MAX - 1e-3)
        | (g_abs >= G_MAX - 1e-3)
    )


def _build_lm_hg(
    theta,
    theta0,
    active,
    free,
    ta,
    flux,
    gram,
    resid,
    dt_img,
    ivar,
    wm,
    stamp_s: int,
):
    """Build variable-projection Hessian, gradient, and raw ``(h_tt, cross)``."""
    n_src = theta.shape[0]
    n_bands = dt_img.shape[2]
    psig = jnp.asarray(_PRIOR_SIG)
    dt_flat = dt_img.reshape(n_src, NPAR, n_bands, stamp_s * stamp_s) * (
        active & free
    )[:, None, None, None]
    jac_c = (dt_flat * flux.T[:n_src, None, :, None]).reshape(
        n_src * NPAR, n_bands, stamp_s * stamp_s
    )
    jac_cw = jac_c * (ivar * wm[:, None])[None]
    h_tt = jac_cw.reshape(n_src * NPAR, -1) @ jac_c.reshape(n_src * NPAR, -1).T
    cross = jnp.einsum("ibp,kbp->bik", jac_cw, ta)
    gi_cross = jnp.linalg.solve(
        gram.astype(jnp.float64),
        jnp.swapaxes(cross, 1, 2).astype(jnp.float64),
    ).astype(h_tt.dtype)
    hess = h_tt - jnp.einsum(
        "bik,bkj->ij",
        cross,
        gi_cross / jnp.maximum(wm, 1e-12)[:, None, None],
    )
    grad = jnp.einsum("ibp,bp->i", jac_cw, resid)

    pw = (free[:, None] / (psig * psig)[None, :]).reshape(-1)
    hess = hess + jnp.diag(jnp.where(pw > 0.0, pw, 1.0))
    grad = grad - pw * (theta - theta0).reshape(-1)
    return hess, grad, h_tt, cross


def _eval_lm(
    theta,
    theta0,
    x0,
    y0,
    point,
    active,
    free,
    psf_k,
    data,
    ivar,
    wm,
    kx,
    ky,
    tbl,
    stamp_s,
    fft_n,
    sky: bool,
):
    """Evaluate total chi2, variable-projection Hessian H, and gradient g."""
    n_src = theta.shape[0]
    t_img, dt_img = _templates_and_grads_for_scene(
        theta, x0, y0, point, active, psf_k, kx, ky, tbl, stamp_s, fft_n
    )
    t_img = t_img * active[:, None, None, None]
    n_bands = t_img.shape[1]
    t_flat = t_img.reshape(n_src, n_bands, stamp_s * stamp_s)
    ta, act = _augment_sky(t_flat, active, sky)
    flux, gram, resid, chi2b = _solve_fluxes(ta, data, ivar, act)

    psig = jnp.asarray(_PRIOR_SIG)
    prior_res = (theta - theta0) / psig
    chi2 = jnp.sum(chi2b * wm) + jnp.sum(prior_res * prior_res * free[:, None])

    hess, grad, _, _ = _build_lm_hg(
        theta, theta0, active, free, ta, flux, gram, resid, dt_img,
        ivar, wm, stamp_s,
    )
    return chi2, hess, grad


def _shape_weighted_one(
    theta0_tgt,
    x0_tgt,
    y0_tgt,
    is_point,
    psf_k,
    resid,
    flux_tgt,
    t0_flat,
    ta,
    act,
    cov_f64,
    ivar,
    kx,
    ky,
    stamp_s: int,
    fft_n: int,
    sig_floor: float,
):
    """Deblended elliptical shape-weighted PSF-matched flux and exact variance.

    Applies the pre-seeing 2D elliptical Gaussian aperture matched to the
    target's shape ``(re, g1, g2)`` plus minimum PSF-matching floor
    ``sig_floor`` to the neighbour-subtracted stamp, propagating both pixel
    noise and neighbour/sky subtraction covariance through the inverted Gram
    matrix ``cov_f64``.
    """
    n_bands = psf_k.shape[0]
    xc = x0_tgt + theta0_tgt[0]
    yc = y0_tgt + theta0_tgt[1]
    re_pix = jnp.where(is_point, jnp.float32(0.0), jnp.exp(theta0_tgt[2]))
    sig_gal = re_pix / jnp.float32(1.17741002)
    g1 = theta0_tgt[4]
    g2 = theta0_tgt[5]
    g_sq = g1 * g1 + g2 * g2
    inv = jnp.float32(1.0) / jnp.maximum(
        jnp.float32(1.0) - g_sq, jnp.float32(1e-3)
    )
    mxx = ((jnp.float32(1.0) + g1) ** 2 + g2 * g2) * inv
    myy = ((jnp.float32(1.0) - g1) ** 2 + g2 * g2) * inv
    mxy = jnp.float32(2.0) * g2 * inv

    sf = jnp.asarray(sig_floor, dtype=jnp.float32)
    sf2 = sf * sf
    sg2 = sig_gal * sig_gal
    cxx = sg2 * mxx + sf2
    cyy = sg2 * myy + sf2
    cxy = sg2 * mxy

    tr = cxx + cyy
    diff = cxx - cyy
    lam_max = jnp.float32(0.5) * (
        tr + jnp.sqrt(diff * diff + jnp.float32(4.0) * cxy * cxy)
    )
    sig_cap = jnp.float32(stamp_s / 5.5)
    cap_scale = jnp.minimum(
        jnp.float32(1.0),
        (sig_cap * sig_cap) / jnp.maximum(lam_max, jnp.float32(1e-12)),
    )
    cxx = cxx * cap_scale
    cyy = cyy * cap_scale
    cxy = cxy * cap_scale
    det_c = jnp.maximum(cxx * cyy - cxy * cxy, jnp.float32(1e-12))

    ph = kx * xc + ky * yc
    quad = (
        cxx * (kx * kx)
        + jnp.float32(2.0) * cxy * (kx * ky)
        + cyy * (ky * ky)
    )
    wk = (
        jnp.float32(2.0 * np.pi)
        * jnp.sqrt(det_c)
        * jnp.exp(-jnp.float32(0.5) * quad)
        * (jnp.cos(ph) - 1j * jnp.sin(ph))
    )
    pk_ok = jnp.abs(psf_k) > jnp.float32(1e-3)
    pk_conj_safe = jnp.where(pk_ok, jnp.conj(psf_k), 1.0 + 0.0j)
    ratio = jnp.where(pk_ok, wk[None] / pk_conj_safe, 0.0 + 0.0j)
    ker = jnp.fft.irfft2(ratio, s=(fft_n, fft_n), axes=(-2, -1))[
        :, :stamp_s, :stamp_s
    ]
    ker_flat = ker.reshape(n_bands, -1)

    # Neighbour-subtracted (and sky-subtracted when sky=True) target stamp,
    # using the target's own fitted model on masked (ivar <= 0) pixels.
    d_clean = jnp.where(ivar > 0.0, resid, 0.0) + flux_tgt[:, None] * t0_flat
    sw_flux = jnp.sum(ker_flat * d_clean, axis=-1)

    # Exact linear variance including neighbour/sky subtraction covariance.
    c_nbr = jnp.einsum("bp,kbp->bk", ker_flat, ta).astype(jnp.float64)
    nbr_mask = act.at[0].set(False)
    c_nbr = jnp.where(nbr_mask[None, :], c_nbr, 0.0)
    u_nbr = jnp.einsum("bkl,bl->bk", cov_f64, c_nbr).astype(jnp.float32)
    corr_w = ivar * jnp.einsum("bk,kbp->bp", u_nbr, ta)
    v_eff = jnp.where(ivar > 0.0, ker_flat - corr_w, 0.0)
    sw_var = jnp.sum(
        v_eff * v_eff / jnp.maximum(ivar, jnp.float32(1e-30)) * (ivar > 0.0),
        axis=-1,
    )
    return (
        sw_flux.astype(jnp.float32),
        jnp.maximum(sw_var, 0.0).astype(jnp.float32),
    )


def _finalize_from_state(
    theta,
    x0,
    y0,
    point,
    active,
    free,
    psf_k,
    data,
    ivar,
    kx,
    ky,
    stamp_s,
    fft_n,
    sky: bool,
    t_flat,
    flux_all,
    gram,
    resid,
    chi2b,
    h_tt=None,
    cross=None,
    with_shape_cov: bool = True,
    with_skysig: bool = True,
    keep_images: bool = False,
    sig_floor: float = 0.0,
):
    """Build final fluxes, Fisher/Schur errors, skysig, SW fluxes, and flags."""
    n_src = theta.shape[0]
    n_bands = t_flat.shape[1]
    ta, act = _augment_sky(t_flat, active, sky)

    gram_f64 = gram.astype(jnp.float64)
    cov_f64 = jnp.linalg.inv(gram_f64)
    dcov_f64 = jnp.diagonal(cov_f64, axis1=1, axis2=2)
    var_fixed = jnp.maximum(dcov_f64[:, 0], 1e-30)

    if with_shape_cov and h_tt is not None and cross is not None:
        psig = jnp.asarray(_PRIOR_SIG, dtype=jnp.float64)
        pw = (
            free[:, None].astype(jnp.float64) / (psig * psig)[None, :]
        ).reshape(-1)
        h_tt_f64 = h_tt.astype(jnp.float64) + jnp.diag(
            jnp.where(pw > 0.0, pw, 1.0)
        )
        cross_f64 = cross.astype(jnp.float64)
        x_mat = jnp.linalg.solve(gram_f64, jnp.swapaxes(cross_f64, 1, 2))
        s_theta = h_tt_f64 - jnp.einsum("bik,bkj->ij", cross_f64, x_mat)
        s_theta = 0.5 * (s_theta + s_theta.T) + 1e-12 * jnp.eye(
            n_src * NPAR, dtype=jnp.float64
        )
        v_tgt = x_mat[:, 0, :]  # (B, 6K)
        u_tgt = jnp.linalg.solve(s_theta, v_tgt.T)  # (6K, B)
        var_shape = jnp.maximum(jnp.einsum("bi,ib->b", v_tgt, u_tgt), 0.0)
        var_shape = jnp.where(jnp.isfinite(var_shape), var_shape, 0.0)
        var_tot = var_fixed + var_shape
    else:
        var_tot = var_fixed

    npix = jnp.sum(ivar > 0.0, axis=-1)
    if with_skysig:
        ta_s, act_s = _augment_sky(t_flat, active, True)
        f_s, g_s, _, _ = _solve_fluxes(ta_s, data, ivar, act_s)
        cov_s = jnp.linalg.inv(g_s.astype(jnp.float64))
        sky_lvl = jnp.where(sky, flux_all[:, n_src], f_s[:, n_src])
        sky_var = jnp.maximum(
            jnp.where(sky, dcov_f64[:, n_src], cov_s[:, n_src, n_src]),
            1e-30,
        )
        skysig = jnp.where(
            npix > 0,
            sky_lvl / jnp.sqrt(sky_var).astype(jnp.float32),
            0.0,
        ).astype(jnp.float32)
    else:
        skysig = jnp.zeros(n_bands, dtype=jnp.float32)

    flux = flux_all[:, :n_src]
    t0 = jnp.maximum(t_flat[0], 0.0)
    norm = jnp.maximum(jnp.sum(t0, axis=-1), 1e-12)
    others = jnp.einsum("bk,kbp->bp", flux.at[:, 0].set(0.0), t_flat)

    res = dict(
        flux=flux[:, 0],
        flux_ivar=(1.0 / var_fixed).astype(jnp.float32),
        flux_var_tot=var_tot.astype(jnp.float32),
        flux_ivar_iso=gram[:, 0, 0],
        sky_level=flux_all[:, n_src],
        skysig=skysig,
        chi2b=chi2b,
        npix=npix,
        rchisq=jnp.sum(t0 * ivar * resid * resid, axis=-1) / norm,
        fracflux=jnp.sum(t0 * others, axis=-1)
        / jnp.maximum(flux[:, 0] * jnp.sum(t0 * t0, axis=-1), 1e-30),
        fracmasked=jnp.sum(t0 * (ivar <= 0.0), axis=-1) / norm,
        fracin=jnp.sum(t0, axis=-1),
    )
    if keep_images:
        res["resid"] = resid.reshape(-1, stamp_s, stamp_s)
        res["model"] = (data - resid).reshape(-1, stamp_s, stamp_s)
    if with_shape_cov:
        sf_in = jnp.asarray(sig_floor, dtype=jnp.float32)
        eff_floor = jnp.where(sf_in > 0.0, sf_in, jnp.float32(0.7 / 0.1857))
        sw_flux, sw_var = _shape_weighted_one(
            theta[0],
            x0[0],
            y0[0],
            point[0],
            psf_k,
            resid,
            flux[:, 0],
            t_flat[0],
            ta,
            act,
            cov_f64,
            ivar,
            kx,
            ky,
            stamp_s,
            fft_n,
            eff_floor,
        )
        res["sw_flux"] = sw_flux
        res["sw_var"] = sw_var
    return res


def _final_eval(
    theta,
    x0,
    y0,
    point,
    active,
    free,
    psf_k,
    data,
    ivar,
    kx,
    ky,
    tbl,
    stamp_s,
    fft_n,
    sky: bool,
    with_shape_cov: bool = True,
    with_skysig: bool = True,
    keep_images: bool = False,
    return_templates: bool = False,
    sig_floor: float = 0.0,
):
    """Evaluate final fluxes, Fisher errors, Schur shape covariance, flags."""
    n_src = theta.shape[0]
    if with_shape_cov:
        t_img, dt_img = _templates_and_grads_for_scene(
            theta, x0, y0, point, active, psf_k, kx, ky, tbl, stamp_s, fft_n
        )
    else:
        t_img = _templates_for_scene(
            theta, x0, y0, point, active, psf_k, kx, ky, tbl, stamp_s, fft_n
        )
        dt_img = None

    t_img = t_img * active[:, None, None, None]
    n_bands = t_img.shape[1]
    t_flat = t_img.reshape(n_src, n_bands, stamp_s * stamp_s)
    ta, act = _augment_sky(t_flat, active, sky)
    flux_all, gram, resid, chi2b = _solve_fluxes(ta, data, ivar, act)

    h_tt = cross = None
    if with_shape_cov and dt_img is not None:
        dt_flat = dt_img.reshape(n_src, NPAR, n_bands, stamp_s * stamp_s) * (
            active & free
        )[:, None, None, None]
        jac_c = (dt_flat * flux_all[:, :n_src].T[:, None, :, None]).reshape(
            n_src * NPAR, n_bands, stamp_s * stamp_s
        )
        jac_cw = jac_c * ivar[None]
        h_tt = jac_cw.reshape(n_src * NPAR, -1) @ jac_c.reshape(
            n_src * NPAR, -1
        ).T
        cross = jnp.einsum("ibp,kbp->bik", jac_cw, ta)

    res = _finalize_from_state(
        theta,
        x0,
        y0,
        point,
        active,
        free,
        psf_k,
        data,
        ivar,
        kx,
        ky,
        stamp_s,
        fft_n,
        sky=sky,
        t_flat=t_flat,
        flux_all=flux_all,
        gram=gram,
        resid=resid,
        chi2b=chi2b,
        h_tt=h_tt,
        cross=cross,
        with_shape_cov=with_shape_cov,
        with_skysig=with_skysig,
        keep_images=keep_images,
        sig_floor=sig_floor,
    )
    if return_templates:
        return res, t_flat
    return res


def _psf_eval_from_templates(
    t_flat,
    theta0,
    x0_0,
    y0_0,
    active,
    psf_k,
    data,
    ivar,
    kx,
    ky,
    tbl,
    stamp_s,
    fft_n,
    sky: bool,
):
    """Point-source target fit reusing already-rendered neighbour templates."""
    t0_pt = _template_only_one(
        theta0, x0_0, y0_0, jnp.bool_(True), psf_k, kx, ky, tbl, stamp_s, fft_n
    )
    t0_pt = (t0_pt * active[0]).reshape(t_flat.shape[1], stamp_s * stamp_s)
    t_pt = t_flat.at[0].set(t0_pt)
    ta, act = _augment_sky(t_pt, active, sky)
    flux_all, gram, resid, chi2b = _solve_fluxes(ta, data, ivar, act)
    cov_f64 = jnp.linalg.inv(gram.astype(jnp.float64))
    var_fixed = jnp.maximum(cov_f64[:, 0, 0], 1e-30)
    t0 = jnp.maximum(t0_pt, 0.0)
    norm = jnp.maximum(jnp.sum(t0, axis=-1), 1e-12)
    return dict(
        flux=flux_all[:, 0],
        flux_ivar=(1.0 / var_fixed).astype(jnp.float32),
        chi2b=chi2b,
        rchisq=jnp.sum(t0 * ivar * resid * resid, axis=-1) / norm,
    )


def _lm_trial_theta(theta, h_mat, g_vec, lam):
    """Compute bounded Levenberg-Marquardt trial shape and expected chi2 gain."""
    held = _held_directions(theta, g_vec.reshape(theta.shape))
    keep = jnp.eye(len(held)) - held
    h_free = keep @ h_mat.astype(jnp.float64) @ keep + held
    g_free = keep @ g_vec.astype(jnp.float64)
    gain = g_free @ jnp.linalg.solve(h_free, g_free)
    dh = jnp.maximum(jnp.diag(h_free), 1e-12)
    step = (
        jnp.linalg.solve(h_free + jnp.diag(lam * dh), g_free)
        .astype(theta.dtype)
        .reshape(theta.shape)
    )
    step = jnp.where(jnp.isfinite(step), step, 0.0)
    return _clip_theta(theta + step), gain


def _fit_one(
    start,
    lam,
    theta0,
    x0,
    y0,
    point,
    active,
    free,
    psf_k,
    data,
    ivar,
    wm,
    kx,
    ky,
    tbl,
    stamp_s,
    fft_n,
    n_iter,
    sky: bool,
    keep_images: bool = False,
    sig_w=None,
    sig_floor: float = 0.0,
    skip_inactive: bool = False,
    cheap_trial: bool = False,
    uniform_wm: bool = False,
):
    """Run Levenberg-Marquardt variable projection on one scene.

    From ``start`` and damping ``lam``, up to ``n_iter`` steps; ``theta0`` is
    the centre of the priors. A parameter at a bound that the data push
    outwards is held there, so that it does not spoil the step of the others.
    """
    n_src = start.shape[0]
    n_bands = data.shape[0]
    d_flat = data.reshape(n_bands, -1)
    w_flat = ivar.reshape(n_bands, -1)
    psig = jnp.asarray(_PRIOR_SIG)

    if cheap_trial:
        t0_img, dt0_img = _templates_and_grads_for_scene(
            start, x0, y0, point, active, psf_k, kx, ky, tbl, stamp_s, fft_n,
            skip_inactive=skip_inactive,
        )
        tf0 = (t0_img * active[:, None, None, None]).reshape(
            n_src, n_bands, stamp_s * stamp_s
        )
        ta0, act0 = _augment_sky(tf0, active, sky)
        fl0, gr0, rs0, c2b0 = _solve_fluxes(ta0, d_flat, w_flat, act0)
        pr0 = (start - theta0) / psig
        c20 = jnp.sum(c2b0 * wm) + jnp.sum(pr0 * pr0 * free[:, None])
        h0, g0, htt0, cr0 = _build_lm_hg(
            start, theta0, active, free, ta0, fl0, gr0, rs0, dt0_img,
            w_flat, wm, stamp_s,
        )

        def _step_cheap(state):
            (
                theta, c2, h_mat, g_vec, lam_cur, _, k,
                tf, fl, gr, rs, c2b, htt, cr,
            ) = state
            trial, gain = _lm_trial_theta(theta, h_mat, g_vec, lam_cur)
            t_tr = _templates_for_scene(
                trial, x0, y0, point, active, psf_k, kx, ky, tbl,
                stamp_s, fft_n, skip_inactive=skip_inactive,
            )
            tf_tr = (t_tr * active[:, None, None, None]).reshape(
                n_src, n_bands, stamp_s * stamp_s
            )
            ta_tr, act_tr = _augment_sky(tf_tr, active, sky)
            fl_tr, gr_tr, rs_tr, c2b_tr = _solve_fluxes(
                ta_tr, d_flat, w_flat, act_tr
            )
            pr = (trial - theta0) / psig
            c2_new = jnp.sum(c2b_tr * wm) + jnp.sum(pr * pr * free[:, None])
            ok = jnp.isfinite(c2_new) & (c2_new < c2)
            lam_next = jnp.clip(
                jnp.where(ok, lam_cur * 0.3, lam_cur * 8.0), 1e-6, 1e8
            )
            h_next, g_next, htt_next, cr_next = jax.lax.cond(
                ok,
                lambda _: _build_lm_hg(
                    trial, theta0, active, free, ta_tr, fl_tr, gr_tr, rs_tr,
                    _grads_for_scene(
                        trial, x0, y0, point, active & free, psf_k, kx, ky,
                        tbl, stamp_s, fft_n, skip_inactive=skip_inactive,
                    ),
                    w_flat, wm, stamp_s,
                ),
                lambda _: (h_mat, g_vec, htt, cr),
                None,
            )
            return (
                jnp.where(ok, trial, theta),
                jnp.where(ok, c2_new, c2),
                h_next,
                g_next,
                lam_next,
                (jnp.abs(gain) < CHI2_TOL) | (lam_next > LAMBDA_STOP),
                k + 1,
                jnp.where(ok, tf_tr, tf),
                jnp.where(ok, fl_tr, fl),
                jnp.where(ok, gr_tr, gr),
                jnp.where(ok, rs_tr, rs),
                jnp.where(ok, c2b_tr, c2b),
                htt_next,
                cr_next,
            )

        (
            theta, chi2, _, _, lam, converged, n_steps,
            t_flat, flux_all, gram, resid, chi2b, h_tt, cross,
        ) = jax.lax.while_loop(
            lambda state: ~state[5] & (state[6] < n_iter),
            _step_cheap,
            (
                start, c20, h0, g0, lam, jnp.bool_(False), jnp.int32(0),
                tf0, fl0, gr0, rs0, c2b0, htt0, cr0,
            ),
        )
        if not uniform_wm:
            dt_fin = _grads_for_scene(
                theta, x0, y0, point, active & free, psf_k, kx, ky, tbl,
                stamp_s, fft_n, skip_inactive=skip_inactive,
            )
            ta_fin, _ = _augment_sky(t_flat, active, sky)
            dt_flat = dt_fin.reshape(
                n_src, NPAR, n_bands, stamp_s * stamp_s
            ) * (active & free)[:, None, None, None]
            jac_c = (
                dt_flat * flux_all[:, :n_src].T[:, None, :, None]
            ).reshape(n_src * NPAR, n_bands, stamp_s * stamp_s)
            jac_cw = jac_c * w_flat[None]
            h_tt = jac_cw.reshape(n_src * NPAR, -1) @ jac_c.reshape(
                n_src * NPAR, -1
            ).T
            cross = jnp.einsum("ibp,kbp->bik", jac_cw, ta_fin)

        out = _finalize_from_state(
            theta,
            x0,
            y0,
            point,
            active,
            free,
            psf_k,
            d_flat,
            w_flat,
            kx,
            ky,
            stamp_s,
            fft_n,
            sky=sky,
            t_flat=t_flat,
            flux_all=flux_all,
            gram=gram,
            resid=resid,
            chi2b=chi2b,
            h_tt=h_tt,
            cross=cross,
            with_shape_cov=True,
            with_skysig=True,
            keep_images=keep_images,
            sig_floor=sig_floor,
        )
    else:
        ev = partial(
            _eval_lm,
            theta0=theta0,
            x0=x0,
            y0=y0,
            point=point,
            active=active,
            free=free,
            psf_k=psf_k,
            data=d_flat,
            ivar=w_flat,
            wm=wm,
            kx=kx,
            ky=ky,
            tbl=tbl,
            stamp_s=stamp_s,
            fft_n=fft_n,
            sky=sky,
        )

        def _step(state):
            theta, c2, h_mat, g_vec, lam_cur, _, k = state
            trial, gain = _lm_trial_theta(theta, h_mat, g_vec, lam_cur)
            c2_new, h_new, g_new = ev(trial)
            ok = jnp.isfinite(c2_new) & (c2_new < c2)
            lam_next = jnp.clip(
                jnp.where(ok, lam_cur * 0.3, lam_cur * 8.0), 1e-6, 1e8
            )
            return (
                jnp.where(ok, trial, theta),
                jnp.where(ok, c2_new, c2),
                jnp.where(ok, h_new, h_mat),
                jnp.where(ok, g_new, g_vec),
                lam_next,
                (jnp.abs(gain) < CHI2_TOL) | (lam_next > LAMBDA_STOP),
                k + 1,
            )

        theta, chi2, _, _, lam, converged, n_steps = jax.lax.while_loop(
            lambda state: ~state[5] & (state[6] < n_iter),
            _step,
            (start, *ev(start), lam, jnp.bool_(False), jnp.int32(0)),
        )

        out, t_flat = _final_eval(
            theta,
            x0,
            y0,
            point,
            active,
            free,
            psf_k,
            d_flat,
            w_flat,
            kx,
            ky,
            tbl,
            stamp_s,
            fft_n,
            sky=sky,
            with_shape_cov=True,
            with_skysig=True,
            keep_images=keep_images,
            return_templates=True,
            sig_floor=sig_floor,
        )
    # Target as point source at converged neighbours (reuses neighbours' t_flat[1:]).
    pout = _psf_eval_from_templates(
        t_flat,
        theta[0],
        x0[0],
        y0[0],
        active,
        psf_k,
        d_flat,
        w_flat,
        kx,
        ky,
        tbl,
        stamp_s,
        fft_n,
        sky=sky,
    )
    out.update(
        theta=theta,
        chi2=chi2,
        lam=lam,
        converged=converged,
        n_steps=n_steps,
        bound_hit=_bound_hit_target(theta[0]),
        psf_flux=pout["flux"],
        psf_flux_ivar=pout["flux_ivar"],
        psf_chi2=pout["chi2b"],
        psf_rchisq=pout["rchisq"],
    )
    if sig_w is not None:
        # GAaP sums every pixel that holds light, masked or not, so the fitted
        # sky (zero unless `sky`) comes off those; blank pixels stay zero.
        sky_stamp = out["sky_level"][:, None, None] * (data != 0.0)
        gf, gv = _gaap_one(
            data - sky_stamp, ivar, psf_k, x0[0], y0[0], sig_w,
            kx, ky, stamp_s, fft_n,
        )
        out["gaap"] = gf
        out["gaap_var"] = gv
    return out


def chunk_for(
    stamp_s: int,
    n_src: int,
    n_bands: int = 6,
    budget: float | None = None,
    platform: str | None = None,
) -> int:
    """Return canonical batch size for a ``(S, K, B)`` bucket on ``platform``
    (``"cpu"`` or ``"gpu"``, by default JAX's own).

    Uses powers of two bounded in ``[8, 1024]`` so persistent XLA cache hits
    are maximised across tiles. A CPU gains nothing from a batch, in which every
    scene waits for the slowest: it takes one scene at a time.

    """
    if budget is None:
        if (platform or jax.default_backend()) != "gpu":
            return 1
        budget = float(os.environ.get("SP_TRACTOR_BUDGET", 1.6e10))
    fft_n = fft_size(stamp_s)
    # Peak per-scene buffer holds K * (NPAR + 1) * B complex half-spectra plus
    # spatial templates/derivatives.
    per_scene = n_src * (NPAR + 1) * n_bands * fft_n * (fft_n // 2 + 1) * 8 * 5
    exp_val = np.clip(np.floor(np.log2(max(budget / per_scene, 1.0))), 3, 10)
    return int(2**exp_val)


def fit_scenes(
    data: np.ndarray,
    ivar: np.ndarray,
    psf_k: jax.Array,
    psf_index: np.ndarray,
    x0: np.ndarray,
    y0: np.ndarray,
    theta0: np.ndarray,
    point: np.ndarray,
    active: np.ndarray,
    free: np.ndarray | None = None,
    morph_bands: np.ndarray | None = None,
    n_iter: int = MAX_STEPS,
    chunk: int | None = None,
    keep_images: bool = False,
    sky: bool = False,
    sig_w: np.ndarray | None = None,
    device=None,
    sig_floor: float = 0.0,
    start: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Fit ``N`` multi-band scenes on GPU or CPU in compiled fixed batches.

    Each scene is fitted until it converges, in at most ``n_iter`` steps from
    ``start`` (by default ``theta0``, the centre of the priors); ``converged``
    and ``n_steps`` say how it went.

    When ``sig_w`` is provided, ideal pixel-PSF GAaP photometry is fused into
    the same device pass (avoiding a second host-to-device copy of stamps),
    on the stamp less the sky fitted under ``sky=True``.
    """
    n_scenes, n_bands, stamp_s, _ = data.shape
    n_src = x0.shape[1]
    fft_n = fft_size(stamp_s)
    if chunk is None:
        platform = None if device is None else device.platform
        chunk = chunk_for(stamp_s, n_src, n_bands, platform=platform)

    wm = (
        np.ones(n_bands, dtype=np.float32)
        if morph_bands is None
        else np.asarray(morph_bands, dtype=np.float32)
    )
    with_gaap = sig_w is not None
    dev = device if device is not None else jax.devices()[0]

    def _cache_key(ch):
        return (
            str(dev),
            stamp_s,
            n_src,
            n_bands,
            tuple(wm.tolist()),
            bool(keep_images),
            bool(with_gaap),
            ch,
        )

    # Reuse an already-compiled full-chunk executable instead of compiling a
    # smaller chunk variant (e.g. during sky=True refits of flagged subsets).
    small = min(chunk, max(chunk // 8, 8))
    if _cache_key(chunk) not in _COMPILED_FIT and n_scenes <= small:
        chunk = small
    key = _cache_key(chunk)
    if key not in _COMPILED_FIT:
        kx, ky = (jax.device_put(k, dev) for k in kgrid(fft_n))
        tbl = jax.device_put(
            jnp.asarray(hankel_table()["s_hat"], dtype=jnp.float32),
            dev,
        )
        wm_j = jax.device_put(jnp.asarray(wm, dtype=jnp.float32), dev)
        is_single = chunk == 1
        uniform_wm = bool(np.all(wm == 1.0))

        def _batch_fn(psfk_cells, limit, sfl, sky_f, scenes):
            def one(pidx, st, lam, t0, a, b, pt, ac, fr, d, w, sw):
                return _fit_one(
                    st, lam, t0, a, b, pt, ac, fr, psfk_cells[pidx], d, w, wm_j,
                    kx, ky, tbl, stamp_s, fft_n, limit, sky_f,
                    keep_images=bool(keep_images),
                    sig_w=sw if with_gaap else None, sig_floor=sfl,
                    skip_inactive=is_single,
                    cheap_trial=is_single,
                    uniform_wm=uniform_wm,
                )

            if is_single:
                return jax.tree.map(
                    lambda x: x[None],
                    one(*(s[0] for s in scenes)),
                )
            return jax.vmap(one)(*scenes)

        _COMPILED_FIT[key] = jax.jit(_batch_fn)

    fn = _COMPILED_FIT[key]
    psf_k_dev = jax.device_put(psf_k, dev)
    sfl_dev = jax.device_put(np.float32(sig_floor), dev)
    sky_dev = jax.device_put(np.bool_(sky), dev)

    def _round(rows, start, lam, limit):
        """Fit the scenes ``rows`` with up to ``limit`` steps from ``start``."""
        columns = (
            (psf_index, np.int32),
            (start, np.float32),
            (lam, np.float32),
            (theta0, np.float32),
            (x0, np.float32),
            (y0, np.float32),
            (point, np.bool_),
            (active, np.bool_),
            (active if free is None else free, np.bool_),
            (data, np.float32),
            (ivar, np.float32),
            (np.zeros(n_scenes) if sig_w is None else sig_w, np.float32),
        )
        outs, inflight = [], None
        for first in range(0, len(rows), chunk):
            sub = rows[first : first + chunk]
            # A short batch repeats its last scene.
            full = np.concatenate([sub, np.repeat(sub[-1:], chunk - len(sub))])
            scenes = [
                jax.device_put(np.asarray(c[full], dtype=t), dev)
                for c, t in columns
            ]
            res = fn(psf_k_dev, np.int32(limit), sfl_dev, sky_dev, scenes)
            if inflight is not None:
                outs.append(_to_host(*inflight))
            inflight = (len(sub), res)
        outs.append(_to_host(*inflight))
        return {k: np.concatenate([o[k] for o in outs]) for k in outs[0]}

    limit = n_iter if chunk == 1 else min(FIRST_ROUND, n_iter)
    lam0 = np.full(n_scenes, LAMBDA_START, dtype=np.float32)
    out = _round(
        np.arange(n_scenes), theta0 if start is None else start, lam0, limit
    )
    done = limit
    while done < n_iter and not out["converged"].all():
        rows = np.flatnonzero(~out["converged"])
        limit = min(2 * limit, n_iter - done)
        again = _round(rows, out["theta"], out["lam"], limit)
        again["n_steps"] += out["n_steps"][rows]
        for k, v in again.items():
            out[k][rows] = v
        done += limit
    out.pop("lam")
    if with_gaap:
        gv = np.maximum(out.pop("gaap_var"), 0.0)
        out["gaap_err"] = np.sqrt(gv).astype(np.float32)
    return out


def _to_host(n_cur, res):
    """The first ``n_cur`` rows of a batch's result, as writable arrays."""
    return {k: np.array(v)[:n_cur] for k, v in jax.device_get(res).items()}


def _gaap_one(data, ivar, psf_k, x0, y0, sig_w, kx, ky, stamp_s, fft_n):
    """Ideal pixel-PSF GAaP flux and variance on one scene (zero fftshift)."""
    ph = kx * x0 + ky * y0
    wk = (
        2.0
        * jnp.pi
        * (sig_w * sig_w)
        * jnp.exp(-0.5 * (sig_w * sig_w) * (kx * kx + ky * ky))
        * (jnp.cos(ph) - 1j * jnp.sin(ph))
    )
    pk_ok = jnp.abs(psf_k) > jnp.float32(1e-3)
    pk_safe = jnp.where(pk_ok, jnp.conj(psf_k), 1.0 + 0.0j)
    ratio = jnp.where(pk_ok, wk[None] / pk_safe, 0.0 + 0.0j)
    ker = jnp.fft.irfft2(ratio, s=(fft_n, fft_n), axes=(-2, -1))[
        :, :stamp_s, :stamp_s
    ]
    gaap = jnp.sum(data * ker, axis=(-2, -1))
    gaap_var = jnp.sum(
        ker * ker / jnp.maximum(ivar, 1e-30) * (ivar > 0.0),
        axis=(-2, -1),
    )
    return gaap, gaap_var


def gaap_photometry(
    data: np.ndarray,
    ivar: np.ndarray,
    psf_k: jax.Array,
    psf_index: np.ndarray,
    x0: np.ndarray,
    y0: np.ndarray,
    sig_w: np.ndarray,
    chunk: int = 2048,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute ideal pixel-PSF GAaP fluxes and errors on the same stamps.

    Parameters
    ----------
    data, ivar : numpy.ndarray
        Scene stamps of shape ``(N, B, S, S)`` float32.
    psf_k : jax.Array
        Precomputed PSF spectra ``(C, B, F, F // 2 + 1)``.
    psf_index : numpy.ndarray
        Per-scene cell index ``(N,)``.
    x0, y0 : numpy.ndarray
        Target stamp positions ``(N,)`` float32.
    sig_w : numpy.ndarray
        Gaussian aperture sigma in pixels ``(N,)`` float32.
    chunk : int, optional
        Batch size per device call, default ``2048``.

    Returns
    -------
    tuple of numpy.ndarray
        ``(gaap_flux, gaap_err)``, each of shape ``(N, B)`` float32.

    """
    n_scenes, n_bands, stamp_s, _ = data.shape
    fft_n = fft_size(stamp_s)
    eff_chunk = chunk
    if n_scenes <= max(chunk // 8, 8):
        eff_chunk = max(chunk // 8, 8)

    key = (stamp_s, n_bands, eff_chunk)
    if key not in _COMPILED_GAAP:
        kx, ky = kgrid(fft_n)

        def _batch_gaap(psfk_cells, pidx, d, v, a, b, sw):
            return jax.vmap(
                lambda _d, _v, _pk, _a, _b, _sw: _gaap_one(
                    _d, _v, _pk, _a, _b, _sw, kx, ky, stamp_s, fft_n
                )
            )(d, v, psfk_cells[pidx], a, b, sw)

        _COMPILED_GAAP[key] = jax.jit(_batch_gaap)

    fn = _COMPILED_GAAP[key]
    flux_parts, var_parts = [], []
    for start in range(0, n_scenes, eff_chunk):
        sl = slice(start, min(start + eff_chunk, n_scenes))
        n_cur = sl.stop - sl.start

        def _pad(arr):
            sub = arr[sl]
            if n_cur < eff_chunk:
                return np.concatenate(
                    [sub, np.repeat(sub[-1:], eff_chunk - n_cur, axis=0)],
                    axis=0,
                )
            return sub

        gf, gv = fn(
            psf_k,
            jnp.asarray(_pad(psf_index), dtype=jnp.int32),
            jnp.asarray(_pad(data), dtype=jnp.float32),
            jnp.asarray(_pad(ivar), dtype=jnp.float32),
            jnp.asarray(_pad(x0), dtype=jnp.float32),
            jnp.asarray(_pad(y0), dtype=jnp.float32),
            jnp.asarray(_pad(sig_w), dtype=jnp.float32),
        )
        flux_parts.append(np.asarray(gf)[:n_cur])
        var_parts.append(np.asarray(gv)[:n_cur])
    gaap_flux = np.concatenate(flux_parts, axis=0).astype(np.float32)
    gaap_var = np.maximum(np.concatenate(var_parts, axis=0), 0.0)
    gaap_err = np.sqrt(gaap_var).astype(np.float32)
    return gaap_flux, gaap_err
