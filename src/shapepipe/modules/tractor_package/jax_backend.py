"""GPU/CPU BATCHED JAX TRACTOR BACKEND.

Forward-model multi-band Sersic photometry and exact pixel-PSF GAaP baseline
in JAX.

Key optimizations over the initial prototype:
- Analytic k-space derivatives of the splined Fourier-Hankel Sersic table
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

import contextlib
import fcntl
import os
import uuid
from functools import partial
from typing import NamedTuple

import numpy as np

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
if not os.environ.get("CUDA_VISIBLE_DEVICES") and not os.path.exists("/dev/nvidia0"):
    os.environ.setdefault("JAX_PLATFORMS", "cpu")

import jax  # noqa: E402
import jax.numpy as jnp  # noqa: E402


def _install_atomic_jax_cache() -> None:
    """Make JAX's unbounded file compilation cache publish entries atomically.

    With default ``max_size = -1`` (``eviction_enabled = False``), JAX's
    ``LRUCache.put`` writes directly to the final cache path without locking,
    leaving concurrent processes across cores or nodes exposed to truncated
    reads and permanently corrupted entries. Writing to a unique temp file and
    calling ``os.replace`` makes cache writes atomic on local disk, NFS, and
    Lustre.
    """
    try:
        from jax._src.lru_cache import _CACHE_SUFFIX, LRUCache
    except ImportError:
        return
    if getattr(LRUCache.put, "_sp_atomic", False):
        return
    orig_put = LRUCache.put

    def _atomic_put(self, key: str, value: bytes) -> None:
        if self.eviction_enabled:
            return orig_put(self, key, value)
        if not key:
            raise ValueError("key cannot be empty")
        cache_path = self.path / f"{key}{_CACHE_SUFFIX}"
        if cache_path.exists():
            return
        tmp = self.path / (
            f".{key}.{os.getpid()}.{uuid.uuid4().hex}{_CACHE_SUFFIX}.tmp"
        )
        try:
            tmp.write_bytes(value)
            os.replace(tmp, cache_path)
        finally:
            tmp.unlink(missing_ok=True)

    _atomic_put._sp_atomic = True
    LRUCache.put = _atomic_put


jax.config.update("jax_enable_x64", True)
# Disable TF32 truncation on Ampere/Hopper GPUs so normal-matrix contractions
# (T^T W T and C^T W C) keep full IEEE float32 precision and match CPU parity.
jax.config.update("jax_default_matmul_precision", "highest")
if os.environ.get("SP_JAX_CACHE_DIR"):
    jax.config.update(
        "jax_compilation_cache_dir",
        os.environ["SP_JAX_CACHE_DIR"],
    )
    if "JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS" not in os.environ:
        jax.config.update("jax_persistent_cache_min_compile_time_secs", 0.0)
        jax.config.update("jax_persistent_cache_min_entry_size_bytes", 0)
    _install_atomic_jax_cache()

from .constants import (  # noqa: E402
    DX_MAX_PIX,
    G_MAX,
    N_MAX,
    N_MIN,
    NPAR,
    PIX_SCALE,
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
# LAMBDA_STOP: rounding then hides any gain. A scene stops after MAX_STEPS in any
# case: those near bright stars, which the model does not describe, creep on for
# long.
CHI2_TOL = 0.1
LAMBDA_START = 1e-2
LAMBDA_STOP = 1e6
MAX_STEPS = 40

_COMPILED_GAAP: dict[tuple, object] = {}
_COMPILED_CACHE_KEYS: set[tuple[str, str]] = set()


@contextlib.contextmanager
def _compile_lock(key: str):
    """Serialize first-time compilation per shape key across processes sharing
    ``SP_JAX_CACHE_DIR``.

    JAX's unbounded ``LRUCache`` writes cache entries directly without locking
    or atomic rename; taking a per-key ``flock`` on the first call for each
    shape prevents concurrent workers from reading truncated entries or
    duplicating compilation while keeping distinct shapes compiling in parallel.
    """
    cache_dir = os.environ.get("SP_JAX_CACHE_DIR", "").strip()
    tag = (cache_dir, key)
    if not cache_dir or tag in _COMPILED_CACHE_KEYS:
        yield
        return
    lock_dir = os.path.join(cache_dir, ".locks")
    try:
        os.makedirs(lock_dir, exist_ok=True)
        fd = open(os.path.join(lock_dir, f"{key}.lock"), "a+b")
    except OSError:
        _COMPILED_CACHE_KEYS.add(tag)
        yield
        return
    try:
        fcntl.flock(fd.fileno(), fcntl.LOCK_EX)
        yield
    except BaseException:
        raise
    else:
        _COMPILED_CACHE_KEYS.add(tag)
    finally:
        try:
            fcntl.flock(fd.fileno(), fcntl.LOCK_UN)
        finally:
            fd.close()


def fft_size(stamp_s: int) -> int:
    """Return the padded FFT side ``F = 2 * S`` for stamp size ``S``."""
    return 2 * int(stamp_s)


def kgrid(fft_n: int) -> tuple[jax.Array, jax.Array]:
    """Return ``(kx, ky)`` angular frequency grids for ``rfft2`` of size F."""
    ky = 2.0 * jnp.pi * jnp.fft.fftfreq(fft_n)
    kx = 2.0 * jnp.pi * jnp.fft.rfftfreq(fft_n)
    ky_g, kx_g = jnp.meshgrid(ky, kx, indexing="ij")
    return kx_g.astype(jnp.float32), ky_g.astype(jnp.float32)


def precompute_psf_k(
    psf: np.ndarray, fft_n: int, bin_factor: int = 1
) -> jax.Array:
    """Transform odd centred PSF stamps ``(..., P, P)`` to ``rfft2`` spectra.

    The PSF centre ``(P - 1) // 2`` is mapped to array index ``(0, 0)`` so
    that multiplying by ``exp(-i (kx * sx + ky * sy))`` and calling
    ``irfft2`` places the convolved source directly at ``(sx, sy)`` inside
    ``[0:S, 0:S]`` with no ``fftshift``. When ``bin_factor > 1``, returns the
    spectrum of the exact ``bin_factor x bin_factor`` block-summed PSF centred
    on the binned pixel grid.

    Parameters
    ----------
    psf : numpy.ndarray
        Unit-normalised (or positive) PSF stamps of shape ``(..., P, P)``.
    fft_n : int
        FFT grid side ``F`` in binned pixels.
    bin_factor : int, optional
        Integer pixel binning factor (default ``1``).

    Returns
    -------
    jax.Array
        Complex64 ``rfft2`` array of shape ``(..., F, F // 2 + 1)``.

    """
    m = int(bin_factor)
    fft_nat = m * int(fft_n)
    p_arr = jnp.asarray(psf, dtype=jnp.float32)
    p_size = p_arr.shape[-1]
    p_arr = p_arr / jnp.maximum(
        jnp.sum(p_arr, axis=(-2, -1), keepdims=True),
        1e-30,
    )
    pad_lo = fft_nat // 2 - p_size // 2
    pad_hi = fft_nat - p_size - pad_lo
    pad_width = [(0, 0)] * (p_arr.ndim - 2) + [
        (pad_lo, pad_hi),
        (pad_lo, pad_hi),
    ]
    padded = jnp.pad(p_arr, pad_width)
    pk_nat = jnp.fft.rfft2(
        jnp.fft.ifftshift(padded, axes=(-2, -1)),
        axes=(-2, -1),
    )
    if m == 1:
        return pk_nat
    kx, ky = kgrid(fft_nat)
    ph = np.float32(0.5 * (m - 1)) * (kx + ky)
    img_nat = jnp.fft.irfft2(
        pk_nat * (jnp.cos(ph) - 1j * jnp.sin(ph)),
        s=(fft_nat, fft_nat),
        axes=(-2, -1),
    )
    sh = img_nat.shape[:-2]
    img_bin = img_nat.reshape(*sh, fft_n, m, fft_n, m).sum(axis=(-3, -1))
    img_bin = img_bin / jnp.maximum(
        jnp.sum(img_bin, axis=(-2, -1), keepdims=True),
        1e-30,
    )
    return jnp.fft.rfft2(img_bin, axes=(-2, -1))


def _spline_at(position, n_knots):
    """Where a quadratic spline is read: the middle one of its three knots, and
    the weights of the three and their derivatives in ``position``."""
    middle = jnp.clip(jnp.round(position), 1, n_knots - 2)
    t = position - middle
    weights = (0.5 * (0.5 - t) ** 2, 0.75 - t * t, 0.5 * (0.5 + t) ** 2)
    return middle.astype(jnp.int32), weights, (t - 0.5, -2.0 * t, t + 0.5)


def _sersic_amp_and_grad(kx, ky, logre, n, g1, g2, point, tbl):
    """Fourier amplitude and analytic derivatives in ``(logre, n, g1, g2)``.

    ``tbl`` holds the coefficients ``spline`` of :func:`.hankel.hankel_table`.
    """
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
    # Not log10(exp(logre) * ...), whose rounding the whole image would share.
    logq = logre * _INV_LN10 + np.float32(0.5) * jnp.log10(u_safe)

    # The index is one number a source: its spline is summed once, over whole
    # rows, and each pixel reads the profile and its slope in n along q alone.
    i, w_n, dw_n = _spline_at((n - HN_MIN) / _DN, HN_KNOTS)
    rows = jax.lax.dynamic_slice_in_dim(tbl, i - 1, 3)
    profile = jnp.stack(w_n) @ rows
    profile_dn = jnp.stack(dw_n) @ rows / _DN
    j, w_q, dw_q = _spline_at((logq - LOGQ_MIN) / _DQ, Q_KNOTS)
    knots = [profile[j + k] for k in (-1, 0, 1)]

    def read(weights, at):
        return sum(w * v for w, v in zip(weights, at))

    near, far = logq < LOGQ_MIN, logq > LOGQ_MAX
    amp = jnp.where(
        point | near, 1.0, jnp.where(far, 0.0, read(w_q, knots))
    )
    flat = point | near | far
    damp_dn = jnp.where(
        flat, 0.0, read(w_q, [profile_dn[j + k] for k in (-1, 0, 1)])
    )
    damp_dlogq = jnp.where(flat, 0.0, read(dw_q, knots) / _DQ)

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


def _phase(theta, x0, y0, kx, ky):
    """Fourier phase that puts a source at its place on the stamp."""
    ph = kx * (x0 + theta[0]) + ky * (y0 + theta[1])
    return jnp.cos(ph) - 1j * jnp.sin(ph)


def _template_one(theta, x0, y0, point, psf_k, kx, ky, tbl, stamp_s, fft_n):
    """Unit-flux PSF-convolved image ``(B, S, S)`` of one source."""
    amp, *_ = _sersic_amp_and_grad(kx, ky, *theta[2:], point, tbl)
    gk = amp * _phase(theta, x0, y0, kx, ky)
    return jnp.fft.irfft2(gk[None] * psf_k, s=(fft_n, fft_n))[
        :, :stamp_s, :stamp_s
    ]


def _gradient_one(theta, x0, y0, point, psf_k, kx, ky, tbl, stamp_s, fft_n):
    """Derivatives ``(6, B, S, S)`` of that image in the source's shape."""
    # Without the barrier, XLA on a CPU computes the profile and the phase anew
    # for each derivative and band, which takes five times as long.
    (amp, *slopes), phase = jax.lax.optimization_barrier((
        _sersic_amp_and_grad(kx, ky, *theta[2:], point, tbl),
        _phase(theta, x0, y0, kx, ky),
    ))
    dk = jnp.stack([-1j * kx * amp, -1j * ky * amp, *slopes]) * phase
    return jnp.fft.irfft2(dk[:, None] * psf_k, s=(fft_n, fft_n))[
        ..., :stamp_s, :stamp_s
    ]


def _solve_fluxes(templates, active, data, ivar):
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


class Scene(NamedTuple):
    """What a fit is given: the stamps, and the K sources on them."""

    psf_index: jax.Array  # the PSF's cell
    x0: jax.Array  # (K,), where detection put the sources
    y0: jax.Array
    theta0: jax.Array  # (K, 6), the centres of the priors
    point: jax.Array  # (K,), a point source
    active: jax.Array  # (K,), a source and not an empty slot
    free: jax.Array  # (K,), its shape is fitted
    data: jax.Array  # (B, S, S)
    ivar: jax.Array
    sig_w: jax.Array  # width of the GAaP aperture


class State(NamedTuple):
    """How far a fit has come. ``templates`` and below are taken at ``theta``;
    the axis of K + 1 is the sources and the sky."""

    theta: jax.Array  # (K, 6)
    lam: jax.Array  # damping of the next step
    chi2: jax.Array  # with the priors
    n_steps: jax.Array  # -1 until the start itself has been evaluated
    better: jax.Array  # the last step lowered chi2
    converged: jax.Array
    templates: jax.Array  # (K, B, S * S)
    flux: jax.Array  # (B, K + 1)
    gram: jax.Array  # (B, K + 1, K + 1)
    resid: jax.Array  # (B, S * S)
    chi2b: jax.Array  # (B,)
    hess: jax.Array  # (6 K, 6 K), in the shapes, with the fluxes at their best
    grad: jax.Array  # (6 K,)
    shift: jax.Array  # (B, K + 1, 6 K), minus the best fluxes' change with shape


def _start_state(theta, n_bands: int, stamp_s: int) -> State:
    """A fit about to evaluate its start ``theta``."""
    n_src = len(theta)
    n_shape, n_flux, n_pix = n_src * NPAR, n_src + 1, stamp_s * stamp_s
    zeros = partial(jnp.zeros, dtype=jnp.float32)
    return State(
        theta=theta,
        lam=jnp.float32(LAMBDA_START),
        chi2=jnp.float32(0.0),
        n_steps=jnp.int32(-1),
        better=jnp.bool_(False),
        converged=jnp.bool_(False),
        templates=zeros((n_src, n_bands, n_pix)),
        flux=zeros((n_bands, n_flux)),
        gram=zeros((n_bands, n_flux, n_flux)),
        resid=zeros((n_bands, n_pix)),
        chi2b=zeros(n_bands),
        hess=jnp.eye(n_shape),
        grad=zeros(n_shape),
        shift=jnp.zeros((n_bands, n_flux, n_shape)),
    )


def _grid(tables):
    """``(kx, ky, profile table, S, F)`` from the first three."""
    fft_n = tables[0].shape[0]
    return (*tables, fft_n // 2, fft_n)


def _each_source(draw, used, theta, scene, psf_k, tables, one_by_one):
    """``draw`` for each source, zero where it is not ``used``.

    ``one_by_one`` spends no time on those, which a batch of scenes cannot.
    """
    def one(args):
        used, *source = args
        image = partial(draw, *source, psf_k, *_grid(tables))
        empty = jax.eval_shape(image)
        return jax.lax.cond(
            used, image, lambda: jnp.zeros(empty.shape, empty.dtype)
        )

    each = jax.lax.map if one_by_one else lambda f, xs: jax.vmap(f)(xs)
    return each(one, (used, theta, scene.x0, scene.y0, scene.point))


def _trial(state, scene, psf_k, tables, sky, one_by_one=False) -> State:
    """Take one Levenberg-Marquardt step, and keep it if chi2 falls.

    ``hess``, ``grad`` and ``shift`` stay those of the old shapes: after a step
    that is ``better``, :func:`_slopes` has to follow. A parameter at a bound
    that the data push outwards is held there, so that it does not spoil the
    step of the others. The first step stays at the start, to evaluate it.
    """
    first = state.n_steps < 0
    held = _held_directions(state.theta, state.grad.reshape(-1, NPAR))
    keep = jnp.eye(len(held)) - held
    hess = keep @ state.hess @ keep + held
    grad = keep @ state.grad
    gain = grad @ jnp.linalg.solve(hess, grad)
    damping = state.lam * jnp.maximum(jnp.diag(hess), 1e-12)
    step = jnp.linalg.solve(hess + jnp.diag(damping), grad)
    step = jnp.where(jnp.isfinite(step), step, 0.0).astype(state.theta.dtype)
    theta = jnp.where(
        first, state.theta, _clip_theta(state.theta + step.reshape(-1, NPAR))
    )

    n_src, n_bands = len(theta), len(scene.data)
    if one_by_one:
        need_draw = scene.active & (first | scene.free)
        drawn = _each_source(
            _template_one, need_draw, theta, scene, psf_k, tables, True
        ).reshape(n_src, n_bands, -1)
        templates = jnp.where(
            need_draw[:, None, None], drawn, state.templates
        )
    else:
        templates = _each_source(
            _template_one, scene.active, theta, scene, psf_k, tables, False
        ).reshape(n_src, n_bands, -1)
    flux, gram, resid, chi2b = _solve_fluxes(
        *_augment_sky(templates, scene.active, sky),
        scene.data.reshape(n_bands, -1),
        scene.ivar.reshape(n_bands, -1),
    )
    prior = ((theta - scene.theta0) / _PRIOR_SIG) ** 2 * scene.free[:, None]
    chi2 = jnp.sum(chi2b) + jnp.sum(prior)

    better = first | (jnp.isfinite(chi2) & (chi2 < state.chi2))
    lam = jnp.clip(state.lam * jnp.where(better, 0.3, 8.0), 1e-6, 1e8)
    new = state._replace(
        theta=theta, chi2=chi2, templates=templates, flux=flux, gram=gram,
        resid=resid, chi2b=chi2b,
    )
    return jax.tree.map(partial(jnp.where, better), new, state)._replace(
        lam=jnp.where(first, state.lam, lam),
        n_steps=state.n_steps + 1,
        better=better,
        converged=~first & ((jnp.abs(gain) < CHI2_TOL) | (lam > LAMBDA_STOP)),
    )


def _slopes(state, scene, psf_k, tables, sky, one_by_one=False) -> State:
    """The derivatives at the state's shapes, the fluxes following at their best."""
    n_src, n_bands = len(state.theta), len(scene.data)
    n_shape = n_src * NPAR
    n_pix = scene.data.shape[1] * scene.data.shape[2]
    sw = jnp.sqrt(jnp.maximum(scene.ivar.reshape(n_bands, -1), 0.0))
    used = scene.active & scene.free

    def one_src(args):
        u, th_k, x0_k, y0_k, pt_k, fl_k = args

        def work():
            g = (
                _gradient_one(
                    th_k, x0_k, y0_k, pt_k, psf_k, *_grid(tables)
                )
                .reshape(NPAR, n_bands, n_pix)
                .transpose(1, 0, 2)
            )
            return g * (fl_k[:, None, None] * sw[:, None, :])

        return jax.lax.cond(
            u,
            work,
            lambda: jnp.zeros((n_bands, NPAR, n_pix), dtype=jnp.float32),
        )

    each = jax.lax.map if one_by_one else lambda f, xs: jax.vmap(f)(xs)
    jw_kb = each(
        one_src,
        (
            used,
            state.theta,
            scene.x0,
            scene.y0,
            scene.point,
            state.flux.T[:n_src],
        ),
    )
    light, _ = _augment_sky(state.templates, scene.active, sky)
    light_w = (light * sw[None]).transpose(1, 0, 2)
    resid_w = state.resid * sw

    def one_band(acc, band_i):
        jw_b = jw_kb[:, band_i, :, :].reshape(n_shape, n_pix)
        return (
            acc + jw_b @ jw_b.T,
            (light_w[band_i] @ jw_b.T, jw_b @ resid_w[band_i]),
        )

    hess_raw, (cross_f32, grad_b) = jax.lax.scan(
        one_band,
        jnp.zeros((n_shape, n_shape), dtype=jnp.float32),
        jnp.arange(n_bands),
    )
    cross = cross_f32.astype(jnp.float64)
    shift = jnp.linalg.solve(state.gram.astype(jnp.float64), cross)
    hess = hess_raw - jnp.einsum("bki,bkj->ij", cross, shift)
    grad = jnp.sum(grad_b, axis=0)

    prior = (scene.free[:, None] / _PRIOR_SIG**2).reshape(-1)
    return state._replace(
        hess=0.5 * (hess + hess.T)
        + jnp.diag(jnp.where(prior > 0.0, prior, 1.0)),
        grad=grad - prior * (state.theta - scene.theta0).reshape(-1),
        shift=shift,
    )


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
    ivar_raw=None,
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
    iv_noise = ivar if ivar_raw is None else ivar_raw
    sw_var = jnp.sum(
        v_eff * v_eff / jnp.maximum(iv_noise, jnp.float32(1e-30))
        * (iv_noise > 0.0),
        axis=-1,
    )
    return (
        sw_flux.astype(jnp.float32),
        jnp.maximum(sw_var, 0.0).astype(jnp.float32),
    )


def _finish(state, scene, psf_k, tables, sky, sig_floor, raw_ivar=None):
    """What the catalogue takes from a fit: the target's fluxes and errors."""
    kx, ky, tbl, stamp_s, fft_n = _grid(tables)
    n_bands = len(scene.data)
    data = scene.data.reshape(n_bands, -1)
    ivar = scene.ivar.reshape(n_bands, -1)
    noise_ivar = scene.ivar if raw_ivar is None else raw_ivar
    noise_ivar_flat = noise_ivar.reshape(n_bands, -1)
    templates, resid = state.templates, state.resid
    flux = state.flux[:, 0]
    npix = jnp.sum(ivar > 0.0, axis=-1)

    # Errors with the shapes given, and with what their own errors add.
    light, used = _augment_sky(templates, scene.active, sky)
    cov = jnp.linalg.inv(state.gram.astype(jnp.float64))
    var_fixed = jnp.where(cov[:, 0, 0] > 0.0, cov[:, 0, 0], jnp.nan)
    moves = state.shift[:, 0]
    var_shape = jnp.einsum(
        "bi,ib->b", moves, jnp.linalg.solve(state.hess, moves.T)
    )
    var_shape = jnp.where(
        jnp.isfinite(var_shape), jnp.maximum(var_shape, 0.0), 0.0
    )

    # The sky that the same shapes would leave, in its error.
    # A sky whose variance is not positive cannot be told from an extended
    # model that absorbed stray light; clamping sky_var to 1e-30 drives
    # |skysig| >> 5 and asks for the second fit with a free sky.
    sky_flux, sky_gram, _, _ = _solve_fluxes(
        *_augment_sky(templates, scene.active, True), data, ivar
    )
    sky_var = jnp.linalg.inv(sky_gram.astype(jnp.float64))[:, -1, -1]
    skysig = sky_flux[:, -1] / jnp.sqrt(jnp.maximum(sky_var, 1e-30))

    def on_target(template, resid):
        """The template's sum, and the residuals' chi2 weighted by it."""
        t0 = jnp.maximum(template, 0.0)
        norm = jnp.maximum(jnp.sum(t0, axis=-1), 1e-12)
        return t0, norm, jnp.sum(t0 * ivar * resid**2, axis=-1) / norm

    t0, norm, rchisq = on_target(templates[0], resid)
    others = jnp.einsum(
        "bk,kbp->bp", state.flux[:, 1:-1], templates[1:]
    )

    # The target as a point source, its neighbours as they are.
    star = _template_one(
        state.theta[0], scene.x0[0], scene.y0[0], jnp.bool_(True), psf_k,
        *_grid(tables),
    ).reshape(n_bands, -1) * scene.active[0]
    psf_flux, psf_gram, psf_resid, psf_chi2 = _solve_fluxes(
        light.at[0].set(star), used, data, ivar
    )
    psf_var = jnp.linalg.inv(psf_gram.astype(jnp.float64))[:, 0, 0]

    sw_flux, sw_var = _shape_weighted_one(
        state.theta[0], scene.x0[0], scene.y0[0], scene.point[0], psf_k, resid,
        flux, templates[0], light, used, cov, ivar, kx, ky, stamp_s, fft_n,
        jnp.where(sig_floor > 0.0, sig_floor, 0.7 / PIX_SCALE),
        ivar_raw=noise_ivar_flat,
    )
    # GAaP sums the sky-subtracted stamp, using the fitted scene model on
    # masked (ivar <= 0) pixels so saturated cores and masked trails never
    # leak into the aperture.
    scene_model = (flux[:, None] * templates[0] + others).reshape(
        n_bands, stamp_s, stamp_s
    )
    gaap_data = jnp.where(
        scene.ivar > 0.0,
        scene.data - state.flux[:, -1, None, None],
        scene_model,
    )
    gaap, gaap_var = _gaap_one(
        gaap_data,
        noise_ivar, psf_k, scene.x0[0], scene.y0[0], scene.sig_w, kx, ky,
        stamp_s, fft_n,
    )
    single = partial(jnp.asarray, dtype=jnp.float32)
    return dict(
        theta=state.theta,
        chi2=state.chi2,
        converged=state.converged,
        n_steps=state.n_steps,
        bound_hit=_bound_hit_target(state.theta[0]),
        flux=flux,
        flux_ivar=single(1.0 / var_fixed),
        flux_var_tot=single(var_fixed + var_shape),
        flux_ivar_iso=state.gram[:, 0, 0],
        sky_level=state.flux[:, -1],
        skysig=single(jnp.where(npix > 0, skysig, 0.0)),
        chi2b=state.chi2b,
        npix=npix,
        rchisq=rchisq,
        fracflux=jnp.sum(t0 * others, axis=-1)
        / jnp.maximum(flux * jnp.sum(t0 * t0, axis=-1), 1e-30),
        fracmasked=jnp.sum(t0 * (ivar <= 0.0), axis=-1) / norm,
        fracin=jnp.sum(t0, axis=-1),
        psf_flux=psf_flux[:, 0],
        psf_flux_ivar=single(1.0 / jnp.maximum(psf_var, 1e-30)),
        psf_chi2=psf_chi2,
        psf_rchisq=on_target(star, psf_resid)[2],
        sw_flux=sw_flux,
        sw_var=sw_var,
        gaap=gaap,
        gaap_err=jnp.sqrt(jnp.maximum(gaap_var, 0.0)),
    )


@jax.jit
def _fit_alone(theta, scene, raw_ivar, n_iter, sig_floor, psf_k, tables, sky):
    """Fit one scene from start to finish, as a CPU does."""
    shared = psf_k[scene.psf_index], tables, sky

    def step(state):
        state = _trial(state, scene, *shared, one_by_one=True)
        return jax.lax.cond(
            state.better,
            lambda: _slopes(state, scene, *shared, one_by_one=True),
            lambda: state,
        )

    state = jax.lax.while_loop(
        lambda s: (s.n_steps < 0) | (~s.converged & (s.n_steps < n_iter)),
        step,
        _start_state(theta, *scene.data.shape[:2]),
    )
    return _finish(state, scene, *shared, sig_floor, raw_ivar)


def _on_rows(work):
    """Make ``work``, on one scene, run on the scenes ``rows`` of many at once.

    Rows past the last scene fill up a batch.
    """
    def run(states, scenes, rows, psf_k, *shared):
        def one(state, scene):
            return work(state, scene, psf_k[scene.psf_index], *shared)

        return jax.vmap(one)(*jax.tree.map(
            lambda x: jnp.take(x, rows, axis=0, mode="clip"), (states, scenes)
        ))

    return run


def _updated(work):
    """:func:`_on_rows` for ``work`` that moves a state on: all the states."""
    def run(states, scenes, rows, *shared):
        return jax.tree.map(
            lambda x, new: x.at[rows].set(new, mode="drop"),
            states, _on_rows(work)(states, scenes, rows, *shared),
        )

    return jax.jit(run, donate_argnums=0)


_start_rows = jax.jit(
    jax.vmap(_start_state, (0, None, None)), static_argnums=(1, 2)
)
_trial_rows = _updated(_trial)
_slopes_rows = _updated(_slopes)


@jax.jit
def _finish_rows(states, scenes, raw_ivars, rows, psf_k, *shared):
    def one(state, scene, raw_ivar):
        return _finish(state, scene, psf_k[scene.psf_index], *shared, raw_ivar)

    return jax.vmap(one)(*jax.tree.map(
        lambda x: jnp.take(x, rows, axis=0, mode="clip"),
        (states, scenes, raw_ivars),
    ))


def _fit_together(
    theta, scenes, raw_ivars, n_scenes, n_iter, sig_floor, chunk, *shared
):
    """Fit the first ``n_scenes`` in batches of ``chunk``, as a GPU does.

    All stay on the device; each round takes the scenes that have not converged,
    and computes derivatives for those whose last step was better.
    """
    room = len(theta)
    small = max(chunk // 8, 8)

    def batches(rows, small=small):
        while len(rows):
            size = small if len(rows) <= chunk // 2 else chunk
            part, rows = rows[:size], rows[size:]
            yield np.pad(part, (0, size - len(part)), constant_values=room)

    states = _start_rows(theta, *scenes.data.shape[1:3])
    rows = np.arange(n_scenes)
    for _ in range(n_iter + 1):
        for part in batches(rows):
            states = _trial_rows(states, scenes, part, *shared)
        for part in batches(rows[np.asarray(states.better)[rows]]):
            states = _slopes_rows(states, scenes, part, *shared)
        rows = rows[~np.asarray(states.converged)[rows]]
        if not len(rows):
            break
    # One size of batch, since compiling another costs more than it saves.
    return [
        _finish_rows(states, scenes, raw_ivars, part, *shared, sig_floor)
        for part in batches(np.arange(n_scenes), small=chunk)
    ]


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
    are maximised across tiles. A CPU takes one scene at a time, which lets it
    skip empty slots and derivatives that are not needed.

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


def room_for(chunk: int) -> int:
    """How many scenes to hold on a device so that batches of ``chunk`` are full."""
    return chunk * max(256 // chunk, 4)


def _apply_model_error_impl(data, ivar, frac):
    """Add ``(frac * local_excess)^2`` to pixel variance on device.

    Uses the valid-pixel (``ivar > 0``) 8-neighbour ring average (excluding the
    central pixel) minus each stamp's valid outer-border median so white sky
    noise is uncorrelated with the weights, masked trails or tile edges do not
    contaminate valid pixels, and flat stray-light pedestals leave weights
    unchanged.
    """
    valid = ivar > 0.0
    b_data = jnp.concatenate(
        [
            data[..., 0, :],
            data[..., -1, :],
            data[..., 1:-1, 0],
            data[..., 1:-1, -1],
        ],
        axis=-1,
    )
    b_ok = jnp.concatenate(
        [
            valid[..., 0, :],
            valid[..., -1, :],
            valid[..., 1:-1, 0],
            valid[..., 1:-1, -1],
        ],
        axis=-1,
    )
    bg_raw = jnp.nanmedian(
        jnp.where(b_ok, b_data, jnp.float32(jnp.nan)), axis=-1
    )
    bg = jnp.where(jnp.isfinite(bg_raw), bg_raw, jnp.float32(0.0))[
        ..., None, None
    ]
    pad_w = ((0, 0),) * (data.ndim - 2) + ((1, 1), (1, 1))
    pd = jnp.pad(
        jnp.where(valid, data, jnp.float32(0.0)), pad_w, mode="constant"
    )
    pm = jnp.pad(valid.astype(jnp.float32), pad_w, mode="constant")
    ring_sum = (
        pd[..., :-2, :-2]
        + pd[..., :-2, 1:-1]
        + pd[..., :-2, 2:]
        + pd[..., 1:-1, :-2]
        + pd[..., 1:-1, 2:]
        + pd[..., 2:, :-2]
        + pd[..., 2:, 1:-1]
        + pd[..., 2:, 2:]
    )
    ring_cnt = (
        pm[..., :-2, :-2]
        + pm[..., :-2, 1:-1]
        + pm[..., :-2, 2:]
        + pm[..., 1:-1, :-2]
        + pm[..., 1:-1, 2:]
        + pm[..., 2:, :-2]
        + pm[..., 2:, 1:-1]
        + pm[..., 2:, 2:]
    )
    ring = jnp.where(ring_cnt > 0.0, ring_sum / jnp.maximum(ring_cnt, 1.0), bg)
    excess = jnp.maximum(ring - bg, jnp.float32(0.0))
    return jnp.where(
        valid,
        ivar / (1.0 + ivar * (jnp.asarray(frac, jnp.float32) * excess) ** 2),
        jnp.float32(0.0),
    )


_apply_model_error = jax.jit(_apply_model_error_impl)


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
    n_iter: int = MAX_STEPS,
    chunk: int | None = None,
    sky: bool = False,
    sig_w: np.ndarray | None = None,
    device=None,
    sig_floor: float = 0.0,
    start: np.ndarray | None = None,
    model_err: np.ndarray | float = 0.0,
    pix_scale: float = PIX_SCALE,
) -> dict[str, np.ndarray]:
    """Fit ``N`` multi-band scenes of ``K`` sources on a GPU or a CPU.

    Each scene is fitted until it converges, in at most ``n_iter`` steps from
    ``start`` (by default ``theta0``, the centre of the priors); ``converged``
    and ``n_steps`` say how it went. A ``chunk`` of 1 fits one scene after the
    other, a larger one that many at once.

    ``sig_w`` is the width of the GAaP apertures, whose fluxes are taken on the
    stamp less the sky fitted under ``sky=True``; without it they are zero.
    ``model_err`` is each scene's share of the local light that its pixels'
    errors take in for what the model can't describe.
    """
    n_scenes, n_bands, stamp_s, _ = data.shape
    model_err = np.broadcast_to(np.float32(model_err), n_scenes)
    dev = device if device is not None else jax.devices()[0]
    if chunk is None:
        chunk = chunk_for(
            stamp_s, x0.shape[1], n_bands, platform=dev.platform
        )

    def on_device(x, dtype):
        return jax.device_put(np.asarray(x, dtype=dtype), dev)

    theta = np.asarray(theta0 if start is None else start, np.float32)
    scenes = Scene(
        psf_index=np.asarray(psf_index, np.int32),
        x0=np.asarray(x0, np.float32),
        y0=np.asarray(y0, np.float32),
        theta0=np.asarray(theta0, np.float32),
        point=np.asarray(point, bool),
        active=np.asarray(active, bool),
        free=np.asarray(active if free is None else free, bool),
        data=np.asarray(data, np.float32),
        ivar=np.asarray(ivar, np.float32),
        sig_w=np.zeros(n_scenes, np.float32)
        if sig_w is None
        else np.asarray(sig_w, np.float32),
    )
    tables = (
        *kgrid(fft_size(stamp_s)),
        on_device(hankel_table()["spline"], np.float32),
    )
    shared = (
        jax.device_put(psf_k, dev),
        jax.device_put(tables, dev),
        on_device(sky, bool),
    )
    sig_floor_val = (
        float(sig_floor) if float(sig_floor) > 0.0 else 0.7 / float(pix_scale)
    )
    sig_floor = on_device(sig_floor_val, np.float32)

    if chunk == 1:
        me_key = f"model_err_{dev.platform}_{n_bands}_{stamp_s}"
        fit_key = (
            f"fit_{dev.platform}_{psf_k.shape[0]}_{n_bands}"
            f"_{stamp_s}_{x0.shape[1]}"
        )
        fits = []
        for i in range(n_scenes):
            th_i, sc_i = jax.device_put(
                jax.tree.map(lambda x: x[i], (theta, scenes)), dev
            )
            raw_iv_i = sc_i.ivar
            if model_err[i] > 0.0:
                with _compile_lock(me_key):
                    sc_i = sc_i._replace(
                        ivar=_apply_model_error(
                            sc_i.data, raw_iv_i, model_err[i]
                        )
                    )
            with _compile_lock(fit_key):
                fit_i = jax.device_get(
                    _fit_alone(
                        th_i, sc_i, raw_iv_i, n_iter, sig_floor, *shared
                    )
                )
            fits.append(jax.tree.map(lambda x: x[None], fit_i))
    else:
        # Always the same number of scenes, for which the code is compiled.
        room = room_for(chunk)
        me_key = f"model_err_bat_{dev.platform}_{n_bands}_{stamp_s}_{room}"
        fit_key = (
            f"fit_bat_{dev.platform}_{psf_k.shape[0]}_{n_bands}"
            f"_{stamp_s}_{x0.shape[1]}_{chunk}"
        )
        fits = []
        for first in range(0, n_scenes, room):
            def fill(x):
                part = x[first : first + room]
                full = np.zeros((room, *x.shape[1:]), x.dtype)
                full[: len(part)] = part
                return jax.device_put(full, dev)

            th_b, sc_b = jax.tree.map(fill, (theta, scenes))
            raw_iv_b = sc_b.ivar
            if model_err.any():
                with _compile_lock(me_key):
                    sc_b = sc_b._replace(ivar=_apply_model_error(
                        sc_b.data, raw_iv_b, fill(model_err)[:, None, None, None]
                    ))
            n_real = min(n_scenes - first, room)
            batch_fit_key = f"{fit_key}_{'s' if n_real <= chunk // 2 else 'l'}"
            with _compile_lock(batch_fit_key):
                fits += jax.device_get(_fit_together(
                    th_b, sc_b, raw_iv_b,
                    n_real, n_iter, sig_floor, chunk, *shared,
                ))
    return {
        k: np.concatenate([fit[k] for fit in fits])[:n_scenes]
        for k in fits[0]
    }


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
