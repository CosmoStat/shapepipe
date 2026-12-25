"""ZERO-COMPILE CPU KERNELS FOR THE PIXEL PSF FIT.

Exact NumPy, SciPy LAPACK (``dpotrf``/``dpotrs``/``dtrtri``/``dpotri``), and PocketFFT
implementations of the pixel PSF's numerical kernels, parallelized across
``shapepipe.utilities.threads.claimed()`` cores via :class:`ThreadPoolExecutor`.

Matches the JAX GPU path to float64 rounding (< 1e-11) while avoiding JAX import,
XLA startup, per-exposure compilation, bucket padding, and multi-GB intermediates on CPU.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import math
import os

import numpy as np
from scipy.fft import irfft2, rfft2
from scipy.linalg import cho_solve, lapack, solve_triangular
from scipy.optimize import minimize

from shapepipe.utilities import threads

N_CCDS_FULL = 40
STAR_BUCKETS = (512, 1024, 1536, 2048, 2304, 2560, 2816, 3072, 3328, 3584, 4096, 5120)
CCD_STAR_BUCKETS = (48, 80, 112, 160, 224, 320)


def next_bucket(n: int, buckets: tuple = STAR_BUCKETS) -> int:
    """Return the smallest shape bucket >= ``n`` to eliminate per-exposure XLA recompiles."""
    for b in buckets:
        if n <= b:
            return b
    return int(((n + 255) // 256) * 256)


_JAX_HAS_GPU_CACHE: bool | None = None


def _jax_has_gpu() -> bool:
    global _JAX_HAS_GPU_CACHE
    if _JAX_HAS_GPU_CACHE is None:
        try:
            import jax

            _JAX_HAS_GPU_CACHE = bool(jax.devices("gpu"))
        except Exception:
            _JAX_HAS_GPU_CACHE = False
    return _JAX_HAS_GPU_CACHE


def use_cpu_backend(backend: str = "auto") -> bool:
    """Return True when ``backend`` resolves to the zero-compile CPU engine."""
    norm = str(backend or "auto").strip().lower()
    if norm not in ("auto", "gpu", "cpu"):
        raise ValueError(f"Unknown backend {backend!r}; expected 'auto', 'gpu', or 'cpu'")
    if norm == "cpu":
        return True
    if norm == "gpu":
        return False
    return not (threads.jax_gpu_visible() and _jax_has_gpu())


def _n_workers() -> int:
    blas = max(
        int(os.environ.get("OPENBLAS_NUM_THREADS") or 1),
        int(os.environ.get("MKL_NUM_THREADS") or 1),
        int(os.environ.get("OMP_NUM_THREADS") or 1),
    )
    return max(1, min(int(threads.claimed()) // blas, 8))


def _pcall(pool: ThreadPoolExecutor | None, *fns):
    """Run callables concurrently on ``pool`` (using caller thread for the last one)."""
    if pool is None or len(fns) <= 1:
        return [fn() for fn in fns]
    futs = [pool.submit(fn) for fn in fns[:-1]]
    last = fns[-1]()
    return [f.result() for f in futs] + [last]


def _pmap(fn, items, pool: ThreadPoolExecutor | None = None):
    """Map ``fn`` over ``items``, using ``pool`` or a short-lived pool when helpful."""
    items = list(items)
    if len(items) <= 1:
        return [fn(x) for x in items]
    if pool is not None:
        return list(pool.map(fn, items))
    nw = _n_workers()
    if nw <= 1:
        return [fn(x) for x in items]
    with ThreadPoolExecutor(max_workers=min(nw, len(items))) as local:
        return list(local.map(fn, items))


def centered_real_dft_matrix(n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact orthonormal centered real DFT matrix ``Q`` (n x n) for odd ``n``.

    For any real 2D symmetric Fourier multiplier ``M(ky, kx) = M(-ky, kx) = M(ky, -kx)``,
    ``Q.T @ ((Q @ X @ Q.T) * M_real) @ Q`` equals ``irfft2(rfft2(X) * M)`` to machine
    precision, and 90-degree rotation parity is given by ``par`` (+1 even, -1 odd).
    """
    if n % 2 == 0 or n <= 0:
        raise ValueError(f"centered_real_dft_matrix requires positive odd n, got {n}")
    m = (n - 1) // 2
    j = np.arange(n, dtype=np.float64) - m
    Q = np.empty((n, n), dtype=np.float64)
    freq = np.empty(n, dtype=np.int64)
    par = np.ones(n, dtype=np.float64)
    Q[0, :] = 1.0 / math.sqrt(n)
    freq[0] = 0
    scale = math.sqrt(2.0 / n)
    for k in range(1, m + 1):
        ang = 2.0 * math.pi * k * j / n
        Q[2 * k - 1, :] = scale * np.cos(ang)
        Q[2 * k, :] = scale * np.sin(ang)
        freq[2 * k - 1] = k
        freq[2 * k] = k
        par[2 * k] = -1.0
    return Q, freq, par


def _lanczos_1d(offsets_1d: np.ndarray, n_model: int, n_native: int, sampling: float, a: int) -> np.ndarray:
    """Sparse-support 1D Lanczos-a resampling matrices ``(N, n_native, n_model)``."""
    native = (np.arange(n_native, dtype=np.float64) - (n_native // 2))[None, :] - offsets_1d[:, None]
    x = ((n_model // 2) + native / sampling)[:, :, None] - np.arange(n_model, dtype=np.float64)[None, None, :]
    m = np.abs(x) < a
    w = np.zeros_like(x)
    xm = x[m]
    w[m] = np.sinc(xm) * np.sinc(xm / a)
    s = np.sum(w, axis=2, keepdims=True)
    return np.where(s > 0.5, w / np.maximum(s, 0.5), w)


def precompute_lanczos_1d(
    offsets: np.ndarray, n_model: int, n_native: int, sampling: float, a: int = 3
) -> tuple[np.ndarray, np.ndarray]:
    """Precompute separable 1D Lanczos-a matrices ``(kx, ky)`` for ``(N, 2)`` offsets."""
    off = np.asarray(offsets, dtype=np.float64)
    nw = _n_workers()
    if len(off) >= 64 and nw > 1:
        with ThreadPoolExecutor(max_workers=2) as pool:
            fx = pool.submit(_lanczos_1d, off[:, 0], n_model, n_native, sampling, a)
            ky = _lanczos_1d(off[:, 1], n_model, n_native, sampling, a)
            return fx.result(), ky
    return _lanczos_1d(off[:, 0], n_model, n_native, sampling, a), _lanczos_1d(off[:, 1], n_model, n_native, sampling, a)


def render_lanczos_batch(
    psfs: np.ndarray, offsets: np.ndarray, sampling: float, n_native: int, a: int = 3
) -> np.ndarray:
    """Resample ``(N, n_model, n_model)`` model stamps to native ``(N, n_native, n_native)``."""
    psfs = np.asarray(psfs, dtype=np.float64)
    kx, ky = precompute_lanczos_1d(offsets, psfs.shape[-1], n_native, sampling, a)
    return np.matmul(np.matmul(ky, psfs), np.swapaxes(kx, -2, -1))


def render_single_stamp(stamp_mod: np.ndarray, kx: np.ndarray, ky: np.ndarray) -> np.ndarray:
    """Render one ``(n_mod, n_mod)`` model stamp at all N precomputed ``(kx, ky)`` offsets."""
    N, n_nat, n_mod = ky.shape
    st = np.asarray(stamp_mod, dtype=np.float64)
    nw = _n_workers()
    if N < 64 or nw == 1:
        t1 = (ky.reshape(N * n_nat, n_mod) @ st).reshape(N, n_nat, n_mod)
        return np.matmul(t1, np.swapaxes(kx, -2, -1))
    out = np.empty((N, n_nat, n_nat), dtype=np.float64)
    ranges = [(int(s[0]), int(s[-1]) + 1) for s in np.array_split(np.arange(N), nw) if len(s)]

    def _chunk(ab: tuple[int, int]):
        i0, i1 = ab
        k = i1 - i0
        t1 = (ky[i0:i1].reshape(k * n_nat, n_mod) @ st).reshape(k, n_nat, n_mod)
        out[i0:i1] = np.matmul(t1, np.swapaxes(kx[i0:i1], -2, -1))

    _pmap(_chunk, ranges)
    return out


def resample_basis_zero_offset(L_glob_40: np.ndarray, kx_zero: np.ndarray, ky_zero: np.ndarray) -> np.ndarray:
    """Resample ``(40, 6, n_mod, n_mod)`` once at zero offset -> ``(40, 6, n_nat, n_nat)``."""
    return np.einsum("ij,cmjk,lk->cmil", ky_zero[0], L_glob_40, kx_zero[0])


def _render_ccd_stamps(
    L_glob_40: np.ndarray, ccd_idx: np.ndarray, psi: np.ndarray,
    kx: np.ndarray, ky: np.ndarray,
    d3_40: np.ndarray | None = None, delta3: np.ndarray | None = None,
) -> np.ndarray:
    out = np.zeros((len(ccd_idx), ky.shape[1], ky.shape[1]), dtype=np.float64)

    def _group(ccds):
        for c in ccds:
            loc = np.flatnonzero(ccd_idx == c)
            if len(loc):
                st_mod = np.tensordot(psi[loc], L_glob_40[c], axes=(1, 0))
                if d3_40 is not None:
                    st_mod = st_mod + np.tensordot(delta3[loc], d3_40[c], axes=(1, 0))
                out[loc] = np.matmul(np.matmul(ky[loc], st_mod), np.swapaxes(kx[loc], -2, -1))

    nw = _n_workers()
    if len(ccd_idx) >= 128 and nw > 1:
        _pmap(_group, [list(g) for g in np.array_split(np.arange(N_CCDS_FULL), nw)])
    else:
        _group(range(N_CCDS_FULL))
    return out


def render_ccd_basis(
    L_glob_40: np.ndarray, ccd_idx: np.ndarray, psi: np.ndarray, kx: np.ndarray, ky: np.ndarray
) -> np.ndarray:
    """Render 40-CCD Legendre basis ``(40, 6, n_mod, n_mod)`` per CCD in parallel."""
    return _render_ccd_stamps(L_glob_40, ccd_idx, psi, kx, ky)


def render_stage2(
    L_glob_40: np.ndarray, d3_40: np.ndarray, ccd_idx: np.ndarray,
    psi: np.ndarray, delta3: np.ndarray, kx: np.ndarray, ky: np.ndarray,
) -> np.ndarray:
    """Render Stage-1 40-CCD basis plus Stage-2 ``delta3`` Lie perturbation per CCD in parallel."""
    return _render_ccd_stamps(L_glob_40, ccd_idx, psi, kx, ky, d3_40, delta3)


def fourier_shift_2d(stamps: np.ndarray, pad: int, offsets: np.ndarray) -> np.ndarray:
    """Shift ``(N, H, W)`` stamps by ``(N, 2)`` offsets via zero-padded PocketFFT."""
    st = np.asarray(stamps, dtype=np.float64)
    H, W = st.shape[-2], st.shape[-1]
    Hp, Wp = H + 2 * pad, W + 2 * pad
    F = rfft2(np.pad(st, ((0, 0), (pad, pad), (pad, pad))), axes=(-2, -1), workers=_n_workers())
    phase = np.exp(-2j * np.pi * (
        np.fft.rfftfreq(Wp)[None, :] * offsets[:, 0, None, None]
        + np.fft.fftfreq(Hp)[:, None] * offsets[:, 1, None, None]
    ))
    return irfft2(F * phase, s=(Hp, Wp), axes=(-2, -1), workers=_n_workers())[:, pad : pad + H, pad : pad + W]


def stamp_lie_derivatives(stamps: np.ndarray, offsets: np.ndarray, pad: int = 16):
    """Exact Lie derivatives ``(dS/ddx, dS/ddy, dS/dg1, dS/dg2, dS/dlnT)`` via PocketFFT."""
    st = np.asarray(stamps, dtype=np.float64)
    off = np.asarray(offsets, dtype=np.float64)
    H, W = st.shape[-2], st.shape[-1]
    Hp, Wp = H + 2 * pad, W + 2 * pad
    F = rfft2(np.pad(st, [(0, 0)] * (st.ndim - 2) + [(pad, pad), (pad, pad)]), axes=(-2, -1), workers=1)
    sl_h, sl_w = slice(pad, pad + H), slice(pad, pad + W)
    dS_dx = irfft2(2j * np.pi * np.fft.rfftfreq(Wp)[None, :] * F, s=(Hp, Wp), axes=(-2, -1), workers=1)[..., sl_h, sl_w]
    dS_dy = irfft2(2j * np.pi * np.fft.fftfreq(Hp)[:, None] * F, s=(Hp, Wp), axes=(-2, -1), workers=1)[..., sl_h, sl_w]
    x = (np.arange(W, dtype=np.float64) - W // 2)[None, :] - off[..., 0][..., None, None]
    y = (np.arange(H, dtype=np.float64) - H // 2)[:, None] - off[..., 1][..., None, None]
    return -dS_dx, -dS_dy, -x * dS_dx + y * dS_dy, -y * dS_dx - x * dS_dy, -st - 0.5 * (x * dS_dx + y * dS_dy)


def model_basis_derivatives_40(piston_40: np.ndarray, pad: int = 16) -> np.ndarray:
    """Return ``(40, 3, n, n)`` Lie derivatives ``(dg1, dg2, dlnT)`` of 40 centred model stamps."""
    _, _, dg1, dg2, dlnT = stamp_lie_derivatives(piston_40, np.zeros((piston_40.shape[0], 2)), pad=pad)
    return np.stack([dg1, dg2, dlnT], axis=1)


def orthogonalize_against_base6(
    stamp_mod: np.ndarray,
    mean_model: np.ndarray,
    *,
    use_cpu: bool = True,
) -> np.ndarray:
    """Orthogonalize a 2D stamp ``(n, n)`` against ``[mean_model, d/dx, d/dy, d/dg1, d/dg2, d/dlnT]``."""
    n_mod = mean_model.shape[-1]
    if use_cpu:
        d_dx, d_dy, d_g1, d_g2, d_T = stamp_lie_derivatives(
            np.asarray(mean_model, dtype=np.float64), np.zeros((2,), dtype=np.float64)
        )
    else:
        import jax.numpy as jnp
        from shapepipe.modules.jax_psf_package.render import stamp_lie_derivatives as _jax_lie

        d_dx, d_dy, d_g1, d_g2, d_T = _jax_lie(
            jnp.asarray(mean_model, dtype=jnp.float64), jnp.zeros((2,), dtype=jnp.float64)
        )
    basis = [np.asarray(x, dtype=np.float64) for x in (mean_model, d_dx, d_dy, d_g1, d_g2, d_T)]
    Q_base, _ = np.linalg.qr(np.stack(basis, axis=0).reshape(6, -1).T)
    vec = np.asarray(stamp_mod, dtype=np.float64).ravel()
    return (vec - Q_base @ (Q_base.T @ vec)).reshape(n_mod, n_mod)


def _adaptive_moments_block(st: np.ndarray, xx: np.ndarray, yy: np.ndarray, r2_mask: np.ndarray, n_iter: int):
    w0 = np.maximum(st, 0.0) * r2_mask[None]
    cs0, rs0 = w0.sum(axis=1), w0.sum(axis=2)
    a0 = np.maximum(cs0.sum(axis=1), 1e-12)
    mx, my = (cs0 @ xx) / a0, (rs0 @ yy) / a0
    dx0, dy0 = xx[None, :] - mx[:, None], yy[None, :] - my[:, None]
    sig2 = np.clip(0.5 * ((cs0 * dx0 * dx0).sum(axis=1) + (rs0 * dy0 * dy0).sum(axis=1)) / a0, 0.5, 25.0)
    mxx, myy, mxy = sig2.copy(), sig2.copy(), np.zeros_like(sig2)
    for _ in range(n_iter):
        det = np.maximum(mxx * myy - mxy * mxy, 0.04)
        ixx, iyy, ixy = myy / det, mxx / det, -mxy / det
        dx, dy = xx[None, :] - mx[:, None], yy[None, :] - my[:, None]
        q = (
            (ixx[:, None] * dx * dx)[:, None, :]
            + (iyy[:, None] * dy * dy)[:, :, None]
            + ((2.0 * ixy)[:, None] * dy)[:, :, None] * dx[:, None, :]
        )
        IW = st * np.exp(-0.5 * np.minimum(q, 80.0))
        cs, rs = IW.sum(axis=1), IW.sum(axis=2)
        A = np.maximum(cs.sum(axis=1), 1e-12)
        mx = np.clip((cs @ xx) / A, -4.0, 4.0)
        my = np.clip((rs @ yy) / A, -4.0, 4.0)
        dx, dy = xx[None, :] - mx[:, None], yy[None, :] - my[:, None]
        mxx = np.clip(2.0 * (cs * dx * dx).sum(axis=1) / A, 0.15, 100.0)
        myy = np.clip(2.0 * (rs * dy * dy).sum(axis=1) / A, 0.15, 100.0)
        mxy_raw = 2.0 * (np.einsum("nij,nj->ni", IW, dx) * dy).sum(axis=1) / A
        max_mxy = 0.95 * np.sqrt(mxx * myy)
        mxy = np.clip(mxy_raw, -max_mxy, max_mxy)
    T = 2.0 * np.sqrt(np.maximum(mxx * myy - mxy * mxy, 1e-6))
    denom = np.maximum(mxx + myy + T, 1e-12)
    return (mxx - myy) / denom, (2.0 * mxy) / denom, T


def adaptive_moments(stamps: np.ndarray, n_iter: int = 16) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized Hirata-Seljak adaptive moments using 1D marginals."""
    st = np.asarray(stamps, dtype=np.float64)
    n_s, H, W = st.shape
    yy = np.arange(H, dtype=np.float64) - (H // 2)
    xx = np.arange(W, dtype=np.float64) - (W // 2)
    r2_mask = (xx[None, :] ** 2 + yy[:, None] ** 2) < 36.0
    if n_s < 256:
        return _adaptive_moments_block(st, xx, yy, r2_mask, n_iter)
    bs = 171
    res = _pmap(lambda i: _adaptive_moments_block(st[i : i + bs], xx, yy, r2_mask, n_iter), range(0, n_s, bs))
    return tuple(np.concatenate([r[k] for r in res]) for k in range(3))


def basis_moments(L_nat_40: np.ndarray, ccd: np.ndarray, psi: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Adaptive moments of ``psi @ L_nat_40[ccd]`` in small chunks without large stamp buffers."""
    n, H, W = len(ccd), L_nat_40.shape[-2], L_nat_40.shape[-1]
    if n == 0:
        empty = np.empty(0, dtype=np.float64)
        return empty, empty.copy(), empty.copy()
    yy = np.arange(H, dtype=np.float64) - (H // 2)
    xx = np.arange(W, dtype=np.float64) - (W // 2)
    r2_mask = (xx[None, :] ** 2 + yy[:, None] ** 2) < 36.0
    bs = 171

    def _chunk(i: int):
        st = np.einsum("nm,nmij->nij", psi[i : i + bs], L_nat_40[ccd[i : i + bs]])
        return _adaptive_moments_block(st, xx, yy, r2_mask, 16)

    res = _pmap(_chunk, range(0, n, bs))
    return tuple(np.concatenate([r[k] for r in res]) for k in range(3))


def flux_and_smooth_var(
    vignets: np.ndarray, masks: np.ndarray, s0: np.ndarray,
    sky_var: np.ndarray, inv_gain: np.ndarray, r_ap_flux: float = 16.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cropped-aperture, chunked 2-step optimal flux, Poisson variance, and core chi2."""
    N, n_nat, _ = vignets.shape
    mid = n_nat // 2
    rb = min(int(math.ceil(r_ap_flux)), mid)
    c0, c1 = max(mid - rb, 0), min(mid + rb + 1, n_nat)
    yy_a, xx_a = np.mgrid[c0:c1, c0:c1]
    ap_c = (np.hypot(xx_a - mid, yy_a - mid) <= r_ap_flux)
    rc = min(6, mid)
    k0, k1 = max(mid - rc, 0), min(mid + rc + 1, n_nat)
    yy_k, xx_k = np.mgrid[k0:k1, k0:k1]
    core_c = (np.hypot(xx_k - mid, yy_k - mid) < 6.0)

    f_out = np.empty(N, dtype=np.float64)
    var_out = np.empty((N, n_nat, n_nat), dtype=np.float64)
    chi2_out = np.empty(N, dtype=np.float64)

    def _chunk(ab: tuple[int, int]):
        i0, i1 = ab
        sv = sky_var[i0:i1, None, None]
        ig = inv_gain[i0:i1, None, None]
        vc = vignets[i0:i1, c0:c1, c0:c1]
        sc = s0[i0:i1, c0:c1, c0:c1]
        m_ap = (masks[i0:i1, c0:c1, c0:c1] & ap_c[None]).astype(np.float64)
        sc2 = sc * sc
        f0 = np.maximum(np.sum(m_ap * vc * sc, axis=(1, 2)) / np.maximum(np.sum(m_ap * sc2, axis=(1, 2)), 1e-12), 1.0)
        var0 = sv + np.maximum(f0[:, None, None] * sc, 0.0) * ig
        w = m_ap / var0
        fh = np.maximum(np.sum(w * vc * sc, axis=(1, 2)) / np.maximum(np.sum(w * sc2, axis=(1, 2)), 1e-12), 1.0)
        f_out[i0:i1] = fh
        vb = sv + np.maximum(fh[:, None, None] * s0[i0:i1], 0.0) * ig
        var_out[i0:i1] = vb
        mk = (masks[i0:i1, k0:k1, k0:k1] & core_c[None]).astype(np.float64)
        dk = vignets[i0:i1, k0:k1, k0:k1] - fh[:, None, None] * s0[i0:i1, k0:k1, k0:k1]
        chi2_out[i0:i1] = np.sum((dk * dk / vb[:, k0:k1, k0:k1]) * mk, axis=(1, 2)) / np.maximum(np.sum(mk, axis=(1, 2)), 1.0)

    bs = 256
    ranges = [(i, min(i + bs, N)) for i in range(0, N, bs)]
    _pmap(_chunk, ranges)
    return f_out, var_out, chi2_out


def solve_weighted_pixel_image_cg(
    residuals: np.ndarray, weights: np.ndarray, scales: np.ndarray,
    kx: np.ndarray, ky: np.ndarray, valid: np.ndarray,
    lap_reg: float, outer_reg: float, sampling: float, maxiter: int,
) -> np.ndarray:
    """Cropped-aperture active-star 2D-DGEMM Conjugate Gradient oversampled image solver."""
    n_nat, n_mod = residuals.shape[-1], kx.shape[-1]
    active = np.flatnonzero(valid > 0.0)
    if len(active) == 0:
        return np.zeros((n_mod, n_mod), dtype=np.float64)

    r_box = min(20, n_nat // 2)
    c0, c1 = max(n_nat // 2 - r_box, 0), min(n_nat // 2 + r_box + 1, n_nat)
    n_c, n_act = c1 - c0, len(active)

    w_a = weights[active, c0:c1, c0:c1] * valid[active, None, None]
    sc_a = scales[active]
    eff_w = w_a * (sc_a[:, None, None] ** 2)
    rhs_nat = w_a * sc_a[:, None, None] * residuals[active, c0:c1, c0:c1]
    kx_a = np.ascontiguousarray(kx[active, c0:c1, :])
    ky_a = np.ascontiguousarray(ky[active, c0:c1, :])
    kx_aT = np.ascontiguousarray(np.swapaxes(kx_a, -2, -1))

    yy, xx = np.mgrid[:n_mod, :n_mod]
    rr_nat = np.hypot(xx - n_mod // 2, yy - n_mod // 2) * sampling
    outer_w = np.where(rr_nat > 18.0, ((rr_nat - 18.0) / 5.0) ** 2, 0.0)
    info_scale = max(float(np.sum(eff_w)) / (n_nat * n_nat), 1.0)
    lam_lap, lam_out = float(lap_reg) * info_scale, float(outer_reg) * info_scale

    def _lap(P):
        return (
            4.0 * P
            - np.vstack([P[:1], P[:-1]]) - np.vstack([P[1:], P[-1:]])
            - np.hstack([P[:, :1], P[:, :-1]]) - np.hstack([P[:, 1:], P[:, -1:]])
        )

    bs = 128
    b = sum(
        ky_a[i : i + bs].reshape(min(bs, n_act - i) * n_c, n_mod).T
        @ (rhs_nat[i : i + bs] @ kx_a[i : i + bs]).reshape(min(bs, n_act - i) * n_c, n_mod)
        for i in range(0, n_act, bs)
    )
    nw = _n_workers()
    ranges = [(int(s[0]), int(s[-1]) + 1) for s in np.array_split(np.arange(n_act), nw) if len(s)] if (nw > 1 and n_act >= 64) else [(0, n_act)]

    def _range_mv(P, i0: int, i1: int):
        acc = np.zeros((n_mod, n_mod), dtype=np.float64)
        for j0 in range(i0, i1, bs):
            j1 = min(j0 + bs, i1)
            k = j1 - j0
            ky_2d = ky_a[j0:j1].reshape(k * n_c, n_mod)
            wf = eff_w[j0:j1] * ((ky_2d @ P).reshape(k, n_c, n_mod) @ kx_aT[j0:j1])
            acc += ky_2d.T @ (wf @ kx_a[j0:j1]).reshape(k * n_c, n_mod)
        return acc

    pool = ThreadPoolExecutor(max_workers=len(ranges)) if len(ranges) > 1 else None
    try:
        P, r = np.zeros((n_mod, n_mod), dtype=np.float64), b.copy()
        p, rs = r.copy(), float(np.sum(r * r))
        tol2 = (1e-6 * 1e-6) * max(rs, 1e-30)
        for _ in range(int(maxiter)):
            if rs <= tol2:
                break
            adj = sum(_pcall(pool, *[lambda a0=a0, a1=a1: _range_mv(p, a0, a1) for a0, a1 in ranges]))
            Ap = adj + lam_lap * _lap(_lap(p)) + (lam_out * outer_w + 1e-8 * info_scale) * p
            pAp = float(np.sum(p * Ap))
            alpha = rs / pAp if pAp > 1e-30 else 0.0
            P += alpha * p
            r -= alpha * Ap
            rs_new = float(np.sum(r * r))
            p = r + (rs_new / rs if rs > 1e-30 else 0.0) * p
            rs = rs_new
    finally:
        if pool is not None:
            pool.shutdown()
    return P


def prepare_ccd_lanczos_cpu(
    exp, tr_s1_idx: np.ndarray, n_c: int, n_v: int, sampling: float, a: int
) -> list:
    """Precompute per-CCD ``(loc, psi_k, kx_k, kx_kT, ky_k, ky_kT)`` once for Pass 1 & Pass 2."""
    from shapepipe.modules.psfex_reg_package import psfex_reg as R

    ccd_tr = exp.ccd[tr_s1_idx]
    psi_all = R.ortho_design(exp.u_fp[tr_s1_idx], exp.v_fp[tr_s1_idx])
    off_all = exp.offsets_fp[tr_s1_idx]

    def _one_ccd(c: int):
        loc = np.flatnonzero(ccd_tr == c)
        if len(loc) == 0:
            return None
        kx_k = np.ascontiguousarray(_lanczos_1d(off_all[loc, 0], n_v, n_c, sampling, a))
        ky_k = np.ascontiguousarray(_lanczos_1d(off_all[loc, 1], n_v, n_c, sampling, a))
        return (
            loc, np.ascontiguousarray(psi_all[loc]),
            kx_k, np.ascontiguousarray(np.swapaxes(kx_k, -2, -1)),
            ky_k, np.ascontiguousarray(np.swapaxes(ky_k, -2, -1)),
        )

    return _pmap(_one_ccd, range(N_CCDS_FULL))


def solve_joint_40ccd_pcg_cpu(
    ccd_lanczos: list, exp, tr_s1_idx: np.ndarray,
    f_np: np.ndarray, var_np: np.ndarray, rob_w: np.ndarray, s0_p0_np: np.ndarray,
    n_c: int, star_floor_s1: float,
    V_sh: np.ndarray, lam_sh: np.ndarray, d_inv_sh: np.ndarray, U_sh: np.ndarray,
    V_sz: np.ndarray, lam_sz: np.ndarray, d_inv_sz: np.ndarray, U_sz: np.ndarray,
    W_env: np.ndarray, s_shape: float, s_size: float, W_base_real: np.ndarray,
    Q_dft: np.ndarray, par: np.ndarray, u_init: np.ndarray, maxiter: int,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Exact zero-padding, centered real-DFT, Woodbury-accelerated 40-CCD Stage-1 PCG on CPU."""
    n_v, c0 = W_env.shape[-1], (exp.stamp_size - n_c) // 2
    sl = slice(c0, c0 + n_c)
    alpha_tr = 1.0 / (1.0 + (np.clip(exp.snr[tr_s1_idx], 1.0, 2000.0) * star_floor_s1) ** 2)
    vig_c = exp.vignets[:, sl, sl][tr_s1_idx].astype(np.float64)
    msk_c = exp.masks[:, sl, sl][tr_s1_idx].astype(np.float64)
    s0_c, var_c = s0_p0_np[:, sl, sl][tr_s1_idx], var_np[:, sl, sl][tr_s1_idx]
    W_env2 = W_env * W_env
    nw = _n_workers()

    def _setup_ccd(c: int):
        item = ccd_lanczos[c]
        if item is None:
            return None, None, None
        loc, psi_k, kx_k, _, ky_k, ky_kT = item
        f_k = f_np[tr_s1_idx[loc]]
        res_k = vig_c[loc] - f_k[:, None, None] * s0_c[loc]
        w_eff_k = msk_c[loc] * ((rob_w[loc] * alpha_tr[loc] * (f_k * f_k))[:, None, None] / np.maximum(var_c[loc], 1e-12))
        inv_f = np.where(f_k > 1.0, 1.0 / np.maximum(f_k, 1.0), 0.0)
        adj = np.matmul(np.matmul(ky_kT, w_eff_k * (inv_f[:, None, None] * res_k)), kx_k)
        diag_k = np.matmul(np.matmul(ky_kT * ky_kT, w_eff_k), kx_k * kx_k)
        return w_eff_k, np.tensordot(psi_k, adj, axes=(0, 0)) * W_env[None], np.tensordot(psi_k * psi_k, diag_k, axes=(0, 0)) * W_env2[None]

    pool = ThreadPoolExecutor(max_workers=nw) if nw > 1 else None
    try:
        setup_res = _pmap(_setup_ccd, range(N_CCDS_FULL), pool=pool)
        w_eff_list = [r[0] for r in setup_res]
        b = np.zeros((N_CCDS_FULL, 6, n_v, n_v), dtype=np.float64)
        diag_data = np.zeros_like(b)
        for c, (_, rc, dc) in enumerate(setup_res):
            if rc is not None:
                b[c], diag_data[c] = rc, dc

        d_bar = max(0.25 * float(np.mean(np.max(diag_data, axis=(-2, -1)))), 1e-6)
        one_p_W = 1.0 + W_base_real
        inv_prec_sh = 1.0 / (d_bar + (s_shape * lam_sh)[:, None, None] * one_p_W[None])
        inv_prec_sz = 1.0 / (d_bar + (s_size * lam_sz)[:, None, None] * one_p_W[None])
        same_par, par_col = 0.5 * (1.0 + par[:, None] * par[None, :]), par[:, None]
        QT = np.ascontiguousarray(Q_dft.T)
        V_sh_T, V_sz_T = np.ascontiguousarray(V_sh.T), np.ascontiguousarray(V_sz.T)
        # Use fast rank-45 Woodbury when D^{-1} is well-conditioned (< 1e8); fall back to exact
        # orthogonal spectral form when a CCD mode has zero variance (avoids 10-digit cancellation).
        wb_sh = (U_sh is not None) and (float(np.max(d_inv_sh)) < 1e8)
        wb_sz = (U_sz is not None) and (float(np.max(d_inv_sz)) < 1e8)
        U_sh_T = np.ascontiguousarray(U_sh.T) if wb_sh else None
        U_sz_T = np.ascontiguousarray(U_sz.T) if wb_sz else None
        lam_sh_s = (s_shape * lam_sh)[:, None]
        lam_sz_s = (s_size * lam_sz)[:, None]
        M240 = N_CCDS_FULL * 6
        ccd_groups = [list(g) for g in np.array_split(np.arange(N_CCDS_FULL), nw)] if pool else [list(range(N_CCDS_FULL))]
        m_ranges = [(int(s[0]), int(s[-1]) + 1) for s in np.array_split(np.arange(M240), nw)] if pool else [(0, M240)]

        def _q_block(x_sub, Ql, Qr):
            k = x_sub.shape[0]
            # Right multiply as one big BLAS DGEMM, then left multiply via transposed DGEMM
            t = (x_sub.reshape(k * n_v, n_v) @ Qr).reshape(k, n_v, n_v)
            return (Ql @ t.transpose(1, 0, 2).reshape(n_v, k * n_v)).reshape(n_v, k, n_v).transpose(1, 0, 2)

        def _q_apply(x240, Ql, Qr):
            if pool is None:
                return _q_block(x240, Ql, Qr)
            out = np.empty_like(x240)
            def _do(a0, a1):
                out[a0:a1] = _q_block(x240[a0:a1], Ql, Qr)
            _pcall(pool, *[lambda a0=a0, a1=a1: _do(a0, a1) for a0, a1 in m_ranges])
            return out

        def _q_fwd(x240):
            return _q_apply(x240, Q_dft, QT)

        def _q_inv(xh240):
            return _q_apply(xh240, QT, Q_dft)

        def _split_dft(xh):
            xh_sh = 0.5 * same_par * (xh - par_col * np.swapaxes(xh, -2, -1))
            return xh_sh, xh - xh_sh

        def _precond(r_40):
            rh_sh, rh_sz = _split_dft(_q_fwd(r_40.reshape(M240, n_v, n_v)))
            z_sh, z_sz = _pcall(
                pool,
                lambda: (V_sh @ ((V_sh_T @ rh_sh.reshape(M240, -1)).reshape(M240, n_v, n_v) * inv_prec_sh).reshape(M240, -1)).reshape(M240, n_v, n_v),
                lambda: (V_sz @ ((V_sz_T @ rh_sz.reshape(M240, -1)).reshape(M240, n_v, n_v) * inv_prec_sz).reshape(M240, -1)).reshape(M240, n_v, n_v),
            )
            return _q_inv(z_sh + z_sz).reshape(N_CCDS_FULL, 6, n_v, n_v)

        def _ccd_group_hv(u_40, c_list):
            out = np.zeros((len(c_list), 6, n_v, n_v), dtype=np.float64)
            for idx_o, c in enumerate(c_list):
                item = ccd_lanczos[c]
                if item is None:
                    continue
                _, psi_k, kx_k, kx_kT, ky_k, ky_kT = item
                M = np.tensordot(psi_k, u_40[c] * W_env[None], axes=(1, 0))
                adj = np.matmul(np.matmul(ky_kT, w_eff_list[c] * np.matmul(np.matmul(ky_k, M), kx_kT)), kx_k)
                out[idx_o] = np.tensordot(psi_k, adj, axes=(0, 0)) * W_env[None]
            return out

        def _apply_prior(uh_flat, scale, wb, d_inv, U, U_T, V, V_T, lam_s):
            if wb:
                return (scale * (d_inv[:, None] * uh_flat - U @ (U_T @ uh_flat))).reshape(M240, n_v, n_v)
            return (V @ (lam_s * (V_T @ uh_flat))).reshape(M240, n_v, n_v)

        def _matvec(u_40):
            hv_data = np.concatenate(_pcall(pool, *[lambda g=g: _ccd_group_hv(u_40, g) for g in ccd_groups]), axis=0)
            uh_sh, uh_sz = _split_dft(_q_fwd(u_40.reshape(M240, n_v, n_v)) * one_p_W[None])
            p_sh, p_sz = _pcall(
                pool,
                lambda: _apply_prior(uh_sh.reshape(M240, -1), s_shape, wb_sh, d_inv_sh, U_sh, U_sh_T, V_sh, V_sh_T, lam_sh_s),
                lambda: _apply_prior(uh_sz.reshape(M240, -1), s_size, wb_sz, d_inv_sz, U_sz, U_sz_T, V_sz, V_sz_T, lam_sz_s),
            )
            return hv_data + _q_inv(p_sh + p_sz).reshape(N_CCDS_FULL, 6, n_v, n_v)

        x = np.array(u_init, dtype=np.float64, copy=True)
        r = b - _matvec(x) if np.any(x) else b.copy()
        z = _precond(r)
        p, rz = z.copy(), float(np.sum(r * z))
        b_norm = math.sqrt(max(float(np.sum(b * b)), 1e-30))
        for _ in range(int(maxiter)):
            Ap = _matvec(p)
            pAp = float(np.sum(p * Ap))
            alpha = rz / pAp if pAp > 1e-30 else 0.0
            x += alpha * p
            r -= alpha * Ap
            z = _precond(r)
            rz_new = float(np.sum(r * z))
            p = z + (rz_new / rz if rz > 1e-30 else 0.0) * p
            rz = rz_new
        rel_res = math.sqrt(float(np.sum(r * r))) / b_norm
    finally:
        if pool is not None:
            pool.shutdown()
    return x * W_env[None, None, :, :], x, rel_res


def schur_fisher_core3_cpu(
    vignets: np.ndarray, masks: np.ndarray, s0: np.ndarray, f_hat: np.ndarray,
    var: np.ndarray, offsets: np.ndarray, aperture_radius: float, r_box: int = 12,
) -> tuple[np.ndarray, np.ndarray]:
    """Chunked, cropped PocketFFT (pad=16) 3x3 Schur-complement Fisher on CPU."""
    N, H, W = vignets.shape
    pad = 16
    Hp, Wp = H + 2 * pad, W + 2 * pad
    ikx = 2j * np.pi * np.fft.rfftfreq(Wp)[None, :]
    iky = 2j * np.pi * np.fft.fftfreq(Hp)[:, None]
    rb = min(max(int(math.ceil(aperture_radius)), r_box), H // 2)
    c0, c1 = max(H // 2 - rb, 0), min(H // 2 + rb + 1, H)
    sl, sl_p, n_pix = slice(c0, c1), slice(pad + c0, pad + c1), (c1 - c0) ** 2
    yy_c = np.arange(c0, c1, dtype=np.float64) - (H // 2)
    xx_c = np.arange(c0, c1, dtype=np.float64) - (W // 2)
    ap_c = (np.hypot(xx_c[None, :], yy_c[:, None]) <= aperture_radius).astype(np.float64)
    eye3 = 1e-12 * np.eye(3, dtype=np.float64)[None]
    F_out, h_out = np.empty((N, 3, 3), dtype=np.float64), np.empty((N, 3), dtype=np.float64)

    def _batch(ab: tuple[int, int]):
        i0, i1 = ab
        st = s0[i0:i1]
        F = rfft2(np.pad(st, ((0, 0), (pad, pad), (pad, pad))), axes=(-2, -1), workers=1)
        dS_dx = irfft2(ikx * F, s=(Hp, Wp), axes=(-2, -1), workers=1)[:, sl_p, sl_p]
        dS_dy = irfft2(iky * F, s=(Hp, Wp), axes=(-2, -1), workers=1)[:, sl_p, sl_p]
        st_c = st[:, sl, sl]
        x = xx_c[None, None, :] - offsets[i0:i1, 0][:, None, None]
        y = yy_c[None, :, None] - offsets[i0:i1, 1][:, None, None]
        fh = f_hat[i0:i1]
        wf = (masks[i0:i1, sl, sl] * ap_c[None] * (fh[:, None, None] ** 2) / var[i0:i1, sl, sl]).reshape(-1, n_pix)
        rf = ((vignets[i0:i1, sl, sl] - fh[:, None, None] * st_c) / np.maximum(fh[:, None, None], 1.0)).reshape(-1, n_pix)
        J = np.stack([-x * dS_dx + y * dS_dy, -y * dS_dx - x * dS_dy, -st_c - 0.5 * (x * dS_dx + y * dS_dy)], axis=-1).reshape(-1, n_pix, 3)
        U = np.stack([st_c, -dS_dx, -dS_dy], axis=-1).reshape(-1, n_pix, 3)
        Jw, Uw = J * wf[:, :, None], U * wf[:, :, None]
        F_JJ = np.einsum("npi,npj->nij", J, Jw)
        F_JU = np.einsum("npi,npk->nik", J, Uw)
        F_UU = np.einsum("npk,npl->nkl", U, Uw) + eye3
        h_J, h_U = np.einsum("npi,np->ni", Jw, rf), np.einsum("npk,np->nk", Uw, rf)
        Fs = F_JJ - np.einsum("nik,nkj->nij", F_JU, np.linalg.solve(F_UU, np.swapaxes(F_JU, -1, -2)))
        F_out[i0:i1] = 0.5 * (Fs + np.swapaxes(Fs, -1, -2))
        h_out[i0:i1] = h_J - np.einsum("nik,nk->ni", F_JU, np.linalg.solve(F_UU, h_U[..., None])[..., 0])

    _pmap(_batch, [(i, min(i + 256, N)) for i in range(0, N, 256)])
    return F_out, h_out


def _aniso_cov_np(
    poly_a, modes_a, xy_a, ccd_a, poly_b, modes_b, xy_b, ccd_b,
    params: np.ndarray, kernel: str,
) -> np.ndarray:
    """In-place memory-lean anisotropic GP covariance matrix ``K(a, b)``."""
    c, l, q, amp = np.exp(params[:4])
    a1, a2 = float(params[5]), float(params[6])
    rho = math.sqrt(a1 * a1 + a2 * a2 + 1e-16)
    ch, shr = math.cosh(rho), (math.sinh(rho) / rho if rho > 1e-6 else 1.0 + rho * rho / 6.0)
    inv_th = math.exp(-float(params[4]))

    dx = xy_a[:, 0:1] - xy_b[None, :, 0]
    dy = xy_a[:, 1:2] - xy_b[None, :, 1]
    buf = np.empty_like(dx)
    np.multiply(dx, dx, out=buf)
    buf *= ch + shr * a1
    if a2 != 0.0:
        dx *= dy
        dx *= 2.0 * shr * a2
        buf += dx
    np.multiply(dy, dy, out=dx)
    dx *= ch - shr * a1
    buf += dx
    del dx, dy

    np.maximum(buf, 0.0, out=buf)
    buf += 1e-14
    np.sqrt(buf, out=buf)
    buf *= inv_th
    k_base = kernel.replace("aniso_", "")
    if k_base == "exp":
        np.negative(buf, out=buf)
        np.exp(buf, out=buf)
        buf *= amp * amp
    elif k_base == "vonkarman":
        tmp = np.empty_like(buf)
        np.multiply(buf, 1.0 / 2.2, out=tmp)
        tmp *= tmp
        tmp += 1.0
        np.power(tmp, -1.0 / 3.0, out=tmp)
        buf *= -0.5
        np.exp(buf, out=buf)
        buf *= tmp
        del tmp
        buf *= amp * amp
    else:
        raise ValueError(f"Unknown kernel {kernel!r}")

    for i0 in range(0, len(xy_a), 512):
        i1 = min(i0 + 512, len(xy_a))
        buf[i0:i1] += poly_a[i0:i1] @ poly_b.T
    rms2 = np.array([c * c, l * l, l * l, q * q, q * q, q * q], dtype=np.float64)
    for c_id in np.unique(ccd_a):
        ia = np.flatnonzero(ccd_a == c_id)
        ib = np.flatnonzero(ccd_b == c_id)
        if len(ib):
            buf[np.ix_(ia, ib)] += (modes_a[ia] * rms2[None, :]) @ modes_b[ib].T
    return buf


def fit_eb_gp_cpu(
    g_np: dict, y_np: np.ndarray, fv_np: np.ndarray, init_params: np.ndarray,
    *, init_c_noise: float = 1.0, init_floor: float = 0.0022,
    kernel: str = "aniso_exp", prior_sigma: float = 0.9, maxiter: int = 25,
) -> tuple[np.ndarray, float, float]:
    """Exact analytic-gradient Empirical-Bayes MAP optimizer via LAPACK ``dpotrf`` + ``dpotri``."""
    k_base, aniso = kernel.replace("aniso_", ""), kernel.startswith("aniso_")
    poly, modes, xy, ccd = g_np["poly"], g_np["modes"], g_np["xy"], g_np["ccd"]
    n, y, fv = len(ccd), np.asarray(y_np, dtype=np.float64), np.asarray(fv_np, dtype=np.float64)
    n_cols = y.shape[1]

    c0, l0, q0 = np.exp(init_params[:3])
    rms2 = np.array([c0 * c0, l0 * l0, l0 * l0, q0 * q0, q0 * q0, q0 * q0], dtype=np.float64)
    K_fixed = (ccd[:, None] == ccd[None, :]) * ((modes * rms2[None, :]) @ modes.T)
    K_fixed += np.mean(np.einsum("cni,cmi->cnm", poly, poly), axis=0) if poly.ndim == 3 else (poly @ poly.T)

    dx, dy = xy[:, 0:1] - xy[None, :, 0], xy[:, 1:2] - xy[None, :, 1]
    dx2, dxdy2, dy2 = dx * dx, 2.0 * dx * dy, dy * dy
    idx_d, iu = np.arange(n), np.triu_indices(n, 1)

    full0 = np.concatenate([init_params, [math.log(max(init_c_noise, 1e-3)), math.log(max(init_floor, 1e-5))]]).astype(np.float64)
    prior_w = np.array([2.5, 2.5, 4.0, 0.5, 0.6, 1.5, 1.5, 0.5, 0.5], dtype=np.float64) / (prior_sigma**2)
    free_idx = np.array([3, 4, 5, 6, 7, 8] if aniso else [3, 4, 7, 8], dtype=np.int64)
    lo_th, hi_th = math.log(1.0), math.log(120.0)
    lo_cn, hi_cn = math.log(0.25), math.log(6.0)
    lo_fl, hi_fl = math.log(1e-4), math.log(0.15)

    def _val_grad(v_free):
        v = full0.copy()
        v[free_idx] = v_free
        amp = math.exp(float(np.clip(v[3], -12.0, 0.0)))
        inv_th = math.exp(-float(np.clip(v[4], lo_th, hi_th)))
        a1, a2 = float(np.clip(v[5], -1.2, 1.2)), float(np.clip(v[6], -1.2, 1.2))
        cn = math.exp(float(np.clip(v[7], lo_cn, hi_cn)))
        fl = math.exp(float(np.clip(v[8], lo_fl, hi_fl)))

        rho2 = a1 * a1 + a2 * a2 + 1e-16
        rho = math.sqrt(rho2)
        ch, sh = math.cosh(rho), math.sinh(rho)
        sh_r, dshr = (sh / rho, (rho * ch - sh) / (rho2 * rho)) if rho > 1e-6 else (1.0 + rho2 / 6.0, 1.0 / 3.0)
        q_raw = (ch + sh_r * a1) * dx2 + (sh_r * a2) * dxdy2 + (ch - sh_r * a1) * dy2
        r_sq = np.sqrt(np.maximum(q_raw, 0.0) + 1e-14)
        s = r_sq * inv_th

        if k_base == "exp":
            K_atm = (amp * amp) * np.exp(-s)
            dK_ds = -K_atm
        elif k_base == "vonkarman":
            u = np.maximum(s, 0.0)
            t1 = 1.0 + (u / 2.2) ** 2
            K_atm = (amp * amp) * np.power(t1, -1.0 / 3.0) * np.exp(-0.5 * u)
            dK_ds = K_atm * (-0.5 - (2.0 / 3.0) * (u / (2.2 * 2.2)) / t1)
        else:
            raise ValueError(f"Unknown kernel {kernel!r}")

        C = K_fixed + K_atm
        C[idx_d, idx_d] += np.maximum(cn * fv + fl * fl, 1e-12)
        d = np.sqrt(np.maximum(np.diag(C), 1e-18))
        inv_d = 1.0 / d
        C *= inv_d[:, None]
        C *= inv_d[None, :]
        C[idx_d, idx_d] += 1e-11
        L_sc, info = lapack.dpotrf(C, lower=1, overwrite_a=1)
        if info != 0:
            return 1e12, np.zeros_like(v_free)
        alpha_sc, _ = lapack.dpotrs(L_sc, y * inv_d[:, None], lower=1)
        alpha = alpha_sc * inv_d[:, None]
        val = 0.5 * float(np.sum(y * alpha)) + n_cols * float(np.sum(np.log(np.diag(L_sc))) + np.sum(np.log(d))) + 0.5 * float(np.sum(prior_w * (v - full0) ** 2))

        C_sc_inv, info2 = lapack.dpotri(L_sc, lower=1, overwrite_c=1)
        if info2 != 0:
            return 1e12, np.zeros_like(v_free)
        C_sc_inv[iu] = C_sc_inv.T[iu]
        C_inv = (C_sc_inv * inv_d[:, None]) * inv_d[None, :]
        W = 0.5 * (n_cols * C_inv - alpha @ alpha.T)
        W[idx_d, idx_d] *= 1.0 + 1e-11  # exact chain rule through Jacobi-scaled 1e-11 jitter

        g = prior_w * (v - full0)
        if -12.0 < v[3] < 0.0:
            g[3] += 2.0 * float(np.sum(W * K_atm))
        WdK = W * dK_ds
        if lo_th < v[4] < hi_th:
            g[4] += -float(np.sum(WdK * s))
        if aniso:
            Wdq = WdK * np.where(q_raw > 0.0, 0.5 * inv_th / r_sq, 0.0)
            s_xx, s_xy, s_yy = float(np.sum(Wdq * dx2)), float(np.sum(Wdq * dxdy2)), float(np.sum(Wdq * dy2))
            if -1.2 < v[5] < 1.2:
                g[5] += (sh_r * a1 + sh_r + dshr * a1 * a1) * s_xx + (dshr * a1 * a2) * s_xy + (sh_r * a1 - sh_r - dshr * a1 * a1) * s_yy
            if -1.2 < v[6] < 1.2:
                g[6] += (sh_r * a2 + dshr * a1 * a2) * s_xx + (sh_r + dshr * a2 * a2) * s_xy + (sh_r * a2 - dshr * a1 * a2) * s_yy
        wd, act_d = np.diag(W), (cn * fv + fl * fl) > 1e-12
        if lo_cn < v[7] < hi_cn:
            g[7] += float(np.sum(np.where(act_d, wd * cn * fv, 0.0)))
        if lo_fl < v[8] < hi_fl:
            g[8] += float(np.sum(np.where(act_d, wd * 2.0 * fl * fl, 0.0)))
        gf = g[free_idx]
        return (val, gf) if (np.isfinite(val) and np.all(np.isfinite(gf))) else (1e12, np.zeros_like(v_free))

    res = minimize(_val_grad, full0[free_idx], method="L-BFGS-B", jac=True, options=dict(maxiter=maxiter, ftol=1e-5))
    out = full0.copy()
    out[free_idx] = res.x
    out[:4], out[4], out[5:7] = np.clip(out[:4], -12.0, 0.0), np.clip(out[4], lo_th, hi_th), np.clip(out[5:7], -1.2, 1.2)
    return out[:7], float(math.exp(float(np.clip(out[7], lo_cn, hi_cn)))), float(math.exp(float(np.clip(out[8], lo_fl, hi_fl))))


def build_tr_kernels_cpu(
    geom_tr: dict, p_shape: np.ndarray, p_size: np.ndarray, kernel: str
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build ``(K_g0_tr, K_g1_tr, K_t_tr)`` once per pass and reuse across IRLS iterations."""
    poly, m, xy, ccd = geom_tr["poly"], geom_tr["modes"], geom_tr["xy"], geom_tr["ccd"]
    per_comp = poly.ndim == 3
    p = (poly[0], poly[1], poly[2]) if per_comp else (poly, poly, poly)
    nw = _n_workers()
    pool = ThreadPoolExecutor(max_workers=nw) if nw > 1 else None
    try:
        tasks = [lambda: _aniso_cov_np(p[0], m, xy, ccd, p[0], m, xy, ccd, p_shape, kernel)]
        if per_comp:
            tasks.append(lambda: _aniso_cov_np(p[1], m, xy, ccd, p[1], m, xy, ccd, p_shape, kernel))
        tasks.append(lambda: _aniso_cov_np(p[2], m, xy, ccd, p[2], m, xy, ccd, p_size, kernel))
        res = _pcall(pool, *tasks)
    finally:
        if pool is not None:
            pool.shutdown()
    return (res[0], res[1], res[2]) if per_comp else (res[0], res[0], res[1])


def solve_coupled_fisher_gp_cpu(
    K_tr_tuple: tuple[np.ndarray, np.ndarray, np.ndarray],
    geom_tr: dict, geom_te: dict, p_shape: np.ndarray, p_size: np.ndarray, kernel: str,
    F_inv_raw: np.ndarray, h_tr: np.ndarray, offset_tr: np.ndarray,
    floor_3: np.ndarray, rob_w: np.ndarray, c_noise_3: np.ndarray, cov_idx: np.ndarray,
    *, compute_cov: bool = True, compute_loo: bool = True,
):
    """Exact-size CPU LAPACK coupled 3x3 Fisher GP solve with 6-task pipeline & chunked target eval."""
    Kg0, Kg1, Kt = K_tr_tuple
    same_kg = Kg1 is Kg0
    n_tr, n_te = Kg0.shape[0], len(geom_te["ccd"])
    idx_d, eye_3 = np.arange(n_tr), np.eye(3, dtype=np.float64)

    theta_hat = np.einsum("nij,nj->ni", F_inv_raw, h_tr) + offset_tr
    c_sqrt = np.sqrt(np.maximum(c_noise_3, 1e-6))
    R_blocks = (F_inv_raw * (c_sqrt[None, :, None] * c_sqrt[None, None, :]) + np.diag(floor_3)[None]) / np.maximum(rob_w, 1e-4)[:, None, None]

    nw = _n_workers()

    def _factor(K_mat: np.ndarray, r_diag: np.ndarray):
        C = K_mat.copy(order="F")
        C[idx_d, idx_d] += r_diag
        d = np.sqrt(np.maximum(np.diag(C), 1e-18))
        inv_d = 1.0 / d
        C *= inv_d[:, None]
        C *= inv_d[None, :]
        C[idx_d, idx_d] += 1e-11
        L_sc, info = lapack.dpotrf(C, lower=1, overwrite_a=1)
        if info != 0:
            raise np.linalg.LinAlgError(f"dpotrf failed with info={info}")
        return L_sc, d

    def _loo_q(L_sc: np.ndarray, d: np.ndarray):
        Linv, info = lapack.dtrtri(L_sc, lower=1, overwrite_c=0)
        if info != 0:
            raise np.linalg.LinAlgError(f"dtrtri failed with info={info}")
        n = L_sc.shape[0]
        out = np.empty(n, dtype=np.float64)
        for j0 in range(0, n, 256):
            j1 = min(j0 + 256, n)
            blk = np.tril(Linv[j0:j1, j0:j1])
            out[j0:j1] = np.einsum("ij,ij->j", blk, blk)
            if j1 < n:
                sub = Linv[j1:, j0:j1]
                out[j0:j1] += np.einsum("ij,ij->j", sub, sub)
        del Linv
        return out / (d * d)

    pool = ThreadPoolExecutor(max_workers=nw) if nw > 1 else None
    try:
        if pool is not None:
            f_f = [pool.submit(_factor, K, R_blocks[:, i, i]) for i, K in enumerate((Kg0, Kg1, Kt))]
            factors, f_q = [], []
            for f in f_f:
                L_i, d_i = f.result()
                factors.append((L_i, d_i))
                if compute_loo:
                    f_q.append(pool.submit(_loo_q, L_i, d_i))
            q_list = [f.result() for f in f_q] if compute_loo else None
        else:
            factors = [_factor(K, R_blocks[:, i, i]) for i, K in enumerate((Kg0, Kg1, Kt))]
            q_list = [_loo_q(*fac) for fac in factors] if compute_loo else None
        (L0, d0), (L1, d1), (L2, d2) = factors

        def _apply_C0_inv(v: np.ndarray) -> np.ndarray:
            return np.column_stack(_pcall(
                pool,
                lambda: cho_solve((L0, True), v[:, 0] / d0) / d0,
                lambda: cho_solve((L1, True), v[:, 1] / d1) / d1,
                lambda: cho_solve((L2, True), v[:, 2] / d2) / d2,
            ))

        def _apply_C(v: np.ndarray) -> np.ndarray:
            rv = np.einsum("nij,nj->ni", R_blocks, v)
            if same_kg:
                cg, ct = _pcall(pool, lambda: Kg0 @ v[:, :2], lambda: Kt @ v[:, 2])
                rv[:, :2] += cg
                rv[:, 2] += ct
            else:
                c0, c1, c2 = _pcall(pool, lambda: Kg0 @ v[:, 0], lambda: Kg1 @ v[:, 1], lambda: Kt @ v[:, 2])
                rv[:, 0] += c0
                rv[:, 1] += c1
                rv[:, 2] += c2
            return rv

        x = _apply_C0_inv(theta_hat)
        r = theta_hat - _apply_C(x)
        z = _apply_C0_inv(r)
        p, rz = z.copy(), float(np.sum(r * z))
        rz0 = rz
        for _ in range(8):
            if rz <= 1e-28 * max(rz0, 1e-30):
                break
            Ap = _apply_C(p)
            pAp = float(np.sum(p * Ap))
            a_step = rz / pAp if pAp > 1e-30 else 0.0
            x += a_step * p
            r -= a_step * Ap
            z = _apply_C0_inv(r)
            rz_n = float(np.sum(r * z))
            p = z + (rz_n / rz if rz > 1e-30 else 0.0) * p
            rz = rz_n
        alpha = x

        if compute_cov:
            per_comp = geom_tr["poly"].ndim == 3
            ptr = (geom_tr["poly"][0], geom_tr["poly"][1], geom_tr["poly"][2]) if per_comp else (geom_tr["poly"],) * 3
            pte = (geom_te["poly"][0], geom_te["poly"][1], geom_te["poly"][2]) if per_comp else (geom_te["poly"],) * 3
            mtr, xytr, ccdtr = geom_tr["modes"], geom_tr["xy"], geom_tr["ccd"]
            mte, xyte, ccdte = geom_te["modes"], geom_te["xy"], geom_te["ccd"]
            pred_mean = np.empty((n_te, 3), dtype=np.float64)

            def _eval_block(ab: tuple[int, int]):
                s0, s1 = ab
                Kg0_b = _aniso_cov_np(pte[0][s0:s1], mte[s0:s1], xyte[s0:s1], ccdte[s0:s1], ptr[0], mtr, xytr, ccdtr, p_shape, kernel)
                if per_comp:
                    Kg1_b = _aniso_cov_np(pte[1][s0:s1], mte[s0:s1], xyte[s0:s1], ccdte[s0:s1], ptr[1], mtr, xytr, ccdtr, p_shape, kernel)
                    pred_mean[s0:s1, 0], pred_mean[s0:s1, 1] = Kg0_b @ alpha[:, 0], Kg1_b @ alpha[:, 1]
                else:
                    pred_mean[s0:s1, :2] = Kg0_b @ alpha[:, :2]
                pred_mean[s0:s1, 2] = _aniso_cov_np(pte[2][s0:s1], mte[s0:s1], xyte[s0:s1], ccdte[s0:s1], ptr[2], mtr, xytr, ccdtr, p_size, kernel) @ alpha[:, 2]

            _pmap(_eval_block, [(i, min(i + 684, n_te)) for i in range(0, n_te, 684)], pool=pool)

            if len(cov_idx) > 0:
                ci = np.asarray(cov_idx, dtype=np.int64)
                Kg0_s = _aniso_cov_np(pte[0][ci], mte[ci], xyte[ci], ccdte[ci], ptr[0], mtr, xytr, ccdtr, p_shape, kernel)
                Kg1_s = _aniso_cov_np(pte[1][ci], mte[ci], xyte[ci], ccdte[ci], ptr[1], mtr, xytr, ccdtr, p_shape, kernel) if per_comp else Kg0_s
                Kt_s = _aniso_cov_np(pte[2][ci], mte[ci], xyte[ci], ccdte[ci], ptr[2], mtr, xytr, ccdtr, p_size, kernel)

                def _diag_k(poly_s, modes_s, p):
                    c, l, q, amp = np.exp(p[:4])
                    rms2 = np.array([c * c, l * l, l * l, q * q, q * q, q * q], dtype=np.float64)
                    return np.sum((modes_s * modes_s) * rms2[None, :], axis=1) + amp * amp + np.sum(poly_s * poly_s, axis=1)

                pv = np.column_stack([
                    np.maximum(_diag_k(pte[i][ci], mte[ci], prm) - np.sum(
                        solve_triangular(Li, (Ks / di[None, :]).T, lower=True, check_finite=False) ** 2, axis=0
                    ), 0.0)
                    for i, (Li, di, Ks, prm) in enumerate([(L0, d0, Kg0_s, p_shape), (L1, d1, Kg1_s, p_shape), (L2, d2, Kt_s, p_size)])
                ])
                pred_cov = np.einsum("tm,mn->tmn", pv, eye_3)
            else:
                pred_cov = np.zeros((0, 3, 3), dtype=np.float64)
        else:
            pred_mean = np.zeros((n_te, 3), dtype=np.float64)
            pred_cov = np.zeros((len(cov_idx), 3, 3), dtype=np.float64)

        if compute_loo:
            loo_var_diag = np.maximum(1.0 / np.maximum(np.column_stack(q_list), 1e-12) - np.diagonal(R_blocks, axis1=1, axis2=2), 0.0)
            loo_psf_cov = np.einsum("nm,mj->nmj", loo_var_diag, eye_3)
            loo_resid = np.einsum("nij,nj->ni", R_blocks + loo_psf_cov, alpha)
        else:
            loo_resid, loo_psf_cov = np.zeros((n_tr, 3), dtype=np.float64), np.zeros((n_tr, 3, 3), dtype=np.float64)
    finally:
        if pool is not None:
            pool.shutdown()

    return pred_mean, pred_cov, loo_resid, loo_psf_cov, R_blocks
