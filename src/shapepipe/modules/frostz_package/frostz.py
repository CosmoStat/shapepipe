"""FROSTZ PHOTOMETRIC REDSHIFTS.

Template-fit redshifts, and the spectral moments in r and Subaru g that set a
galaxy's PSF, from six-band photometry.

Each template has one free amplitude, marginalised analytically. The prior
depends on the r magnitude. All outputs are summaries of the joint posterior
in redshift and template; ``B_LN``, ``V_DCR`` and ``B_LN_HSC_G`` are its means
for the dereddened galaxy above the Milky Way, except that
:meth:`FrostzBundle.fit_catalogue` optionally replaces ``B_LN`` and ``V_DCR`` on
``{u, r}``-only ``shape_weighted`` objects via ``ur_moments_fn``.

Supports adaptive execution across ``backend`` in
``{'auto', 'gpu', 'cpu', 'jax', 'numba', 'numpy'}``:
- ``gpu`` / ``jax``: fused XLA/JAX kernel running on GPU (or JAX CPU), keeping
  the 6 MB template grid resident on device.
- ``cpu`` / ``numba``: single-pass L1-cache-resident fused Numba kernel over
  ``(z, k)`` (zero per-batch heap allocations, eliminating glibc ``mmap_lock``
  and TLB-shootdown contention across multi-core nodes).
- ``numpy``: cache-friendly pure-NumPy fallback when neither JAX nor Numba is
  selected or installed.
"""

from __future__ import annotations

import math
import os
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from typing import Callable

import numpy as np

from ._runtime import jax_gpu_visible, start_jax_on_cpu

# z is Subaru HSC (WISHES), z2 is Pan-STARRS z.
BANDS = ("u", "g", "r", "i", "z", "z2")
BACKENDS = ("auto", "gpu", "cpu", "jax", "numba", "numpy")
FLUX_MODES = ("shape_weighted", "tractor", "gaap")

# The spectral moments that a fit averages over the posterior: output column, and
# name in the weights. Weights without one give NaN.
MOMENTS = {
    "B_LN": "b_ln",
    "V_DCR": "v_dcr",
    "B_LN_HSC_G": "b_ln_hsc_g",
    "B_LN_HSC_Z": "b_ln_hsc_z",
}
SUMMARIES = ("Z_PHOT", "Z_MC", "Z_SIGMA", "ODDS", "CHI2_MIN")

MAG_PIVOT = 22.0
MAG_RANGE = (17.0, 26.5)
MIN_BANDS = 2
ODDS_HALF_WIDTH = 0.06
BATCH = 64
JAX_BATCH = 256

_BUNDLE_CACHE: dict[str, FrostzBundle] = {}
_NUMBA_KERNEL = None
_JAX_KERNEL = None


def _log_sum_exp(x, axis):
    peak = x.max(axis=axis, keepdims=True)
    return peak + np.log(np.exp(x - peak).sum(axis=axis, keepdims=True))


def _has_jax_gpu() -> bool:
    if not jax_gpu_visible():
        return False
    try:
        os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
        import jax

        return any(d.platform == "gpu" for d in jax.devices())
    except Exception:
        return False


def _has_numba() -> bool:
    try:
        import numba  # noqa: F401

        return True
    except Exception:
        return False


def _resolve_backend(backend: str) -> str:
    mode = str(backend or "auto").strip().lower()
    if mode not in BACKENDS:
        raise ValueError(
            f"Unknown frostz backend {backend!r}; expected one of {BACKENDS}"
        )
    if mode == "auto":
        if _has_jax_gpu():
            return "gpu"
        if _has_numba():
            return "numba"
        return "numpy"
    if mode == "gpu":
        if not _has_jax_gpu():
            raise RuntimeError(
                "frostz backend='gpu' requested, but no JAX GPU device is visible"
            )
        return "gpu"
    if mode == "cpu":
        return "numba" if _has_numba() else "numpy"
    return mode


def _get_numba_kernel():
    """Compile (once) the L1-cache-resident fused CPU posterior kernel."""
    global _NUMBA_KERNEL
    if _NUMBA_KERNEL is not None:
        return _NUMBA_KERNEL

    from numba import njit, prange

    use_cache = bool(
        os.environ.get("NUMBA_CACHE_DIR")
        or os.access(os.path.dirname(os.path.abspath(__file__)), os.W_OK)
    )

    @njit(parallel=True, fastmath=False, cache=use_cache)
    def _frostz_numba_kernel(
        wf,
        ivar,
        chi2_null,
        ln_gz0,
        ln_gz1,
        draw,
        flux_g,
        flux2_g,
        moments_g,
        mem0_g,
        mem1_g,
        g_offsets,
        z_grid,
        z_weight,
    ):
        n = wf.shape[0]
        nz = z_grid.shape[0]
        nk = flux_g.shape[2]
        ng = g_offsets.shape[0] - 1
        nm = moments_g.shape[1]

        z_phot = np.empty(n, dtype=np.float32)
        z_mc = np.empty(n, dtype=np.float32)
        z_sigma = np.empty(n, dtype=np.float32)
        odds = np.empty(n, dtype=np.float32)
        chi2_min = np.empty(n, dtype=np.float32)
        out_mom = np.empty((n, nm), dtype=np.float32)
        underflow = np.zeros(n, dtype=np.bool_)

        f32_min_den = np.float32(1e-30)
        f32_min_rat = np.float32(1e-5)
        f32_one = np.float32(1.0)
        f32_half = np.float32(-0.5)
        f32_two = np.float32(2.0)
        # Below -104, IEEE-754 float32 expf is identically 0.0.
        f32_exp_cut = np.float32(-104.0)

        for i in prange(n):
            wf0 = wf[i, 0]
            wf1 = wf[i, 1]
            wf2 = wf[i, 2]
            wf3 = wf[i, 3]
            wf4 = wf[i, 4]
            wf5 = wf[i, 5]
            iv0 = ivar[i, 0]
            iv1 = ivar[i, 1]
            iv2 = ivar[i, 2]
            iv3 = ivar[i, 3]
            iv4 = ivar[i, 4]
            iv5 = ivar[i, 5]
            c0 = chi2_null[i]

            hchi2_buf = np.empty(nk, dtype=np.float32)
            rat_buf = np.empty(nk, dtype=np.float32)
            ep0_arr = np.empty(ng, dtype=np.float32)
            ep1_arr = np.empty(ng, dtype=np.float32)
            mz_arr = np.empty(nz, dtype=np.float32)
            sz_arr = np.empty(nz, dtype=np.float64)
            sm_arr = np.zeros((nz, nm), dtype=np.float64)

            best_lnl = np.float32(-1e38)
            m_glob = np.float32(-1e38)

            for iz in range(nz):
                # Factor out per-(i, z) prior peak once (6 groups, not 1000 templates).
                pmax_z = np.float32(-1e38)
                for g in range(ng):
                    p0 = ln_gz0[i, iz, g]
                    p1 = ln_gz1[i, iz, g]
                    if p0 > pmax_z:
                        pmax_z = p0
                    if p1 > pmax_z:
                        pmax_z = p1
                for g in range(ng):
                    ep0_arr[g] = np.float32(
                        math.exp(float(ln_gz0[i, iz, g] - pmax_z))
                    )
                    ep1_arr[g] = np.float32(
                        math.exp(float(ln_gz1[i, iz, g] - pmax_z))
                    )

                # SoA (nz, 6, nk): stride-1 along k for SIMD vectorisation.
                f0 = flux_g[iz, 0]
                f1 = flux_g[iz, 1]
                f2 = flux_g[iz, 2]
                f3 = flux_g[iz, 3]
                f4 = flux_g[iz, 4]
                f5 = flux_g[iz, 5]
                g0 = flux2_g[iz, 0]
                g1 = flux2_g[iz, 1]
                g2 = flux2_g[iz, 2]
                g3 = flux2_g[iz, 3]
                g4 = flux2_g[iz, 4]
                g5 = flux2_g[iz, 5]

                hchi2_max = np.float32(-1e38)
                for k in range(nk):
                    num = (
                        wf0 * f0[k]
                        + wf1 * f1[k]
                        + wf2 * f2[k]
                        + wf3 * f3[k]
                        + wf4 * f4[k]
                        + wf5 * f5[k]
                    )
                    den = (
                        iv0 * g0[k]
                        + iv1 * g1[k]
                        + iv2 * g2[k]
                        + iv3 * g3[k]
                        + iv4 * g4[k]
                        + iv5 * g5[k]
                    )
                    if den < f32_min_den:
                        den = f32_min_den
                    sig_amp = f32_one / np.sqrt(den)
                    amp = num * sig_amp * sig_amp
                    if amp < sig_amp:
                        amp = sig_amp
                    hchi2 = f32_half * (
                        c0 - f32_two * amp * num + amp * amp * den
                    )
                    rat = sig_amp / amp
                    if rat < f32_min_rat:
                        rat = f32_min_rat
                    elif rat > f32_one:
                        rat = f32_one
                    hchi2_buf[k] = hchi2
                    rat_buf[k] = rat
                    if hchi2 > hchi2_max:
                        hchi2_max = hchi2

                # Single transcendental per active k: expf(hchi2 - hchi2_max).
                # Exact algebraic identity:
                #   exp(hchi2 + log(rat) + log(ep0*m0 + ep1*m1) + pmax_z)
                #   = exp(hchi2_max + pmax_z) * exp(hchi2 - hchi2_max) * rat * pr.
                mz = hchi2_max + pmax_z
                mz_arr[iz] = mz
                if mz > m_glob:
                    m_glob = mz

                best_like_w = np.float32(0.0)
                sz = 0.0
                if nm == 3:
                    sm0 = 0.0
                    sm1 = 0.0
                    sm2 = 0.0
                    m0 = moments_g[iz, 0]
                    m1 = moments_g[iz, 1]
                    m2 = moments_g[iz, 2]
                    for g in range(ng):
                        ep0 = ep0_arr[g]
                        ep1 = ep1_arr[g]
                        k0 = g_offsets[g]
                        k1 = g_offsets[g + 1]
                        for k in range(k0, k1):
                            d = hchi2_buf[k] - hchi2_max
                            if d < f32_exp_cut:
                                continue
                            el = np.exp(d) * rat_buf[k]
                            if el > best_like_w:
                                best_like_w = el
                            w = float(el * (ep0 * mem0_g[k] + ep1 * mem1_g[k]))
                            sz += w
                            sm0 += w * float(m0[k])
                            sm1 += w * float(m1[k])
                            sm2 += w * float(m2[k])
                    zw = float(z_weight[iz])
                    sz_arr[iz] = sz * zw
                    sm_arr[iz, 0] = sm0 * zw
                    sm_arr[iz, 1] = sm1 * zw
                    sm_arr[iz, 2] = sm2 * zw
                else:
                    for g in range(ng):
                        ep0 = ep0_arr[g]
                        ep1 = ep1_arr[g]
                        k0 = g_offsets[g]
                        k1 = g_offsets[g + 1]
                        for k in range(k0, k1):
                            d = hchi2_buf[k] - hchi2_max
                            if d < f32_exp_cut:
                                continue
                            el = np.exp(d) * rat_buf[k]
                            if el > best_like_w:
                                best_like_w = el
                            w = float(el * (ep0 * mem0_g[k] + ep1 * mem1_g[k]))
                            sz += w
                            for m in range(nm):
                                sm_arr[iz, m] += w * float(moments_g[iz, m, k])
                    zw = float(z_weight[iz])
                    sz_arr[iz] = sz * zw
                    for m in range(nm):
                        sm_arr[iz, m] *= zw
                if best_like_w > np.float32(0.0):
                    lnl_z = hchi2_max + np.float32(math.log(float(best_like_w)))
                    if lnl_z > best_lnl:
                        best_lnl = lnl_z

            norm = 0.0
            sum_m = np.zeros(nm, dtype=np.float64)
            p_z = np.empty(nz, dtype=np.float64)
            best_dens = -1.0
            mode_iz = 0
            for iz in range(nz):
                sc = math.exp(float(mz_arr[iz] - m_glob))
                pz = sz_arr[iz] * sc
                p_z[iz] = pz
                norm += pz
                for m in range(nm):
                    sum_m[m] += sm_arr[iz, m] * sc
                dens = pz / float(z_weight[iz])
                if dens > best_dens:
                    best_dens = dens
                    mode_iz = iz

            if norm < 1e-30 or not math.isfinite(norm):
                underflow[i] = True
                z_phot[i] = np.nan
                z_mc[i] = np.nan
                z_sigma[i] = np.nan
                odds[i] = np.nan
                chi2_min[i] = np.float32(-2.0 * float(best_lnl))
                out_mom[i] = np.nan
                continue

            inv_norm = 1.0 / norm
            for m in range(nm):
                out_mom[i, m] = np.float32(sum_m[m] * inv_norm)
            chi2_min[i] = np.float32(-2.0 * float(best_lnl))

            mode_z = float(z_grid[mode_iz])
            half_w = ODDS_HALF_WIDTH * (1.0 + mode_z)
            odds_acc = 0.0
            cdf = np.empty(nz, dtype=np.float64)
            csum = 0.0
            for iz in range(nz):
                p = p_z[iz] * inv_norm
                p_z[iz] = p
                csum += p
                cdf[iz] = csum - 0.5 * p
                if abs(float(z_grid[iz]) - mode_z) <= half_w:
                    odds_acc += p
            odds[i] = np.float32(odds_acc)

            # Piecewise-linear quantile interpolation matching np.interp
            qs = (0.16, 0.5, 0.84, float(draw[i]))
            q_out = np.empty(4, dtype=np.float64)
            for iq in range(4):
                qv = qs[iq]
                if qv <= cdf[0]:
                    q_out[iq] = float(z_grid[0])
                elif qv >= cdf[nz - 1]:
                    q_out[iq] = float(z_grid[nz - 1])
                else:
                    lo = 0
                    hi = nz - 1
                    while hi - lo > 1:
                        mid = (lo + hi) >> 1
                        if cdf[mid] <= qv:
                            lo = mid
                        else:
                            hi = mid
                    dc = cdf[hi] - cdf[lo]
                    frac = (qv - cdf[lo]) / dc if dc > 0.0 else 0.0
                    q_out[iq] = float(z_grid[lo]) + frac * float(
                        z_grid[hi] - z_grid[lo]
                    )

            z_phot[i] = np.float32(q_out[1])
            z_mc[i] = np.float32(q_out[3])
            z_sigma[i] = np.float32(0.5 * (q_out[2] - q_out[0]))

        return z_phot, z_mc, z_sigma, odds, chi2_min, out_mom, underflow

    _NUMBA_KERNEL = _frostz_numba_kernel
    return _NUMBA_KERNEL


def _get_jax_kernel():
    """Return the jitted posterior of one batch of galaxies.

    Its first argument is a bundle's arrays (``FrostzBundle._get_jax_state``),
    so one compiled program serves every bundle of one shape.
    """
    global _JAX_KERNEL
    if _JAX_KERNEL is not None:
        return _JAX_KERNEL

    import jax
    import jax.numpy as jnp

    def _interp_q(cdf, q, zg):
        # Exact piecewise-linear interpolation matching np.interp(q, cdf, zg)
        idx = jnp.clip(jnp.sum(cdf < q[:, None], axis=1), 1, len(zg) - 1)
        rows = jnp.arange(cdf.shape[0])
        c0 = cdf[rows, idx - 1]
        c1 = cdf[rows, idx]
        frac = jnp.where(
            c1 > c0,
            (q - c0) / jnp.maximum(c1 - c0, 1e-30),
            0.0,
        )
        val = zg[idx - 1] + frac * (zg[idx] - zg[idx - 1])
        val = jnp.where(q <= cdf[:, 0], zg[0], val)
        val = jnp.where(q >= cdf[:, -1], zg[-1], val)
        return val

    def _batch_fn(bundle, wf_b, iv_b, c0_b, gz0_b, gz1_b, dr_b):
        nz, nk = bundle["moments"].shape[1:]
        zg, zw, grp = bundle["z_grid"], bundle["z_weight"], bundle["group"]
        num = jnp.matmul(
            wf_b, bundle["flux_t"], precision=jax.lax.Precision.HIGHEST
        ).reshape(-1, nz, nk)
        den = jnp.maximum(
            jnp.matmul(
                iv_b, bundle["flux2_t"], precision=jax.lax.Precision.HIGHEST
            ).reshape(-1, nz, nk),
            1e-30,
        )
        sig_amp = jax.lax.rsqrt(den)
        amp = jnp.maximum(num * sig_amp * sig_amp, sig_amp)
        chi2 = c0_b[:, None, None] - 2.0 * amp * num + (amp * amp) * den
        ln_like = -0.5 * chi2 + jnp.log(jnp.clip(sig_amp / amp, 1e-5, 1.0))
        chi2_min = -2.0 * jnp.max(ln_like, axis=(1, 2))

        t0 = gz0_b[:, :, grp] + bundle["ln_mem0"][None, None, :]
        t1 = gz1_b[:, :, grp] + bundle["ln_mem1"][None, None, :]
        post = ln_like + jnp.logaddexp(t0, t1)
        post = post - jnp.max(post, axis=(1, 2), keepdims=True)
        w = jnp.exp(post) * zw[None, :, None]

        p_z_unnorm = jnp.sum(w, axis=2)  # (B, nz)
        norm = jnp.sum(p_z_unnorm, axis=1)  # (B,)
        moments = [
            jnp.sum(w * m[None, :, :], axis=(1, 2)) / norm
            for m in bundle["moments"]
        ]

        p_z = p_z_unnorm / norm[:, None]
        cdf = jnp.cumsum(p_z, axis=1) - 0.5 * p_z
        z16, z50, z84 = (
            _interp_q(cdf, jnp.full(len(wf_b), q, dtype=jnp.float32), zg)
            for q in (0.16, 0.50, 0.84)
        )
        z_mc = _interp_q(cdf, dr_b, zg)

        mode = zg[jnp.argmax(p_z / zw[None, :], axis=1)][:, None]
        near = jnp.abs(zg[None, :] - mode) <= ODDS_HALF_WIDTH * (1.0 + mode)
        odds = jnp.sum(p_z * near, axis=1)
        return (
            z50,
            z_mc,
            0.5 * (z84 - z16),
            odds,
            chi2_min,
            *moments,
        )

    _JAX_KERNEL = jax.jit(_batch_fn)
    return _JAX_KERNEL


def load_bundle(path: str | Path) -> FrostzBundle:
    """Return a process-cached :class:`FrostzBundle` for ``path``."""
    key = str(Path(path).resolve())
    bundle = _BUNDLE_CACHE.get(key)
    if bundle is None:
        bundle = FrostzBundle(path)
        _BUNDLE_CACHE[key] = bundle
    return bundle


class FrostzBundle:
    """Trained frostz weights, as written by ``frostz.train``."""

    def __init__(self, path):
        self.path = str(path)
        with np.load(path) as data:
            if tuple(data["bands"]) != BANDS:
                raise ValueError(f"{path} has bands {data['bands']}")
            self.z_grid = np.asarray(data["z_grid"], dtype=np.float64)
            self.group = np.asarray(data["group"], dtype=np.int64)
            flux_3d = np.asarray(data["flux"], dtype=np.float32)
            self.nz = len(self.z_grid)
            self.n_template = len(self.group)
            self.flux = flux_3d.reshape(-1, len(BANDS))
            from ._hsc_z_moment_fsps512 import fsps512_hsc_z_moment

            self.moments = {}
            for col, key in MOMENTS.items():
                if key in data:
                    arr = data[key]
                elif key == "b_ln_hsc_z":
                    arr = fsps512_hsc_z_moment(self.z_grid, self.n_template)
                    if arr is None:
                        arr = np.full(flux_3d.shape[:2], np.nan)
                else:
                    arr = np.full(flux_3d.shape[:2], np.nan)
                self.moments[col] = np.asarray(arr, dtype=np.float32)
            self.err_scale = np.asarray(data["err_scale"], dtype=np.float32)
            self.err_floor = np.asarray(data["err_floor"], dtype=np.float32)
            mix = float(data["prior_mix"])
            self.priors = [
                self._prior_terms(
                    {
                        key.split("_", 1)[1]: data[key]
                        for key in data.files
                        if key.startswith(f"prior{i}_")
                    },
                    np.log(weight),
                )
                for i, weight in enumerate((1 - mix, mix))
            ]
        dz = np.gradient(self.z_grid)
        dz[0] /= 2
        dz[-1] /= 2
        self.z_weight = dz
        self.ln_z_weight = np.log(dz)

        # Precompute transposes and group-sorted contiguous arrays once.
        self._flux_t = np.ascontiguousarray(self.flux.T, dtype=np.float32)
        self._flux2_t = np.ascontiguousarray(
            (self.flux**2).T, dtype=np.float32
        )
        n_groups = len(self.priors[0]["pc"])
        order = np.argsort(self.group, kind="stable")
        counts = np.bincount(self.group, minlength=n_groups)
        self._g_offsets = np.concatenate(([0], np.cumsum(counts))).astype(
            np.int64
        )
        f3 = np.transpose(flux_3d[:, order, :], (0, 2, 1))
        self._flux_g = np.ascontiguousarray(f3, dtype=np.float32)
        self._flux2_g = np.ascontiguousarray(f3 * f3, dtype=np.float32)
        self._moments_g = np.ascontiguousarray(
            np.stack([m[:, order] for m in self.moments.values()], axis=1)
        )
        self._ln_mem0_g = np.ascontiguousarray(
            self.priors[0]["ln_member"][order], dtype=np.float32
        )
        self._ln_mem1_g = np.ascontiguousarray(
            self.priors[1]["ln_member"][order], dtype=np.float32
        )
        self._mem0_g = np.ascontiguousarray(
            np.exp(self.priors[0]["ln_member"][order]), dtype=np.float32
        )
        self._mem1_g = np.ascontiguousarray(
            np.exp(self.priors[1]["ln_member"][order]), dtype=np.float32
        )
        self._jax_state: dict[str, dict] = {}

    def _prior_terms(self, par, ln_mix):
        """Add the mixture weight and each template's share of its group."""
        lnw = par["lnw"].astype(float)
        norm = np.array(
            [
                np.logaddexp.reduce(lnw[self.group == g])
                for g in range(len(par["pc"]))
            ]
        )
        return dict(par, ln_member=lnw - norm[self.group] + ln_mix)

    def _ln_prior_group(self, mag):
        """Return per-prior ``[n, nz, n_group]`` float32 log-prior terms."""
        dm = np.clip(mag, *MAG_RANGE)[:, None] - MAG_PIVOT
        z = self.z_grid[None, :, None]
        ln_z = np.log(z)
        terms = []
        for par in self.priors:
            ln_group = par["pc"] + par["pd"] * dm
            ln_group = ln_group - _log_sum_exp(ln_group, 1)
            alpha = np.exp(par["pal"])
            beta = alpha * np.exp(par["pdb"])
            z0 = np.logaddexp(0.0, par["pz0"] + par["pzk"] * dm)
            z0 = np.maximum(z0, 0.02)[:, None, :]
            lpz = alpha * ln_z - (z / z0) ** beta
            lpz = lpz - _log_sum_exp(
                lpz + self.ln_z_weight[None, :, None], 1
            )
            terms.append((ln_group[:, None, :] + lpz).astype(np.float32))
        return terms[0], terms[1]

    def ln_prior(self, mag):
        """Return ``ln p(z, template | mag)``, ``[n, nz, n_template]``."""
        g0, g1 = self._ln_prior_group(mag)
        t0 = g0[:, :, self.group] + self.priors[0]["ln_member"].astype(
            np.float32
        )
        t1 = g1[:, :, self.group] + self.priors[1]["ln_member"].astype(
            np.float32
        )
        return np.logaddexp(t0, t1)

    def _prep_photometry(self, flux, err, ok):
        """Row-normalised precision-weighted fluxes ``(wf, ivar, chi2_null)``."""
        mag_ref = np.where(ok, np.maximum(np.abs(flux), err), 0.0)
        scale = np.maximum(mag_ref.max(axis=1, keepdims=True), 1e-30)
        flux_s = flux / scale
        err_s = err / scale

        var = (err_s * self.err_scale) ** 2
        var = var + (np.maximum(flux_s, 0.0) * self.err_floor) ** 2
        ivar = np.where(ok, 1.0 / np.where(ok, var, 1.0), 0.0)
        wf = np.where(ok, flux_s, 0.0) * ivar
        chi2_null = (wf * np.where(ok, flux_s, 0.0)).sum(1)
        return (
            np.ascontiguousarray(wf, dtype=np.float32),
            np.ascontiguousarray(ivar, dtype=np.float32),
            np.ascontiguousarray(chi2_null, dtype=np.float32),
        )

    def ln_likelihood(self, flux, err, ok):
        """Return ``ln p(flux | z, template)`` up to a constant.

        Shape ``[n, nz * n_template]``.
        """
        wf, ivar, chi2_null = self._prep_photometry(flux, err, ok)
        num = wf @ self._flux_t
        den = ivar @ self._flux2_t
        sig_amp = 1.0 / np.sqrt(np.maximum(den, np.float32(1e-30)))
        amp = np.maximum(num * sig_amp * sig_amp, sig_amp)
        chi2 = chi2_null[:, None] - np.float32(2.0) * amp * num + (
            amp * amp
        ) * den
        return np.float32(-0.5) * chi2 + np.log(
            np.clip(sig_amp / amp, np.float32(1e-5), np.float32(1.0))
        )

    def _fit_batch_numpy(self, flux, err, ok, mag, draw):
        n, nz = len(flux), self.nz
        ln_like = self.ln_likelihood(flux, err, ok)
        post = ln_like + self.ln_prior(mag).reshape(n, -1)
        post = np.exp(post - post.max(1, keepdims=True)).reshape(n, nz, -1)
        post = post * self.z_weight[None, :, None].astype(np.float32)
        post = post.reshape(n, -1)
        norm = post.sum(1, dtype=float)

        p_z = post.reshape(n, nz, -1).sum(2, dtype=float) / norm[:, None]
        cdf = np.cumsum(p_z, 1) - 0.5 * p_z
        z16, z50, z84, z_mc = (
            np.array([np.interp(q[i], cdf[i], self.z_grid) for i in range(n)])
            for q in (
                np.full(n, 0.16),
                np.full(n, 0.5),
                np.full(n, 0.84),
                draw,
            )
        )
        mode = self.z_grid[np.argmax(p_z / self.z_weight, 1)][:, None]
        near = np.abs(self.z_grid - mode) <= ODDS_HALF_WIDTH * (1 + mode)
        return dict(
            Z_PHOT=z50,
            Z_MC=z_mc,
            Z_SIGMA=0.5 * (z84 - z16),
            ODDS=(p_z * near).sum(1),
            CHI2_MIN=-2 * ln_like.max(1),
            **{col: post @ m.ravel() / norm for col, m in self.moments.items()},
        )

    def _fit_rows_numba(self, flux, err, ok, mag, draw, n_workers):
        import numba

        wf, ivar, chi2_null = self._prep_photometry(flux, err, ok)
        ln_gz0, ln_gz1 = self._ln_prior_group(mag)
        kernel = _get_numba_kernel()
        prev_threads = numba.get_num_threads()
        target_threads = max(1, min(int(n_workers), numba.config.NUMBA_NUM_THREADS))
        numba.set_num_threads(target_threads)
        try:
            z_phot, z_mc, z_sigma, odds, chi2_min, moments, underflow = kernel(
                wf,
                ivar,
                chi2_null,
                np.ascontiguousarray(ln_gz0, dtype=np.float32),
                np.ascontiguousarray(ln_gz1, dtype=np.float32),
                np.ascontiguousarray(draw, dtype=np.float64),
                self._flux_g,
                self._flux2_g,
                self._moments_g,
                self._mem0_g,
                self._mem1_g,
                self._g_offsets,
                self.z_grid,
                self.z_weight,
            )
        finally:
            numba.set_num_threads(prev_threads)
        out = dict(
            Z_PHOT=z_phot,
            Z_MC=z_mc,
            Z_SIGMA=z_sigma,
            ODDS=odds,
            CHI2_MIN=chi2_min,
            **{col: moments[:, m] for m, col in enumerate(MOMENTS)},
        )
        if np.any(underflow):
            idx = np.flatnonzero(underflow)
            for start in range(0, len(idx), BATCH):
                sl = idx[start : start + BATCH]
                fb = self._fit_batch_numpy(
                    flux[sl], err[sl], ok[sl], mag[sl], draw[sl]
                )
                for key, vals in fb.items():
                    out[key][sl] = np.asarray(vals, dtype=np.float32)
        return out

    def _get_jax_state(self, platform: str):
        os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
        import jax
        import jax.numpy as jnp

        if platform == "cpu" or not jax_gpu_visible():
            start_jax_on_cpu()
        dev = jax.devices(None if platform == "default" else platform)[0]
        state_key = str(dev)
        if state_key in self._jax_state:
            return self._jax_state[state_key], dev

        put = lambda a: jax.device_put(jnp.asarray(a), dev)  # noqa: E731
        state = dict(
            flux_t=put(self._flux_t),
            flux2_t=put(self._flux2_t),
            moments=put(np.stack(list(self.moments.values()))),
            group=put(self.group.astype(np.int32)),
            ln_mem0=put(self.priors[0]["ln_member"].astype(np.float32)),
            ln_mem1=put(self.priors[1]["ln_member"].astype(np.float32)),
            z_grid=put(self.z_grid.astype(np.float32)),
            z_weight=put(self.z_weight.astype(np.float32)),
        )
        self._jax_state[state_key] = state
        return state, dev

    def _fit_rows_jax(self, flux, err, ok, mag, draw, platform: str):
        import jax

        state, dev = self._get_jax_state(platform)
        wf, ivar, chi2_null = self._prep_photometry(flux, err, ok)
        ln_gz0, ln_gz1 = self._ln_prior_group(mag)
        n = len(wf)
        batch = JAX_BATCH if n >= JAX_BATCH else max(32, 1 << (n - 1).bit_length())
        fn = _get_jax_kernel()
        names = (*SUMMARIES, *MOMENTS)
        out = {k: np.empty(n, dtype=np.float32) for k in names}
        draw_f32 = np.asarray(draw, dtype=np.float32)

        def _pad(arr, sl):
            sub = arr[sl]
            cur = len(sub)
            if cur < batch:
                return np.concatenate(
                    [sub, np.repeat(sub[-1:], batch - cur, axis=0)], axis=0
                )
            return sub

        # Double-buffered async dispatch overlaps H2D/D2H with GPU compute.
        inflight = None
        for start in range(0, n, batch):
            sl = slice(start, min(start + batch, n))
            res_dev = fn(
                state,
                jax.device_put(_pad(wf, sl), dev),
                jax.device_put(_pad(ivar, sl), dev),
                jax.device_put(_pad(chi2_null, sl), dev),
                jax.device_put(_pad(ln_gz0, sl), dev),
                jax.device_put(_pad(ln_gz1, sl), dev),
                jax.device_put(_pad(draw_f32, sl), dev),
            )
            if inflight is not None:
                prev_sl, prev_dev = inflight
                prev_host = jax.device_get(prev_dev)
                n_prev = prev_sl.stop - prev_sl.start
                for name, arr in zip(names, prev_host):
                    out[name][prev_sl] = arr[:n_prev]
            inflight = (sl, res_dev)

        if inflight is not None:
            prev_sl, prev_dev = inflight
            prev_host = jax.device_get(prev_dev)
            n_prev = prev_sl.stop - prev_sl.start
            for name, arr in zip(names, prev_host):
                out[name][prev_sl] = arr[:n_prev]
        return out

    def fit(
        self,
        flux,
        err,
        ok,
        mag,
        seed=0,
        n_workers=1,
        backend="auto",
        min_bands=MIN_BANDS,
    ):
        """Fit every object; rows with fewer than ``min_bands`` bands are NaN.

        Parameters
        ----------
        flux, err : numpy.ndarray
            Dereddened fluxes and errors [uJy], ``[n, 6]`` in ``BANDS`` order.
            Only their ratios between bands matter.
        ok : numpy.ndarray
            Usable bands, ``[n, 6]``.
        mag : numpy.ndarray
            Dereddened aperture r magnitude, for the prior.
        seed : int
            Seed of the random draw ``Z_MC``.
        n_workers : int
            CPU threads (used on ``cpu`` / ``numba`` / ``numpy`` backends).
        backend : {'auto', 'gpu', 'cpu', 'jax', 'numba', 'numpy'}
            Compute backend (default ``'auto'``).
        min_bands : int
            Minimum usable bands required to measure a colour (default 2).
            Single-band (r-only) rows stay NaN with ``CHROM_VALID = False``.

        Returns
        -------
        dict of str to numpy.ndarray
            The ``frostz_sed`` columns apart from ``OBJECT_ID``.

        """
        ok = ok & np.isfinite(flux) & np.isfinite(err) & (err > 0)
        n_band = ok.sum(1)
        draw = np.random.default_rng(seed).random(len(flux))
        rows = np.flatnonzero((n_band >= int(min_bands)) & np.isfinite(mag))

        names = (*SUMMARIES, *MOMENTS)
        out = {k: np.full(len(flux), np.nan, np.float32) for k in names}
        resolved = _resolve_backend(backend)

        if len(rows):
            if resolved in ("gpu", "jax"):
                sub = self._fit_rows_jax(
                    flux[rows],
                    err[rows],
                    ok[rows],
                    mag[rows],
                    draw[rows],
                    platform="gpu" if resolved == "gpu" else "default",
                )
                for name in names:
                    out[name][rows] = sub[name]
            elif resolved == "numba":
                sub = self._fit_rows_numba(
                    flux[rows],
                    err[rows],
                    ok[rows],
                    mag[rows],
                    draw[rows],
                    n_workers=n_workers,
                )
                for name in names:
                    out[name][rows] = sub[name]
            else:
                parts = np.array_split(rows, max(1, -(-len(rows) // BATCH)))

                def run(i):
                    return self._fit_batch_numpy(
                        flux[i], err[i], ok[i], mag[i], draw[i]
                    )

                if n_workers > 1:
                    with ThreadPoolExecutor(n_workers) as pool:
                        for i, res in zip(parts, pool.map(run, parts)):
                            for name in names:
                                out[name][i] = res[name]
                else:
                    for i in parts:
                        res = run(i)
                        for name in names:
                            out[name][i] = res[name]

        out["NBAND"] = n_band.astype(np.int8)
        out["CHROM_VALID"] = np.isfinite(out["B_LN"]) & np.isfinite(
            out["V_DCR"]
        )
        return out

    def fit_catalogue(
        self,
        cat: dict[str, np.ndarray],
        output_path: str | Path | None = None,
        n_workers: int = 1,
        backend: str = "auto",
        flux_mode: str = "shape_weighted",
        min_bands: int = MIN_BANDS,
        mag_r_dered: np.ndarray | None = None,
        metadata: dict | None = None,
        ur_moments_fn: (
            Callable[
                [np.ndarray, np.ndarray, np.ndarray],
                tuple[np.ndarray, np.ndarray],
            ]
            | None
        ) = None,
    ) -> dict[str, np.ndarray]:
        """Fit an in-memory photometry dict and optionally write Parquet.

        When ``flux_mode="shape_weighted"`` and both ``mag_r_dered`` and
        ``ur_moments_fn`` are provided, valid objects with only ``u`` and
        ``r`` usable receive ``B_LN`` and ``V_DCR`` from
        ``ur_moments_fn(mag_r_dered, flux_u, flux_r)``, while retaining
        ``frostz`` redshift columns and ``B_LN_HSC_G``.
        """
        mode = str(flux_mode).strip().lower()
        if mode not in FLUX_MODES:
            raise ValueError(
                f"Unknown flux_mode={flux_mode!r}; expected one of {FLUX_MODES}"
            )
        if mode == "shape_weighted":
            if any(f"FLUX_SW_{b}" in cat for b in BANDS):
                f_pref, e_pref = "FLUX_SW", "FLUXERR_SW"
            else:
                f_pref, e_pref = "FLUX", "FLUXERR"
        elif mode == "gaap":
            f_pref, e_pref = "FLUX_GAAP", "FLUXERR_GAAP"
        else:
            f_pref, e_pref = "FLUX", "FLUXERR"

        object_id = np.asarray(cat["OBJECT_ID"], dtype=np.int64)

        def stack(prefix):
            return np.stack([cat[f"{prefix}_{b}"] for b in BANDS], axis=1)

        f_mat = stack(f_pref).astype(float)
        e_mat = stack(e_pref).astype(float)
        ok_mat = stack("OK").astype(bool)

        res = self.fit(
            f_mat,
            e_mat,
            ok_mat,
            prior_magnitude(cat),
            seed=int(object_id[0]) if len(object_id) else 0,
            n_workers=n_workers,
            backend=backend,
            min_bands=int(min_bands),
        )

        # Valid shape-weighted objects observed only in u and r can take
        # r-band PSF spectral moments from a caller-supplied 2D (r_0, u - r)
        # table instead of 2-band template fitting, preserving CHROM_VALID.
        if (
            int(min_bands) <= 2
            and mode == "shape_weighted"
            and mag_r_dered is not None
            and ur_moments_fn is not None
        ):
            usable = ok_mat & np.isfinite(f_mat) & np.isfinite(e_mat) & (e_mat > 0.0)
            ur_only = (
                usable[:, 0]
                & usable[:, 2]
                & (~np.any(usable[:, (1, 3, 4, 5)], axis=1))
                & np.isfinite(res["B_LN"])
                & np.isfinite(res["V_DCR"])
            )
            if np.any(ur_only):
                mr = np.asarray(mag_r_dered, dtype=np.float64)[ur_only]
                b_ur, v_ur = ur_moments_fn(
                    mr, f_mat[ur_only, 0], f_mat[ur_only, 2]
                )
                res["B_LN"][ur_only] = b_ur.astype(res["B_LN"].dtype)
                res["V_DCR"][ur_only] = v_ur.astype(res["V_DCR"].dtype)

        if output_path is not None:
            import pyarrow as pa
            import pyarrow.parquet as pq

            out_p = Path(output_path)
            out_p.parent.mkdir(parents=True, exist_ok=True)
            tbl = pa.table({"OBJECT_ID": object_id, **res})
            if metadata:
                meta = dict(tbl.schema.metadata or {})
                for k, v in metadata.items():
                    meta[str(k).encode("utf-8")] = str(v).encode("utf-8")
                tbl = tbl.replace_schema_metadata(meta)
            pq.write_table(tbl, out_p)
        return res


def prior_magnitude(cat):
    """Return the dereddened aperture magnitude in r, else i, else g.

    The prior was trained on GAaP magnitudes. The likelihood sees only
    flux ratios, so this is the one place the flux scale enters.
    """
    mag = np.full(len(cat["OBJECT_ID"]), np.nan)
    for band in ("r", "i", "g"):
        for prefix in ("FLUX_GAAP", "FLUX_SW", "FLUX"):
            key = f"{prefix}_{band}"
            if key not in cat:
                continue
            flux = cat[key].astype(float)
            use = np.isnan(mag) & cat[f"OK_{band}"] & (flux > 0)
            mag[use] = 23.9 - 2.5 * np.log10(flux[use])
    return mag


def object_ids(cat, tile_token):
    """Return the ``OBJECT_ID`` of every row of a tile catalogue.

    ``cat`` is a structured array or a dict of columns. Built from the tile and
    ``NUMBER`` where the catalogue has no such column.
    """
    names = cat if isinstance(cat, dict) else cat.dtype.names
    if "OBJECT_ID" in names:
        return np.asarray(cat["OBJECT_ID"], np.int64)
    ra, dec = (int(x) for x in re.findall(r"\d+", str(tile_token))[-2:])
    number = np.asarray(cat["NUMBER"], np.int64)
    return 10**12 + (ra * 1000 + dec) * 10**6 + number


def load_frostz_sed(path, cat, tile_token):
    """Read the spectral moments of a tile, row for row with its catalogue.

    Returns
    -------
    dict of str to numpy.ndarray
        ``b_ln``, ``v_dcr_45``, ``b_ln_hsc_g``, ``b_ln_hsc_z`` and ``valid``.

    """
    import pyarrow.parquet as pq

    available = set(pq.read_schema(path).names)
    cols = ["OBJECT_ID", *(c for c in MOMENTS if c in available), "CHROM_VALID"]
    sed = pq.read_table(path, columns=cols)
    if not np.array_equal(
        sed["OBJECT_ID"].to_numpy(), object_ids(cat, tile_token)
    ):
        raise ValueError(f"{path} does not hold the objects of {tile_token}")
    n_row = len(sed)
    return dict(
        b_ln=sed["B_LN"].to_numpy(),
        v_dcr_45=sed["V_DCR"].to_numpy(),
        b_ln_hsc_g=(
            sed["B_LN_HSC_G"].to_numpy()
            if "B_LN_HSC_G" in available
            else np.full(n_row, np.nan, dtype=np.float32)
        ),
        b_ln_hsc_z=(
            sed["B_LN_HSC_Z"].to_numpy()
            if "B_LN_HSC_Z" in available
            else np.full(n_row, np.nan, dtype=np.float32)
        ),
        valid=sed["CHROM_VALID"].to_numpy(),
    )
