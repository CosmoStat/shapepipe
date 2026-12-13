"""JAX BACKEND.

Batched metacalibration and Gaussian fitting on the GPU, for the ngmix
runner's ``NGMIX_BACKEND = jax``.

The ngmix runner builds every object's observations exactly as for the stock
backend (stamps, weights, defect fill, noise image, Jacobians, PSF stamp; see
:func:`shapepipe.modules.ngmix_package.ngmix.build_observations`). This module
takes those observations for many objects at once, runs metacalibration
(FusionFilter or fixnoise, ``fitgauss`` target) and the multi-epoch Gaussian
fits as JAX programs, and returns per-object results in the shape the stock
path produces, so the catalogue columns are the same.

What differs from the stock fit, by construction:

* The metacal reconvolution PSF is the analytic round Gaussian the target
  defines; the stock path fits a Gaussian to a noisy rendering of it. Its
  ellipticity is written as 0 and its errors as 0.
* Each galaxy fit starts from a deterministic guess (PSF-template flux,
  ``T = 0.25``, round, centred), the sheared types from the converged
  ``noshear`` fit, and runs Levenberg-Marquardt to a tight tolerance
  (``LM_PARS``); the stock fit starts from a random draw of the prior and
  stops at ngmix's looser tolerance. Objects whose fit fails are refit once
  from a larger size guess.

Objects are grouped by epoch count into buckets (padding epochs carry zero
weight) and by a fixed batch size, so each process compiles a handful of
programs.
"""

import os
from functools import partial

import numpy as np

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

import jax  # noqa: E402
import jax.numpy as jnp  # noqa: E402

jax.config.update("jax_enable_x64", True)
if os.environ.get("SP_JAX_CACHE_DIR"):
    jax.config.update("jax_compilation_cache_dir", os.environ["SP_JAX_CACHE_DIR"])
    jax.config.update("jax_persistent_cache_min_compile_time_secs", 1.0)

from .jax_fitter import fit_gauss_lm_batch, make_sky_coords, psf_template_flux_init  # noqa: E402
from .jax_metacal import SHEAR_STEP, make_batched_metacal_fn  # noqa: E402

TYPES = ("noshear", "1p", "1m", "2p", "2m")
EPOCH_BUCKETS = (1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 24, 32, 48, 64)
# Flag written for a type whose JAX fit did not converge (ngmix's MAXITER).
FIT_FAILED = 32
# The stock PSF observations' flat weight (ngmix.py PSF_NOISE).
PSF_NOISE = 1e-5
# Levenberg-Marquardt stopping rule. The fits run to a tight tolerance, so
# that a sheared fit warm-started from the noshear solution does not stop
# near it (a loose stop there biases the response low by ~1%); a fit still
# moving at the iteration cap is accepted if its last step met the stock
# fits' tolerance (ngmix DEFAULT_LM_PARS ftol and xtol).
LM_PARS = {"ftol": 1.0e-9, "xtol": 1.0e-9, "max_iter": 100,
           "accept_tol": 1.0e-5}


def obs_arrays(gal_obs_list):
    """One object's observations as arrays.

    Returns a dict of ``image``, ``weight``, ``noise``, ``psf`` (E, N, N),
    ``jac`` (E, 2, 2) as ``[[dudcol, dudrow], [dvdcol, dvdrow]]``, and the
    Jacobian origins as offsets from the stamp centre, ``offset`` (galaxy)
    and ``psf_offset`` (E, 2), each ``[row, col]``.
    """
    def cen_offset(jacobian, shape):
        row, col = jacobian.get_cen()
        return (row - (shape[0] - 1) / 2, col - (shape[1] - 1) / 2)

    return {
        "image": np.stack([o.image for o in gal_obs_list]),
        "weight": np.stack([o.weight for o in gal_obs_list]),
        "noise": np.stack([o.noise for o in gal_obs_list]),
        "psf": np.stack([o.psf.image for o in gal_obs_list]),
        "jac": np.stack([
            [[o.jacobian.dudcol, o.jacobian.dudrow],
             [o.jacobian.dvdcol, o.jacobian.dvdrow]]
            for o in gal_obs_list
        ]),
        "offset": np.array([
            cen_offset(o.jacobian, o.image.shape) for o in gal_obs_list
        ]),
        "psf_offset": np.array([
            cen_offset(o.psf.jacobian, o.psf.image.shape)
            for o in gal_obs_list
        ]),
    }


def _weighted_mean(x, w):
    """Mean of ``x`` (B, E, ...) over epochs with weights ``w`` (B, E)."""
    wsum = jnp.maximum(jnp.sum(w, axis=1), 1e-300)
    wx = w.reshape(w.shape + (1,) * (x.ndim - 2))
    return jnp.sum(x * wx, axis=1) / wsum.reshape(wsum.shape + (1,) * (x.ndim - 2))


def _fit_psf(psfs, jacs, psf_offsets, cen_sigma):
    """Gaussian fit to each original PSF stamp, as the stock PSF runner does."""
    B, E, N, _ = psfs.shape
    M = B * E
    ims = psfs.reshape(M, 1, N, N)
    vs, us, areas = make_sky_coords(
        N, jacs.reshape(M, 1, 2, 2), psf_offsets.reshape(M, 1, 2)
    )
    wts = jnp.full((M, 1, N, N), 1.0 / PSF_NOISE ** 2)
    z = jnp.zeros((M, 1))
    init = jnp.zeros((M, 6)).at[:, 4].set(0.25).at[:, 5].set(
        jnp.sum(ims, axis=(1, 2, 3))
    )
    res = fit_gauss_lm_batch(
        images=ims, weights=wts, vs=vs, us=us, areas=areas,
        psf_irr=z, psf_irc=z, psf_icc=z,
        band_ids=jnp.zeros((1,), dtype=jnp.int32), n_bands=1,
        init_pars=init, cen_sigma=jnp.repeat(cen_sigma, E), **LM_PARS,
    )
    return {k: res[k].reshape((B, E) + res[k].shape[1:])
            for k in ("g", "g_err", "T", "T_err", "flags")}


def _fit_gal(images, weights, vs, us, areas, psf_irr, cen_sigma, init):
    z = jnp.zeros_like(psf_irr)
    return fit_gauss_lm_batch(
        images=images, weights=weights, vs=vs, us=us, areas=areas,
        psf_irr=psf_irr, psf_irc=z, psf_icc=psf_irr,
        band_ids=jnp.zeros((images.shape[1],), dtype=jnp.int32), n_bands=1,
        init_pars=init, cen_sigma=cen_sigma, **LM_PARS,
    )


def _pipeline(mcal_fn, images, weights, noises, psfs, jacs, offsets,
              psf_offsets, cen_sigma):
    """Metacal and fits for one (B objects, E epochs) batch."""
    B, E, N, _ = images.shape
    epoch_w = jnp.sum(weights, axis=(2, 3))  # (B, E); 0 on padding epochs

    # Original PSF, weight-averaged over epochs by the galaxy weight.
    opsf = _fit_psf(psfs, jacs, psf_offsets, cen_sigma)
    ow = epoch_w * (opsf["flags"] == 0)

    # Metacal: (B, 5, E, N, N) images, (B, E, N, N) weights, (B, E) target sigma.
    mims, mwts, sig, _ = mcal_fn(images, noises, psfs, weights, jacs)
    psf_irr = sig * sig
    mw = jnp.sum(mwts, axis=(2, 3))

    vs, us, areas = make_sky_coords(N, jacs, offsets)
    init = jax.vmap(
        lambda im, wt, v, u, a, pr: psf_template_flux_init(
            im, wt, v, u, a, pr, jnp.zeros_like(pr), pr,
            jnp.zeros((E,), dtype=jnp.int32), 1,
        )
    )(mims[:, 0], mwts, vs, us, areas, psf_irr)
    init = jnp.zeros((B, 6)).at[:, 4].set(0.25).at[:, 5:].set(init)

    ns = _fit_gal(mims[:, 0], mwts, vs, us, areas, psf_irr, cen_sigma, init)
    # Retry failed noshear fits once from a larger size guess.
    retry = _fit_gal(mims[:, 0], mwts, vs, us, areas, psf_irr, cen_sigma,
                     init.at[:, 4].set(1.0))
    use_retry = (ns["flags"] != 0) & (retry["flags"] == 0)
    ns = jax.tree_util.tree_map(
        lambda a, b: jnp.where(
            use_retry.reshape((B,) + (1,) * (a.ndim - 1)), b, a), ns, retry)

    start = jnp.where((ns["flags"] == 0)[:, None], ns["pars"], init)
    rep = lambda x: jnp.broadcast_to(  # noqa: E731
        x[:, None], (B, 4) + x.shape[1:]).reshape((B * 4,) + x.shape[1:])
    sh = _fit_gal(
        mims[:, 1:].reshape((B * 4, E, N, N)), rep(mwts), rep(vs), rep(us),
        rep(areas), rep(psf_irr), rep(cen_sigma), rep(start),
    )

    def cat(key):
        a, b = ns[key], sh[key]
        return jnp.concatenate([a[:, None], b.reshape((B, 4) + b.shape[1:])], axis=1)

    out = {k: cat(k) for k in
           ("pars", "pars_cov", "s2n", "flags", "niter")}
    out.update({
        "T_psf_orig": _weighted_mean(opsf["T"], ow),
        "T_err_psf_orig": _weighted_mean(opsf["T_err"], ow),
        "g_psf_orig": _weighted_mean(opsf["g"], ow),
        "g_err_psf_orig": _weighted_mean(opsf["g_err"], ow),
        "n_psf_orig": jnp.sum(ow > 0, axis=1),
        "T_psf_reconv": _weighted_mean(2.0 * psf_irr, mw),
        "n_epoch": jnp.sum(mw > 0, axis=1),
    })
    return out


class JaxEngine:
    """Batched metacal + fits for many objects; one compiled program per
    epoch bucket.

    Parameters
    ----------
    metacal_noise : {"fusion", "fusion_full", "fixnoise"}
    metacal_psf : {"fitgauss"}
    batch_size : int
        Objects per device call (the last call of a bucket is padded).
    fp32_metacal : bool
        Run the metacal FFTs in single precision (fits stay in double).
    """

    def __init__(self, metacal_noise="fusion", metacal_psf="fitgauss",
                 batch_size=512, fp32_metacal=False):
        if metacal_psf not in ("fitgauss", "azgauss"):
            raise ValueError(
                f"the jax backend supports metacal_psf fitgauss or azgauss,"
                f" not {metacal_psf!r}"
            )
        self.mode = metacal_noise
        self.psf_mode = metacal_psf
        self.batch_size = batch_size
        self.fp32 = fp32_metacal
        self._fns = {}

    def _fn(self, n):
        if n not in self._fns:
            mcal = make_batched_metacal_fn(
                stamp_size=n, mode=self.mode, psf_mode=self.psf_mode,
                fp32=self.fp32, step=SHEAR_STEP,
            )
            self._fns[n] = jax.jit(partial(_pipeline, mcal))
        return self._fns[n]

    def run(self, objects, cen_sigmas):
        """Fit many objects.

        Parameters
        ----------
        objects : list of dict
            :func:`obs_arrays` of each object.
        cen_sigmas : sequence of float
            Each object's centroid-prior width (its pixel scale, arcsec).

        Returns
        -------
        list of dict
            Per object: ``resdict`` (type -> fit dict with the keys the stock
            fit results carry), ``reconv`` and ``orig`` (PSF dicts as
            ``average_multiepoch_psf`` / ``average_original_psf`` return).
        """
        results = [None] * len(objects)
        by_bucket = {}
        for i, o in enumerate(objects):
            n_e = len(o["image"])
            bucket = next(b for b in EPOCH_BUCKETS if b >= n_e)
            by_bucket.setdefault((bucket, o["image"].shape[-1]), []).append(i)
        for (n_e, n), idx in sorted(by_bucket.items()):
            for k in range(0, len(idx), self.batch_size):
                chunk = idx[k:k + self.batch_size]
                arrays = _pack([objects[i] for i in chunk], n_e,
                               self.batch_size)
                cs = np.ones(self.batch_size)
                cs[:len(chunk)] = [cen_sigmas[i] for i in chunk]
                out = jax.device_get(self._fn(n)(*arrays, cs))
                for j, i in enumerate(chunk):
                    results[i] = _unpack(out, j)
        return results


def _pack(objs, n_e, batch):
    """Stack objects into (batch, n_e, ...) arrays. Padding epochs repeat the
    first epoch with zero weight; padding objects are all-zero weight."""
    keys = ("image", "weight", "noise", "psf", "jac", "offset", "psf_offset")
    first = objs[0]
    arrays = {k: np.zeros((batch, n_e) + first[k].shape[1:]) for k in keys}
    for b in range(batch):
        o = objs[b] if b < len(objs) else first
        e = len(o["image"])
        for k in keys:
            arrays[k][b, :e] = o[k]
            arrays[k][b, e:] = o[k][0]
        arrays["weight"][b, e:] = 0.0
        if b >= len(objs):
            arrays["weight"][b] = 0.0
    return tuple(arrays[k] for k in keys)


def _unpack(out, j):
    resdict = {}
    for t, name in enumerate(TYPES):
        pars = out["pars"][j, t]
        cov = out["pars_cov"][j, t]
        flags = int(out["flags"][j, t]) * FIT_FAILED
        resdict[name] = {
            "flags": flags,
            "pars": pars,
            "pars_cov": cov,
            "g": pars[2:4],
            "g_cov": cov[2:4, 2:4],
            "T": pars[4],
            "T_err": np.sqrt(cov[4, 4]),
            "flux": pars[5],
            "flux_err": np.sqrt(cov[5, 5]),
            "s2n": out["s2n"][j, t],
            "nfev": int(out["niter"][j, t]),
        }
    reconv = {
        "g_psf": np.zeros(2),
        "g_psf_err": np.zeros(2),
        "T_psf": out["T_psf_reconv"][j],
        "T_psf_err": 0.0,
        "n_epoch": int(out["n_epoch"][j]),
    }
    orig = {
        "g_psf": out["g_psf_orig"][j],
        "g_psf_err": out["g_err_psf_orig"][j],
        "T_psf": out["T_psf_orig"][j],
        "T_psf_err": out["T_err_psf_orig"][j],
        "n_epoch": int(out["n_psf_orig"][j]),
    }
    return {"resdict": resdict, "reconv": reconv, "orig": orig}
