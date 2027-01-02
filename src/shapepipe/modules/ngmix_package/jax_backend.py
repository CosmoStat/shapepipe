"""JAX BACKEND.

Batched metacalibration and Gaussian fitting on the GPU, for the ngmix
runner's ``NGMIX_BACKEND = jax``.

The ngmix runner builds every object's observations (stamps, weights, defect
fill, noise image, Jacobians, PSF stamp; see
:func:`shapepipe.modules.ngmix_package.ngmix.build_observations`). This module
takes those observations for many objects at once, runs metacalibration
(FusionFilter, ``fitgauss`` target) and the multi-epoch Gaussian fits as JAX
programs, and returns per-object results matching :mod:`.numba_metacal`.

What differs from the stock fit, by construction:

* The metacal reconvolution PSF is the analytic round Gaussian the target
  defines; the stock path fits a Gaussian to a noisy rendering of it. Its
  ellipticity is written as 0 and its errors as 0.
* Each galaxy fit, sheared or not, starts from a deterministic guess made from
  its own image (PSF-template flux, ``T = 0.25``, round, centred), and runs
  Levenberg-Marquardt to a tight tolerance (``LM_PARS``); the stock fit starts from a random draw of the prior and
  stops at ngmix's looser tolerance. Objects whose fit fails are refit once
  from a larger size guess.

Objects are grouped by epoch count into buckets (padding epochs carry zero
weight, see :mod:`.batches`) and by a fixed batch size, so a process compiles
a handful of programs. With ``SP_NGMIX_SERVER`` set, the ngmix processes send
their buckets to one :mod:`.gpu_server` per GPU instead, which holds the
compiled programs for the whole job.

@sc [decision:shape_measurement.metacal_engine,scope:file]
"""

import os
from functools import partial

import numpy as np

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

import jax  # noqa: E402
import jax.numpy as jnp  # noqa: E402

from shapepipe.utilities import jax_cache  # noqa: E402

jax.config.update("jax_enable_x64", True)
jax.config.update("jax_default_matmul_precision", "highest")
jax_cache.use()

from .aperture import MIN_LEFT as AP_MIN_LEFT, MIN_VARIANCE as AP_MIN_VARIANCE, SIGMA as AP_SIGMA  # noqa: E402
from .batches import (  # noqa: E402
    INIT_T,
    LM_PARS,
    PSF_NOISE,
    RETRY_T,
    buckets,
    lanes,
    pack,
    split,
)
from .jax_fitter import fit_gauss_lm_batch, make_sky_coords, psf_template_flux_init  # noqa: E402
from .jax_metacal import SHEAR_STEP, make_batched_metacal_fn  # noqa: E402


def _fit_psf(psfs, jacs, psf_offsets, cen_sigma, active_mask=None):
    """Gaussian fit to each original PSF stamp, as the stock PSF runner does."""
    B, E, N, _ = psfs.shape
    M = B * E
    ims = psfs.reshape(M, 1, N, N)
    vs, us, areas = make_sky_coords(
        N, jacs.reshape(M, 1, 2, 2), psf_offsets.reshape(M, 1, 2)
    )
    wts = jnp.full((M, 1, N, N), 1.0 / PSF_NOISE ** 2)
    z = jnp.zeros((M, 1))
    init = jnp.zeros((M, 6)).at[:, 4].set(INIT_T).at[:, 5].set(
        jnp.sum(ims, axis=(1, 2, 3))
    )
    res = fit_gauss_lm_batch(
        images=ims, weights=wts, vs=vs, us=us, areas=areas,
        psf_irr=z, psf_irc=z, psf_icc=z,
        band_ids=jnp.zeros((1,), dtype=jnp.int32), n_bands=1,
        init_pars=init, cen_sigma=jnp.repeat(cen_sigma, E),
        active_mask=active_mask,
        **LM_PARS,
    )
    return {k: res[k].reshape((B, E) + res[k].shape[1:])
            for k in ("g", "g_err", "T", "T_err", "flags")}


def _fit_gal(images, weights, vs, us, areas, psf_irr, band_ids, n_bands,
             cen_sigma, init, active_mask=None):
    z = jnp.zeros_like(psf_irr)
    return fit_gauss_lm_batch(
        images=images, weights=weights, vs=vs, us=us, areas=areas,
        psf_irr=psf_irr, psf_irc=z, psf_icc=psf_irr,
        band_ids=band_ids, n_bands=n_bands,
        init_pars=init, cen_sigma=cen_sigma, active_mask=active_mask,
        **LM_PARS,
    )


def _psf_epoch_arrays(opsf, epoch_w, psf_irr, mw, psf_ok):
    """Per-epoch original and reconvolution PSF arrays for shared epoch averaging."""
    return {
        "psf_orig_g": opsf["g"],
        "psf_orig_g_err": opsf["g_err"],
        "psf_orig_T": opsf["T"],
        "psf_orig_T_err": opsf["T_err"],
        "psf_orig_flags": opsf["flags"],
        "psf_orig_w": epoch_w,
        "psf_reconv_T": 2.0 * psf_irr,
        "psf_reconv_w": mw,
        "psf_ok": psf_ok,
    }


def _pipeline(mcal_fn, n_bands, images, weights, noises, psfs, jacs,
              offsets, psf_offsets, band_ids, cen_sigma):
    """Metacal and fits for one (B objects, E epochs, n_bands) batch."""
    B, E, N, _ = images.shape
    epoch_w = jnp.sum(weights, axis=(2, 3))  # (B, E); 0 on padding epochs

    opsf = _fit_psf(psfs, jacs, psf_offsets, cen_sigma,
                    active_mask=(epoch_w.reshape(B * E) > 0))

    # Metacal: (B, 5, E, N, N) images, (B, E, N, N) weights, (B, E) target sigma.
    mims, mwts, sig, _, psf_ok = mcal_fn(images, noises, psfs, weights, jacs)
    psf_irr = sig * sig
    mw = jnp.sum(mwts, axis=(2, 3))

    vs, us, areas = make_sky_coords(N, jacs, offsets)
    # The five images are fitted alike, each from its own start.
    rep = lambda x: jnp.broadcast_to(  # noqa: E731
        x[:, None], (B, 5) + x.shape[1:]).reshape((B * 5,) + x.shape[1:])
    fits = _fit_cold(
        mims.reshape((B * 5, E, N, N)), rep(mwts), rep(vs), rep(us),
        rep(areas), rep(psf_irr), rep(band_ids), n_bands, rep(cen_sigma),
    )

    out = {k: fits[k].reshape((B, 5) + fits[k].shape[1:]) for k in
           ("pars", "pars_cov", "s2n", "s2n_band", "flags", "niter")}
    out.update(_psf_epoch_arrays(opsf, epoch_w, psf_irr, mw, psf_ok))
    return out


def _metacal_program(mcal_fn, n_bands, images, weights, noises, psfs,
                     jacs, offsets, psf_offsets, band_ids, cen_sigma):
    """Per-image detection: metacal of a (B, E) batch of stamps.

    Returns the metacalibrated images (B, 5, E, N, N), their weights
    (B, E, N, N), reconvolution sigmas and per-epoch PSF arrays.
    """
    B, E = images.shape[:2]
    epoch_w = jnp.sum(weights, axis=(2, 3))
    opsf = _fit_psf(psfs, jacs, psf_offsets, cen_sigma,
                    active_mask=(epoch_w.reshape(B * E) > 0))
    mims, mwts, sig, _, psf_ok = mcal_fn(images, noises, psfs, weights, jacs)
    out = {"images": mims, "weights": mwts, "sigma": sig}
    out.update(_psf_epoch_arrays(opsf, epoch_w, sig * sig,
                                 jnp.sum(mwts, axis=(2, 3)), psf_ok))
    return out


def _patches_program(mcal_fn, n_bands, images, weights, noises, psfs,
                     jacs, offsets, psf_offsets, band_ids, cen_sigma):
    """Metacal of the patches per-image detection searches: the
    images (B, 5, E, N, N), and the reconvolution sigmas, noise variance
    factors (B, E), PSF validity flags (B, E) and filtered-noise tables
    (B, E, S) the decisions need."""
    mims, _, sig, nvf, psf_ok, tables = mcal_fn(images, noises, psfs, weights, jacs)
    return {"images": mims, "sigma": sig, "nvf": nvf, "psf_ok": psf_ok, "tables": tables}


def _aperture_fluxes_single(image, weight, vs, us, areas, psf_irr, band, pars, cov, flags, n_bands):
    """Exact float64 JAX port of :func:`.aperture.fluxes`, fused into ``_fit_rows_program``."""
    image = image.astype(jnp.float64)
    weight = weight.astype(jnp.float64)
    s2 = AP_SIGMA * AP_SIGMA
    s_w_raw = s2 - psf_irr
    sampled = s_w_raw > AP_MIN_VARIANCE
    s_w = jnp.where(sampled, s_w_raw, 1.0)

    dv = vs - pars[0]
    du = us - pars[1]
    ap_w = jnp.where(
        sampled[:, None, None],
        (s2 / s_w[:, None, None]) * jnp.exp(
            -0.5 * jnp.clip((dv * dv + du * du) / s_w[:, None, None], 0.0, 200.0)
        ),
        0.0,
    )

    g1, g2, T = pars[2], pars[3], pars[4]
    den = 1.0 + jnp.minimum(g1 * g1 + g2 * g2, 0.999)
    e1, e2 = 2.0 * g1 / den, 2.0 * g2 / den
    c_vv = 0.5 * T * (1.0 - e1) + psf_irr
    c_uu = 0.5 * T * (1.0 + e1) + psf_irr
    c_vu = 0.5 * T * e2
    det = c_vv * c_uu - c_vu * c_vu
    det_safe = jnp.maximum(det, 1e-30)
    norm = pars[5 + band] * areas / (2.0 * jnp.pi)
    quad = (
        c_uu[:, None, None] * dv * dv
        - 2.0 * c_vu * dv * du
        + c_vv[:, None, None] * du * du
    ) / det_safe[:, None, None]
    model = (norm / jnp.sqrt(det_safe))[:, None, None] * jnp.exp(
        -0.5 * jnp.clip(quad, -100.0, 200.0)
    )

    seen = weight > 0.0
    flux_e = jnp.sum(ap_w * jnp.where(seen, image, model), axis=(1, 2))
    var_e = jnp.sum(
        jnp.where(seen, (ap_w * ap_w) / jnp.where(seen, weight, 1.0), 0.0),
        axis=(1, 2),
    )
    left_e = (
        jnp.sum((ap_w * ap_w) * seen, axis=(1, 2))
        * areas * s_w / (jnp.pi * s2 * s2)
    )

    # Centre-bias correction: 1 - tr(A C) with A = (Sigma(max(T, 0)) + SIGMA^2 I)^-1.
    T_pos = jnp.maximum(T, 0.0)
    m_vv = 0.5 * T_pos * (1.0 - e1) + s2
    m_uu = 0.5 * T_pos * (1.0 + e1) + s2
    m_vu = 0.5 * T_pos * e2
    mdet = jnp.maximum(m_vv * m_uu - m_vu * m_vu, 1e-30)
    tr_ac = (m_uu * cov[0, 0] - 2.0 * m_vu * cov[0, 1] + m_vv * cov[1, 1]) / mdet
    scale = 1.0 - tr_ac

    keep = sampled & (left_e > AP_MIN_LEFT)
    ok_fit = flags == 0
    out_f, out_e = [], []
    for b in range(n_bands):
        eb = keep & (band == b)
        w_raw = jnp.where(eb, left_e / jnp.where(eb, var_e, 1.0), 0.0)
        w_sum = jnp.sum(w_raw)
        has = jnp.any(eb) & (w_sum > 0.0) & ok_fit
        w = jnp.where(has, w_raw / jnp.where(has, w_sum, 1.0), 0.0)
        f_b = jnp.where(has, scale * jnp.sum(w * flux_e), jnp.nan)
        e_b = jnp.where(
            has,
            scale * jnp.sqrt(jnp.sum(w * w * var_e))
            / jnp.where(has, jnp.sum(w * left_e), 1.0),
            jnp.nan,
        )
        out_f.append(f_b)
        out_e.append(e_b)
    return jnp.stack(out_f), jnp.stack(out_e)


def _fit_rows_program(n_bands, images, weights, masks, jac, offset, psf_irr,
                      band_ids, cen_sigma):
    """Per-image detection: cold fits of (R, E) rows with fused aperture fluxes.

    Each row is one image of one object with its own Jacobian origins
    (the detected centre on each epoch), unmasked epoch weights, and
    bilinearly resampled neighbour mask in ``[0, 1]``. Fits use soft
    weights ``weights * (1 - masks)``; aperture photometry uses full weight
    where ``masks < 0.5`` and zero elsewhere.
    """
    fit_weights = weights * (1.0 - masks)
    ap_weights = jnp.where(masks < 0.5, weights, 0.0)
    vs, us, areas = make_sky_coords(images.shape[-1], jac, offset)
    res = _fit_cold(
        images, fit_weights, vs, us, areas, psf_irr, band_ids, n_bands, cen_sigma,
    )
    flux_ap, flux_ap_err = jax.vmap(
        lambda im, wt, v, u, a, pr, bid, p, c, f: _aperture_fluxes_single(
            im, wt, v, u, a, pr, bid, p, c, f, n_bands
        )
    )(
        images, ap_weights, vs, us, areas, psf_irr, band_ids,
        res["pars"], res["pars_cov"], res["flags"],
    )
    out = {k: res[k] for k in ("pars", "pars_cov", "s2n", "s2n_band", "flags", "niter")}
    out["flux_ap"] = flux_ap
    out["flux_ap_err"] = flux_ap_err
    return out


def _fit_cold(images, weights, vs, us, areas, psf_irr, band_ids, n_bands,
              cen_sigma):
    """Fits of (M, E) stamps from the PSF-template flux, ``T = INIT_T``, round
    and centred, refit once from ``T = RETRY_T`` where they fail.
    """
    M = images.shape[0]
    init_flux = jax.vmap(
        lambda im, wt, v, u, a, pr, bid: psf_template_flux_init(
            im, wt, v, u, a, pr, jnp.zeros_like(pr), pr, bid, n_bands,
        )
    )(images, weights, vs, us, areas, psf_irr, band_ids)
    init = jnp.zeros((M, 5 + n_bands)).at[:, 4].set(INIT_T).at[:, 5:].set(init_flux)

    res = _fit_gal(
        images, weights, vs, us, areas, psf_irr, band_ids, n_bands, cen_sigma, init,
    )
    # Retry only failed real fits (padding lanes have zero weight and must not trigger retry).
    failed = (res["flags"] != 0) & (jnp.sum(weights, axis=(1, 2, 3)) > 0)
    retry_init = init.at[:, 4].set(RETRY_T)

    def _run_retry(_):
        def _full_retry(_):
            retry = _fit_gal(
                images, weights, vs, us, areas, psf_irr, band_ids, n_bands,
                cen_sigma, retry_init, active_mask=failed,
            )
            use_retry = failed & (retry["flags"] == 0)
            return jax.tree_util.tree_map(
                lambda a, b: jnp.where(
                    use_retry.reshape((M,) + (1,) * (a.ndim - 1)), b, a), res, retry)

        if M >= 64:
            K = max(M // 16, 16)

            def _compact_retry(_):
                n_fail = jnp.sum(failed)
                idx = jnp.nonzero(failed, size=K, fill_value=0)[0]
                slot_ok = jnp.arange(K) < n_fail
                retry = _fit_gal(
                    images[idx], weights[idx], vs[idx], us[idx], areas[idx],
                    psf_irr[idx], band_ids[idx], n_bands, cen_sigma[idx],
                    retry_init[idx], active_mask=slot_ok,
                )
                use_sub = slot_ok & (retry["flags"] == 0)
                sc_idx = jnp.where(use_sub, idx, M)
                return jax.tree_util.tree_map(
                    lambda a, b: a.at[sc_idx].set(b, mode="drop"), res, retry)

            return jax.lax.cond(jnp.sum(failed) <= K, _compact_retry, _full_retry, None)
        return _full_retry(None)

    return jax.lax.cond(jnp.any(failed), _run_retry, lambda _: res, None)


class JaxEngine:
    """Batched FusionFilter + fitgauss metacal and fits; one compiled program
    per epoch bucket.

    Parameters
    ----------
    batch_size : int
        51-pixel stamps per device call (:func:`.batches.lanes`; the last
        call of a bucket is padded).
    """

    def __init__(self, batch_size=512):
        self.batch_size = batch_size
        self._fns = {}

    def _fn(self, n, program="pipeline", n_bands=1):
        """The compiled ``program`` (one of ``PROGRAMS``) for stamps of ``n``."""
        key = (program, n, n_bands)
        if key not in self._fns:
            if program == "fit_rows":
                fn = partial(_fit_rows_program, n_bands)
            else:
                mcal = make_batched_metacal_fn(
                    stamp_size=n, fp32=True, step=SHEAR_STEP,
                    noise_table=program == "patches",
                )
                fn = partial(PROGRAMS[program], mcal, n_bands)
            self._fns[key] = jax.jit(fn)
        return self._fns[key]

    def run(self, objects, cen_sigmas, program="pipeline"):
        """Run ``program`` on many objects.

        Parameters
        ----------
        objects : list of dict
            Each object's arrays: :func:`.batches.obs_arrays` for
            ``pipeline``, ``patches`` and ``metacal``,
            :func:`.batches.row_arrays` for ``fit_rows``.
        cen_sigmas : sequence of float
            Each object's centroid-prior width (its pixel scale, arcsec).
        program : {"pipeline", "patches", "metacal", "fit_rows"}
            ``pipeline``: metacal and fits on the tile's rows. The others are
            per-image detection's: ``patches`` metacalibrates the patches the
            host searches, ``metacal`` the stamps of what it finds, and
            ``fit_rows`` fits every row on its stamp.

        Returns
        -------
        list of dict
            Per object, :func:`.batches.split` of the program's output.
        """
        by_bands = program in ("pipeline", "fit_rows")
        results = [None] * len(objects)
        for key, idx in sorted(buckets(objects, by_bands=by_bands).items()):
            if by_bands:
                n_e, n, n_bands = key
            else:
                n_e, n = key
                n_bands = 1
            batch = lanes(self.batch_size, n)
            for k in range(0, len(idx), batch):
                chunk = idx[k:k + batch]
                arrays = pack([objects[i] for i in chunk], n_e, batch)
                cs = np.ones(batch)
                cs[:len(chunk)] = [cen_sigmas[i] for i in chunk]
                out = jax.device_get(self._fn(n, program, n_bands)(*arrays.values(), cs))
                for j, i in enumerate(chunk):
                    results[i] = split(out, j, program)
        return results


PROGRAMS = {
    "pipeline": _pipeline,
    "metacal": _metacal_program,
    "patches": _patches_program,
    "fit_rows": _fit_rows_program,
}
