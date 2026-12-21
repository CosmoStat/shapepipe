"""BATCHES.

Objects' observations as fixed-shape arrays for the JAX engine, and its
results back as the per-object dicts the stock fit produces. Free of JAX, so
that ngmix processes feeding a :mod:`.gpu_server` never load it.

An object is the dict :func:`obs_arrays` returns. Objects are grouped by
stamp size and by epoch count rounded up to an ``EPOCH_BUCKETS`` entry
(:func:`buckets`), so the engine compiles one program per group; within a
group, padding epochs repeat the object's first epoch with zero weight, and
padding objects repeat the first object with zero weight (:func:`pack`).
"""

import numpy as np

TYPES = ("noshear", "1p", "1m", "2p", "2m")
EPOCH_BUCKETS = (1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 24, 32, 48, 64)
KEYS = ("image", "weight", "noise", "psf", "jac", "offset", "psf_offset")
# Flag written for a type whose fit did not converge (ngmix's MAXITER).
FIT_FAILED = 32
# Levenberg-Marquardt stopping rule of both fast engines (jax_backend,
# numba_metacal). The fits run to a tight tolerance, so that a sheared fit
# warm-started from the noshear solution does not stop near it (a loose stop
# there biases the response low by ~1%); a fit still moving after max_iter
# steps is accepted if its last step met the stock fits' tolerance (ngmix
# DEFAULT_LM_PARS ftol and xtol).
# @sc [decision:shape_measurement.lm_max_iterations]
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


def buckets(objects):
    """{(epoch bucket, stamp size): [indices into objects]}."""
    out = {}
    for i, o in enumerate(objects):
        n_e = next(b for b in EPOCH_BUCKETS if b >= len(o["image"]))
        out.setdefault((n_e, o["image"].shape[-1]), []).append(i)
    return out


def pack(objs, n_e, batch):
    """Stack objects into ``{key: (batch, n_e, ...)}`` arrays."""
    first = objs[0]
    arrays = {k: np.zeros((batch, n_e) + first[k].shape[1:]) for k in KEYS}
    for b in range(batch):
        o = objs[b] if b < len(objs) else first
        e = len(o["image"])
        for k in KEYS:
            arrays[k][b, :e] = o[k]
            arrays[k][b, e:] = o[k][0]
        arrays["weight"][b, e:] = 0.0
        if b >= len(objs):
            arrays["weight"][b] = 0.0
    return arrays


def unpack(out, j):
    """Object ``j`` of an engine result, as the stock fit's dicts."""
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


def fit_remote(client, objects, cen_sigmas):
    """:meth:`JaxEngine.run` through a :class:`.gpu_server.ServerClient`."""
    groups = buckets(objects)
    # Stream one packed bucket at a time so feeder RSS holds only one bucket's arrays
    stream = (
        (
            key,
            (
                pack([objects[i] for i in idx], key[0], len(idx)),
                np.asarray([cen_sigmas[i] for i in idx], dtype=float),
            ),
        )
        for key, idx in groups.items()
    )
    out = client.run(stream)
    results = [None] * len(objects)
    for key, idx in groups.items():
        for j, i in enumerate(idx):
            results[i] = unpack(out[key], j)
    return results
