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
EPOCH_BUCKETS = (1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 24, 32, 48, 64, 96, 128)
# Flag written for a type whose fit did not converge (ngmix's MAXITER).
FIT_FAILED = 32
# Levenberg-Marquardt stopping rule of both fast engines (jax_backend,
# numba_metacal). The fits run to a tight tolerance, so that the response does
# not carry where each fit happened to stop; a fit still moving after max_iter
# steps is accepted if its last step met the stock fits' tolerance (ngmix
# DEFAULT_LM_PARS ftol and xtol).
# @sc [decision:shape_measurement.lm_max_iterations]
LM_PARS = {"ftol": 1.0e-9, "xtol": 1.0e-9, "max_iter": 100,
           "accept_tol": 1.0e-5}
# Shear applied to the four sheared metacalibrated images.
SHEAR_STEP = 0.01
# Floor of the PSF's transform P in metacalibration's division by it, in units
# of the PSF's flux: 1 / P becomes conj(P) / (|P|^2 + floor^2). Where P passes
# near zero the division multiplies the noise, by a different factor on each
# sheared image, and the FusionFilter cannot make the five images equally
# noisy. This floor changes the shear response of a 0.2-arcsec galaxy by 3e-5.
DECONV_FLOOR = 1.0e-3


def shear_matrices(step=SHEAR_STEP):
    """``(5, 2, 2)`` reduced-shear matrices in ``TYPES`` order."""
    shears = [(0.0, 0.0), (step, 0.0), (-step, 0.0), (0.0, step), (0.0, -step)]
    mats = np.empty((5, 2, 2), dtype=np.float64)
    for i, (g1, g2) in enumerate(shears):
        fac = 1.0 / np.sqrt(1.0 - g1 * g1 - g2 * g2)
        mats[i] = fac * np.array([[1.0 + g1, g2], [g2, 1.0 - g1]])
    return mats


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


def lanes(batch_size, n):
    """Objects per device call for stamps of ``n`` pixels: ``batch_size``
    counts 51-pixel stamps, and larger ones take memory with their area."""
    return max(1, min(batch_size, batch_size * 51**2 // n**2))


def row_arrays(image, weight, jac, offset, psf_irr):
    """One row of per-image detection as arrays, for the ``fit_rows`` program.

    ``image`` and ``weight`` (E, N, N) are one metacalibrated image of an
    object and its weight with the row's neighbour mask at zero; ``jac``
    (E, 2, 2) as :func:`obs_arrays`; ``offset`` (E, 2) the row's centre on
    each epoch's stamp, ``[row, col]`` from the stamp centre; ``psf_irr``
    (E,) the reconvolution PSF's sigma squared [arcsec^2].
    """
    return {"image": image, "weight": weight, "jac": jac, "offset": offset,
            "psf_irr": psf_irr}


def pack(objs, n_e, batch):
    """Stack objects into ``{key: (batch, n_e, ...)}`` arrays, keys in the
    order of the first object's."""
    first = objs[0]
    arrays = {k: np.zeros((batch, n_e) + first[k].shape[1:]) for k in first}
    for b in range(batch):
        o = objs[b] if b < len(objs) else first
        e = len(o["image"])
        for k in first:
            arrays[k][b, :e] = o[k]
            arrays[k][b, e:] = o[k][0]
        arrays["weight"][b, e:] = 0.0
        if b >= len(objs):
            arrays["weight"][b] = 0.0
    return arrays


def unpack(out, j):
    """Object ``j`` of an engine result, as the stock fit's dicts."""
    resdict = {name: fit_one(out, j, t) for t, name in enumerate(TYPES)}
    return dict(psf_dicts(out, j), resdict=resdict)


def psf_dicts(out, j):
    """``reconv`` and ``orig``: object ``j``'s PSF dicts as the stock path's."""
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
    return {"reconv": reconv, "orig": orig}


def fit_one(out, j, t=None):
    """The stock fit's dict of lane ``j`` (and type ``t``) of a fit output.

    A fit that did not converge has ``flags`` and ``nfev`` and no values, as
    ``numba_metacal.fit_gauss`` returns it.
    """
    ix = (j,) if t is None else (j, t)
    nfev = int(out["niter"][ix])
    if out["flags"][ix]:
        return {"flags": FIT_FAILED, "nfev": nfev}
    pars = out["pars"][ix]
    cov = out["pars_cov"][ix]
    return {
        "flags": 0,
        "pars": pars,
        "pars_cov": cov,
        "g": pars[2:4],
        "g_cov": cov[2:4, 2:4],
        "T": pars[4],
        "T_err": np.sqrt(cov[4, 4]),
        "flux": pars[5],
        "flux_err": np.sqrt(cov[5, 5]),
        "s2n": out["s2n"][ix],
        "nfev": nfev,
    }


def split(out, j, program="pipeline"):
    """Object ``j`` of a JAX program's output.

    ``pipeline``: :func:`unpack`. ``fit_rows``: :func:`fit_one`.
    ``metacal``: ``{key: value of object j}``.
    """
    if program == "pipeline":
        return unpack(out, j)
    if program == "fit_rows":
        return fit_one(out, j)
    return {k: v[j] for k, v in out.items()}


def fit_remote(client, objects, cen_sigmas, program="pipeline"):
    """:meth:`JaxEngine.run` through a :class:`.gpu_server.ServerClient`."""
    groups = {(program,) + key: idx for key, idx in buckets(objects).items()}
    # Stream one packed bucket at a time so feeder RSS holds only one bucket's arrays
    stream = (
        (
            key,
            (
                pack([objects[i] for i in idx], key[1], len(idx)),
                np.asarray([cen_sigmas[i] for i in idx], dtype=float),
            ),
        )
        for key, idx in groups.items()
    )
    out = client.run(stream)
    results = [None] * len(objects)
    for key, idx in groups.items():
        for j, i in enumerate(idx):
            results[i] = split(out[key], j, program)
    return results
