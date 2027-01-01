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
EPOCH_BUCKETS = (2, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128)
# Flag written for a type whose fit did not converge (ngmix's MAXITER).
FIT_FAILED = 32
# Flat weight noise for PSF observations (weight = 1 / PSF_NOISE**2).
# @sc [decision:shape_measurement.psf_likelihood_noise]
PSF_NOISE = 1e-5
# galsim.InterpolatedImage(x_interpolant='lanczos15') maxk, in pixel units.
LANCZOS15_KRANGE_PIX = 12.683997213225977
# Adaptive-moment PSF target parameters (fitgauss).
PSF_DILATION_MAX = 1.1
ADMOM_MAXITER = 100
ADMOM_ETOL = 1e-5
ADMOM_TTOL = 1e-5
# A PSF narrower than about 2 pixels (FWHM, pixel included) has no adaptive
# moments: the weight shrinks onto one pixel. A stamp without moments that has
# more than SHARP_PSF_SHARE of its light in its middle 3 x 3 pixels is such a
# PSF, and its target is this wide [arcsec] before the dilation by the shear
# step, a little wider than any PSF that fails.
SHARP_PSF_SIGMA = 0.17
SHARP_PSF_SHARE = 0.5
# A fit's parameters are valid while |g| < G_MAX and every epoch's convolved
# covariance is positive definite (det and trace above DET_MIN).
G_MAX = 0.998
DET_MIN = 1.0e-12
# Cold-start and retry rules of both fast engines: round, centred, T = INIT_T,
# PSF-template flux clipped to [FLUX_INIT_MIN, FLUX_INIT_MAX], retried once
# from T = RETRY_T when the first fit fails.
INIT_T = 0.25
RETRY_T = 1.0
FLUX_INIT_MIN = 1.0
FLUX_INIT_MAX = 1.0e8
# Galaxy fit priors shared by get_prior and both fast engines.
# @sc [decision:shape_measurement.fit_priors]
PRIOR_PARS = {
    "g_sigma": 0.4,
    "T_min": -1.0,
    "T_max": 1.0e3,
    "F_min": -100.0,
    "F_max": 1.0e9,
}
# Levenberg-Marquardt stopping rule of both fast engines (jax_backend,
# numba_metacal). The fits run to a tight tolerance, so that the response does
# not carry where each fit happened to stop; a fit still moving after max_iter
# steps is accepted if its last step met the stock fits' tolerance (ngmix
# DEFAULT_LM_PARS ftol and xtol).
# @sc [decision:shape_measurement.lm_max_iterations]
LM_PARS = {"ftol": 1.0e-9, "xtol": 1.0e-9, "max_iter": 100,
           "accept_tol": 1.0e-5}
# Levenberg-Marquardt damping, regularization and exhaustion rules shared by
# both fast engines.
LM_STEP_PARS = {
    "init_lam": 1.0e-3,
    "lam_down": 0.3,
    "lam_up": 5.0,
    "lam_min": 1.0e-10,
    "lam_max": 1.0e10,
    "lam_exhausted": 1.0e9,
    "grad_tol": 1.0e-2,
    "diag_floor": 1.0e-6,
    "diag_reg": 1.0e-12,
    "cov_reg": 1.0e-15,
}
# The Subaru coadds that can join the r epochs in a fit, in the order their
# stamps follow the epochs'.
HSC_BANDS = ("z", "g")
# Per-epoch PSF arrays returned by the JAX engine for shared epoch averaging.
PSF_EPOCH_KEYS = (
    "psf_orig_g",
    "psf_orig_g_err",
    "psf_orig_T",
    "psf_orig_T_err",
    "psf_orig_flags",
    "psf_orig_w",
    "psf_reconv_T",
    "psf_reconv_w",
    "psf_ok",
)
# Shear applied to the four sheared metacalibrated images.
# @sc [decision:shape_measurement.metacal_scheme]
SHEAR_STEP = 0.01
# Floor of the PSF's transform P in metacalibration's division by it, in units
# of the PSF's flux: 1 / P becomes conj(P) / (|P|^2 + floor^2). Where P passes
# near zero the division multiplies the noise, by a different factor on each
# sheared image, and the FusionFilter cannot make the five images equally
# noisy. This floor changes the shear response of a 0.2-arcsec galaxy by 3e-5.
DECONV_FLOOR = 1.0e-3


def good_fft_size(n):
    """GalSim's good FFT size: the smallest 2^a or 3 * 2^a >= n."""
    best = 1
    while best < n:
        best *= 2
    v = 3
    while v < n:
        v *= 2
    return min(best, v)


def default_pad_and_npix(dim):
    """(k-table size, output FFT size) for a ``dim`` stamp.

    GalSim's, up to 64 pixels. A patch's output FFT is 1.5 times the patch:
    in its cell the images are those of GalSim's size to 2e-3 of the pixel
    noise.
    """
    npad = good_fft_size(4 * dim)
    npix = max(128, good_fft_size(3 * dim // 2)) if dim > 64 else 128
    return npad, npix


def start_pars(flux, T=INIT_T):
    """Fit start: centred, round, size ``T``, the given flux of each band."""
    return np.append([0.0, 0.0, 0.0, 0.0, T], flux)


def prior_bounds(prior):
    """Extract ``(cen_sigma, g_sigma, T_min, T_max, F_min, F_max)`` from an
    ngmix ``PriorSimpleSep``."""
    return (
        prior.cen_prior.sigma1,
        prior.g_prior.sigma,
        prior.T_prior.minval,
        prior.T_prior.maxval,
        prior.F_priors[0].minval,
        prior.F_priors[0].maxval,
    )


def assemble_fit_result(pars, cov, s2n, flags, nfev, s2n_band=None):
    """Assemble an ngmix-style fit result dict from solver outputs.

    Shared by both fast engines so catalogue keys and failure handling match.
    """
    nfev = int(nfev)
    if flags != 0:
        return {"flags": FIT_FAILED, "nfev": nfev}
    pars = np.asarray(pars, dtype=np.float64)
    cov = np.asarray(cov, dtype=np.float64)
    err = np.sqrt(np.diag(cov))
    res = {
        "flags": 0,
        "nfev": nfev,
        "pars": pars,
        "pars_cov": cov,
        "g": pars[2:4].copy(),
        "g_cov": cov[2:4, 2:4].copy(),
        "g_err": err[2:4].copy(),
        "T": float(pars[4]),
        "T_err": float(err[4]),
        "flux": float(pars[5]),
        "flux_err": float(err[5]),
        "s2n": float(s2n),
    }
    if len(pars) > 6:
        res["flux"] = pars[5:].copy()
        res["flux_err"] = err[5:].copy()
        if s2n_band is not None:
            res["s2n_band"] = np.asarray(s2n_band, dtype=np.float64)
    return res


def tag_band_result(res, bands):
    """Name the bands of a fit of r and the Subaru ``bands``.

    ``hsc_<band>`` says whether the fit had that band. ``flux`` and ``s2n_r``
    are r's, ``flux_<band>`` and ``s2n_<band>`` each Subaru band's, and ``s2n``
    stays that of all of them.
    """
    for band in HSC_BANDS:
        res[f"hsc_{band}"] = int(band in bands)
    if bands and "flux" in res:
        s2n, flux, err = (res.pop(k) for k in ("s2n_band", "flux", "flux_err"))
        res.update(s2n_r=float(s2n[0]), flux=float(flux[0]), flux_err=float(err[0]))
        for k, band in enumerate(bands, start=1):
            res[f"s2n_{band}"] = float(s2n[k])
            res[f"flux_{band}"] = float(flux[k])
            res[f"flux_err_{band}"] = float(err[k])
    return res


def epoch_bands(n_epoch, n_hsc):
    """``(n_epoch,)`` int32 band of each epoch: 0 for r, then one for each of
    the ``n_hsc`` Subaru stamps that end the list."""
    return np.maximum(np.arange(n_epoch, dtype=np.int32) - (n_epoch - n_hsc) + 1, 0)


def psf_epoch_fits(out, n_e):
    """Convert per-epoch PSF arrays from the JAX engine into
    ``(reconv_fits, orig_fits)`` lists for :func:`ngmix.split_hsc_psf`."""
    from ngmix.gexceptions import BootPSFFailure

    if not np.all(out["psf_ok"][:n_e]):
        raise BootPSFFailure("adaptive moments failed on the PSF stamp")
    reconv_fits = [
        (
            {
                "flags": 0,
                "g": np.zeros(2),
                "g_err": np.zeros(2),
                "T": float(out["psf_reconv_T"][e]),
                "T_err": 0.0,
            },
            float(out["psf_reconv_w"][e]),
        )
        for e in range(n_e)
    ]
    orig_fits = [
        (
            {
                "flags": int(out["psf_orig_flags"][e]),
                "g": np.asarray(out["psf_orig_g"][e], dtype=float),
                "g_err": np.asarray(out["psf_orig_g_err"][e], dtype=float),
                "T": float(out["psf_orig_T"][e]),
                "T_err": float(out["psf_orig_T_err"][e]),
            },
            float(out["psf_orig_w"][e]),
        )
        for e in range(n_e)
    ]
    return reconv_fits, orig_fits


def shear_matrices(step=SHEAR_STEP):
    """``(5, 2, 2)`` reduced-shear matrices in ``TYPES`` order."""
    shears = [(0.0, 0.0), (step, 0.0), (-step, 0.0), (0.0, step), (0.0, -step)]
    mats = np.empty((5, 2, 2), dtype=np.float64)
    for i, (g1, g2) in enumerate(shears):
        fac = 1.0 / np.sqrt(1.0 - g1 * g1 - g2 * g2)
        mats[i] = fac * np.array([[1.0 + g1, g2], [g2, 1.0 - g1]])
    return mats


def obs_arrays(gal_obs_list, n_hsc=0):
    """One object's observations as arrays.

    Returns a dict of ``image``, ``weight``, ``noise``, ``psf`` (E, N, N),
    ``jac`` (E, 2, 2) as ``[[dudcol, dudrow], [dvdcol, dvdrow]]``, the
    Jacobian origins as offsets from the stamp centre, ``offset`` (galaxy)
    and ``psf_offset`` (E, 2), each ``[row, col]``, and ``band``
    (:func:`epoch_bands`, the last ``n_hsc`` observations being Subaru's).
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
        "band": epoch_bands(len(gal_obs_list), n_hsc),
    }


def buckets(objects, by_bands=False):
    """``{(epoch bucket, stamp size, n_bands): [indices into objects]}``
    when ``by_bands`` is true, else ``{(epoch bucket, stamp size): [indices]}``."""
    out = {}
    for i, o in enumerate(objects):
        n_e = next(b for b in EPOCH_BUCKETS if b >= len(o["image"]))
        n = o["image"].shape[-1]
        if by_bands:
            n_bands = int(o["band"].max()) + 1 if "band" in o else 1
            key = (n_e, n, n_bands)
        else:
            key = (n_e, n)
        out.setdefault(key, []).append(i)
    return out


def lanes(batch_size, n):
    """Objects per device call for stamps of ``n`` pixels: ``batch_size``
    counts 51-pixel stamps, and larger ones take memory with their area."""
    return max(1, min(batch_size, batch_size * 51**2 // n**2))


def aperture_band_columns(fit, bands):
    """Expand fused GPU ``flux_ap`` / ``flux_ap_err`` vectors into catalogue keys."""
    if fit.get("flags", 1) != 0 or "flux_ap" not in fit:
        return {}
    flux = np.atleast_1d(fit.pop("flux_ap"))
    err = np.atleast_1d(fit.pop("flux_ap_err"))
    out = {"flux_ap": float(flux[0]), "flux_ap_err": float(err[0])}
    for k, name in enumerate(bands, start=1):
        out[f"flux_ap_{name}"] = float(flux[k])
        out[f"flux_ap_err_{name}"] = float(err[k])
    return out


def row_ref_arrays(hid, obj_idx, shear_type, epoch_idx, mask, jac, offset, psf_irr, n_hsc=0):
    """One row of per-image detection referencing GPU-resident metacal arrays.

    Avoids copying ``(E, N, N)`` images and float64 weights back across
    ``/dev/shm``; only compact epoch indices and bit-packed neighbour masks
    leave the feeder.
    """
    mask_b = np.asarray(mask, dtype=np.bool_)
    n_e, ny, nx = mask_b.shape
    mask_bits = np.packbits(mask_b.reshape(n_e, ny * nx), axis=1)
    return {
        "hid": np.int64(hid),
        "obj_idx": np.int32(obj_idx),
        "shear_type": np.int32(shear_type),
        "epoch_idx": np.asarray(epoch_idx, dtype=np.int32),
        "mask_bits": mask_bits,
        "jac": np.asarray(jac, dtype=np.float64),
        "offset": np.asarray(offset, dtype=np.float64),
        "psf_irr": np.asarray(psf_irr, dtype=np.float64),
        "band": epoch_bands(n_e, n_hsc),
        "stamp_n": int(ny),
    }


def pack_row_refs(rows, n_e, batch):
    """Pack :func:`row_ref_arrays` items into contiguous batch arrays."""
    first = rows[0]
    mask_cols = first["mask_bits"].shape[1]
    out = {
        "hid": np.empty(batch, dtype=np.int64),
        "obj_idx": np.empty(batch, dtype=np.int32),
        "shear_type": np.empty(batch, dtype=np.int32),
        "epoch_idx": np.empty((batch, n_e), dtype=np.int32),
        "mask_bits": np.full((batch, n_e, mask_cols), 0xFF, dtype=np.uint8),
        "jac": np.empty((batch, n_e, 2, 2), dtype=np.float64),
        "offset": np.empty((batch, n_e, 2), dtype=np.float64),
        "psf_irr": np.empty((batch, n_e), dtype=np.float64),
        "band": np.empty((batch, n_e), dtype=np.int32),
    }
    for b in range(batch):
        r = rows[b] if b < len(rows) else first
        e = len(r["epoch_idx"])
        out["hid"][b] = r["hid"]
        out["obj_idx"][b] = r["obj_idx"]
        out["shear_type"][b] = r["shear_type"]
        out["epoch_idx"][b, :e] = r["epoch_idx"]
        out["epoch_idx"][b, e:] = r["epoch_idx"][0]
        if b < len(rows):
            out["mask_bits"][b, :e] = r["mask_bits"]
        for k in ("jac", "offset", "psf_irr", "band"):
            out[k][b, :e] = r[k]
            out[k][b, e:] = r[k][0]
    return out


def row_arrays(image, weight, jac, offset, psf_irr, n_hsc=0):
    """One row of per-image detection as arrays, for the ``fit_rows`` program.

    ``image`` and ``weight`` (E, N, N) are one metacalibrated image of an
    object and its weight with the row's neighbour mask at zero; ``jac``
    (E, 2, 2) as :func:`obs_arrays`; ``offset`` (E, 2) the row's centre on
    each epoch's stamp, ``[row, col]`` from the stamp centre; ``psf_irr``
    (E,) the reconvolution PSF's sigma squared [arcsec^2]; the last ``n_hsc``
    epochs are Subaru's.
    """
    return {"image": image, "weight": weight, "jac": jac, "offset": offset,
            "psf_irr": psf_irr, "band": epoch_bands(len(image), n_hsc)}


def pack(objs, n_e, batch):
    """Stack objects into ``{key: (batch, n_e, ...)}`` arrays, keys in the
    order of the first object's."""
    first = objs[0]
    arrays = {
        k: np.zeros((batch, n_e) + first[k].shape[1:], dtype=first[k].dtype)
        for k in first
    }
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
    """Object ``j`` of a ``pipeline`` program output: ``resdict`` and per-epoch
    PSF arrays."""
    resdict = {
        name: fit_one(out, j, t) for t, name in enumerate(TYPES)
    }
    psf = {k: out[k][j] for k in PSF_EPOCH_KEYS if k in out}
    return {"resdict": resdict, "psf": psf}


def fit_one(out, j, t=None):
    """The stock fit's dict of lane ``j`` (and type ``t``) of a fit output.

    A fit that did not converge has ``flags`` and ``nfev`` and no values, as
    ``numba_metacal.fit_gauss`` returns it.
    """
    ix = (j,) if t is None else (j, t)
    s2n_band = out["s2n_band"][ix] if "s2n_band" in out else None
    res = assemble_fit_result(
        out["pars"][ix],
        out["pars_cov"][ix],
        out["s2n"][ix],
        out["flags"][ix],
        out["niter"][ix],
        s2n_band=s2n_band,
    )
    if res["flags"] == 0 and "flux_ap" in out:
        res["flux_ap"] = np.asarray(out["flux_ap"][ix], dtype=np.float64)
        res["flux_ap_err"] = np.asarray(out["flux_ap_err"][ix], dtype=np.float64)
    return res


def split(out, j, program="pipeline"):
    """Object ``j`` of a JAX program's output.

    ``pipeline``: :func:`unpack`. ``fit_rows``: :func:`fit_one`.
    ``metacal`` / ``patches``: ``{key: value of object j}``.
    """
    if program == "pipeline":
        return unpack(out, j)
    if program == "fit_rows":
        return fit_one(out, j)
    return {k: v[j] for k, v in out.items()}


def fit_remote(client, objects, cen_sigmas, program="pipeline"):
    """:meth:`JaxEngine.run` through a :class:`.gpu_server.ServerClient`."""
    by_bands = program in ("pipeline", "fit_rows")
    groups = {}
    for key, idx in buckets(objects, by_bands=by_bands).items():
        full_key = (program, *key) if by_bands else (program, *key, 1)
        groups[full_key] = idx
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


def metacal_remote_keep(client, objects, cen_sigmas):
    """Run ``metacal_keep`` on the GPU server: returns ``(meta_list, handles, loc)``.

    Each object ``i`` gets its PSF/sigma metadata in ``meta_list[i]`` and its
    GPU-resident handle + index ``loc[i] = (hid, j)`` without copying the
    ``(5, E, N, N)`` images or weights back across ``/dev/shm``.
    """
    groups = {}
    for key, idx in buckets(objects, by_bands=False).items():
        groups[("metacal_keep", *key, 1)] = idx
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
    raw = client.run(stream)
    results = [None] * len(objects)
    loc = [None] * len(objects)
    handles = []
    for key, idx in groups.items():
        meta_out, hid = raw[key]
        handles.append(hid)
        for j, i in enumerate(idx):
            results[i] = {k: v[j] for k, v in meta_out.items()}
            loc[i] = (hid, j)
    return results, handles, loc


def fit_rows_remote_resident(client, rows, cen_sigmas):
    """Fit :func:`row_ref_arrays` rows directly against GPU-resident metacal stamps."""
    groups = {}
    for i, r in enumerate(rows):
        n_e = next(b for b in EPOCH_BUCKETS if b >= len(r["epoch_idx"]))
        n = r["stamp_n"]
        n_bands = int(r["band"].max()) + 1
        groups.setdefault(("fit_rows_resident", n_e, n, n_bands), []).append(i)
    stream = (
        (
            key,
            (
                pack_row_refs([rows[i] for i in idx], key[1], len(idx)),
                np.asarray([cen_sigmas[i] for i in idx], dtype=float),
            ),
        )
        for key, idx in groups.items()
    )
    out = client.run(stream)
    results = [None] * len(rows)
    for key, idx in groups.items():
        for j, i in enumerate(idx):
            results[i] = fit_one(out[key], j)
    return results
