"""PSF STAR FIELD.

Follows the PSF between an exposure's stars on scales a polynomial per CCD
cannot (``prior_mode="joint_stars"`` of :mod:`psfex_reg`).

The ellipticity and size of the PSF at every star, less those of the exposure's
mean PSF, are interpolated over the whole focal plane at once. Their covariance is that
of a degree-8 polynomial, a departure of each CCD from it, and an atmosphere
term that crosses CCD boundaries; each star has the noise its S/N implies. A star's
value is its residual against the CCD's PSFEx model, rendered at the star's
sub-pixel phase, plus the model's own difference from the mean PSF. The mean
size residual of an exposure's stars is taken off, so its mean PSF size stays
PSFEx's: the size of a noisy star is biased high, and that of a bright one is
not the PSF's of a faint galaxy. The
difference between this interpolation and the moments of the CCD's PSFEx model
is the correction ``(dg1, dg2, dT/T)``, in the pixel frame.

``write_star_field`` stores it in the ``.psf`` file:

``STAR_FIELD``
    The correction on a grid spanning the CCD, ``(4, 3, GRID_NY, GRID_NX)``,
    one index per ``*_SLOT`` of
    :mod:`~shapepipe.modules.psfex_interp_package.psfex_interp`.
    Index 0 uses every star, index 1 leaves out the reserve stars, so their
    residuals against it are those of stars the PSF has not seen. Indices 2 and
    3 are 0 and 1 at the other of the two fluxes a slot can stand for; this
    field does not depend on flux, so each pair is equal.
``STAR_FIELD_STAMPS``
    The derivative of the CCD's model stamp with respect to each of the three,
    ``(3, n_model, n_model)``.

``add_static_ccd_map`` optionally adds a fixed per-CCD ``(dg1, dg2)`` surface,
learnt on the reserve-star residuals of other exposures, to every slot of
``STAR_FIELD`` after the interpolation: the camera's static structure finer
than the PSF model, such as the ring 10.6 arcmin from the exposure centre.

:func:`~shapepipe.modules.psfex_interp_package.psfex_interp.star_field_stamps`
adds their product to the model stamps wherever the PSF is evaluated.
"""

import os

import numpy as np
from astropy.io import fits
from scipy.linalg import cho_factor, cho_solve, solve_triangular
from scipy.spatial import cKDTree

from shapepipe.modules.psfex_interp_package.psfex_interp import (
    GALAXY_REFERENCE_FLUX_SLOT,
    GALAXY_SLOT,
    HELD_OUT_SLOT,
    HELD_OUT_ZERO_FLUX_SLOT,
    N_STAR_FIELD_SLOTS,
    native_psf_stamps,
    on_ccd_grid,
    sextractor_vignet_offsets,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as reg
from shapepipe.modules.psfex_reg_package import star_fit as sf_fit

try:
    import galsim
except ImportError:
    galsim = None

ARCMIN = 0.187 / 60  # arcmin per pixel
GRID_NX, GRID_NY = 9, 19  # nodes 0.8 arcmin apart, edges included

# Scales of the star moments less the exposure's mean PSF, fitted by maximum
# likelihood to 246 exposures, for (g1, g2) and for dT/T: rms departure of a
# CCD's constant, linear and quadratic modes from a smooth focal plane; rms and
# length [arcmin] of the atmosphere term a^2 exp(-r / length); a star's error
# (floor, a) with variance floor^2 + (a / SNR)^2.
SCALES = {
    "shape": {
        "ccd": (0.0023, 0.00093, 0.0002),
        "atmosphere": (0.0095, 30.0),
        "star": (0.0022, 0.985),
    },
    "size": {
        "ccd": (0.0215, 0.0001, 0.0028),
        "atmosphere": (0.0465, 30.0),
        "star": (0.0115, 2.35),
    },
}
MAX_RESIDUAL = np.array([0.08, 0.08, 0.3])  # of a usable star, against the model


def moments(stamps, masks=None):
    """Adaptive moments ``(g1, g2, T)`` of stamps in the pixel frame, NaN where
    the measurement fails."""
    out = np.full((len(stamps), 3), np.nan)
    for i, stamp in enumerate(stamps):
        bad = None if masks is None else galsim.Image(masks[i].astype(np.int32))
        m = galsim.hsm.FindAdaptiveMom(
            galsim.Image(np.ascontiguousarray(stamp, dtype=float)),
            badpix=bad,
            strict=False,
        )
        if not m.error_message:
            shape = m.observed_shape
            out[i] = shape.g1, shape.g2, 2 * m.moments_sigma**2
    return out


def relative(shapes, reference):
    """``(dg1, dg2, dT/T)`` of moments against reference moments."""
    out = shapes - reference
    out[:, 2] /= reference[:, 2]
    return out


def stamp_derivatives(stamp, step=0.01):
    """Derivatives ``(3, n, n)`` of a model stamp with respect to the g1, g2 and
    ln T of its profile, at fixed flux and centre."""
    obj = galsim.InterpolatedImage(
        galsim.Image(np.ascontiguousarray(stamp, dtype=float), scale=1.0),
        x_interpolant="lanczos15",
        normalization="sb",
    )

    def draw(profile):
        n = len(stamp)
        return profile.drawImage(nx=n, ny=n, scale=1.0, method="sb", dtype=float).array

    pairs = [
        (obj.shear(g1=step), obj.shear(g1=-step)),
        (obj.shear(g2=step), obj.shear(g2=-step)),
        (obj.dilate(np.exp(step / 2)), obj.dilate(np.exp(-step / 2))),
    ]
    return np.array([(draw(a) - draw(b)) / (2 * step) for a, b in pairs])


def points(ccd, u, v):
    """Focal-plane geometry of points at ``u, v`` in [-1, 1] on a CCD, given in
    the CCD's own frame."""
    sign = -1.0 if reg.is_top_ccd(ccd) else 1.0
    u, v = sign * np.asarray(u, dtype=float), sign * np.asarray(v, dtype=float)
    cx, cy = reg.ccd_center_fp(ccd)
    x, y = cx + u * reg.LX, cy + v * reg.LY
    return {
        "ccd": np.full(len(u), ccd),
        "xy": np.column_stack([x, y]) * ARCMIN,
        "modes": reg.ortho_design(u, v),
        "poly": reg.focal_plane_poly(x, y) * reg.JOINT_FP_RMS,
    }


def covariance(a, b, scales):
    """Prior covariance of the interpolated field between two sets of points."""
    const, lin, quad = scales["ccd"]
    rms = np.array([const, lin, lin, quad, quad, quad])
    amplitude, length = scales["atmosphere"]
    distance = np.hypot(*(a["xy"][:, None] - b["xy"][None]).transpose(2, 0, 1))
    same = a["ccd"][:, None] == b["ccd"][None]
    return (
        a["poly"] @ b["poly"].T
        + same * ((a["modes"] * rms**2) @ b["modes"].T)
        + amplitude**2 * np.exp(-distance / length)
    )


def star_variance(snr, scales, eps=1.0):
    """Variance of a star's moments about the PSF's, scaled by ``eps``."""
    floor, a = scales["star"]
    return eps * (floor**2 + (a / snr) ** 2)


def interpolate(stars, values, snr, targets, scales, eps=1.0):
    """Best linear estimate at each set of ``targets`` of the field whose noisy
    ``values`` ``(n, k)`` are measured at ``stars``, assuming ``eps`` times the
    fitted star noise."""
    cov = covariance(stars, stars, scales)
    cov[np.diag_indices(len(snr))] += star_variance(snr, scales, eps)
    weights = cho_solve(cho_factor(cov, lower=True, overwrite_a=True), values)
    return [covariance(t, stars, scales) @ weights for t in targets]


def grid_nodes():
    """``(u, v)`` of the grid nodes, the v axis varying slowest."""
    v, u = np.meshgrid(
        np.linspace(-1, 1, GRID_NY), np.linspace(-1, 1, GRID_NX), indexing="ij"
    )
    return u.ravel(), v.ravel()


def fill_failed(shapes, design):
    """Moments at the nodes of a CCD with those that failed taken from a fit of
    the Legendre modes ``design`` to the others; ``None`` if fewer than half
    succeeded."""
    ok = np.isfinite(shapes).all(axis=1)
    if ok.mean() < 0.5:
        return None
    fit = design @ np.linalg.lstsq(design[ok], shapes[ok], rcond=None)[0]
    return np.where(ok[:, None], shapes, fit)


def _interpolate_with_loo(stars, values, snr, targets, scales, eps=1.0):
    """Like :func:`interpolate`, also returning exact LOO model shifts and
    noise variances for the fitted stars."""
    var = star_variance(snr, scales, eps)
    cov = covariance(stars, stars, scales)
    cov[np.diag_indices(len(snr))] += var
    c_fac = cho_factor(cov, lower=True, overwrite_a=True)
    weights = cho_solve(c_fac, values)
    fields = [covariance(t, stars, scales) @ weights for t in targets]
    l_inv = solve_triangular(
        c_fac[0], np.eye(len(snr), dtype=np.float64), lower=True
    )
    p_diag = np.sum(l_inv * l_inv, axis=0)
    loo_shift = -(1.0 / p_diag - var)[:, None] * weights
    return fields, loo_shift, var


def _scales_to_params(scales):
    """Pack ``SCALES`` entry into the 7-element log-hyperparameter vector."""
    const, lin, quad = scales["ccd"]
    amp, length = scales["atmosphere"]
    return np.array(
        [np.log(const), np.log(lin), np.log(quad), np.log(amp), np.log(length), 0.0, 0.0],
        dtype=np.float64,
    )


def _read_gaia_binary(path, n):
    """Read optional ``GAIA_BINARY`` flag from a star catalogue (zeros if absent)."""
    if not isinstance(path, (str, os.PathLike)) or not os.path.isfile(path):
        return np.zeros(n, dtype=np.int16)
    with fits.open(path) as hdul:
        data = hdul["LDAC_OBJECTS"].data
        names = set(data.names or ())
        if "GAIA_BINARY" in names:
            return np.asarray(data["GAIA_BINARY"], dtype=np.int16)
    return np.zeros(n, dtype=np.int16)


def _read_star_meta(path, n):
    """Read ``(ra, dec, mag)`` from a star catalogue if present on disk, else NaNs."""
    if not isinstance(path, (str, os.PathLike)) or not os.path.isfile(path):
        nan = np.full(n, np.nan, dtype=float)
        return nan, nan.copy(), nan.copy()
    with fits.open(path) as hdul:
        data = hdul["LDAC_OBJECTS"].data
        names = set(data.names or ())
        ra = (
            np.asarray(data["XWIN_WORLD"], dtype=float)
            if "XWIN_WORLD" in names
            else np.full(n, np.nan, dtype=float)
        )
        dec = (
            np.asarray(data["YWIN_WORLD"], dtype=float)
            if "YWIN_WORLD" in names
            else np.full(n, np.nan, dtype=float)
        )
        mag = (
            np.asarray(data["MAG_AUTO"], dtype=float)
            if "MAG_AUTO" in names
            else np.full(n, np.nan, dtype=float)
        )
    return ra, dec, mag


def read_stars(path):
    """Positions, vignet offsets, S/N, vignets and masks of a star catalogue."""
    with fits.open(path) as hdul:
        data = hdul["LDAC_OBJECTS"].data
        pos = np.column_stack([data["XWIN_IMAGE"], data["YWIN_IMAGE"]]).astype(float)
        bary = np.column_stack([data["X_IMAGE"], data["Y_IMAGE"]]).astype(float)
        snr = np.asarray(data["SNR_WIN"], dtype=float)
        vignets = np.array(data["VIGNET"], dtype=float)
    masks = vignets < -1e29
    return pos, sextractor_vignet_offsets(pos, bary), snr, np.where(masks, 0, vignets), masks


def star_fields(ccds, train_only=False, eps=1.0, return_fit=False):
    """Correction grids of every CCD of an exposure.

    Parameters
    ----------
    ccds : dict
        Per CCD: ``modes``, its model's Legendre modes in its own frame;
        ``sampling``, the model's pixel; ``train`` and ``reserve``, the paths of
        its star catalogues; ``accepted``, the positions of the training stars
        PSFEx kept.
    train_only : bool, optional
        If ``True``, read only ``train`` stars (never ``reserve``) and store the
        training-only field in every slot of ``STAR_FIELD``. Guarantees strict
        zero star overlap between disjoint star-split halves.
    eps : float, optional
        Factor on the star noise the interpolation assumes; below 1 the field
        follows the stars more closely.
    return_fit : bool, optional
        If ``True``, return ``(grids, star_fits)`` where ``star_fits`` maps each
        CCD to ``(table, kernel_meta)`` for writing its ``STAR_FIT`` HDU.

    Returns
    -------
    dict or tuple
        Per CCD, the ``(4, 3, GRID_NY, GRID_NX)`` grid (and per-CCD ``STAR_FIT``
        data when ``return_fit=True``). A CCD whose model has no measurable
        moments over most of its area has none and keeps its model.

    """
    mean = np.mean(
        [reg.local_to_global(c["modes"], k)[0] for k, c in ccds.items()], axis=0
    )
    u, v = grid_nodes()
    nodes, model, stars, t_ref_pix, saw_reserve = {}, {}, [], np.nan, False
    for k, c in ccds.items():
        mean_loc = mean[::-1, ::-1] if reg.is_top_ccd(k) else mean
        design = reg.ortho_design(u, v)
        psfs = np.tensordot(design, c["modes"], axes=(1, 0))
        centred = np.zeros((len(u) + 1, 2))
        shapes = moments(
            native_psf_stamps(np.concatenate([psfs, mean_loc[None]]), c["sampling"], centred)
        )
        if not np.isfinite(t_ref_pix) and np.isfinite(shapes[-1, 2]):
            t_ref_pix = float(shapes[-1, 2])
        shapes = fill_failed(relative(shapes[:-1], shapes[-1:]), design)
        if shapes is None:
            continue
        model[k], nodes[k] = shapes, points(k, u, v)
        sources = (
            ((False, c["train"]),)
            if (train_only or not c.get("reserve"))
            else ((False, c["train"]), (True, c["reserve"]))
        )
        for is_reserve, path in sources:
            pos, offsets, snr, vignets, masks = read_stars(path)
            if not len(pos):
                continue
            if is_reserve:
                saw_reserve = True
            ra, dec, mag = (
                _read_star_meta(path, len(pos))
                if return_fit
                else (
                    np.full(len(pos), np.nan),
                    np.full(len(pos), np.nan),
                    np.full(len(pos), np.nan),
                )
            )
            psfs = np.tensordot(
                reg.ortho_design(*reg.ccd_coordinates(pos)), c["modes"], axes=(1, 0)
            )
            residual = relative(
                moments(vignets, masks),
                moments(native_psf_stamps(psfs, c["sampling"], offsets)),
            )
            value = residual + on_ccd_grid(
                model[k].T.reshape(3, GRID_NY, GRID_NX), pos
            )
            with np.errstate(invalid="ignore"):
                keep = (np.abs(residual) < MAX_RESIDUAL).all(axis=1) & (snr > 0)
            keep &= _read_gaia_binary(path, len(pos)) == 0
            if not is_reserve:
                keep &= cKDTree(c["accepted"]).query(pos)[0] < 0.5
            geometry = {q: g[keep] for q, g in points(k, *reg.ccd_coordinates(pos)).items()}
            n = keep.sum()
            stars.append(
                (
                    geometry,
                    value[keep],
                    snr[keep],
                    np.full(n, is_reserve),
                    residual[keep, 2],
                    pos[keep],
                    ra[keep],
                    dec[keep],
                    mag[keep],
                )
            )

    if not stars:
        return ({}, {}) if return_fit else {}
    geometry = {q: np.concatenate([s[0][q] for s in stars]) for q in stars[0][0]}
    value, snr, is_reserve, size_residual, pos_all, ra_all, dec_all, mag_all = (
        np.concatenate([s[i] for s in stars]) for i in (1, 2, 3, 4, 5, 6, 7, 8)
    )
    weight = 1 / star_variance(snr, SCALES["size"])
    grids = {k: np.empty((N_STAR_FIELD_SLOTS, 3, GRID_NY, GRID_NX)) for k in nodes}
    has_reserve = saw_reserve and not train_only
    have_kept_reserve = has_reserve and bool(np.any(is_reserve))

    # Galaxies' fit (every fitted star): compute fields and exact LOO shifts.
    all_use = np.ones(len(snr), dtype=bool)
    mean_size_all = np.average(size_residual[all_use], weights=weight[all_use])
    y_all = value.copy()
    y_all[:, 2] -= mean_size_all
    n_var_all = np.empty((len(snr), 3), dtype=np.float64)
    loo_shift_all = np.empty((len(snr), 3), dtype=np.float64)
    all_slots = (
        slice(None)
        if not have_kept_reserve
        else [GALAXY_SLOT, GALAXY_REFERENCE_FLUX_SLOT]
    )
    for columns, scales in ((slice(0, 2), SCALES["shape"]), (slice(2, 3), SCALES["size"])):
        fields, loo_sh, var = _interpolate_with_loo(
            geometry,
            y_all[:, columns],
            snr,
            nodes.values(),
            scales,
            eps,
        )
        loo_shift_all[:, columns] = loo_sh
        n_var_all[:, columns] = var[:, None]
        for k, field in zip(nodes, fields):
            delta = (field - model[k][:, columns]).T.reshape(-1, GRID_NY, GRID_NX)
            grids[k][all_slots, columns] = delta

    if have_kept_reserve:
        use = ~is_reserve
        mean_size = np.average(size_residual[use], weights=weight[use])
        for columns, scales in ((slice(0, 2), SCALES["shape"]), (slice(2, 3), SCALES["size"])):
            fields = interpolate(
                {q: g[use] for q, g in geometry.items()},
                value[use, columns] - (mean_size if columns.start == 2 else 0),
                snr[use],
                nodes.values(),
                scales,
                eps,
            )
            for k, field in zip(nodes, fields):
                delta = field - model[k][:, columns]
                grids[k][[HELD_OUT_SLOT, HELD_OUT_ZERO_FLUX_SLOT], columns] = (
                    delta.T.reshape(-1, GRID_NY, GRID_NX)
                )

    if not return_fit:
        return grids

    kernel_meta = sf_fit.make_kernel_meta(
        kernel="exp",
        p_shape=_scales_to_params(SCALES["shape"]),
        p_size=_scales_to_params(SCALES["size"]),
        has_reserve=has_reserve or bool(train_only),
        n_stars=len(snr),
        shared_optics=False,
        eps=eps,
        t_ref=float(t_ref_pix * (0.187**2)) if np.isfinite(t_ref_pix) else np.nan,
    )
    ccd_arr = geometry["ccd"]
    star_fits = {}
    for k in nodes:
        sel = ccd_arr == k
        table = sf_fit.make_star_fit_table(
            x=pos_all[sel, 0],
            y=pos_all[sel, 1],
            ra=ra_all[sel],
            dec=dec_all[sel],
            snr=snr[sel],
            mag=mag_all[sel],
            y_val=y_all[sel],
            n_var=n_var_all[sel],
            loo_shift=loo_shift_all[sel],
        )
        star_fits[k] = (table, kernel_meta)
    return grids, star_fits


def write_star_field(hdul, grid, constant_stamp, star_fit=None, ccd=None):
    """Append a CCD's correction (and optional ``STAR_FIT`` table) to its open ``.psf`` file."""
    hdul.append(fits.ImageHDU(grid.astype(np.float32), name="STAR_FIELD"))
    stamps = stamp_derivatives(constant_stamp).astype(np.float32)
    hdul.append(fits.ImageHDU(stamps, name="STAR_FIELD_STAMPS"))
    if star_fit is not None:
        table, kernel_meta = star_fit
        sf_fit.write_star_fit(hdul, table, kernel_meta, int(ccd))


def static_ccd_map(path):
    """``{ccd: (2, GRID_NY, GRID_NX)}`` ``(dg1, dg2)`` of a static per-CCD map
    at the grid nodes.

    ``path`` is an ``.npz`` with ``coef`` ``(n_ccd, n_terms, 2)`` and
    ``degree``: per CCD, the coefficients of the Legendre products
    ``P_i(u) P_j(v)``, ``i + j <= degree``, in the order of ``i`` then ``j``,
    of the mean star minus PSF ellipticity, with ``(u, v)`` the pixel position
    scaled to ``[-1, 1]`` across the CCD (:func:`grid_nodes`).
    """
    with np.load(path) as npz:
        coef, degree = npz["coef"], int(npz["degree"])
    u, v = grid_nodes()
    eye = np.eye(degree + 1)
    legval = np.polynomial.legendre.legval
    design = np.column_stack(
        [
            legval(u, eye[i]) * legval(v, eye[j])
            for i in range(degree + 1)
            for j in range(degree + 1 - i)
        ]
    )
    return {
        c: (design @ coef[c]).T.reshape(2, GRID_NY, GRID_NX)
        for c in range(len(coef))
    }


def add_static_ccd_map(psf_path, ccd, ccd_map, name):
    """Add CCD ``ccd``'s static map to every slot of the ``STAR_FIELD`` of the
    ``.psf`` file at ``psf_path``, recorded as ``SCCDMAP = name``."""
    with fits.open(psf_path) as hdul:
        if "SCCDMAP" in hdul["STAR_FIELD"].header:
            raise RuntimeError(f"{psf_path} already carries a static CCD map")
        grid = hdul["STAR_FIELD"].data.astype(np.float64)
        grid[:, :2] += ccd_map[ccd]
        hdul["STAR_FIELD"].data = grid.astype(np.float32)
        hdul["STAR_FIELD"].header["SCCDMAP"] = (name, "static per-CCD map added")
        tmp = f"{psf_path}.ccdmap.{os.getpid()}"
        hdul.writeto(tmp, overwrite=True)
    os.replace(tmp, psf_path)
