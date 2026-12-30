"""PSFEX INTERPOLATION SCRIPT.

This module computes the PSFs from a PSFEx model at several galaxy positions.

:Authors: Morgan Schmitz, Axel Guinot, Martin Kilbinger, Sacha Guerrini

"""

import functools
import glob
import math
import multiprocessing
import os
import sys
import threading

import numpy as np
from astropy.io import fits
from numba import njit
from scipy.spatial import cKDTree

from shapepipe.modules.psfex_reg_package.psfex_reg import _ccd_id_from_path
from shapepipe.modules.psfex_reg_package.star_field import on_ccd_grid
from shapepipe.modules.psfex_reg_package.star_fit import STAR_SKY_HDU
from shapepipe.pipeline import file_io
from shapepipe.utilities import threads

try:
    import galsim
    import galsim.hsm as hsm
    from galsim import Image
except ImportError:
    import_fail = True
else:
    import_fail = False


NOT_ENOUGH_STARS = "Fail_stars"
BAD_CHI2 = "Fail_chi2"
BAD_RESERVE = "Fail_reserve"
FILE_NOT_FOUND = "File_not_found"

# Slots of a ``.psf`` file's ``STAR_FIELD``. Slots 0 and 2 are fitted to every
# star, 1 and 3 without the held-out stars; 0 and 3 are in the zero-flux limit of
# the brighter-fatter effect, where galaxies are, 1 and 2 at the reference
# magnitude, where the model is validated on stars.
GALAXY_SLOT, HELD_OUT_SLOT = 0, 1
GALAXY_REFERENCE_FLUX_SLOT, HELD_OUT_ZERO_FLUX_SLOT = 2, 3
N_STAR_FIELD_SLOTS = 4


def galaxy_slot(held_out=False, reference_flux=False):
    """``STAR_FIELD`` slot of the PSF model galaxies receive: fitted to every
    star or, with ``held_out``, without the held-out ones; in the zero-flux limit
    or, with ``reference_flux``, at the reference magnitude."""
    if held_out:
        return HELD_OUT_SLOT if reference_flux else HELD_OUT_ZERO_FLUX_SLOT
    return GALAXY_REFERENCE_FLUX_SLOT if reference_flux else GALAXY_SLOT


class MissingStarFieldSlot(ValueError):
    """A ``.psf`` file does not hold the model at the flux asked for."""


def _lanczos(x, a=3):
    """Lanczos-a kernel (a=3 matches PSFEx's ``INTERPF`` in ``vignet.h``)."""
    return np.where(np.abs(x) < a, np.sinc(x) * np.sinc(x / a), 0.0)


def _lanczos3(x):
    """Lanczos-3 kernel, as PSFEx's ``INTERPF`` (``vignet.h``)."""
    return _lanczos(x, a=3)


def _resample_matrix(n_model, n_native, sampling, offset, a=3):
    """Separable Lanczos-a resampling matrix, native rows x model columns.

    Native pixel ``j`` sits at model coordinate
    ``n_model // 2 + (j - n_native // 2 - offset) / sampling``; each row holds
    the Lanczos-a weights of the model pixels around it, normalised to unit
    sum where the in-bounds weight sum is positive (> 0.5).
    """
    native = np.arange(n_native) - n_native // 2 - offset
    model_pos = n_model // 2 + native / sampling
    weights = _lanczos(model_pos[:, None] - np.arange(n_model)[None, :], a=a)
    s = weights.sum(axis=1, keepdims=True)
    return np.where(s > 0.5, weights / np.maximum(s, 0.5), weights)


@njit(cache=True)
def _lanczos_matrices_nb(offsets_1d, n_native, n_model, sampling, a):
    """Separable Lanczos-a resampling matrices ``(N, n_native, n_model)`` evaluating
    only the active ``|x| < a`` support around each output pixel."""
    n_stamps = offsets_1d.shape[0]
    out = np.zeros((n_stamps, n_native, n_model), dtype=np.float64)
    inv_samp = 1.0 / sampling
    half_m = n_model // 2
    half_n = n_native // 2
    inv_a = 1.0 / a
    pi = math.pi
    for k in range(n_stamps):
        off = offsets_1d[k]
        for j in range(n_native):
            pos = half_m + (j - half_n - off) * inv_samp
            m0 = int(math.floor(pos - a)) + 1
            if m0 < 0:
                m0 = 0
            m1 = int(math.ceil(pos + a))
            if m1 > n_model:
                m1 = n_model
            s = 0.0
            for m in range(m0, m1):
                x = pos - m
                ax = abs(x)
                if ax < a:
                    if ax < 1e-12:
                        w = 1.0
                    else:
                        px = pi * x
                        pxa = px * inv_a
                        w = (math.sin(px) / px) * (math.sin(pxa) / pxa)
                    out[k, j, m] = w
                    s += w
            if s > 0.5:
                inv_s = 1.0 / s
                for m in range(m0, m1):
                    out[k, j, m] *= inv_s
    return out


def native_psf_stamps(psfs, sampling, offsets=None, lanczos_a=3):
    """Native-Pixel PSF Stamps.

    Render PSFEx model stamps on the native pixel grid.

    @sc [decision:star_selection_psf.psf_rendering]
    A PSFEx model (``PSF_MASK`` combined over its basis) is a grid of the
    effective (pixel-convolved) PSF, ``sampling`` native pixels apart,
    centred on grid index ``n // 2``, with values in native-pixel units: the
    grid sums to about ``1 / sampling**2``. PSFEx fits that grid by resampling
    it onto each training star's vignet (``psf_refine``, ``vignet_resample``),
    so the image of a star the model predicts is that resampling. This
    function applies it with separable Lanczos-``lanczos_a`` (default 3,
    matching PSFEx; 7 for ``rung2_nonaffine`` models via ``JPSF_LA``),
    weights normalised to unit sum per output pixel, the model centre
    ``n_model // 2`` placed on the native stamp centre ``n_native // 2``
    shifted by ``offset``. A native stamp therefore carries the model's flux
    in native pixels (about 1), and no pixel response is applied: the model
    already is the effective PSF.

    The native stamp is ``n_native x n_native`` with ``n_native`` the odd
    integer ``int(n_model * sampling) | 1``: 51 for a 51-pixel model at unit
    sampling and for a 101-pixel model at sampling 0.5.

    At ``sampling == 1`` with no offsets the model grid already is the native
    stamp and is returned unchanged.

    Parameters
    ----------
    psfs : numpy.ndarray
        Model-grid stamps, ``(N, n_model, n_model)``.
    sampling : float
        Model pixel size in native pixels (the ``.psf`` ``PSF_SAMP``).
    offsets : numpy.ndarray, optional
        ``(N, 2)`` sub-pixel ``(dx, dy)`` of each PSF centre from the native
        stamp centre, in native pixels. ``None`` centres every stamp.
    lanczos_a : int, optional
        Lanczos kernel half-width ``a`` (default 3).

    Returns
    -------
    numpy.ndarray
        Native stamps, ``(N, n_native, n_native)``.

    """
    if sampling == 1 and offsets is None:
        return psfs

    n_model = psfs.shape[-1]
    n_native = int(n_model * sampling) | 1
    n_stamps = len(psfs)
    if n_stamps == 0:
        return np.empty((0, n_native, n_native), dtype=float)
    if offsets is None:
        kx = _resample_matrix(n_model, n_native, sampling, 0.0, a=lanczos_a)
        # Same centred resampling kernel for every stamp in the batch.
        return np.matmul(np.matmul(kx, psfs), kx.T)

    offsets = np.ascontiguousarray(offsets, dtype=np.float64)
    stamps = np.empty((n_stamps, n_native, n_native), dtype=float)
    chunk = 512
    for start in range(0, n_stamps, chunk):
        stop = min(start + chunk, n_stamps)
        kx = _lanczos_matrices_nb(
            np.ascontiguousarray(offsets[start:stop, 0]),
            n_native, n_model, float(sampling), int(lanczos_a),
        )
        ky = _lanczos_matrices_nb(
            np.ascontiguousarray(offsets[start:stop, 1]),
            n_native, n_model, float(sampling), int(lanczos_a),
        )
        stamps[start:stop] = np.matmul(
            np.matmul(ky, psfs[start:stop]),
            np.swapaxes(kx, -1, -2),
        )
    return stamps


def _eval_star_field(grids, stamps, header, filename, pos, slot=GALAXY_SLOT):
    if slot >= len(grids):
        # A fourth component is the brighter-fatter effect's own stamp.
        if grids.shape[1] > 3 or header.get("JPSF_BFT") or header.get("JPSF_BG1"):
            raise MissingStarFieldSlot(
                f"{filename} depends on flux and holds no STAR_FIELD "
                f"slot {slot}, only {len(grids)} slots"
            )
        slot -= 2
    grid = np.asarray(grids[slot], dtype=float)
    return np.tensordot(on_ccd_grid(grid, pos), stamps, axes=(1, 0))


def star_field_stamps(hdu_list, pos, slot=GALAXY_SLOT):
    """Star-field correction to the model stamps at ``pos``, ``(n, n_model,
    n_model)``.

    The ``.psf`` file holds the correction to the model's ``(g1, g2, ln T)`` on
    a grid (``STAR_FIELD``, one ``slot`` per ``*_SLOT`` constant) and
    the stamp's derivatives with respect to them (``STAR_FIELD_STAMPS``); see
    :mod:`~shapepipe.modules.psfex_reg_package.star_field`.

    A given model (``SP_GIVEN_PSF_DIR``) may hold only slots 0 and 1, or 0 to 2.
    Slots 2 and 3 are slots 0 and 1 at another flux, so a model without flux
    dependence is read from those; one with it raises
    :class:`MissingStarFieldSlot`.
    """
    return _eval_star_field(
        hdu_list["STAR_FIELD"].data,
        hdu_list["STAR_FIELD_STAMPS"].data.astype(float),
        hdu_list[1].header,
        hdu_list.filename(),
        pos,
        slot=slot,
    )


def without_star_sky(vignets, pos, dotpsf_path):
    """Star ``vignets`` without the leftover sky that the PSF fit took off them.

    The fit measures each star's sky, held-out stars included, and writes it to
    ``STAR_SKY`` in the ``.psf`` file, so that a star's size is compared with a
    model of the same sky. A star the fit did not read (on crowded CCDs it
    draws some) gets the median of its CCD. A model without the table took
    none off, and the vignets come back as they are.
    """
    with fits.open(dotpsf_path) as hdu_list:
        if STAR_SKY_HDU not in hdu_list:
            return vignets
        x, y, level = hdu_list[STAR_SKY_HDU].data.astype(np.float64).T
    if len(pos) == 0 or len(level) == 0:
        return vignets
    dist, near = cKDTree(np.column_stack((x, y))).query(np.asarray(pos, dtype=np.float64))
    sky = np.where(dist < 0.01, level[near], np.median(level))
    return np.where(vignets == -1e30, vignets, vignets - sky[:, None, None]).astype(vignets.dtype)


def sextractor_vignet_offsets(pos, barycentre):
    """SExtractor VIGNET Offsets.

    Sub-pixel offset of each position from the centre of its SExtractor
    ``VIGNET``.

    SExtractor cuts ``VIGNET`` around the 0-indexed pixel
    ``int(mx + 0.49999)``, where ``mx = X_IMAGE - 1`` is the isophotal
    barycentre, and places that pixel at stamp index ``w // 2``. The
    windowed centroid ``XWIN_IMAGE`` can round to a different pixel than
    ``X_IMAGE``, so the offset is measured from the ``X_IMAGE`` pixel.
    Measured on SExtractor 2.25 VIGNETs (shapepipe#989): this convention
    places the HSM centroid of 268 bright stars within 0.03 px of
    ``XWIN_IMAGE``, while rounding ``XWIN_IMAGE`` misplaces 28 of them by a
    whole pixel.

    Parameters
    ----------
    pos : numpy.ndarray
        ``(N, 2)`` 1-indexed image positions the PSF is evaluated at
        (``XWIN_IMAGE``, ``YWIN_IMAGE``).
    barycentre : numpy.ndarray
        ``(N, 2)`` 1-indexed ``X_IMAGE``, ``Y_IMAGE``.

    Returns
    -------
    numpy.ndarray
        ``(N, 2)`` ``(dx, dy)`` offsets in pixels.

    """
    centre_pixel = np.floor(barycentre - 1 + 0.49999)
    return pos - 1 - centre_pixel


def local_wcs_list(wcs, positions):
    """Local WCS List.

    Build a list of local (Jacobian) WCS from an astropy/galsim WCS, one per
    object position. Attaching the local WCS to an object-centred stamp lets
    ``FindAdaptiveMom(use_sky_coords=True)`` measure moments directly in world
    coordinates: at the stamp's ``true_center`` galsim evaluates this local WCS,
    which must therefore be the linearisation of the full WCS *at the object's
    position in the original image*, not at the stamp centre.

    Parameters
    ----------
    wcs : galsim.BaseWCS or astropy.wcs.WCS
        Full (celestial) WCS for the CCD.
    positions : numpy.ndarray
        Object positions ``(N, 2)`` in image (pixel) coordinates.

    Returns
    -------
    list of galsim.JacobianWCS
        One local WCS per object position.

    """
    if not isinstance(wcs, galsim.BaseWCS):
        wcs = galsim.AstropyWCS(wcs=wcs)
    positions = np.asarray(positions, dtype=float)
    n_pos = len(positions)
    if n_pos == 0:
        return []
    if isinstance(wcs, galsim.wcs.CelestialWCS):
        # Vectorized equivalent of galsim.wcs.CelestialWCS._local (dx=dy=1 px).
        x0 = positions[:, 0] - wcs.x0
        y0 = positions[:, 1] - wcs.y0
        x_all = np.concatenate((x0, x0 + 1.0, x0 - 1.0, x0, x0))
        y_all = np.concatenate((y0, y0, y0, y0 + 1.0, y0 - 1.0))
        ra, dec = wcs._radec(x_all, y_all, None)
        ra = ra.reshape(5, n_pos)
        dec = dec.reshape(5, n_pos)
        ra0 = ra[0:1]
        ra = np.where(ra < ra0 - np.pi, ra + 2.0 * np.pi, ra)
        ra = np.where(ra > ra0 + np.pi, ra - 2.0 * np.pi, ra)
        factor = galsim.radians / galsim.arcsec
        cosdec = np.cos(dec[0])
        dudx = -0.5 * (ra[1] - ra[2]) * cosdec * factor
        dudy = -0.5 * (ra[3] - ra[4]) * cosdec * factor
        dvdx = 0.5 * (dec[1] - dec[2]) * factor
        dvdy = 0.5 * (dec[3] - dec[4]) * factor
        jwc = galsim.JacobianWCS
        return [
            jwc(float(a), float(b), float(c), float(d))
            for a, b, c, d in zip(dudx, dudy, dvdx, dvdy)
        ]
    return [
        wcs.local(image_pos=galsim.PositionD(float(x), float(y)))
        for x, y in positions
    ]


_MGRID_CACHE = {}


def _cached_mgrid_1based(ny, nx):
    key = (ny, nx)
    val = _MGRID_CACHE.get(key)
    if val is None:
        val = np.mgrid[:ny, :nx] + 1.0
        _MGRID_CACHE[key] = val
    return val


def compute_psf_shapes_batch(
    stamps, wcs_list=None, *, badpix=None, return_details=False
):
    """HSM adaptive + vectorized fourth moments for a batch of PSF stamps."""
    if import_fail:
        raise ImportError("Galsim is required to get shapes information")
    stamps = np.asarray(stamps, dtype=float)
    n_obj = len(stamps)
    if n_obj == 0:
        empty = np.empty((0, len(_HSM_ROW)), dtype=float)
        if return_details:
            return (
                empty,
                np.empty(0, dtype=float),
                np.empty(0, dtype=float),
                np.empty(0, dtype=np.int64),
            )
        return empty

    badpix_arr = None if badpix is None else np.asarray(badpix, dtype=bool)
    psf_moms = []
    for i, psf in enumerate(stamps):
        mask = (
            None
            if badpix_arr is None
            else Image(np.ascontiguousarray(badpix_arr[i], dtype=np.int32))
        )
        if wcs_list is not None:
            m = hsm.FindAdaptiveMom(
                Image(np.ascontiguousarray(psf), wcs=wcs_list[i]),
                badpix=mask,
                strict=False,
                use_sky_coords=True,
            )
        else:
            m = hsm.FindAdaptiveMom(
                Image(np.ascontiguousarray(psf)), badpix=mask, strict=False
            )
        psf_moms.append(m)

    ny, nx = stamps.shape[1], stamps.shape[2]
    y_grid, x_grid = _cached_mgrid_1based(ny, nx)
    x0 = 0.5 * (nx + 1)
    y0 = 0.5 * (ny + 1)
    dx_grid = x_grid - x0
    dy_grid = y_grid - y0

    out = np.zeros((n_obj, len(_HSM_ROW)), dtype=float)
    cx_off = np.full(n_obj, np.nan, dtype=float)
    cy_off = np.full(n_obj, np.nan, dtype=float)
    statuses = np.zeros(n_obj, dtype=np.int64)
    valid_idx = []
    for i, m in enumerate(psf_moms):
        out[i, 0] = m.observed_shape.g1
        out[i, 1] = m.observed_shape.g2
        out[i, 2] = m.moments_sigma
        out[i, 6] = m.moments_rho4
        statuses[i] = m.moments_status
        if m.error_message:
            out[i, 3] = 1.0
        else:
            cx_off[i] = m.moments_centroid.x - x0
            cy_off[i] = m.moments_centroid.y - y0
            valid_idx.append(i)

    if not valid_idx:
        if return_details:
            return out, cx_off, cy_off, statuses
        return out

    valid_arr = np.asarray(valid_idx, dtype=np.int64)
    chunk = 256
    for start in range(0, len(valid_arr), chunk):
        idx_sub = valid_arr[start : start + chunk]
        m_sub = [psf_moms[i] for i in idx_sub]
        e1 = np.fromiter((m.observed_shape.e1 for m in m_sub), float, len(m_sub))
        e2 = np.fromiter((m.observed_shape.e2 for m in m_sub), float, len(m_sub))
        sigma4 = np.fromiter((m.moments_sigma for m in m_sub), float, len(m_sub)) ** 4
        cx = np.fromiter((m.moments_centroid.x for m in m_sub), float, len(m_sub))
        cy = np.fromiter((m.moments_centroid.y for m in m_sub), float, len(m_sub))

        c = (1.0 + e1) / (1.0 - e1)
        m11 = np.sqrt(sigma4 / (c - 0.25 * e2 * e2 * (1.0 + c) ** 2))
        m00 = c * m11
        m01 = 0.5 * e2 * (m00 + m11)

        det = m00 * m11 - m01 * m01
        inv_a = m11 / det
        inv_d = m00 / det
        inv_b = -m01 / det
        s = np.sqrt(1.0 / det)
        norm_s = np.sqrt(inv_a + inv_d + 2.0 * s)
        s00 = (inv_a + s) / norm_s
        s01 = inv_b / norm_s
        s11 = (inv_d + s) / norm_s

        if wcs_list is not None:
            jacs = np.array(
                [wcs_list[i].jacobian().getMatrix() for i in idx_sub],
                dtype=float,
            )
            u = (
                jacs[:, 0, 0, None, None] * dx_grid[None]
                + jacs[:, 0, 1, None, None] * dy_grid[None]
                - cx[:, None, None]
            )
            v = (
                jacs[:, 1, 0, None, None] * dx_grid[None]
                + jacs[:, 1, 1, None, None] * dy_grid[None]
                - cy[:, None, None]
            )
        else:
            u = x_grid[None] - cx[:, None, None]
            v = y_grid[None] - cy[:, None, None]

        std_x = s00[:, None, None] * u + s01[:, None, None] * v
        std_y = s01[:, None, None] * u + s11[:, None, None] * v
        sx2 = std_x * std_x
        sy2 = std_y * std_y
        iw = np.exp(-0.5 * (sx2 + sy2)) * stamps[idx_sub]
        if badpix_arr is not None:
            iw = np.where(badpix_arr[idx_sub], 0.0, iw)
        iw_norm = np.sum(iw, axis=(1, 2))
        m40_m04 = np.sum(iw * (sx2 * sx2 - sy2 * sy2), axis=(1, 2)) / iw_norm
        m13_m31 = (
            2.0
            * np.sum(iw * (std_x * std_y * (sy2 + sx2)), axis=(1, 2))
            / iw_norm
        )
        out[idx_sub, 4] = m40_m04
        out[idx_sub, 5] = m13_m31
    if return_details:
        return out, cx_off, cy_off, statuses
    return out


_compute_psf_shapes_batch = compute_psf_shapes_batch


def _fourth_moments(image, moms, wcs=None):
    r"""Fourth-Order Moments.

    @sc [label:frame] fourth-moments-single-frame
    ``moms`` and the pixel-grid mapping must live in one frame. With ``wcs``,
    ``moms`` comes from ``FindAdaptiveMom(use_sky_coords=True)`` on an image
    carrying that same local WCS, and the whitening matrix is built from those
    world-frame moments; mixing frames silently breaks the CCD-orientation
    invariance that ``test_psf_fourth_moments_frame_invariant`` enforces.

    Compute the spin-2 fourth-moment combinations and galsim's spin-0
    ``moments_rho4`` for a single object, given its HSM adaptive-moment result.

    The spin-2 combinations follow the PSFHOME convention: whiten the pixel grid
    with the object's own second-moment matrix ``M`` (so a matched elliptical
    Gaussian becomes a unit circle), Gaussian-weight it, form the centred
    ``p + q = 4`` moments ``M_pq`` over the whitened coordinates ``(u, v)``, and
    return ::

        fourth_moment_1 = M_40 - M_04
        fourth_moment_2 = 2 * (M_13 + M_31)

    **Frame handling.** Whitening with the *symmetric* matrix square root
    ``sqrt(inv(M))`` leaves the whitened axes aligned with the coordinate frame
    in which ``M`` and the grid are built (it rescales along the object's
    principal axes but does not rotate the frame). The spin-2 combinations are
    therefore measured relative to *those* axes. To make them a property of the
    sky and not of the CCD orientation, everything must live in one frame — the
    world frame:

    * ``moms`` comes from ``FindAdaptiveMom(use_sky_coords=True)``, so
      ``observed_shape``, ``moments_sigma`` (arcsec) and ``moments_centroid``
      are already in world ``(u, v)`` coordinates. ``M`` built from them is the
      world-frame second-moment matrix.
    * The pixel grid is mapped to world offsets about the centroid with the local
      WCS Jacobian ``J``: ``world = J @ (pixel - true_center)``. galsim reports
      ``moments_centroid`` relative to the stamp ``true_center``, so subtracting
      it gives ``J @ (pixel - pixel_centroid)`` — the world offset from the
      centroid, in the same arcsec units as ``M``.

    The result is invariant under a re-orientation of the pixel frame (a
    different WCS rotation viewing the same sky object) — the science guarantee
    that motivates the sky-coordinate measurement. When ``wcs`` is ``None`` the
    computation is done consistently in the pixel frame instead (the axes are
    then the CCD axes and the result is *not* frame-invariant); this path exists
    only for the pixel-frame branch.

    Parameters
    ----------
    image : numpy.ndarray
        Object postage stamp (PSF or star vignet), masked pixels already zeroed.
    moms : galsim.hsm.ShapeData
        Adaptive-moment result for ``image``. Measured with
        ``use_sky_coords=True`` when ``wcs`` is provided.
    wcs : galsim.JacobianWCS, optional
        Local WCS at the object position, matching the one attached to the image
        for the ``use_sky_coords`` measurement. ``None`` selects the pixel frame.

    Returns
    -------
    tuple of float
        ``(fourth_moment_1, fourth_moment_2, moments_rho4)``. On an HSM failure
        (``moms.error_message`` set) the spin-2 terms are filled with ``0.0`` and
        ``moments_rho4`` is passed through (``-1`` on failure); the accompanying
        ``FLAG`` column is the source of truth for validity.

    """
    if moms.error_message:
        return 0.0, 0.0, moms.moments_rho4

    ny, nx = image.shape
    # 1-indexed pixel-centre coordinates (galsim Image origin is (1, 1)).
    y_grid, x_grid = _cached_mgrid_1based(ny, nx)

    # Second-moment matrix M with det(M) = sigma**4, built in the measurement
    # frame from the (distortion) ellipticity and size. In sky mode these are
    # world-frame quantities, so M is the world-frame second-moment matrix.
    e1 = moms.observed_shape.e1
    e2 = moms.observed_shape.e2
    sigma4 = moms.moments_sigma**4
    c = (1 + e1) / (1 - e1)
    M = np.zeros((2, 2))
    M[1, 1] = np.sqrt(sigma4 / (c - 0.25 * e2**2 * (1 + c) ** 2))
    M[0, 0] = c * M[1, 1]
    M[0, 1] = M[1, 0] = 0.5 * e2 * (M[0, 0] + M[1, 1])

    if wcs is not None:
        # Map the pixel grid to world offsets about the world centroid.
        x0 = 0.5 * (nx + 1)
        y0 = 0.5 * (ny + 1)
        pix = np.array([x_grid - x0, y_grid - y0])
        jac = wcs.jacobian().getMatrix()  # [[dudx, dudy], [dvdx, dvdy]]
        world = np.einsum("ij,jqp->iqp", jac, pix)
        u = world[0] - moms.moments_centroid.x
        v = world[1] - moms.moments_centroid.y
    else:
        # Pixel frame: offsets straight from the pixel-frame centroid.
        u = x_grid - moms.moments_centroid.x
        v = y_grid - moms.moments_centroid.y

    # Whiten with the symmetric square root of inv(M) via closed-form 2x2 SPD
    # formula (exact to machine precision without scipy.linalg.sqrtm).
    det = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
    inv_a = M[1, 1] / det
    inv_d = M[0, 0] / det
    inv_b = -M[0, 1] / det
    s = np.sqrt(1.0 / det)
    norm = np.sqrt(inv_a + inv_d + 2.0 * s)
    sqrt_inv_M = np.array([[inv_a + s, inv_b], [inv_b, inv_d + s]]) / norm
    std_pos = np.einsum("ij,jqp->iqp", sqrt_inv_M, np.array([u, v]))
    std_x, std_y = std_pos[0], std_pos[1]

    weight = np.exp(-0.5 * (std_x**2 + std_y**2))
    image_weight = weight * image
    normalization = np.sum(image_weight)

    def _m(p, q):
        return np.sum(image_weight * std_x**p * std_y**q) / normalization

    fourth_moment_1 = _m(4, 0) - _m(0, 4)
    fourth_moment_2 = 2 * (_m(1, 3) + _m(3, 1))
    return fourth_moment_1, fourth_moment_2, moms.moments_rho4


# One HSM shape row per object, in this order; ``_hsm_columns`` names them.
_HSM_ROW = ("G1", "G2", "SIGMA", "FLAG", "M4_1", "M4_2", "RHO4")


def _failed_shapes(n_obj):
    """HSM shape rows of ``n_obj`` objects without a stamp: NaN and flagged."""
    shapes = np.full((n_obj, len(_HSM_ROW)), np.nan)
    shapes[:, _HSM_ROW.index("FLAG")] = 1
    return shapes


def _hsm_row(image, moms, wcs=None):
    """HSM shape row for one object, ordered as ``_HSM_ROW``."""
    return [
        moms.observed_shape.g1,
        moms.observed_shape.g2,
        moms.moments_sigma,
        int(bool(moms.error_message)),
        *_fourth_moments(image, moms, wcs),
    ]


def _hsm_columns(shapes, obj):
    """Named ``HSM_*_<obj>`` columns from HSM shape rows.

    @sc [label:schema] hsm-column-grammar
    The only place the ``_HSM_ROW`` slot order meets the column grammar:
    sigma is stored as ``T`` (``cs_util.size.sigma_to_T``), ``FLAG`` as int,
    the fourth moments under ``M4_1``/``M4_2``/``RHO4``. Every writer in this
    module (single-epoch, validation, multi-epoch) goes through here.

    Parameters
    ----------
    shapes : numpy.ndarray
        Shape rows, ``(n_obj, len(_HSM_ROW))`` or a single ``(len(_HSM_ROW),)``
        row; a single row yields Python scalars.
    obj : str
        Object token: ``"PSF"``, ``"PSF_GAL"``, ``"PSF_GAL_ZEROFLUX"`` or
        ``"STAR"``.

    Returns
    -------
    dict
        Column name -> values.

    """
    from cs_util import size as cs_size

    shapes = np.asarray(shapes)
    col = {name: shapes[..., i] for i, name in enumerate(_HSM_ROW)}
    out = {
        f"HSM_G1_{obj}": col["G1"],
        f"HSM_G2_{obj}": col["G2"],
        f"HSM_T_{obj}": cs_size.sigma_to_T(col["SIGMA"]),
        f"HSM_FLAG_{obj}": col["FLAG"].astype(int),
        f"HSM_M4_1_{obj}": col["M4_1"],
        f"HSM_M4_2_{obj}": col["M4_2"],
        f"HSM_RHO4_{obj}": col["RHO4"],
    }
    if shapes.ndim == 1:
        out = {key: np.asarray(val).item() for key, val in out.items()}
    return out


def psfex_monomials(groups, degrees):
    """Exponents of PSFEx's polynomial terms, in its basis order.

    PSFEx enumerates terms as an odometer over the context dimensions in
    ``PSFVAR_KEYS`` order: the first dimension's exponent is raised while its
    group's degree budget allows, otherwise it is reset to zero and the next
    dimension is raised. For one group of (x, y) at degree 2 this is
    1, x, x², y, xy, y².

    Parameters
    ----------
    groups : list of int
        1-based group of each context dimension (``POLGRPn``)
    degrees : list of int
        Degree of each group (``POLDEGn``)

    Returns
    -------
    numpy.ndarray
        ``(n_terms, n_dim)`` exponents

    """
    budget = list(degrees)
    expo = [0] * len(groups)
    terms = [tuple(expo)]
    while True:
        for dim, grp in enumerate(groups):
            if budget[grp - 1] > 0:
                expo[dim] += 1
                budget[grp - 1] -= 1
                break
            budget[grp - 1] += expo[dim]
            expo[dim] = 0
        else:
            return np.array(terms)
        terms.append(tuple(expo))


def reserve_star_stats(star_shapes, psf_shapes):
    """Reserve-Star Statistics.

    Summarise how well a CCD's PSF model predicts its reserve stars, the
    held-out split PSFEx did not fit.

    @sc [decision:star_selection_psf.psf_reserve_gate]
    Only stars whose star and PSF HSM moments both succeeded count. A star's
    ellipticity residual is the modulus ``|g_star - g_psf|`` of the
    reduced-shear difference, its size residual ``|T_star - T_psf| / T_star``.
    The CCD is summarised by their medians, which a few odd stars (a blend, a
    cosmic ray) do not move and a model fitted to galaxies or damaged stars
    does.

    Parameters
    ----------
    star_shapes, psf_shapes : numpy.ndarray
        HSM shape rows (``_HSM_ROW``) of the reserve stars and of the PSF
        model at their positions, ``(n_star, len(_HSM_ROW))``.

    Returns
    -------
    tuple
        ``(n, median_dg, median_dT)``; the medians are NaN when ``n`` is 0.

    """
    star = _hsm_columns(star_shapes, "STAR")
    psf = _hsm_columns(psf_shapes, "PSF")
    ok = (star["HSM_FLAG_STAR"] == 0) & (psf["HSM_FLAG_PSF"] == 0)
    if not ok.any():
        return 0, np.nan, np.nan
    dg = np.hypot(
        star["HSM_G1_STAR"] - psf["HSM_G1_PSF"],
        star["HSM_G2_STAR"] - psf["HSM_G2_PSF"],
    )[ok]
    t_star = star["HSM_T_STAR"][ok]
    dT = np.abs(t_star - psf["HSM_T_PSF"][ok]) / t_star
    return int(ok.sum()), float(np.median(dg)), float(np.median(dT))


def reserve_gate_passes(n, median_dg, median_dT, max_dg, max_dT, ref_n=0):
    """Reserve-Star Gate Verdict.

    @sc [decision:star_selection_psf.psf_reserve_gate]
    A CCD's PSF model passes when neither median residual of
    :func:`reserve_star_stats` exceeds its threshold. A model no reserve star
    can measure (``n`` is 0) fails: nothing vouches for it.

    When ``ref_n > 0``, thresholds for sparse CCDs with ``n < ref_n`` widen by
    ``sqrt(ref_n / max(n, 3))`` to track the finite-sample scatter of the
    sample median (e.g., under a 90/10 train/reserve split) while clamping the
    widening factor below ``n = 3`` so severely broken models with 1–2 reserve
    stars are still rejected. CCDs with ``n >= ref_n`` use ``max_dg`` and
    ``max_dT`` unchanged.

    Returns
    -------
    bool
        ``True`` if the model passes

    """
    if n <= 0:
        return False
    scale = (
        float(np.sqrt(max(1.0, ref_n / max(n, 3))))
        if ref_n and ref_n > 0
        else 1.0
    )
    return bool(median_dg <= max_dg * scale and median_dT <= max_dT * scale)


def true_psf_path(exp_name, ccd):
    """The image simulation's input PSF model for one exposure and CCD.

    Image-simulation diagnostic: with ``SP_TRUE_PSF_DIR`` set to a directory of
    the simulation's input ``.psf`` files (``*-<exposure>-<ccd>.psf``), the
    multi-epoch shape measurement renders each epoch's PSF from the input model
    instead of the fitted one. The fitted model still decides which epochs are
    kept, so both runs measure the same epochs. The validation pass evaluates
    the galaxies' PSF at the held-out stars from the input model too, so the
    variable is set for the exposures as for the tiles.
    """
    directory = os.environ["SP_TRUE_PSF_DIR"]
    paths = glob.glob(f"{directory}/*-{exp_name}-{ccd}.psf")
    if len(paths) != 1:
        raise FileNotFoundError(
            f"{len(paths)} input PSF models for exposure {exp_name}, CCD {ccd}"
            f" in {directory}"
        )
    return paths[0]


def load_tile_sed(
    data, tile, frostz_sed, w_log, *, chromatic=False, dust_map=None
):
    """The observed colour of every tile object, for a PSF model with a colour term.

    Objects with a valid frostz colour keep their own ``B_LN``, ``V_DCR`` and
    ``B_LN_HSC_G`` (dereddened, above the Milky Way); objects without one (and every object on
    a chromatic run without a ``frostz_sed`` file) take the five-band
    shear-sample mean at their dereddened r-band magnitude (``MAG_AUTO - A_r``).
    When ``dust_map`` is given, the chosen intrinsic moments are reddened by
    the line-of-sight Milky Way ``E(B-V)`` so the PSF is evaluated at the
    observed spectrum arriving at the telescope.

    Parameters
    ----------
    data : numpy.ndarray
        The tile catalogue's rows.
    tile : str
        Tile number.
    frostz_sed : str or None
        The tile's ``frostz_sed`` file; empty when photo-z did not run or the
        PSF model has no colour term.
    w_log : logging.Logger
    chromatic : bool, optional
        When ``True`` and ``frostz_sed`` is empty, return the r-magnitude
        fallback colours for every object instead of ``None``.
    dust_map : str or Path or None, optional
        HEALPix SFD ``E(B-V)`` FITS map. Empty or ``None`` (as on simulated
        tiles) applies no Galactic reddening.

    Returns
    -------
    dict of numpy.ndarray or None
        ``b_ln``, ``v_dcr_45``, ``b_ln_hsc_g``, ``b_ln_hsc_z``, ``valid`` (and ``ebv`` when ``dust_map`` is
        given) per row; ``None`` for a PSF model without a colour term.
    """
    if not frostz_sed and not chromatic:
        return None
    from shapepipe.modules.jax_psf_package.colour_term import (
        galaxy_fallback_spectral_moments,
        redden_moments,
    )

    names = data if isinstance(data, dict) else data.dtype.names
    mag_r = data["MAG_AUTO"] if (names is not None and "MAG_AUTO" in names) else None
    n_obj = len(data["NUMBER"]) if isinstance(data, dict) else len(data)

    ebv = None
    if dust_map:
        from shapepipe.modules.tractor_package.tile import lookup_ebv

        if n_obj == 0:
            ebv = np.zeros(0, dtype=np.float64)
        elif names is not None and "XWIN_WORLD" in names and "YWIN_WORLD" in names:
            ebv = np.asarray(
                lookup_ebv(data["XWIN_WORLD"], data["YWIN_WORLD"], dust_map),
                dtype=np.float64,
            )
            ebv = np.where(np.isfinite(ebv), ebv, 0.0)
        else:
            raise KeyError(
                f"Tile catalogue for {tile} lacks XWIN_WORLD/YWIN_WORLD "
                "required to look up Galactic E(B-V)"
            )

    mag_r_fb = mag_r
    if mag_r is not None and ebv is not None:
        from shapepipe.modules.tractor_package.constants import EXT_COEFF

        mr = np.asarray(mag_r, dtype=np.float64)
        ok_m = np.isfinite(mr) & (mr > 0.0) & (mr < 50.0)
        mag_r_fb = np.where(ok_m, mr - EXT_COEFF["r"] * ebv, mr)

    moments = galaxy_fallback_spectral_moments(mag_r_fb, n=n_obj)
    n_own = 0
    if frostz_sed:
        from shapepipe.modules.frostz_package import load_frostz_sed

        sed = load_frostz_sed(frostz_sed, data, tile)
        own = (
            np.asarray(sed["valid"], dtype=bool)
            & np.isfinite(sed["b_ln"])
            & np.isfinite(sed["v_dcr_45"])
        )
        n_own = int(own.sum())
        moments = {
            name: np.where(own & np.isfinite(sed[name]), sed[name], mean)
            for name, mean in moments.items()
        }

    if ebv is not None:
        moments = redden_moments(moments, ebv)

    dust_note = (
        f", mean E(B-V)={float(np.mean(ebv)):.4f}"
        if (ebv is not None and n_obj > 0)
        else ""
    )
    if not frostz_sed:
        w_log.info(
            f"chromatic PSF fallback colour for tile {tile}: "
            f"0/{n_obj} own, {n_obj} from r-magnitude table{dust_note}"
        )
    else:
        w_log.info(
            f"frostz chromatic SED for tile {tile}: "
            f"own={n_own}/{n_obj}, fallback={n_obj - n_own}{dust_note}"
        )

    out = dict(moments, valid=np.ones(n_obj, dtype=bool))
    if ebv is not None:
        out["ebv"] = ebv
    return out


@functools.lru_cache(maxsize=256)
def _load_psfex_cached(dotpsfpath, mtime_ns, size):
    """Read and cache one PSFEx ``.psf`` file's header, basis and star-field arrays."""
    with fits.open(dotpsfpath) as hdu_list:
        psf_model = hdu_list[1]
        hdr = psf_model.header.copy()
        basis = (
            np.array(psf_model.data)[0][0].copy()
            if psf_model.data is not None and len(psf_model.data) > 0
            else None
        )
        sf_grids = (
            np.array(hdu_list["STAR_FIELD"].data, copy=True)
            if "STAR_FIELD" in hdu_list else None
        )
        sf_stamps = (
            np.asarray(hdu_list["STAR_FIELD_STAMPS"].data, dtype=np.float64).copy()
            if "STAR_FIELD_STAMPS" in hdu_list else None
        )
    return hdr, basis, sf_grids, sf_stamps


def evaluate_psfex(
    dotpsfpath,
    pos,
    *,
    star_thresh,
    chi2_thresh,
    offsets=None,
    reserve_verdict=False,
    star_field_slot=GALAXY_SLOT,
    chrom_sed=None,
    w_log=None,
):
    """PSFEx model stamps at CCD positions, or the sentinel of a declining gate.

    The evaluation behind :meth:`PSFExInterpolator.interpsfex`, which documents
    the parameters and the gates; ``star_thresh`` and ``chi2_thresh`` are the
    interpolator's settings of the same name. ``pos`` are 1-indexed CCD pixels, as SExtractor's ``XWIN_IMAGE``.
    """
    try:
        st = os.stat(dotpsfpath)
    except OSError:
        return FILE_NOT_FOUND

    try:
        hdr, PSF_basis, sf_grids, sf_stamps = _load_psfex_cached(
            dotpsfpath, st.st_mtime_ns, st.st_size
        )
    except OSError as err:
        if w_log is not None:
            w_log.info(f"Psf model file {dotpsfpath} empty or corrupt.")
            w_log.info(f"Error: {err=}, {type(err)=}")
        raise

    # Check number of stars used to compute the PSF
    if hdr["ACCEPTED"] < star_thresh:
        return NOT_ENOUGH_STARS
    if hdr["CHI2"] > chi2_thresh:
        return BAD_CHI2
    if reserve_verdict and not hdr.get("RSV_OK", True):
        return BAD_RESERVE

    sampling = hdr["PSF_SAMP"]
    lanczos_a = int(hdr.get("JPSF_LA", 3))
    n_grp = hdr.get("POLNGRP", 1)
    degs = [hdr.get(f"POLDEG{grp + 1}") or 0 for grp in range(n_grp)]
    if hdr.get("POLNAXIS") == 0 or all(deg == 0 for deg in degs):
        # Constant PSF model: PSF_basis may be 2D (ny, nx) or 3D (1, ny, nx).
        base = PSF_basis if PSF_basis.ndim == 2 else PSF_basis[0]
        PSFs = np.repeat(base[None, :, :], len(pos), axis=0)
        return native_psf_stamps(
            PSFs, sampling, offsets, lanczos_a=lanczos_a
        )

    context = np.column_stack(
        [
            (pos[:, idx] - hdr[f"POLZERO{idx + 1}"]) / hdr[f"POLSCAL{idx + 1}"]
            for idx in range(2)
        ]
    )
    expo = psfex_monomials(
        [hdr.get(f"POLGRP{idx + 1}", 1) for idx in range(2)], degs
    )
    coeffs = np.prod(context[:, None, :] ** expo[None], axis=2)

    # compute interpolated PSF
    PSFs = np.sum(coeffs[:, :, None, None] * PSF_basis[None], axis=1)
    if sf_grids is not None:
        PSFs = PSFs + _eval_star_field(
            sf_grids, sf_stamps, hdr, dotpsfpath, pos, star_field_slot
        )

    if chrom_sed is not None:
        chrom_mode = str(hdr.get("JPSF_CM", "none")).strip().lower()
        if chrom_mode in ("", "none") or sf_stamps is None:
            raise ValueError(
                f"Chromatic SED evaluation requested for {dotpsfpath}, "
                f"but PSF lacks active chromaticity (JPSF_CM={hdr.get('JPSF_CM')!r}, "
                f"has_stamps={sf_stamps is not None})"
            )
        from shapepipe.modules.jax_psf_package.colour_term import (
            evaluate_chromatic_3_from_header,
            focal_plane_arcmin,
        )

        b_ln, v_dcr, c_valid = chrom_sed
        ccd_id = _ccd_id_from_path(dotpsfpath)
        xa_arcmin, ya_arcmin = focal_plane_arcmin(ccd_id, pos)
        delta3 = evaluate_chromatic_3_from_header(
            hdr, b_ln, v_dcr, c_valid, xa_arcmin, ya_arcmin
        )
        PSFs = PSFs + np.einsum("ni,ijk->njk", delta3, sf_stamps[:3])

    return native_psf_stamps(PSFs, sampling, offsets, lanczos_a=lanczos_a)


def evaluate_galaxy_psf(
    dotpsfpath,
    exp_name,
    ccd,
    pos,
    *,
    held_out=False,
    reference_flux=False,
    offsets=None,
    w_log=None,
    **settings,
):
    """Stamps of the PSF galaxies receive on one CCD, or the sentinel of a
    declining gate.

    The model at ``dotpsfpath`` in its :func:`galaxy_slot`, or the image
    simulation's input model (:func:`true_psf_path`) where the gates accept the
    one at ``dotpsfpath``. ``settings`` are :func:`evaluate_psfex`'s remaining
    arguments.
    """
    true_psf = bool(os.environ.get("SP_TRUE_PSF_DIR"))
    psfs = evaluate_psfex(
        dotpsfpath,
        pos,
        offsets=offsets,
        star_field_slot=(
            GALAXY_SLOT if true_psf else galaxy_slot(held_out, reference_flux)
        ),
        w_log=w_log,
        **settings,
    )
    if isinstance(psfs, str) or not true_psf:
        return psfs
    return evaluate_psfex(
        true_psf_path(exp_name, ccd),
        pos,
        star_thresh=0,
        chi2_thresh=np.inf,
        offsets=offsets,
        star_field_slot=galaxy_slot(reference_flux=reference_flux),
        w_log=w_log,
    )


class PSFExInterpolator(object):
    """The PSFEx Interpolator Class.

    This class uses a PSFEx output file to compute the PSF at desired
    positions.

    Parameters
    ----------
    dotpsf_path : str
        Path to PSFEx output file; can be `None` in multi-epoch mode
    galcat_path : str
        Path to SExtractor-like galaxy catalogue
    output_path : str
        Path to folder where output PSFs should be written
    img_number : str
        File number string
    w_log : logging.Logger
        Logging instance
    pos_params : list, optional
        Desired position parameters, ff provided, there should be exactly two,
        and they must also be present in the galaxy catalogue; otherwise,
        they are read directly from the ``.psf`` file.
    get_shapes : bool
        If ``True`` will compute shapes for the PSF model
    star_thresh : int
        Threshold of stars under which the PSF is not interpolated
    thresh_chi2 : int
        Threshold for chi squared
    stamp_phase : bool
        If ``True``, render each PSF at the sub-pixel phase of the stamp it is
        compared with or fitted against, rather than centred; see
        :meth:`_stamp_offsets` and :meth:`process_me`
    reserve_gate : dict, optional
        Thresholds of the reserve-star gate, the ``max_dg`` and ``max_dT``
        arguments of :func:`reserve_gate_passes`, applied by the
        validation pass; ``None`` measures the reserve stars without judging
        the model. See :meth:`_judge_reserve`.
    frostz_sed : str, optional
        The tile's ``frostz_sed`` file. Its ``B_LN`` and ``V_DCR`` set the
        colour at which each galaxy's PSF is evaluated, for a model with a
        colour term.
    galaxies_held_out : bool, optional
        If ``True``, galaxies receive the model fitted without the held-out
        stars; the validation pass then records that model as theirs.

    """

    def __init__(
        self,
        dotpsf_path,
        galcat_path,
        output_path,
        img_number,
        w_log,
        pos_params=None,
        get_shapes=True,
        star_thresh=20,
        chi2_thresh=2,
        stamp_phase=True,
        reserve_gate=None,
        frostz_sed=None,
        gaia_cat=None,
        galaxies_held_out=False,
        chromatic_psf=False,
        dust_map=None,
        save_stamps=True,
    ):

        # Path to PSFEx output file
        self._dotpsf_path = dotpsf_path
        if not isinstance(dotpsf_path, type(None)) and not os.path.isfile(
            dotpsf_path
        ):
            raise ValueError(f"Cound not find file {dotpsf_path}.")

        # Path to catalogue containing galaxy positions
        if os.path.isfile(galcat_path):
            self._galcat_path = galcat_path
        else:
            raise ValueError(f"Cound not find file {galcat_path}.")

        # Path to output file to be written
        self._output_path = output_path + "/galaxy_psf"
        # Path to output file to be written for validation
        self._output_path_validation = output_path + "/validation_psf"
        # if required, compute and save shapes
        self._compute_shape = get_shapes
        # Number of stars under which we don't interpolate the PSF
        self._star_thresh = star_thresh

        self._chi2_thresh = chi2_thresh

        self._stamp_phase = stamp_phase
        self._reserve_gate = reserve_gate
        self._frostz_sed = frostz_sed or None
        self._gaia_cat = gaia_cat or None
        self._galaxies_held_out = galaxies_held_out
        self._chromatic_psf = bool(chromatic_psf)
        self._dust_map = dust_map or None
        self._save_stamps = bool(save_stamps)

        # Logging
        self._w_log = w_log

        # handle provided, but empty pos_params (for use within
        # CosmoStat's ShapePipe)
        if pos_params:
            if not len(pos_params) == 2:
                raise ValueError(
                    f"{len(pos_params)} position parameters were passed on; "
                    + "there should be exactly two."
                )
            self._pos_params = pos_params
        else:
            self._pos_params = None
        self.gal_pos = None
        self.interp_PSFs = None
        self.galaxy_PSFs = None
        self.galaxy_zeroflux_PSFs = None

        self._img_number = img_number

    def process(self):
        """Process.

        Process the PSF interpolation single-epoch run.

        """
        if self.gal_pos is None:
            self._get_galaxy_positions()

        if self.interp_PSFs is None:
            self._interpolate(galaxy_slot(self._galaxies_held_out))

        if isinstance(self.interp_PSFs, str) and self.interp_PSFs == NOT_ENOUGH_STARS:
            self._w_log.info(
                "Not enough stars to interpolate the psf in the file "
                + f"{self._dotpsf_path}."
            )
        elif isinstance(self.interp_PSFs, str) and self.interp_PSFs == BAD_CHI2:
            self._w_log.info(
                f"Bad chi2 for the psf model in the file {self._dotpsf_path}."
            )
        elif (
            isinstance(self.interp_PSFs, str)
            and self.interp_PSFs == FILE_NOT_FOUND
        ):
            self._w_log.info(f"Psf model file {self._dotpsf_path} not found.")
        else:
            if self._compute_shape:
                self._get_psfshapes(
                    local_wcs_list(self._galcat_wcs(), self.gal_pos)
                )

            self._write_output()

    def _get_position_parameters(self):
        """Get Position Parameters.

        Read position parameters from ``.psf`` file.

        """
        dotpsf = file_io.FITSCatalogue(self._dotpsf_path)
        dotpsf.open()
        self._pos_params = [
            dotpsf.get_header()["POLNAME1"],
            dotpsf.get_header()["POLNAME2"],
        ]
        dotpsf.close()

    def _get_galaxy_positions(self):
        """Get Galaxy Positions.

        Extract galaxy positions from galaxy catalogue.

        """
        if self._pos_params is None:
            self._get_position_parameters()

        galcat = file_io.FITSCatalogue(self._galcat_path, SEx_catalogue=True)
        galcat.open()

        try:
            data = galcat.get_data()
            x_col = data[self._pos_params[0]]
            y_col = data[self._pos_params[1]]
            self.gal_pos = (
                np.column_stack([x_col, y_col]).astype(float)
                if len(x_col) > 0
                else np.empty((0, 2), dtype=float)
            )
            self._w_log.info(
                f"Read {self.gal_pos.shape[0]} positions from galaxy catalog"
            )

        except KeyError as detail:
            # extract erroneous position parameter from original exception
            err_pos_param = detail.args[0][4:-15]
            pos_param_err = (
                f"Required position parameter {err_pos_param}"
                + "was not found in galaxy catalog. Leave "
                + "pos_params (or EXTRA_CODE_OPTION) blank to "
                + "read them from .psf file."
            )
            raise KeyError(pos_param_err)
        galcat.close()

    def interpsfex(
        self,
        dotpsfpath,
        pos,
        offsets=None,
        reserve_verdict=False,
        star_field_slot=GALAXY_SLOT,
        chrom_sed=None,
    ):
        """Interpolate PSFEx.

        Use PSFEx generated model to perform spatial PSF interpolation, and
        return the PSFs as native-pixel stamps whatever the model's sampling
        (``PSF_SAMP``); see :func:`native_psf_stamps`.

        @sc [decision:star_selection_psf.psf_rendering]

        @sc [decision:star_selection_psf.psf_acceptance_thresholds,label:gate] psf-gate-path-specific-output
        Validation logs a rejected gate and skips writing validation output;
        the multi-epoch science path logs the same sentinel and skips that CCD
        so affected objects lose its epoch.

        @sc [decision:star_selection_psf.psf_reserve_gate,label:gate] reserve-verdict-from-validation
        The reserve-star verdict is decided once, by the validation pass
        (:meth:`_judge_reserve`), and lives in the ``.psf`` header as
        ``RSV_OK``; the multi-epoch path reads it here and never re-judges. A
        header without ``RSV_OK`` was not judged and passes.

        Parameters
        ----------
        dotpsfpath : str
            Path to ``.psf`` file (PSFEx output)
        pos : numpy.ndarray
            Positions where the PSF model should be evaluated
        offsets : numpy.ndarray, optional
            ``(N, 2)`` sub-pixel ``(dx, dy)`` of each PSF centre from its
            stamp centre; ``None`` centres every stamp
        reserve_verdict : bool, optional
            If ``True``, also decline a model whose header carries a failed
            reserve-star verdict (``RSV_OK = F``)
        star_field_slot : int, optional
            For a model with a star field
            (:mod:`~shapepipe.modules.psfex_reg_package.star_field`), which of
            its ``*_SLOT`` to evaluate (default ``GALAXY_SLOT``)

        Returns
        -------
        numpy.ndarray or str
            Array of native-pixel PSF stamps, one per requested position, or
            the sentinel of the gate that declined the model

        """
        return evaluate_psfex(
            dotpsfpath,
            pos,
            star_thresh=self._star_thresh,
            chi2_thresh=self._chi2_thresh,
            offsets=offsets,
            reserve_verdict=reserve_verdict,
            star_field_slot=star_field_slot,
            chrom_sed=chrom_sed,
            w_log=self._w_log,
        )

    def _interpolate(self, star_field_slot, chrom_sed=None):
        """Interpolate.

        Run Sheldon and Rykoff's PSFEx interpolator method at the desired
        positions. ``star_field_slot`` is passed to :meth:`interpsfex`.

        """
        self.interp_PSFs = self.interpsfex(
            self._dotpsf_path,
            self.gal_pos,
            offsets=self._stamp_offsets() if self._stamp_phase else None,
            star_field_slot=star_field_slot,
            chrom_sed=chrom_sed,
        )

    def _interpolate_galaxy_psf(self, chrom_sed=None, reference_flux=False):
        """The PSF galaxies receive (:func:`evaluate_galaxy_psf`), at the
        desired positions."""
        exp, _, ccd = self._img_number.lstrip("-").rpartition("-")
        return evaluate_galaxy_psf(
            self._dotpsf_path,
            exp,
            ccd,
            self.gal_pos,
            held_out=self._galaxies_held_out,
            reference_flux=reference_flux,
            offsets=self._stamp_offsets() if self._stamp_phase else None,
            star_thresh=self._star_thresh,
            chi2_thresh=self._chi2_thresh,
            chrom_sed=chrom_sed,
            w_log=self._w_log,
        )

    def _stamp_offsets(self):
        """Stamp Offsets.

        Sub-pixel offsets of the catalogue positions from the centres of the
        catalogue's SExtractor ``VIGNET`` stamps, which are what the PSF is
        compared with on the single-exposure paths: validation measures star
        ``VIGNET`` and PSF with HSM side by side, each with the local WCS at
        the star's ``XWIN_IMAGE``. Rendered at that offset, the PSF stamp is
        the model's image of the star as sampled in its ``VIGNET``, which is
        also how PSFEx maps its model onto a training star. The positions must
        be 1-indexed image coordinates (``XWIN_IMAGE``, ``YWIN_IMAGE``); see
        :func:`sextractor_vignet_offsets`.

        Returns
        -------
        numpy.ndarray
            ``(N, 2)`` ``(dx, dy)`` offsets in pixels.

        """
        galcat = file_io.FITSCatalogue(self._galcat_path, SEx_catalogue=True)
        galcat.open()
        data = galcat.get_data()
        barycentre = np.column_stack((data["X_IMAGE"], data["Y_IMAGE"]))
        galcat.close()
        return sextractor_vignet_offsets(self.gal_pos, barycentre)

    def _get_psfshapes(self, wcs_list=None):
        """Get PSF Shapes.

        Compute shapes of PSF at galaxy positions using HSM.

        Parameters
        ----------
        wcs_list : list of galsim.BaseWCS, optional
            Local WCS at each object position (see :func:`local_wcs_list`). When
            provided, HSM adaptive moments are measured directly in world
            coordinates (``use_sky_coords=True``), so the ``g1``/``g2``/``sigma``
            returned are already in sky coordinates and need no post-hoc
            rotation. When ``None``, moments are measured in the pixel frame.

        Notes
        -----
        In addition to the second-moment shape, the spin-2 fourth-moment
        combinations and galsim's spin-0 ``moments_rho4`` are stored (the
        ``M4_1``, ``M4_2``, ``RHO4`` slots of ``_HSM_ROW``). With a ``wcs_list`` these are computed in the
        world frame so they are invariant to the CCD orientation; see
        :func:`_fourth_moments`.

        """
        self.psf_shapes = _compute_psf_shapes_batch(self.interp_PSFs, wcs_list)

    def _write_output(self):
        """Write Output.

        Save computed PSFs to a FITS file.

        """
        output = file_io.FITSCatalogue(
            self._output_path + self._img_number + ".fits",
            open_mode=file_io.BaseCatalogue.OpenMode.ReadWrite,
            SEx_catalogue=True,
        )

        if self._compute_shape:
            data = {
                "VIGNET": self.interp_PSFs,
                **_hsm_columns(self.psf_shapes, "PSF"),
            }
        else:
            data = {"VIGNET": self.interp_PSFs}
        output.save_as_fits(data, sex_cat_path=self._galcat_path)

    def process_validation(self, psfex_cat_path=None):
        """Process Validation.

        Measure the validation stars and three PSFs at each of them, rendered at
        the star's position, sub-pixel phase and colour:

        - ``interp_PSFs``, the model fitted without the reserve; this feeds the
          validation gate;
        - ``galaxy_PSFs``, the model galaxies receive, at the reference
          magnitude ``interp_PSFs`` is evaluated at, so that the two differ by
          the pull of the reserve alone;
        - ``galaxy_zeroflux_PSFs``, the model galaxies receive as
          :meth:`process_me` evaluates it, in the zero-flux limit of the
          brighter-fatter effect.

        The last two are equal for a model without flux dependence. With
        ``galaxies_held_out`` the model galaxies receive is ``interp_PSFs``'s,
        and with ``SP_TRUE_PSF_DIR`` it is the simulation's input model
        (:func:`evaluate_galaxy_psf`). Otherwise all three are equal for a model
        without a ``STAR_FIELD``. A given model that depends on flux and lacks
        the reference-magnitude slot leaves ``galaxy_PSFs`` ``None`` and its
        moments NaN, flagged as failed.

        Parameters
        ----------
        psfex_cat_path : str, optional
            Path to PSFEx catalogue (omitted in standalone zero-PSFEx modes)

        """
        if psfex_cat_path is not None and not os.path.isfile(psfex_cat_path):
            raise ValueError(f"Cound not find file {psfex_cat_path}.")

        if self.gal_pos is None:
            self._get_galaxy_positions()

        if self.interp_PSFs is None:
            chrom_sed = None
            if self._gaia_cat:
                from shapepipe.modules.jax_psf_package.colour_term import (
                    gaia_star_spectral_moments,
                    load_exposure_gaia_colours,
                )

                cat_tmp = file_io.FITSCatalogue(self._galcat_path, SEx_catalogue=True)
                cat_tmp.open()
                data_tmp = cat_tmp.get_data()
                ra_s = np.copy(data_tmp["XWIN_WORLD"])
                dec_s = np.copy(data_tmp["YWIN_WORLD"])
                mag_s = np.copy(data_tmp["MAG_AUTO"])
                cat_tmp.close()
                bp_rp = load_exposure_gaia_colours(
                    self._gaia_cat, ra_s, dec_s, w_log=self._w_log
                )
                chrom_sed = gaia_star_spectral_moments(bp_rp, mag_r=mag_s)
            self.galaxy_zeroflux_PSFs = self._interpolate_galaxy_psf(chrom_sed)
            try:
                self.galaxy_PSFs = self._interpolate_galaxy_psf(
                    chrom_sed, reference_flux=True
                )
            except MissingStarFieldSlot as err:
                self._w_log.warning(f"No HSM_*_PSF_GAL moments: {err}")
            self._interpolate(HELD_OUT_SLOT, chrom_sed)

        if isinstance(self.interp_PSFs, str) and self.interp_PSFs == NOT_ENOUGH_STARS:
            self._w_log.info(
                "Not enough stars to interpolate the psf in the file "
                + f"{self._dotpsf_path}."
            )
        elif isinstance(self.interp_PSFs, str) and self.interp_PSFs == BAD_CHI2:
            self._w_log.info(
                f"Bad chi2 for the psf model in the file {self._dotpsf_path}."
            )
        elif (
            isinstance(self.interp_PSFs, str)
            and self.interp_PSFs == FILE_NOT_FOUND
        ):
            self._w_log.info(f"Psf model file {self._dotpsf_path} not found.")
        else:
            star_cat = file_io.FITSCatalogue(
                self._galcat_path,
                SEx_catalogue=True,
            )
            star_cat.open()
            raw_cat = star_cat.get_data()
            star_dict = {}
            star_vign = np.copy(raw_cat["VIGNET"])
            star_dict["NUMBER"] = np.copy(raw_cat["NUMBER"])
            star_dict["X"] = np.copy(raw_cat["XWIN_IMAGE"])
            star_dict["Y"] = np.copy(raw_cat["YWIN_IMAGE"])
            star_dict["RA"] = np.copy(raw_cat["XWIN_WORLD"])
            star_dict["DEC"] = np.copy(raw_cat["YWIN_WORLD"])
            star_dict["MAG"] = np.copy(raw_cat["MAG_AUTO"])
            star_dict["SNR"] = np.copy(raw_cat["SNR_WIN"])
            star_names = set(raw_cat.dtype.names or ())
            if "GAIA_BINARY" in star_names:
                star_dict["GAIA_BINARY"] = np.asarray(
                    raw_cat["GAIA_BINARY"], dtype=np.int16
                ).copy()
            else:
                star_dict["GAIA_BINARY"] = np.zeros(
                    len(star_dict["NUMBER"]), dtype=np.int16
                )
            star_cat.close()

            wcs_list = local_wcs_list(
                self._galcat_wcs(),
                np.column_stack((star_dict["X"], star_dict["Y"])),
            )

            self._get_psfshapes(wcs_list)
            self.galaxy_psf_shapes = (
                _failed_shapes(len(self.gal_pos))
                if self.galaxy_PSFs is None
                else _compute_psf_shapes_batch(self.galaxy_PSFs, wcs_list)
            )
            self.galaxy_zeroflux_psf_shapes = _compute_psf_shapes_batch(
                self.galaxy_zeroflux_PSFs, wcs_list
            )
            self._get_starshapes(
                without_star_sky(
                    star_vign,
                    np.column_stack((star_dict["X"], star_dict["Y"])),
                    self._dotpsf_path,
                ),
                wcs_list,
            )

            if self._judge_reserve(star_dict.get("GAIA_BINARY")):
                self._write_output_validation(star_dict)

    def _judge_reserve(self, gaia_binary=None):
        """Judge Reserve Stars.

        Measure the reserve stars against the PSF model
        (:func:`reserve_star_stats`), record the statistics in the ``.psf``
        header and, with a ``reserve_gate``, judge the model.

        @sc [decision:star_selection_psf.psf_reserve_gate]
        Reserve stars are the held-out certain single stars
        (``GAIA_BINARY`` = 0); binaries (1) and stars not certainly single (2,
        which enter the PSF shape fit) stay out.
        The header gains ``RSV_N``, ``RSV_DG`` and ``RSV_DT`` (the star count
        and median residuals) and, when the gate is configured, the verdict
        ``RSV_OK``, which the multi-epoch pass obeys (see
        :meth:`interpsfex`). A rejected model gets no validation output, as
        for the other acceptance gates, so its stars stay out of the star
        catalogue and its CCD out of the validated-PSF maps. A model given
        with ``SP_GIVEN_PSF_DIR`` keeps the verdict in its header.

        Returns
        -------
        bool
            ``False`` if the gate rejects the model, ``True`` otherwise

        """
        if os.environ.get("SP_GIVEN_PSF_DIR"):
            return fits.getheader(self._dotpsf_path, 1).get("RSV_OK", True)
        if gaia_binary is not None:
            certain_single = np.asarray(gaia_binary) == 0
            n, median_dg, median_dT = reserve_star_stats(
                self.star_shapes[certain_single],
                self.psf_shapes[certain_single],
            )
        else:
            n, median_dg, median_dT = reserve_star_stats(
                self.star_shapes, self.psf_shapes
            )
        # FITS headers hold no NaN: the medians are written when defined
        cards = {"RSV_N": (n, "reserve stars with valid HSM moments")}
        if n:
            cards["RSV_DG"] = (median_dg, "median |g_star - g_psf|")
            cards["RSV_DT"] = (median_dT, "median |T_star - T_psf| / T_star")
        passed = True
        if self._reserve_gate is not None:
            passed = reserve_gate_passes(
                n, median_dg, median_dT, **self._reserve_gate
            )
            cards["RSV_OK"] = (passed, "PSF model passes the reserve-star gate")
        with fits.open(self._dotpsf_path, mode="update") as hdu_list:
            hdu_list[1].header.update(cards)

        verdict = (
            "not judged" if self._reserve_gate is None
            else "passed" if passed
            else "failed, CCD rejected"
        )
        self._w_log.info(
            f"Reserve-star gate {verdict} for {self._dotpsf_path}: "
            + f"{n} stars, median |dg| = {median_dg:.4f}, "
            + f"median |dT/T| = {median_dT:.4f}"
        )
        return passed

    def _get_starshapes(self, star_vign, wcs_list=None):
        """Get Star Shapes.

        Compute shapes of stars at stars positions using HSM.

        Parameters
        ----------
        star_vign : numpy.ndarray
            Array containing the star's vignets.
        wcs_list : list of galsim.BaseWCS, optional
            Local WCS at each star position; see :meth:`_get_psfshapes`. When
            provided, moments are measured in world coordinates
            (``use_sky_coords=True``).

        Notes
        -----
        As in :meth:`_get_psfshapes`, the spin-2 fourth-moment combinations and
        galsim's ``moments_rho4`` are stored (the ``M4_1``, ``M4_2``, ``RHO4``
        slots of ``_HSM_ROW``),
        world-frame when a ``wcs_list`` is given. Masked pixels are zeroed before
        the fourth-moment sum so they do not contribute.

        """
        if import_fail:
            raise ImportError("Galsim is required to get shapes information")

        if len(star_vign) == 0:
            self.star_shapes = np.empty((0, len(_HSM_ROW)), dtype=float)
            return

        masks = np.zeros_like(star_vign)
        masks[np.where(star_vign == -1e30)] = 1

        if wcs_list is not None:
            star_moms = [
                hsm.FindAdaptiveMom(
                    Image(star, wcs=wcs),
                    badpix=Image(mask),
                    strict=False,
                    use_sky_coords=True,
                )
                for star, mask, wcs in zip(star_vign, masks, wcs_list)
            ]
        else:
            star_moms = [
                hsm.FindAdaptiveMom(
                    Image(star), badpix=Image(mask), strict=False
                )
                for star, mask in zip(star_vign, masks)
            ]
            wcs_list = [None] * len(star_vign)

        self.star_shapes = np.array(
            [
                _hsm_row(np.where(mask == 1, 0.0, star), moms, wcs)
                for star, mask, moms, wcs in zip(
                    star_vign, masks, star_moms, wcs_list
                )
            ]
        )

    def _galcat_wcs(self):
        """Galaxy Catalogue WCS.

        Read the CCD image WCS from the SExtractor FITS_LDAC galaxy catalogue.
        The original image header is stored as a card list in the ``LDAC_IMHEAD``
        HDU (HDU 1).

        Returns
        -------
        galsim.AstropyWCS
            WCS of the CCD the stars/PSFs live on.

        """
        with fits.open(self._galcat_path, memmap=False) as hdu_list:
            header = fits.Header.fromstring(
                "\n".join(hdu_list[1].data[0][0]), sep="\n"
            )
        return galsim.AstropyWCS(header=header)

    def _write_output_validation(self, star_dict):
        """Write Output Validation.

        Save computed PSFs and stars to fits file.

        @sc [label:schema] star-key-unique
        Each row carries the exposure ID, CCD and zero-based ordinal within
        that CCD, so their tuple is unique. Exposure IDs remain strings to
        preserve leading zeros. Both merges reconstruct these fields for older
        files; test_star_key_unique checks the merged rows and
        test_validation_writer_emits_star_keys checks the emitter.

        @sc [label:schema] psfex-validation-hsm-columns
        Writes ``_hsm_columns`` for ``PSF`` (the model fitted without the
        held-out reserve), ``PSF_GAL`` (the model galaxies receive, at the same
        reference magnitude), ``PSF_GAL_ZEROFLUX`` (that model in the zero-flux
        limit galaxies receive it in) and ``STAR``, the exact ``HSM_*`` set
        ``MergeStarCatPSFEX.process`` reads; add or rename on both sides
        together (``test_hsm_column_seams``).

        Parameters
        ----------
        star_dict : dict
            Dictionary containing star information

        """
        output = file_io.FITSCatalogue(
            self._output_path_validation + self._img_number + ".fits",
            open_mode=file_io.BaseCatalogue.OpenMode.ReadWrite,
            SEx_catalogue=True,
        )

        data = {
            **_hsm_columns(self.psf_shapes, "PSF"),
            **_hsm_columns(self.galaxy_psf_shapes, "PSF_GAL"),
            **_hsm_columns(
                self.galaxy_zeroflux_psf_shapes, "PSF_GAL_ZEROFLUX"
            ),
            **_hsm_columns(self.star_shapes, "STAR"),
            **star_dict,
        }

        # The runner's file number is -<exposure>-<CCD>.
        exp, ccd = self._img_number.lstrip("-").rsplit("-", 1)
        if not exp or not ccd.isdigit():
            raise ValueError(f"invalid exposure/CCD identifier: {self._img_number!r}")
        n_rows = len(data["NUMBER"])
        data["EXP_ID"] = np.full(n_rows, exp)
        data["CCD_NB"] = np.full(n_rows, int(ccd), dtype=np.int32)
        data["SOURCE_ORDINAL"] = np.arange(n_rows, dtype=np.int64)

        output.save_as_fits(data, sex_cat_path=self._galcat_path)

    def process_me(self, dot_psf_dirs, dot_psf_pattern, f_wcs_path):
        """Process Multi-Epoch.

        Process multi-epoc PSF interpolation.

        With ``stamp_phase``, each epoch's PSF is rendered at the sub-pixel
        offset of the object from the centre of that epoch's galaxy stamp.
        The vignetmaker cuts the stamp around ``numpy.round`` of the object's
        0-indexed exposure position, projected from the same
        ``POSITION_PARAMS`` through the same exposure WCS
        (:func:`shapepipe.modules.vignetmaker_package.vignetmaker.get_stamps`),
        so the offset is ``gal_pos - round(gal_pos)``: the vignette's
        ``OFFSET``, in ``(x, y)`` order. The PSF stamp is then the model's
        image of a point source at the object's centroid, sampled on the
        galaxy stamp's pixel grid. ngmix metacal turns both stamps into
        ``InterpolatedImage`` profiles centred on their stamp centres and
        divides one by the other, so for a point-like galaxy the
        deconvolution is exact at every sampling and the deconvolved galaxy
        sits at the stamp centre, a sub-pixel distance from the ngmix
        centroid prior, which is placed at the ``OFFSET``
        (``centroid_source="wcs"``). With centred PSFs the deconvolved galaxy
        sits at the ``OFFSET``, and the aliased high frequencies of an
        undersampled PSF do not match the galaxy's.

        Parameters
        ----------
        dot_psf_dirs : list
            Paths to the directory containing the ``.psf`` files
        dot_psf_pattern : str
            Common pattern of the ``.psf`` files
        f_wcs_path : str
            Path to the log file containing the WCS for each CCDs

        """
        if not any(os.path.exists(dot_psf_dir) for dot_psf_dir in dot_psf_dirs):
            raise ValueError("Cound not find any dot psf directory.")

        self._dot_psf_dirs = dot_psf_dirs

        self._dot_psf_pattern = dot_psf_pattern

        if os.path.isfile(f_wcs_path):
            from shapepipe.pipeline.sqlite_store import ImmutableSqliteDict

            self._f_wcs_file = ImmutableSqliteDict(f_wcs_path)
        else:
            raise ValueError(f"Cound not find file {f_wcs_path}.")

        if self.gal_pos is None:
            self._get_galaxy_positions()

        output_dict = self._interpolate_me()

        self._write_output_me(output_dict)

    def _interpolate_me(self):
        """Interpolate Multi-Epoch.

        Interpolate PSFs for multi-epoch run.

        @sc [label:schema] psfex-me-shapes-columns
        The per-epoch ``SHAPES`` dict is ``_hsm_columns(row, "PSF")`` and
        must carry every column ``make_cat._save_psf_data`` copies into
        ``HSM_*_PSF_n`` (``test_hsm_column_seams`` checks the superset).

        Raises
        ------
        KeyError
            If 'N_EPOCH' key not in input catalogue

        Returns
        -------
        dict
            Dictionnary containing object Ids, the interpolated PSFs and shapes
            (optionally)

        """
        cat = file_io.FITSCatalogue(self._galcat_path, SEx_catalogue=True)
        cat.open()

        all_id = np.copy(cat.get_data()["NUMBER"])
        key_ne = "N_EPOCH"
        if key_ne not in cat.get_data().dtype.names:
            raise KeyError(
                f"Key {key_ne} not found in input galaxy catalogue"
                + f" {self._galcat_path}, needed for"
                + " PSF interpolation to multi-epoch data; run previous module"
                + " (SExtractor) in multi-epoch mode"
            )

        list_ext_name = cat.get_ext_name()
        hdu_ind = [
            idx
            for idx in range(len(list_ext_name))
            if "EPOCH" in list_ext_name[idx]
        ]

        tile_sed = load_tile_sed(
            cat.get_data(),
            self._img_number,
            self._frostz_sed,
            self._w_log,
            chromatic=self._chromatic_psf,
            dust_map=self._dust_map,
        )

        from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

        output_dict = {id_tmp: {} for id_tmp in all_id}
        ccd_tasks = []
        exp_meta = {}
        for hdu_index in hdu_ind:
            try:
                data = cat.get_data(hdu_index)
            except Exception:
                msg = (
                    f"Error while rading file {self._galcat_path} at HDU "
                    + f" {hdu_index}. File might have been truncated."
                )
                print(msg)
                self._w_log.info(msg)
                raise

            exp_names = data["EXP_NAME"]
            if len(exp_names) == 0:
                self._w_log.info(
                    "No object detected from exp {exp_name}, hdu #{hdu_index}"
                )
                continue

            exp_name = str(exp_names[0])
            ccd_col = np.asarray(data["CCD_N"])
            ccd_list = sorted(set(int(c) for c in ccd_col if int(c) != -1))
            exp_meta[exp_name] = {
                "n_ccd_total": len(ccd_list),
                "n_ccd_valid": 0,
                "n_ccd_reserve": 0,
                "n_psf": 0,
            }
            for ccd in ccd_list:
                dot_psf_path = None
                for dot_psf_dir in self._dot_psf_dirs:
                    cand = (
                        f"{dot_psf_dir}/{self._dot_psf_pattern}-{exp_name}"
                        + f"-{ccd}.psf"
                    )
                    if os.path.exists(cand):
                        dot_psf_path = cand
                        break
                if dot_psf_path is None:
                    self._w_log.info(
                        f"No .psf file found for exposure {exp_name} and"
                        + f" ccd {ccd}"
                    )
                    continue
                ind_obj = np.flatnonzero(ccd_col == ccd)
                wcs_obj = self._f_wcs_file[exp_name][ccd]["WCS"]
                ccd_tasks.append((exp_name, ccd, dot_psf_path, ind_obj, wcs_obj))

        self._f_wcs_file.close()
        cat.close()

        ctx_data = (
            all_id,
            self.gal_pos,
            tile_sed,
            self._stamp_phase,
            self._star_thresh,
            self._chi2_thresh,
            self._compute_shape,
            self._galaxies_held_out,
            self._save_stamps,
        )

        n_workers = min(8, threads.claimed())
        if n_workers > 1 and len(ccd_tasks) > 1:
            n_pool = min(n_workers, len(ccd_tasks))
            # GalSim FindAdaptiveMom holds the Python GIL, so forked worker
            # processes scale linearly across cores when single-threaded on Linux.
            if sys.platform == "linux" and threading.active_count() == 1:
                global _ME_INTERP_CTX
                _ME_INTERP_CTX = ctx_data
                try:
                    ctx = multiprocessing.get_context("fork")
                    with ProcessPoolExecutor(
                        max_workers=n_pool, mp_context=ctx
                    ) as pool:
                        results = list(pool.map(_run_ccd_fork_worker, ccd_tasks))
                finally:
                    _ME_INTERP_CTX = None
            else:
                with ThreadPoolExecutor(max_workers=n_pool) as pool:
                    results = list(
                        pool.map(
                            lambda t: _eval_ccd_task(
                                t, ctx_data, w_log=self._w_log
                            ),
                            ccd_tasks,
                        )
                    )
        else:
            results = [
                _eval_ccd_task(t, ctx_data, w_log=self._w_log)
                for t in ccd_tasks
            ]

        for (
            exp_name,
            ccd,
            dot_psf_path,
            obj_id,
            psfs,
            shapes,
            off_rc,
            log_msgs,
        ) in results:
            for level, msg in log_msgs:
                getattr(self._w_log, level)(msg)
            if isinstance(obj_id, str):
                status = obj_id
                if status == NOT_ENOUGH_STARS:
                    self._w_log.info(
                        f"Not enough stars found on ccd {ccd} of "
                        + f"exposure {exp_name}. Object inside this ccd will "
                        + "lose an epoch."
                    )
                elif status == BAD_CHI2:
                    self._w_log.info(
                        f"Bad chi2 for the psf model in the ccd {ccd} of the "
                        + f"exposure {exp_name}. Object inside this ccd will "
                        + "lose an epoch."
                    )
                elif status == BAD_RESERVE:
                    self._w_log.info(
                        f"Psf model in the ccd {ccd} of the exposure "
                        + f"{exp_name} failed the reserve-star gate. Object "
                        + "inside this ccd will lose an epoch."
                    )
                    exp_meta[exp_name]["n_ccd_reserve"] += 1
                elif status == FILE_NOT_FOUND:
                    self._w_log.info(
                        f"Psf model file {dot_psf_path} not found. "
                        + "Object inside this ccd will lose an epoch."
                    )
                continue

            exp_meta[exp_name]["n_ccd_valid"] += 1
            exp_meta[exp_name]["n_psf"] += len(obj_id)
            key = f"{exp_name}-{ccd}"
            for k in range(len(obj_id)):
                entry = {}
                if psfs is not None:
                    entry["VIGNET"] = psfs[k]
                if off_rc is not None:
                    entry["OFFSET"] = off_rc[k]
                if shapes is not None:
                    entry["SHAPES"] = _hsm_columns(shapes[k], "PSF")
                output_dict[obj_id[k]][key] = entry

        for exp_name, m in exp_meta.items():
            if m["n_psf"] > 0:
                self._w_log.info(
                    f"Exposure {exp_name}: {m['n_psf']} PSFs from"
                    + f" {m['n_ccd_valid']}/{m['n_ccd_total']} CCDs"
                    + f" ({m['n_ccd_reserve']} rejected by the reserve-star gate)"
                )
            else:
                self._w_log.info(
                    f"All CCDs skipped for exposure {exp_name} "
                    + "(no valid PSF model); epoch excluded from output"
                )

        n_empty = 0
        for id_tmp in all_id:
            if not output_dict[id_tmp]:
                output_dict[id_tmp] = "empty"
                n_empty += 1

        self._w_log.info(f"{n_empty}/{len(all_id)} PSFs are empty")

        return output_dict

    def _write_output_me(self, output_dict):
        """Write Output Multi-Epoch.

        Save computed PSFs to a SqliteDict-compatible SQLite store in bulk.

        Parameters
        ----------
        output_dict : dict
            Dictionnary of outputs to save

        """
        from shapepipe.pipeline.sqlite_store import write_sqlitedict

        write_sqlitedict(
            self._output_path + self._img_number + ".sqlite",
            output_dict,
        )


_ME_INTERP_CTX = None


class _LogBuffer:
    """Capture logger calls in a forked worker for replay in the parent."""

    def __init__(self):
        self.messages = []

    def info(self, msg, *args):
        self.messages.append(("info", msg % args if args else msg))

    def warning(self, msg, *args):
        self.messages.append(("warning", msg % args if args else msg))

    def error(self, msg, *args):
        self.messages.append(("error", msg % args if args else msg))


def _eval_ccd_task(task, ctx_data, w_log=None):
    """Evaluate one CCD's PSF stamps and optional HSM shapes."""
    (
        all_id,
        gal_pos_all,
        tile_sed,
        stamp_phase,
        star_thresh,
        chi2_thresh,
        compute_shape,
        galaxies_held_out,
        *extra,
    ) = ctx_data
    save_stamps = extra[0] if extra else True
    exp_name, ccd, dot_psf_path, ind_obj, wcs_obj = task
    obj_id = all_id[ind_obj]
    gal_pos = np.array(
        wcs_obj.all_world2pix(
            gal_pos_all[:, 0][ind_obj],
            gal_pos_all[:, 1][ind_obj],
            0,
        )
    ).T
    # The PSF is fitted, and galsim linearises the WCS, at positions that count
    # pixels from 1; vignetmaker rounds those counted from 0 to cut the stamp.
    gal_pos_wcs = gal_pos + 1.0
    stamp_off = gal_pos - np.round(gal_pos) if stamp_phase else None
    chrom_sed = (
        (
            tile_sed["b_ln"][ind_obj],
            tile_sed["v_dcr_45"][ind_obj],
            tile_sed["valid"][ind_obj],
        )
        if tile_sed is not None
        else None
    )
    buf = None
    logger = w_log
    if logger is None:
        buf = _LogBuffer()
        logger = buf
    psfs = evaluate_galaxy_psf(
        dot_psf_path,
        exp_name,
        ccd,
        gal_pos_wcs,
        held_out=galaxies_held_out,
        star_thresh=star_thresh,
        chi2_thresh=chi2_thresh,
        offsets=stamp_off,
        reserve_verdict=True,
        chrom_sed=chrom_sed,
        w_log=logger,
    )
    msgs = buf.messages if buf is not None else ()
    if isinstance(psfs, str):
        return (exp_name, ccd, dot_psf_path, psfs, None, None, None, msgs)
    shapes = (
        _compute_psf_shapes_batch(psfs, local_wcs_list(wcs_obj, gal_pos_wcs))
        if compute_shape
        else None
    )
    if not save_stamps:
        return (exp_name, ccd, dot_psf_path, obj_id, None, shapes, None, msgs)
    off_rc = stamp_off[:, ::-1] if stamp_off is not None else None
    return (exp_name, ccd, dot_psf_path, obj_id, psfs, shapes, off_rc, msgs)


def _run_ccd_fork_worker(task):
    """Fork-pool entry point delegating to :func:`_eval_ccd_task`."""
    return _eval_ccd_task(task, _ME_INTERP_CTX, w_log=None)
