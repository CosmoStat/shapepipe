"""Numba metacalibration backend for the ngmix module.

Selected with ``NGMIX_BACKEND = numba``: the CPU twin of the JAX engine
(``NGMIX_BACKEND = jax``, :mod:`.jax_backend`), computing the same numbers
one object at a time. It takes the per-epoch ngmix Observations the module
builds (:func:`~shapepipe.modules.ngmix_package.ngmix.make_ngmix_observation`:
masks, weights, noise images, Jacobian origins) and replaces stock ngmix with
compiled code:

* **Metacalibration** (:func:`metacal_epoch`): the FusionFilter (or fixnoise)
  metacal operator evaluated on a half-plane k grid with GalSim's Quintic
  k-interpolation and lanczos15 maxk rule, instead of GalSim objects.
* **The reconvolution PSF**: the round Gaussian of the fitgauss scheme is
  known analytically (adaptive moments of the PSF stamp, dilated), so it is
  used as is rather than drawn, noised and refit for every type and epoch.
* **Gaussian fits** (:func:`fit_gauss`): an analytic-Jacobian
  Levenberg-Marquardt fit of the model, prior and likelihood of
  ``ngmix.fitting.Fitter(model='gauss')``, with the JAX engine's rules:
  the Gaussian evaluated on every pixel, deterministic starts, the stopping
  rule ``LM_PARS``, one retry of a failed fit, and the covariance
  from the same prior rows as the steps.

Outputs keep the stock result keys (``flags``, ``g``, ``g_cov``, ``T``,
``T_err``, ``flux``, ``flux_err``, ``s2n``, ``nfev``), so catalogue
assembly is shared. The reconvolution-PSF columns hold the analytic kernel:
``g = 0`` and zero errors by construction.

@sc [decision:shape_measurement.metacal_engine,scope:file]
"""

import math
from functools import lru_cache

import numpy as np
from ngmix.gexceptions import BootPSFFailure
from numba import njit
from scipy import fft as sp_fft

from .batches import (
    ADMOM_ETOL,
    ADMOM_MAXITER,
    ADMOM_TTOL,
    DECONV_FLOOR,
    DET_MIN,
    FIT_FAILED,
    FLUX_INIT_MAX,
    FLUX_INIT_MIN,
    G_MAX,
    INIT_T,
    LANCZOS15_KRANGE_PIX,
    LM_PARS,
    LM_STEP_PARS,
    PSF_DILATION_MAX,
    RETRY_T,
    SHEAR_STEP,
    TYPES,
    assemble_fit_result,
    default_pad_and_npix,
    good_fft_size as _good_fft_size,
    obs_arrays,
    prior_bounds,
    shear_matrices,
    start_pars as _start,
    tag_band_result,
)
from .per_image_detection import (
    coadder_from_arrays,
    defect_masks,
    detection_columns,
    filtered_noise,
    patch_rows,
    prepare_row_for_stamp,
    prepare_row_for_stamp_bands,
    slot_rows,
    stamp_epochs,
)

METACAL_TYPES = TYPES

_SHEAR_MATS = shear_matrices()


@njit(cache=True, inline="always", fastmath=True)
def _stencil_nb(x, npad, real):
    """First of the six cyclic grid points around ``x``, and their GalSim
    Quintic weights in the precision ``real`` of the table."""
    x0 = math.floor(x)
    f = x - x0
    u = 1.0 - f
    return int(x0 - 2) % npad, (
        real(f * (1.0 / 12.0 + f * (1.0 / 12.0 + f * (-7.0 / 8.0 + f * (7.0 / 6.0 - (11.0 / 24.0) * f))))),
        real(f * (-2.0 / 3.0 + f * (1.0 / 24.0 + f * (33.0 / 8.0 + f * (-139.0 / 24.0 + (55.0 / 24.0) * f))))),
        real(1.0 + f * f * f * (-95.0 / 12.0 + f * (23.0 / 2.0 - (55.0 / 12.0) * f))),
        real(1.0 + u * u * u * (-95.0 / 12.0 + u * (23.0 / 2.0 - (55.0 / 12.0) * u))),
        real(u * (-2.0 / 3.0 + u * (1.0 / 24.0 + u * (33.0 / 8.0 + u * (-139.0 / 24.0 + (55.0 / 24.0) * u))))),
        real(u * (1.0 / 12.0 + u * (1.0 / 12.0 + u * (-7.0 / 8.0 + u * (7.0 / 6.0 - (11.0 / 24.0) * u))))),
    )


@njit(cache=True, inline="always", fastmath=True)
def _row_nb(tab, j, i, w):
    """Weighted sum of six table points in row ``j``: ``(real, imag)``."""
    c0, c1, c2 = tab[j, i], tab[j, i + 1], tab[j, i + 2]
    c3, c4, c5 = tab[j, i + 3], tab[j, i + 4], tab[j, i + 5]
    w0, w1, w2, w3, w4, w5 = w
    return (
        c0.real * w0 + c1.real * w1 + c2.real * w2 + c3.real * w3 + c4.real * w4 + c5.real * w5,
        c0.imag * w0 + c1.imag * w1 + c2.imag * w2 + c3.imag * w3 + c4.imag * w4 + c5.imag * w5,
    )


@njit(cache=True, inline="always", fastmath=True)
def _gather_nb(tab, jy, wy, jx, wx):
    """Quintic interpolation of a cyclic-padded table at one point's :func:`_stencil_nb`."""
    r0, i0 = _row_nb(tab, jy, jx, wx)
    r1, i1 = _row_nb(tab, jy + 1, jx, wx)
    r2, i2 = _row_nb(tab, jy + 2, jx, wx)
    r3, i3 = _row_nb(tab, jy + 3, jx, wx)
    r4, i4 = _row_nb(tab, jy + 4, jx, wx)
    r5, i5 = _row_nb(tab, jy + 5, jx, wx)
    w0, w1, w2, w3, w4, w5 = wy
    return complex(
        r0 * w0 + r1 * w1 + r2 * w2 + r3 * w3 + r4 * w4 + r5 * w5,
        i0 * w0 + i1 * w1 + i2 * w2 + i3 * w3 + i4 * w4 + i5 * w5,
    )


@njit(cache=True)
def _mirror_rfft_pad_nb(half, npad):
    """Mirror (npad, npad//2+1) rfft2 table -> (npad+6, npad+6) cyclic-padded table."""
    nhalf = npad // 2 + 1
    out = np.empty((npad + 6, npad + 6), dtype=half.dtype)
    for iy in range(npad):
        for ix in range(nhalf):
            out[iy, ix] = half[iy, ix]
        neg_y = (npad - iy) % npad
        for ix in range(nhalf, npad):
            out[iy, ix] = np.conj(half[neg_y, npad - ix])
        for ix in range(6):
            out[iy, npad + ix] = out[iy, ix]
    for iy in range(6):
        for ix in range(npad + 6):
            out[npad + iy, ix] = out[iy, ix]
    return out


@njit(cache=True)
def _maxk_scan_half_nb(half, flux, npad, krange_pix):
    """GalSim's ``calculateMaxK`` ring scan on the half-plane rfft2 table."""
    no2 = npad // 2
    dk = 2.0 * math.pi / npad
    thresh2 = (1.0e-3 * flux) ** 2
    max_ix = int(math.ceil(krange_pix / dk))
    if max_ix > no2:
        max_ix = no2
    maxk_ix = 0
    nb = 0
    for ix in range(max_ix + 1):
        neg_ix = 0 if ix == 0 else npad - ix
        hit = False
        for iy in range(ix + 1):
            v = half[neg_ix, iy]
            if v.real * v.real + v.imag * v.imag > thresh2:
                hit = True
                break
            if iy != ix and ix != no2:
                v = half[ix, iy]
                if v.real * v.real + v.imag * v.imag > thresh2:
                    hit = True
                    break
            if iy > 0:
                v = half[npad - iy, ix]
                if v.real * v.real + v.imag * v.imag > thresh2:
                    hit = True
                    break
            if ix > 0 and iy != no2:
                v = half[iy, ix]
                if v.real * v.real + v.imag * v.imag > thresh2:
                    hit = True
                    break
        if hit:
            maxk_ix = ix
            nb = 0
        else:
            nb += 1
            if nb == 5:
                break
    return (maxk_ix + 1) * dk


@njit(cache=True, fastmath=True)
def _build_nb(
    t_img, t_noi, t_psf, npad, npix, k1_y, k1_x, ramp, j_inv_t, j_t,
    shear_mats, psf_flux, sigma_target, kcut_img2, kcut_noi2, pk2, dc2,
    frac, gauss_cut2, floor2, fixnoise, real,
):
    """The five types' galaxy images, noise and deconvolution factors on the output half-plane.

    Returns the reconvolved galaxies, the noise, the factor ``fN`` of the
    FusionFilter's added noise, and the power ``|factor|^2`` of the noise in
    the galaxy image and in the added noise. With ``fixnoise`` the noise is
    sheared and reconvolved as the galaxy is, and the last three are unused.
    Without it, the white noise is sheared by the same ``M_A[t]`` as the galaxy
    so it moves with the galaxy everywhere on a patch or stamp, while ``fN``
    applies the quarter-turned PSF operator ``M_N[t]`` so the added noise's
    power spectrum cancels the anisotropy of the sky noise.
    """
    nhalf = npix // 2 + 1
    inv_dk = npad / (2.0 * math.pi)
    sig2 = sigma_target * sigma_target
    khs_gal = np.zeros((5, npix, nhalf), dtype=t_img.dtype)
    khs_noi = np.zeros((5, npix, nhalf), dtype=t_img.dtype)
    fN = np.zeros((5, npix, nhalf), dtype=np.complex128)
    pts_h = np.zeros((5, npix, nhalf), dtype=np.float64)
    pts_rot_h = np.zeros((5, npix, nhalf), dtype=np.float64)

    target = np.empty((npix, nhalf), dtype=np.complex128)
    in_gmask = np.empty((npix, nhalf), dtype=np.bool_)
    for iy in range(npix):
        for ix in range(nhalf):
            ksx = j_inv_t[0, 0] * k1_x[ix] + j_inv_t[0, 1] * k1_y[iy]
            ksy = j_inv_t[1, 0] * k1_x[ix] + j_inv_t[1, 1] * k1_y[iy]
            ks2 = ksx * ksx + ksy * ksy
            target[iy, ix] = psf_flux * math.exp(-0.5 * sig2 * ks2) * ramp[iy, ix]
            in_gmask[iy, ix] = ks2 <= gauss_cut2

    # Output wavevector -> input wavevector, of the galaxy/noise and of the quarter-turned PSF operator.
    M_A = np.empty((5, 2, 2), dtype=np.float64)
    M_N = np.empty((5, 2, 2), dtype=np.float64)
    R90 = np.array([[0.0, -1.0], [1.0, 0.0]])
    for t in range(5):
        M_A[t] = j_t @ shear_mats[t] @ j_inv_t
        M_N[t] = j_t @ (shear_mats[t] @ R90) @ j_inv_t

    for t in range(5):
        a00, a01, a10, a11 = M_A[t, 0, 0], M_A[t, 0, 1], M_A[t, 1, 0], M_A[t, 1, 1]
        MN = M_N[t]
        n00, n01, n10, n11 = MN[0, 0], MN[0, 1], MN[1, 0], MN[1, 1]
        for iy in range(npix):
            ky = k1_y[iy]
            for ix in range(nhalf):
                kx = k1_x[ix]
                kxA = a00 * kx + a01 * ky
                kyA = a10 * kx + a11 * ky
                a2 = kxA * kxA + kyA * kyA
                in_A = a2 <= pk2
                if fixnoise:
                    in_N = a2 <= kcut_noi2
                else:
                    kxN = n00 * kx + n01 * ky
                    kyN = n10 * kx + n11 * ky
                    in_N = in_gmask[iy, ix] and kxN * kxN + kyN * kyN <= kcut_noi2
                if not (in_A or in_N):
                    continue
                jx, wx = _stencil_nb(kxA * inv_dk, npad, real)
                jy, wy = _stencil_nb(kyA * inv_dk, npad, real)
                fA = 0.0j
                if in_A:
                    den = _gather_nb(t_psf, jy, wy, jx, wx)
                    fA = target[iy, ix] * den.conjugate() * (1.0 / (den.real * den.real + den.imag * den.imag + floor2))
                    if a2 <= dc2:
                        pts_h[t, iy, ix] = fA.real * fA.real + fA.imag * fA.imag
                    if a2 <= kcut_img2:
                        khs_gal[t, iy, ix] = _gather_nb(t_img, jy, wy, jx, wx) * fA
                if in_N:
                    gn = _gather_nb(t_noi, jy, wy, jx, wx)
                    khs_noi[t, iy, ix] = gn * fA if fixnoise else gn
    if fixnoise:
        return khs_gal, khs_noi, fN, pts_h, pts_rot_h

    for t in range(5):
        n00, n01, n10, n11 = M_N[t, 0, 0], M_N[t, 0, 1], M_N[t, 1, 0], M_N[t, 1, 1]
        MA = M_A[t]
        for iy in range(npix):
            ky = k1_y[iy]
            for ix in range(nhalf):
                if not in_gmask[iy, ix]:
                    continue
                kx = k1_x[ix]
                kxN = n00 * kx + n01 * ky
                kyN = n10 * kx + n11 * ky
                a2 = kxN * kxN + kyN * kyN
                if a2 > pk2:
                    continue
                jx, wx = _stencil_nb(kxN * inv_dk, npad, real)
                jy, wy = _stencil_nb(kyN * inv_dk, npad, real)
                den = _gather_nb(t_psf, jy, wy, jx, wx)
                f = target[iy, ix] * den.conjugate() * (1.0 / (den.real * den.real + den.imag * den.imag + floor2))
                if a2 <= dc2:
                    pts_rot_h[t, iy, ix] = f.real * f.real + f.imag * f.imag
                if frac != 0.0:
                    kxA = MA[0, 0] * kx + MA[0, 1] * ky
                    kyA = MA[1, 0] * kx + MA[1, 1] * ky
                    ang = ((kxA + kyA) - (kxN + kyN)) * frac
                    f = f * complex(math.cos(ang), math.sin(ang))
                fN[t, iy, ix] = f
    return khs_gal, khs_noi, fN, pts_h, pts_rot_h


@njit(cache=True, fastmath=True)
def _add_noise_nb(khs_gal, khs_noi, fN, hfilt_h):
    """Add each type's filtered noise to its galaxy, in place."""
    for t in range(5):
        noi, gal, f, h = khs_noi[t], khs_gal[t], fN[t], hfilt_h[t]
        for iy in range(gal.shape[0]):
            for ix in range(gal.shape[1]):
                if h[iy, ix] != 0.0:
                    gal[iy, ix] += noi[iy, ix] * f[iy, ix] * h[iy, ix]


@njit(cache=True, inline="always", fastmath=True)
def _polar_nb(j_inv_t, k_row, k_col):
    """A pixel wavevector on the sky: ``|k|``, and the cosine and sine of 2 and 6 times its angle."""
    kx = j_inv_t[0, 0] * k_col + j_inv_t[0, 1] * k_row
    ky = j_inv_t[1, 0] * k_col + j_inv_t[1, 1] * k_row
    k2 = kx * kx + ky * ky
    if k2 == 0.0:
        return 0.0, 1.0, 0.0, 1.0, 0.0
    c2 = (kx * kx - ky * ky) / k2
    s2 = 2.0 * kx * ky / k2
    return math.sqrt(k2), c2, s2, c2 * (4.0 * c2 * c2 - 3.0), s2 * (3.0 - 4.0 * s2 * s2)


@njit(cache=True)
def _ring_weights_nb(theta, ring, circle):
    """Each point's share of its ring: half the angle between its two
    neighbours, over the ``circle`` [rad] that the ring's points span."""
    offsets = np.zeros(circle.size + 1, dtype=np.int64)
    for b in ring:
        offsets[b + 1] += 1
    offsets = np.cumsum(offsets)
    pos = offsets[:-1].copy()
    members = np.empty(ring.size, dtype=np.int64)
    for i, b in enumerate(ring):
        members[pos[b]] = i
        pos[b] += 1
    weights = np.empty(ring.size, dtype=np.float64)
    for b in range(circle.size):
        sel = members[offsets[b]:offsets[b + 1]]
        if sel.size == 0:
            continue
        sel = sel[np.argsort(theta[sel])]
        before = theta[sel[-1]] - circle[b]
        for k, i in enumerate(sel):
            after = theta[sel[k + 1]] if k + 1 < sel.size else theta[sel[0]] + circle[b]
            weights[i] = 0.5 * (after - before) / circle[b]
            before = theta[i]
    return weights


@njit(cache=True)
def _solve_fusion_filters_nb(pts_h, pts_rot_h, jmat, npix, ktol=1.0e-4, full=False):
    """Exact compiled FusionFilter harmonic deficit solve on arbitrary 2x2 WCS."""
    half = npix // 2
    nhalf = half + 1
    scale = math.sqrt(abs(jmat[0, 0] * jmat[1, 1] - jmat[0, 1] * jmat[1, 0]))
    j_inv_t = np.linalg.inv(jmat).T
    inv_dk = npix * scale / (2.0 * math.pi)
    k1 = np.empty(npix, dtype=np.float64)
    for i in range(npix):
        k1[i] = 2.0 * math.pi / npix * (i if i < half else i - npix)

    ibin = np.empty((npix, npix), dtype=np.int64)
    for iy in range(npix):
        for ix in range(npix):
            kx = j_inv_t[0, 0] * k1[ix] + j_inv_t[0, 1] * k1[iy]
            ky = j_inv_t[1, 0] * k1[ix] + j_inv_t[1, 1] * k1[iy]
            ibin[iy, ix] = int(round(math.sqrt(kx * kx + ky * ky) * inv_dk))
    nb = ibin.max() + 1

    # Only rings with noise power count. The power at k is that at -k, and the
    # harmonics too, so half of a ring's points say all. The rings that touch
    # the Nyquist row or column, and the origin, lack some of the opposites:
    # they use every point.
    active = np.zeros(nb, dtype=np.bool_)
    for iy in range(npix):
        for ix in range(nhalf):
            for t in range(5):
                if pts_h[t, iy, ix] != 0.0:
                    active[ibin[iy, ix]] = active[ibin[-iy, -ix]] = True
    circle = np.full(nb, math.pi)
    circle[0] = 2.0 * math.pi
    for i in range(npix):
        circle[ibin[half, i]] = circle[ibin[i, half]] = 2.0 * math.pi

    points = np.empty((npix * npix, 2), dtype=np.int64)
    theta = np.empty(npix * npix, dtype=np.float64)
    n = 0
    for iy in range(npix):
        for ix in range(npix):
            b = ibin[iy, ix]
            if not active[b] or circle[b] < 4.0 and (ix > half or ix == 0 and iy > half):
                continue
            points[n, 0], points[n, 1] = iy, ix
            theta[n] = math.atan2(
                j_inv_t[1, 0] * k1[ix] + j_inv_t[1, 1] * k1[iy],
                j_inv_t[0, 0] * k1[ix] + j_inv_t[0, 1] * k1[iy],
            ) % circle[b]
            n += 1
    rings = np.empty(n, dtype=np.int64)
    for i in range(n):
        rings[i] = ibin[points[i, 0], points[i, 1]]
    weights = _ring_weights_nb(theta[:n], rings, circle)

    means = np.zeros((5, nb), dtype=np.float64)
    c2 = np.zeros((5, nb), dtype=np.float64)
    s2 = np.zeros((5, nb), dtype=np.float64)
    c6 = np.zeros((5, nb), dtype=np.float64)
    s6 = np.zeros((5, nb), dtype=np.float64)
    for i in range(n):
        iy, ix, b = points[i, 0], points[i, 1], rings[i]
        _, cc2, ss2, cc6, ss6 = _polar_nb(j_inv_t, k1[iy], k1[ix])
        for t in range(5):
            p = weights[i] * (pts_h[t, iy, ix] if ix < nhalf else pts_h[t, -iy, npix - ix])
            means[t, b] += p
            c2[t, b] += cc2 * p
            s2[t, b] += ss2 * p
            c6[t, b] += cc6 * p
            s6[t, b] += ss6 * p

    cmean = np.zeros(nb, dtype=np.float64)
    camp2 = np.zeros(nb, dtype=np.float64)
    camp6 = np.zeros(nb, dtype=np.float64)
    for b in range(nb):
        mm = 0.0
        a2 = 0.0
        a6 = 0.0
        for t in range(5):
            if means[t, b] > mm:
                mm = means[t, b]
            v2 = 2.0 * math.hypot(c2[t, b], s2[t, b])
            if v2 > a2:
                a2 = v2
            v6 = 2.0 * math.hypot(c6[t, b], s6[t, b])
            if v6 > a6:
                a6 = v6
        cmean[b] = mm
        camp2[b] = a2
        camp6[b] = a6

    # Build half-plane H_t directly with linear interpolation between rings
    hfilt_h = np.zeros((5, npix, nhalf), dtype=np.float64)
    for t in range(5):
        pt_max = 0.0
        for iy in range(npix):
            for ix in range(nhalf):
                v = pts_rot_h[t, iy, ix]
                if v > pt_max:
                    pt_max = v
        eps = ktol * pt_max

        for iy in range(npix):
            for ix in range(nhalf):
                pt = pts_rot_h[t, iy, ix]
                if pt <= 0.0:
                    continue
                taper = pt / (pt + eps)
                if full:
                    hfilt_h[t, iy, ix] = taper
                    continue
                km, cc2, ss2, cc6, ss6 = _polar_nb(j_inv_t, k1[iy], k1[ix])
                kf = km * inv_dk
                b0 = int(kf)
                if b0 >= nb - 1:
                    b0 = nb - 2
                    frac_b = 1.0
                else:
                    frac_b = kf - b0
                b1 = b0 + 1
                omf = 1.0 - frac_b

                dm = omf * (cmean[b0] - means[t, b0]) + frac_b * (cmean[b1] - means[t, b1])
                c2k = omf * c2[t, b0] + frac_b * c2[t, b1]
                s2k = omf * s2[t, b0] + frac_b * s2[t, b1]
                a2k = omf * camp2[b0] + frac_b * camp2[b1]
                c6k = omf * c6[t, b0] + frac_b * c6[t, b1]
                s6k = omf * s6[t, b0] + frac_b * s6[t, b1]
                a6k = omf * camp6[b0] + frac_b * camp6[b1]

                padd = dm
                padd += a2k - 2.0 * c2k * cc2 - 2.0 * s2k * ss2
                padd += a6k - 2.0 * c6k * cc6 - 2.0 * s6k * ss6
                if padd <= 0.0:
                    hfilt_h[t, iy, ix] = 0.0
                else:
                    hraw = math.sqrt(padd / pt)
                    if hraw > 1.0:
                        hraw = 1.0
                    hfilt_h[t, iy, ix] = hraw * taper

    # Exact Parseval noise_var_factor on noshear (t=0)
    v_plain = 0.0
    v_added = 0.0
    for iy in range(npix):
        for ix in range(nhalf):
            mult = 1.0 if (ix == 0 or ix == nhalf - 1) else 2.0
            v_plain += mult * pts_h[0, iy, ix]
            hf = hfilt_h[0, iy, ix]
            v_added += mult * hf * hf * pts_rot_h[0, iy, ix]
    nvf = 1.0 + (v_added / v_plain if v_plain > 0.0 else 0.0)
    return hfilt_h, nvf


@lru_cache(maxsize=16)
def _cpu_static_grids(dim: int, npad: int, npix: int):
    k1_y = np.ascontiguousarray(2.0 * np.pi * np.fft.fftfreq(npix), dtype=np.float64)
    k1_x = np.ascontiguousarray(2.0 * np.pi * np.fft.rfftfreq(npix), dtype=np.float64)
    lo = (npix - dim) // 2
    cen_shift = lo + (dim - 1.0) / 2.0
    kxg, kyg = np.meshgrid(k1_x, k1_y)
    ramp = np.ascontiguousarray(np.exp(-1j * (kxg + kyg) * cen_shift), dtype=np.complex128)
    return k1_y, k1_x, ramp, lo


@njit(cache=True)
def _psf_sigma_nb(psf_img, jmat, maxiter, etol, ttol, dilation_max):
    """Adaptive moments of the PSF stamp: the fitgauss reconvolution sigma
    [arcsec] before its dilation by ``1 + 2 step``, and whether they converged."""
    n = psf_img.shape[0]
    cen = (n - 1.0) / 2.0
    area = abs(jmat[0, 0] * jmat[1, 1] - jmat[0, 1] * jmat[1, 0])
    irr = 2.0 * area
    icc = 2.0 * area
    irc = 0.0
    v0 = 0.0
    u0 = 0.0
    e1_old = 1e9
    e2_old = 1e9
    T_old = 1e9
    ok = False
    for _ in range(maxiter):
        det = irr * icc - irc * irc
        if det <= 1e-200:
            break
        idet = 1.0 / det
        drr = irr * idet
        drc = irc * idet
        dcc = icc * idet
        sv = 0.0
        su = 0.0
        sf = 0.0
        for r in range(n):
            dr = r - cen
            for c in range(n):
                val = psf_img[r, c]
                if val == 0.0:
                    continue
                dc = c - cen
                u = jmat[0, 0] * dc + jmat[0, 1] * dr
                v = jmat[1, 0] * dc + jmat[1, 1] * dr
                dv = v - v0
                du = u - u0
                chi2 = dcc * dv * dv + drr * du * du - 2.0 * drc * dv * du
                if 0.0 <= chi2 < 100.0:
                    wd = math.exp(-0.5 * chi2) * val
                    sv += wd * v
                    su += wd * u
                    sf += wd
        if sf <= 0.0:
            break
        v0 = sv / sf
        u0 = su / sf

        s1 = 0.0
        s2 = 0.0
        sT = 0.0
        sf = 0.0
        for r in range(n):
            dr = r - cen
            for c in range(n):
                val = psf_img[r, c]
                if val == 0.0:
                    continue
                dc = c - cen
                u = jmat[0, 0] * dc + jmat[0, 1] * dr
                v = jmat[1, 0] * dc + jmat[1, 1] * dr
                dv = v - v0
                du = u - u0
                chi2 = dcc * dv * dv + drr * du * du - 2.0 * drc * dv * du
                if 0.0 <= chi2 < 100.0:
                    wd = math.exp(-0.5 * chi2) * val
                    s1 += wd * (du * du - dv * dv)
                    s2 += wd * (2.0 * dv * du)
                    sT += wd * (du * du + dv * dv)
                    sf += wd
        if sf <= 0.0 or sT <= 0.0:
            break
        finv = 1.0 / sf
        M1 = s1 * finv
        M2 = s2 * finv
        Tm = sT * finv
        Irr = 0.5 * (Tm - M1)
        Icc = 0.5 * (Tm + M1)
        Irc = 0.5 * M2
        e1 = (Icc - Irr) / Tm
        e2 = 2.0 * Irc / Tm
        if abs(e1 - e1_old) < etol and abs(e2 - e2_old) < etol and abs(Tm / T_old - 1.0) < ttol:
            ok = True
            break
        detm = Irr * Icc - Irc * Irc
        if detm <= 1e-200:
            break
        idetm = 1.0 / detm
        Nrr = Icc * idetm - icc * idet
        Ncc = Irr * idetm - irr * idet
        Nrc = -Irc * idetm + irc * idet
        detn = Nrr * Ncc - Nrc * Nrc
        if detn <= 1e-200:
            break
        idetn = 1.0 / detn
        irr = Ncc * idetn
        icc = Nrr * idetn
        irc = -Nrc * idetn
        e1_old = e1
        e2_old = e2
        T_old = Tm

    if not ok or (irr + icc) <= 0.0:
        return 0.0, False
    T_out = irr + icc
    emag = math.hypot((icc - irr) / T_out, 2.0 * irc / T_out)
    dil = min(1.0 + 2.0 * (math.sqrt(1.0 + emag) - 1.0), dilation_max)
    return math.sqrt(0.5 * T_out * dil), True


def psf_sigma(psf_img, jmat):
    """Adaptive moments of the PSF stamp: the fitgauss reconvolution sigma
    [arcsec] before its dilation by ``1 + 2 step``, and whether they converged."""
    return _psf_sigma_nb(
        psf_img, jmat, ADMOM_MAXITER, ADMOM_ETOL, ADMOM_TTOL, PSF_DILATION_MAX
    )


def _pad_shifted(src: np.ndarray, pad: np.ndarray, dim: int, r: int):
    """Write ``src`` shifted by ``(-r, -r)`` mod ``pad.shape`` in place."""
    pad.fill(0.0)
    tail = dim - r
    pad[:tail, :tail] = src[r:, r:]
    pad[:tail, -r:] = src[r:, :r]
    pad[-r:, :tail] = src[:r, r:]
    pad[-r:, -r:] = src[:r, :r]
    return pad


def metacal_epoch(
    image: np.ndarray,
    noise: np.ndarray,
    psf: np.ndarray,
    jmat: np.ndarray,
    mode: str = "fusion",
    sigma_target: float = None,
    noise_table: bool = False,
):
    """Metacalibrate one epoch.

    Deconvolve by the PSF stamp, shear by +-step on both axes, reconvolve by
    the round fitgauss Gaussian, and apply the FusionFilter or fixnoise noise
    correction: the operator of ``metacal.metacal_obs`` (FusionFilter,
    DeltaImpulse, fitgauss target) and ``ngmix.metacal`` (fixnoise), on a
    half-plane k grid with GalSim's Quintic k-interpolation.

    ``sigma_target`` overrides the reconvolution sigma [arcsec] (already
    dilated by ``1 + 2 step``) that adaptive moments of the PSF would give.

    Returns
    -------
    images : numpy.ndarray
        ``(5, N, N)`` images in ``METACAL_TYPES`` order.
    sigma_reconv : float
        Sigma of the round Gaussian reconvolution kernel [arcsec].
    noise_var_factor : float
        Factor by which the correction raises the pixel noise variance.
    noise_table : numpy.ndarray
        Returned with ``noise_table=True`` (FusionFilter only): the variance
        of the noise of the ``noshear`` image after round Gaussian filters of
        the widths ``per_image_detection.NOISE_SIGMAS``, per unit input pixel
        variance (:func:`.per_image_detection.filtered_noise`).
    """
    dim = image.shape[0]
    npad, npix = default_pad_and_npix(dim)
    k1_y, k1_x, ramp, lo = _cpu_static_grids(dim, npad, npix)
    r = dim // 2
    frac = (dim - 1.0) / 2.0 - r

    if sigma_target is None:
        sigma_target, ok = psf_sigma(psf, jmat)
        if not ok:
            raise BootPSFFailure("adaptive moments failed on the PSF stamp")
        sigma_target *= 1.0 + 2.0 * SHEAR_STEP
    psf_flux = float(psf.sum())

    def table(stamp, flux):
        """Cyclic-padded k-table of a stamp, and its GalSim maxk."""
        half = sp_fft.rfft2(_pad_shifted(stamp, pad, dim, r))
        return (_mirror_rfft_pad_nb(half, npad),
                _maxk_scan_half_nb(half, flux, npad, LANCZOS15_KRANGE_PIX))

    # Patches serve the search only, so single precision is enough for them.
    real = np.float32 if dim > 64 else np.float64
    pad = np.zeros((npad, npad), dtype=real)
    fixnoise = mode == "fixnoise"
    if fixnoise:
        noise = np.rot90(noise)
    t_psf, psf_maxk = table(psf, psf_flux)
    t_img, img_maxk = table(image, float(image.sum()))
    t_noi, noi_maxk = table(noise, float(noise.sum()))

    dk_pad = 2.0 * math.pi / npad
    max_ix_d = min(int(math.ceil(LANCZOS15_KRANGE_PIX / dk_pad)), npad // 2)
    khs_gal, khs_noi, fN, pts_h, pts_rot_h = _build_nb(
        t_img, t_noi, t_psf, npad, npix, k1_y, k1_x, ramp,
        np.ascontiguousarray(np.linalg.inv(jmat).T), np.ascontiguousarray(jmat.T),
        _SHEAR_MATS, psf_flux, sigma_target,
        min(img_maxk, psf_maxk) ** 2, min(noi_maxk, psf_maxk) ** 2, psf_maxk ** 2,
        min((max_ix_d + 1) * dk_pad, psf_maxk) ** 2,
        frac, 2.0 * math.log(1.0e5) / (sigma_target * sigma_target),
        (DECONV_FLOOR * psf_flux) ** 2, fixnoise, real,
    )

    def images(khs):
        return sp_fft.irfft2(khs, s=(npix, npix), axes=(-2, -1))[:, lo : lo + dim, lo : lo + dim]

    if fixnoise:
        return images(khs_gal) + np.rot90(images(khs_noi), k=3, axes=(-2, -1)), sigma_target, 2.0

    hfilt_h, nvf = _solve_fusion_filters_nb(
        pts_h, pts_rot_h, jmat, npix, full=(mode == "fusion_full")
    )
    _add_noise_nb(khs_gal, khs_noi, fN, hfilt_h)
    ims = images(khs_gal)
    if noise_table:
        transfer = pts_h[0] + hfilt_h[0] ** 2 * pts_rot_h[0]
        return ims, sigma_target, float(nvf), filtered_noise(
            transfer, k1_x, k1_y, np.linalg.inv(jmat).T, npix
        )
    return ims, sigma_target, float(nvf)


# --------------------------------------------------------------------------- #
# Gaussian fits: the ngmix 'gauss' model with a round Gaussian PSF
# --------------------------------------------------------------------------- #
#
# Parameters are ngmix's: [v, u, g1, g2, T, F] (v along rows), with one flux
# per band after T when the epochs span several; ``band[e]`` is epoch e's.
# Each epoch e sees the galaxy convolved with a round Gaussian PSF of size
# psf_T[e], point sampled at pixel centres times the pixel area, as ngmix
# evaluates it. The one-band
# fit is the JAX engine's (jax_fitter.fit_gauss_lm_batch, jax_backend), rule
# for rule, so the two engines return the same numbers: the Gaussian is
# evaluated on every pixel, the cost is half chi2 plus -ln(prior), and the
# Levenberg-Marquardt steps, stopping rule (LM_PARS), bounds, covariance and
# failure handling are the same.

# A fit's parameters are valid while |g| < G_MAX and every epoch's convolved
# covariance is positive definite (det and trace above DET_MIN) — both in
# batches.py.


@njit(cache=True)
def _moments(pars, psf_T, e):
    """Convolved covariance (irr, irc, icc) of epoch ``e``."""
    g1, g2, T = pars[2], pars[3], pars[4]
    den = 1.0 + min(g1 * g1 + g2 * g2, 0.999)
    e1 = 2.0 * g1 / den
    e2 = 2.0 * g2 / den
    return (0.5 * T * (1.0 - e1) + 0.5 * psf_T[e], 0.5 * T * e2,
            0.5 * T * (1.0 + e1) + 0.5 * psf_T[e])


@njit(cache=True)
def _det_ok(pars, psf_T, det_min):
    for e in range(psf_T.shape[0]):
        irr, irc, icc = _moments(pars, psf_T, e)
        if not (irr * icc - irc * irc > det_min and irr + icc > det_min):
            return False
    return True


# The fit's pixels are sorted into rings about the origin, 1 / _FIT_INV_DR
# arcsec wide, the last one open.
_FIT_NRINGS = 32
_FIT_INV_DR = 4.0


@njit(cache=True, fastmath=True)
def _pack_active(images, weights, vs, us):
    """Each epoch's pixels of positive weight, ring by ring, where the rings
    start, and the chi2 of an empty model over each ring and those outside it.

    Rings where the Gaussian is below exp(-40) of its peak add that chi2 and
    need no evaluation.
    """
    E, Ny, Nx = images.shape
    nrings = _FIT_NRINGS
    inv_dr = _FIT_INV_DR
    rcounts = np.zeros((E, nrings), dtype=np.int32)
    total = 0
    for e in range(E):
        for r in range(Ny):
            for c in range(Nx):
                if weights[e, r, c] > 0.0:
                    b = int(math.hypot(vs[e, r, c], us[e, r, c]) * inv_dr)
                    if b >= nrings:
                        b = nrings - 1
                    rcounts[e, b] += 1
                    total += 1

    ring_off = np.empty((E, nrings + 1), dtype=np.int32)
    ring_pos = np.empty((E, nrings), dtype=np.int32)
    cur = 0
    for e in range(E):
        ring_off[e, 0] = cur
        for b in range(nrings):
            ring_pos[e, b] = cur
            cur += rcounts[e, b]
            ring_off[e, b + 1] = cur

    p_im = np.empty(total, dtype=np.float64)
    p_ie = np.empty(total, dtype=np.float64)
    p_v = np.empty(total, dtype=np.float64)
    p_u = np.empty(total, dtype=np.float64)
    ring_chi2 = np.zeros((E, nrings), dtype=np.float64)
    for e in range(E):
        for r in range(Ny):
            for c in range(Nx):
                w = weights[e, r, c]
                if w > 0.0:
                    v = vs[e, r, c]
                    u = us[e, r, c]
                    b = int(math.hypot(v, u) * inv_dr)
                    if b >= nrings:
                        b = nrings - 1
                    idx = ring_pos[e, b]
                    ring_pos[e, b] = idx + 1
                    im = images[e, r, c]
                    p_im[idx] = im
                    p_ie[idx] = math.sqrt(w)
                    p_v[idx] = v
                    p_u[idx] = u
                    ring_chi2[e, b] += im * im * w

    ring_tail = np.zeros((E, nrings + 1), dtype=np.float64)
    for e in range(E):
        acc = 0.0
        for b in range(nrings - 1, -1, -1):
            acc += ring_chi2[e, b]
            ring_tail[e, b] = acc
    return p_im, p_ie, p_v, p_u, ring_off, ring_tail


@njit(cache=True, fastmath=True)
def _data_cost(pars, p_im, p_ie, p_v, p_u, ring_off, ring_tail, areas, psf_T, band, det_min):
    """Chi2 of the data over radial-bucketed active pixels."""
    cv, cu = pars[0], pars[1]
    cen_r = math.hypot(cv, cu)
    chi2 = 0.0
    E = areas.shape[0]
    nrings = _FIT_NRINGS
    inv_dr = _FIT_INV_DR
    for e in range(E):
        F = pars[5 + band[e]]
        irr, irc, icc = _moments(pars, psf_T, e)
        det = max(irr * icc - irc * irc, det_min)
        idet = 1.0 / det
        drr, drc, dcc = irr * idet, irc * idet, icc * idet
        drc2 = 2.0 * drc
        anorm_F = F * areas[e] / (2.0 * math.pi * math.sqrt(det))
        lam_max = 0.5 * (irr + icc + math.hypot(irr - icc, 2.0 * irc))
        r_cut = cen_r + math.sqrt(80.0 * max(lam_max, det_min))
        b_cut = int(r_cut * inv_dr) + 1
        if b_cut > nrings:
            b_cut = nrings
        chi2 += ring_tail[e, b_cut]
        s0, s1 = ring_off[e, 0], ring_off[e, b_cut]
        for i in range(s0, s1):
            dv = p_v[i] - cv
            du = p_u[i] - cu
            q = dcc * dv * dv + drr * du * du - drc2 * dv * du
            im = p_im[i]
            ie = p_ie[i]
            if q > 80.0:
                res = -im * ie
            else:
                if q < 0.0:
                    q = 0.0
                res = (anorm_F * math.exp(-0.5 * q) - im) * ie
            chi2 += res * res
    return chi2


@njit(cache=True, fastmath=True)
def _data_normal(pars, p_im, p_ie, p_v, p_u, ring_off, ring_tail, areas, psf_T, band, det_min):
    """Chi2 of the data, its Gauss-Newton normal matrix and gradient, and each band's S/N sums."""
    n_band = pars.shape[0] - 5
    H_band = np.zeros((n_band, 6, 6))
    grad_band = np.zeros((n_band, 6))
    cv, cu, g1, g2, T = pars[0], pars[1], pars[2], pars[3], pars[4]
    cen_r = math.hypot(cv, cu)
    gsq = g1 * g1 + g2 * g2
    den = 1.0 + gsq
    e1 = 2.0 * g1 / den
    e2 = 2.0 * g2 / den
    inv_den2 = 1.0 / (den * den)
    de1_dg1 = 2.0 * (1.0 - g1 * g1 + g2 * g2) * inv_den2
    de1_dg2 = -4.0 * g1 * g2 * inv_den2
    de2_dg2 = 2.0 * (1.0 + g1 * g1 - g2 * g2) * inv_den2
    c_irr = 0.5 * (1.0 - e1)
    c_irc = 0.5 * e2
    c_icc = 0.5 * (1.0 + e1)
    half_T = 0.5 * T

    chi2 = 0.0
    s2n_num = np.zeros(n_band)
    s2n_den = np.zeros(n_band)
    E = areas.shape[0]
    nrings = _FIT_NRINGS
    inv_dr = _FIT_INV_DR
    for e in range(E):
        k = band[e]
        F = pars[5 + k]
        irr = c_irr * T + 0.5 * psf_T[e]
        irc = c_irc * T
        icc = c_icc * T + 0.5 * psf_T[e]
        det = max(irr * icc - irc * irc, det_min)
        idet = 1.0 / det
        drr = irr * idet
        drc = irc * idet
        dcc = icc * idet
        drc2 = 2.0 * drc
        anorm = areas[e] / (2.0 * math.pi * math.sqrt(det))
        lam_max = 0.5 * (irr + icc + math.hypot(irr - icc, 2.0 * irc))
        r_cut = cen_r + math.sqrt(80.0 * max(lam_max, det_min))
        b_cut = int(r_cut * inv_dr) + 1
        if b_cut > nrings:
            b_cut = nrings
        chi2 += ring_tail[e, b_cut]

        # Scalar accumulators for one epoch's 6-param gradient and symmetric 6x6 Hessian.
        gr0 = gr1 = gr2 = gr3 = gr4 = gr5 = 0.0
        h00 = h01 = h02 = h03 = h04 = h05 = 0.0
        h11 = h12 = h13 = h14 = h15 = 0.0
        h22 = h23 = h24 = h25 = 0.0
        h33 = h34 = h35 = 0.0
        h44 = h45 = 0.0
        h55 = 0.0
        sn = sd = 0.0
        s0, s1 = ring_off[e, 0], ring_off[e, b_cut]
        for i in range(s0, s1):
            dv = p_v[i] - cv
            du = p_u[i] - cu
            q = dcc * dv * dv + drr * du * du - drc2 * dv * du
            im = p_im[i]
            ie = p_ie[i]
            if q > 80.0:
                res = -im * ie
                chi2 += res * res
                continue
            if q < 0.0:
                q = 0.0
            phi = anorm * math.exp(-0.5 * q)
            m = F * phi
            res = (m - im) * ie
            chi2 += res * res
            mi = m * ie
            sn += im * ie * mi
            sd += mi * mi

            qv = dcc * dv - drc * du
            qu = drr * du - drc * dv
            j_irr = 0.5 * mi * (qv * qv - dcc)
            j_icc = 0.5 * mi * (qu * qu - drr)
            j_irc = mi * (qv * qu + drc)
            j_e1 = half_T * (j_icc - j_irr)
            j_e2 = half_T * j_irc
            j0 = mi * qv
            j1 = mi * qu
            j2 = j_e1 * de1_dg1 + j_e2 * de1_dg2
            j3 = j_e1 * de1_dg2 + j_e2 * de2_dg2
            j4 = c_irr * j_irr + c_irc * j_irc + c_icc * j_icc
            j5 = phi * ie

            gr0 += j0 * res
            gr1 += j1 * res
            gr2 += j2 * res
            gr3 += j3 * res
            gr4 += j4 * res
            gr5 += j5 * res
            h00 += j0 * j0; h01 += j0 * j1; h02 += j0 * j2; h03 += j0 * j3; h04 += j0 * j4; h05 += j0 * j5
            h11 += j1 * j1; h12 += j1 * j2; h13 += j1 * j3; h14 += j1 * j4; h15 += j1 * j5
            h22 += j2 * j2; h23 += j2 * j3; h24 += j2 * j4; h25 += j2 * j5
            h33 += j3 * j3; h34 += j3 * j4; h35 += j3 * j5
            h44 += j4 * j4; h45 += j4 * j5
            h55 += j5 * j5

        s2n_num[k] += sn
        s2n_den[k] += sd
        grad_band[k, 0] += gr0; grad_band[k, 1] += gr1; grad_band[k, 2] += gr2
        grad_band[k, 3] += gr3; grad_band[k, 4] += gr4; grad_band[k, 5] += gr5
        H_band[k, 0, 0] += h00; H_band[k, 0, 1] += h01; H_band[k, 0, 2] += h02; H_band[k, 0, 3] += h03; H_band[k, 0, 4] += h04; H_band[k, 0, 5] += h05
        H_band[k, 1, 1] += h11; H_band[k, 1, 2] += h12; H_band[k, 1, 3] += h13; H_band[k, 1, 4] += h14; H_band[k, 1, 5] += h15
        H_band[k, 2, 2] += h22; H_band[k, 2, 3] += h23; H_band[k, 2, 4] += h24; H_band[k, 2, 5] += h25
        H_band[k, 3, 3] += h33; H_band[k, 3, 4] += h34; H_band[k, 3, 5] += h35
        H_band[k, 4, 4] += h44; H_band[k, 4, 5] += h45
        H_band[k, 5, 5] += h55

    H = np.zeros((5 + n_band, 5 + n_band))
    grad = np.zeros(5 + n_band)
    for k in range(n_band):
        for a in range(6):
            ia = a if a < 5 else 5 + k
            grad[ia] += grad_band[k, a]
            for b in range(a, 6):
                ib = b if b < 5 else 5 + k
                H[ia, ib] += H_band[k, a, b]
    for a in range(5 + n_band):
        for b in range(a + 1, 5 + n_band):
            H[b, a] = H[a, b]
    return chi2, H, grad, s2n_num, s2n_den


@njit(cache=True)
def _prior_cost(pars, cen_sigma, g_sigma):
    """-2 ln p of the centroid and GPriorBA shape priors (flat priors add 0)."""
    gsq = min(pars[2] * pars[2] + pars[3] * pars[3], 0.9999)
    return (
        (pars[0] * pars[0] + pars[1] * pars[1]) / (cen_sigma * cen_sigma)
        + gsq / (g_sigma * g_sigma) - 4.0 * math.log1p(-gsq)
    )


@njit(cache=True)
def _prior_normal(pars, cen_sigma, g_sigma, H, grad):
    """Add the priors to the LM system; return their -2 ln p.

    The shape prior enters as two smooth residuals ``s(|g|) g_i`` whose
    squares sum to ngmix's -2 ln p(g), without the kink at g = 0 of ngmix's
    single residual ``sqrt(-2 ln p)``. The covariance uses the same rows.
    """
    ics2 = 1.0 / (cen_sigma * cen_sigma)
    H[0, 0] += ics2
    H[1, 1] += ics2
    grad[0] += pars[0] * ics2
    grad[1] += pars[1] * ics2
    g1 = pars[2]
    g2 = pars[3]
    gsq = g1 * g1 + g2 * g2
    if gsq < 1.0e-6:
        ratio = 1.0 + gsq * (0.5 + gsq * (1.0 / 3.0 + 0.25 * gsq))
        dratio = 0.5 + gsq * (2.0 / 3.0 + gsq * 0.75)
    else:
        x = min(gsq, 0.999999)
        ratio = -math.log1p(-x) / x
        dratio = (1.0 / (1.0 - x) + math.log1p(-x) / x) / x
    s = math.sqrt(1.0 / (g_sigma * g_sigma) + 4.0 * ratio)
    ds = 2.0 * dratio / s
    r1 = s * g1
    r2 = s * g2
    j11 = s + 2.0 * g1 * g1 * ds
    j12 = 2.0 * g1 * g2 * ds
    j22 = s + 2.0 * g2 * g2 * ds
    H[2, 2] += j11 * j11 + j12 * j12
    H[2, 3] += j11 * j12 + j12 * j22
    H[3, 2] += j11 * j12 + j12 * j22
    H[3, 3] += j12 * j12 + j22 * j22
    grad[2] += j11 * r1 + j12 * r2
    grad[3] += j12 * r1 + j22 * r2
    return (pars[0] * pars[0] + pars[1] * pars[1]) * ics2 + r1 * r1 + r2 * r2


@njit(cache=True)
def _in_bounds(pars, g_max, T_min, T_max, F_min, F_max):
    gsq = pars[2] * pars[2] + pars[3] * pars[3]
    for p in pars:
        if not math.isfinite(p):
            return False
    return (
        gsq < g_max * g_max
        and T_min <= pars[4] <= T_max
        and np.all(pars[5:] >= F_min) and np.all(pars[5:] <= F_max)
    )


@njit(cache=True)
def _lm(
    init, images, weights, vs, us, areas, psf_T, band, cen_sigma, g_sigma,
    T_min, T_max, F_min, F_max, max_iter, ftol, xtol, accept_tol,
    g_max, det_min, init_lam, lam_down, lam_up, lam_min, lam_max,
    lam_exhausted, grad_tol, diag_floor, diag_reg,
):
    """Levenberg-Marquardt minimisation of chi2 / 2 - ln(prior).

    Stops when an accepted step changes the cost by less than ``ftol`` or
    the parameters by less than ``xtol`` (relative), or when no damping
    lowers the cost (converged if the gradient is below ``grad_tol`` there). A fit
    still moving after ``max_iter`` steps is converged if its last accepted
    step met ``accept_tol``. Returns
    ``(pars, converged, n_iter, chi2, H, s2n_num, s2n_den)``.
    """
    pars = init.copy()
    n_par = pars.shape[0]
    if not _det_ok(pars, psf_T, det_min):
        none = np.zeros(n_par - 5)
        return pars, False, 0, 0.0, np.zeros((n_par, n_par)), none, none
    p_im, p_ie, p_v, p_u, ring_off, ring_tail = _pack_active(images, weights, vs, us)
    chi2, H, grad, s2n_num, s2n_den = _data_normal(
        pars, p_im, p_ie, p_v, p_u, ring_off, ring_tail, areas, psf_T, band, det_min
    )
    cost = 0.5 * (chi2 + _prior_normal(pars, cen_sigma, g_sigma, H, grad))
    if not math.isfinite(cost):
        return pars, False, 0, chi2, H, s2n_num, s2n_den
    lam = init_lam
    loose = False
    A = np.empty((n_par, n_par))
    for it in range(max_iter):
        for a in range(n_par):
            for b in range(n_par):
                A[a, b] = H[a, b]
            A[a, a] += lam * max(H[a, a], diag_floor) + diag_reg
        dp = np.linalg.solve(A, -grad)
        if not np.all(np.isfinite(dp)):
            dp[:] = 0.0
        trial = pars + dp
        tcost = np.inf
        if _in_bounds(trial, g_max, T_min, T_max, F_min, F_max) and _det_ok(trial, psf_T, det_min):
            tcost = 0.5 * (
                _data_cost(trial, p_im, p_ie, p_v, p_u, ring_off, ring_tail, areas, psf_T, band, det_min)
                + _prior_cost(trial, cen_sigma, g_sigma)
            )
        if tcost < cost:
            rel_df = abs(cost - tcost) / max(cost, 1.0e-12)
            rel_dx = math.sqrt(np.sum(dp * dp)) / max(
                math.sqrt(np.sum(pars * pars)), 1.0e-6
            )
            pars = trial
            chi2, H, grad, s2n_num, s2n_den = _data_normal(
                pars, p_im, p_ie, p_v, p_u, ring_off, ring_tail, areas, psf_T, band, det_min
            )
            cost = 0.5 * (chi2 + _prior_normal(pars, cen_sigma, g_sigma, H, grad))
            lam = max(lam * lam_down, lam_min)
            loose = rel_df < accept_tol or rel_dx < accept_tol
            if rel_df < ftol or rel_dx < xtol:
                return pars, True, it + 1, chi2, H, s2n_num, s2n_den
        elif lam >= lam_exhausted:
            return (
                pars,
                math.sqrt(np.sum(grad * grad)) < grad_tol,
                it + 1,
                chi2,
                H,
                s2n_num,
                s2n_den,
            )
        else:
            lam = min(lam * lam_up, lam_max)
    return pars, loose, max_iter, chi2, H, s2n_num, s2n_den


def fit_gauss(init, images, weights, vs, us, areas, psf_T, prior, band=None):
    """Fit the ngmix 'gauss' model; return an ngmix-style result dict.

    Parameters
    ----------
    init : numpy.ndarray
        Starting ``[v, u, g1, g2, T, F]``, one ``F`` per band.
    images, weights, vs, us : numpy.ndarray
        ``(E, N, N)`` pixel values, inverse variances and sky coordinates
        [arcsec] of each epoch.
    areas, psf_T : numpy.ndarray
        ``(E,)`` pixel area [arcsec^2] and round PSF size T [arcsec^2].
    prior : ngmix.joint_prior.PriorSimpleSep
        Centroid, GPriorBA shape, and flat T and flux priors; every band's
        flux has the same prior.
    band : numpy.ndarray of int, optional
        ``(E,)`` index of each epoch's band; one band by default.

    Returns
    -------
    dict
        ``flags`` (0, or ``FIT_FAILED``) and ``nfev`` (LM iterations); on
        success also ``pars``, ``pars_cov``, ``g``, ``g_cov``, ``g_err``,
        ``T``, ``T_err``, ``flux``, ``flux_err``, ``s2n`` (matched filter,
        over all bands). The covariance is ``inv(J^T J)`` with the prior
        rows, times chi2/dof. A fit of several bands has one ``flux`` and
        ``flux_err`` per band, and ``s2n_band``, the S/N of each band's
        epochs alone through the same fitted profile.
    """
    cen_sigma, g_sigma, T_min, T_max, F_min, F_max = prior_bounds(prior)
    if band is None:
        band = np.zeros(len(images), dtype=np.int64)
    pars, converged, n_iter, chi2, H, s2n_num, s2n_den = _lm(
        np.asarray(init, dtype=np.float64), images, weights, vs, us, areas,
        psf_T, band, cen_sigma, g_sigma, T_min, T_max, F_min, F_max,
        LM_PARS["max_iter"], LM_PARS["ftol"], LM_PARS["xtol"],
        LM_PARS["accept_tol"], G_MAX, DET_MIN,
        LM_STEP_PARS["init_lam"], LM_STEP_PARS["lam_down"],
        LM_STEP_PARS["lam_up"], LM_STEP_PARS["lam_min"],
        LM_STEP_PARS["lam_max"], LM_STEP_PARS["lam_exhausted"],
        LM_STEP_PARS["grad_tol"], LM_STEP_PARS["diag_floor"],
        LM_STEP_PARS["diag_reg"],
    )
    if not converged or not _det_ok(pars, psf_T, DET_MIN):
        return assemble_fit_result(None, None, 0.0, FIT_FAILED, n_iter)
    n_par = len(pars)
    n_pix = int(np.count_nonzero(weights > 0))
    try:
        cov = np.linalg.inv(H + LM_STEP_PARS["cov_reg"] * np.eye(n_par)) * (
            chi2 / max(n_pix - n_par, 1)
        )
    except np.linalg.LinAlgError:
        return assemble_fit_result(None, None, 0.0, FIT_FAILED, n_iter)
    if not (
        n_pix > n_par
        and np.all(np.isfinite(cov)) and np.all(np.diag(cov) > 0)
    ):
        return assemble_fit_result(None, None, 0.0, FIT_FAILED, n_iter)
    num, den = s2n_num.sum(), s2n_den.sum()
    s2n = num / math.sqrt(den) if den > 0 else 0.0
    s2n_band = s2n_num / np.sqrt(np.maximum(s2n_den, 1.0e-300)) if n_par > 6 else None
    return assemble_fit_result(pars, cov, s2n, 0, n_iter, s2n_band=s2n_band)


@njit(cache=True, fastmath=True)
def _template_flux_nb(images, weights, vs, us, areas, psf_T, det_min, flux_min, flux_max):
    """Least-squares flux of a PSF-shaped template at the origin, in
    [flux_min, flux_max]."""
    xc = 0.0
    m2 = 0.0
    E, Ny, Nx = images.shape
    for e in range(E):
        s2 = max(0.5 * psf_T[e], math.sqrt(det_min))
        inv_s2 = 1.0 / s2
        anorm = areas[e] / (2.0 * math.pi * s2)
        for r in range(Ny):
            for c in range(Nx):
                w = weights[e, r, c]
                if w <= 0.0:
                    continue
                q = (vs[e, r, c] * vs[e, r, c] + us[e, r, c] * us[e, r, c]) * inv_s2
                if q > 200.0:
                    continue
                tpl = anorm * math.exp(-0.5 * q)
                tw = tpl * w
                xc += tw * images[e, r, c]
                m2 += tw * tpl
    return min(max(xc / max(m2, 1.0e-30), flux_min), flux_max)


def _template_flux(images, weights, vs, us, areas, psf_T):
    return _template_flux_nb(
        images, weights, vs, us, areas, psf_T,
        DET_MIN, FLUX_INIT_MIN, FLUX_INIT_MAX,
    )


@njit(cache=True, fastmath=True)
def _sky_grid_nb(ny, nx, row0, col0, dudcol, dudrow, dvdcol, dvdrow):
    """Sky offsets ``(v, u)`` [arcsec] of every pixel from pixel ``(row0, col0)``."""
    v = np.empty((ny, nx), dtype=np.float64)
    u = np.empty((ny, nx), dtype=np.float64)
    for r in range(ny):
        dr = r - row0
        vr = dvdrow * dr
        ur = dudrow * dr
        for c in range(nx):
            dc = c - col0
            v[r, c] = vr + dvdcol * dc
            u[r, c] = ur + dudcol * dc
    return v, u


def _sky_grid(jacobian, shape):
    """Sky offsets ``(v, u)`` [arcsec] of every pixel from the Jacobian origin."""
    return _sky_grid_nb(*shape, *jacobian.get_cen(), *_jmat(jacobian).ravel())


def fit_psf(psf_obs, prior):
    """Fit a Gaussian to an (original) PSF observation, as ngmix's PSFRunner.

    Same model and prior as the galaxy fit, no PSF, the PSF stamp's own
    weight and Jacobian origin, started at T = INIT_T and the stamp's flux.
    """
    v, u = _sky_grid(psf_obs.jacobian, psf_obs.image.shape)
    image = np.asarray(psf_obs.image, dtype=np.float64)[None]
    weight = np.asarray(psf_obs.weight, dtype=np.float64)[None]
    return fit_gauss(
        _start(float(image.sum())), image, weight, v[None], u[None],
        np.array([psf_obs.jacobian.area]), np.zeros(1), prior,
    )


def fit_cold(images, weights, vs, us, areas, psf_T, prior, band=None):
    """Fit from the PSF-template start, and once more from ``T = RETRY_T`` if it fails."""
    if band is None:
        band = np.zeros(len(images), dtype=np.int64)
    flux = [
        _template_flux(*(a[band == k] for a in (images, weights, vs, us, areas, psf_T)))
        for k in range(band.max() + 1)
    ]
    start = _start(flux)
    res = fit_gauss(start, images, weights, vs, us, areas, psf_T, prior, band)
    if res["flags"] != 0:
        retry = fit_gauss(
            _start(flux, T=RETRY_T), images, weights, vs, us, areas, psf_T, prior, band
        )
        if retry["flags"] == 0:
            res = retry
    return res


def fit_bands(images, weights, vs, us, areas, psf_T, prior, joint):
    """:func:`fit_cold`, with the last epoch as a second band if ``joint``.

    The result says whether the fit was joint (``hsc_z``), and a joint one
    carries the S/N of the first band alone (``s2n_r``) beside that of both
    (``s2n``).
    """
    band = np.zeros(len(images), dtype=np.int64)
    if joint:
        band[-1] = 1
    res = fit_cold(images, weights, vs, us, areas, psf_T, prior, band)
    return tag_band_result(res, joint)


def fit_multi_bands(images, weights, vs, us, areas, psf_T, prior, band_names):
    """:func:`fit_cold` with one extra band per trailing epoch named in ``band_names``."""
    band = np.zeros(len(images), dtype=np.int64)
    n_extra = len(band_names)
    n_r = len(images) - n_extra
    for j in range(n_extra):
        band[n_r + j] = j + 1
    res = fit_cold(images, weights, vs, us, areas, psf_T, prior, band)
    res["hsc_z"] = int("z" in band_names)
    res["hsc_g"] = int("g" in band_names)
    if "s2n_band" in res:
        s2n_band = res.pop("s2n_band")
        res["s2n_r"] = float(s2n_band[0])
        for j, b in enumerate(band_names):
            res[f"s2n_{b}"] = float(s2n_band[1 + j])
    if "flux" in res and np.ndim(res["flux"]) > 0:
        for j, b in enumerate(band_names):
            res[f"flux_{b}"] = float(res["flux"][1 + j])
            res[f"flux_err_{b}"] = float(res["flux_err"][1 + j])
    return res


def _normalize_hsc_obs(z_obs=None, hsc_obs=None):
    """Ordered ``[(band, obs), ...]`` list from ``z_obs`` and/or ``hsc_obs``."""
    if hsc_obs is not None:
        return [(b, obs) for b, obs in hsc_obs if obs is not None]
    return [("z", z_obs)] if z_obs is not None else []


def metacal_fit(gal_obs_list, prior, metacal_noise, z_obs=None, hsc_obs=None):
    """Metacalibrate and fit one multi-epoch object.

    Every fit, sheared or not, starts from its own image: the PSF-template
    flux, ``T = 0.25``, round and centred, refit once from ``T = 1`` if it
    fails. The shape is then a function of the image alone, as the metacal
    response assumes; sheared fits started from the noshear solution
    overstate the response of galaxies near the S/N cut.

    Parameters
    ----------
    gal_obs_list : ngmix.observation.ObsList
        The module's per-epoch observations, each with ``.psf`` and
        ``.noise``.
    prior : ngmix.joint_prior.PriorSimpleSep
        The object's fit prior.
    metacal_noise : {"fusion", "fusion_full", "fixnoise"}
        The metacal noise correction.
    z_obs : ngmix.observation.Observation, optional
        The HSC z stamp, metacalibrated as an epoch and fitted as a second
        band: one shape, size and centre, a flux of its own.

    Returns
    -------
    resdict : dict
        One result dict per metacal type (:func:`fit_bands`).
    reconv_fits, orig_fits : list of (dict, float)
        Per-epoch ``(PSF result, weight)`` for the reconvolution kernel and
        for the original PSF, for the module's epoch averaging; z's last.
    """
    extra = _normalize_hsc_obs(z_obs=z_obs, hsc_obs=hsc_obs)
    band_names = [b for b, _ in extra]
    gal_obs_list = list(gal_obs_list) + [obs for _, obs in extra]
    n_epoch = len(gal_obs_list)
    shape = gal_obs_list[0].image.shape
    ims = np.empty((5, n_epoch) + shape)
    wts = np.empty((n_epoch,) + shape)
    vs = np.empty((n_epoch,) + shape)
    us = np.empty((n_epoch,) + shape)
    areas = np.empty(n_epoch)
    psf_T = np.empty(n_epoch)
    reconv_fits = []
    orig_fits = []
    for e, obs in enumerate(gal_obs_list):
        jac = obs.jacobian
        jmat = np.array([[jac.dudcol, jac.dudrow], [jac.dvdcol, jac.dvdrow]])
        ims[:, e], sigma, nvf = metacal_epoch(
            np.asarray(obs.image, dtype=np.float64),
            np.asarray(obs.noise, dtype=np.float64),
            np.asarray(obs.psf.image, dtype=np.float64),
            jmat,
            mode=metacal_noise,
        )
        wts[e] = obs.weight / nvf
        vs[e], us[e] = _sky_grid(jac, shape)
        areas[e] = jac.area
        psf_T[e] = 2.0 * sigma * sigma
        reconv_fits.append((
            {"flags": 0, "g": np.zeros(2), "g_err": np.zeros(2),
             "T": psf_T[e], "T_err": 0.0},
            wts[e].sum(),
        ))
        orig_fits.append((fit_psf(obs.psf, prior), obs.weight.sum()))

    resdict = {
        mtype: fit_multi_bands(ims[i], wts, vs, us, areas, psf_T, prior, band_names)
        for i, mtype in enumerate(METACAL_TYPES)
    }
    return resdict, reconv_fits, orig_fits


# --------------------------------------------------------------------------- #
# Per-image detection
# --------------------------------------------------------------------------- #

def _jmat(jacobian):
    return np.array([
        [jacobian.dudcol, jacobian.dudrow], [jacobian.dvdcol, jacobian.dvdrow],
    ])


def _metacal_epochs(arrays, noise_table):
    """Metacalibrate every epoch of an :func:`.batches.obs_arrays` stamp.

    Returns the ``(5, E, N, N)`` images in ``METACAL_TYPES`` order and each
    epoch's reconvolution sigma [arcsec], noise variance factor and, with
    ``noise_table``, :func:`.per_image_detection.filtered_noise`.
    """
    out = [
        metacal_epoch(
            *(arrays[k][e].astype(np.float64) for k in ("image", "noise", "psf")),
            arrays["jac"][e], mode="fusion", noise_table=noise_table,
        )
        for e in range(len(arrays["image"]))
    ]
    return (np.stack([o[0] for o in out], axis=1),
            *(np.array([o[k] for o in out]) for k in range(1, len(out[0]))))


def detect_patch(gal_obs_list, owns):
    """The rows of a patch's five metacalibrated images
    (:func:`.per_image_detection.patch_rows`)."""
    arrays = obs_arrays(gal_obs_list)
    ims, sigma, nvf, tables = _metacal_epochs(arrays, noise_table=True)
    coadder = coadder_from_arrays(
        arrays["jac"], arrays["offset"], arrays["weight"],
        defect_masks(gal_obs_list), nvf, tables, sigma,
    )
    return patch_rows(coadder, ims, owns)


def metacal_fit_per_image(gal_obs_list, names, prior, rows, z_obs=None, hsc_obs=None):
    """Metacalibrate a stamp and fit, on each image, the rows found there.

    Parameters
    ----------
    gal_obs_list : ngmix.observation.ObsList
        The stamp's per-epoch observations, with no neighbour treatment.
    names : list
        The epochs' names, as in the rows' ``epochs``.
    prior : ngmix.joint_prior.PriorSimpleSep
    rows : list of per_image_detection.Row
        The detections this stamp fits.
    z_obs : ngmix.observation.Observation, optional
        The HSC z stamp, metacalibrated as an epoch. A row with an r epoch,
        whose centre it shows (:func:`.per_image_detection.visible`)
        and whose z PSF is right (:func:`shapepipe.utilities.hsc.psf_wrong_at`)
        is fitted on the epochs and z together, with that row's centre and
        neighbour mask in both bands.

    Returns
    -------
    rows : list of dict
        One per slot (:func:`.per_image_detection.slot_rows`): ``{mtype:
        result}`` where a detected type's result is that of :func:`fit_bands` plus
        :func:`.per_image_detection.detection_columns`, and an undetected
        type's is ``{"detected": 0}``.
    reconv_fits, orig_fits : list of (dict, float)
        As :func:`metacal_fit`.
    """
    extra = _normalize_hsc_obs(z_obs=z_obs, hsc_obs=hsc_obs)
    n_r = len(gal_obs_list)
    all_obs = list(gal_obs_list) + [obs for _, obs in extra]
    arrays = obs_arrays(all_obs)
    ims, sigma, nvf = _metacal_epochs(arrays, noise_table=False)
    wts = arrays["weight"] / nvf[:, None, None]
    psf_T = 2.0 * sigma * sigma
    shape = ims.shape[2:]
    areas = np.array([obs.jacobian.area for obs in all_obs])
    epochs = stamp_epochs(arrays["jac"], arrays["offset"], shape)
    extra_meta = [
        (b, defect_masks([obs])[0], sigma[n_r + k], obs.meta["psf_wrong"])
        for k, (b, obs) in enumerate(extra)
    ]
    per_type = [[] for _ in METACAL_TYPES]
    for row in rows:
        taken, keep_idx, masks, origins = prepare_row_for_stamp_bands(
            row, epochs, names, shape, extra_meta
        )
        idx = np.asarray(keep_idx, dtype=np.intp)
        vs, us = np.stack([
            _sky_grid_nb(*shape, *origin, *jac.ravel())
            for origin, jac in zip(origins, arrays["jac"][idx])
        ], axis=1)
        res = fit_multi_bands(
            ims[row["type"], idx], wts[idx] * ~masks, vs, us,
            areas[idx], psf_T[idx], prior, taken,
        )
        res.update(detection_columns(row))
        per_type[row["type"]].append(res)
    reconv_fits = [
        ({"flags": 0, "g": np.zeros(2), "g_err": np.zeros(2),
          "T": psf_T[e], "T_err": 0.0}, wts[e].sum())
        for e in range(len(all_obs))
    ]
    orig_fits = [
        (fit_psf(obs.psf, prior), obs.weight.sum()) for obs in all_obs
    ]
    return slot_rows(per_type, METACAL_TYPES), reconv_fits, orig_fits
