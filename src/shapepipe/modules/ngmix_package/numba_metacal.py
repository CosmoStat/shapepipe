"""Numba metacalibration backend for the ngmix module.

Selected with ``NGMIX_BACKEND = numba``: the CPU twin of the JAX engine
(``NGMIX_BACKEND = jax``, :mod:`.jax_backend`), computing the same numbers
one object at a time. It takes the per-epoch ngmix Observations the module
builds (:func:`~shapepipe.modules.ngmix_package.ngmix.make_ngmix_observation`:
masks, weights, noise images, Jacobian origins) and replaces stock ngmix with
compiled code:

* **Metacalibration** (:func:`metacal_epoch`): the FusionFilter metacal
  operator evaluated on a half-plane k grid with GalSim's Quintic
  k-interpolation and lanczos15 maxk rule.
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
    SHARP_PSF_SHARE,
    SHARP_PSF_SIGMA,
    SHEAR_STEP,
    TYPES,
    assemble_fit_result,
    default_pad_and_npix,
    epoch_bands,
    good_fft_size as _good_fft_size,
    obs_arrays,
    prior_bounds,
    shear_matrices,
    start_pars as _start,
    tag_band_result,
)
from . import aperture
from .per_image_detection import (
    coadder_from_arrays,
    defect_masks,
    detection_columns,
    filtered_noise,
    hsc_epochs,
    patch_rows,
    prepare_row_for_stamp,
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
def _gather_nb(tab_f, jy, wy, jx, wx):
    """Quintic interpolation of a cyclic-padded complex table viewed as
    ``(npad + 6, 2 * (npad + 6))`` interleaved real floats."""
    c = jx * 2
    y0, y1, y2, y3, y4, y5 = wy
    w0, w1, w2, w3, w4, w5 = wx
    r0 = (tab_f[jy, c] * y0 + tab_f[jy + 1, c] * y1 + tab_f[jy + 2, c] * y2
          + tab_f[jy + 3, c] * y3 + tab_f[jy + 4, c] * y4 + tab_f[jy + 5, c] * y5)
    i0 = (tab_f[jy, c + 1] * y0 + tab_f[jy + 1, c + 1] * y1 + tab_f[jy + 2, c + 1] * y2
          + tab_f[jy + 3, c + 1] * y3 + tab_f[jy + 4, c + 1] * y4 + tab_f[jy + 5, c + 1] * y5)
    r1 = (tab_f[jy, c + 2] * y0 + tab_f[jy + 1, c + 2] * y1 + tab_f[jy + 2, c + 2] * y2
          + tab_f[jy + 3, c + 2] * y3 + tab_f[jy + 4, c + 2] * y4 + tab_f[jy + 5, c + 2] * y5)
    i1 = (tab_f[jy, c + 3] * y0 + tab_f[jy + 1, c + 3] * y1 + tab_f[jy + 2, c + 3] * y2
          + tab_f[jy + 3, c + 3] * y3 + tab_f[jy + 4, c + 3] * y4 + tab_f[jy + 5, c + 3] * y5)
    r2 = (tab_f[jy, c + 4] * y0 + tab_f[jy + 1, c + 4] * y1 + tab_f[jy + 2, c + 4] * y2
          + tab_f[jy + 3, c + 4] * y3 + tab_f[jy + 4, c + 4] * y4 + tab_f[jy + 5, c + 4] * y5)
    i2 = (tab_f[jy, c + 5] * y0 + tab_f[jy + 1, c + 5] * y1 + tab_f[jy + 2, c + 5] * y2
          + tab_f[jy + 3, c + 5] * y3 + tab_f[jy + 4, c + 5] * y4 + tab_f[jy + 5, c + 5] * y5)
    r3 = (tab_f[jy, c + 6] * y0 + tab_f[jy + 1, c + 6] * y1 + tab_f[jy + 2, c + 6] * y2
          + tab_f[jy + 3, c + 6] * y3 + tab_f[jy + 4, c + 6] * y4 + tab_f[jy + 5, c + 6] * y5)
    i3 = (tab_f[jy, c + 7] * y0 + tab_f[jy + 1, c + 7] * y1 + tab_f[jy + 2, c + 7] * y2
          + tab_f[jy + 3, c + 7] * y3 + tab_f[jy + 4, c + 7] * y4 + tab_f[jy + 5, c + 7] * y5)
    r4 = (tab_f[jy, c + 8] * y0 + tab_f[jy + 1, c + 8] * y1 + tab_f[jy + 2, c + 8] * y2
          + tab_f[jy + 3, c + 8] * y3 + tab_f[jy + 4, c + 8] * y4 + tab_f[jy + 5, c + 8] * y5)
    i4 = (tab_f[jy, c + 9] * y0 + tab_f[jy + 1, c + 9] * y1 + tab_f[jy + 2, c + 9] * y2
          + tab_f[jy + 3, c + 9] * y3 + tab_f[jy + 4, c + 9] * y4 + tab_f[jy + 5, c + 9] * y5)
    r5 = (tab_f[jy, c + 10] * y0 + tab_f[jy + 1, c + 10] * y1 + tab_f[jy + 2, c + 10] * y2
          + tab_f[jy + 3, c + 10] * y3 + tab_f[jy + 4, c + 10] * y4 + tab_f[jy + 5, c + 10] * y5)
    i5 = (tab_f[jy, c + 11] * y0 + tab_f[jy + 1, c + 11] * y1 + tab_f[jy + 2, c + 11] * y2
          + tab_f[jy + 3, c + 11] * y3 + tab_f[jy + 4, c + 11] * y4 + tab_f[jy + 5, c + 11] * y5)
    return (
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
    t_img_f, t_noi_f, t_psf_f, npad, npix, k1_y, k1_x, ramp, j_inv_t, j_t,
    shear_mats, psf_flux, sigma_target, kcut_img2, kcut_noi2, pk2, dc2,
    frac, gauss_cut2, floor2, real, cdtype,
):
    """The five types' galaxy images, noise and deconvolution factors on the output half-plane.

    Takes the cyclic-padded tables as interleaved ``(npad + 6, 2 * (npad + 6))``
    real float views and iterates the five shears inside the spatial row loop
    so all five share the same L2-resident table rows. Returns the reconvolved
    galaxies, the co-sheared white noise, the factor ``fN`` of the
    FusionFilter's added noise (using the quarter-turned PSF operator
    ``M_N[t]``), and the power ``|factor|^2`` of the noise in the galaxy image
    and in the added noise.
    """
    nhalf = npix // 2 + 1
    inv_dk = npad / (2.0 * math.pi)
    sig2 = sigma_target * sigma_target
    khs_gal = np.zeros((5, npix, nhalf), dtype=cdtype)
    khs_noi = np.zeros((5, npix, nhalf), dtype=cdtype)
    fN = np.zeros((5, npix, nhalf), dtype=np.complex128)
    pts_h = np.zeros((5, npix, nhalf), dtype=np.float64)
    pts_rot_h = np.zeros((5, npix, nhalf), dtype=np.float64)

    target_re = np.empty((npix, nhalf), dtype=np.float64)
    target_im = np.empty((npix, nhalf), dtype=np.float64)
    in_gmask = np.empty((npix, nhalf), dtype=np.bool_)
    j00, j01, j10, j11 = j_inv_t[0, 0], j_inv_t[0, 1], j_inv_t[1, 0], j_inv_t[1, 1]
    for iy in range(npix):
        ky = k1_y[iy]
        for ix in range(nhalf):
            kx = k1_x[ix]
            ksx = j00 * kx + j01 * ky
            ksy = j10 * kx + j11 * ky
            ks2 = ksx * ksx + ksy * ksy
            amp = psf_flux * math.exp(-0.5 * sig2 * ks2)
            rm = ramp[iy, ix]
            target_re[iy, ix] = amp * rm.real
            target_im[iy, ix] = amp * rm.imag
            in_gmask[iy, ix] = ks2 <= gauss_cut2

    # Output wavevector -> input wavevector, of the galaxy/noise and of the quarter-turned PSF operator.
    M_A = np.empty((5, 2, 2), dtype=np.float64)
    M_N = np.empty((5, 2, 2), dtype=np.float64)
    R90 = np.array([[0.0, -1.0], [1.0, 0.0]])
    for t in range(5):
        M_A[t] = j_t @ shear_mats[t] @ j_inv_t
        M_N[t] = j_t @ (shear_mats[t] @ R90) @ j_inv_t

    exact_t0 = (npad % npix) == 0
    stride = npad // npix

    for iy in range(npix):
        ky = k1_y[iy]
        ky2 = ky * ky
        if exact_t0:
            n00, n01, n10, n11 = M_N[0, 0, 0], M_N[0, 0, 1], M_N[0, 1, 0], M_N[0, 1, 1]
            j_row = (iy * stride) % npad
            nbx, nby = n01 * ky, n11 * ky
            for ix in range(nhalf):
                kx = k1_x[ix]
                a2 = kx * kx + ky2
                in_A = a2 <= pk2
                kxN = n00 * kx + nbx
                kyN = n10 * kx + nby
                in_N = in_gmask[iy, ix] and kxN * kxN + kyN * kyN <= kcut_noi2
                if not (in_A or in_N):
                    continue
                c = ix * stride * 2
                if in_A:
                    dr = float(t_psf_f[j_row, c])
                    di = float(t_psf_f[j_row, c + 1])
                    inv_d = 1.0 / (dr * dr + di * di + floor2)
                    tr, ti = target_re[iy, ix], target_im[iy, ix]
                    fr = (tr * dr + ti * di) * inv_d
                    fi = (ti * dr - tr * di) * inv_d
                    if a2 <= dc2:
                        pts_h[0, iy, ix] = fr * fr + fi * fi
                    if a2 <= kcut_img2:
                        gr = float(t_img_f[j_row, c])
                        gi = float(t_img_f[j_row, c + 1])
                        khs_gal[0, iy, ix] = complex(gr * fr - gi * fi, gr * fi + gi * fr)
                if in_N:
                    khs_noi[0, iy, ix] = complex(t_noi_f[j_row, c], t_noi_f[j_row, c + 1])
            t_start = 1
        else:
            t_start = 0

        for t in range(t_start, 5):
            a00, a01, a10, a11 = M_A[t, 0, 0], M_A[t, 0, 1], M_A[t, 1, 0], M_A[t, 1, 1]
            n00, n01, n10, n11 = M_N[t, 0, 0], M_N[t, 0, 1], M_N[t, 1, 0], M_N[t, 1, 1]
            abx, aby = a01 * ky, a11 * ky
            nbx, nby = n01 * ky, n11 * ky
            for ix in range(nhalf):
                kx = k1_x[ix]
                kxA = a00 * kx + abx
                kyA = a10 * kx + aby
                a2 = kxA * kxA + kyA * kyA
                in_A = a2 <= pk2
                kxN = n00 * kx + nbx
                kyN = n10 * kx + nby
                in_N = in_gmask[iy, ix] and kxN * kxN + kyN * kyN <= kcut_noi2
                if not (in_A or in_N):
                    continue
                jx, wx = _stencil_nb(kxA * inv_dk, npad, real)
                jy, wy = _stencil_nb(kyA * inv_dk, npad, real)
                if in_A:
                    dr, di = _gather_nb(t_psf_f, jy, wy, jx, wx)
                    dr_f, di_f = float(dr), float(di)
                    inv_d = 1.0 / (dr_f * dr_f + di_f * di_f + floor2)
                    tr, ti = target_re[iy, ix], target_im[iy, ix]
                    fr = (tr * dr_f + ti * di_f) * inv_d
                    fi = (ti * dr_f - tr * di_f) * inv_d
                    if a2 <= dc2:
                        pts_h[t, iy, ix] = fr * fr + fi * fi
                    if a2 <= kcut_img2:
                        gr, gi = _gather_nb(t_img_f, jy, wy, jx, wx)
                        khs_gal[t, iy, ix] = complex(gr * fr - gi * fi, gr * fi + gi * fr)
                if in_N:
                    nr, ni = _gather_nb(t_noi_f, jy, wy, jx, wx)
                    khs_noi[t, iy, ix] = complex(nr, ni)

    # Choose the outer axis so kyN stays nearly constant along the inner loop,
    # keeping the active rows of t_psf_f in L2 across all five shears.
    transposed = (
        abs(M_N[0, 0, 1]) + abs(M_N[0, 1, 0])
        > abs(M_N[0, 0, 0]) + abs(M_N[0, 1, 1])
    )
    if transposed:
        for ix in range(nhalf):
            kx = k1_x[ix]
            for t in range(5):
                n00, n01, n10, n11 = M_N[t, 0, 0], M_N[t, 0, 1], M_N[t, 1, 0], M_N[t, 1, 1]
                a00, a01, a10, a11 = M_A[t, 0, 0], M_A[t, 0, 1], M_A[t, 1, 0], M_A[t, 1, 1]
                cx, cy = n00 * kx, n10 * kx
                for iy in range(npix):
                    if not in_gmask[iy, ix]:
                        continue
                    ky = k1_y[iy]
                    kxN = cx + n01 * ky
                    kyN = cy + n11 * ky
                    a2 = kxN * kxN + kyN * kyN
                    if a2 > pk2:
                        continue
                    jx, wx = _stencil_nb(kxN * inv_dk, npad, real)
                    jy, wy = _stencil_nb(kyN * inv_dk, npad, real)
                    dr, di = _gather_nb(t_psf_f, jy, wy, jx, wx)
                    dr_f, di_f = float(dr), float(di)
                    inv_d = 1.0 / (dr_f * dr_f + di_f * di_f + floor2)
                    tr, ti = target_re[iy, ix], target_im[iy, ix]
                    fr = (tr * dr_f + ti * di_f) * inv_d
                    fi = (ti * dr_f - tr * di_f) * inv_d
                    if a2 <= dc2:
                        pts_rot_h[t, iy, ix] = fr * fr + fi * fi
                    if frac != 0.0:
                        kxA = a00 * kx + a01 * ky
                        kyA = a10 * kx + a11 * ky
                        ang = ((kxA + kyA) - (kxN + kyN)) * frac
                        ca, sa = math.cos(ang), math.sin(ang)
                        fr, fi = fr * ca - fi * sa, fr * sa + fi * ca
                    fN[t, iy, ix] = complex(fr, fi)
    else:
        for iy in range(npix):
            ky = k1_y[iy]
            for t in range(5):
                n00, n01, n10, n11 = M_N[t, 0, 0], M_N[t, 0, 1], M_N[t, 1, 0], M_N[t, 1, 1]
                a00, a01, a10, a11 = M_A[t, 0, 0], M_A[t, 0, 1], M_A[t, 1, 0], M_A[t, 1, 1]
                cx, cy = n01 * ky, n11 * ky
                for ix in range(nhalf):
                    if not in_gmask[iy, ix]:
                        continue
                    kx = k1_x[ix]
                    kxN = n00 * kx + cx
                    kyN = n10 * kx + cy
                    a2 = kxN * kxN + kyN * kyN
                    if a2 > pk2:
                        continue
                    jx, wx = _stencil_nb(kxN * inv_dk, npad, real)
                    jy, wy = _stencil_nb(kyN * inv_dk, npad, real)
                    dr, di = _gather_nb(t_psf_f, jy, wy, jx, wx)
                    dr_f, di_f = float(dr), float(di)
                    inv_d = 1.0 / (dr_f * dr_f + di_f * di_f + floor2)
                    tr, ti = target_re[iy, ix], target_im[iy, ix]
                    fr = (tr * dr_f + ti * di_f) * inv_d
                    fi = (ti * dr_f - tr * di_f) * inv_d
                    if a2 <= dc2:
                        pts_rot_h[t, iy, ix] = fr * fr + fi * fi
                    if frac != 0.0:
                        kxA = a00 * kx + a01 * ky
                        kyA = a10 * kx + a11 * ky
                        ang = ((kxA + kyA) - (kxN + kyN)) * frac
                        ca, sa = math.cos(ang), math.sin(ang)
                        fr, fi = fr * ca - fi * sa, fr * sa + fi * ca
                    fN[t, iy, ix] = complex(fr, fi)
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
def _sort_ring_inplace(keys, vals, lo, hi):
    """In-place iterative quicksort with insertion fallback on ``[lo, hi)``."""
    st_lo = np.empty(64, dtype=np.int64)
    st_hi = np.empty(64, dtype=np.int64)
    st_lo[0] = lo
    st_hi[0] = hi
    sp = 1
    while sp > 0:
        sp -= 1
        l = st_lo[sp]
        r = st_hi[sp]
        if r - l <= 16:
            for i in range(l + 1, r):
                kv = keys[i]
                vv = vals[i]
                j = i - 1
                while j >= l and keys[j] > kv:
                    keys[j + 1] = keys[j]
                    vals[j + 1] = vals[j]
                    j -= 1
                keys[j + 1] = kv
                vals[j + 1] = vv
            continue
        piv = keys[(l + r) >> 1]
        i = l
        j = r - 1
        while i <= j:
            while keys[i] < piv:
                i += 1
            while keys[j] > piv:
                j -= 1
            if i <= j:
                kt = keys[i]
                keys[i] = keys[j]
                keys[j] = kt
                vt = vals[i]
                vals[i] = vals[j]
                vals[j] = vt
                i += 1
                j -= 1
        # Push the larger sub-interval first so stack depth stays <= log2(n).
        left_n = j + 1 - l
        right_n = r - i
        if left_n >= right_n:
            if left_n > 1:
                st_lo[sp] = l
                st_hi[sp] = j + 1
                sp += 1
            if right_n > 1:
                st_lo[sp] = i
                st_hi[sp] = r
                sp += 1
        else:
            if right_n > 1:
                st_lo[sp] = i
                st_hi[sp] = r
                sp += 1
            if left_n > 1:
                st_lo[sp] = l
                st_hi[sp] = j + 1
                sp += 1


@njit(cache=True)
def _solve_fusion_filters_nb(pts_h, pts_rot_h, jmat, npix, ktol=1.0e-4):
    """Exact compiled FusionFilter harmonic deficit solve on arbitrary 2x2 WCS."""
    half = npix // 2
    nhalf = half + 1
    scale = math.sqrt(abs(jmat[0, 0] * jmat[1, 1] - jmat[0, 1] * jmat[1, 0]))
    j_inv_t = np.linalg.inv(jmat).T
    inv_dk = npix * scale / (2.0 * math.pi)
    k1 = np.empty(npix, dtype=np.float64)
    for i in range(npix):
        k1[i] = 2.0 * math.pi / npix * (i if i < half else i - npix)
    j00, j01, j10, j11 = j_inv_t[0, 0], j_inv_t[0, 1], j_inv_t[1, 0], j_inv_t[1, 1]

    k_min = k1[half]
    k_max = k1[half - 1]
    max_km = 0.0
    for ky_c in (k_min, k_max):
        for kx_c in (k_min, k_max):
            km = math.hypot(j00 * kx_c + j01 * ky_c, j10 * kx_c + j11 * ky_c)
            if km > max_km:
                max_km = km
    nb = int(round(max_km * inv_dk)) + 1

    # Only rings up to the largest |k_sky| where pts_rot_h > 0 enter hfilt_h.
    eps_t = np.zeros(5, dtype=np.float64)
    max_rot_km = 0.0
    for iy in range(npix):
        ky = k1[iy]
        for ix in range(nhalf):
            p0 = pts_rot_h[0, iy, ix]
            p1 = pts_rot_h[1, iy, ix]
            p2 = pts_rot_h[2, iy, ix]
            p3 = pts_rot_h[3, iy, ix]
            p4 = pts_rot_h[4, iy, ix]
            if p0 <= 0.0 and p1 <= 0.0 and p2 <= 0.0 and p3 <= 0.0 and p4 <= 0.0:
                continue
            if p0 > eps_t[0]:
                eps_t[0] = p0
            if p1 > eps_t[1]:
                eps_t[1] = p1
            if p2 > eps_t[2]:
                eps_t[2] = p2
            if p3 > eps_t[3]:
                eps_t[3] = p3
            if p4 > eps_t[4]:
                eps_t[4] = p4
            kx = k1[ix]
            km = math.hypot(j00 * kx + j01 * ky, j10 * kx + j11 * ky)
            if km > max_rot_km:
                max_rot_km = km
    for t in range(5):
        eps_t[t] *= ktol

    max_need_b = min(nb - 1, int(max_rot_km * inv_dk) + 1)
    nb_act = max_need_b + 1

    # Bounding box on the FFT grid covering every mode with ring <= max_need_b.
    k_lim = (max_need_b + 0.5001) / inv_dk
    inv_dk_pix = npix / (2.0 * math.pi)
    ix_lim = min(
        half, int(math.ceil(math.hypot(jmat[0, 0], jmat[1, 0]) * k_lim * inv_dk_pix)) + 1
    )
    iy_lim = min(
        half, int(math.ceil(math.hypot(jmat[0, 1], jmat[1, 1]) * k_lim * inv_dk_pix)) + 1
    )

    # The power and harmonics at k equal those at -k, so half of a ring's
    # points say all; rings touching the Nyquist row/column or the origin lack
    # some opposites and use every point.
    circle = np.full(nb_act, math.pi)
    circle[0] = 2.0 * math.pi
    k_nyq = k1[half]
    for i in range(npix):
        ki = k1[i]
        b_row = int(round(math.hypot(j00 * ki + j01 * k_nyq, j10 * ki + j11 * k_nyq) * inv_dk))
        if b_row < nb_act:
            circle[b_row] = 2.0 * math.pi
        b_col = int(round(math.hypot(j00 * k_nyq + j01 * ki, j10 * k_nyq + j11 * ki) * inv_dk))
        if b_col < nb_act:
            circle[b_col] = 2.0 * math.pi

    max_pts = min(npix * npix, (2 * iy_lim + 2) * (2 * ix_lim + 2))
    pt_iy = np.empty(max_pts, dtype=np.int32)
    pt_ix = np.empty(max_pts, dtype=np.int32)
    rings = np.empty(max_pts, dtype=np.int32)
    theta = np.empty(max_pts, dtype=np.float64)
    pt_c2 = np.empty(max_pts, dtype=np.float64)
    pt_s2 = np.empty(max_pts, dtype=np.float64)
    pt_c6 = np.empty(max_pts, dtype=np.float64)
    pt_s6 = np.empty(max_pts, dtype=np.float64)
    offsets = np.zeros(nb_act + 1, dtype=np.int64)

    n = 0
    neg_start = max(iy_lim + 1, npix - iy_lim)
    for pass_y in range(2):
        y0 = 0 if pass_y == 0 else neg_start
        y1 = (iy_lim + 1) if pass_y == 0 else npix
        for iy in range(y0, y1):
            ky = k1[iy]
            for ix in range(ix_lim + 1):
                kx = k1[ix]
                ksx = j00 * kx + j01 * ky
                ksy = j10 * kx + j11 * ky
                k2 = ksx * ksx + ksy * ksy
                b = int(round(math.sqrt(k2) * inv_dk))
                if b > max_need_b:
                    continue
                circ = circle[b]
                if circ < 4.0 and ix == 0 and iy > half:
                    continue
                if k2 == 0.0:
                    cc2, ss2, cc6, ss6 = 1.0, 0.0, 1.0, 0.0
                else:
                    inv_k2 = 1.0 / k2
                    cc2 = (ksx * ksx - ksy * ksy) * inv_k2
                    ss2 = 2.0 * ksx * ksy * inv_k2
                    cc6 = cc2 * (4.0 * cc2 * cc2 - 3.0)
                    ss6 = ss2 * (3.0 - 4.0 * ss2 * ss2)
                pt_iy[n] = iy
                pt_ix[n] = ix
                rings[n] = b
                theta[n] = math.atan2(ksy, ksx) % circ
                pt_c2[n], pt_s2[n], pt_c6[n], pt_s6[n] = cc2, ss2, cc6, ss6
                offsets[b + 1] += 1
                n += 1
                if circ >= 4.0 and 0 < ix < half and iy != half:
                    pt_iy[n] = 0 if iy == 0 else npix - iy
                    pt_ix[n] = npix - ix
                    rings[n] = b
                    theta[n] = math.atan2(-ksy, -ksx) % circ
                    pt_c2[n], pt_s2[n], pt_c6[n], pt_s6[n] = cc2, ss2, cc6, ss6
                    offsets[b + 1] += 1
                    n += 1

    # On the Nyquist row (iy == half, ky = -pi), reflecting ix maps (kx, -pi)
    # to (-kx, -pi) rather than (-kx, +pi), so its sky wavevector and ring
    # differ from -(ksx, ksy) whenever the WCS is not axis-aligned.
    if iy_lim == half:
        ky = k1[half]
        for ix in range(half + 1, npix):
            kx = k1[ix]
            ksx = j00 * kx + j01 * ky
            ksy = j10 * kx + j11 * ky
            k2 = ksx * ksx + ksy * ksy
            b = int(round(math.sqrt(k2) * inv_dk))
            if b > max_need_b:
                continue
            circ = circle[b]
            if circ < 4.0:
                continue
            inv_k2 = 1.0 / k2
            cc2 = (ksx * ksx - ksy * ksy) * inv_k2
            ss2 = 2.0 * ksx * ksy * inv_k2
            cc6 = cc2 * (4.0 * cc2 * cc2 - 3.0)
            ss6 = ss2 * (3.0 - 4.0 * ss2 * ss2)
            pt_iy[n] = half
            pt_ix[n] = ix
            rings[n] = b
            theta[n] = math.atan2(ksy, ksx) % circ
            pt_c2[n], pt_s2[n], pt_c6[n], pt_s6[n] = cc2, ss2, cc6, ss6
            offsets[b + 1] += 1
            n += 1

    for b in range(nb_act):
        offsets[b + 1] += offsets[b]
    pos = offsets[:-1].copy()
    members = np.empty(n, dtype=np.int32)
    m_theta = np.empty(n, dtype=np.float64)
    for i in range(n):
        b = rings[i]
        p = pos[b]
        members[p] = i
        m_theta[p] = theta[i]
        pos[b] = p + 1

    means = np.zeros((5, nb_act + 1), dtype=np.float64)
    c2 = np.zeros((5, nb_act + 1), dtype=np.float64)
    s2 = np.zeros((5, nb_act + 1), dtype=np.float64)
    c6 = np.zeros((5, nb_act + 1), dtype=np.float64)
    s6 = np.zeros((5, nb_act + 1), dtype=np.float64)
    for b in range(nb_act):
        s0, s1 = offsets[b], offsets[b + 1]
        m = s1 - s0
        if m == 0:
            continue
        if m > 1:
            _sort_ring_inplace(m_theta, members, s0, s1)
        circ = circle[b]
        inv_2circ = 0.5 / circ
        before = m_theta[s1 - 1] - circ
        for k in range(s0, s1):
            after = m_theta[k + 1] if k + 1 < s1 else m_theta[s0] + circ
            wi = (after - before) * inv_2circ
            before = m_theta[k]
            i = members[k]
            iy, ix = pt_iy[i], pt_ix[i]
            ry, rx = (iy, ix) if ix < nhalf else (0 if iy == 0 else npix - iy, npix - ix)
            cc2, ss2, cc6, ss6 = pt_c2[i], pt_s2[i], pt_c6[i], pt_s6[i]
            for t in range(5):
                p = wi * pts_h[t, ry, rx]
                means[t, b] += p
                c2[t, b] += cc2 * p
                s2[t, b] += ss2 * p
                c6[t, b] += cc6 * p
                s6[t, b] += ss6 * p

    cmean = np.zeros(nb_act + 1, dtype=np.float64)
    camp2 = np.zeros(nb_act + 1, dtype=np.float64)
    camp6 = np.zeros(nb_act + 1, dtype=np.float64)
    for b in range(nb_act):
        mm = a2 = a6 = 0.0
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
    for pass_y in range(2):
        y0 = 0 if pass_y == 0 else neg_start
        y1 = (iy_lim + 1) if pass_y == 0 else npix
        for iy in range(y0, y1):
            ky = k1[iy]
            for ix in range(ix_lim + 1):
                if (
                    pts_rot_h[0, iy, ix] <= 0.0
                    and pts_rot_h[1, iy, ix] <= 0.0
                    and pts_rot_h[2, iy, ix] <= 0.0
                    and pts_rot_h[3, iy, ix] <= 0.0
                    and pts_rot_h[4, iy, ix] <= 0.0
                ):
                    continue
                km, cc2, ss2, cc6, ss6 = _polar_nb(j_inv_t, ky, k1[ix])
                kf = km * inv_dk
                b0 = int(kf)
                if b0 >= nb - 1:
                    b0 = nb - 2
                    frac_b = 1.0
                else:
                    frac_b = kf - b0
                b1 = b0 + 1
                omf = 1.0 - frac_b
                cm_interp = omf * cmean[b0] + frac_b * cmean[b1]
                a2k = omf * camp2[b0] + frac_b * camp2[b1]
                a6k = omf * camp6[b0] + frac_b * camp6[b1]
                c2_2, s2_2, c6_2, s6_2 = 2.0 * cc2, 2.0 * ss2, 2.0 * cc6, 2.0 * ss6
                for t in range(5):
                    pt = pts_rot_h[t, iy, ix]
                    if pt <= 0.0:
                        continue
                    taper = pt / (pt + eps_t[t])
                    dm = cm_interp - (omf * means[t, b0] + frac_b * means[t, b1])
                    c2k = omf * c2[t, b0] + frac_b * c2[t, b1]
                    s2k = omf * s2[t, b0] + frac_b * s2[t, b1]
                    c6k = omf * c6[t, b0] + frac_b * c6[t, b1]
                    s6k = omf * s6[t, b0] + frac_b * s6[t, b1]
                    padd = (
                        dm
                        + (a2k - c2k * c2_2 - s2k * s2_2)
                        + (a6k - c6k * c6_2 - s6k * s6_2)
                    )
                    if padd > 0.0:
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
    j00, j01, j10, j11 = jmat[0, 0], jmat[0, 1], jmat[1, 0], jmat[1, 1]
    det_j = j00 * j11 - j01 * j10
    area = abs(det_j)
    if area <= 1e-200:
        return 0.0, False

    irr = 2.0 * area
    icc = 2.0 * area
    irc = 0.0
    v0 = 0.0
    u0 = 0.0
    e1_old = 1e9
    e2_old = 1e9
    T_old = 1e9
    ok = False

    if n <= 64:
        # Pack nonzero pixels once so every iteration walks a compact flat list.
        cnt = 0
        for r in range(n):
            for c in range(n):
                if psf_img[r, c] != 0.0:
                    cnt += 1
        if cnt == 0:
            return 0.0, False
        p_u = np.empty(cnt, dtype=np.float64)
        p_v = np.empty(cnt, dtype=np.float64)
        p_val = np.empty(cnt, dtype=np.float64)
        k = 0
        for r in range(n):
            dr = r - cen
            ur, vr = j01 * dr, j11 * dr
            for c in range(n):
                val = psf_img[r, c]
                if val != 0.0:
                    dc = c - cen
                    p_u[k] = j00 * dc + ur
                    p_v[k] = j10 * dc + vr
                    p_val[k] = val
                    k += 1
        for _ in range(maxiter):
            det = irr * icc - irc * irc
            if det <= 1e-200:
                break
            idet = 1.0 / det
            drr = irr * idet
            drc = irc * idet
            dcc = icc * idet
            drc2 = 2.0 * drc
            sv = su = sf = 0.0
            for i in range(cnt):
                u = p_u[i]
                v = p_v[i]
                dv = v - v0
                du = u - u0
                chi2 = dcc * dv * dv + drr * du * du - drc2 * dv * du
                if 0.0 <= chi2 < 100.0:
                    wd = math.exp(-0.5 * chi2) * p_val[i]
                    sv += wd * v
                    su += wd * u
                    sf += wd
            if sf <= 0.0:
                break
            v0 = sv / sf
            u0 = su / sf

            s1 = s2 = sT = sf = 0.0
            for i in range(cnt):
                dv = p_v[i] - v0
                du = p_u[i] - u0
                chi2 = dcc * dv * dv + drr * du * du - drc2 * dv * du
                if 0.0 <= chi2 < 100.0:
                    wd = math.exp(-0.5 * chi2) * p_val[i]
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
    else:
        # Large stamps (patches): bound each iteration to the exact chi2 < 100 box.
        inv_dj = 1.0 / det_j
        ji00, ji01 = j11 * inv_dj, -j01 * inv_dj
        ji10, ji11 = -j10 * inv_dj, j00 * inv_dj
        c_reach = math.hypot(ji00, ji01)
        r_reach = math.hypot(ji10, ji11)
        for _ in range(maxiter):
            det = irr * icc - irc * irc
            if det <= 1e-200:
                break
            idet = 1.0 / det
            drr = irr * idet
            drc = irc * idet
            dcc = icc * idet
            drc2 = 2.0 * drc
            lam_max = 0.5 * (irr + icc + math.hypot(irr - icc, 2.0 * irc))
            rad_sky = math.sqrt(100.0 * lam_max) + 1e-9
            c_cen = cen + ji00 * u0 + ji01 * v0
            r_cen = cen + ji10 * u0 + ji11 * v0
            r_lo = max(0, int(math.floor(r_cen - rad_sky * r_reach)))
            r_hi = min(n, int(math.ceil(r_cen + rad_sky * r_reach)) + 1)
            c_lo = max(0, int(math.floor(c_cen - rad_sky * c_reach)))
            c_hi = min(n, int(math.ceil(c_cen + rad_sky * c_reach)) + 1)

            sv = su = sf = 0.0
            for r in range(r_lo, r_hi):
                dr = r - cen
                ur, vr = j01 * dr, j11 * dr
                for c in range(c_lo, c_hi):
                    val = psf_img[r, c]
                    if val == 0.0:
                        continue
                    dc = c - cen
                    u = j00 * dc + ur
                    v = j10 * dc + vr
                    dv = v - v0
                    du = u - u0
                    chi2 = dcc * dv * dv + drr * du * du - drc2 * dv * du
                    if 0.0 <= chi2 < 100.0:
                        wd = math.exp(-0.5 * chi2) * val
                        sv += wd * v
                        su += wd * u
                        sf += wd
            if sf <= 0.0:
                break
            v0 = sv / sf
            u0 = su / sf

            c_cen = cen + ji00 * u0 + ji01 * v0
            r_cen = cen + ji10 * u0 + ji11 * v0
            r_lo = max(0, int(math.floor(r_cen - rad_sky * r_reach)))
            r_hi = min(n, int(math.ceil(r_cen + rad_sky * r_reach)) + 1)
            c_lo = max(0, int(math.floor(c_cen - rad_sky * c_reach)))
            c_hi = min(n, int(math.ceil(c_cen + rad_sky * c_reach)) + 1)

            s1 = s2 = sT = sf = 0.0
            for r in range(r_lo, r_hi):
                dr = r - cen
                ur, vr = j01 * dr, j11 * dr
                for c in range(c_lo, c_hi):
                    val = psf_img[r, c]
                    if val == 0.0:
                        continue
                    dc = c - cen
                    u = j00 * dc + ur
                    v = j10 * dc + vr
                    dv = v - v0
                    du = u - u0
                    chi2 = dcc * dv * dv + drr * du * du - drc2 * dv * du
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
    """The reconvolution sigma [arcsec] for a PSF stamp before its dilation by
    ``1 + 2 step``, and whether the stamp has one: from the adaptive moments,
    or ``SHARP_PSF_SIGMA`` for a PSF too sharp to have them."""
    sigma, ok = _psf_sigma_nb(
        psf_img, jmat, ADMOM_MAXITER, ADMOM_ETOL, ADMOM_TTOL, PSF_DILATION_MAX
    )
    if not ok:
        c = psf_img.shape[0] // 2
        ok = bool(
            psf_img[c - 1:c + 2, c - 1:c + 2].sum() > SHARP_PSF_SHARE * psf_img.sum() > 0
        )
        sigma = SHARP_PSF_SIGMA if ok else 0.0
    return sigma, ok


def _rfft2_shifted(src: np.ndarray, npad: int, dim: int, r: int, real, pad=None):
    """``rfft2`` of ``src`` shifted by ``(-r, -r)`` mod ``npad``.

    For small stamps (``dim <= 64``), skips the zero rows via separable
    1D ``rfft`` + ``fft`` inside L2 cache; for large patches, runs a single
    cache-tiled 2D ``rfft2`` on ``pad`` to keep the working set inside L3.
    """
    tail = dim - r
    if dim <= 64:
        rows = np.zeros((dim, npad), dtype=real)
        rows[:tail, :tail] = src[r:, r:]
        rows[:tail, -r:] = src[r:, :r]
        rows[tail:, :tail] = src[:r, r:]
        rows[tail:, -r:] = src[:r, :r]
        row_fft = sp_fft.rfft(rows, axis=-1)
        full = np.zeros((npad, npad // 2 + 1), dtype=row_fft.dtype)
        full[:tail, :] = row_fft[:tail, :]
        full[-r:, :] = row_fft[tail:, :]
        return sp_fft.fft(full, axis=-2)
    pad.fill(0.0)
    pad[:tail, :tail] = src[r:, r:]
    pad[:tail, -r:] = src[r:, :r]
    pad[-r:, :tail] = src[:r, r:]
    pad[-r:, -r:] = src[:r, :r]
    return sp_fft.rfft2(pad)


def _cropped_irfft2(khs_gal, npix, lo, dim):
    """Separable irfft2 returning only the ``[lo:lo+dim, lo:lo+dim]`` crop."""
    y = sp_fft.ifft(khs_gal, n=npix, axis=-2)
    return sp_fft.irfft(y[:, lo : lo + dim, :], n=npix, axis=-1)[
        :, :, lo : lo + dim
    ]


def metacal_epoch(
    image: np.ndarray,
    noise: np.ndarray,
    psf: np.ndarray,
    jmat: np.ndarray,
    sigma_target: float = None,
    noise_table: bool = False,
):
    """Metacalibrate one epoch with FusionFilter and a round fitgauss target.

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
        Returned with ``noise_table=True``: the variance of the noise of the
        ``noshear`` image after round Gaussian filters of the widths
        ``per_image_detection.NOISE_SIGMAS``, per unit input pixel variance.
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

    # Patches serve the search only, so single precision is enough for them.
    real = np.float32 if dim > 64 else np.float64
    cdtype = np.complex64 if dim > 64 else np.complex128
    pad = np.zeros((npad, npad), dtype=real) if dim > 64 else None
    h_psf = _rfft2_shifted(psf, npad, dim, r, real, pad)
    t_psf = _mirror_rfft_pad_nb(h_psf, npad)
    psf_maxk = _maxk_scan_half_nb(h_psf, psf_flux, npad, LANCZOS15_KRANGE_PIX)
    h_img = _rfft2_shifted(image, npad, dim, r, real, pad)
    t_img = _mirror_rfft_pad_nb(h_img, npad)
    img_maxk = _maxk_scan_half_nb(
        h_img, float(image.sum()), npad, LANCZOS15_KRANGE_PIX
    )
    h_noi = _rfft2_shifted(noise, npad, dim, r, real, pad)
    t_noi = _mirror_rfft_pad_nb(h_noi, npad)
    noi_maxk = _maxk_scan_half_nb(
        h_noi, float(noise.sum()), npad, LANCZOS15_KRANGE_PIX
    )

    dk_pad = 2.0 * math.pi / npad
    max_ix_d = min(int(math.ceil(LANCZOS15_KRANGE_PIX / dk_pad)), npad // 2)
    j_inv_t = np.ascontiguousarray(np.linalg.inv(jmat).T)
    j_t = np.ascontiguousarray(jmat.T)
    khs_gal, khs_noi, fN, pts_h, pts_rot_h = _build_nb(
        t_img.view(real), t_noi.view(real), t_psf.view(real),
        npad, npix, k1_y, k1_x, ramp, j_inv_t, j_t,
        _SHEAR_MATS, psf_flux, sigma_target,
        min(img_maxk, psf_maxk) ** 2, min(noi_maxk, psf_maxk) ** 2, psf_maxk ** 2,
        min((max_ix_d + 1) * dk_pad, psf_maxk) ** 2,
        frac, 2.0 * math.log(1.0e5) / (sigma_target * sigma_target),
        (DECONV_FLOOR * psf_flux) ** 2, real, cdtype,
    )

    hfilt_h, nvf = _solve_fusion_filters_nb(pts_h, pts_rot_h, jmat, npix)
    _add_noise_nb(khs_gal, khs_noi, fN, hfilt_h)
    ims = _cropped_irfft2(khs_gal, npix, lo, dim)
    if noise_table:
        transfer = pts_h[0] + hfilt_h[0] ** 2 * pts_rot_h[0]
        return ims, sigma_target, float(nvf), filtered_noise(
            transfer, k1_x, k1_y, j_inv_t, npix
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
    bins = np.full((E, Ny, Nx), -1, dtype=np.int8)
    total = 0
    for e in range(E):
        for r in range(Ny):
            for c in range(Nx):
                if weights[e, r, c] > 0.0:
                    v = vs[e, r, c]
                    u = us[e, r, c]
                    b = int(math.sqrt(v * v + u * u) * inv_dr)
                    if b >= nrings:
                        b = nrings - 1
                    bins[e, r, c] = b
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
    prev_w = -1.0
    prev_ie = 0.0
    for e in range(E):
        for r in range(Ny):
            for c in range(Nx):
                b = bins[e, r, c]
                if b >= 0:
                    w = weights[e, r, c]
                    if w != prev_w:
                        prev_w = w
                        prev_ie = math.sqrt(w)
                    idx = ring_pos[e, b]
                    ring_pos[e, b] = idx + 1
                    im = images[e, r, c]
                    p_im[idx] = im
                    p_ie[idx] = prev_ie
                    p_v[idx] = vs[e, r, c]
                    p_u[idx] = us[e, r, c]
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
def _data_normal_into(
    pars, p_im, p_ie, p_v, p_u, ring_off, ring_tail,
    areas, psf_T, band, det_min, H_band, grad_band, H, grad, s2n_num, s2n_den,
):
    """Fill ``H``, ``grad``, ``s2n_num``, ``s2n_den`` in place and return data chi2."""
    n_band = pars.shape[0] - 5
    n_par = 5 + n_band
    H_band.fill(0.0)
    grad_band.fill(0.0)
    H.fill(0.0)
    grad.fill(0.0)
    s2n_num.fill(0.0)
    s2n_den.fill(0.0)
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

    for k in range(n_band):
        for a in range(6):
            ia = a if a < 5 else 5 + k
            grad[ia] += grad_band[k, a]
            for b in range(a, 6):
                ib = b if b < 5 else 5 + k
                H[ia, ib] += H_band[k, a, b]
    for a in range(n_par):
        for b in range(a + 1, n_par):
            H[b, a] = H[a, b]
    return chi2


@njit(cache=True, inline="always")
def _solve_spd_inplace(A, grad, dp):
    """Solve ``A @ dp = -grad`` for SPD ``A`` via in-place Cholesky; zero ``dp`` on failure."""
    n = grad.shape[0]
    for i in range(n):
        for j in range(i):
            s = A[i, j]
            for k in range(j):
                s -= A[i, k] * A[j, k]
            A[i, j] = s / A[j, j]
        s = A[i, i]
        for k in range(i):
            s -= A[i, k] * A[i, k]
        if s <= 0.0 or not math.isfinite(s):
            for a in range(n):
                dp[a] = 0.0
            return
        A[i, i] = math.sqrt(s)
    for i in range(n):
        s = -grad[i]
        for k in range(i):
            s -= A[i, k] * dp[k]
        dp[i] = s / A[i, i]
    for i in range(n - 1, -1, -1):
        s = dp[i]
        for k in range(i + 1, n):
            s -= A[k, i] * dp[k]
        v = s / A[i, i]
        if not math.isfinite(v):
            for a in range(n):
                dp[a] = 0.0
            return
        dp[i] = v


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
    n_band = n_par - 5
    if not _det_ok(pars, psf_T, det_min):
        none = np.zeros(n_band)
        return pars, False, 0, 0.0, np.zeros((n_par, n_par)), none, none
    p_im, p_ie, p_v, p_u, ring_off, ring_tail = _pack_active(
        images, weights, vs, us
    )
    H_band = np.empty((n_band, 6, 6), dtype=np.float64)
    grad_band = np.empty((n_band, 6), dtype=np.float64)
    H = np.empty((n_par, n_par), dtype=np.float64)
    grad = np.empty(n_par, dtype=np.float64)
    s2n_num = np.empty(n_band, dtype=np.float64)
    s2n_den = np.empty(n_band, dtype=np.float64)
    chi2 = _data_normal_into(
        pars, p_im, p_ie, p_v, p_u, ring_off, ring_tail,
        areas, psf_T, band, det_min, H_band, grad_band, H, grad, s2n_num, s2n_den,
    )
    _prior_normal(pars, cen_sigma, g_sigma, H, grad)
    # Track cost from _data_cost + _prior_cost so step acceptance compares
    # identical fastmath codegen at high weights (e.g. PSF fits).
    cost = 0.5 * (
        _data_cost(pars, p_im, p_ie, p_v, p_u, ring_off, ring_tail, areas, psf_T, band, det_min)
        + _prior_cost(pars, cen_sigma, g_sigma)
    )
    if not math.isfinite(cost):
        return pars, False, 0, chi2, H, s2n_num, s2n_den
    lam = init_lam
    loose = False
    A = np.empty((n_par, n_par), dtype=np.float64)
    dp = np.empty(n_par, dtype=np.float64)
    trial = np.empty(n_par, dtype=np.float64)
    for it in range(max_iter):
        for a in range(n_par):
            for b in range(a):
                A[a, b] = H[a, b]
            A[a, a] = H[a, a] + lam * max(H[a, a], diag_floor) + diag_reg
        _solve_spd_inplace(A, grad, dp)
        for a in range(n_par):
            trial[a] = pars[a] + dp[a]
        tcost = np.inf
        if _in_bounds(trial, g_max, T_min, T_max, F_min, F_max) and _det_ok(trial, psf_T, det_min):
            tcost = 0.5 * (
                _data_cost(trial, p_im, p_ie, p_v, p_u, ring_off, ring_tail, areas, psf_T, band, det_min)
                + _prior_cost(trial, cen_sigma, g_sigma)
            )
        if tcost < cost:
            rel_df = abs(cost - tcost) / max(cost, 1.0e-12)
            dp2 = 0.0
            p2 = 0.0
            for a in range(n_par):
                dp2 += dp[a] * dp[a]
                p2 += pars[a] * pars[a]
                pars[a] = trial[a]
            rel_dx = math.sqrt(dp2) / max(math.sqrt(p2), 1.0e-6)
            chi2 = _data_normal_into(
                pars, p_im, p_ie, p_v, p_u, ring_off, ring_tail,
                areas, psf_T, band, det_min, H_band, grad_band, H, grad, s2n_num, s2n_den,
            )
            _prior_normal(pars, cen_sigma, g_sigma, H, grad)
            cost = tcost
            lam = max(lam * lam_down, lam_min)
            loose = rel_df < accept_tol or rel_dx < accept_tol
            if rel_df < ftol or rel_dx < xtol:
                return pars, True, it + 1, chi2, H, s2n_num, s2n_den
        elif lam >= lam_exhausted:
            g2 = 0.0
            for a in range(n_par):
                g2 += grad[a] * grad[a]
            return (
                pars,
                math.sqrt(g2) < grad_tol,
                it + 1,
                chi2,
                H,
                s2n_num,
                s2n_den,
            )
        else:
            lam = min(lam * lam_up, lam_max)
    return pars, loose, max_iter, chi2, H, s2n_num, s2n_den


@njit(cache=True)
def _count_pos_nb(weights):
    """Number of strictly positive entries in ``weights`` without a temporary mask."""
    n = 0
    E, Ny, Nx = weights.shape
    for e in range(E):
        for r in range(Ny):
            for c in range(Nx):
                if weights[e, r, c] > 0.0:
                    n += 1
    return n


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
        rows. ngmix multiplies it by chi2/dof; here the weights are the pixels'
        inverse variances, and on a metacalibrated image chi2/dof is about 0.25
        only because the smoothing takes away noise of high frequencies, which
        the fit doesn't see. A fit of several bands has one ``flux`` and
        ``flux_err`` per band, and ``s2n_band``, the S/N of each band's
        epochs alone through the same fitted profile.
    """
    cen_sigma, g_sigma, T_min, T_max, F_min, F_max = prior_bounds(prior)
    if band is None:
        band = np.zeros(len(images), dtype=np.int64)
    pars, converged, n_iter, _, H, s2n_num, s2n_den = _lm(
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
    n_pix = int(_count_pos_nb(weights))
    try:
        cov = np.linalg.inv(H + LM_STEP_PARS["cov_reg"] * np.eye(n_par))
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
def _template_flux_bands_nb(images, weights, vs, us, areas, psf_T, band, n_band, det_min, flux_min, flux_max):
    """Per-band least-squares flux of a PSF-shaped template at the origin."""
    xc = np.zeros(n_band, dtype=np.float64)
    m2 = np.zeros(n_band, dtype=np.float64)
    E, Ny, Nx = images.shape
    min_s2 = math.sqrt(det_min)
    for e in range(E):
        k = band[e]
        s2 = max(0.5 * psf_T[e], min_s2)
        inv_s2 = 1.0 / s2
        anorm = areas[e] / (2.0 * math.pi * s2)
        xce = 0.0
        m2e = 0.0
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
                xce += tw * images[e, r, c]
                m2e += tw * tpl
        xc[k] += xce
        m2[k] += m2e
    out = np.empty(n_band, dtype=np.float64)
    for k in range(n_band):
        out[k] = min(max(xc[k] / max(m2[k], 1.0e-30), flux_min), flux_max)
    return out


def _template_flux(images, weights, vs, us, areas, psf_T):
    band = np.zeros(len(images), dtype=np.int64)
    return float(_template_flux_bands_nb(
        images, weights, vs, us, areas, psf_T, band, 1,
        DET_MIN, FLUX_INIT_MIN, FLUX_INIT_MAX,
    )[0])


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


@njit(cache=True, fastmath=True)
def _sky_grids_nb(ny, nx, origins, jacs, use):
    """Sky offsets ``(vs, us)`` of shape ``(len(use), ny, nx)`` for one row's epochs."""
    E = use.shape[0]
    vs = np.empty((E, ny, nx), dtype=np.float64)
    us = np.empty((E, ny, nx), dtype=np.float64)
    for e in range(E):
        idx = use[e]
        row0 = origins[e, 0]
        col0 = origins[e, 1]
        dudcol = jacs[idx, 0, 0]
        dudrow = jacs[idx, 0, 1]
        dvdcol = jacs[idx, 1, 0]
        dvdrow = jacs[idx, 1, 1]
        for r in range(ny):
            dr = r - row0
            vr = dvdrow * dr
            ur = dudrow * dr
            for c in range(nx):
                dc = c - col0
                vs[e, r, c] = vr + dvdcol * dc
                us[e, r, c] = ur + dudcol * dc
    return vs, us


@njit(cache=True)
def _masked_weights_nb(wts, use, masks):
    """Copy ``wts[use]`` scaled by ``1 - masks``, in one allocation."""
    E = use.shape[0]
    ny, nx = masks.shape[1], masks.shape[2]
    out = np.empty((E, ny, nx), dtype=np.float64)
    for e in range(E):
        idx = use[e]
        for r in range(ny):
            for c in range(nx):
                m = masks[e, r, c]
                if m == 0.0:
                    out[e, r, c] = wts[idx, r, c]
                elif m >= 1.0:
                    out[e, r, c] = 0.0
                else:
                    out[e, r, c] = wts[idx, r, c] * (1.0 - m)
    return out


def _sky_grid(jacobian, shape):
    """Sky offsets ``(v, u)`` [arcsec] of every pixel from the Jacobian origin."""
    return _sky_grid_nb(
        *shape, *jacobian.get_cen(),
        jacobian.dudcol, jacobian.dudrow, jacobian.dvdcol, jacobian.dvdrow,
    )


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
    n_band = int(band.max()) + 1
    flux = _template_flux_bands_nb(
        images, weights, vs, us, areas, psf_T, band, n_band,
        DET_MIN, FLUX_INIT_MIN, FLUX_INIT_MAX,
    )
    start = _start(flux)
    res = fit_gauss(start, images, weights, vs, us, areas, psf_T, prior, band)
    if res["flags"] != 0:
        retry = fit_gauss(
            _start(flux, T=RETRY_T), images, weights, vs, us, areas, psf_T, prior, band
        )
        if retry["flags"] == 0:
            res = retry
    return res


def fit_bands(images, weights, vs, us, areas, psf_T, prior, bands):
    """:func:`fit_cold` with one flux for r and one for each Subaru band of
    ``bands``, whose stamps are the last epochs; the result as
    :func:`.batches.tag_band_result` names it."""
    band = epoch_bands(len(images), len(bands)).astype(np.int64)
    res = fit_cold(images, weights, vs, us, areas, psf_T, prior, band)
    return tag_band_result(res, bands)


def metacal_fit(gal_obs_list, prior, hsc_obs=()):
    """Metacalibrate and fit one multi-epoch object.

    Every fit, sheared or not, starts from its own image: the PSF-template
    flux, ``T = 0.25``, round and centred, refit once from ``T = 1`` if it
    fails. ``hsc_obs`` lists the ``(band, observation)`` of the Subaru coadds
    fitted with the epochs.
    """
    bands = [band for band, _ in hsc_obs]
    gal_obs_list = [*gal_obs_list, *(obs for _, obs in hsc_obs)]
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
        sig_cached = obs.meta.get("psf_sigma")
        ims[:, e], sigma, nvf = metacal_epoch(
            np.asarray(obs.image, dtype=np.float64),
            np.asarray(obs.noise, dtype=np.float64),
            np.asarray(obs.psf.image, dtype=np.float64),
            jmat,
            sigma_target=(
                sig_cached * (1.0 + 2.0 * SHEAR_STEP)
                if sig_cached is not None else None
            ),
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
        mtype: fit_bands(ims[i], wts, vs, us, areas, psf_T, prior, bands)
        for i, mtype in enumerate(METACAL_TYPES)
    }
    return resdict, reconv_fits, orig_fits


# --------------------------------------------------------------------------- #
# Per-image detection
# --------------------------------------------------------------------------- #

def _metacal_epochs(arrays, noise_table, psf_sigmas=None):
    """Metacalibrate every epoch of an :func:`.batches.obs_arrays` stamp.

    Returns the ``(5, E, N, N)`` images in ``METACAL_TYPES`` order and each
    epoch's reconvolution sigma [arcsec], noise variance factor and, with
    ``noise_table``, :func:`.per_image_detection.filtered_noise`.
    """
    dil = 1.0 + 2.0 * SHEAR_STEP
    out = [
        metacal_epoch(
            *(arrays[k][e].astype(np.float64) for k in ("image", "noise", "psf")),
            arrays["jac"][e],
            sigma_target=(
                psf_sigmas[e] * dil
                if psf_sigmas is not None and psf_sigmas[e] is not None
                else None
            ),
            noise_table=noise_table,
        )
        for e in range(len(arrays["image"]))
    ]
    return (np.stack([o[0] for o in out], axis=1),
            *(np.array([o[k] for o in out]) for k in range(1, len(out[0]))))


def detect_patch(gal_obs_list, owns, n_hsc=0, counts=None):
    """The rows of a patch's five metacalibrated images
    (:func:`.per_image_detection.patch_rows`). The last ``n_hsc`` observations
    are Subaru's."""
    arrays = obs_arrays(gal_obs_list)
    psf_sigmas = [obs.meta.get("psf_sigma") for obs in gal_obs_list]
    ims, sigma, nvf, tables = _metacal_epochs(
        arrays, noise_table=True, psf_sigmas=psf_sigmas
    )
    coadder = coadder_from_arrays(
        arrays["jac"], arrays["offset"], arrays["weight"],
        defect_masks(gal_obs_list), nvf, tables, sigma, n_hsc,
    )
    rows = patch_rows(coadder, ims, owns)
    if counts is not None:
        counts["detections_dropped"] += coadder.n_dropped
    return rows


def metacal_fit_per_image(gal_obs_list, names, prior, rows, hsc_obs=()):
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
    hsc_obs : list of (str, ngmix.observation.Observation)
        The Subaru stamps and their bands, each metacalibrated as an epoch. A
        row is fitted on the r epochs and every Subaru stamp that it takes
        (:func:`.per_image_detection.row_takes`) together, with that row's
        centre and neighbour mask in all bands.

    Returns
    -------
    rows : list of dict
        One per slot (:func:`.per_image_detection.slot_rows`): ``{mtype:
        result}`` where a detected type's result is that of :func:`fit_bands` plus
        :func:`.per_image_detection.detection_columns` and
        :func:`.aperture.columns`, and an undetected
        type's is ``{"detected": 0}``.
    reconv_fits, orig_fits : list of (dict, float)
        As :func:`metacal_fit`.
    """
    all_obs = [*gal_obs_list, *(obs for _, obs in hsc_obs)]
    arrays = obs_arrays(all_obs)
    psf_sigmas = [obs.meta.get("psf_sigma") for obs in all_obs]
    ims, sigma, nvf = _metacal_epochs(
        arrays, noise_table=False, psf_sigmas=psf_sigmas
    )
    wts = arrays["weight"] / nvf[:, None, None]
    psf_T = 2.0 * sigma * sigma
    shape = ims.shape[2:]
    areas = np.array([obs.jacobian.area for obs in all_obs])
    epochs = stamp_epochs(arrays["jac"], arrays["offset"], shape)
    hsc = hsc_epochs(hsc_obs, sigma, arrays["psf_offset"])
    per_type = [[] for _ in METACAL_TYPES]
    jacs = np.ascontiguousarray(arrays["jac"], dtype=np.float64)
    centre = (np.array(shape) - 1) / 2.0
    for row in rows:
        bands, use, masks, origins = prepare_row_for_stamp(
            row, epochs, names, shape, hsc
        )
        vs, us = _sky_grids_nb(
            shape[0], shape[1],
            np.ascontiguousarray(origins, dtype=np.float64), jacs, use,
        )
        images = ims[row["type"], use]
        weights = _masked_weights_nb(wts, use, masks)
        ap_weights = np.where(masks < 0.5, wts[use], 0.0)
        res = fit_bands(
            images, weights, vs, us, areas[use], psf_T[use], prior, bands,
        )
        res.update(aperture.columns(
            images, ap_weights, jacs[use], origins - centre, psf_T[use] / 2.0,
            epoch_bands(len(use), len(bands)), res, bands,
        ))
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
