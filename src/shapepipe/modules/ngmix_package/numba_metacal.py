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

from shapepipe.utilities.hsc import psf_wrong_at

from .batches import (
    DECONV_FLOOR,
    FIT_FAILED,
    LM_PARS,
    SHEAR_STEP,
    obs_arrays,
    shear_matrices,
)
from .per_image_detection import (
    coadder_from_arrays,
    detection_columns,
    filtered_noise,
    defect_masks,
    patch_rows,
    row_on_stamp,
    slot_rows,
    stamp_epochs,
    visible,
)

METACAL_TYPES = ("noshear", "1p", "1m", "2p", "2m")


# galsim.InterpolatedImage(x_interpolant='lanczos15') maxk, in pixel units.
LANCZOS15_KRANGE_PIX = 12.683997213225977


def _good_fft_size(n):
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
    npad = _good_fft_size(4 * dim)
    npix = max(128, _good_fft_size(3 * dim // 2)) if dim > 64 else 128
    return npad, npix


_SHEAR_MATS = shear_matrices()


@njit(cache=True, inline="always", fastmath=True)
def _quintic_weights_nb(f):
    """Branchless GalSim Quintic weights for the 6 stencil offsets around floor(x)."""
    u = 1.0 - f
    w0 = f * (1.0 / 12.0 + f * (1.0 / 12.0 + f * (-7.0 / 8.0 + f * (7.0 / 6.0 - (11.0 / 24.0) * f))))
    w1 = f * (-2.0 / 3.0 + f * (1.0 / 24.0 + f * (33.0 / 8.0 + f * (-139.0 / 24.0 + (55.0 / 24.0) * f))))
    w2 = 1.0 + f * f * f * (-95.0 / 12.0 + f * (23.0 / 2.0 - (55.0 / 12.0) * f))
    w3 = 1.0 + u * u * u * (-95.0 / 12.0 + u * (23.0 / 2.0 - (55.0 / 12.0) * u))
    w4 = u * (-2.0 / 3.0 + u * (1.0 / 24.0 + u * (33.0 / 8.0 + u * (-139.0 / 24.0 + (55.0 / 24.0) * u))))
    w5 = u * (1.0 / 12.0 + u * (1.0 / 12.0 + u * (-7.0 / 8.0 + u * (7.0 / 6.0 - (11.0 / 24.0) * u))))
    return w0, w1, w2, w3, w4, w5


@njit(cache=True, inline="always")
def _wrap_idx_nb(j, npad):
    if j < 0:
        j += npad
        if j < 0:
            j %= npad
    elif j >= npad:
        j -= npad
        if j >= npad:
            j %= npad
    return j


@njit(cache=True, inline="always", fastmath=True)
def _cubic4_weights_f32_nb(f):
    """Branchless Catmull-Rom / GalSim Cubic weights in float32."""
    f32 = np.float32(f)
    u32 = np.float32(1.0) - f32
    return (
        np.float32(-0.5) * f32 * u32 * u32,
        np.float32(1.0) + f32 * f32 * (np.float32(-2.5) + np.float32(1.5) * f32),
        np.float32(1.0) + u32 * u32 * (np.float32(-2.5) + np.float32(1.5) * u32),
        np.float32(-0.5) * u32 * f32 * f32,
    )


@njit(cache=True)
def _mirror_rfft_pad_split_f32_nb(half, npad):
    """Mirror (npad, npad//2+1) rfft2 table -> split (re, im) (npad+6, npad+6) float32 tables."""
    nhalf = npad // 2 + 1
    out_r = np.empty((npad + 6, npad + 6), dtype=np.float32)
    out_i = np.empty((npad + 6, npad + 6), dtype=np.float32)
    for iy in range(npad):
        for ix in range(nhalf):
            v = half[iy, ix]
            out_r[iy, ix] = np.float32(v.real)
            out_i[iy, ix] = np.float32(v.imag)
        neg_y = (npad - iy) % npad
        for ix in range(nhalf, npad):
            v = half[neg_y, npad - ix]
            out_r[iy, ix] = np.float32(v.real)
            out_i[iy, ix] = np.float32(-v.imag)
        for ix in range(6):
            out_r[iy, npad + ix] = out_r[iy, ix]
            out_i[iy, npad + ix] = out_i[iy, ix]
    for iy in range(6):
        for ix in range(npad + 6):
            out_r[npad + iy, ix] = out_r[iy, ix]
            out_i[npad + iy, ix] = out_i[iy, ix]
    return out_r, out_i


@njit(cache=True, inline="always", fastmath=True)
def _contract4x4_split_f32_nb(tr, ti, jy, jx, x0, x1, x2, x3, y0, y1, y2, y3):
    """Separable 4x4 dot product on cyclic-padded split float32 tables."""
    ar = (tr[jy, jx] * x0 + tr[jy, jx + 1] * x1 + tr[jy, jx + 2] * x2 + tr[jy, jx + 3] * x3) * y0
    ai = (ti[jy, jx] * x0 + ti[jy, jx + 1] * x1 + ti[jy, jx + 2] * x2 + ti[jy, jx + 3] * x3) * y0
    ar += (tr[jy + 1, jx] * x0 + tr[jy + 1, jx + 1] * x1 + tr[jy + 1, jx + 2] * x2 + tr[jy + 1, jx + 3] * x3) * y1
    ai += (ti[jy + 1, jx] * x0 + ti[jy + 1, jx + 1] * x1 + ti[jy + 1, jx + 2] * x2 + ti[jy + 1, jx + 3] * x3) * y1
    ar += (tr[jy + 2, jx] * x0 + tr[jy + 2, jx + 1] * x1 + tr[jy + 2, jx + 2] * x2 + tr[jy + 2, jx + 3] * x3) * y2
    ai += (ti[jy + 2, jx] * x0 + ti[jy + 2, jx + 1] * x1 + ti[jy + 2, jx + 2] * x2 + ti[jy + 2, jx + 3] * x3) * y2
    ar += (tr[jy + 3, jx] * x0 + tr[jy + 3, jx + 1] * x1 + tr[jy + 3, jx + 2] * x2 + tr[jy + 3, jx + 3] * x3) * y3
    ai += (ti[jy + 3, jx] * x0 + ti[jy + 3, jx + 1] * x1 + ti[jy + 3, jx + 2] * x2 + ti[jy + 3, jx + 3] * x3) * y3
    return float(ar), float(ai)


@njit(cache=True, inline="always", fastmath=True)
def _gather_cubic4_split_nb(tr, ti, npad, inv_dk, kx, ky):
    fx = kx * inv_dk
    fy = ky * inv_dk
    f0x = math.floor(fx)
    f0y = math.floor(fy)
    jx = _wrap_idx_nb(int(f0x) - 1, npad)
    jy = _wrap_idx_nb(int(f0y) - 1, npad)
    x0, x1, x2, x3 = _cubic4_weights_f32_nb(fx - f0x)
    y0, y1, y2, y3 = _cubic4_weights_f32_nb(fy - f0y)
    return _contract4x4_split_f32_nb(tr, ti, jy, jx, x0, x1, x2, x3, y0, y1, y2, y3)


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


@njit(cache=True, inline="always", fastmath=True)
def _contract6x6_nb(tab, jy, jx, wx0, wx1, wx2, wx3, wx4, wx5, wy0, wy1, wy2, wy3, wy4, wy5):
    """Separable 6x6 dot product on a cyclic-padded complex128 table."""
    c0 = tab[jy, jx]
    c1 = tab[jy, jx + 1]
    c2 = tab[jy, jx + 2]
    c3 = tab[jy, jx + 3]
    c4 = tab[jy, jx + 4]
    c5 = tab[jy, jx + 5]
    acc_r = (c0.real * wx0 + c1.real * wx1 + c2.real * wx2 + c3.real * wx3 + c4.real * wx4 + c5.real * wx5) * wy0
    acc_i = (c0.imag * wx0 + c1.imag * wx1 + c2.imag * wx2 + c3.imag * wx3 + c4.imag * wx4 + c5.imag * wx5) * wy0

    c0 = tab[jy + 1, jx]
    c1 = tab[jy + 1, jx + 1]
    c2 = tab[jy + 1, jx + 2]
    c3 = tab[jy + 1, jx + 3]
    c4 = tab[jy + 1, jx + 4]
    c5 = tab[jy + 1, jx + 5]
    acc_r += (c0.real * wx0 + c1.real * wx1 + c2.real * wx2 + c3.real * wx3 + c4.real * wx4 + c5.real * wx5) * wy1
    acc_i += (c0.imag * wx0 + c1.imag * wx1 + c2.imag * wx2 + c3.imag * wx3 + c4.imag * wx4 + c5.imag * wx5) * wy1

    c0 = tab[jy + 2, jx]
    c1 = tab[jy + 2, jx + 1]
    c2 = tab[jy + 2, jx + 2]
    c3 = tab[jy + 2, jx + 3]
    c4 = tab[jy + 2, jx + 4]
    c5 = tab[jy + 2, jx + 5]
    acc_r += (c0.real * wx0 + c1.real * wx1 + c2.real * wx2 + c3.real * wx3 + c4.real * wx4 + c5.real * wx5) * wy2
    acc_i += (c0.imag * wx0 + c1.imag * wx1 + c2.imag * wx2 + c3.imag * wx3 + c4.imag * wx4 + c5.imag * wx5) * wy2

    c0 = tab[jy + 3, jx]
    c1 = tab[jy + 3, jx + 1]
    c2 = tab[jy + 3, jx + 2]
    c3 = tab[jy + 3, jx + 3]
    c4 = tab[jy + 3, jx + 4]
    c5 = tab[jy + 3, jx + 5]
    acc_r += (c0.real * wx0 + c1.real * wx1 + c2.real * wx2 + c3.real * wx3 + c4.real * wx4 + c5.real * wx5) * wy3
    acc_i += (c0.imag * wx0 + c1.imag * wx1 + c2.imag * wx2 + c3.imag * wx3 + c4.imag * wx4 + c5.imag * wx5) * wy3

    c0 = tab[jy + 4, jx]
    c1 = tab[jy + 4, jx + 1]
    c2 = tab[jy + 4, jx + 2]
    c3 = tab[jy + 4, jx + 3]
    c4 = tab[jy + 4, jx + 4]
    c5 = tab[jy + 4, jx + 5]
    acc_r += (c0.real * wx0 + c1.real * wx1 + c2.real * wx2 + c3.real * wx3 + c4.real * wx4 + c5.real * wx5) * wy4
    acc_i += (c0.imag * wx0 + c1.imag * wx1 + c2.imag * wx2 + c3.imag * wx3 + c4.imag * wx4 + c5.imag * wx5) * wy4

    c0 = tab[jy + 5, jx]
    c1 = tab[jy + 5, jx + 1]
    c2 = tab[jy + 5, jx + 2]
    c3 = tab[jy + 5, jx + 3]
    c4 = tab[jy + 5, jx + 4]
    c5 = tab[jy + 5, jx + 5]
    acc_r += (c0.real * wx0 + c1.real * wx1 + c2.real * wx2 + c3.real * wx3 + c4.real * wx4 + c5.real * wx5) * wy5
    acc_i += (c0.imag * wx0 + c1.imag * wx1 + c2.imag * wx2 + c3.imag * wx3 + c4.imag * wx4 + c5.imag * wx5) * wy5

    return complex(acc_r, acc_i)


@njit(cache=True, inline="always", fastmath=True)
def _contract6x6_c64_nb(tab, jy, jx, wx0, wx1, wx2, wx3, wx4, wx5, wy0, wy1, wy2, wy3, wy4, wy5):
    """Separable 6x6 dot product on a cyclic-padded complex64 table in float32."""
    x0 = np.float32(wx0); x1 = np.float32(wx1); x2 = np.float32(wx2)
    x3 = np.float32(wx3); x4 = np.float32(wx4); x5 = np.float32(wx5)
    y0 = np.float32(wy0); y1 = np.float32(wy1); y2 = np.float32(wy2)
    y3 = np.float32(wy3); y4 = np.float32(wy4); y5 = np.float32(wy5)

    c0 = tab[jy, jx]; c1 = tab[jy, jx + 1]; c2 = tab[jy, jx + 2]
    c3 = tab[jy, jx + 3]; c4 = tab[jy, jx + 4]; c5 = tab[jy, jx + 5]
    acc_r = (c0.real * x0 + c1.real * x1 + c2.real * x2 + c3.real * x3 + c4.real * x4 + c5.real * x5) * y0
    acc_i = (c0.imag * x0 + c1.imag * x1 + c2.imag * x2 + c3.imag * x3 + c4.imag * x4 + c5.imag * x5) * y0

    c0 = tab[jy + 1, jx]; c1 = tab[jy + 1, jx + 1]; c2 = tab[jy + 1, jx + 2]
    c3 = tab[jy + 1, jx + 3]; c4 = tab[jy + 1, jx + 4]; c5 = tab[jy + 1, jx + 5]
    acc_r += (c0.real * x0 + c1.real * x1 + c2.real * x2 + c3.real * x3 + c4.real * x4 + c5.real * x5) * y1
    acc_i += (c0.imag * x0 + c1.imag * x1 + c2.imag * x2 + c3.imag * x3 + c4.imag * x4 + c5.imag * x5) * y1

    c0 = tab[jy + 2, jx]; c1 = tab[jy + 2, jx + 1]; c2 = tab[jy + 2, jx + 2]
    c3 = tab[jy + 2, jx + 3]; c4 = tab[jy + 2, jx + 4]; c5 = tab[jy + 2, jx + 5]
    acc_r += (c0.real * x0 + c1.real * x1 + c2.real * x2 + c3.real * x3 + c4.real * x4 + c5.real * x5) * y2
    acc_i += (c0.imag * x0 + c1.imag * x1 + c2.imag * x2 + c3.imag * x3 + c4.imag * x4 + c5.imag * x5) * y2

    c0 = tab[jy + 3, jx]; c1 = tab[jy + 3, jx + 1]; c2 = tab[jy + 3, jx + 2]
    c3 = tab[jy + 3, jx + 3]; c4 = tab[jy + 3, jx + 4]; c5 = tab[jy + 3, jx + 5]
    acc_r += (c0.real * x0 + c1.real * x1 + c2.real * x2 + c3.real * x3 + c4.real * x4 + c5.real * x5) * y3
    acc_i += (c0.imag * x0 + c1.imag * x1 + c2.imag * x2 + c3.imag * x3 + c4.imag * x4 + c5.imag * x5) * y3

    c0 = tab[jy + 4, jx]; c1 = tab[jy + 4, jx + 1]; c2 = tab[jy + 4, jx + 2]
    c3 = tab[jy + 4, jx + 3]; c4 = tab[jy + 4, jx + 4]; c5 = tab[jy + 4, jx + 5]
    acc_r += (c0.real * x0 + c1.real * x1 + c2.real * x2 + c3.real * x3 + c4.real * x4 + c5.real * x5) * y4
    acc_i += (c0.imag * x0 + c1.imag * x1 + c2.imag * x2 + c3.imag * x3 + c4.imag * x4 + c5.imag * x5) * y4

    c0 = tab[jy + 5, jx]; c1 = tab[jy + 5, jx + 1]; c2 = tab[jy + 5, jx + 2]
    c3 = tab[jy + 5, jx + 3]; c4 = tab[jy + 5, jx + 4]; c5 = tab[jy + 5, jx + 5]
    acc_r += (c0.real * x0 + c1.real * x1 + c2.real * x2 + c3.real * x3 + c4.real * x4 + c5.real * x5) * y5
    acc_i += (c0.imag * x0 + c1.imag * x1 + c2.imag * x2 + c3.imag * x3 + c4.imag * x4 + c5.imag * x5) * y5

    return np.complex64(complex(acc_r, acc_i))


@njit(cache=True, inline="always", fastmath=True)
def _gather_point_nb(tab, npad, inv_dk, kx, ky):
    fx = kx * inv_dk
    fy = ky * inv_dk
    f0x = math.floor(fx)
    f0y = math.floor(fy)
    jx = _wrap_idx_nb(int(f0x) - 2, npad)
    jy = _wrap_idx_nb(int(f0y) - 2, npad)
    wx0, wx1, wx2, wx3, wx4, wx5 = _quintic_weights_nb(fx - f0x)
    wy0, wy1, wy2, wy3, wy4, wy5 = _quintic_weights_nb(fy - f0y)
    return _contract6x6_nb(tab, jy, jx, wx0, wx1, wx2, wx3, wx4, wx5, wy0, wy1, wy2, wy3, wy4, wy5)


@njit(cache=True, fastmath=True)
def _build_fusion_nb(
    t_img, t_noi, t_psf, npad, npix, k1_y, k1_x, ramp, j_inv_t, j_t,
    shear_mats, psf_flux, sigma_target, kcut_img2, kcut_noi2, pk2, dc2,
    frac, gauss_cut2, floor2,
):
    """Exact fp64 half-plane 6x6 Quintic gather for FusionFilter on stamps."""
    nhalf = npix // 2 + 1
    inv_dk = npad / (2.0 * math.pi)
    sig2 = sigma_target * sigma_target
    exact_stride = npad // npix if (npad % npix == 0) else 0

    khs_gal = np.zeros((5, npix, nhalf), dtype=np.complex128)
    gn_arr = np.zeros((5, npix, nhalf), dtype=np.complex128)
    fN = np.zeros((5, npix, nhalf), dtype=np.complex128)
    pts_h = np.zeros((5, npix, nhalf), dtype=np.float64)
    pts_rot_h = np.zeros((5, npix, nhalf), dtype=np.float64)

    tr_arr = np.empty((npix, nhalf), dtype=np.complex128)
    in_gmask = np.empty((npix, nhalf), dtype=np.uint8)
    for iy in range(npix):
        ky = k1_y[iy]
        for ix in range(nhalf):
            kx = k1_x[ix]
            ksx = j_inv_t[0, 0] * kx + j_inv_t[0, 1] * ky
            ksy = j_inv_t[1, 0] * kx + j_inv_t[1, 1] * ky
            ks2 = ksx * ksx + ksy * ksy
            that = psf_flux * math.exp(-0.5 * sig2 * ks2)
            tr_arr[iy, ix] = that * ramp[iy, ix]
            in_gmask[iy, ix] = 1 if ks2 <= gauss_cut2 else 0

    M_A = np.empty((5, 2, 2), dtype=np.float64)
    M_pN = np.empty((5, 2, 2), dtype=np.float64)
    R90 = np.array([[0.0, -1.0], [1.0, 0.0]])
    for t in range(5):
        S = shear_mats[t]
        M_A[t] = j_t @ S @ j_inv_t
        M_pN[t] = j_t @ (S @ R90) @ j_inv_t
    swap = np.array([0, 2, 1, 4, 3], dtype=np.int32)

    for t in range(5):
        ts = swap[t]
        a00, a01 = M_A[t, 0, 0], M_A[t, 0, 1]
        a10, a11 = M_A[t, 1, 0], M_A[t, 1, 1]
        p00, p01 = M_pN[ts, 0, 0], M_pN[ts, 0, 1]
        p10, p11 = M_pN[ts, 1, 0], M_pN[ts, 1, 1]
        if t == 0 and exact_stride > 0:
            for iy in range(npix):
                ky = k1_y[iy]
                ty = iy * exact_stride
                for ix in range(nhalf):
                    kx = k1_x[ix]
                    a2A = kx * kx + ky * ky
                    tx = ix * exact_stride
                    if a2A <= pk2:
                        denA = t_psf[ty, tx]
                        dmag2 = denA.real * denA.real + denA.imag * denA.imag
                        if dmag2 > 1e-60:
                            inv_d = 1.0 / (dmag2 + floor2)
                            tr = tr_arr[iy, ix]
                            far = (tr.real * denA.real + tr.imag * denA.imag) * inv_d
                            fai = (tr.imag * denA.real - tr.real * denA.imag) * inv_d
                            if a2A <= dc2:
                                pts_h[0, iy, ix] = far * far + fai * fai
                            if a2A <= kcut_img2:
                                gi = t_img[ty, tx]
                                khs_gal[0, iy, ix] = complex(gi.real * far - gi.imag * fai, gi.real * fai + gi.imag * far)
                    if in_gmask[iy, ix]:
                        kxp = p00 * kx + p01 * ky
                        kyp = p10 * kx + p11 * ky
                        if kxp * kxp + kyp * kyp <= kcut_noi2:
                            gn_arr[0, iy, ix] = t_noi[ty, tx]
        else:
            for iy in range(npix):
                ky = k1_y[iy]
                for ix in range(nhalf):
                    kx = k1_x[ix]
                    kxA = a00 * kx + a01 * ky
                    kyA = a10 * kx + a11 * ky
                    a2A = kxA * kxA + kyA * kyA
                    in_A = a2A <= pk2
                    in_N = False
                    if in_gmask[iy, ix]:
                        kxp = p00 * kx + p01 * ky
                        kyp = p10 * kx + p11 * ky
                        if kxp * kxp + kyp * kyp <= kcut_noi2:
                            in_N = True
                    if not (in_A or in_N):
                        continue
                    fx = kxA * inv_dk
                    fy = kyA * inv_dk
                    f0x = math.floor(fx)
                    f0y = math.floor(fy)
                    jx = _wrap_idx_nb(int(f0x) - 2, npad)
                    jy = _wrap_idx_nb(int(f0y) - 2, npad)
                    wx0, wx1, wx2, wx3, wx4, wx5 = _quintic_weights_nb(fx - f0x)
                    wy0, wy1, wy2, wy3, wy4, wy5 = _quintic_weights_nb(fy - f0y)
                    if in_A:
                        denA = _contract6x6_nb(t_psf, jy, jx, wx0, wx1, wx2, wx3, wx4, wx5, wy0, wy1, wy2, wy3, wy4, wy5)
                        dmag2 = denA.real * denA.real + denA.imag * denA.imag
                        if dmag2 > 1e-60:
                            inv_d = 1.0 / (dmag2 + floor2)
                            tr = tr_arr[iy, ix]
                            far = (tr.real * denA.real + tr.imag * denA.imag) * inv_d
                            fai = (tr.imag * denA.real - tr.real * denA.imag) * inv_d
                            if a2A <= dc2:
                                pts_h[t, iy, ix] = far * far + fai * fai
                            if a2A <= kcut_img2:
                                ga = _contract6x6_nb(t_img, jy, jx, wx0, wx1, wx2, wx3, wx4, wx5, wy0, wy1, wy2, wy3, wy4, wy5)
                                khs_gal[t, iy, ix] = complex(ga.real * far - ga.imag * fai, ga.real * fai + ga.imag * far)
                    if in_N:
                        gn_arr[t, iy, ix] = _contract6x6_nb(t_noi, jy, jx, wx0, wx1, wx2, wx3, wx4, wx5, wy0, wy1, wy2, wy3, wy4, wy5)

    has_frac = frac != 0.0
    for t in range(5):
        p00, p01 = M_pN[t, 0, 0], M_pN[t, 0, 1]
        p10, p11 = M_pN[t, 1, 0], M_pN[t, 1, 1]
        ts = swap[t]
        i00, i01 = M_A[ts, 0, 0], M_A[ts, 0, 1]
        i10, i11 = M_A[ts, 1, 0], M_A[ts, 1, 1]
        for iy in range(npix):
            ky = k1_y[iy]
            for ix in range(nhalf):
                if not in_gmask[iy, ix]:
                    continue
                kx = k1_x[ix]
                kxp = p00 * kx + p01 * ky
                kyp = p10 * kx + p11 * ky
                a2N = kxp * kxp + kyp * kyp
                if a2N <= pk2:
                    denN = _gather_point_nb(t_psf, npad, inv_dk, kxp, kyp)
                    dmag2 = denN.real * denN.real + denN.imag * denN.imag
                    if dmag2 > 1e-60:
                        tr = tr_arr[iy, ix]
                        if has_frac:
                            kxi = i00 * kx + i01 * ky
                            kyi = i10 * kx + i11 * ky
                            ang = ((kxi + kyi) - (kxp + kyp)) * frac
                            tr = tr * complex(math.cos(ang), math.sin(ang))
                        inv_d = 1.0 / (dmag2 + floor2)
                        fnr = (tr.real * denN.real + tr.imag * denN.imag) * inv_d
                        fni = (tr.imag * denN.real - tr.real * denN.imag) * inv_d
                        fN[t, iy, ix] = complex(fnr, fni)
                        if a2N <= dc2:
                            pts_rot_h[t, iy, ix] = fnr * fnr + fni * fni

    return khs_gal, gn_arr, fN, pts_h, pts_rot_h


@njit(cache=True, fastmath=True)
def _build_fusion_patch_nb(
    t_img, t_noi, psf_r, psf_i, npad, npad_psf, npix, k1_y, k1_x, ramp, j_inv_t, j_t,
    shear_mats, psf_flux, sigma_target, kcut_img2, kcut_noi2, pk2, dc2,
    frac, gauss_cut2, floor2,
):
    """Fused half-plane gather for detection patches: float32 6x6 Quintic on
    image/noise and split-float32 4x4 Cubic on the compact PSF k-table."""
    nhalf = npix // 2 + 1
    inv_dk = npad / (2.0 * math.pi)
    inv_dk_psf = npad_psf / (2.0 * math.pi)
    sig2 = sigma_target * sigma_target

    khs_gal = np.zeros((5, npix, nhalf), dtype=np.complex64)
    gn_arr = np.zeros((5, npix, nhalf), dtype=np.complex64)
    fN = np.zeros((5, npix, nhalf), dtype=np.complex128)
    pts_h = np.zeros((5, npix, nhalf), dtype=np.float64)
    pts_rot_h = np.zeros((5, npix, nhalf), dtype=np.float64)

    tr_arr = np.empty((npix, nhalf), dtype=np.complex128)
    in_gmask = np.empty((npix, nhalf), dtype=np.uint8)
    for iy in range(npix):
        ky = k1_y[iy]
        for ix in range(nhalf):
            kx = k1_x[ix]
            ksx = j_inv_t[0, 0] * kx + j_inv_t[0, 1] * ky
            ksy = j_inv_t[1, 0] * kx + j_inv_t[1, 1] * ky
            ks2 = ksx * ksx + ksy * ksy
            that = psf_flux * math.exp(-0.5 * sig2 * ks2)
            tr_arr[iy, ix] = that * ramp[iy, ix]
            in_gmask[iy, ix] = 1 if ks2 <= gauss_cut2 else 0

    M_A = np.empty((5, 2, 2), dtype=np.float64)
    M_pN = np.empty((5, 2, 2), dtype=np.float64)
    R90 = np.array([[0.0, -1.0], [1.0, 0.0]])
    for t in range(5):
        S = shear_mats[t]
        M_A[t] = j_t @ S @ j_inv_t
        M_pN[t] = j_t @ (S @ R90) @ j_inv_t
    swap = np.array([0, 2, 1, 4, 3], dtype=np.int32)

    for t in range(5):
        ts = swap[t]
        a00, a01 = M_A[t, 0, 0], M_A[t, 0, 1]
        a10, a11 = M_A[t, 1, 0], M_A[t, 1, 1]
        p00, p01 = M_pN[ts, 0, 0], M_pN[ts, 0, 1]
        p10, p11 = M_pN[ts, 1, 0], M_pN[ts, 1, 1]
        for iy in range(npix):
            ky = k1_y[iy]
            for ix in range(nhalf):
                kx = k1_x[ix]
                kxA = a00 * kx + a01 * ky
                kyA = a10 * kx + a11 * ky
                a2A = kxA * kxA + kyA * kyA
                in_A = a2A <= pk2
                in_N = False
                if in_gmask[iy, ix]:
                    kxp = p00 * kx + p01 * ky
                    kyp = p10 * kx + p11 * ky
                    if kxp * kxp + kyp * kyp <= kcut_noi2:
                        in_N = True
                if not (in_A or in_N):
                    continue
                fx = kxA * inv_dk
                fy = kyA * inv_dk
                f0x = math.floor(fx)
                f0y = math.floor(fy)
                jx = _wrap_idx_nb(int(f0x) - 2, npad)
                jy = _wrap_idx_nb(int(f0y) - 2, npad)
                wx0, wx1, wx2, wx3, wx4, wx5 = _quintic_weights_nb(fx - f0x)
                wy0, wy1, wy2, wy3, wy4, wy5 = _quintic_weights_nb(fy - f0y)
                if in_A:
                    dr, di = _gather_cubic4_split_nb(psf_r, psf_i, npad_psf, inv_dk_psf, kxA, kyA)
                    dmag2 = dr * dr + di * di
                    if dmag2 > 1e-60:
                        inv_d = 1.0 / (dmag2 + floor2)
                        tr = tr_arr[iy, ix]
                        far = (tr.real * dr + tr.imag * di) * inv_d
                        fai = (tr.imag * dr - tr.real * di) * inv_d
                        if a2A <= dc2:
                            pts_h[t, iy, ix] = far * far + fai * fai
                        if a2A <= kcut_img2:
                            ga = _contract6x6_c64_nb(t_img, jy, jx, wx0, wx1, wx2, wx3, wx4, wx5, wy0, wy1, wy2, wy3, wy4, wy5)
                            khs_gal[t, iy, ix] = np.complex64(complex(ga.real * far - ga.imag * fai, ga.real * fai + ga.imag * far))
                if in_N:
                    gn_arr[t, iy, ix] = _contract6x6_c64_nb(t_noi, jy, jx, wx0, wx1, wx2, wx3, wx4, wx5, wy0, wy1, wy2, wy3, wy4, wy5)

    has_frac = frac != 0.0
    for t in range(5):
        p00, p01 = M_pN[t, 0, 0], M_pN[t, 0, 1]
        p10, p11 = M_pN[t, 1, 0], M_pN[t, 1, 1]
        ts = swap[t]
        i00, i01 = M_A[ts, 0, 0], M_A[ts, 0, 1]
        i10, i11 = M_A[ts, 1, 0], M_A[ts, 1, 1]
        for iy in range(npix):
            ky = k1_y[iy]
            for ix in range(nhalf):
                if not in_gmask[iy, ix]:
                    continue
                kx = k1_x[ix]
                kxp = p00 * kx + p01 * ky
                kyp = p10 * kx + p11 * ky
                a2N = kxp * kxp + kyp * kyp
                if a2N <= pk2:
                    dr, di = _gather_cubic4_split_nb(psf_r, psf_i, npad_psf, inv_dk_psf, kxp, kyp)
                    dmag2 = dr * dr + di * di
                    if dmag2 > 1e-60:
                        tr = tr_arr[iy, ix]
                        if has_frac:
                            kxi = i00 * kx + i01 * ky
                            kyi = i10 * kx + i11 * ky
                            ang = ((kxi + kyi) - (kxp + kyp)) * frac
                            tr = tr * complex(math.cos(ang), math.sin(ang))
                        inv_d = 1.0 / (dmag2 + floor2)
                        fnr = (tr.real * dr + tr.imag * di) * inv_d
                        fni = (tr.imag * dr - tr.real * di) * inv_d
                        fN[t, iy, ix] = complex(fnr, fni)
                        if a2N <= dc2:
                            pts_rot_h[t, iy, ix] = fnr * fnr + fni * fni

    return khs_gal, gn_arr, fN, pts_h, pts_rot_h


@njit(cache=True, fastmath=True)
def _apply_fusion_noise_nb(khs_gal, gn_arr, fN, hfilt_h):
    """Combine galaxy and filtered noise k-planes using pre-gathered noise."""
    npix = khs_gal.shape[1]
    nhalf = khs_gal.shape[2]
    swap = np.array([0, 2, 1, 4, 3], dtype=np.int32)
    for t in range(5):
        ts = swap[t]
        for iy in range(npix):
            for ix in range(nhalf):
                hf = hfilt_h[t, iy, ix]
                if hf != 0.0:
                    gn = gn_arr[ts, iy, ix]
                    fn = fN[t, iy, ix]
                    fr = fn.real * hf
                    fi = fn.imag * hf
                    khs_gal[t, iy, ix] += complex(gn.real * fr - gn.imag * fi, gn.real * fi + gn.imag * fr)
    return khs_gal


@njit(cache=True, fastmath=True)
def _build_fixnoise_nb(
    t_img, t_noi, t_psf, npad, npix, k1_y, k1_x, ramp, j_inv_t, j_t,
    shear_mats, psf_flux, sigma_target, kcut_img2, kcut_noi2, pk2, floor2,
):
    """Exact fp64 half-plane 6x6 Quintic gather for fixnoise galaxy and rotated-noise passes."""
    nhalf = npix // 2 + 1
    inv_dk = npad / (2.0 * math.pi)
    sig2 = sigma_target * sigma_target
    khs_gal = np.zeros((5, npix, nhalf), dtype=np.complex128)
    khs_noi = np.zeros((5, npix, nhalf), dtype=np.complex128)
    tr_arr = np.empty((npix, nhalf), dtype=np.complex128)
    for iy in range(npix):
        ky = k1_y[iy]
        for ix in range(nhalf):
            kx = k1_x[ix]
            ksx = j_inv_t[0, 0] * kx + j_inv_t[0, 1] * ky
            ksy = j_inv_t[1, 0] * kx + j_inv_t[1, 1] * ky
            tr_arr[iy, ix] = psf_flux * math.exp(-0.5 * sig2 * (ksx * ksx + ksy * ksy)) * ramp[iy, ix]

    for t in range(5):
        M = j_t @ shear_mats[t] @ j_inv_t
        a00, a01 = M[0, 0], M[0, 1]
        a10, a11 = M[1, 0], M[1, 1]
        for iy in range(npix):
            ky = k1_y[iy]
            for ix in range(nhalf):
                kx = k1_x[ix]
                kxA = a00 * kx + a01 * ky
                kyA = a10 * kx + a11 * ky
                a2A = kxA * kxA + kyA * kyA
                if a2A > pk2:
                    continue
                fx = kxA * inv_dk
                fy = kyA * inv_dk
                f0x = math.floor(fx)
                f0y = math.floor(fy)
                jx = _wrap_idx_nb(int(f0x) - 2, npad)
                jy = _wrap_idx_nb(int(f0y) - 2, npad)
                wx0, wx1, wx2, wx3, wx4, wx5 = _quintic_weights_nb(fx - f0x)
                wy0, wy1, wy2, wy3, wy4, wy5 = _quintic_weights_nb(fy - f0y)
                denA = _contract6x6_nb(t_psf, jy, jx, wx0, wx1, wx2, wx3, wx4, wx5, wy0, wy1, wy2, wy3, wy4, wy5)
                dmag2 = denA.real * denA.real + denA.imag * denA.imag
                if dmag2 > 1e-60:
                    fa = tr_arr[iy, ix] * denA.conjugate() / (dmag2 + floor2)
                    if a2A <= kcut_img2:
                        ga = _contract6x6_nb(t_img, jy, jx, wx0, wx1, wx2, wx3, wx4, wx5, wy0, wy1, wy2, wy3, wy4, wy5)
                        khs_gal[t, iy, ix] = ga * fa
                    if a2A <= kcut_noi2:
                        gn = _contract6x6_nb(t_noi, jy, jx, wx0, wx1, wx2, wx3, wx4, wx5, wy0, wy1, wy2, wy3, wy4, wy5)
                        khs_noi[t, iy, ix] = gn * fa
    return khs_gal, khs_noi


@njit(cache=True, inline="always")
def _sort_pairs_nb(keys, vals, n):
    """In-place iterative quicksort + insertion sort on (keys[:n], vals[:n])."""
    if n <= 1:
        return
    # Small stack for iterative quicksort (n <= ~2000 -> depth <= 32)
    lo_stk = np.empty(64, dtype=np.int32)
    hi_stk = np.empty(64, dtype=np.int32)
    top = 0
    lo_stk[0] = 0
    hi_stk[0] = n - 1
    while top >= 0:
        lo = lo_stk[top]
        hi = hi_stk[top]
        top -= 1
        if hi - lo <= 16:
            for i in range(lo + 1, hi + 1):
                kv = keys[i]
                vv = vals[i]
                j = i - 1
                while j >= lo and keys[j] > kv:
                    keys[j + 1] = keys[j]
                    vals[j + 1] = vals[j]
                    j -= 1
                keys[j + 1] = kv
                vals[j + 1] = vv
            continue
        mid = (lo + hi) >> 1
        pivot = keys[mid]
        i = lo
        j = hi
        while i <= j:
            while keys[i] < pivot:
                i += 1
            while keys[j] > pivot:
                j -= 1
            if i <= j:
                tk = keys[i]
                keys[i] = keys[j]
                keys[j] = tk
                tv = vals[i]
                vals[i] = vals[j]
                vals[j] = tv
                i += 1
                j -= 1
        if lo < j:
            top += 1
            lo_stk[top] = lo
            hi_stk[top] = j
        if i < hi:
            top += 1
            lo_stk[top] = i
            hi_stk[top] = hi


@njit(cache=True, fastmath=True)
def _solve_fusion_filters_nb(pts_h, pts_rot_h, jmat, npix, ktol=1.0e-4, full=False):
    """Exact compiled FusionFilter harmonic deficit solve on arbitrary 2x2 WCS.

    Exploits antipodal symmetry ``k -> -k`` on the half-plane ``(npix, npix//2+1)``
    so non-Nyquist radial rings sort half as many angles on ``[0, pi)`` and
    inactive outer rings are skipped entirely.
    """
    half_n = npix // 2
    nhalf = half_n + 1
    det = jmat[0, 0] * jmat[1, 1] - jmat[0, 1] * jmat[1, 0]
    scale = math.sqrt(abs(det))
    j_inv_t = np.linalg.inv(jmat).T
    dk_pix = 2.0 * math.pi / npix
    dk = 2.0 * math.pi / (npix * scale)
    inv_dk = 1.0 / dk

    k1 = np.empty(npix, dtype=np.float64)
    for i in range(npix):
        k1[i] = dk_pix * (i if i < half_n else i - npix)

    # Half-plane geometry: kmag, ibin, and spin-2/6 harmonics.
    kmag = np.empty((npix, nhalf), dtype=np.float64)
    c2_arr = np.empty((npix, nhalf), dtype=np.float64)
    s2_arr = np.empty((npix, nhalf), dtype=np.float64)
    c6_arr = np.empty((npix, nhalf), dtype=np.float64)
    s6_arr = np.empty((npix, nhalf), dtype=np.float64)
    ibin = np.empty((npix, nhalf), dtype=np.int32)
    j00, j01 = j_inv_t[0, 0], j_inv_t[0, 1]
    j10, j11 = j_inv_t[1, 0], j_inv_t[1, 1]

    max_b = 0
    for iy in range(npix):
        ky0 = k1[iy]
        for ix in range(nhalf):
            kx0 = k1[ix]
            kx = j00 * kx0 + j01 * ky0
            ky = j10 * kx0 + j11 * ky0
            km2 = kx * kx + ky * ky
            km = math.sqrt(km2)
            b = int(round(km * inv_dk))
            if b > max_b:
                max_b = b
            kmag[iy, ix] = km
            ibin[iy, ix] = b
            if km2 > 0.0:
                inv_km2 = 1.0 / km2
                cc2 = (kx * kx - ky * ky) * inv_km2
                ss2 = (2.0 * kx * ky) * inv_km2
                cc6 = cc2 * (4.0 * cc2 * cc2 - 3.0)
                ss6 = ss2 * (3.0 - 4.0 * ss2 * ss2)
            else:
                cc2 = 1.0
                ss2 = 0.0
                cc6 = 1.0
                ss6 = 0.0
            c2_arr[iy, ix] = cc2
            s2_arr[iy, ix] = ss2
            c6_arr[iy, ix] = cc6
            s6_arr[iy, ix] = ss6

    # Extra Nyquist points on iy == half_n with ix > half_n (not antipodal to ix < half_n).
    n_nyq_extra = half_n - 1
    nyq_b = np.empty(n_nyq_extra, dtype=np.int32)
    nyq_th = np.empty(n_nyq_extra, dtype=np.float64)
    nyq_c2 = np.empty(n_nyq_extra, dtype=np.float64)
    nyq_s2 = np.empty(n_nyq_extra, dtype=np.float64)
    nyq_c6 = np.empty(n_nyq_extra, dtype=np.float64)
    nyq_s6 = np.empty(n_nyq_extra, dtype=np.float64)
    ky0_nyq = k1[half_n]
    for k in range(n_nyq_extra):
        ix_full = half_n + 1 + k
        kx0 = k1[ix_full]
        kx = j00 * kx0 + j01 * ky0_nyq
        ky = j10 * kx0 + j11 * ky0_nyq
        km2 = kx * kx + ky * ky
        km = math.sqrt(km2)
        b = int(round(km * inv_dk))
        if b > max_b:
            max_b = b
        nyq_b[k] = b
        nyq_th[k] = math.atan2(ky, kx)
        inv_km2 = 1.0 / km2
        cc2 = (kx * kx - ky * ky) * inv_km2
        ss2 = (2.0 * kx * ky) * inv_km2
        nyq_c2[k] = cc2
        nyq_s2[k] = ss2
        nyq_c6[k] = cc2 * (4.0 * cc2 * cc2 - 3.0)
        nyq_s6[k] = ss2 * (3.0 - 4.0 * ss2 * ss2)

    nb = max_b + 1
    active = np.zeros(nb, dtype=np.uint8)
    has_nyq = np.zeros(nb, dtype=np.uint8)
    has_nyq[0] = 1  # (0, 0) is a singleton

    # Mark bins that hold any nonzero pts_h, and bins that contain any Nyquist point.
    for iy in range(npix):
        for ix in range(nhalf):
            if (
                pts_h[0, iy, ix] != 0.0
                or pts_h[1, iy, ix] != 0.0
                or pts_h[2, iy, ix] != 0.0
                or pts_h[3, iy, ix] != 0.0
                or pts_h[4, iy, ix] != 0.0
            ):
                active[ibin[iy, ix]] = 1
    for ix in range(nhalf):
        has_nyq[ibin[half_n, ix]] = 1
    for iy in range(npix):
        has_nyq[ibin[iy, half_n]] = 1
    for k in range(n_nyq_extra):
        b = nyq_b[k]
        has_nyq[b] = 1
        sx = half_n - 1 - k  # npix - (half_n + 1 + k)
        if (
            pts_h[0, half_n, sx] != 0.0
            or pts_h[1, half_n, sx] != 0.0
            or pts_h[2, half_n, sx] != 0.0
            or pts_h[3, half_n, sx] != 0.0
            or pts_h[4, half_n, sx] != 0.0
        ):
            active[b] = 1

    # Count half-plane pair representatives in active bins.
    pair_counts = np.zeros(nb, dtype=np.int32)
    for iy in range(npix):
        if iy == half_n:
            continue
        for ix in range(1, half_n):
            b = ibin[iy, ix]
            if active[b]:
                pair_counts[b] += 1
    for iy in range(1, half_n):
        b = ibin[iy, 0]
        if active[b]:
            pair_counts[b] += 1

    pair_off = np.zeros(nb + 1, dtype=np.int32)
    max_bin_n = 0
    for b in range(nb):
        c = pair_counts[b]
        if c > max_bin_n:
            max_bin_n = c
        pair_off[b + 1] = pair_off[b] + c
    total_pairs = pair_off[nb]
    pair_pos = pair_off[:-1].copy()
    pair_idx = np.empty(total_pairs, dtype=np.int32)

    for iy in range(npix):
        if iy == half_n:
            continue
        row_off = iy * nhalf
        for ix in range(1, half_n):
            b = ibin[iy, ix]
            if active[b]:
                pair_idx[pair_pos[b]] = row_off + ix
                pair_pos[b] += 1
    for iy in range(1, half_n):
        b = ibin[iy, 0]
        if active[b]:
            pair_idx[pair_pos[b]] = iy * nhalf
            pair_pos[b] += 1

    # Singletons in active bins that carry Nyquist points or (0, 0).
    # Encoded as: >= 0 -> half-plane index (iy * nhalf + ix); < 0 -> extra nyq index (-1 - k).
    sing_counts = np.zeros(nb, dtype=np.int32)
    if active[0]:
        sing_counts[0] += 1
    for ix in range(nhalf):
        b = ibin[half_n, ix]
        if active[b]:
            sing_counts[b] += 1
    for iy in range(npix):
        if iy == half_n:
            continue
        b = ibin[iy, half_n]
        if active[b]:
            sing_counts[b] += 1
    for k in range(n_nyq_extra):
        b = nyq_b[k]
        if active[b]:
            sing_counts[b] += 1

    sing_off = np.zeros(nb + 1, dtype=np.int32)
    max_full_n = 2 * max_bin_n
    for b in range(nb):
        c = sing_counts[b]
        if has_nyq[b] and 2 * pair_counts[b] + c > max_full_n:
            max_full_n = 2 * pair_counts[b] + c
        sing_off[b + 1] = sing_off[b] + c
    sing_pos = sing_off[:-1].copy()
    sing_idx = np.empty(sing_off[nb], dtype=np.int32)
    if active[0]:
        sing_idx[sing_pos[0]] = 0
        sing_pos[0] += 1
    for ix in range(nhalf):
        b = ibin[half_n, ix]
        if active[b]:
            sing_idx[sing_pos[b]] = half_n * nhalf + ix
            sing_pos[b] += 1
    for iy in range(npix):
        if iy == half_n:
            continue
        b = ibin[iy, half_n]
        if active[b]:
            sing_idx[sing_pos[b]] = iy * nhalf + half_n
            sing_pos[b] += 1
    for k in range(n_nyq_extra):
        b = nyq_b[k]
        if active[b]:
            sing_idx[sing_pos[b]] = -1 - k
            sing_pos[b] += 1

    # Azimuthal projections directly per active bin (no full-plane wgrid allocation).
    means = np.zeros((5, nb), dtype=np.float64)
    c2 = np.zeros((5, nb), dtype=np.float64)
    s2 = np.zeros((5, nb), dtype=np.float64)
    c6 = np.zeros((5, nb), dtype=np.float64)
    s6 = np.zeros((5, nb), dtype=np.float64)

    buf_sz = max(max_full_n, 4)
    th_buf = np.empty(buf_sz, dtype=np.float64)
    id_buf = np.empty(buf_sz, dtype=np.int32)
    pi = math.pi
    two_pi = 2.0 * math.pi

    for b in range(nb):
        if not active[b]:
            continue
        p0_i = pair_off[b]
        p1_i = pair_off[b + 1]
        npairs = p1_i - p0_i
        if not has_nyq[b]:
            if npairs == 0:
                continue
            if npairs == 1:
                flat = pair_idx[p0_i]
                iy = flat // nhalf
                ix = flat - iy * nhalf
                cc2, ss2 = c2_arr[iy, ix], s2_arr[iy, ix]
                cc6, ss6 = c6_arr[iy, ix], s6_arr[iy, ix]
                for t in range(5):
                    p = pts_h[t, iy, ix]
                    means[t, b] += p
                    c2[t, b] += cc2 * p
                    s2[t, b] += ss2 * p
                    c6[t, b] += cc6 * p
                    s6[t, b] += ss6 * p
                continue
            for k in range(npairs):
                flat = pair_idx[p0_i + k]
                iy = flat // nhalf
                ix = flat - iy * nhalf
                kx0, ky0 = k1[ix], k1[iy]
                th = math.atan2(j10 * kx0 + j11 * ky0, j00 * kx0 + j01 * ky0)
                if th < 0.0:
                    th += pi
                th_buf[k] = th
                id_buf[k] = flat
            _sort_pairs_nb(th_buf, id_buf, npairs)
            inv_pi = 1.0 / pi
            for k in range(npairs):
                prev_a = th_buf[npairs - 1] - pi if k == 0 else th_buf[k - 1]
                next_a = th_buf[0] + pi if k == npairs - 1 else th_buf[k + 1]
                w = 0.5 * (next_a - prev_a) * inv_pi
                flat = id_buf[k]
                iy = flat // nhalf
                ix = flat - iy * nhalf
                p0 = pts_h[0, iy, ix]
                p1 = pts_h[1, iy, ix]
                p2 = pts_h[2, iy, ix]
                p3 = pts_h[3, iy, ix]
                p4 = pts_h[4, iy, ix]
                if p0 == 0.0 and p1 == 0.0 and p2 == 0.0 and p3 == 0.0 and p4 == 0.0:
                    continue
                wc2 = w * c2_arr[iy, ix]
                ws2 = w * s2_arr[iy, ix]
                wc6 = w * c6_arr[iy, ix]
                ws6 = w * s6_arr[iy, ix]
                means[0, b] += w * p0
                means[1, b] += w * p1
                means[2, b] += w * p2
                means[3, b] += w * p3
                means[4, b] += w * p4
                c2[0, b] += wc2 * p0
                c2[1, b] += wc2 * p1
                c2[2, b] += wc2 * p2
                c2[3, b] += wc2 * p3
                c2[4, b] += wc2 * p4
                s2[0, b] += ws2 * p0
                s2[1, b] += ws2 * p1
                s2[2, b] += ws2 * p2
                s2[3, b] += ws2 * p3
                s2[4, b] += ws2 * p4
                c6[0, b] += wc6 * p0
                c6[1, b] += wc6 * p1
                c6[2, b] += wc6 * p2
                c6[3, b] += wc6 * p3
                c6[4, b] += wc6 * p4
                s6[0, b] += ws6 * p0
                s6[1, b] += ws6 * p1
                s6[2, b] += ws6 * p2
                s6[3, b] += ws6 * p3
                s6[4, b] += ws6 * p4
        else:
            # Bin with Nyquist points or (0, 0): full [−pi, pi) circle.
            n = 0
            for k in range(npairs):
                flat = pair_idx[p0_i + k]
                iy = flat // nhalf
                ix = flat - iy * nhalf
                kx0, ky0 = k1[ix], k1[iy]
                th = math.atan2(j10 * kx0 + j11 * ky0, j00 * kx0 + j01 * ky0)
                th_buf[n] = th
                id_buf[n] = flat
                n += 1
                th_buf[n] = th - pi if th >= 0.0 else th + pi
                id_buf[n] = flat
                n += 1
            for k in range(sing_off[b], sing_off[b + 1]):
                code = sing_idx[k]
                if code >= 0:
                    iy = code // nhalf
                    ix = code - iy * nhalf
                    kx0, ky0 = k1[ix], k1[iy]
                    th_buf[n] = math.atan2(j10 * kx0 + j11 * ky0, j00 * kx0 + j01 * ky0)
                else:
                    th_buf[n] = nyq_th[-1 - code]
                id_buf[n] = code
                n += 1
            if n == 0:
                continue
            if n > 2:
                _sort_pairs_nb(th_buf, id_buf, n)
            inv_2pi = 1.0 / two_pi
            for k in range(n):
                if n <= 2:
                    w = 1.0 / n
                else:
                    prev_a = th_buf[n - 1] - two_pi if k == 0 else th_buf[k - 1]
                    next_a = th_buf[0] + two_pi if k == n - 1 else th_buf[k + 1]
                    w = 0.5 * (next_a - prev_a) * inv_2pi
                code = id_buf[k]
                if code >= 0:
                    iy = code // nhalf
                    ix = code - iy * nhalf
                    cc2, ss2 = c2_arr[iy, ix], s2_arr[iy, ix]
                    cc6, ss6 = c6_arr[iy, ix], s6_arr[iy, ix]
                else:
                    ek = -1 - code
                    iy = half_n
                    ix = half_n - 1 - ek
                    cc2, ss2 = nyq_c2[ek], nyq_s2[ek]
                    cc6, ss6 = nyq_c6[ek], nyq_s6[ek]
                wc2, ws2 = w * cc2, w * ss2
                wc6, ws6 = w * cc6, w * ss6
                for t in range(5):
                    p = pts_h[t, iy, ix]
                    means[t, b] += w * p
                    c2[t, b] += wc2 * p
                    s2[t, b] += ws2 * p
                    c6[t, b] += wc6 * p
                    s6[t, b] += ws6 * p

    cmean = np.zeros(nb, dtype=np.float64)
    camp2 = np.zeros(nb, dtype=np.float64)
    camp6 = np.zeros(nb, dtype=np.float64)
    for b in range(nb):
        if not active[b]:
            continue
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

    # Build half-plane H_t directly with linear interpolation on uniform grid kprof = b * dk
    hfilt_h = np.zeros((5, npix, nhalf), dtype=np.float64)
    dm_arr = np.empty(nb, dtype=np.float64)
    for t in range(5):
        pt_max = 0.0
        for iy in range(npix):
            for ix in range(nhalf):
                v = pts_rot_h[t, iy, ix]
                if v > pt_max:
                    pt_max = v
        eps = ktol * pt_max
        for b in range(nb):
            dm_arr[b] = cmean[b] - means[t, b]

        for iy in range(npix):
            for ix in range(nhalf):
                pt = pts_rot_h[t, iy, ix]
                if pt <= 0.0:
                    continue
                taper = pt / (pt + eps)
                if full:
                    hfilt_h[t, iy, ix] = taper
                    continue
                kf = kmag[iy, ix] * inv_dk
                b0 = int(kf)
                if b0 >= nb - 1:
                    b0 = nb - 2
                    frac_b = 1.0
                else:
                    frac_b = kf - b0
                b1 = b0 + 1
                omf = 1.0 - frac_b

                padd = omf * dm_arr[b0] + frac_b * dm_arr[b1]
                c2k = omf * c2[t, b0] + frac_b * c2[t, b1]
                s2k = omf * s2[t, b0] + frac_b * s2[t, b1]
                a2k = omf * camp2[b0] + frac_b * camp2[b1]
                c6k = omf * c6[t, b0] + frac_b * c6[t, b1]
                s6k = omf * s6[t, b0] + frac_b * s6[t, b1]
                a6k = omf * camp6[b0] + frac_b * camp6[b1]

                padd += a2k - 2.0 * c2k * c2_arr[iy, ix] - 2.0 * s2k * s2_arr[iy, ix]
                padd += a6k - 2.0 * c6k * c6_arr[iy, ix] - 2.0 * s6k * s6_arr[iy, ix]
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
def _admom_psf_nb(psf_img, jmat):
    """Adaptive moments of the PSF stamp: the fitgauss reconvolution sigma [arcsec], dilated by (1 + 2 step)."""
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
    for _ in range(100):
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
        if abs(e1 - e1_old) < 1e-5 and abs(e2 - e2_old) < 1e-5 and abs(Tm / T_old - 1.0) < 1e-5:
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
    dil = min(1.0 + 2.0 * (math.sqrt(1.0 + emag) - 1.0), 1.1)
    return math.sqrt(0.5 * T_out * dil) * (1.0 + 2.0 * SHEAR_STEP), True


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
        sigma_target, ok = _admom_psf_nb(psf, jmat)
        if not ok:
            raise BootPSFFailure("adaptive moments failed on the PSF stamp")
    psf_flux = float(psf.sum())

    # Build cyclic-padded k-tables via PocketFFT rfft2.
    # Stamps (dim <= 64) and fixnoise stay in float64 with 6x6 Quintic for exact
    # parity with the JAX engine; detection patches (dim > 64) use float32
    # image/noise tables and a compact split-float32 4x4 Cubic PSF table.
    is_patch = dim > 64 and mode != "fixnoise"
    psf_src, psf_dim, psf_r, npad_psf = psf, dim, r, npad
    if is_patch and dim % 2 == 1:
        h = 31
        if not (
            psf[:r - h].any() or psf[r + h + 1:].any()
            or psf[r - h:r + h + 1, :r - h].any()
            or psf[r - h:r + h + 1, r + h + 1:].any()
        ):
            psf_src = psf[r - h:r + h + 1, r - h:r + h + 1]
            psf_dim, psf_r, npad_psf = 2 * h + 1, h, 256
    pad_psf = np.zeros((npad_psf, npad_psf), dtype=np.float64)
    h_psf = sp_fft.rfft2(_pad_shifted(psf_src, pad_psf, psf_dim, psf_r))
    psf_maxk = _maxk_scan_half_nb(h_psf, psf_flux, npad_psf, LANCZOS15_KRANGE_PIX)
    pk2 = psf_maxk * psf_maxk

    pad_in = np.zeros((npad, npad), dtype=np.float32 if is_patch else np.float64)
    h_img = sp_fft.rfft2(_pad_shifted(image, pad_in, dim, r))
    kcut_img = min(_maxk_scan_half_nb(h_img, float(image.sum()), npad, LANCZOS15_KRANGE_PIX), psf_maxk)
    t_img = _mirror_rfft_pad_nb(h_img, npad)

    j_t = np.ascontiguousarray(jmat.T)
    j_inv_t = np.ascontiguousarray(np.linalg.inv(jmat).T)
    floor2 = (DECONV_FLOOR * psf_flux) ** 2

    if mode == "fixnoise":
        t_psf = _mirror_rfft_pad_nb(h_psf, npad)
        n_rot = np.rot90(noise, k=1)
        h_noi = sp_fft.rfft2(_pad_shifted(n_rot, pad_in, dim, r))
        kcut_noi = min(_maxk_scan_half_nb(h_noi, float(n_rot.sum()), npad, LANCZOS15_KRANGE_PIX), psf_maxk)
        t_noi = _mirror_rfft_pad_nb(h_noi, npad)
        khs_gal, khs_noi = _build_fixnoise_nb(
            t_img, t_noi, t_psf, npad, npix, k1_y, k1_x, ramp, j_inv_t, j_t,
            _SHEAR_MATS, psf_flux, sigma_target, kcut_img * kcut_img,
            kcut_noi * kcut_noi, pk2, floor2,
        )
        im_gal = sp_fft.irfft2(khs_gal, s=(npix, npix), axes=(-2, -1))[:, lo : lo + dim, lo : lo + dim]
        im_noi = sp_fft.irfft2(khs_noi, s=(npix, npix), axes=(-2, -1))[:, lo : lo + dim, lo : lo + dim]
        return im_gal + np.rot90(im_noi, k=3, axes=(-2, -1)), sigma_target, 2.0

    # FusionFilter
    dk_pad = 2.0 * math.pi / npad
    max_ix_d = min(int(math.ceil(LANCZOS15_KRANGE_PIX / dk_pad)), npad // 2)
    dc = min((max_ix_d + 1) * dk_pad, psf_maxk)
    dc2 = dc * dc
    gauss_cut2 = 2.0 * math.log(1.0e5) / (sigma_target * sigma_target)

    h_noi = sp_fft.rfft2(_pad_shifted(noise, pad_in, dim, r))
    kcut_noi = min(_maxk_scan_half_nb(h_noi, float(noise.sum()), npad, LANCZOS15_KRANGE_PIX), psf_maxk)
    t_noi = _mirror_rfft_pad_nb(h_noi, npad)

    if is_patch:
        psf_r, psf_i = _mirror_rfft_pad_split_f32_nb(h_psf, npad_psf)
        khs_gal, gn_arr, fN, pts_h, pts_rot_h = _build_fusion_patch_nb(
            t_img, t_noi, psf_r, psf_i, npad, npad_psf, npix, k1_y, k1_x, ramp, j_inv_t, j_t,
            _SHEAR_MATS, psf_flux, sigma_target, kcut_img * kcut_img,
            kcut_noi * kcut_noi, pk2, dc2, frac, gauss_cut2, floor2,
        )
    else:
        t_psf = _mirror_rfft_pad_nb(h_psf, npad)
        khs_gal, gn_arr, fN, pts_h, pts_rot_h = _build_fusion_nb(
            t_img, t_noi, t_psf, npad, npix, k1_y, k1_x, ramp, j_inv_t, j_t,
            _SHEAR_MATS, psf_flux, sigma_target, kcut_img * kcut_img,
            kcut_noi * kcut_noi, pk2, dc2, frac, gauss_cut2, floor2,
        )
    hfilt_h, nvf = _solve_fusion_filters_nb(
        pts_h, pts_rot_h, jmat, npix, full=(mode == "fusion_full")
    )
    khs_tot = _apply_fusion_noise_nb(khs_gal, gn_arr, fN, hfilt_h)
    ims = sp_fft.irfft2(khs_tot, s=(npix, npix), axes=(-2, -1))[:, lo : lo + dim, lo : lo + dim]
    if is_patch:
        ims = ims.astype(np.float64)
    if noise_table:
        transfer = pts_h[0] + hfilt_h[0] ** 2 * pts_rot_h[0]
        table = filtered_noise(transfer, k1_x, k1_y, j_inv_t, npix)
        return ims, sigma_target, float(nvf), table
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
# covariance is positive definite (det and trace above DET_MIN).
G_MAX = 0.998
DET_MIN = 1.0e-12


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
def _det_ok(pars, psf_T):
    for e in range(psf_T.shape[0]):
        irr, irc, icc = _moments(pars, psf_T, e)
        if not (irr * icc - irc * irc > DET_MIN and irr + icc > DET_MIN):
            return False
    return True


_FIT_NRINGS = 32
_FIT_INV_DR = 4.0  # 0.25 arcsec per ring (0..8 arcsec)


@njit(cache=True, fastmath=True)
def _pack_active(images, weights, vs, us):
    """Pack positive-weight pixels per epoch ordered by radial ring from (0, 0),
    with exact outer-ring chi2 tail sums so iterations skip pixels with q > 80."""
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
    return p_im, p_ie, p_v, p_u, ring_off, ring_tail, total


@njit(cache=True, fastmath=True)
def _data_cost(pars, p_im, p_ie, p_v, p_u, ring_off, ring_tail, areas, psf_T, band):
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
        det = max(irr * icc - irc * irc, DET_MIN)
        idet = 1.0 / det
        drr, drc, dcc = irr * idet, irc * idet, icc * idet
        drc2 = 2.0 * drc
        anorm_F = F * areas[e] / (2.0 * math.pi * math.sqrt(det))
        lam_max = 0.5 * (irr + icc + math.hypot(irr - icc, 2.0 * irc))
        r_cut = cen_r + math.sqrt(80.0 * max(lam_max, DET_MIN))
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
def _data_normal(pars, p_im, p_ie, p_v, p_u, ring_off, ring_tail, areas, psf_T, band):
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
        det = max(irr * icc - irc * irc, DET_MIN)
        idet = 1.0 / det
        drr = irr * idet
        drc = irc * idet
        dcc = icc * idet
        drc2 = 2.0 * drc
        anorm = areas[e] / (2.0 * math.pi * math.sqrt(det))
        lam_max = 0.5 * (irr + icc + math.hypot(irr - icc, 2.0 * irc))
        r_cut = cen_r + math.sqrt(80.0 * max(lam_max, DET_MIN))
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
def _in_bounds(pars, T_min, T_max, F_min, F_max):
    gsq = pars[2] * pars[2] + pars[3] * pars[3]
    for p in pars:
        if not math.isfinite(p):
            return False
    return (
        gsq < G_MAX * G_MAX
        and T_min <= pars[4] <= T_max
        and np.all(pars[5:] >= F_min) and np.all(pars[5:] <= F_max)
    )


@njit(cache=True)
def _lm(
    init, images, weights, vs, us, areas, psf_T, band, cen_sigma, g_sigma,
    T_min, T_max, F_min, F_max, max_iter, ftol, xtol, accept_tol,
):
    """Levenberg-Marquardt minimisation of chi2 / 2 - ln(prior).

    Stops when an accepted step changes the cost by less than ``ftol`` or
    the parameters by less than ``xtol`` (relative), or when no damping
    lowers the cost (converged if the gradient is below 1e-2 there). A fit
    still moving after ``max_iter`` steps is converged if its last accepted
    step met ``accept_tol``. Returns
    ``(pars, converged, n_iter, chi2, H, s2n_num, s2n_den, n_pix)``.
    """
    pars = init.copy()
    n_par = pars.shape[0]
    if not _det_ok(pars, psf_T):
        none = np.zeros(n_par - 5)
        return pars, False, 0, 0.0, np.zeros((n_par, n_par)), none, none, 0
    p_im, p_ie, p_v, p_u, ring_off, ring_tail, n_pix = _pack_active(images, weights, vs, us)
    chi2, H, grad, s2n_num, s2n_den = _data_normal(
        pars, p_im, p_ie, p_v, p_u, ring_off, ring_tail, areas, psf_T, band
    )
    cost = 0.5 * (chi2 + _prior_normal(pars, cen_sigma, g_sigma, H, grad))
    if not math.isfinite(cost):
        return pars, False, 0, chi2, H, s2n_num, s2n_den, n_pix
    lam = 1.0e-3
    loose = False
    A = np.empty((n_par, n_par))
    for it in range(max_iter):
        for a in range(n_par):
            for b in range(n_par):
                A[a, b] = H[a, b]
            A[a, a] += lam * max(H[a, a], 1.0e-6) + 1.0e-12
        dp = np.linalg.solve(A, -grad)
        if not np.all(np.isfinite(dp)):
            dp[:] = 0.0
        trial = pars + dp
        tcost = np.inf
        if _in_bounds(trial, T_min, T_max, F_min, F_max) and _det_ok(trial, psf_T):
            tcost = 0.5 * (
                _data_cost(trial, p_im, p_ie, p_v, p_u, ring_off, ring_tail, areas, psf_T, band)
                + _prior_cost(trial, cen_sigma, g_sigma)
            )
        if tcost < cost:
            rel_df = abs(cost - tcost) / max(cost, 1.0e-12)
            rel_dx = math.sqrt(np.sum(dp * dp)) / max(
                math.sqrt(np.sum(pars * pars)), 1.0e-6
            )
            pars = trial
            chi2, H, grad, s2n_num, s2n_den = _data_normal(
                pars, p_im, p_ie, p_v, p_u, ring_off, ring_tail, areas, psf_T, band
            )
            cost = 0.5 * (chi2 + _prior_normal(pars, cen_sigma, g_sigma, H, grad))
            lam = max(lam * 0.3, 1.0e-10)
            loose = rel_df < accept_tol or rel_dx < accept_tol
            if rel_df < ftol or rel_dx < xtol:
                return pars, True, it + 1, chi2, H, s2n_num, s2n_den, n_pix
        elif lam >= 1.0e9:
            return (
                pars,
                math.sqrt(np.sum(grad * grad)) < 1.0e-2,
                it + 1,
                chi2,
                H,
                s2n_num,
                s2n_den,
                n_pix,
            )
        else:
            lam = min(lam * 5.0, 1.0e10)
    return pars, loose, max_iter, chi2, H, s2n_num, s2n_den, n_pix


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
    cen_sigma = prior.cen_prior.sigma1
    g_sigma = prior.g_prior.sigma
    if band is None:
        band = np.zeros(len(images), dtype=np.int64)
    pars, converged, n_iter, chi2, H, s2n_num, s2n_den, n_pix = _lm(
        np.asarray(init, dtype=np.float64), images, weights, vs, us, areas,
        psf_T, band, cen_sigma, g_sigma,
        prior.T_prior.minval, prior.T_prior.maxval,
        prior.F_priors[0].minval, prior.F_priors[0].maxval,
        LM_PARS["max_iter"], LM_PARS["ftol"], LM_PARS["xtol"],
        LM_PARS["accept_tol"],
    )
    if not converged or not _det_ok(pars, psf_T):
        return {"flags": FIT_FAILED, "nfev": n_iter}
    n_par = len(pars)
    try:
        cov = np.linalg.inv(H + 1.0e-15 * np.eye(n_par)) * (
            chi2 / max(n_pix - n_par, 1)
        )
    except np.linalg.LinAlgError:
        return {"flags": FIT_FAILED, "nfev": n_iter}
    if not (
        n_pix > n_par
        and np.all(np.isfinite(cov)) and np.all(np.diag(cov) > 0)
    ):
        return {"flags": FIT_FAILED, "nfev": n_iter}
    err = np.sqrt(np.diag(cov))
    num, den = s2n_num.sum(), s2n_den.sum()
    res = {
        "flags": 0,
        "nfev": n_iter,
        "pars": pars,
        "pars_cov": cov,
        "g": pars[2:4].copy(),
        "g_cov": cov[2:4, 2:4].copy(),
        "g_err": err[2:4].copy(),
        "T": pars[4],
        "T_err": err[4],
        "flux": pars[5],
        "flux_err": err[5],
        "s2n": num / math.sqrt(den) if den > 0 else 0.0,
    }
    if n_par > 6:
        res["flux"], res["flux_err"] = pars[5:].copy(), err[5:].copy()
        res["s2n_band"] = s2n_num / np.sqrt(np.maximum(s2n_den, 1.0e-300))
    return res


@njit(cache=True, fastmath=True)
def _template_flux(images, weights, vs, us, areas, psf_T):
    """Least-squares flux of a PSF-shaped template at the origin, in [1, 1e8]."""
    xc = 0.0
    m2 = 0.0
    E, Ny, Nx = images.shape
    for e in range(E):
        s2 = max(0.5 * psf_T[e], math.sqrt(DET_MIN))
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
    return min(max(xc / max(m2, 1.0e-30), 1.0), 1.0e8)


@njit(cache=True, fastmath=True)
def _sky_grid_nb(ny, nx, row0, col0, dudcol, dudrow, dvdcol, dvdrow):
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
    row0, col0 = jacobian.get_cen()
    return _sky_grid_nb(
        shape[0], shape[1], float(row0), float(col0),
        float(jacobian.dudcol), float(jacobian.dudrow),
        float(jacobian.dvdcol), float(jacobian.dvdrow),
    )


def _start(flux, T=0.25):
    """Fit start: centred, round, size ``T``, the given flux of each band."""
    return np.append([0.0, 0.0, 0.0, 0.0, T], flux)


def fit_psf(psf_obs, prior):
    """Fit a Gaussian to an (original) PSF observation, as ngmix's PSFRunner.

    Same model and prior as the galaxy fit, no PSF, the PSF stamp's own
    weight and Jacobian origin, started at T = 0.25 and the stamp's flux.
    """
    v, u = _sky_grid(psf_obs.jacobian, psf_obs.image.shape)
    image = np.asarray(psf_obs.image, dtype=np.float64)[None]
    weight = np.asarray(psf_obs.weight, dtype=np.float64)[None]
    return fit_gauss(
        _start(float(image.sum())), image, weight, v[None], u[None],
        np.array([psf_obs.jacobian.area]), np.zeros(1), prior,
    )


def fit_cold(images, weights, vs, us, areas, psf_T, prior, band=None):
    """Fit from the PSF-template start, and once more from ``T = 1`` if it fails."""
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
            _start(flux, T=1.0), images, weights, vs, us, areas, psf_T, prior, band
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
    res["hsc_z"] = int(joint)
    if "s2n_band" in res:
        res["s2n_r"] = res.pop("s2n_band")[0]
    return res


def metacal_fit(gal_obs_list, prior, metacal_noise, z_obs=None):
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
    joint = z_obs is not None
    gal_obs_list = list(gal_obs_list) + ([z_obs] if joint else [])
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
        mtype: fit_bands(ims[i], wts, vs, us, areas, psf_T, prior, joint)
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


@njit(cache=True, fastmath=True)
def _origin_grids_nb(jacs, origins, ny, nx):
    """Sky offsets ``(vs, us)`` [arcsec] of every pixel from each epoch's origin."""
    E = origins.shape[0]
    vs = np.empty((E, ny, nx), dtype=np.float64)
    us = np.empty((E, ny, nx), dtype=np.float64)
    for e in range(E):
        j00, j01 = jacs[e, 0, 0], jacs[e, 0, 1]
        j10, j11 = jacs[e, 1, 0], jacs[e, 1, 1]
        r0, c0 = origins[e, 0], origins[e, 1]
        for r in range(ny):
            dr = r - r0
            vr = j11 * dr
            ur = j01 * dr
            for c in range(nx):
                dc = c - c0
                vs[e, r, c] = vr + j10 * dc
                us[e, r, c] = ur + j00 * dc
    return vs, us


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


def metacal_fit_per_image(gal_obs_list, names, prior, rows, z_obs=None):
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
        The HSC z stamp, metacalibrated as an epoch. A row whose centre it
        shows (:func:`.per_image_detection.visible`)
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
    all_obs = list(gal_obs_list) + ([z_obs] if z_obs is not None else [])
    arrays = obs_arrays(all_obs)
    ims, sigma, nvf = _metacal_epochs(arrays, noise_table=False)
    wts = arrays["weight"] / nvf[:, None, None]
    psf_T = 2.0 * sigma * sigma
    shape = ims.shape[2:]
    areas = np.array([obs.jacobian.area for obs in all_obs])
    epochs = stamp_epochs(arrays["jac"], arrays["offset"], shape)
    names = list(names) + ["z"]
    per_type = [[] for _ in METACAL_TYPES]
    for row in rows:
        joint = z_obs is not None and visible(
            row, epochs[-1], defect_masks([z_obs])[0], sigma[-1]
        ) and not psf_wrong_at(
            z_obs.meta["psf_wrong"],
            *epochs[-1].pixel(*row["unshear"] @ (row["u"], row["v"])),
        )
        if joint:
            row = dict(row, epochs=row["epochs"] | {"z"})
        n = len(epochs) - (z_obs is not None and not joint)
        masks, origins = row_on_stamp(row, epochs[:n], names, shape)
        vs, us = _origin_grids_nb(arrays["jac"][:n], origins, shape[0], shape[1])
        res = fit_bands(
            ims[row["type"], :n], wts[:n] * ~masks, vs, us,
            areas[:n], psf_T[:n], prior, joint,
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
