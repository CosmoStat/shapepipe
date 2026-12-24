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
    NOISE_SIGMAS,
    SecondBand,
    coadder_from_arrays,
    detection_columns,
    filtered_noise,
    flagged_pixels,
    rows_to_fit,
    slot_rows,
)

METACAL_TYPES = ("noshear", "1p", "1m", "2p", "2m")


# Piecewise degree-5 coefficients of galsim.Quintic on [0, 3]: piece a
# evaluates sum_k c[a, k] * (|x| - a)^k.
_QC = np.array(
    [
        [1.0, 0.0, 0.0, -95.0 / 12.0, 23.0 / 2.0, -55.0 / 12.0],
        [0.0, -2.0 / 3.0, 1.0 / 24.0, 33.0 / 8.0, -139.0 / 24.0, 55.0 / 24.0],
        [0.0, 1.0 / 12.0, 1.0 / 12.0, -7.0 / 8.0, 7.0 / 6.0, -11.0 / 24.0],
    ],
    dtype=np.float64,
)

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
    """GalSim's (k-table size, output FFT size) for a ``dim`` stamp."""
    npad = _good_fft_size(4 * dim)
    npix = max(128, _good_fft_size(2 * dim)) if dim > 64 else 128
    return npad, npix


def _ring_mask_and_index_np(npad):
    """The k-table points GalSim's ``calculateMaxK`` checks, by ring."""
    no2 = npad // 2
    mask = np.zeros((npad, npad), dtype=bool)
    ring = np.zeros((npad, npad), dtype=np.int32)
    for ix in range(no2 + 1):
        for iy in range(ix + 1):
            pts = [(iy, -ix)]
            if iy != ix and ix != no2:
                pts.append((iy, ix))
            if iy > 0:
                pts.append((ix, -iy))
            if ix > 0 and iy != no2:
                pts.append((ix, iy))
            for kx, ky in pts:
                mask[ky % npad, kx % npad] = True
                ring[ky % npad, kx % npad] = ix
    return mask, ring


_SHEAR_MATS = shear_matrices()


@njit(cache=True)
def _qxval_nb(x, qc):
    ax = abs(x)
    a = int(math.floor(ax))
    if a > 2:
        return 0.0
    t = ax - a
    return qc[a, 0] + t * (qc[a, 1] + t * (qc[a, 2] + t * (qc[a, 3] + t * (qc[a, 4] + t * qc[a, 5]))))


@njit(cache=True)
def _mirror_rfft_nb(half, npad):
    """Mirror (npad, npad//2+1) rfft2 table -> full (npad, npad) periodic complex128 table."""
    nhalf = npad // 2 + 1
    out = np.empty((npad, npad), dtype=np.complex128)
    for iy in range(npad):
        for ix in range(nhalf):
            out[iy, ix] = half[iy, ix]
        neg_y = (npad - iy) % npad
        for ix in range(nhalf, npad):
            out[iy, ix] = np.conj(half[neg_y, npad - ix])
    return out


@njit(cache=True)
def _maxk_scan_nb(tab, flux, npad, ring_mask, ring_idx, krange_pix):
    no2 = npad // 2
    dk = 2.0 * math.pi / npad
    thresh2 = (1.0e-3 * flux) ** 2
    hits = np.zeros(no2 + 1, dtype=np.uint8)
    for iy in range(npad):
        for ix in range(npad):
            if ring_mask[iy, ix]:
                val = tab[iy, ix]
                if (val.real * val.real + val.imag * val.imag) > thresh2:
                    hits[ring_idx[iy, ix]] = 1
    max_ix = int(math.ceil(krange_pix / dk))
    if max_ix > no2:
        max_ix = no2
    maxk_ix = 0
    nb = 0
    for ix in range(max_ix + 1):
        if hits[ix]:
            maxk_ix = ix
            nb = 0
        else:
            nb += 1
            if nb == 5:
                break
    return (maxk_ix + 1) * dk


@njit(cache=True)
def _gather_point_nb(tab, npad, inv_dk, kx, ky, qc):
    fx = kx * inv_dk
    fy = ky * inv_dk
    jx0 = int(math.floor(fx)) - 2
    jy0 = int(math.floor(fy)) - 2

    wx0 = _qxval_nb(fx - (jx0 + 0), qc)
    wx1 = _qxval_nb(fx - (jx0 + 1), qc)
    wx2 = _qxval_nb(fx - (jx0 + 2), qc)
    wx3 = _qxval_nb(fx - (jx0 + 3), qc)
    wx4 = _qxval_nb(fx - (jx0 + 4), qc)
    wx5 = _qxval_nb(fx - (jx0 + 5), qc)

    ix0 = (jx0 + 0) % npad
    ix1 = (jx0 + 1) % npad
    ix2 = (jx0 + 2) % npad
    ix3 = (jx0 + 3) % npad
    ix4 = (jx0 + 4) % npad
    ix5 = (jx0 + 5) % npad

    acc_r = 0.0
    acc_i = 0.0
    for a in range(6):
        wy = _qxval_nb(fy - (jy0 + a), qc)
        iy = (jy0 + a) % npad
        c0 = tab[iy, ix0]
        c1 = tab[iy, ix1]
        c2 = tab[iy, ix2]
        c3 = tab[iy, ix3]
        c4 = tab[iy, ix4]
        c5 = tab[iy, ix5]
        rr = c0.real * wx0 + c1.real * wx1 + c2.real * wx2 + c3.real * wx3 + c4.real * wx4 + c5.real * wx5
        ri = c0.imag * wx0 + c1.imag * wx1 + c2.imag * wx2 + c3.imag * wx3 + c4.imag * wx4 + c5.imag * wx5
        acc_r += rr * wy
        acc_i += ri * wy
    return complex(acc_r, acc_i)


@njit(cache=True)
def _build_mcal_factors_and_gal_nb(
    t_img, t_psf, npad, npix, k1_y, k1_x, ramp, j_inv_t, j_t,
    shear_mats, psf_flux, sigma_target, kcut_img2, pk2, dc2, qc,
    compute_fusion, frac, gauss_cut2, floor2,
):
    """Fused single-pass half-plane gather for galaxy pass + PSF factors (A & N)."""
    nhalf = npix // 2 + 1
    inv_dk = npad / (2.0 * math.pi)
    sig2 = sigma_target * sigma_target

    khs_gal = np.zeros((5, npix, nhalf), dtype=np.complex128)
    fA = np.zeros((5, npix, nhalf), dtype=np.complex128)
    fN = np.zeros((5, npix, nhalf), dtype=np.complex128)
    pts_h = np.zeros((5, npix, nhalf), dtype=np.float64)
    pts_rot_h = np.zeros((5, npix, nhalf), dtype=np.float64)

    # Precompute 2x2 pixel-frame transform matrices M_A, M_pN, M_iN for all 5 types
    M_A = np.empty((5, 2, 2), dtype=np.float64)
    M_pN = np.empty((5, 2, 2), dtype=np.float64)
    M_iN = np.empty((5, 2, 2), dtype=np.float64)
    R90 = np.array([[0.0, -1.0], [1.0, 0.0]])
    R90T = np.array([[0.0, 1.0], [-1.0, 0.0]])
    for t in range(5):
        S = shear_mats[t]
        M_A[t] = j_t @ S @ j_inv_t
        if compute_fusion:
            M_pN[t] = j_t @ (S @ R90) @ j_inv_t
            M_iN[t] = j_t @ (R90T @ S @ R90) @ j_inv_t

    for iy in range(npix):
        ky = k1_y[iy]
        for ix in range(nhalf):
            kx = k1_x[ix]
            ksx = j_inv_t[0, 0] * kx + j_inv_t[0, 1] * ky
            ksy = j_inv_t[1, 0] * kx + j_inv_t[1, 1] * ky
            ks2 = ksx * ksx + ksy * ksy
            that = psf_flux * math.exp(-0.5 * sig2 * ks2)
            tr = that * ramp[iy, ix]
            in_gmask = ks2 <= gauss_cut2

            for t in range(5):
                # Galaxy pass A
                kxA = M_A[t, 0, 0] * kx + M_A[t, 0, 1] * ky
                kyA = M_A[t, 1, 0] * kx + M_A[t, 1, 1] * ky
                a2A = kxA * kxA + kyA * kyA
                if a2A <= pk2:
                    denA = _gather_point_nb(t_psf, npad, inv_dk, kxA, kyA, qc)
                    dmag2 = denA.real * denA.real + denA.imag * denA.imag
                    if dmag2 > 1e-60:
                        fa = tr * denA.conjugate() / (dmag2 + floor2)
                        fA[t, iy, ix] = fa
                        if a2A <= dc2:
                            pts_h[t, iy, ix] = fa.real * fa.real + fa.imag * fa.imag
                        if a2A <= kcut_img2:
                            ga = _gather_point_nb(t_img, npad, inv_dk, kxA, kyA, qc)
                            khs_gal[t, iy, ix] = ga * fa

                if compute_fusion and in_gmask:
                    kxp = M_pN[t, 0, 0] * kx + M_pN[t, 0, 1] * ky
                    kyp = M_pN[t, 1, 0] * kx + M_pN[t, 1, 1] * ky
                    a2N = kxp * kxp + kyp * kyp
                    if a2N <= pk2:
                        denN = _gather_point_nb(t_psf, npad, inv_dk, kxp, kyp, qc)
                        dmag2 = denN.real * denN.real + denN.imag * denN.imag
                        if dmag2 > 1e-60:
                            kxi = M_iN[t, 0, 0] * kx + M_iN[t, 0, 1] * ky
                            kyi = M_iN[t, 1, 0] * kx + M_iN[t, 1, 1] * ky
                            ang = ((kxi + kyi) - (kxp + kyp)) * frac
                            ph = complex(math.cos(ang), math.sin(ang))
                            fn = (tr * ph) * denN.conjugate() / (dmag2 + floor2)
                            fN[t, iy, ix] = fn
                            if a2N <= dc2:
                                pts_rot_h[t, iy, ix] = fn.real * fn.real + fn.imag * fn.imag

    return khs_gal, fA, fN, pts_h, pts_rot_h, M_A, M_pN, M_iN


@njit(cache=True)
def _add_noise_pass_fusion_nb(
    khs_gal, t_noi, fN, hfilt_h, M_pN, M_iN, npad, npix, k1_y, k1_x, kcut_noi2, qc
):
    nhalf = npix // 2 + 1
    inv_dk = npad / (2.0 * math.pi)
    khs_tot = khs_gal.copy()
    for iy in range(npix):
        ky = k1_y[iy]
        for ix in range(nhalf):
            kx = k1_x[ix]
            for t in range(5):
                hf = hfilt_h[t, iy, ix]
                if hf == 0.0:
                    continue
                kxp = M_pN[t, 0, 0] * kx + M_pN[t, 0, 1] * ky
                kyp = M_pN[t, 1, 0] * kx + M_pN[t, 1, 1] * ky
                if (kxp * kxp + kyp * kyp) <= kcut_noi2:
                    kxi = M_iN[t, 0, 0] * kx + M_iN[t, 0, 1] * ky
                    kyi = M_iN[t, 1, 0] * kx + M_iN[t, 1, 1] * ky
                    gn = _gather_point_nb(t_noi, npad, inv_dk, kxi, kyi, qc)
                    khs_tot[t, iy, ix] += gn * fN[t, iy, ix] * hf
    return khs_tot


@njit(cache=True)
def _gather_noise_fixnoise_nb(t_noi, fA, M_A, npad, npix, k1_y, k1_x, kcut_noi2, qc):
    nhalf = npix // 2 + 1
    inv_dk = npad / (2.0 * math.pi)
    khs_noi = np.zeros((5, npix, nhalf), dtype=np.complex128)
    for iy in range(npix):
        ky = k1_y[iy]
        for ix in range(nhalf):
            kx = k1_x[ix]
            for t in range(5):
                fa = fA[t, iy, ix]
                if fa.real == 0.0 and fa.imag == 0.0:
                    continue
                kxA = M_A[t, 0, 0] * kx + M_A[t, 0, 1] * ky
                kyA = M_A[t, 1, 0] * kx + M_A[t, 1, 1] * ky
                if (kxA * kxA + kyA * kyA) <= kcut_noi2:
                    gn = _gather_point_nb(t_noi, npad, inv_dk, kxA, kyA, qc)
                    khs_noi[t, iy, ix] = gn * fa
    return khs_noi


@njit(cache=True)
def _trapz_weights_nb(theta_flat, ibin_flat, nb):
    """Compiled @njit exact Voronoi/trapezoidal azimuthal quadrature weights."""
    m = theta_flat.size
    # Bucket indices into bins in O(M) instead of O(nb * M) Python loop!
    counts = np.zeros(nb, dtype=np.int32)
    for i in range(m):
        counts[ibin_flat[i]] += 1
    offsets = np.zeros(nb + 1, dtype=np.int32)
    for b in range(nb):
        offsets[b + 1] = offsets[b] + counts[b]
    pos = offsets[:-1].copy()
    idx_by_bin = np.empty(m, dtype=np.int32)
    for i in range(m):
        b = ibin_flat[i]
        idx_by_bin[pos[b]] = i
        pos[b] += 1

    w = np.zeros(m, dtype=np.float64)
    two_pi = 2.0 * math.pi
    for b in range(nb):
        s0 = offsets[b]
        s1 = offsets[b + 1]
        n = s1 - s0
        if n == 0:
            continue
        if n <= 2:
            val = 1.0 / n
            for k in range(s0, s1):
                w[idx_by_bin[k]] = val
            continue
        sel = idx_by_bin[s0:s1]
        th = np.empty(n, dtype=np.float64)
        for k in range(n):
            th[k] = theta_flat[sel[k]]
        order = np.argsort(th)
        a = np.empty(n, dtype=np.float64)
        for k in range(n):
            a[k] = th[order[k]]
        gap = np.empty(n, dtype=np.float64)
        for k in range(n - 1):
            gap[k] = a[k + 1] - a[k]
        gap[n - 1] = a[0] + two_pi - a[n - 1]
        csum = 0.0
        cell = np.empty(n, dtype=np.float64)
        for k in range(n):
            prev = gap[n - 1] if k == 0 else gap[k - 1]
            c = 0.5 * (gap[k] + prev)
            cell[k] = c
            csum += c
        inv_s = 1.0 / csum
        for k in range(n):
            w[sel[order[k]]] = cell[k] * inv_s
    return w


@njit(cache=True)
def _solve_fusion_filters_nb(pts_h, pts_rot_h, jmat, npix, ktol=1.0e-4, full=False):
    """Exact compiled FusionFilter harmonic deficit solve on arbitrary 2x2 WCS."""
    nhalf = npix // 2 + 1
    det = jmat[0, 0] * jmat[1, 1] - jmat[0, 1] * jmat[1, 0]
    scale = math.sqrt(abs(det))
    j_inv_t = np.linalg.inv(jmat).T
    dk_pix = 2.0 * math.pi / npix
    dk = 2.0 * math.pi / (npix * scale)

    k1 = np.empty(npix, dtype=np.float64)
    for i in range(npix):
        k1[i] = dk_pix * (i if i < npix // 2 else i - npix)

    m = npix * npix
    kmag = np.empty(m, dtype=np.float64)
    theta = np.empty(m, dtype=np.float64)
    c2_arr = np.empty(m, dtype=np.float64)
    s2_arr = np.empty(m, dtype=np.float64)
    c6_arr = np.empty(m, dtype=np.float64)
    s6_arr = np.empty(m, dtype=np.float64)
    ibin = np.empty(m, dtype=np.int32)
    max_b = 0
    for iy in range(npix):
        ky0 = k1[iy]
        row_off = iy * npix
        for ix in range(npix):
            kx0 = k1[ix]
            kx = j_inv_t[0, 0] * kx0 + j_inv_t[0, 1] * ky0
            ky = j_inv_t[1, 0] * kx0 + j_inv_t[1, 1] * ky0
            km2 = kx * kx + ky * ky
            km = math.sqrt(km2)
            th = math.atan2(ky, kx)
            b = int(round(km / dk))
            if b > max_b:
                max_b = b
            idx = row_off + ix
            kmag[idx] = km
            theta[idx] = th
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
            c2_arr[idx] = cc2
            s2_arr[idx] = ss2
            c6_arr[idx] = cc6
            s6_arr[idx] = ss6
            ibin[idx] = b

    nb = max_b + 1
    wgrid = _trapz_weights_nb(theta, ibin, nb)

    # Mirror pts_h (5, npix, nhalf) -> flat projections using O(npix^2) pass
    means = np.zeros((5, nb), dtype=np.float64)
    c2 = np.zeros((5, nb), dtype=np.float64)
    s2 = np.zeros((5, nb), dtype=np.float64)
    c6 = np.zeros((5, nb), dtype=np.float64)
    s6 = np.zeros((5, nb), dtype=np.float64)

    for iy in range(npix):
        neg_y = (npix - iy) % npix
        row_off = iy * npix
        for ix in range(npix):
            if ix < nhalf:
                sy, sx = iy, ix
            else:
                sy, sx = neg_y, npix - ix
            p0 = pts_h[0, sy, sx]
            p1 = pts_h[1, sy, sx]
            p2 = pts_h[2, sy, sx]
            p3 = pts_h[3, sy, sx]
            p4 = pts_h[4, sy, sx]
            if p0 == 0.0 and p1 == 0.0 and p2 == 0.0 and p3 == 0.0 and p4 == 0.0:
                continue
            idx = row_off + ix
            b = ibin[idx]
            w = wgrid[idx]
            wc2 = w * c2_arr[idx]
            ws2 = w * s2_arr[idx]
            wc6 = w * c6_arr[idx]
            ws6 = w * s6_arr[idx]
            for t in range(5):
                p = pts_h[t, sy, sx]
                means[t, b] += w * p
                c2[t, b] += wc2 * p
                s2[t, b] += ws2 * p
                c6[t, b] += wc6 * p
                s6[t, b] += ws6 * p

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

    # Build half-plane H_t directly with linear interpolation on uniform grid kprof = b * dk
    hfilt_h = np.zeros((5, npix, nhalf), dtype=np.float64)
    inv_dk = 1.0 / dk
    for t in range(5):
        pt_max = 0.0
        for iy in range(npix):
            for ix in range(nhalf):
                v = pts_rot_h[t, iy, ix]
                if v > pt_max:
                    pt_max = v
        eps = ktol * pt_max

        for iy in range(npix):
            row_off = iy * npix
            for ix in range(nhalf):
                pt = pts_rot_h[t, iy, ix]
                if pt <= 0.0:
                    continue
                taper = pt / (pt + eps)
                if full:
                    hfilt_h[t, iy, ix] = taper
                    continue
                idx = row_off + ix
                kf = kmag[idx] * inv_dk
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
                padd += a2k - 2.0 * c2k * c2_arr[idx] - 2.0 * s2k * s2_arr[idx]
                padd += a6k - 2.0 * c6k * c6_arr[idx] - 2.0 * s6k * s6_arr[idx]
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
    rm, ri = _ring_mask_and_index_np(npad)
    k1_y = np.ascontiguousarray(2.0 * np.pi * np.fft.fftfreq(npix), dtype=np.float64)
    k1_x = np.ascontiguousarray(2.0 * np.pi * np.fft.rfftfreq(npix), dtype=np.float64)
    lo = (npix - dim) // 2
    cen_shift = lo + (dim - 1.0) / 2.0
    kxg, kyg = np.meshgrid(k1_x, k1_y)
    ramp = np.ascontiguousarray(np.exp(-1j * (kxg + kyg) * cen_shift), dtype=np.complex128)
    return rm, ri, k1_y, k1_x, ramp, lo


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
                dc = c - cen
                u = jmat[0, 0] * dc + jmat[0, 1] * dr
                v = jmat[1, 0] * dc + jmat[1, 1] * dr
                dv = v - v0
                du = u - u0
                chi2 = dcc * dv * dv + drr * du * du - 2.0 * drc * dv * du
                if 0.0 <= chi2 < 100.0:
                    wd = math.exp(-0.5 * chi2) * psf_img[r, c]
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
                dc = c - cen
                u = jmat[0, 0] * dc + jmat[0, 1] * dr
                v = jmat[1, 0] * dc + jmat[1, 1] * dr
                dv = v - v0
                du = u - u0
                chi2 = dcc * dv * dv + drr * du * du - 2.0 * drc * dv * du
                if 0.0 <= chi2 < 100.0:
                    wd = math.exp(-0.5 * chi2) * psf_img[r, c]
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
    rm, ri, k1_y, k1_x, ramp, lo = _cpu_static_grids(dim, npad, npix)
    r = dim // 2
    frac = (dim - 1.0) / 2.0 - r

    if sigma_target is None:
        sigma_target, ok = _admom_psf_nb(psf, jmat)
        if not ok:
            raise BootPSFFailure("adaptive moments failed on the PSF stamp")
    psf_flux = float(psf.sum())

    # Build padded k-tables via PocketFFT rfft2 (shifted in place, no np.roll copy)
    pad = np.zeros((npad, npad), dtype=np.float64)
    t_psf = _mirror_rfft_nb(sp_fft.rfft2(_pad_shifted(psf, pad, dim, r)), npad)
    psf_maxk = _maxk_scan_nb(t_psf, psf_flux, npad, rm, ri, LANCZOS15_KRANGE_PIX)
    pk2 = psf_maxk * psf_maxk

    dk_pad = 2.0 * math.pi / npad
    max_ix_d = min(int(math.ceil(LANCZOS15_KRANGE_PIX / dk_pad)), npad // 2)
    dc = min((max_ix_d + 1) * dk_pad, psf_maxk)
    dc2 = dc * dc
    gauss_cut2 = 2.0 * math.log(1.0e5) / (sigma_target * sigma_target)

    t_img = _mirror_rfft_nb(sp_fft.rfft2(_pad_shifted(image, pad, dim, r)), npad)
    kcut_img = min(_maxk_scan_nb(t_img, float(image.sum()), npad, rm, ri, LANCZOS15_KRANGE_PIX), psf_maxk)

    j_t = np.ascontiguousarray(jmat.T)
    j_inv_t = np.ascontiguousarray(np.linalg.inv(jmat).T)
    is_fusion = mode in ("fusion", "fusion_full")

    khs_gal, fA, fN, pts_h, pts_rot_h, M_A, M_pN, M_iN = _build_mcal_factors_and_gal_nb(
        t_img, t_psf, npad, npix, k1_y, k1_x, ramp, j_inv_t, j_t,
        _SHEAR_MATS, psf_flux, sigma_target, kcut_img * kcut_img, pk2, dc2, _QC,
        is_fusion, frac, gauss_cut2, (DECONV_FLOOR * psf_flux) ** 2,
    )

    if mode == "fixnoise":
        n_rot = np.rot90(noise, k=1)
        t_noi = _mirror_rfft_nb(sp_fft.rfft2(_pad_shifted(n_rot, pad, dim, r)), npad)
        kcut_noi = min(_maxk_scan_nb(t_noi, float(n_rot.sum()), npad, rm, ri, LANCZOS15_KRANGE_PIX), psf_maxk)
        khs_noi = _gather_noise_fixnoise_nb(t_noi, fA, M_A, npad, npix, k1_y, k1_x, kcut_noi * kcut_noi, _QC)
        im_gal = sp_fft.irfft2(khs_gal, s=(npix, npix), axes=(-2, -1))[:, lo : lo + dim, lo : lo + dim]
        im_noi = sp_fft.irfft2(khs_noi, s=(npix, npix), axes=(-2, -1))[:, lo : lo + dim, lo : lo + dim]
        return im_gal + np.rot90(im_noi, k=3, axes=(-2, -1)), sigma_target, 2.0

    # FusionFilter
    hfilt_h, nvf = _solve_fusion_filters_nb(
        pts_h, pts_rot_h, jmat, npix, full=(mode == "fusion_full")
    )
    t_noi = _mirror_rfft_nb(sp_fft.rfft2(_pad_shifted(noise, pad, dim, r)), npad)
    kcut_noi = min(_maxk_scan_nb(t_noi, float(noise.sum()), npad, rm, ri, LANCZOS15_KRANGE_PIX), psf_maxk)
    khs_tot = _add_noise_pass_fusion_nb(
        khs_gal, t_noi, fN, hfilt_h, M_pN, M_iN, npad, npix, k1_y, k1_x, kcut_noi * kcut_noi, _QC
    )
    ims = sp_fft.irfft2(khs_tot, s=(npix, npix), axes=(-2, -1))[:, lo : lo + dim, lo : lo + dim]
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


@njit(cache=True)
def _data_cost(pars, images, ierrs, vs, us, areas, psf_T, band):
    """Chi2 of the data."""
    cv, cu = pars[0], pars[1]
    chi2 = 0.0
    E, Ny, Nx = images.shape
    for e in range(E):
        F = pars[5 + band[e]]
        irr, irc, icc = _moments(pars, psf_T, e)
        det = max(irr * icc - irc * irc, DET_MIN)
        idet = 1.0 / det
        drr, drc, dcc = irr * idet, irc * idet, icc * idet
        anorm = areas[e] / (2.0 * math.pi * math.sqrt(det))
        for r in range(Ny):
            for c in range(Nx):
                ie = ierrs[e, r, c]
                if ie <= 0.0:
                    continue
                dv = vs[e, r, c] - cv
                du = us[e, r, c] - cu
                q = dcc * dv * dv + drr * du * du - 2.0 * drc * dv * du
                if q > 80.0:
                    res = -images[e, r, c] * ie
                else:
                    res = (
                        F * anorm * math.exp(-0.5 * max(q, 0.0))
                        - images[e, r, c]
                    ) * ie
                chi2 += res * res
    return chi2


@njit(cache=True)
def _data_normal(pars, images, ierrs, vs, us, areas, psf_T, band):
    """Chi2 of the data, its Gauss-Newton normal matrix and gradient, and each band's S/N sums."""
    n_band = pars.shape[0] - 5
    # Each band's sums over its own six parameters, assembled below.
    H_band = np.zeros((n_band, 6, 6))
    grad_band = np.zeros((n_band, 6))
    cv, cu, g1, g2, T = pars[0], pars[1], pars[2], pars[3], pars[4]
    gsq = g1 * g1 + g2 * g2
    den = 1.0 + gsq
    e1 = 2.0 * g1 / den
    e2 = 2.0 * g2 / den
    de1_dg1 = 2.0 * (1.0 - g1 * g1 + g2 * g2) / (den * den)
    de1_dg2 = -4.0 * g1 * g2 / (den * den)
    de2_dg2 = 2.0 * (1.0 + g1 * g1 - g2 * g2) / (den * den)

    chi2 = 0.0
    s2n_num = np.zeros(n_band)
    s2n_den = np.zeros(n_band)
    jv = np.empty(6)
    E, Ny, Nx = images.shape
    for e in range(E):
        k = band[e]
        F = pars[5 + k]
        irr = 0.5 * T * (1.0 - e1) + 0.5 * psf_T[e]
        irc = 0.5 * T * e2
        icc = 0.5 * T * (1.0 + e1) + 0.5 * psf_T[e]
        det = max(irr * icc - irc * irc, DET_MIN)
        idet = 1.0 / det
        drr = irr * idet
        drc = irc * idet
        dcc = icc * idet
        anorm = areas[e] / (2.0 * math.pi * math.sqrt(det))
        for r in range(Ny):
            for c in range(Nx):
                ie = ierrs[e, r, c]
                if ie <= 0.0:
                    continue
                dv = vs[e, r, c] - cv
                du = us[e, r, c] - cu
                q = dcc * dv * dv + drr * du * du - 2.0 * drc * dv * du
                im = images[e, r, c]
                if q > 80.0:
                    res = -im * ie
                    chi2 += res * res
                    continue
                phi = anorm * math.exp(-0.5 * max(q, 0.0))
                m = F * phi
                res = (m - im) * ie
                chi2 += res * res
                s2n_num[k] += im * m * ie * ie
                s2n_den[k] += m * m * ie * ie

                mi = m * ie
                qv = dcc * dv - drc * du
                qu = drr * du - drc * dv
                j_irr = 0.5 * mi * (qv * qv - dcc)
                j_icc = 0.5 * mi * (qu * qu - drr)
                j_irc = mi * (qv * qu + drc)
                j_e1 = 0.5 * T * (j_icc - j_irr)
                j_e2 = 0.5 * T * j_irc
                jv[0] = mi * qv
                jv[1] = mi * qu
                jv[2] = j_e1 * de1_dg1 + j_e2 * de1_dg2
                jv[3] = j_e1 * de1_dg2 + j_e2 * de2_dg2
                jv[4] = (
                    0.5 * (1.0 - e1) * j_irr + 0.5 * e2 * j_irc
                    + 0.5 * (1.0 + e1) * j_icc
                )
                jv[5] = phi * ie
                for a in range(6):
                    grad_band[k, a] += jv[a] * res
                    for b in range(a, 6):
                        H_band[k, a, b] += jv[a] * jv[b]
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
    init, images, ierrs, vs, us, areas, psf_T, band, cen_sigma, g_sigma,
    T_min, T_max, F_min, F_max, max_iter, ftol, xtol, accept_tol,
):
    """Levenberg-Marquardt minimisation of chi2 / 2 - ln(prior).

    Stops when an accepted step changes the cost by less than ``ftol`` or
    the parameters by less than ``xtol`` (relative), or when no damping
    lowers the cost (converged if the gradient is below 1e-2 there). A fit
    still moving after ``max_iter`` steps is converged if its last accepted
    step met ``accept_tol``. Returns
    ``(pars, converged, n_iter, chi2, H, s2n_num, s2n_den)``.
    """
    pars = init.copy()
    n_par = pars.shape[0]
    if not _det_ok(pars, psf_T):
        none = np.zeros(n_par - 5)
        return pars, False, 0, 0.0, np.zeros((n_par, n_par)), none, none
    chi2, H, grad, s2n_num, s2n_den = _data_normal(
        pars, images, ierrs, vs, us, areas, psf_T, band
    )
    cost = 0.5 * (chi2 + _prior_normal(pars, cen_sigma, g_sigma, H, grad))
    if not math.isfinite(cost):
        return pars, False, 0, chi2, H, s2n_num, s2n_den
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
                _data_cost(trial, images, ierrs, vs, us, areas, psf_T, band)
                + _prior_cost(trial, cen_sigma, g_sigma)
            )
        if tcost < cost:
            rel_df = abs(cost - tcost) / max(cost, 1.0e-12)
            rel_dx = math.sqrt(np.sum(dp * dp)) / max(
                math.sqrt(np.sum(pars * pars)), 1.0e-6
            )
            pars = trial
            chi2, H, grad, s2n_num, s2n_den = _data_normal(
                pars, images, ierrs, vs, us, areas, psf_T, band
            )
            cost = 0.5 * (chi2 + _prior_normal(pars, cen_sigma, g_sigma, H, grad))
            lam = max(lam * 0.3, 1.0e-10)
            loose = rel_df < accept_tol or rel_dx < accept_tol
            if rel_df < ftol or rel_dx < xtol:
                return pars, True, it + 1, chi2, H, s2n_num, s2n_den
        elif lam >= 1.0e9:
            return (
                pars,
                math.sqrt(np.sum(grad * grad)) < 1.0e-2,
                it + 1,
                chi2,
                H,
                s2n_num,
                s2n_den,
            )
        else:
            lam = min(lam * 5.0, 1.0e10)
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
    cen_sigma = prior.cen_prior.sigma1
    g_sigma = prior.g_prior.sigma
    ierrs = np.sqrt(weights)
    if band is None:
        band = np.zeros(len(images), dtype=np.int64)
    pars, converged, n_iter, chi2, H, s2n_num, s2n_den = _lm(
        np.asarray(init, dtype=np.float64), images, ierrs, vs, us, areas,
        psf_T, band, cen_sigma, g_sigma,
        prior.T_prior.minval, prior.T_prior.maxval,
        prior.F_priors[0].minval, prior.F_priors[0].maxval,
        LM_PARS["max_iter"], LM_PARS["ftol"], LM_PARS["xtol"],
        LM_PARS["accept_tol"],
    )
    if not converged or not _det_ok(pars, psf_T):
        return {"flags": FIT_FAILED, "nfev": n_iter}
    n_pix = int(np.count_nonzero(weights > 0))
    n_par = len(pars)
    cov = np.linalg.inv(H + 1.0e-15 * np.eye(n_par)) * (
        chi2 / max(n_pix - n_par, 1)
    )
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


@njit(cache=True)
def _template_flux(images, weights, vs, us, areas, psf_T):
    """Least-squares flux of a PSF-shaped template at the origin, in [1, 1e8]."""
    xc = 0.0
    m2 = 0.0
    E, Ny, Nx = images.shape
    for e in range(E):
        s2 = max(0.5 * psf_T[e], math.sqrt(DET_MIN))
        anorm = areas[e] / (2.0 * math.pi * s2)
        for r in range(Ny):
            for c in range(Nx):
                q = (vs[e, r, c] ** 2 + us[e, r, c] ** 2) / s2
                tpl = anorm * math.exp(-0.5 * min(q, 200.0))
                w = weights[e, r, c]
                xc += tpl * images[e, r, c] * w
                m2 += tpl * tpl * w
    return min(max(xc / max(m2, 1.0e-30), 1.0), 1.0e8)


def _sky_grid(jacobian, shape):
    """Sky offsets ``(v, u)`` [arcsec] of every pixel from the Jacobian origin."""
    row0, col0 = jacobian.get_cen()
    rows, cols = np.meshgrid(
        np.arange(shape[0]) - row0, np.arange(shape[1]) - col0, indexing="ij"
    )
    v = jacobian.dvdrow * rows + jacobian.dvdcol * cols
    u = jacobian.dudrow * rows + jacobian.dudcol * cols
    return v, u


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


def _origin_grid(jmat, row0, col0, shape):
    """Sky offsets ``(v, u)`` [arcsec] of every pixel from pixel ``(row0, col0)``."""
    rows, cols = np.meshgrid(
        np.arange(shape[0]) - row0, np.arange(shape[1]) - col0, indexing="ij"
    )
    return (
        jmat[1, 1] * rows + jmat[1, 0] * cols, jmat[0, 1] * rows + jmat[0, 0] * cols
    )


def per_image_decisions(gal_obs_list, metacal_noise):
    """Metacalibrate an object's epochs and set up its per-image decisions.

    Returns
    -------
    ims : numpy.ndarray
        ``(5, E, N, N)`` metacalibrated images in ``METACAL_TYPES`` order.
    wts : numpy.ndarray
        ``(E, N, N)`` their weights (input weight over the noise variance
        factor).
    psf_T : numpy.ndarray
        ``(E,)`` reconvolution PSF size T [arcsec^2].
    coadder : per_image_detection.Coadder
    """
    if metacal_noise != "fusion":
        raise ValueError(
            "per-image detection needs metacal_noise='fusion', whose noise is"
            + f" the same on the five images, not {metacal_noise!r}"
        )
    arrays = obs_arrays(gal_obs_list)
    n_epoch = len(gal_obs_list)
    ims = np.empty((5,) + arrays["image"].shape)
    sigma = np.empty(n_epoch)
    nvf = np.empty(n_epoch)
    tables = np.empty((n_epoch, len(NOISE_SIGMAS)))
    for e in range(n_epoch):
        ims[:, e], sigma[e], nvf[e], tables[e] = metacal_epoch(
            arrays["image"][e].astype(np.float64),
            arrays["noise"][e].astype(np.float64),
            arrays["psf"][e].astype(np.float64),
            arrays["jac"][e],
            mode=metacal_noise,
            noise_table=True,
        )
    coadder = coadder_from_arrays(
        arrays["jac"], arrays["offset"], arrays["weight"],
        flagged_pixels(gal_obs_list), nvf, tables, sigma,
    )
    wts = arrays["weight"] / nvf[:, None, None]
    return ims, wts, 2.0 * sigma * sigma, coadder


def metacal_fit_per_image(
    gal_obs_list, prior, metacal_noise, candidate, z_obs=None
):
    """Metacalibrate one object, and detect and fit on each metacalibrated image.

    Parameters
    ----------
    gal_obs_list : ngmix.observation.ObsList
        The module's per-epoch observations, built with no neighbour
        treatment from the tile's segmentation.
    prior : ngmix.joint_prior.PriorSimpleSep
    metacal_noise : {"fusion"}
    candidate : per_image_detection.Candidate
        This tile row's position and its neighbours, for the rows it owns.
    z_obs : ngmix.observation.Observation, optional
        The HSC z stamp. It is metacalibrated as an epoch and takes no part
        in the detection. A row whose centre its flagged pixels leave visible
        (:class:`.per_image_detection.SecondBand`) is fitted on the epochs and
        z together, with that row's centre and neighbour mask in both bands.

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
    ims, wts, psf_T, coadder = per_image_decisions(gal_obs_list, metacal_noise)
    shape = ims.shape[2:]
    areas = np.array([obs.jacobian.area for obs in gal_obs_list])
    n_epoch = len(gal_obs_list)
    all_obs = list(gal_obs_list)
    frames = list(coadder.epochs)
    if z_obs is not None:
        z = obs_arrays([z_obs])
        z_ims, z_sigma, z_nvf = metacal_epoch(
            z["image"][0].astype(np.float64), z["noise"][0].astype(np.float64),
            z["psf"][0].astype(np.float64), z["jac"][0], mode=metacal_noise,
        )
        second = SecondBand(
            coadder.grid, z["jac"][0], z_obs.jacobian.get_cen(),
            flagged_pixels([z_obs])[0], z_sigma,
        )
        ims = np.concatenate([ims, z_ims[:, None]], axis=1)
        wts = np.concatenate([wts, z["weight"] / z_nvf])
        psf_T = np.append(psf_T, 2.0 * z_sigma * z_sigma)
        areas = np.append(areas, z_obs.jacobian.area)
        all_obs.append(z_obs)
        frames.append(second.epoch)
    per_type = [[] for _ in METACAL_TYPES]
    for t, seg, masks, origins in rows_to_fit(
        coadder, ims[:, :n_epoch], candidate
    ):
        joint = z_obs is not None and second.sees(seg) and not psf_wrong_at(
            z_obs.meta["psf_wrong"], *second.origin(seg)
        )
        if joint:
            masks = np.concatenate([masks, second.mask(seg, shape)[None]])
            origins = np.concatenate([origins, [second.origin(seg)]])
        n = len(masks)
        vu = [
            _origin_grid(ep.jmat, r, c, shape)
            for ep, (r, c) in zip(frames, origins)
        ]
        vs = np.array([a for a, _ in vu])
        us = np.array([b for _, b in vu])
        res = fit_bands(
            ims[t, :n], wts[:n] * ~masks, vs, us, areas[:n], psf_T[:n], prior, joint
        )
        res.update(detection_columns(seg))
        per_type[t].append(res)
    reconv_fits = [
        ({"flags": 0, "g": np.zeros(2), "g_err": np.zeros(2),
          "T": psf_T[e], "T_err": 0.0}, wts[e].sum())
        for e in range(len(all_obs))
    ]
    orig_fits = [
        (fit_psf(obs.psf, prior), obs.weight.sum()) for obs in all_obs
    ]
    return slot_rows(per_type, METACAL_TYPES), reconv_fits, orig_fits
