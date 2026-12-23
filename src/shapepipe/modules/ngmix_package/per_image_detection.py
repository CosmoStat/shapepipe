"""PER-IMAGE DETECTION.

Detection, deblending, centring and neighbour masking repeated on each of the
five metacalibrated images of the sky, for ``PER_IMAGE_DETECTION = True``.

Every decision taken before the shape fit is a selection. Taken once on the
tile, through a filter, it is never repeated by metacalibration, so two
errors reach the catalogue: the selected sample carries the PSF's direction
(the tile's PSF is not round, and the noise a selected object carries is a
copy of the filter), and the catalogue does not respond to shear as the sky
does (close pairs merge and split differently under shear). Taken on each
metacalibrated image, the decisions see a round PSF and the noise of the
image the shape is fitted on, and the selection response of the catalogue
covers detection and deblending. This is metadetection (Sheldon et al. 2020)
inside ShapePipe's multi-epoch fit: each epoch is metacalibrated on its own
grid and fitted there, and only the decisions are taken on a coadd.

The sky is searched in patches on a regular grid (:mod:`.exposures`), so the
tile's own detection decides nothing about which rows exist. For one patch
and one metacalibrated image:

1. Each epoch's metacalibrated patch is filtered on its own grid by two
   Gaussians that are round on the sky: the outline filter (3 pixels FWHM)
   and the existence filter (matched to the round reconvolution PSF).
   The filtered patches are sampled onto a common grid aligned with the sky
   and averaged with inverse-variance weights. The noise of the filtered
   coadd is known exactly from the metacalibration operator
   (:func:`filtered_noise`).
   An epoch is left out wherever interpolated pixels would supply more than
   ``DEFECT_SHARE`` of a point source's light, or light is missing within
   ``MISSING_LIGHT_REACH`` (:func:`sees`), so a cosmic ray is not an
   object and a hole in one epoch does not dent or split a galaxy that the
   others show; the noise there is that of the epochs that remain.
   Metacalibration shears an epoch's defects and edges with its light, so
   each image has its own map of where an epoch is left out.
2. :func:`decide` applies ShapePipe's two-filter rules
   (``sextractor_package.decouple_detection``) with round filters:
   outlines and splitting from the outline filter at ``NSIG_OUTLINE``,
   existence from the existence filter at ``NSIG_EXIST``.
   A detection whose epochs disagree about its flux is an asteroid, a piece of
   a satellite or bleed trail, or what is left of a cosmic ray, and becomes no
   row (:meth:`Coadder.disagree`). Neither does one that is brightest where it
   meets sky no epoch shows: it is the rest of an object whose centre is hidden.
   Both stay neighbours of the others.
3. Each detected segment whose centre lies in the patch's cell becomes a row
   (:func:`patch_rows`). Metacalibration shears each patch about its own
   centre, so a sheared image's centres are taken back to the unsheared sky
   first: the cells are one partition of the sky for all patches and images.
   A patch also keeps centres just beyond its cell, and ``make_cat`` drops
   the second row of a galaxy that two patches kept.
   The patch reaches 10 arcsec beyond its cell, so its edge, which does not
   shear with the sky, cuts the light of no galaxy that small.
4. Each row is fitted on a stamp of its own, cut from the exposures around
   its unsheared position and metacalibrated with its own PSF: the patch has
   one PSF, and a galaxy's PSF depends on its place and colour. The rows of
   the five images whose unsheared centres fall in one half-arcsecond cell
   share a stamp. The fit takes the segment's centre as the Jacobian origin
   and its UberSeg partition (every other footprint, detected or not, and the
   pixels nearer to them) as zero weight (:func:`row_on_stamp`). An epoch the
   coadd leaves out at that centre has no weight in the fit.
5. A stamp in a second band (HSC z) takes no part in 1 to 3. It is cut at the
   same unsheared position as the row's stamp, metacalibrated like an epoch,
   and joins the row's fit with that row's centre and mask, unless its own
   defects hide the centre (:func:`visible`) or the coadd's PSF is
   wrong there (:func:`shapepipe.utilities.hsc.psf_wrong_at`).

Rows sharing a stamp are numbered by ``slot``, separately on each image. A
row's five images need not be the same galaxy: nothing may match objects
across images, and the response is the difference of mean shapes over each
sheared image's own selected rows.

@sc [decision:detection.per_image_detection,scope:file]
"""

import math
from functools import lru_cache

import numpy as np
from numba import njit
from scipy import fft, ndimage
from scipy.special import chdtrc

from .batches import shear_matrices

FWHM_TO_SIGMA = 1.0 / 2.3548200450309493

# Outline filter: round Gaussian, 3 common-grid pixels FWHM, and its
# threshold in units of its filtered noise. 4.5833 sigma is the release's
# DETECT_THRESH 1.0 on SExtractor's gauss_3.0_7x7.conv.
OUTLINE_FWHM_PX = 3.0
NSIG_OUTLINE = 4.5833

# Existence filter: round Gaussian of the reconvolution PSF's size, and its
# threshold in units of its filtered noise.
NSIG_EXIST = 4.0

# Segmentation rules of narcissus ``detect_and_mask_stamp`` (pixels).
MIN_AREA = 3
MIN_SEP_PX = 2

# Two-filter rules of ``decouple_detection``.
ISLAND_SEP = 5.0
DISC_RADIUS = 2.5

# Half-width [patch pixels] of the neighbour mask a row carries to its stamp:
# the 51-pixel stamp's half-diagonal, and the centre's offset from its middle.
MASK_HALF = 40

# What an observation's ``bmask`` says of a defect: its pixels are interpolated
# from those around it, or its light is missing (off the CCD, or a defect too
# wide to interpolate, which holds noise).
INTERPOLATED, MISSING = 1, 2

# An epoch enters the detection coadd at a point where less than this share of
# a point source's filtered light comes from its interpolated pixels: the
# masked fraction above which metadetection drops an object.
DEFECT_SHARE = 0.1

# ... and where no light is missing within this distance [arcsec].
# @sc [decision:shape_measurement.defect_weighting] missing-light-reach
# Metacalibration deconvolves the PSF and reconvolves with a round one, which
# carries a gap into the pixels beside it. 11 MegaCam pixels from a CCD's edge
# the shear bias of one exposure is below 0.001 for galaxies of 0.3 and 0.5
# arcsec half-light radius at 0.7 arcsec seeing, and 0.02 for 0.7 arcsec at 0.9.
# Giving the pixels beside the gap no weight instead leaves a one-sided hole in
# the fit, and an ellipticity of up to 0.1.
MISSING_LIGHT_REACH = 2.1

# A detection is dropped when the chance that its epochs differ this much in
# flux is below AGREE_P, allowing each a fractional error FLUX_TOL for zero
# points, PSF models and variable sources.
AGREE_P = 1e-4
FLUX_TOL = 0.1

# Filter widths [arcsec] at which :func:`filtered_noise` is tabulated.
NOISE_SIGMAS = np.geomspace(0.05, 1.5, 32)

# Zero padding [pixels] around a patch when it is filtered: many times either
# filter's sigma.
FILTER_PAD = 32

_EIGHT = np.ones((3, 3), dtype=int)


# --------------------------------------------------------------------------- #
# Noise
# --------------------------------------------------------------------------- #

@njit(cache=True, fastmath=True)
def _filtered_noise_nb(transfer, kx, ky, j_inv_t, npix, sigmas):
    """Parseval filtered noise via a fine |k|-histogram with exact per-bin mean k^2."""
    ny, nhalf = transfer.shape
    ns = sigmas.shape[0]
    j00, j01 = j_inv_t[0, 0], j_inv_t[0, 1]
    j10, j11 = j_inv_t[1, 0], j_inv_t[1, 1]
    even = (npix % 2) == 0
    kmax_x = abs(kx[nhalf - 1])
    kmax_y = abs(ky[ny // 2])
    c1 = (j00 * kmax_x + j01 * kmax_y) ** 2 + (j10 * kmax_x + j11 * kmax_y) ** 2
    c2 = (j00 * kmax_x - j01 * kmax_y) ** 2 + (j10 * kmax_x - j11 * kmax_y) ** 2
    kmax = math.sqrt(max(c1, c2)) * 1.001 + 1e-12
    nbins = 4096
    scale = (nbins - 1) / kmax
    hw = np.zeros(nbins, dtype=np.float64)
    hk = np.zeros(nbins, dtype=np.float64)
    for iy in range(ny):
        kyi = ky[iy]
        for ix in range(nhalf):
            tr = transfer[iy, ix]
            if tr == 0.0:
                continue
            mult = 1.0 if (ix == 0 or (even and ix == nhalf - 1)) else 2.0
            w = tr * mult
            kxi = kx[ix]
            ksx = j00 * kxi + j01 * kyi
            ksy = j10 * kxi + j11 * kyi
            k2 = ksx * ksx + ksy * ksy
            b = int(math.sqrt(k2) * scale)
            if b >= nbins:
                b = nbins - 1
            hw[b] += w
            hk[b] += w * k2
    s2 = np.empty(ns, dtype=np.float64)
    for k in range(ns):
        s2[k] = sigmas[k] * sigmas[k]
    acc = np.zeros(ns, dtype=np.float64)
    for b in range(nbins):
        wb = hw[b]
        if wb == 0.0:
            continue
        k2m = hk[b] / wb
        for k in range(ns):
            acc[k] += wb * math.exp(-s2[k] * k2m)
    inv_n2 = 1.0 / (npix * npix)
    for k in range(ns):
        acc[k] *= inv_n2
    return acc


def filtered_noise(transfer, kx, ky, j_inv_t, npix, sigmas=NOISE_SIGMAS):
    """Variance of metacalibrated white noise after round Gaussian filters.

    ``transfer`` is the power the metacalibration operator gives unit white
    noise on the half-plane k grid of the FFT (``npix`` per side, ``kx`` along
    columns and ``ky`` along rows, radians per pixel): for the FusionFilter,
    ``|deconvolve-shear-reconvolve|^2`` plus the added noise. The filtered
    variance per unit input pixel variance is Parseval's sum of
    ``transfer * |F(k)|^2``, with ``F(k) = exp(-sigma^2 |k_sky|^2 / 2)`` and
    ``k_sky = J^-T k``.

    Returns
    -------
    numpy.ndarray
        One variance per entry of ``sigmas`` [arcsec].
    """
    return _filtered_noise_nb(
        np.ascontiguousarray(transfer, dtype=np.float64),
        np.ascontiguousarray(kx, dtype=np.float64),
        np.ascontiguousarray(ky, dtype=np.float64),
        np.ascontiguousarray(j_inv_t, dtype=np.float64),
        int(npix),
        np.ascontiguousarray(sigmas, dtype=np.float64),
    )


def noise_at(table, sigma, sigmas=NOISE_SIGMAS):
    """Interpolate a :func:`filtered_noise` table at ``sigma`` [arcsec]."""
    return float(np.exp(np.interp(np.log(sigma), np.log(sigmas), np.log(table))))


# --------------------------------------------------------------------------- #
# The common grid
# --------------------------------------------------------------------------- #

class Epoch:
    """One epoch's frame: its Jacobian and where the object sits on its stamp.

    Parameters
    ----------
    jmat : array_like
        ``[[dudcol, dudrow], [dvdcol, dvdrow]]`` [arcsec / pixel].
    cen : array_like
        ``(row, col)`` of the object on the stamp (the Jacobian origin).
    """

    def __init__(self, jmat, cen):
        self.jmat = np.asarray(jmat, dtype=float)
        self.jinv = np.linalg.inv(self.jmat)
        self.cen = np.asarray(cen, dtype=float)

    def pixel(self, u, v):
        """``(row, col)`` of the sky offsets ``(u, v)`` [arcsec] from the object."""
        dcol = self.jinv[0, 0] * u + self.jinv[0, 1] * v
        drow = self.jinv[1, 0] * u + self.jinv[1, 1] * v
        return self.cen[0] + drow, self.cen[1] + dcol

    def sky(self, row, col):
        """Sky offsets ``(u, v)`` [arcsec] of pixel ``(row, col)`` from the object."""
        dcol, drow = col - self.cen[1], row - self.cen[0]
        u = self.jmat[0, 0] * dcol + self.jmat[0, 1] * drow
        v = self.jmat[1, 0] * dcol + self.jmat[1, 1] * drow
        return u, v


class Grid:
    """A square grid aligned with the sky, centred on the object.

    Pixel ``(i, j)`` is at ``u = scale (j - c)``, ``v = scale (i - c)`` from
    the object, ``c = (n - 1) / 2``.
    """

    def __init__(self, n, scale):
        self.n = n
        self.scale = float(scale)
        self.c = (n - 1) / 2.0
        idx = (np.arange(n) - self.c) * self.scale
        self.v, self.u = np.meshgrid(idx, idx, indexing="ij")

    def sky(self, row, col):
        return self.scale * (col - self.c), self.scale * (row - self.c)

    def coords_in(self, epoch):
        """Where each grid pixel falls on ``epoch``'s stamp, ``(rows, cols)``."""
        return epoch.pixel(self.u, self.v)


@lru_cache(maxsize=16)
def _filter_kgrid(m):
    return np.meshgrid(2.0 * np.pi * fft.rfftfreq(m), 2.0 * np.pi * fft.fftfreq(m))


def _epoch_k2(n, epoch):
    m = fft.next_fast_len(n + FILTER_PAD, real=True)
    kxg, kyg = _filter_kgrid(m)
    jt = epoch.jinv.T
    ksx = jt[0, 0] * kxg + jt[0, 1] * kyg
    ksy = jt[1, 0] * kxg + jt[1, 1] * kyg
    return m, ksx * ksx + ksy * ksy


def gauss_filter(image, epoch, sigmas):
    """``image`` convolved with a Gaussian of each of ``sigmas`` [arcsec], round on the sky.

    Done in Fourier space on a zero-padded grid, with the analytic transfer
    ``exp(-sigma^2 |k_sky|^2 / 2)`` that :func:`filtered_noise` assumes.
    """
    n = image.shape[0]
    m, k2 = _epoch_k2(n, epoch)
    image_k = fft.rfft2(image, s=(m, m))
    return [
        fft.irfft2(image_k * np.exp(-0.5 * s * s * k2), s=(m, m))[:n, :n]
        for s in sigmas
    ]


@njit(cache=True, fastmath=True)
def _spline_filter_2d_nb(img):
    """2D separable cubic B-spline prefilter matching ``scipy.ndimage.spline_filter``."""
    ny, nx = img.shape
    out = np.empty((ny, nx), dtype=np.float64)
    p = math.sqrt(3.0) - 2.0
    c0 = 6.0
    inv_1mp2 = -p / (1.0 - p * p)
    hor_x = 28 if nx > 28 else nx
    hor_y = 28 if ny > 28 else ny

    for r in range(ny):
        v = img[r, 0]
        zn = p
        for k in range(1, hor_x):
            v += zn * img[r, k]
            zn *= p
        v *= c0
        out[r, 0] = v
        for c in range(1, nx):
            v = img[r, c] * c0 + p * v
            out[r, c] = v
        if nx >= 2:
            v = inv_1mp2 * (out[r, nx - 1] + p * out[r, nx - 2])
            out[r, nx - 1] = v
            for c in range(nx - 2, -1, -1):
                v = p * (v - out[r, c])
                out[r, c] = v

    for c in range(nx):
        v = out[0, c]
        zn = p
        for k in range(1, hor_y):
            v += zn * out[k, c]
            zn *= p
        out[0, c] = v * c0
    for r in range(1, ny):
        for c in range(nx):
            out[r, c] = out[r, c] * c0 + p * out[r - 1, c]
    if ny >= 2:
        for c in range(nx):
            out[ny - 1, c] = inv_1mp2 * (out[ny - 1, c] + p * out[ny - 2, c])
        for r in range(ny - 2, -1, -1):
            for c in range(nx):
                out[r, c] = p * (out[r + 1, c] - out[r, c])
    return out


@njit(cache=True, fastmath=True)
def _spline_filter_2d_f32_nb(img):
    """Single-precision 2D separable cubic B-spline prefilter."""
    ny, nx = img.shape
    out = np.empty((ny, nx), dtype=np.float32)
    p = np.float32(math.sqrt(3.0) - 2.0)
    c0 = np.float32(6.0)
    inv_1mp2 = np.float32(-(math.sqrt(3.0) - 2.0) / (1.0 - (math.sqrt(3.0) - 2.0) ** 2))
    hor_x = 16 if nx > 16 else nx
    hor_y = 16 if ny > 16 else ny

    for r in range(ny):
        v = img[r, 0]
        zn = p
        for k in range(1, hor_x):
            v = np.float32(v + zn * img[r, k])
            zn = np.float32(zn * p)
        v = np.float32(v * c0)
        out[r, 0] = v
        for c in range(1, nx):
            v = np.float32(img[r, c] * c0 + p * v)
            out[r, c] = v
        if nx >= 2:
            v = np.float32(inv_1mp2 * (out[r, nx - 1] + p * out[r, nx - 2]))
            out[r, nx - 1] = v
            for c in range(nx - 2, -1, -1):
                v = np.float32(p * (v - out[r, c]))
                out[r, c] = v

    for c in range(nx):
        v = out[0, c]
        zn = p
        for k in range(1, hor_y):
            v = np.float32(v + zn * out[k, c])
            zn = np.float32(zn * p)
        out[0, c] = np.float32(v * c0)
    for r in range(1, ny):
        for c in range(nx):
            out[r, c] = np.float32(out[r, c] * c0 + p * out[r - 1, c])
    if ny >= 2:
        for c in range(nx):
            out[ny - 1, c] = np.float32(inv_1mp2 * (out[ny - 1, c] + p * out[ny - 2, c]))
        for r in range(ny - 2, -1, -1):
            for c in range(nx):
                out[r, c] = np.float32(p * (out[r + 1, c] - out[r, c]))
    return out


@njit(cache=True, fastmath=True)
def _normalize_and_sig_nb(wmap, var_out, var_ex):
    """Normalize ``wmap`` over epochs in place and compute ``(sig_out, sig_ex)``."""
    nt, ne, ny, nx = wmap.shape
    sig_out = np.empty((nt, ny, nx), dtype=np.float64)
    sig_ex = np.empty((nt, ny, nx), dtype=np.float64)
    for t in range(nt):
        for iy in range(ny):
            for ix in range(nx):
                s = 0.0
                for e in range(ne):
                    s += wmap[t, e, iy, ix]
                if s > 1e-300:
                    inv_s = 1.0 / s
                    vo = 0.0
                    ve = 0.0
                    for e in range(ne):
                        w = wmap[t, e, iy, ix] * inv_s
                        wmap[t, e, iy, ix] = w
                        w2 = w * w
                        vo += var_out[e] * w2
                        ve += var_ex[e] * w2
                    sig_out[t, iy, ix] = math.sqrt(vo)
                    sig_ex[t, iy, ix] = math.sqrt(ve)
                else:
                    sig_out[t, iy, ix] = 0.0
                    sig_ex[t, iy, ix] = 0.0
    return sig_out, sig_ex


@njit(cache=True, inline="always", fastmath=True)
def _bspline3_weights(t):
    mt = 1.0 - t
    inv6 = 1.0 / 6.0
    w0 = mt * mt * mt * inv6
    w1 = (3.0 * t * t * t - 6.0 * t * t + 4.0) * inv6
    w2 = (3.0 * mt * mt * mt - 6.0 * mt * mt + 4.0) * inv6
    w3 = t * t * t * inv6
    return w0, w1, w2, w3


@njit(cache=True, fastmath=True)
def _sampler_weights_nb(x):
    n = x.size
    low = np.empty(n, dtype=np.int32)
    w = np.empty((n, 4), dtype=np.float64)
    xf = x.ravel()
    for i in range(n):
        fl = math.floor(xf[i])
        low[i] = int(fl) - 1
        w0, w1, w2, w3 = _bspline3_weights(xf[i] - fl)
        w[i, 0] = w0
        w[i, 1] = w1
        w[i, 2] = w2
        w[i, 3] = w3
    return low, w


@njit(cache=True, fastmath=True)
def _spline_sum_flat(coeff, r0, c0, wr, wc):
    ny, nx = coeff.shape
    n = r0.shape[0]
    out = np.empty(n, dtype=np.float64)
    for i in range(n):
        ri = r0[i]
        ci = c0[i]
        wr0, wr1, wr2, wr3 = wr[i, 0], wr[i, 1], wr[i, 2], wr[i, 3]
        wc0, wc1, wc2, wc3 = wc[i, 0], wc[i, 1], wc[i, 2], wc[i, 3]
        if 0 <= ri and ri + 3 < ny and 0 <= ci and ci + 3 < nx:
            out[i] = (
                wr0 * (wc0 * coeff[ri, ci] + wc1 * coeff[ri, ci + 1] + wc2 * coeff[ri, ci + 2] + wc3 * coeff[ri, ci + 3])
                + wr1 * (wc0 * coeff[ri + 1, ci] + wc1 * coeff[ri + 1, ci + 1] + wc2 * coeff[ri + 1, ci + 2] + wc3 * coeff[ri + 1, ci + 3])
                + wr2 * (wc0 * coeff[ri + 2, ci] + wc1 * coeff[ri + 2, ci + 1] + wc2 * coeff[ri + 2, ci + 2] + wc3 * coeff[ri + 2, ci + 3])
                + wr3 * (wc0 * coeff[ri + 3, ci] + wc1 * coeff[ri + 3, ci + 1] + wc2 * coeff[ri + 3, ci + 2] + wc3 * coeff[ri + 3, ci + 3])
            )
        else:
            total = 0.0
            for a in range(4):
                r = ri + a
                if 0 <= r < ny:
                    wra = wr[i, a]
                    for b in range(4):
                        c = ci + b
                        if 0 <= c < nx:
                            total += wra * wc[i, b] * coeff[r, c]
            out[i] = total
    return out


@njit(cache=True, fastmath=True)
def _accumulate_coadds_nb(out, c0_im, c1_im, c2_im, wmap, r0, c0, wr, wc):
    """Fused 3-plane cubic B-spline sampling and weighted accumulation."""
    ny, nx = c0_im.shape
    gn = wmap.shape[0]
    for iy in range(gn):
        row_off = iy * gn
        for ix in range(gn):
            w = wmap[iy, ix]
            if w == 0.0:
                continue
            i = row_off + ix
            ri = r0[i]
            ci = c0[i]
            wr0, wr1, wr2, wr3 = wr[i, 0], wr[i, 1], wr[i, 2], wr[i, 3]
            wc0, wc1, wc2, wc3 = wc[i, 0], wc[i, 1], wc[i, 2], wc[i, 3]
            if 0 <= ri and ri + 3 < ny and 0 <= ci and ci + 3 < nx:
                v0 = (
                    wr0 * (wc0 * c0_im[ri, ci] + wc1 * c0_im[ri, ci + 1] + wc2 * c0_im[ri, ci + 2] + wc3 * c0_im[ri, ci + 3])
                    + wr1 * (wc0 * c0_im[ri + 1, ci] + wc1 * c0_im[ri + 1, ci + 1] + wc2 * c0_im[ri + 1, ci + 2] + wc3 * c0_im[ri + 1, ci + 3])
                    + wr2 * (wc0 * c0_im[ri + 2, ci] + wc1 * c0_im[ri + 2, ci + 1] + wc2 * c0_im[ri + 2, ci + 2] + wc3 * c0_im[ri + 2, ci + 3])
                    + wr3 * (wc0 * c0_im[ri + 3, ci] + wc1 * c0_im[ri + 3, ci + 1] + wc2 * c0_im[ri + 3, ci + 2] + wc3 * c0_im[ri + 3, ci + 3])
                )
                v1 = (
                    wr0 * (wc0 * c1_im[ri, ci] + wc1 * c1_im[ri, ci + 1] + wc2 * c1_im[ri, ci + 2] + wc3 * c1_im[ri, ci + 3])
                    + wr1 * (wc0 * c1_im[ri + 1, ci] + wc1 * c1_im[ri + 1, ci + 1] + wc2 * c1_im[ri + 1, ci + 2] + wc3 * c1_im[ri + 1, ci + 3])
                    + wr2 * (wc0 * c1_im[ri + 2, ci] + wc1 * c1_im[ri + 2, ci + 1] + wc2 * c1_im[ri + 2, ci + 2] + wc3 * c1_im[ri + 2, ci + 3])
                    + wr3 * (wc0 * c1_im[ri + 3, ci] + wc1 * c1_im[ri + 3, ci + 1] + wc2 * c1_im[ri + 3, ci + 2] + wc3 * c1_im[ri + 3, ci + 3])
                )
                v2 = (
                    wr0 * (wc0 * c2_im[ri, ci] + wc1 * c2_im[ri, ci + 1] + wc2 * c2_im[ri, ci + 2] + wc3 * c2_im[ri, ci + 3])
                    + wr1 * (wc0 * c2_im[ri + 1, ci] + wc1 * c2_im[ri + 1, ci + 1] + wc2 * c2_im[ri + 1, ci + 2] + wc3 * c2_im[ri + 1, ci + 3])
                    + wr2 * (wc0 * c2_im[ri + 2, ci] + wc1 * c2_im[ri + 2, ci + 1] + wc2 * c2_im[ri + 2, ci + 2] + wc3 * c2_im[ri + 2, ci + 3])
                    + wr3 * (wc0 * c2_im[ri + 3, ci] + wc1 * c2_im[ri + 3, ci + 1] + wc2 * c2_im[ri + 3, ci + 2] + wc3 * c2_im[ri + 3, ci + 3])
                )
            else:
                v0 = 0.0
                v1 = 0.0
                v2 = 0.0
                for a in range(4):
                    r = ri + a
                    if 0 <= r < ny:
                        wra = wr[i, a]
                        for b in range(4):
                            c = ci + b
                            if 0 <= c < nx:
                                ww = wra * wc[i, b]
                                v0 += ww * c0_im[r, c]
                                v1 += ww * c1_im[r, c]
                                v2 += ww * c2_im[r, c]
            out[0, iy, ix] += w * v0
            out[1, iy, ix] += w * v1
            out[2, iy, ix] += w * v2


class Sampler:
    """Cubic-spline samples of images at fixed ``(rows, cols)``, 0 off the stamp."""

    def __init__(self, rows, cols):
        rows = np.ascontiguousarray(rows, dtype=np.float64)
        cols = np.ascontiguousarray(cols, dtype=np.float64)
        self._shape = rows.shape
        self._r0, self._wr = _sampler_weights_nb(rows)
        self._c0, self._wc = _sampler_weights_nb(cols)

    def __call__(self, image):
        coeff = _spline_filter_2d_nb(np.ascontiguousarray(image, dtype=np.float64))
        return _spline_sum_flat(coeff, self._r0, self._c0, self._wr, self._wc).reshape(self._shape)


# --------------------------------------------------------------------------- #
# Decisions on one coadd
# --------------------------------------------------------------------------- #

def segment(filt, sig, nsig=NSIG_OUTLINE, minarea=MIN_AREA, min_sep_px=MIN_SEP_PX):
    """Threshold at ``nsig * sig`` and split footprints at genuine saddles.

    ``sig`` is the noise of ``filt``: one number, or a map of it.

    A footprint with several local maxima is split between the peaks that
    rise far enough above the lowest point on the line to every stronger
    kept peak; each pixel goes to its nearest kept peak.

    Returns
    -------
    numpy.ndarray
        Labels ``1..n``, 0 for sky.
    """
    above = filt > nsig * sig
    raw, n = ndimage.label(above, structure=_EIGHT)
    if n > 0:
        keep = np.bincount(raw.ravel()) >= minarea
        keep[0] = False
        raw, n = ndimage.label(keep[raw], structure=_EIGHT)
    seg = np.zeros_like(raw)
    if n == 0:
        return seg
    unit = np.broadcast_to(nsig * np.asarray(sig), filt.shape)
    loc_max = (
        (filt == ndimage.maximum_filter(filt, size=2 * min_sep_px + 1))
        & (raw > 0)
    )
    next_id = 1
    for comp, sl in enumerate(ndimage.find_objects(raw), start=1):
        mask_c = raw[sl] == comp
        fc = filt[sl]
        uc = unit[sl]
        peaks = np.argwhere(loc_max[sl] & mask_c)
        kept = peaks[:1]
        if len(peaks) > 1:
            pvals = fc[peaks[:, 0], peaks[:, 1]]
            order = np.argsort(pvals)[::-1]
            peaks, pvals = peaks[order], pvals[order]
            kept = [peaks[0]]
            for pk, pv in zip(peaks[1:], pvals[1:]):
                pv = float(pv)
                unit_pk = float(uc[pk[0], pk[1]])
                if pv < max(1.5 * unit_pk, 0.03 * float(pvals[0])):
                    continue
                distinct = True
                for kp in kept:
                    dist = float(np.hypot(pk[0] - kp[0], pk[1] - kp[1]))
                    if dist < max(3.0, min_sep_px + 1.0):
                        distinct = False
                        break
                    n_samp = max(int(np.ceil(dist * 2.0)), 5)
                    ys = np.rint(np.linspace(kp[0], pk[0], n_samp)).astype(int)
                    xs = np.rint(np.linspace(kp[1], pk[1], n_samp)).astype(int)
                    if (pv - float(np.min(fc[ys, xs]))) < max(unit_pk, 0.15 * pv):
                        distinct = False
                        break
                if distinct:
                    kept.append(pk)
        sub = seg[sl]
        if len(kept) <= 1:
            sub[mask_c] = next_id
            next_id += 1
            continue
        kp = np.asarray(kept)
        py, px = np.nonzero(mask_c)
        nearest = np.argmin(
            (py[:, None] - kp[None, :, 0]) ** 2
            + (px[:, None] - kp[None, :, 1]) ** 2,
            axis=1,
        )
        for k in range(len(kp)):
            own = nearest == k
            if np.count_nonzero(own) >= 2:
                sub[py[own], px[own]] = next_id
                next_id += 1
    return seg


def decide(filt_out, sig_out, filt_ex, sig_ex):
    """ShapePipe's two-filter rules on one coadd.

    Outlines from :func:`segment` on the outline-filtered coadd. A footprint
    exists if an existence island (3 or more connected pixels of the
    existence-filtered coadd above ``NSIG_EXIST``) touches it. An island
    touching no footprint belongs to the nearest one within ``ISLAND_SEP``
    pixels, and makes it exist; any other island is a new object with a disc
    footprint of ``DISC_RADIUS`` at its peak.

    Returns
    -------
    labels : numpy.ndarray
        Detected footprints positive, footprints that do not exist negative
        (they stay neighbours of the others), 0 for sky.
    status : dict
        Per detected label: 1 existence pixel inside, 3 island attached,
        4 new disc.
    """
    seg = segment(filt_out, sig_out)
    isl, n_isl = ndimage.label(filt_ex > NSIG_EXIST * sig_ex, structure=_EIGHT)
    if n_isl:
        keep = np.bincount(isl.ravel()) >= MIN_AREA
        keep[0] = False
        isl, n_isl = ndimage.label(keep[isl], structure=_EIGHT)
    status = {int(lab): 1 for lab in np.unique(seg[(isl > 0) & (seg > 0)])}
    has_fp = bool((seg > 0).any())
    if has_fp and n_isl:
        dist, (iy, ix) = ndimage.distance_transform_edt(
            seg == 0, return_indices=True
        )
    n = seg.shape[0]
    out = seg.copy()
    seg_max = int(seg.max())
    next_id = seg_max + 1
    if n_isl:
        r_disc = int(math.ceil(DISC_RADIUS))
        r2_disc = DISC_RADIUS * DISC_RADIUS
        for k, sl in enumerate(ndimage.find_objects(isl), start=1):
            m = isl[sl] == k
            if (seg[sl][m] > 0).any():
                continue
            if has_fp:
                dm = np.where(m, dist[sl], np.inf)
                j = int(np.argmin(dm))
                if dm.flat[j] < ISLAND_SEP:
                    status.setdefault(int(seg[iy[sl].flat[j], ix[sl].flat[j]]), 3)
                    continue
            fe_sl = filt_ex[sl]
            j = int(np.argmax(np.where(m, fe_sl, -np.inf)))
            ly, lx = divmod(j, fe_sl.shape[1])
            py = sl[0].start + ly
            px = sl[1].start + lx
            y0, y1 = max(py - r_disc, 0), min(py + r_disc + 1, n)
            x0, x1 = max(px - r_disc, 0), min(px + r_disc + 1, n)
            yy, xx = np.ogrid[y0:y1, x0:x1]
            sub = out[y0:y1, x0:x1]
            sub[((yy - py) ** 2 + (xx - px) ** 2 <= r2_disc) & (sub == 0)] = next_id
            status[next_id] = 4
            next_id += 1
    if seg_max > 0:
        remap = np.arange(next_id, dtype=out.dtype)
        for lab in range(1, seg_max + 1):
            if lab not in status:
                remap[lab] = -lab
        out = remap[out]
    return out, status


@njit(cache=True, fastmath=True)
def _centre_nb(labels, lab, image):
    ny, nx = labels.shape
    sw = 0.0
    sy = 0.0
    sx = 0.0
    cnt = 0
    uy = 0.0
    ux = 0.0
    for r in range(ny):
        for c in range(nx):
            if labels[r, c] == lab:
                cnt += 1
                uy += r
                ux += c
                v = image[r, c]
                if v > 0.0:
                    sw += v
                    sy += v * r
                    sx += v * c
    if sw <= 0.0:
        return uy / cnt, ux / cnt
    cy = sy / sw
    cx = sx / sw
    for _ in range(3):
        sg = 0.0
        gy = 0.0
        gx = 0.0
        for r in range(ny):
            dr = r - cy
            dr2 = dr * dr
            for c in range(nx):
                if labels[r, c] == lab:
                    v = image[r, c]
                    if v > 0.0:
                        dc = c - cx
                        gw = math.exp(-0.125 * (dr2 + dc * dc)) * v
                        sg += gw
                        gy += gw * r
                        gx += gw * c
        if sg > 0.0:
            cy = gy / sg
            cx = gx / sg
    return cy, cx


def centre(labels, lab, image):
    """Windowed centroid ``(row, col)`` of footprint ``lab`` on ``image``."""
    return _centre_nb(labels, int(lab), image)


def neighbour_mask(labels, lab):
    """UberSeg partition: every other footprint, dilated once, and the pixels nearer to them."""
    own = labels == lab
    other = (labels != 0) & ~own
    if not other.any():
        return np.zeros_like(own)
    other = ndimage.binary_dilation(other, iterations=1)
    own = own & ~other
    if not own.any():
        return other
    return other | (
        ndimage.distance_transform_edt(~other) < ndimage.distance_transform_edt(~own)
    )


# --------------------------------------------------------------------------- #
# One patch
# --------------------------------------------------------------------------- #

def sees(epoch, bmask, sigma):
    """Where an epoch shows the sky: a function of pixel positions ``(rows, cols)``.

    A place is seen where the epoch's interpolated pixels supply less than
    ``DEFECT_SHARE`` of the light of a Gaussian of ``sigma`` [arcsec], and its
    missing light is farther than ``MISSING_LIGHT_REACH``. Both read the
    defects alone, not the galaxy.
    """
    interpolated, missing = bmask == INTERPOLATED, bmask == MISSING
    share = away = None
    if interpolated.any():
        share, = gauss_filter(interpolated.astype(float), epoch, [sigma])
    if missing.any():
        away = ndimage.distance_transform_edt(~missing)
        away *= np.sqrt(abs(np.linalg.det(epoch.jmat)))

    def seen(rows, cols):
        out = np.ones(np.shape(rows), dtype=bool)
        if share is not None:
            out &= Sampler(rows, cols)(share) < DEFECT_SHARE
        if away is not None:
            out &= ndimage.map_coordinates(
                away, (rows, cols), order=1, mode="nearest"
            ) > MISSING_LIGHT_REACH
        return out

    return seen


class Coadder:
    """The filtered coadds of one patch's metacalibrated epochs.

    Parameters
    ----------
    epochs : list of Epoch
    pixel_var : array_like
        Each epoch's input pixel noise variance (before metacalibration).
    nvf : array_like
        Each epoch's metacalibration noise variance factor.
    noise_tables : array_like
        ``(E, len(NOISE_SIGMAS))`` :func:`filtered_noise` of each epoch.
    sigma_reconv : array_like
        Each epoch's reconvolution PSF sigma [arcsec].
    shape : tuple
        Stamp shape.
    bmasks : numpy.ndarray
        ``(E, N, N)`` ``INTERPOLATED`` and ``MISSING`` pixels of each epoch.

    Attributes
    ----------
    wmap : numpy.ndarray
        ``(5, E, n, n)``, for each metacalibrated image in ``METACAL_TYPES``
        order, each epoch's weight at each grid pixel, summing to 1 over the
        epochs that see it and 0 where none does. Metacalibration shears an
        epoch's edge and defects with its light, about the stamp's
        centre, so what an epoch sees at a pixel is read at the unsheared
        position that the image shows there.
    sig_out, sig_ex : numpy.ndarray
        ``(5, n, n)`` noise of the outline- and existence-filtered coadds.
    """

    def __init__(self, epochs, pixel_var, nvf, noise_tables, sigma_reconv,
                 shape, bmasks):
        self.epochs = epochs
        n = shape[0]
        scale = float(np.mean([np.sqrt(abs(np.linalg.det(e.jmat))) for e in epochs]))
        self.grid = grid = Grid(n, scale)
        pixel_var = np.asarray(pixel_var, dtype=float)
        a = 1.0 / (pixel_var * np.asarray(nvf, dtype=float))
        self.weights = a / a.sum()
        self.sigma_out = OUTLINE_FWHM_PX * FWHM_TO_SIGMA * scale
        self.sigma_ex = float(np.dot(self.weights, sigma_reconv))
        self._sample = [Sampler(*grid.coords_in(e)) for e in epochs]
        self._m = fft.next_fast_len(n + FILTER_PAD, real=True)
        # A point source on the filtered image: reconvolution PSF and
        # existence filter, both of sigma_ex.
        point = np.sqrt(2.0) * self.sigma_ex
        shows = [sees(e, b, point) for e, b in zip(epochs, bmasks)]
        self._kerns = [
            [np.exp(-0.5 * s * s * _epoch_k2(n, e)[1]).astype(np.float32)
             for s in (self.sigma_out, self.sigma_ex)]
            for e in epochs
        ]
        # The weights are renormalised so the coadd is an average.
        self.wmap = np.zeros((5, len(epochs), n, n))
        for wmap, unshear in zip(self.wmap, np.linalg.inv(shear_matrices())):
            u, v = np.tensordot(unshear, (grid.u, grid.v), axes=1)
            for e, epoch in enumerate(epochs):
                r, c = epoch.pixel(u, v)
                seen = (r >= -0.5) & (r <= n - 0.5) & (c >= -0.5) & (c <= n - 0.5)
                wmap[e] = self.weights[e] * (seen & shows[e](r, c))
        # Normalises wmap to a sum of 1 over the epochs, in place.
        self.sig_out, self.sig_ex = _normalize_and_sig_nb(self.wmap, *(
            pixel_var * [noise_at(t, s) for t in noise_tables]
            for s in (self.sigma_out, self.sigma_ex)
        ))
        # The reconvolution PSF differs between epochs. These filters bring
        # every epoch to one PSF, on which a constant source has one flux.
        sr2 = np.asarray(sigma_reconv, dtype=float) ** 2
        self.sigma_same = np.sqrt(self.sigma_ex ** 2 + sr2.max() - sr2)
        self.var_same = pixel_var * [
            noise_at(t, s) for t, s in zip(noise_tables, self.sigma_same)
        ]

    def coadds(self, images, t):
        """Weighted coadds on the grid of image ``t``'s epochs: filtered for
        outlines, filtered for existence, and unfiltered."""
        n = self.grid.n
        m = self._m
        out = np.zeros((3, n, n), dtype=np.float64)
        for img, (k_out, k_ex), sample, w in zip(images, self._kerns, self._sample, self.wmap[t]):
            img32 = np.ascontiguousarray(img, dtype=np.float32)
            image_k = fft.rfft2(img32, s=(m, m))
            f_out = fft.irfft2(image_k * k_out, s=(m, m))[:n, :n]
            f_ex = fft.irfft2(image_k * k_ex, s=(m, m))[:n, :n]
            c_out = _spline_filter_2d_f32_nb(np.ascontiguousarray(f_out))
            c_ex = _spline_filter_2d_f32_nb(np.ascontiguousarray(f_ex))
            c_img = _spline_filter_2d_f32_nb(img32)
            _accumulate_coadds_nb(
                out, c_out, c_ex, c_img, w,
                sample._r0, sample._c0, sample._wr, sample._wc,
            )
        return out

    def disagree(self, images, t, rows, cols):
        """Whether image ``t``'s epochs disagree about the flux at grid pixels ``(rows, cols)``.

        Each epoch's flux is read from its image at one PSF
        (``sigma_same``). Their scatter about the inverse-variance mean is a
        chi-square of one less than the number of epochs seen there, so a
        detection on a single epoch passes.
        """
        at = self.grid.sky(rows, cols)
        flux = np.array([
            Sampler(*ep.pixel(*at))(gauss_filter(img, ep, [s])[0])
            for img, ep, s in zip(images, self.epochs, self.sigma_same)
        ])
        seen = self.wmap[t][:, rows, cols] > 0
        var = self.var_same[:, None]
        mean = (seen * flux / var).sum(axis=0) / (seen / var).sum(axis=0)
        chi2 = (
            seen * (flux - mean) ** 2 / (var + (FLUX_TOL * mean) ** 2)
        ).sum(axis=0)
        dof = seen.sum(axis=0) - 1
        return chdtrc(np.maximum(dof, 1), chi2) < AGREE_P

    def decisions(self, images, t):
        """Footprints of metacalibrated image ``t``: :func:`decide` on its coadds,
        less those whose peak touches sky that no epoch shows, as the object may
        peak beyond it, and those whose epochs :meth:`disagree` at the peak.

        Returns
        -------
        labels, status
            As :func:`decide`.
        nu : numpy.ndarray
            The existence-filtered coadd in units of its noise.
        image : numpy.ndarray
            The unfiltered coadd.
        """
        f_out, f_ex, image = self.coadds(images, t)
        sig_ex = self.sig_ex[t]
        labels, status = decide(f_out, self.sig_out[t], f_ex, sig_ex)
        nu = f_ex / np.where(sig_ex > 0, sig_ex, np.inf)
        if status:
            found = list(status)
            peaks = np.array(ndimage.maximum_position(nu, labels, found))
            unseen = ndimage.binary_dilation(self.wmap[t].sum(axis=0) == 0, _EIGHT)
            drop = unseen[tuple(peaks.T)] | self.disagree(images, t, *peaks.T)
            for lab in np.array(found)[drop]:
                labels[labels == lab] = -lab
                del status[int(lab)]
        return labels, status, nu, image


def visible(row, epoch, bmask, sigma_reconv):
    """Whether an epoch shows a row's centre, as :class:`Coadder` decides for
    the epochs it searches."""
    centre = row["unshear"] @ (row["u"], row["v"])
    at = np.atleast_2d(epoch.pixel(*centre)).T
    return bool(sees(epoch, bmask, np.sqrt(2.0) * sigma_reconv)(*at)[0])


# --------------------------------------------------------------------------- #
# Shared by the numba and JAX engines
# --------------------------------------------------------------------------- #

def defect_masks(gal_obs_list):
    """``(E, N, N)``: the ``bmask`` of each epoch's observation, 0 where it has none."""
    return np.array([
        obs.bmask if obs.has_bmask() else np.zeros(obs.image.shape, np.int32)
        for obs in gal_obs_list
    ])


def coadder_from_arrays(jac, offset, weight, bmasks, nvf, tables, sigma_reconv):
    """The :class:`Coadder` of one patch from its epoch arrays.

    Parameters
    ----------
    jac, offset, weight
        As :func:`.batches.obs_arrays`: Jacobians, Jacobian origins as
        ``(row, col)`` offsets from the stamp centre, input weights.
    bmasks
        :func:`defect_masks`.
    nvf, tables, sigma_reconv
        Each epoch's metacalibration noise variance factor,
        :func:`filtered_noise` table and reconvolution PSF sigma [arcsec].
    """
    shape = weight.shape[1:]
    epochs = stamp_epochs(jac, offset, shape)
    pixel_var = [1.0 / np.median(w[w > 0]) for w in weight]
    return Coadder(
        epochs, pixel_var, nvf, tables, sigma_reconv, shape, bmasks
    )


def window(image, row, col, half):
    """The square of ``image`` within ``half`` pixels of ``(row, col)``, 0 outside."""
    out = np.zeros((2 * half + 1, 2 * half + 1), dtype=image.dtype)
    y0, y1 = max(row - half, 0), min(row + half + 1, image.shape[0])
    x0, x1 = max(col - half, 0), min(col + half + 1, image.shape[1])
    out[y0 - row + half:y1 - row + half, x0 - col + half:x1 - col + half] = (
        image[y0:y1, x0:x1]
    )
    return out


class Row(dict):
    """A detection on one image of a patch.

    Keys: ``type`` (index in ``METACAL_TYPES``), ``sky`` (centre ``(u, v)``
    [arcsec] from the patch's centre on the unsheared sky), ``u``, ``v``
    (centre [arcsec] from the centre of the stamp that fits it, on the image
    as it is, sheared or not; set by :func:`place`), ``unshear`` (2 x 2, from
    the image's offsets to the unsheared sky's), ``status``, ``nu``
    (existence-filter significance at the centre), ``area`` (footprint
    pixels), ``mask`` (UberSeg mask on the common grid, within ``MASK_HALF``
    of the pixel nearest the centre), ``frac`` (centre minus that pixel,
    ``(row, col)``), ``scale`` (the grid's [arcsec]) and ``epochs`` (indices
    of the epochs whose light the coadd holds at the centre).
    """


def patch_rows(coadder, ims, owns):
    """The rows of a patch's five images.

    Parameters
    ----------
    ims : numpy.ndarray
        ``(5, E, N, N)`` metacalibrated images in ``METACAL_TYPES`` order.
    owns : callable
        Which of the unsheared offsets ``(n, 2)`` [arcsec] from the patch's
        centre lie in its cell.

    Returns
    -------
    list of Row
    """
    grid, rows = coadder.grid, []
    for t, unshear in enumerate(np.linalg.inv(shear_matrices())):
        labels, status, nu, img = coadder.decisions(ims[t], t)
        found = np.maximum(labels, 0)
        boxes, areas = ndimage.find_objects(found), np.bincount(found.ravel())
        centres = []
        for lab in status:
            ys, xs = boxes[lab - 1]
            iy, ix = (ys.start + ys.stop) // 2, (xs.start + xs.stop) // 2
            half = max(ys.stop - ys.start, xs.stop - xs.start) // 2 + 1
            cy, cx = centre(
                window(labels, iy, ix, half), lab, window(img, iy, ix, half)
            )
            centres.append((cy + iy - half, cx + ix - half))
        if not centres:
            continue
        centres = np.array(centres)
        sky = np.column_stack(grid.sky(*centres.T)) @ unshear.T
        for lab, c, uv, mine in zip(status, centres, sky, owns(sky)):
            if not mine:
                continue
            iy, ix = np.clip(np.rint(c).astype(int), 0, grid.n - 1)
            epochs = np.flatnonzero(coadder.wmap[t, :, iy, ix] > 0)
            if len(epochs) == 0:
                continue
            rows.append(Row(
                type=t, sky=uv, unshear=unshear, status=status[lab],
                nu=float(nu[iy, ix]), area=int(areas[lab]), scale=grid.scale,
                mask=neighbour_mask(window(labels, iy, ix, MASK_HALF), lab),
                frac=c - (iy, ix), epochs=epochs,
            ))
    return rows


def place(row, du, dv):
    """Set a row's centre on a stamp centred ``(du, dv)`` [arcsec] from it on
    the unsheared sky; metacalibration shears the stamp about its centre."""
    row["u"], row["v"] = np.linalg.solve(row["unshear"], (du, dv))
    return row


@njit(cache=True, fastmath=True)
def _fill_row_mask_nb(out_mask, row_mask, jmat, cen_r, cen_c, ru, rv, inv_scale, frac_r, frac_c, mask_half):
    ny, nx = out_mask.shape
    mmax = 2 * mask_half
    j00, j01 = jmat[0, 0], jmat[0, 1]
    j10, j11 = jmat[1, 0], jmat[1, 1]
    for r in range(ny):
        drow = r - cen_r
        for c in range(nx):
            dcol = c - cen_c
            u = j00 * dcol + j01 * drow
            v = j10 * dcol + j11 * drow
            ii = int(round((v - rv) * inv_scale + frac_r)) + mask_half
            jj = int(round((u - ru) * inv_scale + frac_c)) + mask_half
            if ii < 0:
                ii = 0
            elif ii > mmax:
                ii = mmax
            if jj < 0:
                jj = 0
            elif jj > mmax:
                jj = mmax
            out_mask[r, c] = row_mask[ii, jj]


def row_on_stamp(row, epochs, names, shape):
    """What a row's fit needs on its stamp.

    Parameters
    ----------
    epochs : list of Epoch
        The stamp's epochs.
    names : list
        Their names; ``row["epochs"]`` holds those the detection used.
    shape : tuple
        Stamp shape.

    Returns
    -------
    masks : numpy.ndarray
        ``(E, N, N)`` bool, the pixels the fit leaves out: the row's
        neighbours, and every pixel of an epoch the detection did not use.
    origins : numpy.ndarray
        ``(E, 2)`` the row's centre ``(row, col)`` on each epoch's stamp.
    """
    ru, rv = float(row["u"]), float(row["v"])
    origins = np.array([ep.pixel(ru, rv) for ep in epochs])
    masks = np.ones((len(epochs),) + shape, dtype=bool)
    inv_scale = 1.0 / float(row["scale"])
    frac_r, frac_c = float(row["frac"][0]), float(row["frac"][1])
    row_mask = row["mask"]
    row_epochs = row["epochs"]
    for e, (ep, name) in enumerate(zip(epochs, names)):
        if name not in row_epochs:
            continue
        _fill_row_mask_nb(
            masks[e], row_mask, ep.jmat, ep.cen[0], ep.cen[1],
            ru, rv, inv_scale, frac_r, frac_c, MASK_HALF,
        )
    return masks, origins


def stamp_epochs(jac, offset, shape):
    """The :class:`Epoch` of every epoch of an :func:`.batches.obs_arrays` stamp."""
    c = (shape[0] - 1) / 2.0
    return [Epoch(j, (o[0] + c, o[1] + c)) for j, o in zip(jac, offset)]


def detection_columns(row):
    """A row's catalogue entries."""
    return {
        "detected": 1,
        "det_u": row["u"],
        "det_v": row["v"],
        "det_unshear": row["unshear"],
        "det_status": row["status"],
        "det_nu": row["nu"],
        "det_area": row["area"],
    }


def slot_rows(per_type, types):
    """Rows of a stamp's images numbered by slot.

    ``per_type[t]`` lists image ``t``'s results. Slot ``k`` holds the ``k``-th row of every image, and
    ``{"detected": 0}`` for an image with fewer rows. The images' rows of
    one slot are not one galaxy.
    """
    n_rows = max((len(f) for f in per_type), default=0)
    return [
        {
            mtype: per_type[t][k] if k < len(per_type[t]) else {"detected": 0}
            for t, mtype in enumerate(types)
        }
        for k in range(n_rows)
    ]
