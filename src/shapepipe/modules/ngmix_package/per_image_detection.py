"""PER-IMAGE DETECTION.

Detection, deblending, centring and neighbour masking repeated on each of the
five metacalibrated images of the sky.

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
The bands that measure the shapes also decide: a Subaru coadd in z or g enters
the search as one more epoch, metacalibrated with its own PSF.

The sky is searched in patches on a regular grid (:mod:`.exposures`), so the
tile's own detection decides nothing about which rows exist. For one patch
and one metacalibrated image:

1. Each epoch's metacalibrated patch is filtered on its own grid by two
   Gaussians that are round on the sky: the outline filter (3 pixels FWHM)
   and the existence filter (matched to the round reconvolution PSF).
   The filtered patches are sampled onto a common grid aligned with the sky
   and averaged with inverse-variance weights, a Subaru coadd in units in which
   a galaxy of typical colour has its r flux (``ngmix.DETECTION_SCALE``). The
   weights are fixed before anything is detected, so the average is linear in
   the images whatever the colours of a galaxy. The noise of the filtered
   coadd follows from the metacalibration operator (:func:`filtered_noise`),
   exactly for white noise. A Subaru coadd's correlated noise is 5 to 7% weaker,
   so where Subaru dominates the thresholds lie that much higher, on all five
   images alike.
   An epoch is left out wherever interpolated pixels would supply more than
   ``DEFECT_SHARE`` of a point source's light, or light is missing within
   ``MISSING_LIGHT_REACH`` (:func:`sees`), so a cosmic ray is not an
   object and a hole in one epoch does not dent or split a galaxy that the
   others show; the noise there is that of the epochs that remain.
   Metacalibration shears an epoch's defects and edges with its light, so
   each image has its own map of where an epoch is left out.
2. :func:`decide` applies ShapePipe's two-filter rules
   (``detection_package.choice``) with round filters:
   outlines and splitting from the outline filter at ``NSIG_OUTLINE``,
   existence from the existence filter at ``NSIG_EXIST``.
   A detection whose r epochs disagree about its flux is an asteroid, a piece of
   a satellite or bleed trail, or what is left of a cosmic ray, and becomes no
   row (:meth:`Coadder.disagree`). Neither does one that is brightest where it
   meets sky no epoch shows: it is the rest of an object whose centre is hidden.
   Nor does one that stands less than ``NSIG_RISE`` above the light around it
   (:func:`rise`): in the halo of a bright star or galaxy the noise alone
   passes the thresholds, which count from the empty sky.
   All stay neighbours of the others.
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
5. A stamp in a second band (Subaru z or g) is cut at the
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
from typing import NamedTuple

import numpy as np
from numba import njit
from scipy import fft, ndimage
from scipy.special import chdtrc

from shapepipe.modules.detection_package import choice
from shapepipe.utilities.hsc import psf_wrong_at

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

# @sc [decision:detection.per_image_detection] rise-above-surroundings
# A detection is dropped unless it stands this far above the light around it, in
# units of the existence-filtered noise. Its height is read at its centre: beside
# a brighter object its brightest pixel may be a piece of that object's wing. The
# light around it is read this far away [sigma of a point source on the
# existence-filtered image]: a point source has 3% of its peak at the inner edge.
NSIG_RISE = 3.0
RING = 2.6, 4.2

# Filter widths [arcsec] at which :func:`filtered_noise` is tabulated.
NOISE_SIGMAS = np.geomspace(0.05, 1.5, 32)

# Zero padding [pixels] around a patch when it is filtered: many times either
# filter's sigma.
FILTER_PAD = 32

_EIGHT = np.ones((3, 3), dtype=int)


# --------------------------------------------------------------------------- #
# Noise
# --------------------------------------------------------------------------- #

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
    kxg, kyg = np.meshgrid(kx, ky)
    ksx = j_inv_t[0, 0] * kxg + j_inv_t[0, 1] * kyg
    ksy = j_inv_t[1, 0] * kxg + j_inv_t[1, 1] * kyg
    k2 = (ksx * ksx + ksy * ksy).ravel()
    power = 2.0 * transfer
    power[:, 0] /= 2.0
    if npix % 2 == 0:
        power[:, -1] /= 2.0
    # Summed in narrow rings of |k|, each at its own mean |k|^2.
    ring = (np.sqrt(k2 / k2.max()) * 4095).astype(int)
    total = np.bincount(ring, power.ravel())
    k2 = np.bincount(ring, power.ravel() * k2) / np.where(total > 0, total, 1.0)
    return np.exp(-np.square(sigmas)[:, None] * k2) @ total / (npix * npix)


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


@lru_cache(maxsize=8)
def _fft_k_grid(m):
    """Cached half-plane wavevector grids ``(kxg, kyg)`` [rad/pix] of size ``m``."""
    return np.meshgrid(2.0 * np.pi * fft.rfftfreq(m), 2.0 * np.pi * fft.fftfreq(m))


def _gauss_k2(n, epoch):
    """Squared sky wavevector ``|k_sky|^2`` on the padded FFT grid of ``epoch``."""
    m = fft.next_fast_len(n + FILTER_PAD, real=True)
    kxg, kyg = _fft_k_grid(m)
    jt = epoch.jinv.T
    ksx = jt[0, 0] * kxg + jt[0, 1] * kyg
    ksy = jt[1, 0] * kxg + jt[1, 1] * kyg
    return ksx * ksx + ksy * ksy


def gauss_kernels(n, epoch, sigmas):
    """Fourier transforms of Gaussians of each of ``sigmas`` [arcsec], round on
    the sky, for :func:`gauss_filter` of an ``n``-pixel stamp of ``epoch``.

    The kernel is ``exp(-sigma^2 |k_sky|^2 / 2)``, as :func:`filtered_noise` assumes.
    """
    k2 = _gauss_k2(n, epoch)
    return [np.exp(-0.5 * s * s * k2).astype(np.float32) for s in sigmas]


def gauss_filter(image, kernels):
    """``image`` convolved with each of :func:`gauss_kernels`, in its own precision."""
    n, m = image.shape[0], kernels[0].shape[0]
    image_k = fft.rfft2(image, s=(m, m))
    return [fft.irfft2(image_k * k, s=(m, m))[:n, :n] for k in kernels]


@njit(cache=True, fastmath=True)
def _spline_coeff_2d_nb(image):
    """2D cubic B-spline coefficients of ``image`` with a 4-pixel zero border,
    matching ``scipy.ndimage.spline_filter`` along both axes.

    Axis 0 scans columns contiguously; axis 1 processes 16-row strips in an
    L1-resident transposed buffer so both passes vectorise without loop-carried
    dependencies on the inner loop.
    """
    ny, nx = image.shape
    dt = image.dtype
    pf = math.sqrt(3.0) - 2.0
    p = dt.type(pf)
    six = dt.type(6.0)
    end_scale = dt.type(pf / (pf * pf - 1.0))
    out = np.zeros((ny + 8, nx + 8), dtype=dt)
    m_y = min(ny, 28)
    m_x = min(nx, 28)
    m_max = max(m_y, m_x)
    p6 = np.empty(m_max, dtype=dt)
    w = 6.0
    for k in range(m_max):
        p6[k] = dt.type(w)
        w *= pf

    # Axis 0: scan columns contiguously.
    for k in range(m_y):
        pk = p6[k]
        for c in range(nx):
            out[4, 4 + c] += pk * image[k, c]
    for r in range(1, ny):
        rr = 4 + r
        for c in range(nx):
            out[rr, 4 + c] = six * image[r, c] + p * out[rr - 1, 4 + c]
    last_r = 3 + ny
    for c in range(nx):
        out[last_r, 4 + c] = end_scale * (
            out[last_r, 4 + c] + p * out[last_r - 1, 4 + c]
        )
    for r in range(ny - 2, -1, -1):
        rr = 4 + r
        for c in range(nx):
            out[rr, 4 + c] = p * (out[rr + 1, 4 + c] - out[rr, 4 + c])

    # Axis 1: 16-row strips transposed into L1-resident (nx, 16) for SIMD.
    B = 16
    buf = np.empty((nx, B), dtype=dt)
    acc = np.empty(B, dtype=dt)
    r0 = 0
    while r0 < ny:
        bh = min(B, ny - r0)
        for rr in range(bh):
            src_r = 4 + r0 + rr
            for c in range(nx):
                buf[c, rr] = out[src_r, 4 + c]
        for rr in range(bh):
            acc[rr] = dt.type(0.0)
        for k in range(m_x):
            pk = p6[k]
            for rr in range(bh):
                acc[rr] += pk * buf[k, rr]
        for rr in range(bh):
            buf[0, rr] = acc[rr]
        for c in range(1, nx):
            for rr in range(bh):
                buf[c, rr] = six * buf[c, rr] + p * buf[c - 1, rr]
        for rr in range(bh):
            buf[nx - 1, rr] = end_scale * (buf[nx - 1, rr] + p * buf[nx - 2, rr])
        for c in range(nx - 2, -1, -1):
            for rr in range(bh):
                buf[c, rr] = p * (buf[c + 1, rr] - buf[c, rr])
        for rr in range(bh):
            dst_r = 4 + r0 + rr
            for c in range(nx):
                out[dst_r, 4 + c] = buf[c, rr]
        r0 += B
    return out


@njit(cache=True, fastmath=True)
def _sampler_weights_nb(x):
    """First of the four pixels around each position, and their B-spline weights."""
    n = x.size
    low = np.empty(n, dtype=np.int64)
    w = np.empty((n, 4), dtype=np.float64)
    inv6 = 1.0 / 6.0
    for i in range(n):
        fl = math.floor(x[i])
        t = x[i] - fl
        u = 1.0 - t
        low[i] = int(fl) - 1
        w[i, 0] = u * u * u * inv6
        w[i, 1] = ((3.0 * t - 6.0) * t * t + 4.0) * inv6
        w[i, 2] = ((3.0 * u - 6.0) * u * u + 4.0) * inv6
        w[i, 3] = t * t * t * inv6
    return low, w


@njit(cache=True, fastmath=True)
def _add_samples_nb(out, weight, coeff, r0, c0, wr, wc):
    """Add ``weight`` times the spline at each position to ``out``. ``coeff``
    has a border of four zeros, where positions off the stamp are read."""
    ny, nx = coeff.shape
    max_r = ny - 4
    max_c = nx - 4
    for i in range(out.size):
        wi = weight[i]
        if wi == 0.0:
            continue
        r = r0[i] + 4
        if r < 0:
            r = 0
        elif r > max_r:
            r = max_r
        c = c0[i] + 4
        if c < 0:
            c = 0
        elif c > max_c:
            c = max_c
        wc0, wc1, wc2, wc3 = wc[i, 0], wc[i, 1], wc[i, 2], wc[i, 3]
        total = (
            wr[i, 0] * (wc0 * coeff[r, c] + wc1 * coeff[r, c + 1] + wc2 * coeff[r, c + 2] + wc3 * coeff[r, c + 3])
            + wr[i, 1] * (wc0 * coeff[r + 1, c] + wc1 * coeff[r + 1, c + 1] + wc2 * coeff[r + 1, c + 2] + wc3 * coeff[r + 1, c + 3])
            + wr[i, 2] * (wc0 * coeff[r + 2, c] + wc1 * coeff[r + 2, c + 1] + wc2 * coeff[r + 2, c + 2] + wc3 * coeff[r + 2, c + 3])
            + wr[i, 3] * (wc0 * coeff[r + 3, c] + wc1 * coeff[r + 3, c + 1] + wc2 * coeff[r + 3, c + 2] + wc3 * coeff[r + 3, c + 3])
        )
        out[i] += wi * total


@njit(cache=True, fastmath=True)
def _add_three_samples_nb(out0, out1, out2, weight, c0_im, c1_im, c2_im, r0, c0, wr, wc):
    """Add ``weight`` times the spline of three float32 planes to ``out0..2`` in one pass."""
    ny, nx = c0_im.shape
    max_r = ny - 4
    max_c = nx - 4
    for i in range(out0.size):
        wi = weight[i]
        if wi == 0.0:
            continue
        r = r0[i] + 4
        if r < 0:
            r = 0
        elif r > max_r:
            r = max_r
        c = c0[i] + 4
        if c < 0:
            c = 0
        elif c > max_c:
            c = max_c
        wr0, wr1, wr2, wr3 = wr[i, 0], wr[i, 1], wr[i, 2], wr[i, 3]
        wc0, wc1, wc2, wc3 = wc[i, 0], wc[i, 1], wc[i, 2], wc[i, 3]
        t0 = (
            wr0 * (wc0 * c0_im[r, c] + wc1 * c0_im[r, c + 1] + wc2 * c0_im[r, c + 2] + wc3 * c0_im[r, c + 3])
            + wr1 * (wc0 * c0_im[r + 1, c] + wc1 * c0_im[r + 1, c + 1] + wc2 * c0_im[r + 1, c + 2] + wc3 * c0_im[r + 1, c + 3])
            + wr2 * (wc0 * c0_im[r + 2, c] + wc1 * c0_im[r + 2, c + 1] + wc2 * c0_im[r + 2, c + 2] + wc3 * c0_im[r + 2, c + 3])
            + wr3 * (wc0 * c0_im[r + 3, c] + wc1 * c0_im[r + 3, c + 1] + wc2 * c0_im[r + 3, c + 2] + wc3 * c0_im[r + 3, c + 3])
        )
        t1 = (
            wr0 * (wc0 * c1_im[r, c] + wc1 * c1_im[r, c + 1] + wc2 * c1_im[r, c + 2] + wc3 * c1_im[r, c + 3])
            + wr1 * (wc0 * c1_im[r + 1, c] + wc1 * c1_im[r + 1, c + 1] + wc2 * c1_im[r + 1, c + 2] + wc3 * c1_im[r + 1, c + 3])
            + wr2 * (wc0 * c1_im[r + 2, c] + wc1 * c1_im[r + 2, c + 1] + wc2 * c1_im[r + 2, c + 2] + wc3 * c1_im[r + 2, c + 3])
            + wr3 * (wc0 * c1_im[r + 3, c] + wc1 * c1_im[r + 3, c + 1] + wc2 * c1_im[r + 3, c + 2] + wc3 * c1_im[r + 3, c + 3])
        )
        t2 = (
            wr0 * (wc0 * c2_im[r, c] + wc1 * c2_im[r, c + 1] + wc2 * c2_im[r, c + 2] + wc3 * c2_im[r, c + 3])
            + wr1 * (wc0 * c2_im[r + 1, c] + wc1 * c2_im[r + 1, c + 1] + wc2 * c2_im[r + 1, c + 2] + wc3 * c2_im[r + 1, c + 3])
            + wr2 * (wc0 * c2_im[r + 2, c] + wc1 * c2_im[r + 2, c + 1] + wc2 * c2_im[r + 2, c + 2] + wc3 * c2_im[r + 2, c + 3])
            + wr3 * (wc0 * c2_im[r + 3, c] + wc1 * c2_im[r + 3, c + 1] + wc2 * c2_im[r + 3, c + 2] + wc3 * c2_im[r + 3, c + 3])
        )
        out0[i] += wi * t0
        out1[i] += wi * t1
        out2[i] += wi * t2


def _spline_coeff_2d(image):
    arr = np.asarray(image)
    if arr.dtype != np.float32:
        arr = np.asarray(arr, dtype=np.float64)
    return _spline_coeff_2d_nb(np.ascontiguousarray(arr))


class Sampler:
    """Cubic-spline samples of images at fixed ``(rows, cols)``, 0 off the stamp."""

    def __init__(self, rows, cols):
        self._shape = np.shape(rows)
        self._r0, self._wr = self._weights(rows)
        self._c0, self._wc = self._weights(cols)
        self._wr32 = self._wc32 = None

    @staticmethod
    def _weights(x):
        """First of the four pixels around each position, and their B-spline weights."""
        return _sampler_weights_nb(np.ascontiguousarray(np.ravel(x), dtype=np.float64))

    def add(self, out, weight, image):
        """Add ``weight`` times the samples of ``image`` to ``out``, all flat."""
        _add_samples_nb(
            out, weight, _spline_coeff_2d(image), self._r0, self._c0, self._wr, self._wc
        )

    def add_three(self, out0, out1, out2, weight, img0, img1, img2):
        """Add ``weight`` times the samples of three float32 images to ``out0..2``, all flat."""
        if self._wr32 is None:
            self._wr32 = self._wr.astype(np.float32)
            self._wc32 = self._wc.astype(np.float32)
        _add_three_samples_nb(
            out0, out1, out2, weight,
            _spline_coeff_2d(img0), _spline_coeff_2d(img1), _spline_coeff_2d(img2),
            self._r0, self._c0, self._wr32, self._wc32,
        )

    def __call__(self, image):
        out = np.zeros(self._r0.size)
        self.add(out, np.ones(out.size), image)
        return out.reshape(self._shape)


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
    """ShapePipe's two-filter rules on one coadd, via :func:`choice.choose`.

    Outlines from :func:`segment` on the outline-filtered coadd; existence from
    connected islands of at least ``MIN_AREA`` pixels of the existence-filtered
    coadd above ``NSIG_EXIST``.

    Returns
    -------
    labels : numpy.ndarray
        Detected footprints 1 to n, ``NO_ROW`` for footprints that do not
        exist (they stay neighbours of the others), 0 for sky.
    status : dict
        Per detected label: ``DET_OWN`` (1), ``DET_SHARED`` (2), ``DET_NEAR``
        (3) or ``DET_NEW`` (4).
    """
    seg = segment(filt_out, sig_out)
    islands, _ = ndimage.label(filt_ex > NSIG_EXIST * sig_ex, structure=_EIGHT)
    large = np.bincount(islands.ravel()) >= MIN_AREA
    large[0] = False
    labels, _, status = choice.choose(seg, np.zeros(seg.max()), large[islands], filt_ex)
    return labels, dict(enumerate(status.tolist(), start=1))


def rise(image, noise, rows, cols, inner, outer):
    """How far ``image`` at grid pixels ``(rows, cols)`` stands above the light
    around them, in units of ``noise`` there.

    That light is read from ``inner`` to ``outer`` pixels away. Two opposite
    points of the ring are averaged, which takes out a slope, and the median
    over all pairs leaves out neighbours. Pairs that reach off the image or
    onto pixels without noise, which no epoch shows, do not count.
    """
    h = int(np.ceil(outer))
    dy, dx = np.mgrid[0:h + 1, -h:h + 1]
    r = np.hypot(dy, dx)
    half = (r >= inner) & (r <= outer) & ((dy > 0) | (dx > 0))
    dy, dx = dy[half], dx[half]
    padded = np.pad(np.where(noise > 0, image, np.nan), h, constant_values=np.nan)
    y, x = np.asarray(rows)[:, None] + h, np.asarray(cols)[:, None] + h
    pairs = 0.5 * (padded[y + dy, x + dx] + padded[y - dy, x - dx])
    light = np.nan_to_num(np.nanmedian(pairs, axis=1))
    return (image[rows, cols] - light) / noise[rows, cols]


@njit(cache=True)
def _centre_nb(labels, lab, image, y0, y1, x0, x1):
    """Windowed centroid ``(row, col)`` of footprint ``lab`` inside ``[y0:y1, x0:x1]``."""
    cnt = 0
    for r in range(y0, y1):
        for c in range(x0, x1):
            if labels[r, c] == lab:
                cnt += 1
    if cnt == 0:
        return math.nan, math.nan
    yy = np.empty(cnt, dtype=np.float64)
    xx = np.empty(cnt, dtype=np.float64)
    pos = np.empty(cnt, dtype=np.float64)
    k = 0
    pos_sum = 0.0
    sy = sx = 0.0
    for r in range(y0, y1):
        for c in range(x0, x1):
            if labels[r, c] == lab:
                yy[k] = float(r)
                xx[k] = float(c)
                v = float(image[r, c])
                if v < 0.0:
                    v = 0.0
                pos[k] = v
                pos_sum += v
                sy += r
                sx += c
                k += 1
    if pos_sum <= 0.0:
        return sy / cnt, sx / cnt
    cy = cx = 0.0
    for it in range(4):
        total = wy = wx = 0.0
        if it == 0:
            for i in range(cnt):
                w = pos[i]
                total += w
                wy += w * yy[i]
                wx += w * xx[i]
        else:
            for i in range(cnt):
                dy = yy[i] - cy
                dx = xx[i] - cx
                w = pos[i] * math.exp(-0.125 * (dy * dy + dx * dx))
                total += w
                wy += w * yy[i]
                wx += w * xx[i]
        if total > 0.0:
            cy = wy / total
            cx = wx / total
    return cy, cx


def centres(labels, image, ids):
    """Windowed centroids ``(row, col)`` of the footprints ``ids``."""
    boxes = ndimage.find_objects(np.maximum(labels, 0))
    return np.array([
        _centre_nb(labels, i, image, ys.start, ys.stop, xs.start, xs.stop)
        for i, (ys, xs) in ((i, boxes[i - 1]) for i in ids)
    ])


def centre(labels, lab, image):
    """Windowed centroid ``(row, col)`` of footprint ``lab`` on ``image``."""
    return _centre_nb(
        labels, lab, image, 0, labels.shape[0], 0, labels.shape[1]
    )


@njit(cache=True)
def _edt2_sq_nb(src, out, v, z):
    """Exact 2D squared Euclidean distance transform to True pixels in ``src``."""
    ny, nx = src.shape
    inf = np.int64(2) * (np.int64(ny) * ny + np.int64(nx) * nx) + 1
    # Pass 1: exact vertical squared distance per column.
    for c in range(nx):
        d = inf
        for r in range(ny):
            if src[r, c]:
                d = 0
            elif d < inf:
                d += 1
            out[r, c] = d
        d = inf
        for r in range(ny - 1, -1, -1):
            if src[r, c]:
                d = 0
            elif d < inf:
                d += 1
            cur = out[r, c]
            if d < cur:
                cur = d
            out[r, c] = cur * cur if cur < inf else inf
    # Pass 2: 1D Felzenszwalb-Huttenlocher lower envelope along each row.
    row_in = np.empty(nx, dtype=np.int64)
    for r in range(ny):
        first = -1
        for c in range(nx):
            fv = out[r, c]
            row_in[c] = fv
            if first < 0 and fv < inf:
                first = c
        if first < 0:
            continue
        k = 0
        v[0] = first
        z[0] = -1.0e20
        z[1] = 1.0e20
        for q in range(first + 1, nx):
            fq = row_in[q]
            if fq >= inf:
                continue
            qq = fq + q * q
            while True:
                p = v[k]
                s = (qq - (row_in[p] + p * p)) / (2.0 * (q - p))
                if s <= z[k]:
                    k -= 1
                else:
                    break
            k += 1
            v[k] = q
            z[k] = s
            z[k + 1] = 1.0e20
        k = 0
        for q in range(nx):
            while z[k + 1] < q:
                k += 1
            p = v[k]
            dq = q - p
            out[r, q] = dq * dq + row_in[p]


@njit(cache=True)
def _neighbour_mask_nb(labels, lab):
    """Exact UberSeg partition via integer squared-Euclidean distance transforms."""
    ny, nx = labels.shape
    raw_other = np.empty((ny, nx), dtype=np.bool_)
    any_other = False
    for r in range(ny):
        for c in range(nx):
            v = labels[r, c]
            is_o = (v != 0) and (v != lab)
            raw_other[r, c] = is_o
            if is_o:
                any_other = True
    out = np.zeros((ny, nx), dtype=np.bool_)
    if not any_other:
        return out
    other = np.empty((ny, nx), dtype=np.bool_)
    own = np.empty((ny, nx), dtype=np.bool_)
    any_own = False
    for r in range(ny):
        for c in range(nx):
            d = raw_other[r, c]
            if not d:
                if (r > 0 and raw_other[r - 1, c]) or (r + 1 < ny and raw_other[r + 1, c]) or (c > 0 and raw_other[r, c - 1]) or (c + 1 < nx and raw_other[r, c + 1]):
                    d = True
            other[r, c] = d
            is_own = (labels[r, c] == lab) and not d
            own[r, c] = is_own
            if is_own:
                any_own = True
    if not any_own:
        return other
    d_other = np.empty((ny, nx), dtype=np.int64)
    d_own = np.empty((ny, nx), dtype=np.int64)
    v = np.empty(nx, dtype=np.int64)
    z = np.empty(nx + 1, dtype=np.float64)
    _edt2_sq_nb(other, d_other, v, z)
    _edt2_sq_nb(own, d_own, v, z)
    for r in range(ny):
        for c in range(nx):
            out[r, c] = other[r, c] or (d_other[r, c] < d_own[r, c])
    return out


def neighbour_mask(labels, lab):
    """UberSeg partition: every other footprint, dilated once, and the pixels nearer to them."""
    return _neighbour_mask_nb(labels, lab)


# --------------------------------------------------------------------------- #
# One patch
# --------------------------------------------------------------------------- #

@njit(cache=True, inline="always", fastmath=True)
def _bilinear_nearest_nb(arr, r, c, ny, nx):
    """Bilinear sample matching ``scipy.ndimage.map_coordinates(arr, (r, c), order=1, mode='nearest')``."""
    rc = 0.0 if r < 0.0 else (float(ny - 1) if r > ny - 1 else r)
    cc = 0.0 if c < 0.0 else (float(nx - 1) if c > nx - 1 else c)
    if ny == 1:
        ir = 0
        ir1 = 0
        fr = 0.0
    else:
        ir = int(math.floor(rc))
        if ir >= ny - 1:
            ir = ny - 2
            fr = 1.0
        else:
            fr = rc - ir
        ir1 = ir + 1
    if nx == 1:
        ic = 0
        ic1 = 0
        fc = 0.0
    else:
        ic = int(math.floor(cc))
        if ic >= nx - 1:
            ic = nx - 2
            fc = 1.0
        else:
            fc = cc - ic
        ic1 = ic + 1
    v0 = arr[ir, ic] * (1.0 - fc) + arr[ir, ic1] * fc
    v1 = arr[ir1, ic] * (1.0 - fc) + arr[ir1, ic1] * fc
    return v0 * (1.0 - fr) + v1 * fr


@njit(cache=True, inline="always", fastmath=True)
def _spline_eval_pt_nb(coeff, r, c, max_r, max_c):
    """Cubic B-spline sample at ``(r, c)`` from 4-zero-bordered ``coeff``."""
    rl = math.floor(r)
    tr = r - rl
    ur = 1.0 - tr
    cl = math.floor(c)
    tc = c - cl
    uc = 1.0 - tc
    sr = int(rl) + 3
    if sr < 0:
        sr = 0
    elif sr > max_r:
        sr = max_r
    sc = int(cl) + 3
    if sc < 0:
        sc = 0
    elif sc > max_c:
        sc = max_c
    inv6 = 1.0 / 6.0
    wr0 = ur * ur * ur * inv6
    wr1 = ((3.0 * tr - 6.0) * tr * tr + 4.0) * inv6
    wr2 = ((3.0 * ur - 6.0) * ur * ur + 4.0) * inv6
    wr3 = tr * tr * tr * inv6
    wc0 = uc * uc * uc * inv6
    wc1 = ((3.0 * tc - 6.0) * tc * tc + 4.0) * inv6
    wc2 = ((3.0 * uc - 6.0) * uc * uc + 4.0) * inv6
    wc3 = tc * tc * tc * inv6
    return (
        wr0 * (wc0 * coeff[sr, sc] + wc1 * coeff[sr, sc + 1] + wc2 * coeff[sr, sc + 2] + wc3 * coeff[sr, sc + 3])
        + wr1 * (wc0 * coeff[sr + 1, sc] + wc1 * coeff[sr + 1, sc + 1] + wc2 * coeff[sr + 1, sc + 2] + wc3 * coeff[sr + 1, sc + 3])
        + wr2 * (wc0 * coeff[sr + 2, sc] + wc1 * coeff[sr + 2, sc + 1] + wc2 * coeff[sr + 2, sc + 2] + wc3 * coeff[sr + 2, sc + 3])
        + wr3 * (wc0 * coeff[sr + 3, sc] + wc1 * coeff[sr + 3, sc + 1] + wc2 * coeff[sr + 3, sc + 2] + wc3 * coeff[sr + 3, sc + 3])
    )


@njit(cache=True, fastmath=True)
def _eval_seen_pts_nb(rows, cols, has_share, share_coeff, has_away, away, defect_share, missing_reach):
    """Evaluate :func:`sees` at flat arrays ``(rows, cols)``."""
    n = rows.size
    out = np.ones(n, dtype=np.bool_)
    max_r = share_coeff.shape[0] - 4
    max_c = share_coeff.shape[1] - 4
    ny, nx = away.shape
    for i in range(n):
        r = rows[i]
        c = cols[i]
        if has_away and _bilinear_nearest_nb(away, r, c, ny, nx) <= missing_reach:
            out[i] = False
            continue
        if has_share and _spline_eval_pt_nb(share_coeff, r, c, max_r, max_c) >= defect_share:
            out[i] = False
    return out


@njit(cache=True, fastmath=True)
def _eval_wmap_epoch_nb(
    wmap_te, weight_e, n, r0, dr_di, dr_dj, c0, dc_di, dc_dj,
    has_share, share_coeff, has_away, away, defect_share, missing_reach,
):
    """Fill one epoch's weight map on the sky grid directly from its affine WCS."""
    hi = n - 0.5
    max_r = share_coeff.shape[0] - 4
    max_c = share_coeff.shape[1] - 4
    ny, nx = away.shape
    for i in range(n):
        ri = r0 + dr_di * i
        ci = c0 + dc_di * i
        for j in range(n):
            r = ri + dr_dj * j
            c = ci + dc_dj * j
            if r < -0.5 or r > hi or c < -0.5 or c > hi:
                wmap_te[i, j] = 0.0
                continue
            if has_away and _bilinear_nearest_nb(away, r, c, ny, nx) <= missing_reach:
                wmap_te[i, j] = 0.0
                continue
            if has_share and _spline_eval_pt_nb(share_coeff, r, c, max_r, max_c) >= defect_share:
                wmap_te[i, j] = 0.0
                continue
            wmap_te[i, j] = weight_e


@njit(cache=True, fastmath=True)
def _normalize_wmap_and_sig_nb(wmap, var_out, var_ex):
    """Renormalize ``wmap`` over epochs in place and compute ``(sig_out, sig_ex)``."""
    nt, ne, ny, nx = wmap.shape
    sig_out = np.empty((nt, ny, nx), dtype=np.float64)
    sig_ex = np.empty((nt, ny, nx), dtype=np.float64)
    for t in range(nt):
        for i in range(ny):
            for j in range(nx):
                wsum = 0.0
                for e in range(ne):
                    wsum += wmap[t, e, i, j]
                inv = 1.0 / (wsum if wsum > 1e-300 else 1e-300)
                vo = 0.0
                ve = 0.0
                for e in range(ne):
                    w = wmap[t, e, i, j] * inv
                    wmap[t, e, i, j] = w
                    w2 = w * w
                    vo += var_out[e] * w2
                    ve += var_ex[e] * w2
                sig_out[t, i, j] = math.sqrt(vo)
                sig_ex[t, i, j] = math.sqrt(ve)
    return sig_out, sig_ex


_EMPTY_2D = np.zeros((1, 1), dtype=np.float64)


def _sees_maps(epoch, bmask, sigma, k_point=None):
    """Precompute ``(share_coeff, away)`` for :func:`sees` and :class:`Coadder`."""
    interpolated, missing = bmask == INTERPOLATED, bmask == MISSING
    share_coeff = away = None
    if interpolated.any():
        k = [k_point] if k_point is not None else gauss_kernels(len(interpolated), epoch, [sigma])
        share, = gauss_filter(interpolated.astype(float), k)
        share_coeff = _spline_coeff_2d(share)
    if missing.any():
        away = ndimage.distance_transform_edt(~missing)
        away *= np.sqrt(abs(np.linalg.det(epoch.jmat)))
    return share_coeff, away


def sees(epoch, bmask, sigma):
    """Where an epoch shows the sky: a function of pixel positions ``(rows, cols)``.

    A place is seen where the epoch's interpolated pixels supply less than
    ``DEFECT_SHARE`` of the light of a Gaussian of ``sigma`` [arcsec], and its
    missing light is farther than ``MISSING_LIGHT_REACH``. Both read the
    defects alone, not the galaxy.
    """
    share_coeff, away = _sees_maps(epoch, bmask, sigma)
    has_share = share_coeff is not None
    has_away = away is not None
    sc = share_coeff if has_share else _EMPTY_2D
    aw = away if has_away else _EMPTY_2D

    def seen(rows, cols):
        shape = np.shape(rows)
        if not has_share and not has_away:
            return np.ones(shape, dtype=bool)
        r = np.ascontiguousarray(np.ravel(rows), dtype=np.float64)
        c = np.ascontiguousarray(np.ravel(cols), dtype=np.float64)
        return _eval_seen_pts_nb(
            r, c, has_share, sc, has_away, aw, DEFECT_SHARE, MISSING_LIGHT_REACH
        ).reshape(shape)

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
    n_hsc : int, optional
        How many Subaru coadds end the list of epochs.

    Attributes
    ----------
    n_r : int
        The number of r epochs, which come first.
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
                 shape, bmasks, n_hsc=0):
        self.epochs = epochs
        self.n_r = len(epochs) - n_hsc
        self.n_dropped = 0
        n = shape[0]
        scale = float(np.mean([np.sqrt(abs(np.linalg.det(e.jmat))) for e in epochs]))
        self.grid = grid = Grid(n, scale)
        pixel_var = np.asarray(pixel_var, dtype=float)
        a = 1.0 / (pixel_var * np.asarray(nvf, dtype=float))
        self.weights = a / a.sum()
        self.sigma_out = OUTLINE_FWHM_PX * FWHM_TO_SIGMA * scale
        self.sigma_ex = float(np.dot(self.weights, sigma_reconv))
        # The reconvolution PSF differs between epochs. These filters bring
        # every r epoch to one PSF, on which a constant source has one flux.
        sr2 = np.asarray(sigma_reconv[:self.n_r], dtype=float) ** 2
        self.sigma_same = np.sqrt(self.sigma_ex ** 2 + sr2.max() - sr2)
        self.var_same = pixel_var[:self.n_r] * [
            noise_at(t, s) for t, s in zip(noise_tables, self.sigma_same)
        ]

        # A point source on the filtered image: reconvolution PSF and
        # existence filter, both of sigma_ex.
        point = np.sqrt(2.0) * self.sigma_ex
        self._sample = [Sampler(*grid.coords_in(e)) for e in epochs]
        self._kernels = []
        self._kernels_same = [
            gauss_kernels(n, e, [s]) for e, s in zip(epochs, self.sigma_same)
        ]
        seen_maps = []
        for e, b in zip(epochs, bmasks):
            k2 = _gauss_k2(n, e)
            self._kernels.append([
                np.exp(-0.5 * self.sigma_out * self.sigma_out * k2).astype(np.float32),
                np.exp(-0.5 * self.sigma_ex * self.sigma_ex * k2).astype(np.float32),
            ])
            k_pt = (
                np.exp(-0.5 * point * point * k2).astype(np.float32)
                if np.any(b == INTERPOLATED) else None
            )
            seen_maps.append(_sees_maps(e, b, point, k_point=k_pt))

        # Evaluate each epoch's visibility across all five metacalibrated images
        # directly on the affine sky grid, then normalize weights and compute
        # sig_out/sig_ex in one pass.
        self.wmap = np.empty((5, len(epochs), n, n), dtype=np.float64)
        c_grid = grid.c
        for t, unshear in enumerate(np.linalg.inv(shear_matrices())):
            for e, (epoch, (share_coeff, away)) in enumerate(zip(epochs, seen_maps)):
                m = epoch.jinv @ unshear * scale
                r0 = epoch.cen[0] - (m[1, 0] + m[1, 1]) * c_grid
                c0 = epoch.cen[1] - (m[0, 0] + m[0, 1]) * c_grid
                has_share = share_coeff is not None
                has_away = away is not None
                _eval_wmap_epoch_nb(
                    self.wmap[t, e], float(self.weights[e]), n,
                    float(r0), float(m[1, 1]), float(m[1, 0]),
                    float(c0), float(m[0, 1]), float(m[0, 0]),
                    has_share, share_coeff if has_share else _EMPTY_2D,
                    has_away, away if has_away else _EMPTY_2D,
                    DEFECT_SHARE, MISSING_LIGHT_REACH,
                )
        var_out = np.asarray(
            pixel_var * [noise_at(t, self.sigma_out) for t in noise_tables],
            dtype=np.float64,
        )
        var_ex = np.asarray(
            pixel_var * [noise_at(t, self.sigma_ex) for t in noise_tables],
            dtype=np.float64,
        )
        self.sig_out, self.sig_ex = _normalize_wmap_and_sig_nb(
            self.wmap, var_out, var_ex
        )

    def _coadds_and_ffts(self, images, t):
        """Build the three coadds and return each epoch's padded ``rfft2``."""
        n = self.grid.n
        m = self._kernels[0][0].shape[0]
        out = np.zeros((3, n * n))
        ffts = []
        for img, kernels, sample, w in zip(images, self._kernels, self._sample, self.wmap[t]):
            img32 = img if img.dtype == np.float32 else img.astype(np.float32)
            image_k = fft.rfft2(img32, s=(m, m))
            ffts.append(image_k)
            p_out = fft.irfft2(image_k * kernels[0], s=(m, m))[:n, :n]
            p_ex = fft.irfft2(image_k * kernels[1], s=(m, m))[:n, :n]
            sample.add_three(out[0], out[1], out[2], w.ravel(), p_out, p_ex, img32)
        return out.reshape(3, n, n), ffts

    def coadds(self, images, t):
        """Weighted coadds on the grid of image ``t``'s epochs: filtered for
        outlines, filtered for existence, and unfiltered."""
        coadds, _ = self._coadds_and_ffts(images, t)
        return coadds

    def disagree(self, images, t, rows, cols, _ffts=None):
        """Whether image ``t``'s r epochs disagree about the flux at grid pixels ``(rows, cols)``.

        Each epoch's flux is read from its image at one PSF
        (``sigma_same``). Their scatter about the inverse-variance mean is a
        chi-square of one less than the number of epochs seen there, so a
        detection on a single epoch, or on none, passes. A Subaru coadd is
        another band, in which a source has another flux.
        """
        n = self.grid.n
        m = self._kernels_same[0][0].shape[0]
        at = self.grid.sky(rows, cols)
        flux_list = []
        for e in range(self.n_r):
            img, ep, k = images[e], self.epochs[e], self._kernels_same[e]
            if _ffts is not None and img.dtype == np.float32:
                filt = fft.irfft2(_ffts[e] * k[0], s=(m, m))[:n, :n]
            else:
                filt = gauss_filter(img, k)[0]
            flux_list.append(Sampler(*ep.pixel(*at))(filt))
        flux = np.array(flux_list)
        seen = self.wmap[t][:self.n_r, rows, cols] > 0
        var = self.var_same[:, None]
        ivar = (seen / var).sum(axis=0)
        mean = (seen * flux / var).sum(axis=0) / np.where(ivar > 0, ivar, 1.0)
        chi2 = (
            seen * (flux - mean) ** 2 / (var + (FLUX_TOL * mean) ** 2)
        ).sum(axis=0)
        dof = seen.sum(axis=0) - 1
        return chdtrc(np.maximum(dof, 1), chi2) < AGREE_P

    def decisions(self, images, t):
        """Footprints of metacalibrated image ``t``: :func:`decide` on its coadds,
        less those whose peak touches sky that no epoch shows, as the object may
        peak beyond it, those whose epochs :meth:`disagree` at the peak, and those
        that do not :func:`rise` ``NSIG_RISE`` above the light around their centre.

        Returns
        -------
        labels, status
            As :func:`decide`.
        nu : numpy.ndarray
            The existence-filtered coadd in units of its noise.
        image : numpy.ndarray
            The unfiltered coadd.
        """
        (f_out, f_ex, image), ffts = self._coadds_and_ffts(images, t)
        sig_ex = self.sig_ex[t]
        labels, status = decide(f_out, self.sig_out[t], f_ex, sig_ex)
        nu = f_ex / np.where(sig_ex > 0, sig_ex, np.inf)
        if status:
            found = list(status)
            peaks = np.array(ndimage.maximum_position(nu, labels, found))
            w_t = self.wmap[t]
            n = self.grid.n
            unseen_pk = np.array([
                bool(np.any(
                    w_t[:, max(0, r - 1):min(n, r + 2), max(0, c - 1):min(n, c + 2)].sum(axis=0) == 0
                ))
                for r, c in peaks
            ], dtype=bool)
            middle = np.clip(np.rint(centres(labels, image, found)).astype(int), 0, n - 1)
            point = np.sqrt(2.0) * self.sigma_ex / self.grid.scale
            drop = (
                unseen_pk
                | (rise(f_ex, sig_ex, *middle.T, *(r * point for r in RING)) < NSIG_RISE)
                | self.disagree(images, t, *peaks.T, _ffts=ffts)
            )
            self.n_dropped += int(drop.sum())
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


def coadder_from_arrays(
    jac, offset, weight, bmasks, nvf, tables, sigma_reconv, n_hsc=0,
):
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
    n_hsc
        How many Subaru coadds end the list of epochs.
    """
    shape = weight.shape[1:]
    epochs = stamp_epochs(jac, offset, shape)
    pixel_var = [1.0 / np.median(w[w > 0]) for w in weight]
    return Coadder(
        epochs, pixel_var, nvf, tables, sigma_reconv, shape, bmasks, n_hsc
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
    of the r epochs whose light the coadd holds at the centre).
    """


def patch_rows(coadder, ims, owns):
    """The rows of a patch's five images.

    What no r epoch shows is no row, but stays a neighbour of the others.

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
        if not status:
            continue
        areas = np.bincount(np.maximum(labels, 0).ravel())
        at = centres(labels, img, status)
        sky = np.column_stack(grid.sky(*at.T)) @ unshear.T
        for lab, c, uv, mine in zip(status, at, sky, owns(sky)):
            if not mine:
                continue
            iy, ix = np.clip(np.rint(c).astype(int), 0, grid.n - 1)
            epochs = np.flatnonzero(coadder.wmap[t, :coadder.n_r, iy, ix] > 0)
            if len(epochs) == 0:
                coadder.n_dropped += 1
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


@njit(cache=True)
def _row_mask_nb(out_e, row_mask, j00, j01, j10, j11, cen0, cen1, ru, rv, inv_scale, frac0, frac1, mask_half):
    """Map a row's common-grid neighbour mask onto one epoch's stamp."""
    ny, nx = out_e.shape
    max_idx = 2 * mask_half
    for r in range(ny):
        dr = r - cen0
        ur = j01 * dr - ru
        vr = j11 * dr - rv
        for c in range(nx):
            dc = c - cen1
            u = j00 * dc + ur
            v = j10 * dc + vr
            ii = int(round(v * inv_scale + frac0)) + mask_half
            if ii < 0:
                ii = 0
            elif ii > max_idx:
                ii = max_idx
            jj = int(round(u * inv_scale + frac1)) + mask_half
            if jj < 0:
                jj = 0
            elif jj > max_idx:
                jj = max_idx
            out_e[r, c] = row_mask[ii, jj]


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
    row_mask = row["mask"]
    inv_scale = 1.0 / float(row["scale"])
    frac0, frac1 = float(row["frac"][0]), float(row["frac"][1])
    row_epochs = row["epochs"]
    for e, (ep, name) in enumerate(zip(epochs, names)):
        if name not in row_epochs:
            continue
        jm = ep.jmat
        _row_mask_nb(
            masks[e], row_mask,
            float(jm[0, 0]), float(jm[0, 1]), float(jm[1, 0]), float(jm[1, 1]),
            float(ep.cen[0]), float(ep.cen[1]),
            ru, rv, inv_scale, frac0, frac1, MASK_HALF,
        )
    return masks, origins


class HscEpoch(NamedTuple):
    """What decides whether a row is fitted on a Subaru coadd's stamp: its band,
    the mask of its defects, its reconvolution sigma [arcsec], the pixels where
    the coadd's PSF model is wrong, and the offset ``(row, col)`` of its PSF."""

    band: str
    bmask: np.ndarray
    sigma: float
    psf_wrong: np.ndarray
    psf_offset: np.ndarray


def hsc_epochs(hsc_obs, sigma, psf_offset):
    """The :class:`HscEpoch` of each ``(band, observation)`` of ``hsc_obs``, whose
    stamps end the lists ``sigma`` and ``psf_offset``."""
    n = len(sigma) - len(hsc_obs)
    return [
        HscEpoch(band, defect_masks([obs])[0], s, obs.meta["psf_wrong"], offset)
        for (band, obs), s, offset in zip(hsc_obs, sigma[n:], psf_offset[n:])
    ]


def row_takes(row, r_names, epoch, hsc):
    """Whether a detected row is fitted jointly with a Subaru stamp.

    It is when it has at least one r epoch, the stamp shows its unsheared
    centre (not hidden by defects), and the coadd's PSF is right there.
    ``epoch`` is in the metacalibrated stamp's frame, shifted by
    ``-hsc.psf_offset`` relative to the input stamp where ``hsc.bmask`` and
    ``hsc.psf_wrong`` live, so both checks add the offset back.
    """
    raw = Epoch(epoch.jmat, tuple(np.add(epoch.cen, hsc.psf_offset)))
    return (
        not row["epochs"].isdisjoint(r_names)
        and visible(row, raw, hsc.bmask, hsc.sigma)
        and not psf_wrong_at(
            hsc.psf_wrong, *raw.pixel(*row["unshear"] @ (row["u"], row["v"])),
        )
    )


def prepare_row_for_stamp(row, epochs, r_names, shape, hsc=()):
    """Decide which Subaru bands ``row`` takes and build its masks and origins.

    Shared by the numba and JAX engines. ``epochs`` holds the r epochs, named
    in ``r_names``, and then one for each :class:`HscEpoch` of ``hsc``.

    Returns
    -------
    bands : list of str
        The Subaru bands of this row's fit.
    use : numpy.ndarray of int
        The epochs of its fit.
    masks : numpy.ndarray
        ``(len(use), N, N)`` bool mask from :func:`row_on_stamp`.
    origins : numpy.ndarray
        ``(len(use), 2)`` row centres ``(row, col)`` on those epochs.
    """
    n_r = len(epochs) - len(hsc)
    taken = [
        k for k, h in enumerate(hsc) if row_takes(row, r_names, epochs[n_r + k], h)
    ]
    bands = [hsc[k].band for k in taken]
    use = np.array([*range(n_r), *(n_r + k for k in taken)])
    masks, origins = row_on_stamp(
        dict(row, epochs=row["epochs"] | set(bands)),
        [epochs[e] for e in use], [*r_names, *bands], shape,
    )
    return bands, use, masks, origins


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
