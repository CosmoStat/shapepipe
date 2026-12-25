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
   (``detection_package.choice``) with round filters:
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

import numpy as np
from numba import njit
from scipy import fft, ndimage
from scipy.special import chdtrc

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

# Two-filter rules of ``detection_package.choice``.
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


def gauss_kernels(n, epoch, sigmas):
    """Fourier transforms of Gaussians of each of ``sigmas`` [arcsec], round on
    the sky, for :func:`gauss_filter` of an ``n``-pixel stamp of ``epoch``.

    The kernel is ``exp(-sigma^2 |k_sky|^2 / 2)``, as :func:`filtered_noise` assumes.
    """
    m = fft.next_fast_len(n + FILTER_PAD, real=True)
    kxg, kyg = np.meshgrid(2.0 * np.pi * fft.rfftfreq(m), 2.0 * np.pi * fft.fftfreq(m))
    jt = epoch.jinv.T
    ksx = jt[0, 0] * kxg + jt[0, 1] * kyg
    ksy = jt[1, 0] * kxg + jt[1, 1] * kyg
    k2 = ksx * ksx + ksy * ksy
    return [np.exp(-0.5 * s * s * k2).astype(np.float32) for s in sigmas]


def gauss_filter(image, kernels):
    """``image`` convolved with each of :func:`gauss_kernels`, in its own precision."""
    n, m = image.shape[0], kernels[0].shape[0]
    image_k = fft.rfft2(image, s=(m, m))
    return [fft.irfft2(image_k * k, s=(m, m))[:n, :n] for k in kernels]


@njit(cache=True, fastmath=True)
def _spline_filter1d_nb(x):
    """Cubic B-spline coefficients of ``x`` along its first axis, as
    ``scipy.ndimage.spline_filter1d``."""
    ny, nx = x.shape
    p = math.sqrt(3.0) - 2.0
    out = np.zeros_like(x)
    for r in range(min(ny, 28)):
        for c in range(nx):
            out[0, c] += 6.0 * p ** r * x[r, c]
    for r in range(1, ny):
        for c in range(nx):
            out[r, c] = 6.0 * x[r, c] + p * out[r - 1, c]
    for c in range(nx):
        out[-1, c] = p / (p * p - 1.0) * (out[-1, c] + p * out[-2, c])
    for r in range(ny - 2, -1, -1):
        for c in range(nx):
            out[r, c] = p * (out[r + 1, c] - out[r, c])
    return out


@njit(cache=True, fastmath=True)
def _add_samples_nb(out, weight, coeff, r0, c0, wr, wc):
    """Add ``weight`` times the spline at each position to ``out``. ``coeff``
    has a border of four zeros, where positions off the stamp are read."""
    ny, nx = coeff.shape
    for i in range(out.size):
        if weight[i] == 0.0:
            continue
        r = min(max(r0[i] + 4, 0), ny - 4)
        c = min(max(c0[i] + 4, 0), nx - 4)
        total = 0.0
        for a in range(4):
            row = 0.0
            for b in range(4):
                row += wc[i, b] * coeff[r + a, c + b]
            total += wr[i, a] * row
        out[i] += weight[i] * total


class Sampler:
    """Cubic-spline samples of images at fixed ``(rows, cols)``, 0 off the stamp."""

    def __init__(self, rows, cols):
        self._shape = np.shape(rows)
        self._r0, self._wr = self._weights(rows)
        self._c0, self._wc = self._weights(cols)

    @staticmethod
    def _weights(x):
        """First of the four pixels around each position, and their B-spline weights."""
        x = np.ravel(x).astype(float)
        low = np.floor(x)
        t = x - low
        u = 1 - t
        w = [u * u * u, (3 * t - 6) * t * t + 4, (3 * u - 6) * u * u + 4, t * t * t]
        return low.astype(np.int64) - 1, np.stack(w, axis=-1) / 6.0

    def add(self, out, weight, image):
        """Add ``weight`` times the samples of ``image`` to ``out``, all flat."""
        coeff = _spline_filter1d_nb(_spline_filter1d_nb(np.ascontiguousarray(image)).T)
        _add_samples_nb(
            out, weight, np.pad(coeff.T, 4), self._r0, self._c0, self._wr, self._wc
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
    next_id = int(seg.max()) + 1
    for k, box in enumerate(ndimage.find_objects(isl), start=1):
        yy, xx = np.nonzero(isl[box] == k)
        yy, xx = yy + box[0].start, xx + box[1].start
        if (seg[yy, xx] > 0).any():
            continue
        if has_fp:
            j = int(np.argmin(dist[yy, xx]))
            at = yy[j], xx[j]
            if dist[at] < ISLAND_SEP:
                status.setdefault(int(seg[iy[at], ix[at]]), 3)
                continue
        j = int(np.argmax(filt_ex[yy, xx]))
        rows, cols = np.ogrid[:n, :n]
        disc = (rows - yy[j]) ** 2 + (cols - xx[j]) ** 2 <= DISC_RADIUS ** 2
        out[disc & (out == 0)] = next_id
        status[next_id] = 4
        next_id += 1
    ids = np.arange(next_id)
    gone = [lab for lab in range(1, int(seg.max()) + 1) if lab not in status]
    ids[gone] = -ids[gone]
    return ids[out], status


def centre(labels, lab, image):
    """Windowed centroid ``(row, col)`` of footprint ``lab`` on ``image``."""
    yy, xx = np.nonzero(labels == lab)
    pos = np.maximum(image[yy, xx], 0.0)
    if pos.sum() <= 0.0:
        return float(yy.mean()), float(xx.mean())
    weight = pos
    for _ in range(4):
        total = weight.sum()
        if total > 0.0:
            cy, cx = float(weight @ yy / total), float(weight @ xx / total)
        weight = pos * np.exp(-0.5 * ((yy - cy) ** 2 + (xx - cx) ** 2) / 4.0)
    return cy, cx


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
        share, = gauss_filter(
            interpolated.astype(float), gauss_kernels(len(interpolated), epoch, [sigma])
        )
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
        self._kernels = [
            gauss_kernels(n, e, (self.sigma_out, self.sigma_ex)) for e in epochs
        ]
        # A point source on the filtered image: reconvolution PSF and
        # existence filter, both of sigma_ex.
        point = np.sqrt(2.0) * self.sigma_ex
        shows = [sees(e, b, point) for e, b in zip(epochs, bmasks)]
        # The weights are renormalised so the coadd is an average.
        self.wmap = np.zeros((5, len(epochs), n, n))
        for wmap, unshear in zip(self.wmap, np.linalg.inv(shear_matrices())):
            u, v = np.tensordot(unshear, (grid.u, grid.v), axes=1)
            for e, epoch in enumerate(epochs):
                r, c = epoch.pixel(u, v)
                seen = (r >= -0.5) & (r <= n - 0.5) & (c >= -0.5) & (c <= n - 0.5)
                wmap[e] = self.weights[e] * (seen & shows[e](r, c))
            wmap /= np.maximum(wmap.sum(axis=0), 1e-300)
        self.sig_out, self.sig_ex = (
            np.sqrt(np.einsum(
                "e,teij->tij", pixel_var * [noise_at(t, s) for t in noise_tables],
                self.wmap ** 2,
            ))
            for s in (self.sigma_out, self.sigma_ex)
        )
        # The reconvolution PSF differs between epochs. These filters bring
        # every epoch to one PSF, on which a constant source has one flux.
        sr2 = np.asarray(sigma_reconv, dtype=float) ** 2
        self.sigma_same = np.sqrt(self.sigma_ex ** 2 + sr2.max() - sr2)
        self._kernels_same = [
            gauss_kernels(n, e, [s]) for e, s in zip(epochs, self.sigma_same)
        ]
        self.var_same = pixel_var * [
            noise_at(t, s) for t, s in zip(noise_tables, self.sigma_same)
        ]

    def coadds(self, images, t):
        """Weighted coadds on the grid of image ``t``'s epochs: filtered for
        outlines, filtered for existence, and unfiltered."""
        out = np.zeros((3, self.grid.n ** 2))
        for img, kernels, sample, w in zip(images, self._kernels, self._sample, self.wmap[t]):
            img = img.astype(np.float32)
            for total, plane in zip(out, (*gauss_filter(img, kernels), img)):
                sample.add(total, w.ravel(), plane)
        return out.reshape(3, self.grid.n, self.grid.n)

    def disagree(self, images, t, rows, cols):
        """Whether image ``t``'s epochs disagree about the flux at grid pixels ``(rows, cols)``.

        Each epoch's flux is read from its image at one PSF
        (``sigma_same``). Their scatter about the inverse-variance mean is a
        chi-square of one less than the number of epochs seen there, so a
        detection on a single epoch passes.
        """
        at = self.grid.sky(rows, cols)
        flux = np.array([
            Sampler(*ep.pixel(*at))(gauss_filter(img, k)[0])
            for img, ep, k in zip(images, self.epochs, self._kernels_same)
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
    origins = np.array([ep.pixel(row["u"], row["v"]) for ep in epochs])
    masks = np.ones((len(epochs),) + shape, dtype=bool)
    r, c = np.indices(shape, dtype=float)
    for e, (ep, name) in enumerate(zip(epochs, names)):
        if name not in row["epochs"]:
            continue
        u, v = ep.sky(r, c)
        i = np.rint((v - row["v"]) / row["scale"] + row["frac"][0]).astype(int)
        j = np.rint((u - row["u"]) / row["scale"] + row["frac"][1]).astype(int)
        masks[e] = row["mask"][
            np.clip(i + MASK_HALF, 0, 2 * MASK_HALF),
            np.clip(j + MASK_HALF, 0, 2 * MASK_HALF),
        ]
    return masks, origins


def row_takes_z(row, r_names, z_epoch, z_bmask, z_sigma, z_psf_wrong):
    """Whether a detected row is fitted jointly with the HSC z stamp.

    A row takes z when it has at least one r epoch, the z stamp shows its
    unsheared centre (not hidden by z defects), and the z coadd PSF is right
    there.
    """
    return (
        not row["epochs"].isdisjoint(r_names)
        and visible(row, z_epoch, z_bmask, z_sigma)
        and not psf_wrong_at(
            z_psf_wrong,
            *z_epoch.pixel(*row["unshear"] @ (row["u"], row["v"])),
        )
    )


def prepare_row_for_stamp(
    row, epochs, r_names, shape, z_bmask=None, z_sigma=None, z_psf_wrong=None,
):
    """Decide whether ``row`` takes z and build its neighbour masks and origins.

    Shared by the numba and JAX engines so the z-selection rule and stamp
    masking exist once. When ``z_bmask`` is given, ``epochs[-1]`` is the z
    epoch and ``r_names`` names the r epochs before it.

    Returns
    -------
    joint : bool
    n : int
        Number of leading epochs in ``epochs`` that enter this row's fit.
    masks : numpy.ndarray
        ``(n, N, N)`` bool mask from :func:`row_on_stamp`.
    origins : numpy.ndarray
        ``(n, 2)`` row centres ``(row, col)`` on those epochs.
    """
    has_z = z_bmask is not None
    joint = has_z and row_takes_z(
        row, r_names, epochs[-1], z_bmask, z_sigma, z_psf_wrong
    )
    row_use = dict(row, epochs=row["epochs"] | {"z"}) if joint else row
    n = len(epochs) - (has_z and not joint)
    names = list(r_names) + (["z"] if has_z else [])
    masks, origins = row_on_stamp(row_use, epochs[:n], names, shape)
    return joint, n, masks, origins


def prepare_row_for_stamp_bands(row, epochs, r_names, shape, extra_bands):
    """Decide independently for each extra HSC band in ``extra_bands`` whether
    ``row`` takes it, and build neighbour masks and origins for the kept epochs.

    ``extra_bands`` is a sequence of ``(band, bmask, sigma, psf_wrong)`` tuples
    corresponding to the trailing epochs of ``epochs`` after the ``len(r_names)``
    r epochs.
    """
    n_r = len(r_names)
    taken = []
    keep_idx = list(range(n_r))
    for k, (band, bmask, sigma, psf_wrong) in enumerate(extra_bands):
        if row_takes_z(row, r_names, epochs[n_r + k], bmask, sigma, psf_wrong):
            taken.append(band)
            keep_idx.append(n_r + k)
    row_use = dict(row, epochs=row["epochs"] | set(taken)) if taken else row
    names = list(r_names) + taken
    masks, origins = row_on_stamp(
        row_use, [epochs[i] for i in keep_idx], names, shape
    )
    return taken, keep_idx, masks, origins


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
