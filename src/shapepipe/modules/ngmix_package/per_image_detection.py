"""PER-IMAGE DETECTION.

Detection, deblending, centring and neighbour masking repeated on each of the
five metacalibrated images of an object, for ``PER_IMAGE_DETECTION = True``.

Every decision taken before the shape fit is a selection. Taken once on the
tile, through a filter, it is never repeated by metacalibration, so two
errors reach the catalogue: the selected sample carries the PSF's direction
(the tile's PSF is not round, and the noise a selected object carries is a
copy of the filter), and the catalogue does not respond to shear as the sky
does (close pairs merge and split differently under shear). Taken again on
each metacalibrated image, the decisions see a round PSF and the noise of the
image the shape is fitted on, and the selection response of the catalogue
covers detection and deblending. This is metadetection (Sheldon et al. 2020)
inside ShapePipe's multi-epoch fit: each epoch is metacalibrated on its own
grid and fitted there, and only the decisions are taken on a coadd.

For one object (a row of the tile catalogue, which only says where to look)
and one metacalibrated image:

1. Each epoch's metacalibrated stamp is filtered on its own grid by two
   Gaussians that are round on the sky: the outline filter (3 pixels FWHM)
   and the existence filter (matched to the round reconvolution PSF).
   The filtered stamps are sampled onto a common grid aligned with the sky
   and averaged with inverse-variance weights. The noise of the filtered
   coadd is known exactly from the metacalibration operator
   (:func:`filtered_noise`), and it is the same for the five images.
   An epoch is left out wherever flagged pixels would supply more than
   ``DEFECT_SHARE`` of a point source's light, so a cosmic ray is not an
   object and a hole in one epoch does not dent or split a galaxy that the
   others show; the noise there is that of the epochs that remain.
2. :func:`decide` applies ShapePipe's two-filter rules
   (``sextractor_package.decouple_detection``) with round filters:
   outlines and splitting from the outline filter at ``NSIG_OUTLINE``,
   existence from the existence filter at ``NSIG_EXIST``.
   A detection whose epochs disagree about its flux is an asteroid, a piece of
   a satellite or bleed trail, or what is left of a cosmic ray, and becomes no
   row (:meth:`Coadder.disagree`). It stays a neighbour of the others.
3. Each detected segment whose centre is closer to this object's tile
   position than to any other tile row's (its Voronoi cell) becomes a row of
   the catalogue, whatever the tile detection made of it. A segment in
   another row's cell is left to that row, which finds it in its own stamp.
   Metacalibration shears each stamp about its own tile position, so a
   sheared image's centres are taken back to the unsheared sky before the
   cells are compared: the cells are one partition of the sky for all stamps.
   So the first pass decides where stamps are cut, and nothing about which
   rows exist, how many, where they are centred or what they mask.
   A cell ends at ``REACH`` of the stamp's half-width from the tile position,
   a circle on the unsheared sky. Beyond it the stamp's square edge cuts an
   object's light, or shows only the wing of a brighter object outside, and
   that edge does not shear with the sky.
4. Each row's fit uses that segment's centre as the Jacobian origin, and its
   UberSeg partition (every other footprint, detected or not, and the pixels
   nearer to them) as zero weight, sampled onto each epoch's grid. An epoch
   the coadd leaves out at that centre has no weight in the fit.
5. A stamp in a second band (HSC z) takes no part in 1 to 3. It is
   metacalibrated like an epoch and joins a row's fit with that row's centre
   and mask, unless its own flagged pixels hide the centre
   (:class:`SecondBand`) or the coadd's PSF is wrong there
   (:func:`shapepipe.utilities.hsc.psf_wrong_at`).

Rows are numbered by ``slot`` within their tile row, nearest the tile
position first, separately on each image. A row's five images are not the
same galaxy: nothing may match objects across images, and the response is
the difference of mean shapes over each sheared image's own selected rows.

@sc [decision:detection.per_image_detection,scope:file]
"""

import numpy as np
from scipy import ndimage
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

# How far from the tile position a row's centre may lie, in units of the
# stamp's half-width: 3.6 arcsec on the 51-pixel stamp, which leaves 1.2
# arcsec to its edge.
REACH = 0.75

# An epoch enters the detection coadd at a point where less than this share of
# a point source's filtered light comes from its flagged pixels: the masked
# fraction above which metadetection drops an object.
DEFECT_SHARE = 0.1

# A detection is dropped when the chance that its epochs differ this much in
# flux is below AGREE_P, allowing each a fractional error FLUX_TOL for zero
# points, PSF models and variable sources.
AGREE_P = 1e-4
FLUX_TOL = 0.1

# Filter widths [arcsec] at which :func:`filtered_noise` is tabulated.
NOISE_SIGMAS = np.geomspace(0.05, 1.5, 32)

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
    k2 = ksx * ksx + ksy * ksy
    nhalf = transfer.shape[1]
    mult = np.full(nhalf, 2.0)
    mult[0] = 1.0
    if npix % 2 == 0:
        mult[-1] = 1.0
    t = transfer * mult[None, :]
    return np.array([
        float(np.sum(t * np.exp(-(s * s) * k2))) for s in sigmas
    ]) / (npix * npix)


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

    def to_epoch(self, labels, epoch, shape):
        """Nearest-pixel sample of a grid map at each pixel of ``epoch``'s stamp."""
        rows, cols = np.meshgrid(
            np.arange(shape[0]), np.arange(shape[1]), indexing="ij"
        )
        u, v = epoch.sky(rows, cols)
        i = np.rint(v / self.scale + self.c).astype(int)
        j = np.rint(u / self.scale + self.c).astype(int)
        inside = (i >= 0) & (i < self.n) & (j >= 0) & (j < self.n)
        out = np.zeros(shape, dtype=labels.dtype)
        out[inside] = labels[i[inside], j[inside]]
        return out


def gauss_filter(image, epoch, sigma):
    """Convolve ``image`` with a Gaussian of ``sigma`` [arcsec], round on the sky.

    Done in Fourier space on a zero-padded grid, with the analytic transfer
    ``exp(-sigma^2 |k_sky|^2 / 2)`` that :func:`filtered_noise` assumes.
    """
    n = image.shape[0]
    m = 2 * n
    kx = 2.0 * np.pi * np.fft.rfftfreq(m)
    ky = 2.0 * np.pi * np.fft.fftfreq(m)
    kxg, kyg = np.meshgrid(kx, ky)
    jt = epoch.jinv.T
    ksx = jt[0, 0] * kxg + jt[0, 1] * kyg
    ksy = jt[1, 0] * kxg + jt[1, 1] * kyg
    f = np.exp(-0.5 * sigma * sigma * (ksx * ksx + ksy * ksy))
    out = np.fft.irfft2(np.fft.rfft2(image, s=(m, m)) * f, s=(m, m))
    return out[:n, :n]


def sample(image, rows, cols):
    """Cubic-spline sample of ``image`` at ``(rows, cols)``, 0 off the stamp."""
    return ndimage.map_coordinates(
        image, [rows, cols], order=3, mode="constant", cval=0.0
    )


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
    yy, xx = np.mgrid[0:n, 0:n]
    out = seg.copy()
    next_id = int(seg.max()) + 1
    for k in range(1, n_isl + 1):
        m = isl == k
        if (seg[m] > 0).any():
            continue
        if has_fp:
            dm = np.where(m, dist, np.inf)
            j = int(np.argmin(dm))
            if dm.flat[j] < ISLAND_SEP:
                status.setdefault(int(seg[iy.flat[j], ix.flat[j]]), 3)
                continue
        j = int(np.argmax(np.where(m, filt_ex, -np.inf)))
        py, px = divmod(j, n)
        disc = ((yy - py) ** 2 + (xx - px) ** 2 <= DISC_RADIUS ** 2) & (out == 0)
        out[disc] = next_id
        status[next_id] = 4
        next_id += 1
    for lab in range(1, int(seg.max()) + 1):
        if lab not in status:
            out[out == lab] = -lab
    return out, status


def centre(labels, lab, image):
    """Windowed centroid ``(row, col)`` of footprint ``lab`` on ``image``."""
    n = labels.shape[0]
    yy, xx = np.mgrid[0:n, 0:n]
    pos = np.maximum(image, 0.0) * (labels == lab)
    sw = float(pos.sum())
    if sw <= 0.0:
        py, px = np.nonzero(labels == lab)
        return float(py.mean()), float(px.mean())
    cy, cx = float((pos * yy).sum() / sw), float((pos * xx).sum() / sw)
    for _ in range(3):
        gw = np.exp(-0.5 * ((yy - cy) ** 2 + (xx - cx) ** 2) / 4.0) * pos
        sg = float(gw.sum())
        if sg > 0.0:
            cy, cx = float((gw * yy).sum() / sg), float((gw * xx).sum() / sg)
    return cy, cx


def central_label(labels):
    """The detected footprint at the grid centre (the tile position), or 0.

    The footprint under the centre pixel, else the commonest detected one in
    the 5 x 5 pixels around it.
    """
    c = (labels.shape[0] - 1) // 2
    lab = int(labels[c, c])
    if lab > 0:
        return lab
    box = labels[c - 2 : c + 3, c - 2 : c + 3]
    nz = box[box > 0]
    if nz.size == 0:
        return 0
    vals, counts = np.unique(nz, return_counts=True)
    return int(vals[np.argmax(counts)])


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
# One object
# --------------------------------------------------------------------------- #

class Candidate:
    """Where a tile row looks, and the other tile rows that bound its cell.

    Parameters
    ----------
    neighbours : array_like, optional
        ``(K, 2)`` sky offsets ``(u, v)`` [arcsec] of the other tile rows
        from this one, in the frame of the epochs' Jacobians (GalSim's:
        ``u = -dRA cos(Dec)``, ``v = dDec``). Only rows near enough to share
        a cell boundary inside the stamp matter.
    """

    def __init__(self, neighbours=None):
        self.neighbours = (
            np.zeros((0, 2)) if neighbours is None
            else np.asarray(neighbours, dtype=float).reshape(-1, 2)
        )

    def owns(self, u, v):
        """Whether ``(u, v)`` is nearer this row than every other row."""
        if len(self.neighbours) == 0:
            return True
        d2 = (self.neighbours[:, 0] - u) ** 2 + (self.neighbours[:, 1] - v) ** 2
        return bool(u * u + v * v < d2.min())


class Segment(dict):
    """A row on one image: its centre, its mask and how it was detected.

    Keys: ``u``, ``v`` (centre [arcsec] from the tile position, on the image
    as it is, sheared or not), ``unshear`` (2 x 2, from the image's offsets
    to the unsheared sky's), ``r2`` (squared unsheared offset), ``row``,
    ``col`` (centre on the common grid), ``label``, ``status``, ``nu``
    (existence-filter significance at the centre), ``area`` (footprint
    pixels), ``n_seg`` (detected footprints in the stamp), ``central``
    (whether it is the footprint at the tile position, :func:`central_label`),
    ``mask`` (UberSeg mask on the common grid), ``epochs`` (``(E,)`` bool,
    the epochs whose light the coadd holds at the centre).
    """


class Coadder:
    """The filtered coadds of one object's metacalibrated epochs.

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
    defects : numpy.ndarray of bool, optional
        ``(E, N, N)`` flagged pixels of each epoch.

    Attributes
    ----------
    wmap : numpy.ndarray
        ``(E, n, n)`` each epoch's weight at each grid pixel, summing to 1
        over the epochs that see it and 0 where none does.
    sig_out, sig_ex : numpy.ndarray
        ``(n, n)`` noise of the outline- and existence-filtered coadds.
    """

    def __init__(self, epochs, pixel_var, nvf, noise_tables, sigma_reconv,
                 shape, defects=None):
        self.epochs = epochs
        n = shape[0]
        scale = float(np.mean([np.sqrt(abs(np.linalg.det(e.jmat))) for e in epochs]))
        self.grid = Grid(n, scale)
        self.reach = REACH * n / 2.0 * scale
        pixel_var = np.asarray(pixel_var, dtype=float)
        a = 1.0 / (pixel_var * np.asarray(nvf, dtype=float))
        self.weights = a / a.sum()
        self.sigma_out = OUTLINE_FWHM_PX * FWHM_TO_SIGMA * scale
        self.sigma_ex = float(np.dot(self.weights, sigma_reconv))
        self.coords = [self.grid.coords_in(e) for e in epochs]
        # An epoch counts at the grid pixels on its stamp and away from its
        # flagged pixels; the weights are renormalised so the coadd is an
        # average.
        seen = np.array([
            (r >= -0.5) & (r <= shape[0] - 0.5) & (c >= -0.5) & (c <= shape[1] - 0.5)
            for r, c in self.coords
        ])
        if defects is not None:
            # A point source on the filtered image: reconvolution PSF and
            # existence filter, both of sigma_ex.
            point = np.sqrt(2.0) * self.sigma_ex
            for e in np.flatnonzero(defects.any(axis=(1, 2))):
                share = gauss_filter(defects[e].astype(float), epochs[e], point)
                seen[e] &= sample(share, *self.coords[e]) < DEFECT_SHARE
        wmap = self.weights[:, None, None] * seen
        self.wmap = wmap / np.maximum(wmap.sum(axis=0), 1e-300)
        self.sig_out, self.sig_ex = (
            np.sqrt(np.tensordot(
                pixel_var * [noise_at(t, s) for t in noise_tables],
                self.wmap ** 2, axes=1,
            ))
            for s in (self.sigma_out, self.sigma_ex)
        )
        # The reconvolution PSF differs between epochs. These filters bring
        # every epoch to one PSF, on which a constant source has one flux.
        sr2 = np.asarray(sigma_reconv, dtype=float) ** 2
        self.sigma_same = np.sqrt(self.sigma_ex ** 2 + sr2.max() - sr2)
        self.var_same = pixel_var * [
            noise_at(t, s) for t, s in zip(noise_tables, self.sigma_same)
        ]

    def coadd(self, images, sigma=None):
        """Weighted coadd on the grid, of the images filtered by ``sigma`` [arcsec]."""
        out = np.zeros((self.grid.n, self.grid.n))
        for e, (img, ep) in enumerate(zip(images, self.epochs)):
            if sigma is not None:
                img = gauss_filter(img, ep, sigma)
            out += self.wmap[e] * sample(img, *self.coords[e])
        return out

    def disagree(self, images, rows, cols):
        """Whether the epochs disagree about the flux at grid pixels ``(rows, cols)``.

        Each epoch's flux is read from its image at one PSF
        (``sigma_same``). Their scatter about the inverse-variance mean is a
        chi-square of one less than the number of epochs seen there, so a
        detection on a single epoch passes.
        """
        flux = np.array([
            sample(gauss_filter(img, ep, s), r[rows, cols], c[rows, cols])
            for img, ep, s, (r, c) in zip(
                images, self.epochs, self.sigma_same, self.coords
            )
        ])
        seen = self.wmap[:, rows, cols] > 0
        var = self.var_same[:, None]
        mean = (seen * flux / var).sum(axis=0) / (seen / var).sum(axis=0)
        chi2 = (
            seen * (flux - mean) ** 2 / (var + (FLUX_TOL * mean) ** 2)
        ).sum(axis=0)
        dof = seen.sum(axis=0) - 1
        return chdtrc(np.maximum(dof, 1), chi2) < AGREE_P

    def decisions(self, images):
        """Footprints of one metacalibrated image: :func:`decide` on its coadds,
        and :meth:`disagree` at each footprint's peak.

        Returns
        -------
        labels, status
            As :func:`decide`.
        f_ex : numpy.ndarray
            The existence-filtered coadd in units of its noise.
        image : numpy.ndarray
            The unfiltered coadd.
        """
        f_out = self.coadd(images, self.sigma_out)
        f_ex = self.coadd(images, self.sigma_ex)
        labels, status = decide(f_out, self.sig_out, f_ex, self.sig_ex)
        nu = f_ex / np.where(self.sig_ex > 0, self.sig_ex, np.inf)
        if status:
            found = list(status)
            peaks = np.array(ndimage.maximum_position(nu, labels, found))
            for lab in np.array(found)[self.disagree(images, *peaks.T)]:
                labels[labels == lab] = -lab
                del status[int(lab)]
        return labels, status, nu, self.coadd(images)

    def segments(self, images, candidate, unshear):
        """The rows of one metacalibrated image: segments within reach that this candidate owns.

        Parameters
        ----------
        images : array_like
            ``(E, N, N)`` the epochs' stamps of one metacalibrated image.
        candidate : Candidate
        unshear : numpy.ndarray
            ``(2, 2)`` inverse of the shear metacalibration gave this image.

        Returns
        -------
        list of Segment
            Nearest the tile position first.
        """
        labels, status, nu, img = self.decisions(images)
        central = central_label(labels)
        rows = []
        for lab, st in status.items():
            cy, cx = centre(labels, lab, img)
            u, v = self.grid.sky(cy, cx)
            sky = unshear @ (u, v)
            if sky @ sky > self.reach ** 2 or not candidate.owns(*sky):
                continue
            iy = int(np.clip(np.rint(cy), 0, self.grid.n - 1))
            ix = int(np.clip(np.rint(cx), 0, self.grid.n - 1))
            epochs = self.wmap[:, iy, ix] > 0
            if not epochs.any():
                continue
            rows.append(Segment(
                u=u, v=v, unshear=unshear, r2=float(sky @ sky), row=cy, col=cx, label=lab, status=st,
                nu=float(nu[iy, ix]),
                area=int(np.count_nonzero(labels == lab)),
                n_seg=len(status),
                central=int(lab == central),
                mask=neighbour_mask(labels, lab),
                epochs=epochs,
            ))
        rows.sort(key=lambda s: s["r2"])
        return rows

    def epoch_masks(self, seg, shape):
        """The pixels a segment's fit leaves out, on each epoch's stamp: its
        neighbour mask, and every pixel of an epoch that does not see it."""
        return np.array([
            self.grid.to_epoch(seg["mask"].astype(np.uint8), ep, shape).astype(bool)
            | (not sees)
            for ep, sees in zip(self.epochs, seg["epochs"])
        ])


class SecondBand:
    """A stamp in another band, fitted with the rows the epochs' coadd finds.

    Parameters
    ----------
    grid : Grid
        The common grid of the epochs' :class:`Coadder`.
    jmat, cen
        As :class:`Epoch`.
    defects : numpy.ndarray of bool
        ``(N, N)`` flagged pixels.
    sigma_reconv : float
        Reconvolution PSF sigma [arcsec].
    """

    def __init__(self, grid, jmat, cen, defects, sigma_reconv):
        self.grid = grid
        self.epoch = Epoch(jmat, cen)
        # A point source on the filtered image, as in Coadder.
        self._share = gauss_filter(
            defects.astype(float), self.epoch, np.sqrt(2.0) * sigma_reconv
        )

    def origin(self, seg):
        """``(row, col)`` of a segment's centre on the stamp."""
        return np.array(self.epoch.pixel(seg["u"], seg["v"]))

    def sees(self, seg):
        """Whether flagged pixels hold less than ``DEFECT_SHARE`` of a point source at the centre."""
        row, col = self.origin(seg)
        return bool(sample(self._share, [row], [col])[0] < DEFECT_SHARE)

    def mask(self, seg, shape):
        """The segment's neighbour mask on the stamp."""
        return self.grid.to_epoch(
            seg["mask"].astype(np.uint8), self.epoch, shape
        ).astype(bool)


# --------------------------------------------------------------------------- #
# Shared by the numba and JAX engines
# --------------------------------------------------------------------------- #

def flagged_pixels(gal_obs_list):
    """``(E, N, N)`` bool: the pixels each epoch's observation marks as defects."""
    return np.array([
        obs.bmask != 0 if obs.has_bmask() else np.zeros(obs.image.shape, bool)
        for obs in gal_obs_list
    ])


def coadder_from_arrays(jac, offset, weight, defects, nvf, tables, sigma_reconv):
    """The :class:`Coadder` of one object from its epoch arrays.

    Parameters
    ----------
    jac, offset, weight
        As :func:`.batches.obs_arrays`: Jacobians, Jacobian origins as
        ``(row, col)`` offsets from the stamp centre, input weights.
    defects
        :func:`flagged_pixels`.
    nvf, tables, sigma_reconv
        Each epoch's metacalibration noise variance factor,
        :func:`filtered_noise` table and reconvolution PSF sigma [arcsec].
    """
    shape = weight.shape[1:]
    c = (shape[0] - 1) / 2.0
    epochs = [Epoch(j, (o[0] + c, o[1] + c)) for j, o in zip(jac, offset)]
    pixel_var = [1.0 / np.median(w[w > 0]) for w in weight]
    return Coadder(
        epochs, pixel_var, nvf, tables, sigma_reconv, shape, defects=defects
    )


def rows_to_fit(coadder, ims, candidate):
    """Every row of an object's five images, with what its fit needs.

    Parameters
    ----------
    ims : numpy.ndarray
        ``(5, E, N, N)`` metacalibrated images in ``METACAL_TYPES`` order.

    Returns
    -------
    list of (int, Segment, numpy.ndarray, numpy.ndarray)
        Image index, segment, ``(E, N, N)`` pixels its fit leaves out
        (:meth:`Coadder.epoch_masks`), and ``(E, 2)`` the segment centre ``(row, col)`` on each
        epoch's stamp (the fit's Jacobian origin).
    """
    shape = ims.shape[-2:]
    out = []
    for t, unshear in enumerate(np.linalg.inv(shear_matrices())):
        for seg in coadder.segments(ims[t], candidate, unshear):
            out.append((
                t, seg, coadder.epoch_masks(seg, shape),
                np.array([ep.pixel(seg["u"], seg["v"]) for ep in coadder.epochs]),
            ))
    return out


def detection_columns(seg):
    """A segment's catalogue entries."""
    return {
        "detected": 1,
        "det_u": seg["u"],
        "det_v": seg["v"],
        "det_unshear": seg["unshear"],
        "det_status": seg["status"],
        "det_nu": seg["nu"],
        "det_area": seg["area"],
        "det_n_seg": seg["n_seg"],
        "det_central": seg["central"],
    }


def slot_rows(per_type, types):
    """Rows of an object's images numbered by slot.

    ``per_type[t]`` lists image ``t``'s results nearest the tile position
    first. Slot ``k`` holds the ``k``-th row of every image, and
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
