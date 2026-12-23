"""GAUSSIAN APERTURES ON THE SKY BEFORE THE PSF.

The aperture flux of a galaxy is ``F = int S(x) exp(-|x - x0|^2 / 2 s^2) dx``,
with ``S`` the sky before the PSF: a point source's flux, or the part of an
extended one's near its centre. On a sky sheared by ``A`` (``S_A(x) =
S(A^-1 x)``, ``det A = 1``) the same circular aperture at ``A x0`` gives

    F_A = int S(x) exp(-(x - x0)^T A^T A (x - x0) / 2 s^2) dx,

an elliptical aperture of covariance ``s^2 (A^T A)^-1`` on the unsheared sky.
The PSF is divided out in the aperture instead of the image: the weight laid
on the coadd's pixels is the aperture's transform over the PSF's
(:func:`weight_transforms`), and a flux is one weighted sum.

What a neighbour adds to an aperture follows from its place and shape alone.
For a Gaussian source of covariance ``Q`` at distance ``d``, it is
``exp(-d^T (s^2 + Q)^-1 d / 2)`` of the flux in the neighbour's own aperture,
whatever the band and its PSF. :func:`separate` inverts these shares.
"""

import numpy as np
from scipy import fft
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

# Side [pixels] of the square the weights cover. A PSF stamp has 41.
STAMP = 64

# Galaxies measured at a time.
BATCH = 1024

# Smallest share of a neighbour's flux that is taken out of an aperture.
MIN_SHARE = 1e-3


def frequencies():
    """``(kx, ky)`` [radians per pixel], shaped to broadcast on ``rfft2``."""
    kx = 2 * np.pi * fft.rfftfreq(STAMP)
    ky = 2 * np.pi * fft.fftfreq(STAMP)
    return kx[None, :], ky[:, None]


def psf_transforms(psf):
    """Transforms of centred PSF stamps ``(n_psf, P, P)``, each of unit sum."""
    size = psf.shape[-1]
    padded = np.zeros((len(psf), STAMP, STAMP))
    padded[:, :size, :size] = psf
    out = fft.rfft2(np.roll(padded, (-(size // 2), -(size // 2)), axis=(1, 2)))
    return out / out[:, :1, :1].real


def weight_transforms(psf_k, cov):
    """Transforms of the pixel weights of one aperture, centred on pixel 0.

    ``psf_k`` is :func:`psf_transforms`, one per PSF; ``cov`` the aperture's
    covariance ``(2, 2)`` [pixels^2], ``x`` first.
    """
    kx, ky = frequencies()
    quad = cov[0, 0] * kx**2 + 2 * cov[0, 1] * kx * ky + cov[1, 1] * ky**2
    area = 2 * np.pi * np.sqrt(np.linalg.det(cov))
    return area * np.exp(-0.5 * quad) / np.conj(psf_k)


def _images(transform, x, y):
    """Images of ``transform`` ``(n, ...)``, each centred on its ``x, y``."""
    kx, ky = frequencies()
    x, y = x[:, None, None], y[:, None, None]
    phase = np.exp(-1j * kx * x) * np.exp(-1j * ky * y)
    return fft.irfft2(transform * phase, s=(STAMP, STAMP))


def aperture_fluxes(image, ivar, x, y, cell, psf_k, weight_k):
    """Fluxes of one aperture at many places of a coadd.

    Parameters
    ----------
    image, ivar : numpy.ndarray
        The coadd without background, and its inverse variance: zero where
        the light is missing.
    x, y : numpy.ndarray
        Aperture centres [pixels, the first pixel's centre at 0].
    cell : numpy.ndarray
        Index of each centre's PSF in ``psf_k`` and ``weight_k``.
    psf_k, weight_k : numpy.ndarray
        :func:`psf_transforms` and :func:`weight_transforms`.

    Returns
    -------
    tuple of numpy.ndarray
        The flux on the pixels that are there, its variance, and the share of
        a point source's flux that falls on missing ones.
    """
    n, (height, width) = len(x), image.shape
    flux, var, missing = np.zeros((3, n))
    for start in range(0, n, BATCH):
        b = slice(start, start + BATCH)
        col = np.rint(x[b]).astype(int) - STAMP // 2
        row = np.rint(y[b]).astype(int) - STAMP // 2
        dx, dy = x[b] - col, y[b] - row
        col = col[:, None] + np.arange(STAMP)
        row = row[:, None] + np.arange(STAMP)
        inside = ((row >= 0) & (row < height))[:, :, None] & (
            (col >= 0) & (col < width)
        )[:, None, :]
        pixels = (
            np.clip(row, 0, height - 1)[:, :, None],
            np.clip(col, 0, width - 1)[:, None, :],
        )
        iv = np.where(inside, ivar[pixels], 0)
        good = iv > 0
        weight = _images(weight_k[cell[b]], dx, dy)
        seen = weight * good
        flux[b] = np.sum(seen * image[pixels], axis=(1, 2))
        var[b] = np.sum(seen**2 / np.where(good, iv, 1), axis=(1, 2))
        hole = np.flatnonzero(~good.all(axis=(1, 2)))
        star = _images(psf_k[cell[b][hole]], dx[hole], dy[hole])
        missing[start + hole] = np.sum(
            weight[hole] * star * ~good[hole], axis=(1, 2)
        )
    return flux, var, missing


def neighbours(xy, shape, sigma):
    """The share each source adds to its neighbours' apertures.

    Parameters
    ----------
    xy : numpy.ndarray
        Source positions ``(n, 2)`` on the sheared sky.
    shape : numpy.ndarray
        Source covariances ``(n, 2, 2)`` before the PSF.
    sigma : float
        Width of the round aperture, in the units of ``xy``.

    Returns
    -------
    tuple of numpy.ndarray
        ``(i, j, share)`` of every pair, ``i != j``: source ``j`` adds
        ``share`` times the flux in its own aperture to that of ``i``.
    """
    cov = sigma**2 * np.eye(2) + shape
    reach = np.sqrt(-2 * np.log(MIN_SHARE) * np.linalg.eigvalsh(cov)[:, 1])
    found = cKDTree(xy).query_ball_point(xy, reach)
    j = np.repeat(np.arange(len(xy)), [len(f) for f in found])
    i = np.concatenate(found).astype(int)
    i, j = i[i != j], j[i != j]
    d = xy[i] - xy[j]
    share = np.exp(-0.5 * np.einsum("na,nab,nb->n", d, np.linalg.inv(cov[j]), d))
    keep = share > MIN_SHARE
    return i[keep], j[keep], share[keep]


def separate(flux, var, i, j, share, correlation):
    """Take each neighbour's light out of every aperture.

    ``flux = M own``, with ``M`` one on the diagonal and ``share`` elsewhere,
    is solved for each group of sources that touch.

    Parameters
    ----------
    flux, var : numpy.ndarray
        :func:`aperture_fluxes`; a source without a flux (NaN) is left out.
    i, j, share : numpy.ndarray
        :func:`neighbours`.
    correlation : numpy.ndarray
        Of the noise of the two fluxes of each pair.

    Returns
    -------
    tuple of numpy.ndarray
        The flux of each source in its own aperture, and its variance.
    """
    flux, var = flux.copy(), var.copy()
    use = np.isfinite(flux[i]) & np.isfinite(flux[j])
    i, j, share, correlation = i[use], j[use], share[use], correlation[use]
    n = len(flux)
    _, group = connected_components(coo_matrix((share, (i, j)), (n, n)))
    order = np.argsort(group[i], kind="stable")
    i, j, share, correlation = (v[order] for v in (i, j, share, correlation))
    starts = np.flatnonzero(np.diff(group[i], prepend=-1))
    for pairs in np.split(np.arange(len(i)), starts[1:]):
        if not len(pairs):
            continue
        members, at = np.unique([i[pairs], j[pairs]], return_inverse=True)
        a, b = at.reshape(2, -1)
        mix, noise = np.eye(len(members)), np.eye(len(members))
        mix[a, b] = share[pairs]
        noise[a, b] = noise[b, a] = correlation[pairs]
        inverse = np.linalg.inv(mix)
        sd = np.sqrt(var[members])
        flux[members] = inverse @ flux[members]
        var[members] = np.einsum(
            "ab,bc,ac->a", inverse, noise * np.outer(sd, sd), inverse
        )
    return flux, var


def noise_correlation(weight_k, cell, dx, dy):
    """Correlation of the white-noise parts of two fluxes ``(dx, dy)`` apart."""
    kx, ky = frequencies()
    power = np.abs(weight_k) ** 2
    power[:, :, 1:-1] *= 2
    power /= power.sum(axis=(1, 2), keepdims=True)
    out = np.empty(len(cell))
    for start in range(0, len(cell), BATCH):
        b = slice(start, start + BATCH)
        phase = kx * dx[b, None, None] + ky * dy[b, None, None]
        out[b] = np.sum(power[cell[b]] * np.cos(phase), axis=(1, 2))
    return out
