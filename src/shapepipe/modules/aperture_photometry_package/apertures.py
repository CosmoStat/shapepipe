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
"""

import numpy as np
from scipy import fft

# Side [pixels] of the square the weights cover. A PSF stamp has 41.
STAMP = 64

# Galaxies measured at a time (sized so the 64x64 complex/real scratch stays
# cache-resident).
BATCH = 128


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
    covariance ``(2, 2)`` [pixels^2], ``x`` first. Waves the PSF wipes out carry
    no weight.
    """
    kx, ky = frequencies()
    quad = cov[0, 0] * kx**2 + 2 * cov[0, 1] * kx * ky + cov[1, 1] * ky**2
    area = 2 * np.pi * np.sqrt(np.linalg.det(cov))
    weight = np.zeros_like(psf_k)
    seen = np.abs(psf_k) > 1e-3
    np.divide(area * np.exp(-0.5 * quad), np.conj(psf_k), out=weight, where=seen)
    return weight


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
