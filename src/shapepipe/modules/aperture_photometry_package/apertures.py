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
from scipy.spatial import cKDTree

# Side [pixels] of the square the weights cover. A PSF stamp has 41.
STAMP = 64

# Galaxies measured at a time (sized so the 64x64 complex/real scratch stays
# cache-resident).
BATCH = 128

# Maximum neighbors fitted simultaneously around one target, and maximum
# template correlation kept in the linear system.
MAX_NEIGHBORS = 15
MAX_NEIGHBOR_CORR = 0.99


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


def _neighbor_lists(x, y, radius, shear=None):
    """For each source with another within ``radius`` pixels in the sheared
    metric, return its neighbors ordered by distance (at most MAX_NEIGHBORS).
    """
    xy = np.column_stack([x, y])
    if shear is not None:
        xy = xy @ np.asarray(shear, dtype=float).T
    pairs = cKDTree(xy).query_pairs(radius)
    if not pairs:
        return {}
    adj = {}
    for a, b in pairs:
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    out = {}
    for i, nbrs in adj.items():
        arr = np.asarray(nbrs, dtype=np.intp)
        if len(arr) > 1:
            d2 = np.sum((xy[arr] - xy[i]) ** 2, axis=1)
            arr = arr[np.argsort(d2)[:MAX_NEIGHBORS]]
        out[i] = arr
    return out


def _subtract_batch_neighbors(
    img_batch, iv, seen, x, y, cell, col0, row0, psf_k,
    start, adj, flux, var, missing, max_missing,
):
    """Subtract PSF-fitted light of close neighbors for blended rows in a batch.

    Simultaneously fits PSF templates at the target and its close neighbors on
    the good pixels of the stamp, subtracts the neighbors' contribution inside
    the aperture, and updates ``flux`` and ``var`` in place with the exact
    linear variance. Isolated rows are untouched.
    """
    blended = [
        bi for bi in range(len(col0))
        if (start + bi) in adj and missing[start + bi] <= max_missing
    ]
    if not blended:
        return
    offsets = [0]
    flat_cell, flat_dx, flat_dy = [], [], []
    for bi in blended:
        ti = start + bi
        ids = np.concatenate(([ti], adj[ti]))
        flat_cell.append(np.full(len(ids), cell[ti], dtype=np.intp))
        flat_dx.append(x[ids] - col0[bi])
        flat_dy.append(y[ids] - row0[bi])
        offsets.append(offsets[-1] + len(ids))
    templates = _images(
        psf_k[np.concatenate(flat_cell)],
        np.concatenate(flat_dx),
        np.concatenate(flat_dy),
    ).reshape(offsets[-1], -1)

    for k_b, bi in enumerate(blended):
        ti = start + bi
        m = templates[offsets[k_b]:offsets[k_b + 1]]
        ivf = iv[bi].ravel()
        mw = m * ivf
        h = mw @ m.T
        diag = np.diag(h)
        if diag[0] <= 1e-12:
            continue
        keep = [0]
        d_sqrt = np.sqrt(np.maximum(diag, 1e-30))
        for j in range(1, len(m)):
            if diag[j] <= 1e-12:
                continue
            if all(
                abs(h[j, k]) < MAX_NEIGHBOR_CORR * d_sqrt[j] * d_sqrt[k]
                for k in keep
            ):
                keep.append(j)
        if len(keep) == 1:
            continue
        if len(keep) < len(m):
            idx = np.asarray(keep, dtype=np.intp)
            m, mw, h = m[idx], mw[idx], h[np.ix_(idx, idx)]
        gamma = m @ seen[bi].ravel()
        alpha = gamma[1:]
        rhs = np.column_stack([mw @ img_batch[bi].ravel(), np.r_[0.0, alpha]])
        try:
            sol = np.linalg.solve(h, rhs)
        except np.linalg.LinAlgError:
            sol = np.linalg.pinv(h) @ rhs
        f_hat, beta = sol[:, 0], sol[:, 1]
        flux[ti] -= float(alpha @ f_hat[1:])
        v_new = var[ti] - 2.0 * beta[0] * gamma[0] - float(alpha @ beta[1:])
        var[ti] = max(v_new, 0.0)


def aperture_fluxes(
    image, ivar, x, y, cell, psf_k, weight_k, *,
    neighbor_radius=0.0, shear=None, max_missing=1.0,
):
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
    neighbor_radius : float, optional
        If positive, subtract PSF-fitted light of other rows within this
        distance [pixels] in the sheared metric. Rows with no neighbor inside
        ``neighbor_radius`` are unchanged.
    shear : numpy.ndarray, optional
        ``(2, 2)`` shear matrix defining the sheared-sky distance metric for
        ``neighbor_radius``; defaults to the identity.
    max_missing : float, optional
        Skip neighbor subtraction on rows whose missing-light share exceeds
        this threshold.

    Returns
    -------
    tuple of numpy.ndarray
        The flux on the pixels that are there, its variance, and the share of
        a point source's flux that falls on missing ones.
    """
    n, (height, width) = len(x), image.shape
    flux, var, missing = np.zeros((3, n))
    adj = (
        _neighbor_lists(x, y, neighbor_radius, shear)
        if neighbor_radius > 0 and n > 1 else {}
    )
    for start in range(0, n, BATCH):
        b = slice(start, start + BATCH)
        col0 = np.rint(x[b]).astype(int) - STAMP // 2
        row0 = np.rint(y[b]).astype(int) - STAMP // 2
        dx, dy = x[b] - col0, y[b] - row0
        col = col0[:, None] + np.arange(STAMP)
        row = row0[:, None] + np.arange(STAMP)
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
        img_batch = image[pixels]
        flux[b] = np.sum(seen * img_batch, axis=(1, 2))
        var[b] = np.sum(seen**2 / np.where(good, iv, 1), axis=(1, 2))
        hole = np.flatnonzero(~good.all(axis=(1, 2)))
        star = _images(psf_k[cell[b][hole]], dx[hole], dy[hole])
        missing[start + hole] = np.sum(
            weight[hole] * star * ~good[hole], axis=(1, 2)
        )
        if adj:
            _subtract_batch_neighbors(
                img_batch, iv, seen, x, y, cell, col0, row0, psf_k,
                start, adj, flux, var, missing, max_missing,
            )
    return flux, var, missing
