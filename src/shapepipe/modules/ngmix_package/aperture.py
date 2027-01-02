"""THE LIGHT OF A ROW IN THE APERTURE, FROM ITS METACALIBRATED PIXELS.

The flux that each band of a row's fit has in the round Gaussian aperture of
``SIGMA`` arcsec on the sheared sky before the PSF: the aperture that
:mod:`~shapepipe.modules.aperture_photometry_package` lays on the coadds of
the other bands, here measured on the metacalibrated epochs the row's shape is
fitted on, so that it carries the shapes' own noise.

An epoch's PSF is the round Gaussian of metacalibration, of variance ``s^2``.
Weighting its pixels by the Gaussian of variance ``SIGMA^2 - s^2`` and peak
``SIGMA^2 / (SIGMA^2 - s^2)``, centred where the fit put the row, gives that
flux for any profile (Kuijken 2008), as one linear sum. Pixels the fit leaves
out (neighbours, defects, epochs the detection did not use) take the fitted
Gaussian's value. That Gaussian has the noise of the pixels it was fitted to,
so a band's error is that of the sum on its pixels over the share of the
aperture that they cover. A band's epochs are averaged with weights that the
mask does not change. An epoch takes no part where its PSF is so wide that its pixels
do not sample the weight (``MIN_VARIANCE``), or where the mask leaves almost
nothing of the aperture (``MIN_LEFT``).

The centre is the fit's, and the fit put it where the noise of these same
pixels makes the sum largest: the sum there is too bright by ``F tr(A C)``
on average, with ``C`` the fitted centre's covariance and ``A = (Sigma +
SIGMA^2 I)^-1``, ``Sigma`` the fitted Gaussian's covariance before the PSF.
A sum at that centre on independent pixels, such as the coadds of the other
bands, is too faint by half of it, from the blur alone. Each band here is
multiplied by ``1 - tr(A C)``, so that all bands carry the same blur and the
colors none.

@sc [decision:shape_measurement.metacal_aperture_flux,scope:file]
"""

import numpy as np

# Width [arcsec] of the aperture, in every band.
SIGMA = 0.65

# Variance [arcsec^2] of the narrowest weight that an epoch's pixels sample: the
# sum is then right to 3e-5 wherever the centre lies on a pixel of 0.187 arcsec,
# and at half of it wrong by up to 0.8%. A coadd's flux in g is the less noisy one
# already from T_PSF_RECONV_G = 0.65 arcsec^2, a weight of 0.1, and by 2.2 times at
# this limit of 0.80. But its noise is the shape's, unsheared: two bins cut on such a
# g - r have m = -0.03 and +0.04, and with the epochs' flux none within 0.01.
MIN_VARIANCE = 0.0225
# The least share of the aperture that the mask and the stamp leave of an epoch.
MIN_LEFT = 0.05


def gaussian_covariance(g1, g2, T):
    """``(v, u)`` covariance [arcsec^2] of the fit's Gaussian of shape
    ``g1, g2`` and size ``T``, as :func:`.numba_metacal._moments` has it."""
    den = 1.0 + min(g1 * g1 + g2 * g2, 0.999)
    e1, e2 = 2.0 * g1 / den, 2.0 * g2 / den
    return 0.5 * T * np.array([[1.0 - e1, e2], [e2, 1.0 + e1]])


def centre_share(pars, cov):
    """``tr(A C)``: the share of a sum at the fitted centre that the centre
    took from the summed pixels' noise (the size is taken as at least 0)."""
    size = gaussian_covariance(pars[2], pars[3], max(pars[4], 0.0))
    return float(np.trace(np.linalg.solve(size + SIGMA**2 * np.eye(2), cov[:2, :2])))


def fluxes(image, weight, jac, offset, psf_irr, band, pars, cov):
    """Each band's flux in the aperture and its error, from one row's epochs.

    Parameters
    ----------
    image, weight : numpy.ndarray
        ``(E, N, N)`` one metacalibrated image of the row's epochs and its
        weight with the row's mask at zero.
    jac : numpy.ndarray
        ``(E, 2, 2)`` as :func:`.batches.obs_arrays`.
    offset : numpy.ndarray
        ``(E, 2)`` the row's centre ``[row, col]`` from each stamp's centre.
    psf_irr : numpy.ndarray
        ``(E,)`` the reconvolution PSF's sigma squared [arcsec^2].
    band : numpy.ndarray
        ``(E,)`` each epoch's band, 0 for r (:func:`.batches.epoch_bands`).
    pars, cov : numpy.ndarray
        The fit's ``[v, u, g1, g2, T, F_0, ...]`` and their covariance.

    Returns
    -------
    flux, err : numpy.ndarray
        One per band [the fit's flux units]; NaN for a band none of whose
        epochs takes part.
    """
    sampled = SIGMA**2 - psf_irr > MIN_VARIANCE
    image, weight, jac, offset, psf_irr, band = (
        a[sampled] for a in (image, weight, jac, offset, psf_irr, band)
    )
    n_e, ny, nx = image.shape
    rows = np.arange(ny)[:, None] - (ny - 1) / 2.0 - offset[:, 0, None, None]
    cols = np.arange(nx)[None, :] - (nx - 1) / 2.0 - offset[:, 1, None, None]
    dv = jac[:, 1, 0, None, None] * cols + jac[:, 1, 1, None, None] * rows - pars[0]
    du = jac[:, 0, 0, None, None] * cols + jac[:, 0, 1, None, None] * rows - pars[1]

    s_w = SIGMA**2 - psf_irr[:, None, None]
    aperture = SIGMA**2 / s_w * np.exp(-0.5 * (dv**2 + du**2) / s_w)

    # the fitted Gaussian after each epoch's PSF, in counts per pixel
    size = gaussian_covariance(pars[2], pars[3], pars[4])
    c_vv = size[0, 0] + psf_irr[:, None, None]
    c_uu = size[1, 1] + psf_irr[:, None, None]
    c_vu = size[0, 1]
    det = c_vv * c_uu - c_vu**2
    area = np.abs(jac[:, 0, 0] * jac[:, 1, 1] - jac[:, 0, 1] * jac[:, 1, 0])
    norm = pars[5 + band] * area / (2.0 * np.pi)
    model = norm[:, None, None] / np.sqrt(det) * np.exp(
        -0.5 * (c_uu * dv**2 - 2.0 * c_vu * dv * du + c_vv * du**2) / det
    )

    w_max = np.max(weight, axis=(1, 2), keepdims=True)
    seen = (w_max > 0) & (weight >= 0.5 * w_max)
    flux = np.sum(aperture * np.where(seen, image, model), axis=(1, 2))
    var = np.sum(aperture**2 / np.where(seen, weight, np.inf), axis=(1, 2))
    # each epoch's share of the aperture that the mask and the stamp's edge
    # leave: var / left is the variance it would have without them
    left = np.sum(aperture**2 * seen, axis=(1, 2)) * area * s_w[:, 0, 0] / (np.pi * SIGMA**4)

    n_band = len(pars) - 5
    out, err = np.full((2, n_band), np.nan)
    keep = left > MIN_LEFT
    scale = 1.0 - centre_share(pars, cov)
    for b in range(n_band):
        e = keep & (band == b)
        if not e.any():
            continue
        w = left[e] / var[e]
        w /= w.sum()
        out[b] = scale * np.sum(w * flux[e])
        err[b] = scale * np.sqrt(np.sum(w**2 * var[e])) / np.sum(w * left[e])
    return out, err


def columns(image, weight, jac, offset, psf_irr, band, fit, bands):
    """The aperture's columns of one fitted row: ``flux_ap`` and
    ``flux_ap_err`` for r, ``flux_ap_<band>`` and ``flux_ap_err_<band>`` for
    each Subaru band of ``bands``; none for a failed fit."""
    if fit.get("flags", 1) != 0:
        return {}
    flux, err = fluxes(
        image, weight, jac, offset, psf_irr, band, fit["pars"], fit["pars_cov"]
    )
    out = {"flux_ap": float(flux[0]), "flux_ap_err": float(err[0])}
    for k, name in enumerate(bands, start=1):
        out[f"flux_ap_{name}"] = float(flux[k])
        out[f"flux_ap_err_{name}"] = float(err[k])
    return out
