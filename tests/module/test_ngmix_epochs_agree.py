"""Per-image detection drops what only one exposure shows.

Epochs of different seeing are drawn with and without an object in one of
them. What one epoch alone shows is no detection on any of the five images
and still masks its neighbours; a constant source passes however different
the seeing.
"""

import galsim
import numpy as np
import pytest
from ngmix import Jacobian
from ngmix.observation import Observation, ObsList

from shapepipe.modules.ngmix_package import numba_metacal as nm
from shapepipe.modules.ngmix_package.batches import obs_arrays
from shapepipe.modules.ngmix_package.per_image_detection import (
    coadder_from_arrays,
    flagged_pixels,
)

DIM = 51
SCALE = 0.187
FWHM = (0.55, 0.7, 0.9)


def coadd_epochs(constant=(), once=(), seed=0, fwhm=FWHM):
    """``(images, coadder)`` of epochs of unit noise, one per ``fwhm``.

    ``constant`` objects are in every epoch and ``once`` in the first alone,
    each ``(u, v, flux, half-light radius, g1)`` [arcsec].
    """
    rng = np.random.RandomState(seed)
    obs = ObsList()
    for e, width in enumerate(fwhm):
        c, s = SCALE * np.cos(0.4 * e), SCALE * np.sin(0.4 * e)
        wcs = galsim.JacobianWCS(-c, s, s, c)
        psf = galsim.Moffat(beta=3.0, fwhm=width).shear(g1=0.05, g2=0.02)
        img = rng.normal(size=(DIM, DIM))
        for u, v, flux, hlr, g1 in (*constant, *(once if e == 0 else ())):
            gal = galsim.Exponential(half_light_radius=hlr, flux=flux).shear(g1=g1)
            img += galsim.Convolve(gal.shift(u, v), psf).drawImage(
                nx=DIM, ny=DIM, wcs=wcs
            ).array
        jac = Jacobian(row=25.0, col=25.0, wcs=wcs)
        pim = psf.drawImage(nx=DIM, ny=DIM, wcs=wcs).array
        obs.append(Observation(
            img, weight=np.ones_like(img), jacobian=jac,
            psf=Observation(pim, weight=np.full_like(pim, 1e10), jacobian=jac),
            noise=rng.normal(size=img.shape),
        ))
    arrays = obs_arrays(obs)
    ims, sigma, nvf, tables = nm._metacal_epochs(arrays, noise_table=True)
    return ims, coadder_from_arrays(
        arrays["jac"], arrays["offset"], arrays["weight"], flagged_pixels(obs),
        nvf, tables, sigma,
    )


def detected_at(coadder, ims, t, u, v):
    """The label on image ``t`` within an arcsecond of ``(u, v)``: positive detected, negative not, 0 none."""
    labels, status, _, _ = coadder.decisions(ims[t], t)
    near = labels[np.hypot(coadder.grid.u - u, coadder.grid.v - v) < 0.4]
    near = near[near != 0]
    if near.size == 0:
        return 0
    lab = int(near[0])
    assert (lab in status) == (lab > 0)
    return lab


@pytest.mark.parametrize("flux", [150.0, 600.0, 6000.0])
def test_a_trail_in_one_epoch_is_no_detection_and_masks_its_neighbours(flux):
    trail = (0.0, 0.0, flux, 0.5, 0.6)
    galaxy = (3.0, 0.0, 1500.0, 0.3, 0.0)
    ims, coadder = coadd_epochs(constant=[galaxy], once=[trail])
    for t in range(5):
        assert detected_at(coadder, ims, t, 0.0, 0.0) < 0
        assert detected_at(coadder, ims, t, 3.0, 0.0) > 0


@pytest.mark.parametrize("flux", [300.0, 3000.0, 30000.0])
def test_a_constant_source_passes_in_any_seeing(flux):
    pair = [(-1.2, 0.0, flux, 0.3, 0.2), (1.2, 0.0, 0.5 * flux, 0.2, 0.0)]
    for seed in range(5):
        ims, coadder = coadd_epochs(constant=pair, seed=seed)
        for t in range(5):
            assert detected_at(coadder, ims, t, -1.2, 0.0) > 0
            assert detected_at(coadder, ims, t, 1.2, 0.0) > 0


def test_a_detection_with_one_epoch_passes():
    ims, coadder = coadd_epochs(once=[(0.0, 0.0, 1500.0, 0.3, 0.0)], fwhm=(0.7,))
    assert all(detected_at(coadder, ims, t, 0.0, 0.0) > 0 for t in range(5))
