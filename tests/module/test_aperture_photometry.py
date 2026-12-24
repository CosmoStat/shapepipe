"""Tests of the apertures laid on a coadd for each metacalibrated image."""

import galsim
import numpy as np
import pytest

from shapepipe.modules.aperture_photometry_package import apertures
from shapepipe.modules.aperture_photometry_package.aperture_photometry import (
    PSF_CELLS,
    nearest_star_psfs,
    sky_level,
)
from shapepipe.modules.ngmix_package.batches import shear_matrices
from shapepipe.modules.tractor_package.tile import cell_index

PIXEL = 0.1857
SIGMA = 0.65 / PIXEL
SIDE = 161
PSFS = {"u": (0.95, 0.04), "r": (0.72, -0.05), "i": (1.15, 0.03)}
RED = {"u": 0.05, "r": 0.5, "i": 0.65}


def psf(band):
    fwhm, g = PSFS[band]
    return galsim.Moffat(beta=3, fwhm=fwhm).shear(g1=g, g2=-g / 2)


def flux(profile, band, xy, cov):
    """The aperture flux of ``profile`` drawn at ``xy`` from the middle."""
    image = galsim.Convolve(profile, psf(band)).drawImage(
        nx=SIDE, ny=SIDE, scale=PIXEL, offset=tuple(xy), dtype=float
    ).array
    stamp = psf(band).drawImage(nx=41, ny=41, scale=PIXEL, dtype=float).array
    psf_k = apertures.psf_transforms(stamp[None])
    x, y = (SIDE - 1) / 2 + np.asarray(xy)[:, None]
    return apertures.aperture_fluxes(
        image, np.ones_like(image), x, y, np.zeros(1, int), psf_k,
        apertures.weight_transforms(psf_k, cov),
    )[0][0]


def galaxy(band, gradient):
    red = RED[band] if gradient else 0.4
    disk = galsim.Exponential(half_light_radius=0.5).shear(g1=0.35, g2=0.1)
    bulge = galsim.DeVaucouleurs(half_light_radius=0.25)
    return disk * (1 - red) + bulge * red


@pytest.mark.parametrize("gradient", [False, True])
def test_opposite_aperture_is_a_sheared_sky(gradient):
    """An aperture sheared the opposite way gives a sheared sky's fluxes, and
    only a galaxy with a color gradient changes color."""
    xy = np.array([0.31, -0.22])
    mags = []
    for matrix in shear_matrices():
        here = [
            flux(galaxy(b, gradient), b, xy,
                 SIGMA**2 * np.linalg.inv(matrix.T @ matrix))
            for b in PSFS
        ]
        sheared = [
            flux(galaxy(b, gradient).transform(*matrix.ravel()), b,
                 matrix @ xy, SIGMA**2 * np.eye(2))
            for b in PSFS
        ]
        np.testing.assert_allclose(here, sheared, rtol=1e-6)
        mags.append(-2.5 * np.log10(here))
    color = np.array(mags)[:, 0] - np.array(mags)[:, 2]
    change = np.abs(color - color[0]).max()
    assert change > 1e-3 if gradient else change < 1e-5


def test_neighbours_are_taken_out():
    """Two Gaussian galaxies keep the fluxes they have alone, in every band."""
    shapes = np.array([[[0.09, 0.02], [0.02, 0.04]], [[0.16, 0], [0, 0.25]]])
    xy = np.array([[0.0, 0.0], [1.1, 0.4]]) / PIXEL
    profiles = [
        galsim.Gaussian(sigma=1).transform(*np.linalg.cholesky(q).ravel())
        for q in shapes
    ]
    for band, ratio in (("u", 3.0), ("i", 0.5)):
        light = [1.0, ratio]
        alone = [
            flux(p.withFlux(f), band, at, SIGMA**2 * np.eye(2))
            for p, f, at in zip(profiles, light, xy)
        ]
        both = np.array([
            sum(
                flux(p.withFlux(f).shift(*(PIXEL * (q - at))), band, at,
                     SIGMA**2 * np.eye(2))
                for p, f, q in zip(profiles, light, xy)
            )
            for at in xy
        ])
        i, j, share = apertures.neighbours(
            xy * PIXEL, shapes, SIGMA * PIXEL
        )
        own, var = apertures.separate(
            both, np.ones(2), i, j, share, np.zeros(len(i))
        )
        np.testing.assert_allclose(own, alone, rtol=2e-4)
        assert np.all(var > 1)


def test_missing_light_and_noise():
    """The share on missing pixels, and the error, are those of the weights."""
    stamp = psf("r").drawImage(nx=41, ny=41, scale=PIXEL, dtype=float).array
    psf_k = apertures.psf_transforms(stamp[None])
    weight_k = apertures.weight_transforms(psf_k, SIGMA**2 * np.eye(2))
    rng = np.random.default_rng(1)
    noise = rng.normal(0, 2, (1000, 1000))
    ivar = np.full_like(noise, 0.25)
    x, y = rng.uniform(40, 960, (2, 3000))
    x[0], y[0] = 499.5, 500.0
    ivar[:, 500:] = 0
    f, v, missing = apertures.aperture_fluxes(
        noise, ivar, x, y, np.zeros(3000, int), psf_k, weight_k
    )
    assert missing[0] == pytest.approx(0.5, abs=0.01)
    whole = x < 460
    assert np.all(missing[whole] == 0) and np.all(missing[x > 540] > 0.999)
    assert np.std(f[whole] / np.sqrt(v[whole])) == pytest.approx(1, abs=0.06)


def test_zero_is_read_between_the_galaxies():
    """A flat sky under galaxies comes out as its light in the aperture."""
    rng = np.random.default_rng(4)
    side, level = 2000, 0.02
    x, y = rng.uniform(100, side - 100, (2, 150))
    yy, xx = np.mgrid[:side, :side]
    image = level + 0.05 * rng.standard_normal((side, side))
    for a, b in zip(x, y):
        image += np.exp(-0.5 * ((xx - a) ** 2 + (yy - b) ** 2) / 3**2)
    stamp = np.exp(-0.5 * (np.arange(-20, 21) ** 2) / 2**2)
    psf_k = apertures.psf_transforms(np.outer(stamp, stamp)[None])
    psf_k = np.repeat(psf_k, PSF_CELLS**2, axis=0)
    sky = sky_level(image, np.full_like(image, 0.05**-2), x, y, psf_k)
    expected = 2 * np.pi * SIGMA**2 * level
    assert abs(sky / expected - 1) < 0.1


def test_stars_keep_their_flux_where_the_seeing_changes():
    """Half a coadd has another PSF, and faint stars are left out of it."""
    rng = np.random.default_rng(5)
    side, noise = 2000, 0.05
    x, y = rng.uniform(60, side - 60, (2, 400))
    true = np.where(np.arange(400) < 300, 400.0, 5.0)
    width = np.where(x < side / 2, 1.6, 2.1)
    image = noise * rng.standard_normal((side, side))
    for a, b, f, s in zip(x, y, true, width):
        i, j = int(a) - 40, int(b) - 40
        yy, xx = np.mgrid[j:j + 81, i:i + 81]
        image[j:j + 81, i:i + 81] += f / (2 * np.pi * s**2) * np.exp(
            -0.5 * ((xx - a) ** 2 + (yy - b) ** 2) / s**2
        )
    ivar = np.full_like(image, noise**-2)
    psf, used, _ = nearest_star_psfs(image, ivar, x, y)
    assert len(used) < 320  # a few faint ones lie beside a bright one
    psf_k = apertures.psf_transforms(psf)
    flux, _, _ = apertures.aperture_fluxes(
        image, ivar, x, y, cell_index(x, y, image.shape, PSF_CELLS), psf_k,
        apertures.weight_transforms(psf_k, SIGMA**2 * np.eye(2)),
    )
    far = (true > 5) & (np.abs(x - side / 2) > 300)
    apart = np.hypot(x[:, None] - x, y[:, None] - y) + 1e9 * np.eye(400)
    alone = far & (apart.min(axis=1) > 48)
    ratio = flux[alone] / true[alone]
    assert alone.sum() > 40
    assert np.std(ratio) < 0.02 and abs(np.mean(ratio) - 1) < 0.01
