"""The light of a row in the aperture, summed on its metacalibrated epochs.

Each epoch is a stamp of the sheared sky after a round Gaussian PSF of its own
size, on its own pixel grid. The sum must give the light that the aperture of
0.65 arcsec holds on the sky before the PSF, for any profile and any epoch,
fill what the mask hides with the fitted Gaussian, keep the noise it states,
and take off what the fitted centre took from the noise.
"""

import galsim
import numpy as np
import pytest

from shapepipe.modules.ngmix_package import aperture, numba_metacal
from shapepipe.modules.ngmix_package.ngmix import get_prior

SCALE = 0.187
N = 51
# epochs: reconvolution PSF sigma [arcsec], rotation [rad], scale change,
# columns flipped as MegaCam's (-1) or not, the row's centre on the stamp
# [row, col] from its middle
EPOCHS = [(0.30, 0.0, 1.0, 1, (0.0, 0.0)), (0.42, 0.7, 1.02, 1, (0.3, -0.4)),
          (0.36, -1.9, 0.99, -1, (-0.45, 0.2))]
CENTRE = (-0.05, 0.07)  # (v, u) [arcsec] of the galaxy from the row's centre


def jacobian(rot, scale, flip):
    c, s = np.cos(rot), np.sin(rot)
    return SCALE * scale * np.array([[c, -s], [s, c]]) @ np.diag([flip, 1])


def stamps(gal, epochs=EPOCHS):
    """Each epoch's image of ``gal`` placed at ``CENTRE``, and its arrays."""
    images, jacs, offsets, irr = [], [], [], []
    for sigma, rot, scale, flip, offset in epochs:
        jac = jacobian(rot, scale, flip)
        wcs = galsim.JacobianWCS(*jac.ravel())
        image = galsim.Convolve(gal.shift(CENTRE[1], CENTRE[0]), galsim.Gaussian(sigma=sigma))
        images.append(image.drawImage(
            nx=N, ny=N, wcs=wcs, offset=(offset[1], offset[0]), method="no_pixel"
        ).array)
        jacs.append(jac)
        offsets.append(offset)
        irr.append(sigma**2)
    return np.array(images), np.array(jacs), np.array(offsets), np.array(irr)


def light(gal):
    """The light of ``gal`` in the aperture on the sky before the PSF:
    SIGMA^2 / 2 pi times the integral of its transform times the aperture's."""
    n, dk = 1024, 0.025
    k = dk * (np.arange(n) - n // 2)
    k_sq = k[:, None] ** 2 + k[None, :] ** 2
    transform = gal.drawKImage(nx=n, ny=n, scale=dk).array.real
    weight = np.exp(-0.5 * aperture.SIGMA**2 * k_sq)
    return aperture.SIGMA**2 / (2 * np.pi) * np.sum(transform * weight) * dk**2


def pars(gal_sigma, g1, g2, *flux):
    """The fit's parameters of a Gaussian galaxy of ``gal_sigma`` sheared by g."""
    g_sq = g1**2 + g2**2
    T = 2 * gal_sigma**2 * (1 + g_sq) / (1 - g_sq)
    return np.array([*CENTRE, g1, g2, T, *flux])


def test_any_profile_gives_the_light_in_the_aperture():
    """An exponential disc with a bulge, on three epochs of three PSFs, grids
    and centres: no Gaussian fits it, and the sum still holds its light."""
    disk = galsim.Exponential(half_light_radius=0.45, flux=700.0).shear(g1=0.3, g2=-0.1)
    gal = disk + galsim.DeVaucouleurs(half_light_radius=0.2, flux=300.0)
    images, jacs, offsets, irr = stamps(gal)
    flux, err = aperture.fluxes(
        images, np.ones_like(images), jacs, offsets, irr, np.zeros(3, int),
        pars(0.3, 0.1, 0.0, 1000.0), np.zeros((6, 6)),
    )
    assert flux[0] == pytest.approx(light(gal), rel=1e-4)
    for e in range(3):
        one, _ = aperture.fluxes(
            images[e:e + 1], np.ones((1, N, N)), jacs[e:e + 1], offsets[e:e + 1],
            irr[e:e + 1], np.zeros(1, int), pars(0.3, 0.1, 0.0, 1000.0), np.zeros((6, 6)),
        )
        assert one[0] == pytest.approx(light(gal), rel=1e-4)


def test_masked_pixels_take_the_fitted_gaussian():
    """Where the fitted Gaussian is the galaxy, a mask over half an epoch and
    another's centre changes nothing."""
    gal = galsim.Gaussian(sigma=0.35, flux=500.0).shear(g1=0.2, g2=0.15)
    images, jacs, offsets, irr = stamps(gal)
    p = pars(0.35, 0.2, 0.15, 500.0)
    weight = np.ones_like(images)
    whole, _ = aperture.fluxes(images, weight, jacs, offsets, irr, np.zeros(3, int), p, np.zeros((6, 6)))
    weight[0, :, N // 2:] = 0
    weight[1, N // 2 - 3:N // 2 + 4, N // 2 - 3:N // 2 + 4] = 0
    masked, _ = aperture.fluxes(images, weight, jacs, offsets, irr, np.zeros(3, int), p, np.zeros((6, 6)))
    assert whole[0] == pytest.approx(light(gal), rel=1e-6)
    assert masked[0] == pytest.approx(whole[0], rel=1e-6)


@pytest.mark.parametrize("pixel", [0.168, 0.187])
def test_the_narrowest_weight_is_sampled(pixel):
    """A point source whose weight is just wide enough: the sum holds its light
    wherever its centre lies on a pixel."""
    sigma = np.sqrt(aperture.SIGMA**2 - 1.001 * aperture.MIN_VARIANCE)
    phases = np.linspace(-0.5, 0.5, 5)
    epochs = [(sigma, 0.0, pixel / SCALE, 1, (a, b)) for a in phases for b in phases]
    images, jacs, offsets, irr = stamps(galsim.Gaussian(sigma=1e-3, flux=100.0), epochs)
    for e in range(len(epochs)):
        flux, _ = aperture.fluxes(
            images[e:e + 1], np.ones((1, N, N)), jacs[e:e + 1], offsets[e:e + 1],
            irr[e:e + 1], np.zeros(1, int), pars(1e-3, 0.0, 0.0, 100.0), np.zeros((6, 6)),
        )
        assert flux[0] == pytest.approx(100.0, rel=1e-4)


@pytest.mark.parametrize("sigma", [0.64, 0.65, 0.70, 0.87])
def test_an_epoch_of_too_wide_a_psf_takes_no_part(sigma):
    """The PSF leaves a weight narrower than a pixel, or none: r is the light
    of its other epochs, and a band that has no other is NaN."""
    gal = galsim.Exponential(half_light_radius=0.4, flux=800.0)
    images, jacs, offsets, irr = stamps(gal, [*EPOCHS, *2 * [(sigma, 0.0, 1.0, 1, (0.3, 0.2))]])
    args = [images, np.ones_like(images), jacs, offsets, irr, np.array([0, 0, 0, 0, 1])]
    p, cov = pars(0.3, 0.0, 0.0, 800.0, 800.0), np.zeros((7, 7))
    with np.errstate(all="raise", under="ignore"):
        flux, err = aperture.fluxes(*args, p, cov)
    others = aperture.fluxes(*(a[:3] for a in args), p[:6], cov[:6, :6])
    assert flux[0] == others[0][0] == pytest.approx(light(gal), rel=1e-4)
    assert err[0] == others[1][0]
    assert np.isnan(flux[1]) and np.isnan(err[1])


def test_an_epoch_that_the_mask_hides_takes_no_part():
    """Where the mask leaves less than a twentieth of the aperture the sum is
    the fitted Gaussian's and its noise none: such an epoch gives no flux."""
    gal = galsim.Gaussian(sigma=0.3, flux=200.0)
    images, jacs, offsets, irr = stamps(gal, EPOCHS[:1])
    p = pars(0.3, 0.0, 0.0, 200.0)
    for first, seen in ((N // 2 + 4, True), (N // 2 + 5, False)):
        weight = np.zeros_like(images)
        weight[0, :, first:] = 1
        flux, err = aperture.fluxes(images, weight, jacs, offsets, irr, np.zeros(1, int), p, np.zeros((6, 6)))
        assert np.isfinite(flux[0]) == np.isfinite(err[0]) == seen


def test_each_band_has_its_own_epochs():
    """A Subaru epoch gives its band's flux, and r keeps its own."""
    shape = galsim.Exponential(half_light_radius=0.4).shear(g1=-0.2, g2=0.1)
    r_img, jacs, offsets, irr = stamps(shape.withFlux(800.0))
    z_img = stamps(shape.withFlux(300.0), EPOCHS[1:2])[0]
    images = np.concatenate([r_img[[0, 2]], z_img])
    band = np.array([0, 0, 1])
    flux, err = aperture.fluxes(
        images, np.ones_like(images), jacs[[0, 2, 1]], offsets[[0, 2, 1]],
        irr[[0, 2, 1]], band, pars(0.3, -0.2, 0.1, 800.0, 300.0), np.zeros((7, 7)),
    )
    np.testing.assert_allclose(flux, [light(shape.withFlux(800.0)), light(shape.withFlux(300.0))], rtol=1e-4)
    columns = aperture.columns(
        images, np.ones_like(images), jacs[[0, 2, 1]], offsets[[0, 2, 1]],
        irr[[0, 2, 1]], band,
        {"flags": 0, "pars": pars(0.3, -0.2, 0.1, 800.0, 300.0), "pars_cov": np.zeros((7, 7))},
        ["z"],
    )
    assert columns == {"flux_ap": flux[0], "flux_ap_err": err[0],
                       "flux_ap_z": flux[1], "flux_ap_err_z": err[1]}
    assert aperture.columns(images, None, None, None, None, band, {"flags": 32}, ["z"]) == {}


def test_a_mask_does_not_reweight_the_epochs():
    """White noise of a different level on each epoch: the stated error is the
    scatter, and masking most of one epoch leaves the mean where it was."""
    gal = galsim.Gaussian(sigma=0.3, flux=200.0).shear(g1=0.1, g2=0.0)
    images, jacs, offsets, irr = stamps(gal)
    p = pars(0.3, 0.1, 0.0, 200.0)
    noise = np.array([1.0, 2.0, 1.5])[:, None, None]
    weight = np.broadcast_to(noise**-2, images.shape).copy()
    masked = weight.copy()
    masked[2, :, : N // 2 + 2] = 0
    rng = np.random.default_rng(3)
    draws = {"whole": [], "masked": []}
    for _ in range(3000):
        noisy = images + noise * rng.standard_normal(images.shape)
        for key, w in (("whole", weight), ("masked", masked)):
            f, e = aperture.fluxes(noisy, w, jacs, offsets, irr, np.zeros(3, int), p, np.zeros((6, 6)))
            draws[key].append((f[0], e[0]))
    truth = light(gal)
    for key, d in draws.items():
        f, e = np.array(d).T
        if key == "whole":
            assert np.std(f) / e[0] == pytest.approx(1, abs=0.04)
        assert abs(np.mean(f) - truth) < 4 * e[0] / np.sqrt(len(f)), key


@pytest.mark.parametrize("hlr", [0.15, 0.6])
@pytest.mark.parametrize("masked", [[0, 1], [1]])
def test_the_error_under_a_mask_is_the_scatter(hlr, masked):
    """A half-plane beside a galaxy's centre is masked on both metacalibrated
    epochs, as a neighbour's is, or on one, as a chip's edge is. The Gaussian
    that fills it is fitted to the same noisy pixels, and the stated error is
    the scatter."""
    jac = jacobian(0.3, 1.0, -1)
    wcs = galsim.JacobianWCS(*jac.ravel())
    draw = dict(nx=N, ny=N, wcs=wcs, dtype=float)
    psfs = [galsim.Moffat(beta=3.0, fwhm=f).shear(g1=0.03) for f in (0.7, 0.6)]
    gal = galsim.Exponential(half_light_radius=hlr).shear(g1=0.1, g2=0.0)
    images = np.array([galsim.Convolve(gal, p).drawImage(**draw).array for p in psfs])
    psfs = [p.drawImage(**draw).array for p in psfs]
    images *= 12 / np.sqrt(np.sum(images**2))
    grid = np.arange(N) - N // 2
    u, v = np.tensordot(jac, np.meshgrid(grid, grid), 1)
    mask = np.zeros(images.shape, bool)
    mask[masked] = u > 0.15
    prior = get_prior(SCALE, np.random.RandomState(1))
    rng = np.random.default_rng(4)
    draws = []
    for _ in range(600):
        noise = rng.standard_normal((2, *images.shape))
        epochs = [
            numba_metacal.metacal_epoch(image + a, b, psf, jac)
            for image, a, b, psf in zip(images, *noise, psfs)
        ]
        noshear = np.array([e[0][0] for e in epochs])
        irr = np.array([e[1] ** 2 for e in epochs])
        weight = ~mask / np.array([e[2] for e in epochs])[:, None, None]
        fit = numba_metacal.fit_cold(
            noshear, weight, np.array([v, v]), np.array([u, u]),
            np.full(2, SCALE**2), 2 * irr, prior,
        )
        if fit["flags"] == 0:
            draws.append(np.ravel(aperture.fluxes(
                noshear, weight, np.array([jac, jac]), np.zeros((2, 2)), irr,
                np.zeros(2, int), fit["pars"], fit["pars_cov"],
            )))
    flux, err = np.array(draws).T
    scatter = np.subtract(*np.percentile(flux, [84, 16])) / 2
    assert scatter / np.median(err) == pytest.approx(1, abs=0.12)


def test_a_centre_beyond_the_stamp_gives_no_flux():
    """Only the aperture's tail lies on the pixels: no flux, whose error would
    be next to nothing."""
    images, jacs, offsets, irr = stamps(galsim.Gaussian(sigma=0.3, flux=200.0), EPOCHS[:1])
    p = pars(0.3, 0.0, 0.0, 200.0)
    p[1] = 0.187 * N / 2 + 1.0
    flux, err = aperture.fluxes(
        images, np.ones_like(images), jacs, offsets, irr, np.zeros(1, int), p, np.zeros((6, 6))
    )
    assert np.isnan(flux[0]) and np.isnan(err[0])


def test_the_centre_s_share_comes_off():
    """A round Gaussian and a round centre covariance c: the share is
    2 c / (SIGMA^2 + T / 2), and every band is scaled by one minus it."""
    gal = galsim.Gaussian(sigma=0.3, flux=100.0)
    images, jacs, offsets, irr = stamps(gal)
    p = pars(0.3, 0.0, 0.0, 100.0)
    cov = np.zeros((6, 6))
    cov[0, 0] = cov[1, 1] = 0.004
    share = 2 * 0.004 / (aperture.SIGMA**2 + p[4] / 2)
    assert aperture.centre_share(p, cov) == pytest.approx(share)
    plain, plain_err = aperture.fluxes(images, np.ones_like(images), jacs, offsets, irr, np.zeros(3, int), p, np.zeros((6, 6)))
    taken, taken_err = aperture.fluxes(images, np.ones_like(images), jacs, offsets, irr, np.zeros(3, int), p, cov)
    assert taken[0] == pytest.approx(plain[0] * (1 - share))
    assert taken_err[0] == pytest.approx(plain_err[0] * (1 - share))


def test_jax_aperture_matches_numpy_reference():
    """Fused JAX ``_aperture_fluxes_single`` matches NumPy ``aperture.fluxes`` to 1e-12."""
    import jax.numpy as jnp
    from shapepipe.modules.ngmix_package.jax_backend import _aperture_fluxes_single
    from shapepipe.modules.ngmix_package.jax_fitter import make_sky_coords

    shape = galsim.Exponential(half_light_radius=0.4).shear(g1=-0.2, g2=0.1)
    r_img, jacs, offsets, irr = stamps(shape.withFlux(800.0))
    z_img = stamps(shape.withFlux(300.0), EPOCHS[1:2])[0]
    images = np.concatenate([r_img[[0, 2]], z_img])
    jacs_b = jacs[[0, 2, 1]]
    offs_b = offsets[[0, 2, 1]]
    irr_b = irr[[0, 2, 1]]
    band = np.array([0, 0, 1], dtype=np.int32)
    weight = np.ones_like(images)
    weight[0, :, : N // 2] = 0.0
    p = pars(0.3, -0.2, 0.1, 800.0, 300.0)
    cov = np.zeros((7, 7))
    cov[0, 0], cov[1, 1], cov[0, 1], cov[1, 0] = 0.004, 0.003, 0.0005, 0.0005

    ref_f, ref_e = aperture.fluxes(images, weight, jacs_b, offs_b, irr_b, band, p, cov)
    vs, us, areas = make_sky_coords(N, jnp.asarray(jacs_b), jnp.asarray(offs_b))
    jax_f, jax_e = _aperture_fluxes_single(
        jnp.asarray(images.astype(np.float32)), jnp.asarray(weight),
        vs, us, areas, jnp.asarray(irr_b), jnp.asarray(band),
        jnp.asarray(p), jnp.asarray(cov), jnp.int32(0), 2,
    )
    np.testing.assert_allclose(np.asarray(jax_f), ref_f, rtol=1e-6)
    np.testing.assert_allclose(np.asarray(jax_e), ref_e, rtol=1e-6)
    jax_f64, jax_e64 = _aperture_fluxes_single(
        jnp.asarray(images), jnp.asarray(weight),
        vs, us, areas, jnp.asarray(irr_b), jnp.asarray(band),
        jnp.asarray(p), jnp.asarray(cov), jnp.int32(0), 2,
    )
    np.testing.assert_allclose(np.asarray(jax_f64), ref_f, rtol=1e-12)
    np.testing.assert_allclose(np.asarray(jax_e64), ref_e, rtol=1e-12)

