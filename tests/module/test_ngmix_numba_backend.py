"""Tests for the numba FusionFilter metacalibration engine."""

import galsim
import metacal
import metacal.metacalibration
import numpy as np
import pytest

from shapepipe.modules.ngmix_package import ngmix as sp
from shapepipe.modules.ngmix_package import numba_metacal as nm


def _synthetic_stamp(seed, snr=30.0, e=0.2, n_epochs=3):
    rng = np.random.RandomState(seed)
    dim, scale = 51, 0.187
    wcs = galsim.JacobianWCS(-scale, 0.0, 0.0, scale)
    psf = galsim.Moffat(beta=2.5, fwhm=0.7).shear(g1=0.03, g2=-0.02)
    gal = galsim.Convolve(
        galsim.Exponential(half_light_radius=0.4).shear(g1=e, g2=0.0), psf
    )
    pim = psf.drawImage(nx=dim, ny=dim, wcs=wcs).array
    clean = gal.drawImage(nx=dim, ny=dim, wcs=wcs).array
    sigma = np.sqrt((clean ** 2).sum()) / (snr / np.sqrt(n_epochs))
    stamp = sp.Postage_stamp(bkg_sub=False)
    for k in range(n_epochs):
        stamp.gals.append(clean + rng.normal(scale=sigma, size=(dim, dim)))
        stamp.weights.append(np.full((dim, dim), 1.0 / sigma ** 2))
        stamp.flags.append(np.zeros((dim, dim), dtype=np.int32))
        stamp.psfs.append(pim.copy())
        stamp.jacobs.append(wcs)
        stamp.offsets.append(np.zeros(2))
        stamp.bkg_rms.append(np.full((dim, dim), sigma))
        stamp.epoch_names.append(f"exp-{k}")
    return stamp


def test_metacal_images_match_metacal_on_a_diagonal_wcs(monkeypatch):
    """The operator matches esheldon/metacal when ``DECONV_FLOOR`` is 0."""
    monkeypatch.setattr(nm, "DECONV_FLOOR", 0.0)
    dim, scale = 51, 0.187
    wcs = galsim.JacobianWCS(-scale, 0.0, 0.0, scale * 0.98)
    psf = galsim.Moffat(beta=2.5, fwhm=0.7).shear(g1=0.03, g2=-0.02)
    pim = psf.drawImage(nx=dim, ny=dim, wcs=wcs).array
    rng = np.random.RandomState(3)
    gal = galsim.Convolve(galsim.Exponential(half_light_radius=0.5).shear(g1=0.2, g2=0.1), psf)
    img = gal.drawImage(nx=dim, ny=dim, wcs=wcs).array + rng.normal(scale=0.01, size=(dim, dim))
    noise_im = rng.normal(scale=0.01, size=(dim, dim))
    cen = (dim - 1) / 2
    obs = sp.ngmix.Observation(
        img, weight=np.full((dim, dim), 1e4),
        jacobian=sp.ngmix.Jacobian(row=cen, col=cen, wcs=wcs),
        psf=sp.ngmix.Observation(pim, jacobian=sp.ngmix.Jacobian(row=cen, col=cen, wcs=wcs)),
        noise=noise_im,
    )
    sigma = 0.5
    jmat = np.array([[-scale, 0.0], [0.0, scale * 0.98]])
    ims, _, _ = nm.metacal_epoch(
        img, noise_im, pim, jmat, sigma_target=sigma * (1 + 2 * nm.SHEAR_STEP)
    )
    mc = metacal.metacal_obs(
        obs=obs, noise_filter=metacal.FusionFilter(), noise_kernel=metacal.DeltaImpulse(),
        target_psf=galsim.Gaussian(sigma=sigma, flux=float(pim.sum())), rng=rng,
        types=nm.METACAL_TYPES,
    )
    ref = {t: mc[t].image for t in nm.METACAL_TYPES}
    assert np.abs(ims[0] - ref["noshear"]).max() < 1e-5 * np.abs(ref["noshear"]).max()
    gal_only, _, _ = nm.metacal_epoch(
        img, np.zeros_like(noise_im), pim, jmat,
        sigma_target=sigma * (1 + 2 * nm.SHEAR_STEP),
    )
    mc0 = metacal.metacalibration.Metacal(
        img, pim, wcs, galsim.Gaussian(sigma=sigma), nm.METACAL_TYPES
    ).get_images()
    for i, t in enumerate(nm.METACAL_TYPES):
        assert np.abs(gal_only[i] - mc0[t]).max() < 1e-5 * np.abs(mc0[t]).max(), t
        e_numba = np.sum((ims[i] - gal_only[i]) ** 2)
        e_ref = np.sum((ref[t] - mc0[t]) ** 2)
        assert abs(e_numba / e_ref - 1.0) < 0.05, (t, e_numba, e_ref)


def test_every_fit_starts_from_its_own_image(monkeypatch):
    """Each metacal type's fit starts from that type's image alone."""
    calls, fit = [], nm.fit_gauss

    def record(start, images, *args):
        calls.append((np.array(start), images, args[:5]))
        return fit(start, images, *args)

    monkeypatch.setattr(nm, "fit_gauss", record)
    stamp = _synthetic_stamp(1000, snr=30.0)
    stamp.gals = [1e3 * g for g in stamp.gals]
    stamp.weights = [1e-6 * w for w in stamp.weights]
    stamp.bkg_rms = [1e3 * b for b in stamp.bkg_rms]
    rng = np.random.RandomState(1000)
    sp.do_ngmix_metacal(stamp, sp.get_prior(0.187, rng), rng)
    gal = [c for c in calls if len(c[1]) == len(stamp.gals)]
    assert len(gal) == len(nm.METACAL_TYPES)
    for start, images, data in gal:
        np.testing.assert_array_equal(start, nm._start(nm._template_flux(images, *data)))
    assert len({start[5] for start, _, _ in gal}) == len(nm.METACAL_TYPES)


def test_faint_elliptical_objects_converge():
    """Faint elliptical objects at S/N=12, |e|=0.6 converge on all five types."""
    for seed in range(2000, 2020):
        stamp = _synthetic_stamp(seed, snr=12.0, e=0.6)
        rng = np.random.RandomState(seed)
        res, _, _ = sp.do_ngmix_metacal(stamp, sp.get_prior(0.187, rng), rng)
        assert all(res[t]["flags"] == 0 for t in sp.METACAL_TYPES), seed


def _noise_of_the_five_images(psf, n=60):
    rng = np.random.default_rng(5)
    jac = np.eye(2) * 0.187
    images = [
        nm.metacal_epoch(rng.normal(size=psf.shape), rng.normal(size=psf.shape), psf, jac)[0]
        for _ in range(n)
    ]
    return np.var(images, axis=(0, 2, 3))


def test_the_five_images_are_equally_noisy_where_the_psf_transform_nearly_vanishes(
    monkeypatch,
):
    psf = galsim.Moffat(beta=3.0, fwhm=0.75).drawImage(nx=51, ny=51, scale=0.187).array
    psf = psf + 2.0e-4 * np.random.default_rng(11).normal(size=psf.shape)
    var = _noise_of_the_five_images(psf)
    assert np.ptp(var) < 0.03 * var.mean(), var
    monkeypatch.setattr(nm, "DECONV_FLOOR", 0.0)
    var = _noise_of_the_five_images(psf)
    assert np.ptp(var) > 0.1 * var.mean(), var


@pytest.mark.parametrize("dim", [51, 48])
def test_fusion_added_noise_moves_with_the_galaxy(dim):
    """FusionFilter's added white noise is sheared with the galaxy on patches and stamps."""
    scale = 0.187
    cen = (dim - 1) / 2.0
    dx, dy = 8.0, 6.0
    jmat = np.array([[-scale, 0.0], [0.0, scale]])
    wcs = galsim.JacobianWCS(-scale, 0.0, 0.0, scale)
    psf = galsim.Moffat(beta=2.5, fwhm=0.7).shear(g1=0.05, g2=-0.04)
    pim = psf.drawImage(nx=dim, ny=dim, wcs=wcs).array
    yy, xx = np.mgrid[:dim, :dim]
    blob = np.exp(-0.5 * ((yy - (cen + dy)) ** 2 + (xx - (cen + dx)) ** 2) / 1.5 ** 2)
    ims, _, _ = nm.metacal_epoch(np.zeros((dim, dim)), blob, pim, jmat)

    def centroid(im):
        w = im * im
        s = w.sum()
        return float((w * xx).sum() / s), float((w * yy).sum() / s)

    x1p, y1p = centroid(ims[1])
    x1m, y1m = centroid(ims[2])
    assert abs((x1p - x1m) - 2.0 * nm.SHEAR_STEP * dx) < 0.03, (x1p - x1m)
    assert abs((y1p - y1m) + 2.0 * nm.SHEAR_STEP * dy) < 0.03, (y1p - y1m)

    x2p, y2p = centroid(ims[3])
    x2m, y2m = centroid(ims[4])
    assert abs((x2p - x2m) + 2.0 * nm.SHEAR_STEP * dy) < 0.03, (x2p - x2m)
    assert abs((y2p - y2m) + 2.0 * nm.SHEAR_STEP * dx) < 0.03, (y2p - y2m)

    import jax
    jax.config.update("jax_enable_x64", True)
    from shapepipe.modules.ngmix_package.jax_metacal import make_batched_metacal_fn

    mcal_jax = make_batched_metacal_fn(stamp_size=dim, fp32=False)
    z = np.zeros((1, 1, dim, dim))
    jims, *_ = mcal_jax(z, blob[None, None], pim[None, None], np.ones_like(z), jmat[None, None])
    np.testing.assert_allclose(np.asarray(jims[0, :, 0]), ims, rtol=1e-6, atol=1e-8)


def test_a_singular_fit_fails_its_own_row(monkeypatch):
    v, u = np.mgrid[-5:6, -5:6] * 0.187
    images, weights = np.zeros((1, 11, 11)), np.ones((1, 11, 11))
    start = np.array([0.0, 0.0, 0.0, 0.0, 0.25, 1.0])
    monkeypatch.setattr(
        nm, "_lm",
        lambda *_: (start, True, 9, 100.0, np.full((6, 6), 1e20), np.ones(1), np.ones(1)),
    )
    res = nm.fit_gauss(
        start, images, weights, v[None], u[None], np.array([0.035]),
        np.array([0.3]), sp.get_prior(0.187, np.random.RandomState(1)),
    )
    assert res == {"flags": nm.FIT_FAILED, "nfev": 9}
