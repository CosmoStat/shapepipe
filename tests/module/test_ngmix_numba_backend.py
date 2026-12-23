"""The numba ngmix backend computes what the stock backend computes."""

import importlib.util
from pathlib import Path

import galsim
import metacal
import metacal.metacalibration
import numpy as np
import pytest

from shapepipe.modules.ngmix_package import ngmix as sp
from shapepipe.modules.ngmix_package import numba_metacal as nm

_SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "python" / "ngmix_backend_parity.py"
_spec = importlib.util.spec_from_file_location("ngmix_backend_parity", _SCRIPT)
parity = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(parity)


@pytest.mark.parametrize("noise", ["fusion", "fixnoise"])
def test_metacal_images_match_metacal_on_a_diagonal_wcs(noise, monkeypatch):
    """The operator is esheldon/metacal's, which has no ``DECONV_FLOOR``."""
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
        img, noise_im, pim, jmat, noise, sigma_target=sigma * (1 + 2 * nm.SHEAR_STEP)
    )
    if noise == "fixnoise":
        # ngmix's fixnoise: metacal the image and the quarter-turned noise alike
        ref = {}
        for src, rot in ((img, 0), (np.rot90(noise_im, 1), 1)):
            km = metacal.metacalibration.Metacal(src, pim, wcs, galsim.Gaussian(sigma=sigma), nm.METACAL_TYPES)
            for t, im in km.get_images().items():
                ref[t] = ref.get(t, 0) + np.rot90(im, -rot)
    else:
        mc = metacal.metacal_obs(
            obs=obs, noise_filter=metacal.FusionFilter(), noise_kernel=metacal.DeltaImpulse(),
            target_psf=galsim.Gaussian(sigma=sigma, flux=float(pim.sum())), rng=rng,
            types=nm.METACAL_TYPES,
        )
        ref = {t: mc[t].image for t in nm.METACAL_TYPES}
    for i, t in enumerate(nm.METACAL_TYPES):
        assert np.abs(ims[i] - ref[t]).max() < 1e-5 * np.abs(ref[t]).max(), t


@pytest.mark.parametrize("seed", [1000, 1001, 1002])
def test_numba_fit_matches_converged_stock(seed):
    stamp, _ = parity.make_object(seed)
    stock = parity.run(stamp, "stock_tight", seed, "fusion")
    numba = parity.run(stamp, "numba", seed, "fusion")
    for t in sp.METACAL_TYPES:
        assert stock[f"{t}_flags"] == numba[f"{t}_flags"]
        if stock[f"{t}_flags"]:
            continue
        for k in ("g1", "g2"):
            assert abs(numba[f"{t}_{k}"] - stock[f"{t}_{k}"]) < 1e-3, (t, k)
        for k in ("T", "flux"):
            assert abs(numba[f"{t}_{k}"] / stock[f"{t}_{k}"] - 1) < 1e-3, (t, k)


def test_every_fit_starts_from_its_own_image(monkeypatch):
    """Each metacal type's fit starts from that type's image alone, not from
    another type's solution."""
    calls, fit = [], nm.fit_gauss

    def record(start, images, *args):
        calls.append((np.array(start), images, args[:5]))
        return fit(start, images, *args)

    monkeypatch.setattr(nm, "fit_gauss", record)
    stamp, _ = parity.make_object(1000, snr=30.0)
    # Fluxes well above the start's floor of 1.
    stamp.gals = [1e3 * g for g in stamp.gals]
    stamp.weights = [1e-6 * w for w in stamp.weights]
    parity.run(stamp, "numba", 1000, "fusion")
    gal = [c for c in calls if len(c[1]) == len(stamp.gals)]
    assert len(gal) == len(nm.METACAL_TYPES)
    for start, images, data in gal:
        np.testing.assert_array_equal(start, nm._start(nm._template_flux(images, *data)))
    assert len({start[5] for start, _, _ in gal}) == len(nm.METACAL_TYPES)


def test_faint_elliptical_objects_converge():
    """Fit failures must not select on ellipticity: faint objects at |e| 0.6
    need more LM evaluations than round bright ones, and stock converges on
    all of these."""
    for seed in range(2000, 2020):
        stamp, _ = parity.make_object(seed, snr=12.0, e=0.6)
        out = parity.run(stamp, "numba", seed, "fusion")
        assert all(out[f"{t}_flags"] == 0 for t in sp.METACAL_TYPES), seed


def test_numba_backend_rejects_other_reconvolution_kernels():
    with pytest.raises(ValueError, match="fitgauss"):
        sp.Ngmix(
            ["cat", "gal", "bkg", "psf", "wt", "flag"], "out", "-000-000", 30.0,
            "wcs", None, metacal_psf="azgauss", backend="numba",
        )


def _noise_of_the_five_images(psf, n=60):
    """Pixel variance of each metacalibrated image of white noise."""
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
    """A PSF model with pixel noise has a transform that passes close to zero.
    Dividing by it as it is makes one image noisier than the others."""
    psf = galsim.Moffat(beta=3.0, fwhm=0.75).drawImage(nx=51, ny=51, scale=0.187).array
    psf = psf + 2.0e-4 * np.random.default_rng(11).normal(size=psf.shape)
    var = _noise_of_the_five_images(psf)
    assert np.ptp(var) < 0.03 * var.mean(), var
    monkeypatch.setattr(nm, "DECONV_FLOOR", 0.0)
    var = _noise_of_the_five_images(psf)
    assert np.ptp(var) > 0.1 * var.mean(), var


def test_a_singular_fit_fails_its_own_row(monkeypatch):
    """Without flux in z, size can shrink until the z model is a point and the
    normal matrix has no inverse; such a fit is flagged and raises nothing."""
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
