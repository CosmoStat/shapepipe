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
        # noshear is identical; sheared images shear the added white noise with
        # the galaxy (whereas esheldon/metacal shears it opposite), so noshear
        # and the galaxy-only signal match pixel-for-pixel and the added-noise
        # energy matches on all five types.
        assert np.abs(ims[0] - ref["noshear"]).max() < 1e-5 * np.abs(ref["noshear"]).max()
        gal_only, _, _ = nm.metacal_epoch(
            img, np.zeros_like(noise_im), pim, jmat, noise,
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
        return
    for i, t in enumerate(nm.METACAL_TYPES):
        assert np.abs(ims[i] - ref[t]).max() < 1e-5 * np.abs(ref[t]).max(), t


@pytest.mark.parametrize("seed", [1000, 1001, 1002])
@pytest.mark.parametrize("noise", ["fixnoise", "fusion"])
def test_numba_fit_matches_converged_stock(seed, noise):
    stamp, _ = parity.make_object(seed)
    stock = parity.run(stamp, "stock_tight", seed, noise)
    numba = parity.run(stamp, "numba", seed, noise)
    # Under fixnoise all five images match esheldon/ngmix; under fusion
    # noshear matches identically while sheared images shear the added white
    # noise with the galaxy rather than opposite to it.
    types = sp.METACAL_TYPES if noise == "fixnoise" else ("noshear",)
    for t in types:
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


@pytest.mark.parametrize("dim", [51, 48])
def test_fusion_added_noise_moves_with_the_galaxy(dim):
    """FusionFilter's added white noise is sheared with the galaxy so it stays
    locked to an off-centre galaxy on patches and recut stamps, while its
    quarter-turned PSF filter still cancels the sky noise's shear anisotropy."""
    scale = 0.187
    cen = (dim - 1) / 2.0
    dx, dy = 8.0, 6.0
    jmat = np.array([[-scale, 0.0], [0.0, scale]])
    wcs = galsim.JacobianWCS(-scale, 0.0, 0.0, scale)
    psf = galsim.Moffat(beta=2.5, fwhm=0.7).shear(g1=0.05, g2=-0.04)
    pim = psf.drawImage(nx=dim, ny=dim, wcs=wcs).array
    yy, xx = np.mgrid[:dim, :dim]
    blob = np.exp(-0.5 * ((yy - (cen + dy)) ** 2 + (xx - (cen + dx)) ** 2) / 1.5 ** 2)
    ims, _, _ = nm.metacal_epoch(np.zeros((dim, dim)), blob, pim, jmat, mode="fusion")

    def centroid(im):
        w = im * im
        s = w.sum()
        return float((w * xx).sum() / s), float((w * yy).sum() / s)

    # With jmat = diag(-scale, +scale), sky shear +g1 stretches x by (1+g1) and
    # compresses y by (1-g1); sky shear +g2 shifts (dx, dy) by (-g2*dy, -g2*dx).
    x1p, y1p = centroid(ims[1])
    x1m, y1m = centroid(ims[2])
    assert abs((x1p - x1m) - 2.0 * nm.SHEAR_STEP * dx) < 0.03, (x1p - x1m)
    assert abs((y1p - y1m) + 2.0 * nm.SHEAR_STEP * dy) < 0.03, (y1p - y1m)

    x2p, y2p = centroid(ims[3])
    x2m, y2m = centroid(ims[4])
    assert abs((x2p - x2m) + 2.0 * nm.SHEAR_STEP * dy) < 0.03, (x2p - x2m)
    assert abs((y2p - y2m) + 2.0 * nm.SHEAR_STEP * dx) < 0.03, (y2p - y2m)

    # JAX engine computes the same five images (covers both odd-N and even-N frac phase).
    import jax
    jax.config.update("jax_enable_x64", True)
    from shapepipe.modules.ngmix_package.jax_metacal import make_batched_metacal_fn

    mcal_jax = make_batched_metacal_fn(stamp_size=dim, mode="fusion", fp32=False)
    z = np.zeros((1, 1, dim, dim))
    jims, *_ = mcal_jax(z, blob[None, None], pim[None, None], np.ones_like(z), jmat[None, None])
    np.testing.assert_allclose(np.asarray(jims[0, :, 0]), ims, rtol=1e-6, atol=1e-8)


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


def test_metacal_psf_min_fwhm_floors_sharp_and_preserves_wide_exposures():
    """Per-exposure target PSF floor widens only exposures sharper than the floor,
    leaves default 0.0 and wider exposures bit-for-bit unchanged, and cuts sharp
    undersampled aliasing bias."""
    from shapepipe.modules.ngmix_package.per_image_detection import FWHM_TO_SIGMA

    dim, scale = 51, 0.187
    jmat = np.array([[-scale, 0.0], [0.0, scale]], dtype=np.float64)
    wcs = galsim.JacobianWCS(-scale, 0.0, 0.0, scale)
    psf_sharp = galsim.Moffat(beta=2.5, fwhm=0.335).drawImage(
        nx=dim, ny=dim, wcs=wcs, method="auto"
    ).array.astype(np.float64)
    psf_wide = galsim.Moffat(beta=2.5, fwhm=0.72).drawImage(
        nx=dim, ny=dim, wcs=wcs, method="auto"
    ).array.astype(np.float64)
    gal = galsim.Exponential(half_light_radius=0.15)
    im_sharp = galsim.Convolve(
        gal, galsim.Moffat(beta=2.5, fwhm=0.335)
    ).drawImage(nx=dim, ny=dim, wcs=wcs, method="auto").array.astype(np.float64)
    im_wide = galsim.Convolve(
        gal, galsim.Moffat(beta=2.5, fwhm=0.72)
    ).drawImage(nx=dim, ny=dim, wcs=wcs, method="auto").array.astype(np.float64)
    zero = np.zeros_like(im_sharp)

    min_fwhm = 0.55
    min_sig = min_fwhm * FWHM_TO_SIGMA

    # 0.0 default is bit-for-bit identical to omitting min_sigma_target
    ims_s0, sig_s0, nvf_s0 = nm.metacal_epoch(im_sharp, zero, psf_sharp, jmat, mode="fusion")
    ims_s0b, sig_s0b, nvf_s0b = nm.metacal_epoch(
        im_sharp, zero, psf_sharp, jmat, mode="fusion", min_sigma_target=0.0
    )
    np.testing.assert_array_equal(ims_s0, ims_s0b)
    assert sig_s0 == sig_s0b and nvf_s0 == nvf_s0b
    assert sig_s0 < min_sig

    # Sharp exposure is floored to min_sig
    ims_sf, sig_sf, _ = nm.metacal_epoch(
        im_sharp, zero, psf_sharp, jmat, mode="fusion", min_sigma_target=min_sig
    )
    assert sig_sf == pytest.approx(min_sig, rel=1e-12)
    assert not np.array_equal(ims_s0, ims_sf)

    # Wide exposure is bit-for-bit identical under the same floor
    ims_w0, sig_w0, nvf_w0 = nm.metacal_epoch(im_wide, zero, psf_wide, jmat, mode="fusion")
    ims_wf, sig_wf, nvf_wf = nm.metacal_epoch(
        im_wide, zero, psf_wide, jmat, mode="fusion", min_sigma_target=min_sig
    )
    assert sig_w0 > min_sig
    np.testing.assert_array_equal(ims_w0, ims_wf)
    assert sig_w0 == sig_wf and nvf_w0 == nvf_wf

    # Noiseless aliasing m on the sharp 0.38" exposure drops by > 50% under a 0.55" floor
    prior = sp.get_prior(scale, np.random.RandomState(42))
    cen = (dim - 1) / 2.0
    wt = np.full((dim, dim), 1e6, dtype=np.float64)

    def measure_m(floor_fwhm):
        g_vals, r_vals = [], []
        for sgn in (+1.0, -1.0):
            g_true = 0.02 * sgn
            im_g = galsim.Convolve(
                gal.shear(g1=g_true, g2=0.0), galsim.Moffat(beta=2.5, fwhm=0.335)
            ).drawImage(nx=dim, ny=dim, wcs=wcs, method="auto").array.astype(np.float64)
            obs = sp.ngmix.Observation(
                im_g, weight=wt, noise=zero,
                jacobian=sp.ngmix.Jacobian(row=cen, col=cen, wcs=wcs),
                psf=sp.ngmix.Observation(
                    psf_sharp, jacobian=sp.ngmix.Jacobian(row=cen, col=cen, wcs=wcs)
                ),
            )
            ol = sp.ngmix.ObsList()
            ol.append(obs)
            res, reconv, _ = nm.metacal_fit(
                ol, prior, "fusion", metacal_psf_min_fwhm=floor_fwhm
            )
            if floor_fwhm > 0.0:
                assert reconv[0][0]["T"] == pytest.approx(2.0 * min_sig * min_sig, rel=1e-12)
            g_vals.append(res["noshear"]["g"][0])
            r_vals.append((res["1p"]["g"][0] - res["1m"]["g"][0]) / (2.0 * nm.SHEAR_STEP))
        g_est = (g_vals[0] - g_vals[1]) / (r_vals[0] + r_vals[1])
        return g_est / 0.02 - 1.0

    m_def = measure_m(0.0)
    m_fl = measure_m(min_fwhm)
    assert m_def < -0.010
    assert abs(m_fl) < 0.5 * abs(m_def)
