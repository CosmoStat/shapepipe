"""The JAX backend reproduces the stock ngmix metacal fit on synthetic stamps."""

import numpy as np
import pytest

from shapepipe.modules.ngmix_package.batches import FIT_FAILED, fit_one
from shapepipe.modules.ngmix_package.ngmix import (
    METACAL_TYPES,
    ObjectJob,
    Postage_stamp,
    get_prior,
    make_backend,
    stamp_pixel_scale,
)
from shapepipe.testing.simulate import make_data

pytestmark = pytest.mark.usefixtures("small_jax_batches")


def _job(seed, shear, n_epochs, noise=1e-5, psf_shear=(0.0, 0.0)):
    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=np.random.RandomState(seed), shear=shear, noise=noise,
        n_epochs=n_epochs, img_size=51, psf_shear=psf_shear,
    )
    stamp = Postage_stamp(bkg_sub=False)
    stamp.gals, stamp.psfs, stamp.weights, stamp.flags, stamp.jacobs = (
        gals, psfs, weights, flags, jacobs,
    )
    stamp.ra, stamp.dec = [150.0] * n_epochs, [2.0] * n_epochs
    stamp.ccd = 4
    stamp.epoch_names = [f"200000{k}-{k + 3}" for k in range(n_epochs)]
    rng = np.random.RandomState(seed)
    prior = get_prior(stamp_pixel_scale(stamp.jacobs), rng)
    return ObjectJob(seed, 0, stamp, prior, rng)


@pytest.mark.parametrize("metacal_noise", ["fusion", "fixnoise"])
def test_jax_matches_stock(metacal_noise):
    kwargs = dict(centroid_source="hsm", metacal_noise=metacal_noise,
                  metacal_psf="fitgauss")
    shear = (0.02, -0.01)
    jobs = [_job(s, shear, n) for s, n in ((1, 3), (2, 2), (3, 5))]
    stock = make_backend("stock", **kwargs).fit(
        [_job(j.obj_id, shear, len(j.stamp.gals)) for j in jobs]
    )
    fast = make_backend("jax", **kwargs).fit(jobs)
    for (s_res, s_reconv, s_orig), (j_res, j_reconv, j_orig) in zip(stock, fast):
        for name in METACAL_TYPES:
            assert j_res[name]["flags"] == 0
            np.testing.assert_allclose(j_res[name]["g"], s_res[name]["g"],
                                       atol=2e-4)
            np.testing.assert_allclose(j_res[name]["T"], s_res[name]["T"],
                                       rtol=2e-3)
        for res in (s_res, j_res):
            res["R11"] = (res["1p"]["g"][0] - res["1m"]["g"][0]) / 0.02
        np.testing.assert_allclose(j_res["R11"], s_res["R11"], atol=5e-3)
        np.testing.assert_allclose(j_reconv["T_psf"], s_reconv["T_psf"],
                                   rtol=1e-3)
        np.testing.assert_allclose(j_orig["T_psf"], s_orig["T_psf"], rtol=1e-3)
        np.testing.assert_allclose(j_orig["g_psf"], s_orig["g_psf"], atol=5e-5)
        assert j_reconv["n_epoch"] == s_reconv["n_epoch"]


def test_a_fit_that_does_not_converge_has_no_values():
    """Its flag and step count only, as the numba engine's, so that its
    catalogue entries are NaN on both."""
    out = {"flags": np.array([[1]]), "niter": np.array([[100]]),
           "pars": np.ones((1, 1, 6)), "pars_cov": np.ones((1, 1, 6, 6)),
           "s2n": np.ones((1, 1))}
    assert fit_one(out, 0, 0) == {"flags": FIT_FAILED, "nfev": 100}


def test_jax_matches_numba_with_metacal_psf_min_fwhm():
    """JAX and Numba backends agree when METACAL_PSF_MIN_FWHM floors a sharp epoch."""
    import galsim
    from shapepipe.modules.ngmix_package.per_image_detection import FWHM_TO_SIGMA

    dim, scale = 51, 0.187
    wcs = galsim.JacobianWCS(-scale, 0.0, 0.0, scale)
    gal = galsim.Exponential(half_light_radius=0.25).shear(g1=0.12, g2=-0.05)
    fwhms = (0.335, 0.72)
    gals, psfs, weights, flags, jacobs = [], [], [], [], []
    cen = (dim - 1) / 2.0
    for fw in fwhms:
        psf = galsim.Moffat(beta=2.5, fwhm=fw)
        pim = psf.drawImage(nx=dim, ny=dim, wcs=wcs, method="auto").array.astype(np.float64)
        gim = galsim.Convolve(gal, psf).drawImage(
            nx=dim, ny=dim, wcs=wcs, method="auto"
        ).array.astype(np.float64)
        gals.append(gim)
        psfs.append(pim)
        weights.append(np.full((dim, dim), 1e4, dtype=np.float64))
        flags.append(np.zeros((dim, dim), dtype=np.int32))
        jacobs.append(wcs)

    def build_job(seed):
        stamp = Postage_stamp(bkg_sub=False)
        stamp.gals, stamp.psfs = [g.copy() for g in gals], [p.copy() for p in psfs]
        stamp.weights, stamp.flags, stamp.jacobs = (
            [w.copy() for w in weights], [f.copy() for f in flags], [j.copy() for j in jacobs]
        )
        stamp.ra, stamp.dec = [150.0, 150.0], [2.0, 2.0]
        stamp.ccd = 4
        stamp.epoch_names = ["2000000-1", "2000001-2"]
        rng = np.random.RandomState(seed)
        prior = get_prior(stamp_pixel_scale(stamp.jacobs), rng)
        return ObjectJob(seed, 0, stamp, prior, rng)

    min_fwhm = 0.55
    kwargs = dict(
        centroid_source="hsm", blend_handling="none", metacal_noise="fusion",
        metacal_psf="fitgauss", metacal_psf_min_fwhm=min_fwhm,
    )
    nb_res, nb_reconv, _ = make_backend("numba", **kwargs).fit([build_job(7)])[0]
    jx_res, jx_reconv, _ = make_backend("jax", **kwargs).fit([build_job(7)])[0]
    nb_def, nb_def_reconv, _ = make_backend(
        "numba", **{**kwargs, "metacal_psf_min_fwhm": 0.0}
    ).fit([build_job(7)])[0]

    assert nb_reconv["T_psf"] > nb_def_reconv["T_psf"]
    assert nb_reconv["T_psf"] > 2.0 * (min_fwhm * FWHM_TO_SIGMA) ** 2
    np.testing.assert_allclose(jx_reconv["T_psf"], nb_reconv["T_psf"], rtol=1e-5)
    for name in METACAL_TYPES:
        assert jx_res[name]["flags"] == 0 and nb_res[name]["flags"] == 0
        np.testing.assert_allclose(jx_res[name]["g"], nb_res[name]["g"], atol=1e-4)
        np.testing.assert_allclose(jx_res[name]["T"], nb_res[name]["T"], rtol=1e-3)
