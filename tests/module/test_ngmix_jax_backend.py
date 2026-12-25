"""The JAX backend reproduces the numba ngmix metacal fit on synthetic stamps."""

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
    gals, psfs, _, weights, flags, jacobs, centers = make_data(
        rng=np.random.RandomState(seed), shear=shear, noise=noise,
        n_epochs=n_epochs, img_size=51, psf_shear=psf_shear,
        return_centers=True,
    )
    stamp = Postage_stamp(bkg_sub=False)
    stamp.gals, stamp.psfs, stamp.weights, stamp.flags, stamp.jacobs = (
        gals, psfs, weights, flags, jacobs,
    )
    stamp.offsets = [np.array([c.y - 26.0, c.x - 26.0]) for c in centers]
    stamp.ra, stamp.dec = [150.0] * n_epochs, [2.0] * n_epochs
    stamp.ccd = 4
    stamp.epoch_names = [f"200000{k}-{k + 3}" for k in range(n_epochs)]
    rng = np.random.RandomState(seed)
    prior = get_prior(stamp_pixel_scale(stamp.jacobs), rng)
    return ObjectJob(seed, 0, stamp, prior, rng)


def test_jax_matches_numba():
    shear = (0.02, -0.01)
    jobs = [_job(s, shear, n) for s, n in ((1, 3), (2, 2), (3, 5))]
    ref = make_backend("numba").fit(
        [_job(j.obj_id, shear, len(j.stamp.gals)) for j in jobs]
    )
    fast = make_backend("jax").fit(jobs)
    for (r_res, r_reconv, r_orig), (j_res, j_reconv, j_orig) in zip(ref, fast):
        for name in METACAL_TYPES:
            assert j_res[name]["flags"] == 0
            np.testing.assert_allclose(j_res[name]["g"], r_res[name]["g"], atol=1e-4)
            np.testing.assert_allclose(j_res[name]["T"], r_res[name]["T"], rtol=1e-3)
        for res in (r_res, j_res):
            res["R11"] = (res["1p"]["g"][0] - res["1m"]["g"][0]) / 0.02
        np.testing.assert_allclose(j_res["R11"], r_res["R11"], atol=1e-3)
        np.testing.assert_allclose(j_reconv["T_psf"], r_reconv["T_psf"], rtol=1e-6)
        np.testing.assert_allclose(j_orig["T_psf"], r_orig["T_psf"], rtol=1e-6)
        np.testing.assert_allclose(j_orig["g_psf"], r_orig["g_psf"], atol=1e-6)
        assert j_reconv["n_epoch"] == r_reconv["n_epoch"]


def test_a_fit_that_does_not_converge_has_no_values():
    """Its flag and step count only, as the numba engine's, so that its
    catalogue entries are NaN on both."""
    out = {"flags": np.array([[1]]), "niter": np.array([[100]]),
           "pars": np.ones((1, 1, 6)), "pars_cov": np.ones((1, 1, 6, 6)),
           "s2n": np.ones((1, 1))}
    assert fit_one(out, 0, 0) == {"flags": FIT_FAILED, "nfev": 100}
