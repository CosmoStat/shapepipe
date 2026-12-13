"""The LM residual never raises from inside numba, so it leaks no arrays."""

import sys

import ngmix
import ngmix.fitting.results
import numpy as np
import pytest
from ngmix.gexceptions import GMixRangeError
from ngmix.gmix import gmix_nb

from shapepipe.modules.ngmix_package import ngmix as sp


def _pixels_and_gmix():
    rng = np.random.RandomState(3)
    im = rng.normal(size=(25, 25))
    jac = ngmix.DiagonalJacobian(row=12, col=12, scale=0.2)
    obs = ngmix.Observation(im, weight=np.ones_like(im), jacobian=jac)
    psf = ngmix.GMixModel([0, 0, 0.0, 0.0, 0.3, 1.0], "gauss")
    gal = ngmix.GMixModel([0, 0, 0.1, -0.2, 0.5, 10.0], "gauss")
    return np.array(obs.pixels), gal.convolve(psf).get_data()


def test_calc_fdiff_uses_checked_fill():
    assert ngmix.fitting.results.fill_fdiff is sp._fill_fdiff_checked


def test_matches_ngmix_fill_fdiff():
    pixels, gm = _pixels_and_gmix()
    ref = np.zeros(pixels.size)
    out = np.zeros(pixels.size)
    gm_ref = gm.copy()
    gmix_nb.fill_fdiff(gm_ref, pixels, ref, 0)
    sp._fill_fdiff_checked(gm, pixels, out, 0)
    np.testing.assert_array_equal(out, ref)
    np.testing.assert_array_equal(gm, gm_ref)


@pytest.mark.parametrize("field", ["det", "T"])
def test_degenerate_gaussian_raises_without_leaking(field):
    pixels, gm = _pixels_and_gmix()
    gm["norm_set"] = 0
    if field == "det":
        gm["irc"] = np.sqrt(gm["irr"] * gm["icc"])
        gm["det"] = 0.0
    else:
        gm["irr"] = gm["icc"] = gm["irc"] = gm["det"] = 0.0
    fdiff = np.zeros(pixels.size)
    before = sys.getrefcount(pixels), sys.getrefcount(fdiff)
    for _ in range(10):
        with pytest.raises(GMixRangeError):
            sp._fill_fdiff_checked(gm, pixels, fdiff, 0)
    assert (sys.getrefcount(pixels), sys.getrefcount(fdiff)) == before
