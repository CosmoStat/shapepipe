"""Defect fill and weighting tests for the ngmix module."""

import galsim
import numpy as np
import numpy.testing as npt
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from shapepipe.modules.ngmix_package import ngmix as ngmix_module
from shapepipe.modules.ngmix_package.defect_interpolation import (
    fourfold,
    interpolable_defects,
    interpolate_defects,
)
from shapepipe.modules.ngmix_package.ngmix import (
    COSMIC_RAY,
    DEFECT_WEIGHTINGS,
    INTERPOLATED,
    MISSING,
    Postage_stamp,
    defect_mask,
    interpolated_defects,
    make_ngmix_observation,
    prepare_ngmix_weights,
)

N_STAMP = 51


@st.composite
def defect_stamps(draw):
    """Square stamp with random flagged, zero-weight and bad-RMS pixels."""
    n = draw(st.integers(min_value=5, max_value=21))
    pixels = st.lists(
        st.tuples(st.integers(0, n - 1), st.integers(0, n - 1)), max_size=n
    )
    weight = np.ones((n, n))
    flag = np.zeros((n, n), dtype=np.int32)
    bkg_rms = np.ones((n, n))
    for i, j in draw(pixels):
        weight[i, j] = 0.0
    for i, j in draw(pixels):
        flag[i, j] = draw(st.sampled_from([1, 2, 2**10]))
    for i, j in draw(pixels):
        bkg_rms[i, j] = draw(st.sampled_from([0.0, -1.0, np.nan, np.inf]))
    seed = draw(st.integers(0, 2**31 - 1))
    gal = np.random.RandomState(seed).normal(size=(n, n))
    valid_rms = np.isfinite(bkg_rms) & (bkg_rms > 0)
    defect = (weight == 0) | (flag != 0) | ~valid_rms
    gal[defect] = 1.0e6
    return gal, weight, flag, bkg_rms


@given(stamp=defect_stamps(), seed=st.integers(0, 2**31 - 1))
@settings(deadline=None)
def test_filled_set_is_the_defect_set(stamp, seed):
    """Filled pixels are exactly the defects, no raw defect leaks, and
    fourfold_zero zeroes defects plus quarter-turn copies of interpolated ones."""
    gal, weight, flag, bkg_rms = stamp
    gal_out, w_out, _ = prepare_ngmix_weights(
        gal, weight, flag, np.random.RandomState(seed), bkg_rms=bkg_rms,
    )
    defect = (weight == 0) | (flag != 0) | ~(np.isfinite(bkg_rms) & (bkg_rms > 0))
    if defect.all():
        return
    filled = gal_out != gal
    npt.assert_array_equal(filled, defect, "filled set is not the defect set")
    assert np.all(np.abs(gal_out[filled]) < 100.0), "a raw defect value leaks"
    zero = defect | fourfold(interpolable_defects(defect))
    npt.assert_array_equal(w_out == 0.0, zero)
    npt.assert_array_equal(w_out[~zero], 1.0)


def _hot_stamp():
    centre = N_STAMP // 2
    rows, cols = np.mgrid[:N_STAMP, :N_STAMP] - centre
    gal = 50.0 * np.exp(-(rows**2 + cols**2) / (2 * 3.0**2))
    gal += np.random.RandomState(2).normal(size=(N_STAMP, N_STAMP))
    flag = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    flag[:, centre + 8] = 1
    flag[centre - 5:centre + 6, centre - 11:centre - 8] = 1
    flag[:, :4] = 1
    flag[centre + 9:centre + 14, centre + 12:centre + 17] = 1
    gal[flag != 0] = 5e4
    return gal, np.ones((N_STAMP, N_STAMP)), flag


@pytest.mark.parametrize("defect_weighting", DEFECT_WEIGHTINGS)
def test_interpolated_fill_and_its_weights(defect_weighting):
    """Short defect runs take the interpolant in both image and turned noise;
    other defects take noise; fourfold_zero zeroes the quarter-turn orbit."""
    gal, weight, flag = _hot_stamp()
    defect = flag != 0
    target = interpolable_defects(defect)
    assert target.any() and (defect & ~target).any()
    gal_out, w_out, noise_out = prepare_ngmix_weights(
        gal, weight, flag, np.random.RandomState(4),
        bkg_rms=np.ones((N_STAMP, N_STAMP)),
        defect_weighting=defect_weighting,
    )
    zero = defect | fourfold(target) if defect_weighting == "fourfold_zero" else defect
    npt.assert_array_equal(w_out == 0.0, zero)
    npt.assert_array_equal(w_out[~zero], 1.0)
    npt.assert_array_equal(gal_out[~defect], gal[~defect])
    expected = interpolate_defects(gal[None], defect, target)[0]
    npt.assert_allclose(gal_out[target], expected[target], rtol=1e-5)
    assert np.all(np.abs(gal_out[defect & ~target]) < 10.0)
    turned = np.rot90(noise_out)
    refilled = interpolate_defects(turned[None], defect, target)[0]
    npt.assert_allclose(turned[target], refilled[target], atol=1e-5)


@pytest.mark.parametrize("support, mark", [(1, MISSING), (2, INTERPOLATED)])
def test_a_short_run_that_the_interpolant_does_not_reach_takes_noise(support, mark):
    """Two bad pixels at a coadd's edge with clean pixels at both ends: where
    these are one column there is no triangle to interpolate in, and the two
    are filled and marked as a wide defect is; two columns interpolate them."""
    gal = 5 + 0.1 * np.random.RandomState(1).normal(size=(N_STAMP, N_STAMP))
    flag = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    flag[:, support:20] = 1
    flag[24:26, 0] = 1
    gal[flag != 0] = 1e5
    psf = galsim.Gaussian(fwhm=0.7).drawImage(nx=N_STAMP, ny=N_STAMP, scale=0.187).array
    obs = make_ngmix_observation(
        gal, np.full((N_STAMP, N_STAMP), 100.0), flag, psf,
        galsim.PixelScale(0.187).jacobian(), np.random.RandomState(4),
        offset=np.zeros(2), weight_source="exposure_weight", defect_weighting="hole",
    )
    expected = np.where(flag != 0, MISSING, 0)
    expected[24:26, 0] = mark
    npt.assert_array_equal(obs.bmask, expected)
    npt.assert_array_equal(obs.weight == 0, flag != 0)
    npt.assert_allclose(
        obs.image[24:26, 0], 0 if mark == MISSING else 5, atol=0.5
    )
    assert np.all(np.isfinite(obs.noise)) and np.all(np.abs(obs.noise) < 0.5)


def test_defect_diagnostics_summarise_epochs():
    stamp = Postage_stamp()
    centre = N_STAMP // 2
    for offset, width in ((7, 1), (9, 3), (13, 5)):
        flag = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
        flag[:, centre + offset:centre + offset + width] = 1
        defect = defect_mask(np.ones((N_STAMP, N_STAMP)), flag)
        stamp.record_defects(defect, interpolated_defects(defect, flag))
    assert stamp.defect_diagnostics() == {
        "n_epoch_interp": 2,
        "min_dist_interp": 7.0,
        "min_dist_noisefill": 13.0,
    }


def test_light_beside_a_flagged_cosmic_ray_does_not_reach_the_stamp():
    """A cosmic ray's unflagged 1-pixel edge is grown before interpolation."""
    centre = N_STAMP // 2
    gal = np.random.RandomState(1).normal(size=(N_STAMP, N_STAMP))
    core = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    core[centre + 8, centre + 8] = COSMIC_RAY
    edge = slice(centre + 7, centre + 10)
    gal[edge, edge] = 300.0
    rows, cols = np.mgrid[:N_STAMP, :N_STAMP] - centre
    psf = np.exp(-(rows ** 2 + cols ** 2) / 8.0)
    obs = make_ngmix_observation(
        gal, np.ones((N_STAMP, N_STAMP)), core, psf / psf.sum(),
        galsim.PixelScale(0.187).jacobian(),
        np.random.RandomState(2), bkg_rms=np.ones((N_STAMP, N_STAMP)),
        offset=np.zeros(2),
    )
    assert np.abs(obs.image[edge, edge]).max() < 10.0
    assert np.all(obs.weight[edge, edge] == 0.0)


def test_only_cosmic_rays_are_grown():
    """Bleeds keep the clean pixels beside them; only cosmic rays are grown."""
    flag = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    flag[:, 5:8] = 1
    flag[20, 20] = COSMIC_RAY
    grown = ngmix_module.grown_cosmic_rays(flag) != 0
    expected = flag != 0
    expected[19:22, 19:22] = True
    npt.assert_array_equal(grown, expected)
