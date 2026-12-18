"""Single-epoch refits: one row per epoch, each recovering the input shear."""

import numpy as np
import pytest
from astropy.io import fits

from shapepipe.modules.ngmix_package.ngmix import (
    Postage_stamp,
    single_epoch_fits,
    single_epoch_jobs,
    write_single_epoch,
)
from shapepipe.testing.simulate import make_data


@pytest.mark.parametrize(
    "noise", [{}, {"metacal_noise": "fusion", "metacal_psf": "fitgauss"}],
    ids=["default", "fusion"],
)
def test_single_epoch_fits_recover_shear(tmp_path, noise):
    shear = (0.02, -0.01)
    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=np.random.RandomState(123), shear=shear, noise=1e-5,
        n_epochs=3, img_size=51,
    )
    stamp = Postage_stamp(bkg_sub=False)
    stamp.gals, stamp.psfs, stamp.weights, stamp.flags, stamp.jacobs = (
        gals, psfs, weights, flags, jacobs,
    )
    stamp.ra, stamp.dec = [150.0] * 3, [2.0] * 3
    stamp.ccd = 4
    stamp.epoch_names = ["2000001-4", "2000002-11", "2000003-30"]
    stamp.xy = [np.array([100.0 * k, 200.0 * k]) for k in (1, 2, 3)]

    rows = single_epoch_fits(stamp, 7, centroid_source="hsm", **noise)

    assert [(r["exp"], r["ccd"]) for r in rows] == [
        (2000001, 4), (2000002, 11), (2000003, 30)
    ]
    for r in rows:
        assert r["flags_noshear"] == 0
        R11 = (r["g1_1p"] - r["g1_1m"]) / 0.02
        R22 = (r["g2_2p"] - r["g2_2m"]) / 0.02
        assert abs(r["g1_noshear"] / R11 - shear[0]) < 2e-3
        assert abs(r["g2_noshear"] / R22 - shear[1]) < 2e-3

    path = tmp_path / "ngmix_1ep-1-2_0.fits"
    write_single_epoch(str(path), rows)
    data = fits.getdata(path)
    assert len(data) == 3 and list(data["x"]) == [100.0, 200.0, 300.0]


def test_single_epoch_jobs_keep_each_epochs_offsets():
    """Each one-epoch stamp holds its own epoch's galaxy and PSF offsets."""
    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=np.random.RandomState(1), shear=(0.0, 0.0), noise=1e-5,
        n_epochs=3, img_size=51,
    )
    stamp = Postage_stamp(bkg_sub=False)
    stamp.gals, stamp.psfs, stamp.weights, stamp.flags, stamp.jacobs = (
        gals, psfs, weights, flags, jacobs,
    )
    stamp.ra, stamp.dec = [150.0] * 3, [2.0] * 3
    stamp.ccd = 4
    stamp.epoch_names = ["2000001-4", "2000002-11", "2000003-30"]
    stamp.xy = [np.zeros(2)] * 3
    stamp.offsets = [np.array([0.1 * k, 0.0]) for k in range(3)]
    stamp.psf_offsets = [np.array([0.0, 0.1 * k]) for k in range(3)]

    ones = [job.stamp for _, job in single_epoch_jobs(stamp, 7)]

    for k, one in enumerate(ones):
        assert len(one.offsets) == len(one.psf_offsets) == 1
        assert one.offsets[0] is stamp.offsets[k]
        assert one.psf_offsets[0] is stamp.psf_offsets[k]
