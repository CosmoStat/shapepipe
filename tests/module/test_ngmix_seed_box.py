"""Objects sharing a 3-arcsec seed box get their own random streams."""

import numpy as np

from shapepipe.modules.ngmix_package.ngmix import (
    Postage_stamp,
    box_ranks,
    build_observations,
    position_seed,
    stamp_seed,
)
from shapepipe.testing.simulate import make_data

# Two objects 1 arcsec apart inside one box, and one in the next box.
RA = (np.floor(150.0 * 1200) + 0.2) / 1200
DEC = (np.floor(2.0 * 1200) + 0.5) / 1200


def test_box_ranks_order_objects_within_a_box():
    ra = np.array([RA + 1 / 3600, RA, RA + 3 / 3600, RA + 0.5 / 3600])
    dec = np.full(4, DEC)
    ranks = box_ranks(ra, dec)
    assert ranks.tolist() == [2, 0, 0, 1]
    # A rank does not depend on the catalogue's row order.
    perm = np.array([3, 0, 2, 1])
    assert box_ranks(ra[perm], dec[perm]).tolist() == ranks[perm].tolist()


def test_rank_zero_keeps_the_box_seed():
    assert position_seed(RA, DEC, 4, 0) == position_seed(RA, DEC, 4)
    assert position_seed(RA, DEC, 4, 1) != position_seed(RA, DEC, 4)
    assert len({position_seed(RA, DEC, 4, k) for k in range(50)}) == 50


def _stamp(ra, box_rank):
    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=np.random.RandomState(5), shear=(0.0, 0.0), noise=1e-3,
        n_epochs=2, img_size=51,
    )
    stamp = Postage_stamp(bkg_sub=False)
    stamp.gals, stamp.psfs, stamp.weights, stamp.flags, stamp.jacobs = (
        gals, psfs, weights, flags, jacobs,
    )
    stamp.ra, stamp.dec = [ra] * 2, [DEC] * 2
    stamp.ccd = 4
    stamp.box_rank = box_rank
    stamp.epoch_names = ["2000001-4", "2000002-11"]
    return stamp


def test_objects_in_one_box_get_different_noise():
    ra = np.array([RA, RA + 1 / 3600])
    ranks = box_ranks(ra, np.full(2, DEC))
    noise = [
        build_observations(
            stamp, np.random.RandomState(stamp_seed(stamp)),
            centroid_source="hsm", metacal_noise="fusion",
        )[0].noise
        for stamp in (_stamp(r, k) for r, k in zip(ra, ranks))
    ]
    assert not np.allclose(noise[0], noise[1])
