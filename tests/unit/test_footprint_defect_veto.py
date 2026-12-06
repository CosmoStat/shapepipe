"""D0 is exact overlap with the object's own, undilated ISO footprint."""

import numpy as np
import pytest

import numpy.testing as npt

from shapepipe.modules.ngmix_package.ngmix import (
    defect_mask,
    footprint_defect_vetoes,
)
from shapepipe.modules.vignetmaker_package.vignetmaker import (
    register_categories,
)
from tests.module.test_register_categories import CRPIX, _wcs

pytestmark = pytest.mark.decision("shape_measurement.footprint_defect_veto")


@pytest.mark.parametrize("pixel, rejected", [
    ((25, 25), True),       # on the footprint
    ((25, 26), False),      # adjacent, even though inside 7 px
    ((25, 43), True),       # on the footprint, beyond 13 px
    ((25, 42), False),      # adjacent to that distant footprint pixel
])
def test_exact_own_footprint_overlap(pixel, rejected):
    seg = np.zeros((51, 51), dtype=np.int32)
    seg[25, 25] = seg[25, 43] = 17
    seg[25, 26] = 23  # another object's footprint cannot reject this object
    defect = np.zeros_like(seg, dtype=bool)
    defect[pixel] = True
    assert footprint_defect_vetoes(defect, seg, 17) is rejected


@pytest.mark.parametrize("source", ["flag", "weight", "rms"])
def test_all_raw_defect_sources_count(source):
    seg = np.zeros((9, 9), dtype=np.int32)
    seg[4, 4] = 17
    weight, rms = np.ones((9, 9)), np.ones((9, 9))
    flag = np.zeros((9, 9), dtype=np.int32)
    {"flag": flag, "weight": weight, "rms": rms}[source][4, 4] = (
        8 if source == "flag" else 0
    )
    assert footprint_defect_vetoes(defect_mask(weight, flag, rms), seg, 17)


@pytest.mark.parametrize("border", [0, -1])
@pytest.mark.parametrize("hit", [True, False])
def test_border_touch_uses_overlap_within_stamp(border, hit):
    seg = np.zeros((51, 51), dtype=np.int32)
    seg[border, 10:13] = 17
    defect = np.zeros_like(seg, dtype=bool)
    defect[border, 12 if hit else 13] = True
    assert footprint_defect_vetoes(defect, seg, 17) is hit


def test_absent_footprint_rejects_even_a_clean_epoch():
    seg = np.full((9, 9), 23, dtype=np.int32)
    assert footprint_defect_vetoes(np.zeros((9, 9), dtype=bool), seg, 17)


def test_d0_reads_the_registered_footprint():
    """An exposure grid offset by one tile pixel from the tile grid: a
    defect just left of the target's footprint on the tile-grid stamp lies
    on it on the exposure grid, so D0 rejects the epoch only once the
    footprint is registered. A defect on the neighbour keeps the epoch."""
    seg = np.zeros((60, 60), dtype=np.int32)
    seg[27:34, 26:33] = 17  # target
    seg[27:34, 36:40] = 23  # neighbour
    tile = _wcs()
    epoch = _wcs((CRPIX[0] - 1, CRPIX[1]))  # exposure x = tile x - 1
    centre = (30, 30)  # [row, col] on both grids
    registered = register_categories(
        seg, tile, epoch, centre, (15, 15), 17
    )["SEG_VIGNET"]
    tile_stamp = seg[23:38, 23:38]
    npt.assert_array_equal(registered[:, :-1], tile_stamp[:, 1:])

    edge = np.zeros((15, 15), dtype=bool)
    edge[7, 2] = True  # sees tile column 26 (target); tile stamp's is 25
    assert not footprint_defect_vetoes(edge, tile_stamp, 17)
    assert footprint_defect_vetoes(edge, registered, 17)

    on_neighbour = np.zeros((15, 15), dtype=bool)
    on_neighbour[7, 13] = True
    assert registered[7, 13] == 23
    assert not footprint_defect_vetoes(on_neighbour, registered, 17)
