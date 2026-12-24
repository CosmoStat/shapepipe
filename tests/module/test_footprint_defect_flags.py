"""ngmix knows an object's footprint from the tile catalogue's SEG_VIGNET."""

import numpy as np

from shapepipe.modules.ngmix_package.ngmix import (
    Postage_stamp, Tile_cat, footprint_defect_vetoes,
)
from tests.module.test_ngmix_uberseg import _write_tile_cat


def test_the_catalogues_footprint_reaches_the_defect_flags(tmp_path):
    """Without it a clean object would have an unknown footprint, -1."""
    seg = np.zeros((3, 5, 5), dtype=np.int32)
    seg[:, 2, 2] = [4, 5, 9]
    path = _write_tile_cat(tmp_path / "tile.fits", seg)
    tile = Tile_cat(str(path))
    stamp = Postage_stamp()
    stamp.record_footprint_defects(
        np.zeros((5, 5), dtype=np.int16), np.zeros((5, 5), dtype=bool),
        None if tile.seg is None else tile.seg[0], tile.obj_id[0],
    )
    assert stamp.imaflags_iso == stamp.n_epoch_interp_iso == 0
    assert not footprint_defect_vetoes(
        np.zeros((5, 5), dtype=bool), tile.seg[0], tile.obj_id[0],
    )
    assert footprint_defect_vetoes(
        tile.seg[0] == tile.obj_id[0], tile.seg[0], tile.obj_id[0],
    )
