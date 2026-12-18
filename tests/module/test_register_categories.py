"""Tile segmentation registered on each exposure stamp's own pixel grid.

Known answers: when the exposure WCS is the tile WCS shifted by whole pixels,
or rotated 180 degrees (an upside-down MegaCam CCD), the registered stamp is
an exact slice of the tile segmentation. Arbitrary rotation, subpixel
origins and SIP distortion are checked against a per-pixel astropy oracle.
"""

from types import SimpleNamespace

import numpy as np
import numpy.testing as npt
import pytest
from astropy.io import fits
from astropy.wcs import WCS, Sip
from sqlitedict import SqliteDict

from shapepipe.modules.vignetmaker_package.vignetmaker import (
    VignetMaker,
    get_stamps,
    register_categories,
)

pytestmark = pytest.mark.decision("preparation.categorical_registration")

TARGET = 101
CRPIX = (41.0, 43.0)  # FITS, one-based


def _wcs(crpix=CRPIX, angle=0.0, sip=False):
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = [188.0, 30.7]
    w.wcs.crpix = crpix
    c, s = np.cos(np.deg2rad(angle)), np.sin(np.deg2rad(angle))
    w.wcs.cd = 0.18577 / 3600 * np.array([[-c, s], [s, c]])
    if sip:
        a, b = np.zeros((4, 4)), np.zeros((4, 4))
        a[2, 0], a[1, 1], b[0, 2] = 8e-4, -5e-4, -7e-4
        w.sip = Sip(a, b, None, None, w.wcs.crpix)
        w.wcs.ctype = ["RA---TAN-SIP", "DEC--TAN-SIP"]
    return w


def _segmentation():
    """An asymmetric target, a neighbour, and a detection the join dropped."""
    seg = np.zeros((89, 91), np.int32)
    seg[35:46, 33:38] = TARGET
    seg[40:44, 38:46] = TARGET
    seg[43:52, 48:56] = 205
    seg[30:37, 46:50] = -1
    return seg


def test_integer_shift_is_a_slice_of_the_tile():
    """Exposure pixel (x, y) sees the sky of tile pixel (x - 3, y + 2)."""
    seg = _segmentation()
    epoch = _wcs((CRPIX[0] + 3, CRPIX[1] - 2))
    got = register_categories(seg, _wcs(), epoch, (40, 42), (15, 15), TARGET)
    npt.assert_array_equal(got["SEG_VIGNET"], seg[35:50, 32:47])
    assert not got["OFF_TILE"].any()


def test_upside_down_ccd_is_the_rotated_tile():
    """A 180-degree WCS about CRPIX maps exposure pixel (x, y) to tile pixel
    (2 cx - x, 2 cy - y): the stamp is the tile stamp around that point,
    rotated, the MegaCam flip recovered from the WCS alone."""
    seg = _segmentation()
    cx, cy = int(CRPIX[0]) - 1, int(CRPIX[1]) - 1  # zero-based
    centre = (45, 37)  # [row, col]
    got = register_categories(seg, _wcs(), _wcs(angle=180.0), centre,
                              (15, 15), TARGET)
    row, col = 2 * cy - centre[0], 2 * cx - centre[1]
    tile_stamp = seg[row - 7:row + 8, col - 7:col + 8]
    npt.assert_array_equal(got["SEG_VIGNET"], np.rot90(tile_stamp, 2))
    assert (got["SEG_VIGNET"] == TARGET).any()


def _oracle(seg, tile, epoch, centre, shape):
    """Per-pixel high-level astropy round trip, nearest tile pixel."""
    labels = np.zeros(shape, np.int32)
    off = np.zeros(shape, bool)
    for row, col in np.ndindex(shape):
        sky = epoch.pixel_to_world(col + centre[1] - shape[1] // 2,
                                   row + centre[0] - shape[0] // 2)
        x, y = (int(np.floor(v + 0.5)) for v in tile.world_to_pixel(sky))
        off[row, col] = not (0 <= x < seg.shape[1] and 0 <= y < seg.shape[0])
        if not off[row, col]:
            labels[row, col] = seg[y, x]
    return labels, off


@pytest.mark.parametrize("crpix, angle, sip", [
    ((40.37, 42.61), 0.0, False),   # independent subpixel origins
    ((41.24, 42.83), 17.0, False),  # residual rotation
    ((40.81, 43.22), 181.8, True),  # upside-down CCD with distortion
    ((62.30, 70.10), 27.0, False),  # stamp hangs over a rotated tile edge
])
def test_general_registration_matches_the_oracle(crpix, angle, sip):
    seg, tile, epoch = _segmentation(), _wcs(), _wcs(crpix, angle, sip)
    centre, shape = (42, 40), (25, 25)
    got = register_categories(seg, tile, epoch, centre, shape, TARGET)
    labels, off = _oracle(seg, tile, epoch, centre, shape)
    npt.assert_array_equal(got["SEG_VIGNET"], labels)
    npt.assert_array_equal(got["OFF_TILE"], off)
    # Neighbours are every other nonzero label, the join's -1 included.
    npt.assert_array_equal(got["NEIGHBOUR"],
                           (labels != 0) & (labels != TARGET))
    assert not (got["NEIGHBOUR"] & got["OFF_TILE"]).any()


def test_vignetmaker_stores_categories_with_joined_numbers(tmp_path):
    """The image store carries the maps under the joined NUMBER, relabelled
    from the check image's labels through SEG_LABEL, on the same grid as the
    image stamp."""
    seg, tile, epoch = _segmentation(), _wcs(), _wcs((40.37, 42.61), 1.7)
    # Check-image labels before the join: the target is 7, the neighbour 8,
    # and 9 a detection the join dropped (no catalogue row, so -1).
    raw = np.select([seg == TARGET, seg == 205, seg == -1], [7, 8, 9], 0)
    raw = raw.astype(np.int32)
    sky = epoch.pixel_to_world(40.27, 42.34)
    fits.HDUList([
        fits.PrimaryHDU(),
        fits.BinTableHDU(),
        fits.BinTableHDU.from_columns([
            fits.Column(name="NUMBER", format="J", array=[TARGET, 205]),
            fits.Column(name="SEG_LABEL", format="J", array=[7, 8]),
            fits.Column(name="N_EPOCH", format="J", array=[1, 1]),
            fits.Column(name="XWIN_WORLD", format="D", array=[sky.ra.deg] * 2),
            fits.Column(name="YWIN_WORLD", format="D", array=[sky.dec.deg] * 2),
        ]),
        fits.BinTableHDU.from_columns([
            fits.Column(name="EXP_NAME", format="8A", array=["2254827"] * 2),
            fits.Column(name="CCD_N", format="J", array=[27, 27]),
        ], name="EPOCH_0"),
    ]).writeto(tmp_path / "cat.fits")
    seg_path = tmp_path / "segmentation.fits"
    fits.writeto(seg_path, raw, tile.to_header())
    fits.writeto(tmp_path / "image-2254827-27.fits",
                 np.random.default_rng(4).normal(size=(89, 91)))
    headers = str(tmp_path / "headers.sqlite")
    with SqliteDict(headers) as db:
        db["2254827"] = {27: {"WCS": epoch}}
        db.commit()

    VignetMaker(
        str(tmp_path / "cat.fits"), "SPHE", ["XWIN_WORLD", "YWIN_WORLD"],
        str(tmp_path), "-188-307", SimpleNamespace(info=lambda msg: None),
    ).process_me([[str(tmp_path)]], ["image"], headers, 12, str(seg_path))

    with SqliteDict(str(tmp_path / "image_vignet-188-307.sqlite")) as db:
        stored = db[str(TARGET)]["2254827-27"]
    labels, off = _oracle(seg, tile, epoch, stored["INT_POS"], (25, 25))
    assert stored["VIGNET"].shape == (25, 25)
    npt.assert_array_equal(stored["SEG_VIGNET"], labels)
    npt.assert_array_equal(stored["OFF_TILE"], off)
    npt.assert_array_equal(stored["NEIGHBOUR"], (labels == 205) | (labels == -1))
    assert {TARGET, 205, -1} <= set(np.unique(labels))
