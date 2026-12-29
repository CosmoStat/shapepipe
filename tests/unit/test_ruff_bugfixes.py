"""Regression tests for bugs surfaced by adopting ruff linting (#791)."""

import numpy as np
import pytest
from astropy.coordinates import Angle
from astropy.io import fits

from shapepipe.modules.setools_package.setools import SETools
from shapepipe.pipeline import file_io
from shapepipe.pipeline.str_handler import StrInterpreter
from shapepipe.utilities import cfis


def test_cfis_image_get_id_raises_value_error():
    img = cfis.image("no_tile_id_here.fits", ra=None, dec=None)
    with pytest.raises(ValueError, match="no_tile_id_here.fits"):
        img.get_ID()


def test_cfis_my_string_split_no_separator_raises_value_error():
    with pytest.raises(ValueError, match="No separator"):
        cfis.my_string_split("noseparator", num=2)


def test_cfis_create_image_list_constructs_angles():
    images = cfis.create_image_list(
        fname=["CFIS.001.002.r.fits"],
        ra=["180.0"],
        dec=["30.0"],
    )
    assert len(images) == 1
    assert images[0].ra.degree == pytest.approx(180.0)
    assert images[0].dec.degree == pytest.approx(30.0)


def test_cfis_find_image_at_coord_already_set_raises_cfis_error():
    ra_c, dec_c = cfis.get_tile_coord_from_nixy(100, 200)
    tile_name = cfis.get_tile_name(100, 200, "r", "tile")
    img = cfis.image(tile_name, ra=ra_c, dec=dec_c)
    with pytest.raises(cfis.CfisError, match="already set"):
        cfis.find_image_at_coord(
            [img],
            f"{ra_c.degree}d {dec_c.degree}d",
            "r",
            "tile",
        )


@pytest.mark.parametrize("niy", range(230, 351, 10))
def test_cfis_tile_number_covers_the_whole_tile(niy):
    """A position up to 0.24 deg from a tile's centre is in that tile, at the
    centre and the corners alike."""
    dec_c = niy / 2 - 90
    for nix in range(1, int(720 * np.cos(np.radians(dec_c))), 37):
        ra_c, _ = cfis.get_tile_coord_from_nixy(nix, niy)
        for dx, dy in ((0, 0), (-1, -1), (-1, 1), (1, -1), (1, 1)):
            ra = ra_c.degree + 0.24 * dx / np.cos(np.radians(dec_c))
            position = (Angle(ra, unit="deg"),
                        Angle(dec_c + 0.24 * dy, unit="deg"))
            assert cfis.get_tile_number_from_coord(
                *position, return_type=int) == (nix, niy)


def test_fits_catalogue_get_header_value(tmp_path):
    path = tmp_path / "hdr.fits"
    hdu = fits.PrimaryHDU()
    hdu.header["GAIN"] = 1.5
    hdu.writeto(path)

    cat = file_io.FITSCatalogue(str(path))
    cat.open()
    try:
        assert cat.get_header_value("GAIN", hdu_no=0) == pytest.approx(1.5)
    finally:
        cat.close()


def test_str_interpreter_reads_catalogue_from_path(tmp_path):
    path = tmp_path / "sexcat.fits"
    col = fits.Column(
        name="FLUX", format="E", array=np.array([1.0, 2.0, 3.0], dtype="f4")
    )
    hdul = fits.HDUList(
        [
            fits.PrimaryHDU(),
            fits.BinTableHDU.from_columns([col], name="LDAC_IMHEAD"),
            fits.BinTableHDU.from_columns([col], name="LDAC_OBJECTS"),
        ]
    )
    hdul.writeto(path)

    result = StrInterpreter("FLUX", str(path)).result
    np.testing.assert_allclose(result, [1.0, 2.0, 3.0])


def test_setools_make_new_cat_uses_loop_item():
    inst = object.__new__(SETools)
    inst._new_cat = {"out": ["OUTPUT_FORMAT=FITS", "DOUBLE=X*2"]}
    inst._data = {"X": np.array([1.0, 2.0])}
    inst.mask = {}
    inst._make_new_cat()
    assert inst.new_cat["out"]["OUTPUT_FORMAT"] == "FITS"
    np.testing.assert_allclose(inst.new_cat["out"]["DOUBLE"], [2.0, 4.0])
