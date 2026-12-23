"""Regression tests for bugs surfaced by adopting ruff linting (#791)."""

import numpy as np
import pytest
from astropy.coordinates import Angle
from astropy.io import fits

from shapepipe.modules.pastecat_package.pastecat import PasteCat
from shapepipe.modules.psfex_package.psfex_script import PSFExCaller
from shapepipe.modules.setools_package.setools import SETools
from shapepipe.modules.vignetmaker_package import vignetmaker
from shapepipe.pipeline import file_io
from shapepipe.pipeline.str_handler import StrInterpreter
from shapepipe.utilities import cfis


def test_psfex_caller_checkimage_command_with_file_number():
    caller = PSFExCaller(
        psfex_executable_path="psfex",
        input_file_path="/data/star_selection-0000001-0.fits",
        psfex_config_file="/cfg/default.psfex",
        output_dir="/out",
        outcatalog_name="/out/psfex_cat-0000001-0.cat",
        check_image_list=["CHI2", "RESI"],
        file_number_string="-0000001-0",
    )
    cmd = caller.generate_command()
    assert "-CHECKIMAGE_TYPE CHI2,RESI" in cmd
    assert (
        "-CHECKIMAGE_NAME /out/star_selectionchi2-0000001-0.fits,"
        "/out/star_selectionresi-0000001-0.fits"
    ) in cmd


def test_psfex_caller_checkimage_command_without_file_number():
    caller = PSFExCaller(
        psfex_executable_path="psfex",
        input_file_path="/data/stars.fits",
        psfex_config_file="/cfg/default.psfex",
        output_dir="/out",
        outcatalog_name="/out/psfex_cat.cat",
        check_image_list=["CHI2"],
    )
    cmd = caller.generate_command()
    assert "-CHECKIMAGE_TYPE CHI2" in cmd
    assert "-CHECKIMAGE_NAME /out/stars_chi2.fits" in cmd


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


def test_vignetmaker_process_sphe_calls_self_convert_pos(monkeypatch):
    maker = object.__new__(vignetmaker.VignetMaker)
    maker._pos_type = "SPHE"
    maker._galcat_path = "gal.fits"
    maker._output_dir = "/tmp"
    maker._image_num = "-001"

    called = {}

    def fake_convert_pos(image_path):
        called["convert_pos"] = image_path
        return np.array([[10.0, 12.0]])

    def fake_get_stamp(image_path, pos, rad):
        called["get_stamp"] = (image_path, pos.copy(), rad)
        return np.zeros((1, 5, 5)), None, None

    def fake_save_vignet(vign, galcat_path, output_dir, prefix, image_num):
        called["save_vignet"] = prefix

    maker.convert_pos = fake_convert_pos
    maker._get_stamp = fake_get_stamp
    monkeypatch.setattr(vignetmaker, "save_vignet", fake_save_vignet)

    maker.process(["/img/tile.fits"], rad=5, prefix=["gal"])
    assert called["convert_pos"] == "/img/tile.fits"
    np.testing.assert_allclose(called["get_stamp"][1], [[9.0, 11.0]])
    assert called["save_vignet"] == "gal"


def test_pastecat_check_col_name_mismatch_includes_column_name(tmp_path):
    class _Log:
        def info(self, _msg):
            pass

    def _write_cat(path, ids):
        col = fits.Column(name="NUMBER", format="J", array=np.array(ids, dtype="i4"))
        hdul = fits.HDUList(
            [fits.PrimaryHDU(), fits.BinTableHDU.from_columns([col], name="CAT")]
        )
        hdul.writeto(path)

    cat1 = tmp_path / "cat1.fits"
    cat2 = tmp_path / "cat2.fits"
    out = tmp_path / "pasted.fits"
    _write_cat(cat1, [1, 2])
    _write_cat(cat2, [1, 3])

    paster = PasteCat(
        [str(cat1), str(cat2)],
        str(out),
        _Log(),
        check_col_name="NUMBER",
        hdu_no=[1, 1],
    )
    with pytest.raises(Exception, match="key 'NUMBER' failed"):
        paster.process()
