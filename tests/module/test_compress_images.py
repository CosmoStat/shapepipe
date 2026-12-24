"""The compressed copies of survey images (workflow/scripts/compress_images.py) and
what reads them."""

import sys
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).parents[2] / "workflow" / "scripts"))
import compress_images  # noqa: E402
import stage_cadc  # noqa: E402

from shapepipe.modules.get_images_package import get_images  # noqa: E402
from shapepipe.modules.tractor_package import tile as tractor_tile  # noqa: E402

SIGMA = 2.0


@pytest.fixture
def pixels():
    image = np.random.default_rng(1).normal(10, SIGMA, (300, 400)).astype("f4")
    image[:, :50] = 0
    image[200, 100:110] = np.nan
    return image


def _close(copy, pixels):
    """Zeros and NaNs are where they were, and the rest within half a step."""
    assert np.array_equal(copy == 0, pixels == 0)
    assert np.array_equal(np.isnan(copy), np.isnan(pixels))
    error = np.nanstd((copy - pixels)[:, 50:])
    assert 0 < error < 0.03 * SIGMA


def test_a_coadd_comes_back_as_the_plain_image_it_was(tmp_path, pixels):
    source, folder = tmp_path / "CFIS.254.289.r.fits", tmp_path / "compressed"
    header = fits.Header({"CRPIX1": 5.5, "FILTER": "r"})
    header["HISTORY"] = "input image 2113873p.fits 40 extension(s)"
    fits.PrimaryHDU(pixels, header).writeto(source)
    folder.mkdir()
    compress_images.compress(source, folder)
    copy = folder / source.name
    assert list(folder.iterdir()) == [copy]
    assert stage_cadc.exposure_ids(copy) == ["2113873"]

    plain = tmp_path / "plain.fits"
    assert get_images.uncompress(str(copy), str(plain))
    with fits.open(source) as a, fits.open(plain) as b:
        assert [str(c) for c in a[0].header.cards] == [str(c) for c in b[0].header.cards]
        _close(b[0].data, pixels)
    assert not get_images.uncompress(str(source), str(tmp_path / "no"))

    # Photometry reads the copy itself.
    (folder / "CFIS.254.289.r.weight.fits").write_bytes(copy.read_bytes())
    image, weight, read, good = tractor_tile.load_band_image("254.289", "r", [folder])
    assert read["CRPIX1"] == 5.5 and good.sum() == np.sum(np.isfinite(pixels) & (pixels != 0))


def test_a_subaru_coadd_keeps_its_extensions_in_place(tmp_path, pixels):
    source, folder = tmp_path / "WISHES.254.289.z.fits", tmp_path / "compressed"
    mask = (pixels == 0).astype("i4") << 8
    table = np.array([(1, 0.1)], dtype=[("id", "i4"), ("x", "f8")])
    fits.HDUList([
        fits.PrimaryHDU(header=fits.Header({"AR_HDU": 5})),
        fits.CompImageHDU(pixels, name="IMAGE", quantize_level=0, compression_type="GZIP_2"),
        fits.CompImageHDU(mask, fits.Header({"HIERARCH MP_NO_DATA": 8}), name="MASK"),
        fits.ImageHDU(pixels**2, name="VARIANCE"),
        fits.BinTableHDU(table, name="ARCHIVE_INDEX")]).writeto(source)
    folder.mkdir()
    compress_images.compress(source, folder)
    with fits.open(source) as a, fits.open(folder / source.name) as b:
        assert [h.name for h in a] == [h.name for h in b]
        assert b[0].header["AR_HDU"] == 5 and b[2].header["MP_NO_DATA"] == 8
        _close(b[1].data, pixels)
        assert np.array_equal(b[2].data, mask) and np.array_equal(b[4].data, table)
        assert isinstance(b[3], fits.CompImageHDU)
    assert not get_images.uncompress(str(folder / source.name), str(tmp_path / "no"))


def test_a_file_delivered_compressed_is_copied_once(tmp_path):
    source, folder = tmp_path / "2113873p.fits.fz", tmp_path / "compressed"
    folder.mkdir()
    source.write_bytes(b"as it came")
    compress_images.compress(source, folder)
    source.write_bytes(b"other")
    compress_images.compress(source, folder)
    assert [p.read_bytes() for p in folder.iterdir()] == [b"as it came"]
