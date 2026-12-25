"""Unit tests for :mod:`shapepipe.utilities.prepared_tile` and
:meth:`shapepipe.utilities.hsc.HscCoadd.from_prepared`."""

from __future__ import annotations

import numpy as np
import pytest
from astropy.wcs import WCS

from shapepipe.utilities.hsc import (
    DEFAULT_BAD_MASK_PLANES,
    AstrometricOffset,
    HscCoadd,
)
from shapepipe.utilities.prepared_tile import (
    PreparedHscZ,
    PreparedTile,
    add_mask_bit,
)


def _wcs_header(shape=(60, 60), crval=(180.0, 30.0), scale=0.1857):
    w = WCS(naxis=2)
    w.wcs.crpix = [shape[1] / 2.0, shape[0] / 2.0]
    w.wcs.crval = list(crval)
    w.wcs.cd = np.array([[-scale / 3600.0, 0.0], [0.0, scale / 3600.0]])
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    hdr = w.to_header()
    hdr["NAXIS"] = 2
    hdr["NAXIS1"] = shape[1]
    hdr["NAXIS2"] = shape[0]
    return hdr


def test_prepared_tile_hsc_z_mmap_and_lone_light_bit(tmp_path):
    """Step 1 saves tile.pkl + raw hsc_z_*.npy only; LONE_LIGHT is a mask bit
    ignored by default and enforced when listed in bad_mask_planes."""
    rng = np.random.default_rng(7)
    shape = (60, 60)
    hdr = _wcs_header(shape)
    raw_im = rng.normal(1.2, 0.3, size=shape).astype(np.float32)
    raw_vr = np.full(shape, 0.09, dtype=np.float32)
    raw_mk = np.zeros(shape, dtype=np.int32)
    raw_mk[5:8, 5:8] = 1 << 1  # SAT
    mask_bits = {
        "BAD": 0, "SAT": 1, "CR": 3, "EDGE": 4,
        "DETECTED": 5, "NO_DATA": 8, "REJECTED": 13,
    }
    lone_z = np.zeros((6, 6), dtype=bool)
    lone_z[2, 3] = True  # rows 20..30, cols 30..40
    mask_bits = add_mask_bit(raw_mk, mask_bits, "LONE_LIGHT", lone_z, 10)
    assert mask_bits["LONE_LIGHT"] == 14

    offset = AstrometricOffset(0.012, -0.008, 0.002, 0.002, 0.02, 0.02, 100)
    hz = PreparedHscZ(
        path=str(tmp_path / "WISHES.123.456.z.fits"),
        image=raw_im,
        mask=raw_mk,
        variance=raw_vr,
        wcs_header=hdr,
        mask_bits=mask_bits,
        variance_scale=1.0,
        astrometric_offset=offset,
    )
    meta = {
        "tile_id": "123.456",
        "shape": shape,
        "pix_scale": 0.1857,
        "bands": (),
        "hsc_z": None,
    }
    out_dir = PreparedTile(meta, hsc_z_data=hz).save(tmp_path / "prepared")
    assert sorted(p.name for p in out_dir.iterdir()) == [
        "hsc_z_image.npy",
        "hsc_z_mask.npy",
        "hsc_z_variance.npy",
        "tile.pkl",
    ]

    with PreparedTile.open(out_dir) as opened:
        assert opened.tile_id == "123.456"
        assert opened.has_hsc_z
        opened_hz = opened.hsc_z()
        assert opened_hz is not None
        assert isinstance(opened_hz.image, np.memmap)
        assert not opened_hz.image.flags.writeable
        assert opened_hz.astrometric_offset == offset
        assert opened_hz.align_error is None

        coadd = HscCoadd.from_prepared(opened_hz)
        ra_c, dec_c = coadd.wcs.all_pix2world([35.0], [25.0], 0)
        # Default planes ignore LONE_LIGHT -> Step 1 bit-for-bit parity.
        b1 = coadd.extract_stamps(ra_c, dec_c, stamp_size=11, eval_psf=False)
        assert np.all(b1.weight[0] > 0)
        assert np.all(b1.flag[0] == 0)

        # Listing LONE_LIGHT masks the cell without changing any plane on disk.
        b3 = coadd.extract_stamps(
            ra_c,
            dec_c,
            stamp_size=11,
            bad_mask_planes=(*DEFAULT_BAD_MASK_PLANES, "LONE_LIGHT"),
            eval_psf=False,
        )
        assert b3.weight[0, 5, 5] == 0.0
        assert b3.flag[0, 5, 5] != 0

        coadd.crop(ra_c, dec_c, 12)
        assert np.shares_memory(coadd.image, opened_hz.image)


def test_prepared_tile_bands_mmap_and_align_error(tmp_path):
    """Step 4 band planes (r omitted, z stored calibrated directly) and
    cached align_error when astrometric alignment fails."""
    rng = np.random.default_rng(11)
    shape = (40, 40)
    hdr = _wcs_header(shape)
    bands = ("u", "r", "z")
    band_arrays = {
        b: (
            rng.normal(0.0, 1.0, size=shape).astype(np.float32),
            np.full(shape, 2.0, dtype=np.float32),
        )
        for b in bands
    }
    psf = np.full((4, len(bands), 11, 11), 1.0 / 121.0, dtype=np.float32)
    hz = PreparedHscZ(
        path=str(tmp_path / "WISHES.000.001.z.fits"),
        image=np.zeros(shape, dtype=np.float32),
        mask=np.zeros(shape, dtype=np.int32),
        variance=np.ones(shape, dtype=np.float32),
        wcs_header=hdr,
        mask_bits={"BAD": 0},
        astrometric_offset=None,
        align_error="TooFewMatches: 3 < 10",
    )
    meta = {
        "tile_id": "000.001",
        "shape": shape,
        "pix_scale": 0.1857,
        "bands": bands,
        "dropped_bands": (),
        "wcs_headers": {b: hdr.tostring(sep="\n") for b in bands},
        "psf": psf,
        "wing_corr": {b: 1.03 for b in bands},
        "band_info": {b: {"noise_corr": 1.1} for b in bands},
        "hsc_z": None,
    }
    out_dir = PreparedTile(meta, band_arrays=band_arrays, hsc_z_data=hz).save(
        tmp_path / "prepared", save_bands=True
    )
    assert not (out_dir / "r_image.npy").exists()
    assert (out_dir / "u_image.npy").exists()
    assert (out_dir / "z_image.npy").exists()

    with PreparedTile.open(out_dir) as opened:
        bu = opened.band("u")
        assert isinstance(bu.image, np.memmap)
        assert not bu.image.flags.writeable
        np.testing.assert_array_equal(bu.image, band_arrays["u"][0])
        np.testing.assert_array_equal(bu.ivar, band_arrays["u"][1])
        assert bu.wing_corr == pytest.approx(1.03)
        bz = opened.band("z")
        np.testing.assert_array_equal(bz.image, band_arrays["z"][0])
        with pytest.raises(FileNotFoundError):
            opened.band("r")
        opened_hz = opened.hsc_z()
        assert opened_hz is not None
        assert opened_hz.astrometric_offset is None
        assert opened_hz.align_error == "TooFewMatches: 3 < 10"
