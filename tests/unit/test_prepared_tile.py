"""Unit tests for :mod:`shapepipe.utilities.prepared_tile` and
:meth:`shapepipe.utilities.hsc.HscCoadd.from_prepared`."""

from __future__ import annotations

import numpy as np
import pytest
from astropy.wcs import WCS

from shapepipe.utilities.hsc import AstrometricOffset, HscCoadd
from shapepipe.utilities.prepared_tile import (
    FORMAT_VERSION,
    PreparedHscZ,
    PreparedTile,
    apply_cell_mask,
    upsample_bilinear,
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


def test_prepared_tile_roundtrip_mmap_and_z_deduplication(tmp_path):
    """Save and reopen a prepared tile, verifying read-only mmap views,
    r omission, exact z reconstruction from hsc_z, and lone-light masking."""
    rng = np.random.default_rng(7)
    shape = (60, 60)
    hdr = _wcs_header(shape)
    bands = ["u", "g", "r", "i", "z"]

    # Synthetic raw HSC z planes
    raw_z_im = rng.normal(1.2, 0.3, size=shape).astype(np.float32)
    raw_z_vr = np.full(shape, 0.09, dtype=np.float32)
    raw_z_mk = np.zeros(shape, dtype=np.int32)
    raw_z_mk[5:8, 5:8] = 1 << 1  # SAT
    mask_bits = {"BAD": 0, "SAT": 1, "NO_DATA": 8, "EDGE": 4, "CR": 3, "DETECTED": 5, "REJECTED": 13}

    sky_z = np.full((3, 3), 1.2, dtype=np.float32)
    ivar_scale_z = 0.85
    lone_z = np.zeros((6, 6), dtype=bool)
    lone_z[2, 3] = True  # rows 20..30, cols 30..40

    # Expected calibrated z
    good_z = (raw_z_mk == 0) & np.isfinite(raw_z_im) & (raw_z_im != 0.0) & (raw_z_vr > 0)
    expected_z_im = np.where(good_z, raw_z_im - upsample_bilinear(sky_z, shape), 0.0).astype(np.float32)
    expected_z_iv = np.where(good_z, (1.0 / raw_z_vr) * np.float32(ivar_scale_z), 0.0).astype(np.float32)
    apply_cell_mask(expected_z_iv, lone_z, 10)

    band_arrays = {}
    for b in ("u", "g", "r", "i"):
        band_arrays[b] = (
            rng.normal(0.0, 1.0, size=shape).astype(np.float32),
            np.full(shape, 2.0, dtype=np.float32),
        )
    band_arrays["z"] = (expected_z_im, expected_z_iv)

    psf = np.full((4, len(bands), 11, 11), 1.0 / 121.0, dtype=np.float32)
    sky_mesh = np.stack([np.full((3, 3), float(k), dtype=np.float32) for k in range(len(bands))])
    sky_mesh[4] = sky_z
    sig_mesh = np.ones_like(sky_mesh)

    offset = AstrometricOffset(0.012, -0.008, 0.002, 0.002, 0.02, 0.02, 100)
    hsc_z = PreparedHscZ(
        path=str(tmp_path / "WISHES.123.456.z.fits"),
        same_as_phot_z=True,
        image=raw_z_im,
        mask=raw_z_mk,
        variance=raw_z_vr,
        wcs_header=hdr,
        mask_bits=mask_bits,
        variance_scale=1.0,
        astrometric_offset=offset,
        lone_mask=lone_z,
        lone_mask_cell=10,
        lone_mask_applied=False,
    )

    manifest = {
        "tile_id": "123.456",
        "shape": list(shape),
        "pix_scale": 0.1857,
        "bands": bands,
        "dropped_bands": [],
        "fr_star": 2.0,
        "sky_method": "clear_mesh_200",
        "psf_star_source": "star_flag",
        "lone_mask_cell": 10,
        "wcs_headers": {b: hdr.tostring(sep="\n") for b in bands},
        "source_paths": {b: {"image": f"{b}.fits", "weight": None, "kind": "megapipe"} for b in bands},
        "band_info": {
            b: {
                "bkg_med": 0.0,
                "sky_sigma": 1.0,
                "noise_corr": 1.1,
                "ivar_scale": ivar_scale_z if b == "z" else 1.0,
                "psf_fwhm_med": 0.7,
                "psf_stars": 20,
                "psf_flux_scatter": 0.01,
                "psf_wing_corr": 1.03,
                "coverage": 1.0,
            }
            for b in bands
        },
        "hsc_z": None,
    }

    prep = PreparedTile(
        manifest,
        psf=psf,
        psf_stars_x=np.array([10.0, 20.0]),
        psf_stars_y=np.array([15.0, 25.0]),
        sky_mesh=sky_mesh,
        sig_mesh=sig_mesh,
        ebv=np.array([0.025, 0.031, 0.019], dtype=np.float32),
        lone_masks={"z": lone_z},
        band_arrays=band_arrays,
        hsc_z_data=hsc_z,
    )
    out_dir = prep.save(tmp_path / "prepared")

    # r omitted, z deduplicated against hsc_z
    assert not (out_dir / "bands" / "r_image.npy").exists()
    assert not (out_dir / "bands" / "z_image.npy").exists()
    assert (out_dir / "bands" / "u_image.npy").exists()
    assert (out_dir / "hsc_z" / "image.npy").exists()

    with PreparedTile.open(out_dir) as opened:
        assert opened.manifest["format_version"] == FORMAT_VERSION
        assert opened.bands == tuple(bands)
        np.testing.assert_array_equal(
            opened.ebv, np.array([0.025, 0.031, 0.019], dtype=np.float32)
        )

        bu = opened.band("u")
        assert isinstance(bu.image, np.memmap)
        assert not bu.image.flags.writeable
        np.testing.assert_array_equal(bu.image, band_arrays["u"][0])
        np.testing.assert_array_equal(bu.ivar, band_arrays["u"][1])
        assert bu.wing_corr == pytest.approx(1.03)

        # Bit-exact z reconstruction from hsc_z
        bz = opened.band("z")
        np.testing.assert_array_equal(bz.image, expected_z_im)
        np.testing.assert_array_equal(bz.ivar, expected_z_iv)
        assert np.all(bz.ivar[20:30, 30:40] == 0.0)

        # r raises FileNotFoundError because r planes are not saved by default
        with pytest.raises(FileNotFoundError):
            opened.band("r")

        # Step 1: lone_mask_applied=False -> HscCoadd leaves lone_z unmasked
        hz1 = opened.hsc_z()
        assert isinstance(hz1.image, np.memmap)
        assert hz1.astrometric_offset == offset
        assert not hz1.lone_mask_applied
        coadd1 = HscCoadd.from_prepared(hz1)
        ra_c, dec_c = coadd1.wcs.all_pix2world([35.0], [25.0], 0)
        b1 = coadd1.extract_stamps(ra_c, dec_c, stamp_size=11, eval_psf=False)
        assert np.all(b1.weight[0] > 0)
        assert np.all(b1.flag[0] == 0)

        # Step 3: lone_mask_applied=True -> HscCoadd masks cells inside lone_z
        hz3 = opened.hsc_z(apply_lone_mask=True)
        assert hz3.lone_mask_applied
        coadd3 = HscCoadd.from_prepared(hz3)
        b3 = coadd3.extract_stamps(ra_c, dec_c, stamp_size=11, eval_psf=False)
        # Centre 10x10 region (20..29, 30..39) is masked inside the 11x11 stamp centred at (25, 35)
        assert b3.weight[0, 5, 5] == 0.0
        assert b3.flag[0, 5, 5] != 0
        # Zero-copy crop preserves mmap backing
        coadd3.crop(ra_c, dec_c, 12)
        assert np.shares_memory(coadd3.image, hz3.image)


def test_prepared_tile_hsc_z_without_tractor_bands_and_align_error(tmp_path):
    """Support r+z simulated tiles with bands=[] and cached align_error."""
    shape = (40, 40)
    hdr = _wcs_header(shape)
    hz = PreparedHscZ(
        path=str(tmp_path / "WISHES.000.001.z.fits"),
        same_as_phot_z=False,
        image=np.zeros(shape, dtype=np.float32),
        mask=np.zeros(shape, dtype=np.int32),
        variance=np.ones(shape, dtype=np.float32),
        wcs_header=hdr,
        mask_bits={"BAD": 0, "SAT": 1, "NO_DATA": 8},
        variance_scale=1.0,
        astrometric_offset=None,
        align_error="TooFewMatches: 3 < 10",
    )
    manifest = {
        "tile_id": "000.001",
        "shape": list(shape),
        "pix_scale": 0.1857,
        "bands": [],
        "dropped_bands": [],
        "fr_star": 2.0,
        "sky_method": "none",
        "psf_star_source": "none",
        "lone_mask_cell": 10,
        "wcs_headers": {},
        "source_paths": {},
        "band_info": {},
        "hsc_z": None,
    }
    prep = PreparedTile(manifest, hsc_z_data=hz)
    out_dir = prep.save(tmp_path / "prep_rz")
    with PreparedTile.open(out_dir) as opened:
        assert opened.bands == ()
        assert opened.has_hsc_z
        assert opened.ebv is None
        opened_hz = opened.hsc_z()
        assert opened_hz is not None
        assert opened_hz.astrometric_offset is None
        assert opened_hz.align_error == "TooFewMatches: 3 < 10"
        assert not opened_hz.same_as_phot_z
