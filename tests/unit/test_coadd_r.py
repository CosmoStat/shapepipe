"""Unit tests for stacking r from ShapePipe's own masked exposures."""

from __future__ import annotations

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from sqlitedict import SqliteDict

from shapepipe.modules.detection_package.coadd_r import (
    cfis_tile_header,
    coadd_r_tile,
)
from workflow.scripts import find_tile_exposures as fte
from workflow.scripts import stage_cadc


def _write_synthetic_ccd(
    path_img, path_wht, data, weight, header
) -> None:
    fits.PrimaryHDU(data=data.astype(np.float32), header=header).writeto(
        path_img, overwrite=True
    )
    fits.PrimaryHDU(data=weight.astype(np.float32), header=header).writeto(
        path_wht, overwrite=True
    )


def test_coadd_r_masks_satellite_trail_and_recovers_flux(tmp_path):
    """A bright trail masked in one exposure (weight == 0) disappears from the
    stacked r coadd without ringing, while an unmasked source keeps its flux."""
    tile_id = "130.325"
    shape = (64, 64)
    tile_hdr = cfis_tile_header(tile_id, shape=shape)

    # Two exposures on the same tangent grid with different FSCALE and sky pedestals.
    exps = [
        ("2615698", 0.5, 500.0, True),   # has a bright satellite trail masked by weightmask
        ("2615699", 1.0, 300.0, False),  # clean exposure
    ]
    exp_dir = tmp_path / "exp_forest"
    exp_numbers = tmp_path / "exp_numbers-130-325.txt"
    exp_numbers.write_text("".join(f"{e}p\n" for e, _, _, _ in exps))

    headers_path = tmp_path / "log_exp_headers-130-325.sqlite"
    yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
    # True flux = 1000 ADU at ZP=30 in a Gaussian source at (32, 32).
    source_zp30 = 1000.0 * np.exp(-0.5 * (((xx - 32.0) ** 2 + (yy - 32.0) ** 2) / 2.5**2))

    with SqliteDict(str(headers_path), autocommit=True) as db:
        db["TILE_ID"] = tile_id
        for exp_id, fscale, sky, has_trail in exps:
            sp_out = exp_dir / exp_id[:2] / exp_id / "output" / "run_sp_exp_Sp" / "split_exp_runner" / "output"
            wm_out = exp_dir / exp_id[:2] / exp_id / "output" / "run_sp_exp_Wm" / "weightmask_runner" / "output"
            sp_out.mkdir(parents=True)
            wm_out.mkdir(parents=True)

            hdr = tile_hdr.copy()
            hdr["FSCALE"] = fscale
            hdr["GAIN"] = 1.6
            hdr["EXPTIME"] = 100.0

            img = np.full(shape, sky, dtype=np.float32) + (source_zp30 / fscale).astype(np.float32)
            wht = np.ones(shape, dtype=np.float32) * 0.1
            if has_trail:
                # Bright diagonal trail across y = 14..16, masked to weight == 0.
                img[14:17, :] += 25000.0
                wht[14:17, :] = 0.0

            _write_synthetic_ccd(
                sp_out / f"image-{exp_id}-0.fits",
                wm_out / f"weight-{exp_id}-0.fits",
                img,
                wht,
                hdr,
            )
            db[exp_id] = [{"WCS": WCS(hdr), "header": hdr.tostring()}]

    out_dir = tmp_path / "prepared"
    coadd_img, coadd_wht, coadd_hdr = coadd_r_tile(
        tile_id,
        headers_path,
        exp_numbers,
        exp_dir,
        mask_runner="weightmask_runner",
        sky_mesh=0,  # constant-median sky on tiny 64x64 test image
        tile_header=tile_hdr,
        out_dir=out_dir,
    )

    assert (out_dir / "coadd_r-130-325.fits").is_file()
    assert (out_dir / "coadd_r_weight-130-325.fits").is_file()
    assert coadd_hdr["N_EXP"] == 2
    assert coadd_hdr["N_CCD"] == 2

    # The trail row is completely gone (no residual or Lanczos ringing).
    assert np.max(np.abs(coadd_img[12:19, 10:54])) < 1e-2
    # Weight on the trail comes solely from the clean exposure (0.1 / 1.0^2 = 0.1),
    # while unmasked sky combines both (0.1 / 0.5^2 + 0.1 / 1.0^2 = 0.5).
    assert np.isclose(coadd_wht[15, 32], 0.1, rtol=1e-4)
    assert np.isclose(coadd_wht[48, 32], 0.5, rtol=1e-4)
    # Source peak flux at ZP=30 is preserved to better than 1%.
    assert np.isclose(coadd_img[32, 32], 1000.0, rtol=1e-2)


def test_find_tile_exposures_and_stage_cadc_skip_delivered_r(tmp_path):
    """stage_cadc.tile_files excludes delivered r coadds, and find_tile_exposures
    reads CFIS.<x>.<y>.r.exposures.txt without any delivered r FITS file."""
    inputs = {"tiles": str(tmp_path / "tiles"), "exposures": str(tmp_path / "exp")}
    assert stage_cadc.tile_files("130.325", inputs, ("r",)) == {}
    got = stage_cadc.tile_files("130.325", inputs, ("u", "r", "i"))
    names = {p.name for p in got}
    assert "CFIS.130.325.r.fits" not in names
    assert "CFIS.130.325.r.weight.fits.fz" not in names
    assert "CFIS.130.325.u.fits" in names
    assert "PSS.DR4gold.130.325.i.fits" in names

    exp_list = stage_cadc.r_exposures_path("130.325", inputs)
    exp_list.parent.mkdir(parents=True)
    exp_list.write_text("2615699p\n2615698p\n")
    assert stage_cadc.tile_exposures(["130.325"], inputs) == ["2615698", "2615699"]
    assert fte.find_tile_exposures("130.325", exp_list.parent, "data") == [
        "2615698p",
        "2615699p",
    ]


def test_find_tile_exposures_reads_rice_compressed_r_coadd(tmp_path):
    """Fallback HISTORY lookup works for both uncompressed PrimaryHDU and
    RICE_1-compressed CompImageHDU CFIS r coadds (where HISTORY lives in hdul[1])."""
    hdr = fits.Header()
    hdr.add_history("SWarp 2024-01-01 00:00:00 2615699p.fits.fz")
    hdr.add_history("SWarp 2024-01-01 00:00:01 2615698p.fits.fz")
    data = np.zeros((16, 16), dtype=np.float32)

    plain_dir = tmp_path / "plain"
    plain_dir.mkdir()
    fits.PrimaryHDU(data=data, header=hdr).writeto(plain_dir / "CFIS.130.325.r.fits")
    assert fte.find_tile_exposures("130.325", plain_dir, "data") == [
        "2615698p",
        "2615699p",
    ]

    rice_dir = tmp_path / "rice"
    rice_dir.mkdir()
    comp = fits.CompImageHDU(data=data, header=hdr, compression_type="RICE_1")
    fits.HDUList([fits.PrimaryHDU(), comp]).writeto(rice_dir / "CFIS.130.325.r.fits")
    assert fte.find_tile_exposures("130.325", rice_dir, "data") == [
        "2615698p",
        "2615699p",
    ]
