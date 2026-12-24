"""Unit and integration tests for weightmask_package and weightmask_runner."""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS
from weightmask import QUALITY_BITS

from shapepipe.modules.weightmask_package.weightmask import (
    DEFECT_BITS,
    WeightMaskProcessor,
    build_survey_badpix_mask,
    load_weightmask_config,
    parse_ccd_index,
    resolve_flat_hdu,
)
from shapepipe.modules.weightmask_runner import weightmask_runner
from shapepipe.pipeline.config import CustomParser


def _make_cfis_like_ccd(shape=(256, 256), seed=42):
    """Build a synthetic int16 CFIS-like CCD with stars, sat, CR, bad col."""
    rng = np.random.default_rng(seed)
    ny, nx = shape
    yy, xx = np.mgrid[:ny, :nx]

    # Sky pedestal ~950 ADU, Gaussian noise ~25 ADU
    img = rng.normal(950.0, 25.0, size=shape)

    # Normal unsaturated PSF stars (FWHM ~ 3.2 px, sigma ~ 1.36 px, peak 6000)
    star_coords = [
        (ny // 4, nx // 4),
        (ny // 4, 3 * nx // 4),
        (3 * ny // 4, nx // 4),
        (3 * ny // 4, 3 * nx // 4),
    ]
    for sy, sx in star_coords:
        img += 6000.0 * np.exp(
            -((yy - sy) ** 2 + (xx - sx) ** 2) / (2 * 1.36**2)
        )

    # Bright saturated star at centre clipped at 32760 with vertical bleed
    cy, cx = ny // 2, nx // 2
    img += 80000.0 * np.exp(-((yy - cy) ** 2 + (xx - cx) ** 2) / (2 * 3.0**2))
    img[cy - 10 : cy + 11, cx - 1 : cx + 2] = 32760.0

    # Sharp 2-pixel cosmic ray away from stars
    img[ny // 6, cx - 8] = 9000.0
    img[ny // 6 + 1, cx - 8] = 8500.0

    # Clip to CFIS int16 range (max 32760)
    sci = np.clip(np.rint(img), 0, 32760).astype(np.int16)

    # Overscan border (8 px on left)
    sci[:, :8] = 0

    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [nx / 2, ny / 2]
    wcs.wcs.cdelt = [-5.14e-5, 5.14e-5]
    wcs.wcs.crval = [180.0, 30.0]
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    hdr = wcs.to_header()
    hdr["DATASEC"] = f"[9:{nx},1:{ny}]"
    hdr["CCDSIZE"] = f"[1:{nx - 8},1:{ny}]"
    hdr["GAIN"] = 1.585
    hdr["RDNOISE"] = 5.0
    # Inflated header SATURATE reproducing #943
    hdr["SATURATE"] = 65535.0
    hdr["PIXSCAL1"] = 0.185

    # Delivered survey flag: marks overscan (bit 0), static bad col (bit 0),
    # and ONLY the left-most pixel of the saturated run (reproducing #943!)
    bad_col = nx - 20
    survey_flag = np.zeros(shape, dtype=np.int16)
    survey_flag[:, :8] = 1
    survey_flag[:, bad_col] = 1
    survey_flag[cy - 10 : cy + 11, cx - 1] = 8
    # Delivered cosmic-ray value on a star core, as in sharp seeing (#1030)
    sy, sx = star_coords[0]
    survey_flag[sy - 1 : sy + 2, sx - 1 : sx + 2] = 8
    survey_weight = np.where(survey_flag == 0, 1, 0).astype(np.int16)

    return sci, hdr, survey_weight, survey_flag, star_coords, bad_col


def _write_fits(path: Path, data: np.ndarray, header: fits.Header) -> str:
    fits.PrimaryHDU(data=data, header=header).writeto(path, overwrite=True)
    return str(path)


@pytest.mark.decision("masking.pixel_mask_source")
def test_processor_catches_saturation_strips_detected_and_preserves_survey(
    tmp_path,
):
    """Check #943 clipping, DETECTED stripping, and survey BAD preservation."""
    sci, hdr, s_wgt, s_flg, star_coords, bad_col = _make_cfis_like_ccd()
    img_p = _write_fits(tmp_path / "image-2514827-0.fits", sci, hdr)
    wgt_p = _write_fits(tmp_path / "weight-2514827-0.fits", s_wgt, hdr)
    flg_p = _write_fits(tmp_path / "flag-2514827-0.fits", s_flg, hdr)
    out_dir = tmp_path / "out"

    proc = WeightMaskProcessor(
        image_path=img_p,
        output_dir=str(out_dir),
        file_number_string="-2514827-0",
        weight_path=wgt_p,
        flag_path=flg_p,
        preserve_survey_mask=True,
        w_log=logging.getLogger("test_weightmask"),
    )
    summary = proc.process()

    with (
        fits.open(summary["weight_path"]) as hw,
        fits.open(summary["flag_path"]) as hf,
    ):
        w_out = hw[0].data
        f_out = hf[0].data
        out_hdr = hf[0].header

    # Output dtypes (FITS big-endian float32 / int16) and provenance headers
    assert (w_out.dtype.kind, w_out.dtype.itemsize) == ("f", 4)
    assert (f_out.dtype.kind, f_out.dtype.itemsize) == ("i", 2)
    assert out_hdr["WM_STRK"] is True
    assert out_hdr["WM_SRVM"] is True
    assert out_hdr["WM_FLAT"] is False
    assert out_hdr["WM_SATLV"] < 33000.0
    assert "CTYPE1" in out_hdr

    # Exact 1-to-1 invariant between zero weight and nonzero defect flag
    np.testing.assert_array_equal(w_out == 0.0, f_out != 0)

    # DETECTED bit (8) must NEVER leak into the ShapePipe defect flag
    assert np.count_nonzero(f_out & QUALITY_BITS["DETECTED"]) == 0
    assert np.count_nonzero(f_out & ~DEFECT_BITS) == 0

    # Clean unsaturated stars remain unflagged with positive weight, including
    # the one whose core the delivered flag marks as a cosmic ray
    for sy, sx in star_coords:
        assert f_out[sy, sx] == 0
        assert w_out[sy, sx] > 0.0

    # #943: 100% of clipped pixels at 32760 are flagged SAT (even though
    # header SATURATE=65535 and survey flag only marked left column)
    clipped = (sci >= 32700) & (np.arange(sci.shape[1])[None, :] >= 8)
    assert np.all((f_out[clipped] & QUALITY_BITS["SAT"]) != 0)
    assert np.all(w_out[clipped] == 0.0)

    # Static bad column from delivered survey flag is preserved as BAD
    assert np.all((f_out[:, bad_col] & QUALITY_BITS["BAD"]) != 0)
    assert np.all(w_out[:, bad_col] == 0.0)

    # Overscan outside DATASEC is marked NO_DATA and zero-weighted
    assert np.all((f_out[:, :8] & QUALITY_BITS["NO_DATA"]) != 0)
    assert np.all(w_out[:, :8] == 0.0)

    # Cosmic ray at (ny//6, nx//2 - 8) is flagged CR
    assert (
        f_out[sci.shape[0] // 6, sci.shape[1] // 2 - 8] & QUALITY_BITS["CR"]
    ) != 0

    # Weight map is rescaled inverse variance (~1/25^2 = 0.0016 ADU^-2)
    clean_sky = (w_out > 0) & (np.abs(sci - 950.0) < 100.0)
    med_w = float(np.median(w_out[clean_sky]))
    assert 0.0008 < med_w < 0.0032


@pytest.mark.decision("masking.pixel_mask_source")
def test_survey_mask_leaves_out_compact_cosmic_ray_islands(tmp_path):
    """Compact value-8 islands drop out; edges, bleeds and other bits stay."""
    flag = np.zeros((80, 40), dtype=np.int16)
    flag[10, 10:12] = 8  # cosmic-ray candidate (or star core)
    flag[20, 20] = 11  # value 8 with bad-pixel bits
    flag[:, 30] = 8  # long edge column carrying plain value 8
    flag[40, 5] = 1
    weight = np.where(flag == 0, 1, 0).astype(np.int16)
    hdr = fits.Header()
    bad = build_survey_badpix_mask(
        _write_fits(tmp_path / "flag.fits", flag, hdr),
        _write_fits(tmp_path / "weight.fits", weight, hdr),
        shape=flag.shape,
    )
    assert not bad[10, 10:12].any()
    assert bad[20, 20] and bad[40, 5] and bad[:, 30].all()
    assert np.count_nonzero(bad) == 1 + 1 + 80


def test_preserve_survey_mask_false_drops_survey_bad_column(tmp_path):
    """Without survey preservation or a flat, survey bad col is not copied."""
    sci, hdr, s_wgt, s_flg, _, bad_col = _make_cfis_like_ccd()
    img_p = _write_fits(tmp_path / "image-2514827-0.fits", sci, hdr)
    wgt_p = _write_fits(tmp_path / "weight-2514827-0.fits", s_wgt, hdr)
    flg_p = _write_fits(tmp_path / "flag-2514827-0.fits", s_flg, hdr)
    out_dir = tmp_path / "out"

    proc = WeightMaskProcessor(
        image_path=img_p,
        output_dir=str(out_dir),
        file_number_string="-2514827-0",
        weight_path=wgt_p,
        flag_path=flg_p,
        streak_masking=False,
        preserve_survey_mask=False,
    )
    summary = proc.process()
    with fits.open(summary["flag_path"]) as hf:
        f_out = hf[0].data
        assert hf[0].header["WM_SRVM"] is False
    # Bad column has normal sky flux, so without survey mask it stays clean
    assert np.count_nonzero(f_out[:, bad_col] & QUALITY_BITS["BAD"]) == 0


def test_flat_dir_loads_matching_hdu_and_flags_dead_column(tmp_path):
    """FLAT_DIR resolves header FLAT MEF, flags dead col, fails if missing."""
    sci, hdr, s_wgt, s_flg, _, _ = _make_cfis_like_ccd(shape=(128, 128))
    hdr["FLAT"] = "flat.test.fits"
    flat_dir = tmp_path / "flats"
    flat_dir.mkdir()

    # Build 2-CCD MEF flat where CCD 1 (HDU 2) has a dead column at x=90
    flat0 = np.ones((128, 128), dtype=np.float32)
    flat1 = np.ones((128, 128), dtype=np.float32)
    flat1[:, 90] = 0.01
    fits.HDUList(
        [fits.PrimaryHDU(), fits.ImageHDU(flat0), fits.ImageHDU(flat1)]
    ).writeto(flat_dir / "flat.test.fits")

    cfg = load_weightmask_config(streak_masking=False)
    flat_data, bad_mask, flat_path = resolve_flat_hdu(
        flat_dir, hdr, ccd_index=1, flat_cfg=cfg["flat_masking"]
    )
    assert flat_path == flat_dir / "flat.test.fits"
    assert flat_data.shape == (128, 128)
    assert np.all(bad_mask[:, 90])

    # Missing flat file fails loudly
    hdr_missing = hdr.copy()
    hdr_missing["FLAT"] = "nonexistent.fits"
    with pytest.raises(FileNotFoundError):
        resolve_flat_hdu(flat_dir, hdr_missing, 1, cfg["flat_masking"])

    # Missing FLAT header keyword fails loudly
    hdr_nokey = hdr.copy()
    del hdr_nokey["FLAT"]
    with pytest.raises(KeyError):
        resolve_flat_hdu(flat_dir, hdr_nokey, 1, cfg["flat_masking"])


def test_config_loading_and_helpers(tmp_path):
    """YAML overrides merge cleanly, streaks default on, bad inputs fail."""
    cfg_default = load_weightmask_config()
    assert cfg_default["streak_masking"]["enable"] is True
    assert cfg_default["cosmic_ray"]["objlim"] == 5.0
    assert cfg_default["cosmic_ray"]["dynamic_objlim"] is False

    override_yml = tmp_path / "wm.yml"
    override_yml.write_text(
        "cosmic_ray:\n  sigclip: 7.5\nstreak_masking:\n  enable: false\n",
        encoding="utf-8",
    )
    cfg_from_yml = load_weightmask_config(override_yml)
    assert cfg_from_yml["cosmic_ray"]["sigclip"] == 7.5
    assert cfg_from_yml["cosmic_ray"]["objlim"] == 5.0
    assert cfg_from_yml["cosmic_ray"]["dynamic_objlim"] is False
    assert cfg_from_yml["streak_masking"]["enable"] is False
    cfg_objlim = tmp_path / "objlim.yml"
    cfg_objlim.write_text("cosmic_ray:\n  objlim: 12.0\n", encoding="utf-8")
    assert load_weightmask_config(cfg_objlim)["cosmic_ray"]["objlim"] == 12.0

    # Explicit streak_masking overrides YAML (and works without YAML)
    cfg_forced_on = load_weightmask_config(override_yml, streak_masking=True)
    assert cfg_forced_on["streak_masking"]["enable"] is True
    cfg_forced_off = load_weightmask_config(streak_masking=False)
    assert cfg_forced_off["streak_masking"]["enable"] is False

    with pytest.raises(FileNotFoundError):
        load_weightmask_config(tmp_path / "missing.yml")

    assert parse_ccd_index("-2514827-23") == 23
    with pytest.raises(ValueError):
        parse_ccd_index("no_ccd_here")

    assert build_survey_badpix_mask() is None


def test_weightmask_runner_invocation(tmp_path):
    """Exercise weightmask_runner through CustomParser."""
    sci, hdr, s_wgt, s_flg, _, _ = _make_cfis_like_ccd(shape=(128, 128))
    img_p = _write_fits(tmp_path / "image-1000001-2.fits", sci, hdr)
    wgt_p = _write_fits(tmp_path / "weight-1000001-2.fits", s_wgt, hdr)
    flg_p = _write_fits(tmp_path / "flag-1000001-2.fits", s_flg, hdr)
    out_dir = tmp_path / "runner_out"
    out_dir.mkdir()

    parser = CustomParser()
    parser.read_dict(
        {
            "WEIGHTMASK_RUNNER": {
                "OUTPUT_SUFFIX": "weight, flag",
                "WEIGHTMASK_CONFIG": "",
                "PRESERVE_SURVEY_MASK": "True",
                "FLAT_DIR": "",
            }
        }
    )

    ret = weightmask_runner(
        input_file_list=[img_p, wgt_p, flg_p],
        run_dirs={"output": str(out_dir)},
        file_number_string="-1000001-2",
        config=parser,
        module_config_sec="WEIGHTMASK_RUNNER",
        w_log=logging.getLogger("test_weightmask_runner"),
    )
    assert ret == (None, None)
    assert (out_dir / "weight-1000001-2.fits").is_file()
    assert (out_dir / "flag-1000001-2.fits").is_file()
    with fits.open(out_dir / "flag-1000001-2.fits") as hf:
        assert hf[0].header["WM_STRK"] is True


def test_build_survey_badpix_mask_accepts_uint8_flag_image(tmp_path):
    """Unsigned uint8 flag maps must not overflow on ~SURVEY_CR_FLAG (NumPy 2)."""
    flg = np.zeros((32, 32), dtype=np.uint8)
    flg[5:8, 5:8] = 8  # compact CR island (9 px <= 50) -> dropped
    flg[0, :] = 1  # static bad row -> preserved
    flg[20:22, :] = 8  # large value-8 band (64 px > 50) -> preserved
    flg_p = _write_fits(tmp_path / "flag_u8.fits", flg, fits.Header())
    wgt = np.ones((32, 32), dtype=np.float32)
    wgt[flg != 0] = 0.0
    wgt_p = _write_fits(tmp_path / "weight_f32.fits", wgt, fits.Header())

    bad = build_survey_badpix_mask(flag_path=flg_p, weight_path=wgt_p)
    assert bad is not None
    assert not bad[5:8, 5:8].any()
    assert bad[0, :].all()
    assert bad[20:22, :].all()
