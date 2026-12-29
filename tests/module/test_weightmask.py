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
    compute_flat_bad_mask,
    load_weightmask_config,
    parse_ccd_index,
    parse_flat_run_id,
    resolve_flat_bad_mask,
    resolve_flat_path,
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
    _, hdr, _, _, _, _ = _make_cfis_like_ccd(shape=(128, 128))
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

    bad_mask, flat_path = resolve_flat_bad_mask(
        flat_dir, hdr, ccd_index=1, shape=(128, 128)
    )
    assert flat_path == flat_dir / "flat.test.fits"
    assert bad_mask.shape == (128, 128)
    assert np.all(bad_mask[:, 90])

    # Missing flat file fails loudly
    hdr_missing = hdr.copy()
    hdr_missing["FLAT"] = "nonexistent.fits"
    with pytest.raises(FileNotFoundError):
        resolve_flat_bad_mask(flat_dir, hdr_missing, 1, shape=(128, 128))

    # Missing or whitespace-only FLAT header keyword fails loudly
    for bad_val in (None, "   "):
        hdr_bad = hdr.copy()
        if bad_val is None:
            del hdr_bad["FLAT"]
        else:
            hdr_bad["FLAT"] = bad_val
        with pytest.raises(KeyError):
            resolve_flat_bad_mask(flat_dir, hdr_bad, 1, shape=(128, 128))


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
    """Unsigned uint8 flag maps do not overflow on ~SURVEY_CR_FLAG."""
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


@pytest.mark.parametrize("seed", [0, 1, 2, 3, 4])
@pytest.mark.decision("masking.pixel_mask_source")
def test_flat_bad_mask_invariants_across_random_flats(seed):
    """Randomized property test for clean local-ratio flat bad-pixel detection.

    Verifies that across random 2-amplifier flats with overscan, smooth
    vignetting, and A/B amplifier steps:
    - narrow dead columns, depressed columns, horizontal low-QE rows, dust
      pits, and hot pixels are flagged;
    - overscan borders, A/B amplifier seams, smooth vignetting, mild QE dips
      (>= 0.85), broad dust shadows (~0.92), and >=5x5 pre-2018B Elixir
      constant sentinel blocks (<= 1e-3, including along CCD edges) are never
      falsely flagged, nor are healthy pixels beside sentinel blocks.
    """
    rng = np.random.default_rng(seed)
    ny, nx = 256, 264
    overscan = 8
    mid_x = overscan + (nx - overscan) // 2

    yy, xx = np.mgrid[:ny, :nx]
    # Smooth 2D illumination gradient (~+-8%)
    yn = (yy - ny / 2) / (ny / 2)
    xn = (xx - nx / 2) / (nx / 2)
    smooth = (
        1.0
        + rng.uniform(-0.04, 0.04) * xn
        + rng.uniform(-0.04, 0.04) * yn
        - rng.uniform(0.02, 0.06) * (xn**2 + yn**2)
    ).astype(np.float32)

    # Random A/B amplifier gain step (+-15%)
    amp_step = float(rng.choice([-1.0, 1.0]) * rng.uniform(0.06, 0.15))
    flat = smooth.copy()
    flat[:, mid_x:] *= 1.0 + amp_step
    flat += rng.normal(0.0, 0.005, size=(ny, nx)).astype(np.float32)
    # Zero overscan border
    flat[:, :overscan] = 0.0

    # Inject mild QE dip (0.88) and broad smooth dust shadow (0.92) -> keep
    flat[40:44, 24:28] *= 0.88
    r2_dust = (yy - 180) ** 2 + (xx - 190) ** 2
    flat *= (1.0 - 0.08 * np.exp(-r2_dust / (2 * 14.0**2))).astype(np.float32)

    # Inject >=5x5 Elixir constant sentinel rectangles (<= 1e-3): interior +
    # top edge.
    sentinel_val = float(rng.choice([2.38419e-7, 1.0e-4]))
    flat[220:256, 170:220] = sentinel_val  # 50x36 top-edge sentinel rectangle
    flat[90:104, 150:166] = sentinel_val  # 16x14 interior sentinel rectangle

    # Inject real defects inside DATASEC on columns disjoint from cols 24:28
    # and from each other -> all MUST be flagged.
    dead_col = int(rng.integers(45, 75))
    dep_col = dead_col + 15
    low_row = int(rng.integers(120, 150))
    pit_y = int(rng.integers(25, 65))
    pit_x = int(rng.integers(mid_x + 20, nx - 30))
    hot_y = int(rng.integers(160, 200))
    hot_x = int(rng.integers(dep_col + 8, mid_x - 12))

    flat[:, dead_col] = 0.0
    flat[:, dep_col] *= 0.65
    flat[low_row, overscan + 10 : mid_x - 10] *= 0.72
    flat[pit_y : pit_y + 3, pit_x : pit_x + 4] *= 0.45
    flat[hot_y, hot_x] *= 1.45

    hdr = fits.Header()
    hdr["DATASEC"] = f"[{overscan + 1}:{nx},1:{ny}]"
    hdr["CCDSIZE"] = f"[1:{nx - overscan},1:{ny}]"
    hdr["DSECA"] = f"[{overscan + 1}:{mid_x},1:{ny}]"
    hdr["DSECB"] = f"[{mid_x + 1}:{nx},1:{ny}]"

    mask = compute_flat_bad_mask(flat, hdr)

    # Overscan is never flagged by flat mask (weightmask marks it NO_DATA)
    assert not mask[:, :overscan].any()
    # Overscan-adjacent healthy columns are not false-flagged
    assert not mask[:, overscan : overscan + 5].any()
    # Amplifier seam is never false-flagged
    seam_rows = np.ones(ny, dtype=bool)
    seam_rows[low_row] = False
    assert not mask[seam_rows, mid_x - 2 : mid_x + 2].any()
    # Mild QE dip and broad smooth dust shadow stay unflagged
    assert not mask[40:44, 24:28].any()
    assert not mask[175:186, 185:196].any()
    # >=5x5 Elixir sentinel blocks and their healthy borders stay unflagged
    assert not mask[218:256, 168:222].any()
    assert not mask[88:106, 148:168].any()
    # All injected real defects are caught
    assert mask[:, dead_col].all()
    assert mask[:, dep_col].all()
    assert mask[low_row, overscan + 10 : mid_x - 10].all()
    assert mask[pit_y : pit_y + 3, pit_x : pit_x + 4].all()
    assert mask[hot_y, hot_x]


def test_compute_flat_bad_mask_flags_nan_blocks_and_all_nan_flats():
    """Large non-finite blocks and all-NaN flats are flagged, never excused."""
    ny, nx = 96, 96
    hdr = fits.Header({"DATASEC": f"[9:{nx},1:{ny}]"})

    flat = np.ones((ny, nx), dtype=np.float32)
    flat[20:32, 30:42] = np.nan
    flat[50:60, 50:60] = np.inf
    mask = compute_flat_bad_mask(flat, hdr)
    assert mask[20:32, 30:42].all()
    assert mask[50:60, 50:60].all()
    assert not mask[:, :8].any()

    all_nan = np.full((ny, nx), np.nan, dtype=np.float32)
    mask_nan = compute_flat_bad_mask(all_nan, hdr)
    assert mask_nan[:, 8:].all()
    assert not mask_nan[:, :8].any()


@pytest.mark.decision("masking.pixel_mask_source")
def test_flat_dir_adds_bad_pixels_without_altering_weights_and_uses_cache(
    tmp_path, monkeypatch
):
    """Master flats flag missed defects in BAD, keep weights unit-flat, and cache masks."""
    sci, hdr, s_wgt, s_flg, star_coords, _ = _make_cfis_like_ccd(shape=(256, 256))
    mid_x = 8 + (256 - 8) // 2
    hdr["DSECA"] = f"[9:{mid_x},1:256]"
    hdr["DSECB"] = f"[{mid_x + 1}:256,1:256]"
    hdr["FLAT"] = "flat.R.MP9602.21AM03.fits"

    # Master flat with 15% A/B step, an unmasked dust pit, and a low-QE row
    flat = np.ones((256, 256), dtype=np.float32)
    flat[:, :8] = 0.0
    flat[:, mid_x:] = 1.15
    flat[180:183, 60:64] = 0.40  # unmasked dust pit
    flat[95, 20:100] = 0.68  # unmasked low-QE horizontal row

    flat_dir = tmp_path / "flats"
    flat_dir.mkdir()
    flat_file = flat_dir / "21Am03.flat.r3.40.01.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(flat)]).writeto(flat_file)

    img_p = _write_fits(tmp_path / "image-2602738-0.fits", sci, hdr)
    wgt_p = _write_fits(tmp_path / "weight-2602738-0.fits", s_wgt, hdr)
    flg_p = _write_fits(tmp_path / "flag-2602738-0.fits", s_flg, hdr)

    out_no_flat = tmp_path / "no_flat"
    out_with_flat = tmp_path / "with_flat"
    s0 = WeightMaskProcessor(
        image_path=img_p,
        output_dir=str(out_no_flat),
        file_number_string="-2602738-0",
        weight_path=wgt_p,
        flag_path=flg_p,
        streak_masking=False,
        flat_dir=None,
    ).process()
    s1 = WeightMaskProcessor(
        image_path=img_p,
        output_dir=str(out_with_flat),
        file_number_string="-2602738-0",
        weight_path=wgt_p,
        flag_path=flg_p,
        streak_masking=False,
        flat_dir=str(flat_dir),
    ).process()

    w0 = fits.getdata(s0["weight_path"])
    f0 = fits.getdata(s0["flag_path"])
    w1 = fits.getdata(s1["weight_path"])
    with fits.open(s1["flag_path"]) as hf:
        f1 = hf[0].data
        h1 = hf[0].header

    assert h1["WM_FLAT"] is True
    assert h1["WM_FLTF"] == "21Am03.flat.r3.40.01.fits"
    # Missed pit and horizontal row are newly flagged BAD with zero weight
    assert (f0[180:183, 60:64] == 0).all()
    assert ((f1[180:183, 60:64] & QUALITY_BITS["BAD"]) != 0).all()
    assert (w1[180:183, 60:64] == 0.0).all()
    assert ((f1[95, 20:100] & QUALITY_BITS["BAD"]) != 0).all()
    assert (w1[95, 20:100] == 0.0).all()

    # Weights stay unit-flat: amplifier B's 15% flat step does NOT shift A/B weights
    left_clean = (w1 > 0) & (np.arange(256)[None, :] >= 8) & (np.arange(256)[None, :] < mid_x)
    right_clean = (w1 > 0) & (np.arange(256)[None, :] >= mid_x)
    ratio_no_flat = float(np.median(w0[right_clean]) / np.median(w0[left_clean]))
    ratio_with_flat = float(np.median(w1[right_clean]) / np.median(w1[left_clean]))
    assert abs(ratio_with_flat - ratio_no_flat) < 0.01

    # Cache hit returns identical mask without reopening the master flat FITS
    cache_files = list((flat_dir / ".flat_bad_cache").glob("flatbad_*.npz"))
    assert len(cache_files) == 1
    orig_open = fits.open

    def _forbid_flat_open(path, *a, **kw):
        if Path(path).resolve() == flat_file.resolve():
            raise AssertionError("cache hit should not open master flat FITS")
        return orig_open(path, *a, **kw)

    monkeypatch.setattr(fits, "open", _forbid_flat_open)
    cached_mask, cached_path = resolve_flat_bad_mask(
        flat_dir, hdr, ccd_index=0, shape=(256, 256)
    )
    assert cached_path == flat_file
    assert cached_mask[180:183, 60:64].all()
    assert cached_mask[95, 20:100].all()

    # Fallback symlink shares the target flat's cache and records target name
    alias_file = flat_dir / "flat.R.MP9602.19AM05.fits.fz"
    alias_file.symlink_to(flat_file.name)
    hdr_alias = hdr.copy()
    hdr_alias["FLAT"] = "flat.R.MP9602.19AM05.fits"
    alias_mask, alias_path = resolve_flat_bad_mask(
        flat_dir, hdr_alias, ccd_index=0, shape=(256, 256)
    )
    assert alias_path == alias_file
    assert np.array_equal(alias_mask, cached_mask)

    # Corrupted .npz cache file (BadZipFile) recovers cleanly and rewrites cache
    monkeypatch.setattr(fits, "open", orig_open)
    cache_files[0].write_bytes(b"not a zip archive")
    recovered, _ = resolve_flat_bad_mask(
        flat_dir, hdr, ccd_index=0, shape=(256, 256)
    )
    assert np.array_equal(recovered, cached_mask)
    with np.load(cache_files[0], allow_pickle=False) as repaired:
        assert tuple(int(v) for v in repaired["shape"]) == (256, 256)

    # WM_FLTF records the resolved target flat filename through a symlink
    img_alias_p = _write_fits(tmp_path / "image-2424137-0.fits", sci, hdr_alias)
    s_alias = WeightMaskProcessor(
        image_path=img_alias_p,
        output_dir=str(tmp_path / "with_alias"),
        file_number_string="-2424137-0",
        weight_path=wgt_p,
        flag_path=flg_p,
        streak_masking=False,
        flat_dir=str(flat_dir),
    ).process()
    with fits.open(s_alias["flag_path"]) as hf:
        assert hf[0].header["WM_FLTF"] == flat_file.name


def test_resolve_flat_path_matches_cadc_run_names_and_versions(tmp_path):
    """Elixir FLAT headers map to highest-version .fits.fz CADC flats; exact matches win."""
    assert parse_flat_run_id("flat.R.MP9602.18BM01.fits") == "18Bm01"
    assert parse_flat_run_id("24Am01.flat.r3.40.01.fits.fz") == "24Am01"
    assert parse_flat_run_id("flat.test.fits") is None

    for name in (
        "18Bm01.flat.r3.40.01.fits.fz",
        "18Bm01.flat.r3.40.03.fits",
        "18Bm01.flat.r3.40.03.fits.fz",
    ):
        (tmp_path / name).touch()
    hdr = fits.Header({"FLAT": "flat.R.MP9602.18BM01.fits"})
    assert resolve_flat_path(tmp_path, hdr).name == "18Bm01.flat.r3.40.03.fits.fz"

    # An exact alias (e.g. symlink for truncated 19Am05 -> 19Am06) wins directly
    (tmp_path / "19Am06.flat.r3.40.01.fits.fz").touch()
    (tmp_path / "flat.R.MP9602.19AM05.fits.fz").symlink_to("19Am06.flat.r3.40.01.fits.fz")
    hdr_19 = fits.Header({"FLAT": "flat.R.MP9602.19AM05.fits"})
    assert resolve_flat_path(tmp_path, hdr_19).name == "flat.R.MP9602.19AM05.fits.fz"


@pytest.mark.parametrize("compressed", [False, True])
@pytest.mark.decision("masking.pixel_mask_source")
def test_survey_mef_dir_matches_split_files_bit_for_bit(tmp_path, compressed):
    """Reading delivered weight and flag directly from MEFs matches split FITS."""
    sci, hdr, s_wgt, s_flg, _, _ = _make_cfis_like_ccd(shape=(128, 128), seed=7)
    img_p = _write_fits(tmp_path / "image-2514827-1.fits", sci, hdr)
    wgt_p = _write_fits(tmp_path / "weight-2514827-1.fits", s_wgt, hdr)
    flg_p = _write_fits(tmp_path / "flag-2514827-1.fits", s_flg, hdr)

    mef_dir = tmp_path / "mef"
    mef_dir.mkdir()
    hdu_cls = fits.CompImageHDU if compressed else fits.ImageHDU
    ext = ".fitsfz" if compressed else ".fits"
    dummy = np.zeros_like(s_wgt)
    fits.HDUList(
        [fits.PrimaryHDU(), hdu_cls(dummy), hdu_cls(s_wgt.astype(np.float32))]
    ).writeto(mef_dir / f"weight-2514827{ext}")
    fits.HDUList(
        [fits.PrimaryHDU(), hdu_cls(dummy), hdu_cls(s_flg)]
    ).writeto(mef_dir / f"flag-2514827{ext}")

    split_out = tmp_path / "from_split"
    mef_out = tmp_path / "from_mef"
    s_split = WeightMaskProcessor(
        image_path=img_p,
        output_dir=str(split_out),
        file_number_string="-2514827-1",
        weight_path=wgt_p,
        flag_path=flg_p,
        streak_masking=False,
    ).process()

    parser = CustomParser()
    parser.read_dict(
        {
            "WEIGHTMASK_RUNNER": {
                "OUTPUT_SUFFIX": "weight, flag",
                "SURVEY_MEF_DIR": str(mef_dir),
                "PRESERVE_SURVEY_MASK": "True",
                "FLAT_DIR": "",
            }
        }
    )
    mef_out.mkdir()
    weightmask_runner(
        input_file_list=[img_p],
        run_dirs={"output": str(mef_out)},
        file_number_string="-2514827-1",
        config=parser,
        module_config_sec="WEIGHTMASK_RUNNER",
        w_log=logging.getLogger("test_weightmask_mef"),
    )

    np.testing.assert_array_equal(
        fits.getdata(mef_out / "weight-2514827-1.fits"),
        fits.getdata(s_split["weight_path"]),
    )
    np.testing.assert_array_equal(
        fits.getdata(mef_out / "flag-2514827-1.fits"),
        fits.getdata(s_split["flag_path"]),
    )

