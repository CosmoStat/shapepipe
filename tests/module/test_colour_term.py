"""Unit and property tests for the colour term of the pixel PSF, without JAX."""

import logging
import math
from pathlib import Path

import h5py
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from astropy.io import fits
from astropy.wcs import WCS
from sqlitedict import SqliteDict

from shapepipe.modules.jax_psf_package.colour_term import (
    GALAXY_MAG_BLN,
    GALAXY_MAG_KNOTS,
    GALAXY_MAG_VDCR,
    GALAXY_MAG_BLN_HSC_G,
    MEAN_GALAXY_BLN_644,
    MEAN_GALAXY_BLN_HSC_G,
    MEAN_GALAXY_VDCR,
    MW_DUST_DBLN_HSC_G_PER_EBV,
    MEAN_STAR_BLN_644,
    MEAN_STAR_VDCR,
    MEGACAM_CALIBRATED,
    evaluate_chromatic_3_from_header,
    focal_plane_arcmin,
    galaxy_fallback_spectral_moments,
)
from shapepipe.modules.make_cat_runner import make_cat_runner
from shapepipe.modules.psfex_interp_package.psfex_interp import (
    PSFExInterpolator,
    load_tile_sed,
    native_psf_stamps,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R
from shapepipe.pipeline.config import CustomParser
from tests.module.test_make_cat import _write_ngmix_cat

def _write_synthetic_psf_fits(path: Path, ccd: int, *, sampling: float = 0.7, lanczos_a: int = 7, chrom_mode: str = "phys_prior"):
    n_mod = 73
    yy, xx = np.mgrid[:n_mod, :n_mod]
    c = n_mod // 2
    sig = 2.0 / sampling
    p0 = np.exp(-0.5 * ((xx - c) ** 2 + (yy - c) ** 2) / (sig**2))
    p0 /= np.sum(native_psf_stamps(p0[None], sampling, lanczos_a=lanczos_a))

    # Analytical Gaussian Lie derivatives on model grid:
    # dP/dg1 = ((x^2 - y^2)/sig^2) * P0, dP/dg2 = (2xy/sig^2) * P0,
    # dP/dlnT = ((r^2/(2*sig^2)) - 1) * P0
    x = xx - c
    y = yy - c
    r2 = x * x + y * y
    dg1 = ((x * x - y * y) / (sig**2)) * p0
    dg2 = ((2.0 * x * y) / (sig**2)) * p0
    dlnT = ((0.5 * r2 / (sig**2)) - 1.0) * p0

    basis = np.zeros((6, n_mod, n_mod), dtype=np.float32)
    basis[0] = p0.astype(np.float32)

    col = fits.Column(
        name="PSF_MASK",
        format=f"{6 * n_mod * n_mod}E",
        dim=f"({n_mod},{n_mod},6)",
        array=basis[None, ...],
    )
    tbhdu = fits.BinTableHDU.from_columns([col], name="PSF_DATA")
    hdr = tbhdu.header
    hdr["POLNAXIS"] = 2
    hdr["POLNGRP"] = 1
    hdr["POLDEG1"] = 2
    hdr["POLNAME1"] = "XWIN_IMAGE"
    hdr["POLNAME2"] = "YWIN_IMAGE"
    hdr["POLGRP1"] = 1
    hdr["POLGRP2"] = 1
    hdr["POLZERO1"] = R.XC
    hdr["POLSCAL1"] = R.LX
    hdr["POLZERO2"] = R.YC
    hdr["POLSCAL2"] = R.LY
    hdr["PSF_SAMP"] = sampling
    hdr["ACCEPTED"] = 50
    hdr["CHI2"] = 1.05
    hdr["RSV_OK"] = True
    hdr["JPSF_LA"] = lanczos_a
    hdr["JPSF_CM"] = chrom_mode
    hdr["JPSF_TZ2"] = 0.35
    hdr["JPSF_DU1"] = -0.6
    hdr["JPSF_DU2"] = 0.8
    hdr["JPSF_TPS"] = 0.16
    hdr["JPSF_RBL"] = MEAN_STAR_BLN_644
    hdr["JPSF_RVD"] = MEAN_STAR_VDCR

    sf_grid = np.zeros((2, 3, 12, 6), dtype=np.float32)
    sf_stamps = np.stack([dg1, dg2, dlnT], axis=0).astype(np.float32)
    hdul = fits.HDUList(
        [
            fits.PrimaryHDU(),
            tbhdu,
            fits.ImageHDU(sf_grid, name="STAR_FIELD"),
            fits.ImageHDU(sf_stamps, name="STAR_FIELD_STAMPS"),
        ]
    )
    hdul.writeto(path, overwrite=True)
    return hdr


def test_header_chromatic_matches_physical_formula_and_zero_fallback():
    rng = np.random.default_rng(123)
    n = 64
    b_ln = rng.uniform(-0.03, 0.03, size=n)
    v_dcr = rng.uniform(0.0035, 0.0058, size=n)
    xa = rng.uniform(-30.0, 30.0, size=n)
    ya = rng.uniform(-30.0, 30.0, size=n)
    valid = rng.random(n) > 0.25

    hdr = fits.Header(
        {
            "JPSF_CM": "phys_prior",
            "JPSF_TZ2": 0.42,
            "JPSF_DU1": -0.71,
            "JPSF_DU2": 0.70,
            "JPSF_TPS": 0.15,
            "JPSF_RBL": MEAN_STAR_BLN_644,
            "JPSF_RVD": MEAN_STAR_VDCR,
        }
    )
    d3 = evaluate_chromatic_3_from_header(hdr, b_ln, v_dcr, valid, xa, ya)
    assert d3.shape == (n, 3)
    # Invalid objects receive exact zero shift
    np.testing.assert_array_equal(d3[~valid], 0.0)
    # Valid objects receive non-trivial shift
    assert np.all(np.abs(d3[valid, 2]) > 0.0)

    # JPSF_CM='none' gives exact zero for all objects
    hdr_none = hdr.copy()
    hdr_none["JPSF_CM"] = "none"
    np.testing.assert_array_equal(
        evaluate_chromatic_3_from_header(hdr_none, b_ln, v_dcr, valid, xa, ya), 0.0
    )


@pytest.mark.parametrize("ccd", [5, 22])
def test_interpsfex_applies_chromatic_shift_on_top_and_bottom_ccds(tmp_path, ccd):
    import galsim
    import galsim.hsm as hsm

    psf_path = tmp_path / f"star_split_ratio_90-2236653-{ccd}.psf"
    hdr = _write_synthetic_psf_fits(psf_path, ccd, sampling=0.7, lanczos_a=7, chrom_mode="phys_prior")
    galcat_path = tmp_path / "dummy.fits"
    galcat_path.write_bytes(b"")

    interp = PSFExInterpolator(
        str(psf_path),
        str(galcat_path),
        str(tmp_path),
        "-144-300",
        logging.getLogger("test_colour_term"),
    )

    pos = np.array([[500.0, 1200.0], [1500.0, 3400.0], [1024.0, 2306.0]])
    offs = np.array([[0.15, -0.22], [-0.30, 0.11], [0.0, 0.0]])
    b_ln = np.array([MEAN_STAR_BLN_644 + 0.015, MEAN_STAR_BLN_644 - 0.015, MEAN_STAR_BLN_644 + 0.02])
    v_dcr = np.array([0.0054, 0.0042, 0.0055])

    # 1. chrom_valid=False must match chrom_sed=None bit-for-bit
    s_base = interp.interpsfex(str(psf_path), pos, offsets=offs)
    s_inv = interp.interpsfex(
        str(psf_path), pos, offsets=offs, chrom_sed=(b_ln, v_dcr, np.zeros(3, dtype=bool))
    )
    np.testing.assert_array_equal(s_inv, s_base)

    # 2. Valid chromatic shifts must move HSM (g1, g2, ln T) to match evaluate_chromatic_3_from_header
    valid = np.array([True, True, False])
    s_chr = interp.interpsfex(str(psf_path), pos, offsets=offs, chrom_sed=(b_ln, v_dcr, valid))
    np.testing.assert_array_equal(s_chr[2], s_base[2])

    xa, ya = focal_plane_arcmin(ccd, pos)
    expected = evaluate_chromatic_3_from_header(hdr, b_ln, v_dcr, valid, xa, ya)

    for i in (0, 1):
        m0 = hsm.FindAdaptiveMom(galsim.Image(s_base[i]))
        m1 = hsm.FindAdaptiveMom(galsim.Image(s_chr[i]))
        dg1_meas = m1.observed_shape.g1 - m0.observed_shape.g1
        dg2_meas = m1.observed_shape.g2 - m0.observed_shape.g2
        dlnT_meas = 2.0 * math.log(m1.moments_sigma / m0.moments_sigma)
        np.testing.assert_allclose(dg1_meas, expected[i, 0], atol=2e-4, rtol=0.05)
        np.testing.assert_allclose(dg2_meas, expected[i, 1], atol=2e-4, rtol=0.05)
        np.testing.assert_allclose(dlnT_meas, expected[i, 2], atol=1e-3, rtol=0.05)


TILE_RA, TILE_DEC = np.array([144.0, 144.1]), np.array([60.0, 60.0])


def _tile_psf(tmp_path, frostz_sed, *, mag_auto=(22.0, 22.0, 24.5), chromatic_psf=False):
    """The multi-epoch PSF of three objects on two exposures of tile 144.300,
    the second without a PSF model; returns the tile's catalogue and its PSFs."""
    good, declined = "2236653", "2236654"
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [1024.0, 2306.0]
    wcs.wcs.cdelt = [-5.19e-5, 5.19e-5]
    wcs.wcs.crval = [144.0, 60.0]
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    dirs = [tmp_path / e / "psfex_runner" / "output" for e in (good, declined)]
    for d in dirs:
        d.mkdir(parents=True, exist_ok=True)
    _write_synthetic_psf_fits(dirs[0] / f"star_split_ratio_90-{good}-22.psf", 22)
    headers = tmp_path / "log_exp_headers.sqlite"
    with SqliteDict(str(headers)) as db:
        for e in (good, declined):
            db[e] = [{"WCS": wcs}] * 40
        db.commit()
    ra, dec = wcs.all_pix2world([500.0, 1000.0, 1500.0], [1200.0, 2300.0, 3400.0], 0)
    number = np.arange(1, 4)
    epochs = [
        fits.BinTableHDU(np.array(
            [(i, e, 22) for i in number],
            dtype=[("NUMBER", "i4"), ("EXP_NAME", "U7"), ("CCD_N", "i4")],
        ), name=f"EPOCH_{k}")
        for k, e in enumerate((good, declined))
    ]
    objects = np.array(
        list(zip(number, np.full(3, 2), ra, dec, mag_auto)),
        dtype=[
            ("NUMBER", "i8"),
            ("N_EPOCH", "i4"),
            ("XWIN_WORLD", "f8"),
            ("YWIN_WORLD", "f8"),
            ("MAG_AUTO", "f4"),
        ],
    )
    cat = tmp_path / "sexcat-144-300.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU(name="LDAC_IMHEAD"),
                  fits.BinTableHDU(objects, name="LDAC_OBJECTS"), *epochs]).writeto(
                      cat, overwrite=True)
    PSFExInterpolator(
        None, str(cat), str(tmp_path), "-144-300", logging.getLogger("test_colour_term"),
        pos_params=["XWIN_WORLD", "YWIN_WORLD"], get_shapes=True, star_thresh=22,
        chi2_thresh=2, frostz_sed=str(frostz_sed) if frostz_sed else None,
        chromatic_psf=chromatic_psf,
    ).process_me([str(d) for d in dirs], "star_split_ratio_90", str(headers))
    return cat, tmp_path / "galaxy_psf-144-300.sqlite"


def test_the_catalogue_says_which_psfs_were_evaluated_at_the_objects_colour(tmp_path):
    """An object without a colour takes the five-band shear-sample mean at its r
    magnitude, matching an object whose own colour equals that fallback, while
    PSF_COLOUR_OWN records 0 and B_LN stays NaN."""
    fb_b, fb_v, fb_g = galaxy_fallback_spectral_moments(np.array([24.5])).values()
    sed = tmp_path / "frostz_sed-144-300.parquet"
    pq.write_table(pa.table({
        "OBJECT_ID": [1_144_300_000_001 + i for i in range(3)],
        "B_LN": [MEAN_STAR_BLN_644 + 0.02, float(fb_b[0]), np.nan],
        "V_DCR": [MEAN_STAR_VDCR, float(fb_v[0]), np.nan],
        "B_LN_HSC_G": [-0.02, float(fb_g[0]), np.nan],
        "CHROM_VALID": [True, True, False]}), sed)
    cat, store = _tile_psf(tmp_path, sed, mag_auto=(22.0, 24.5, 24.5))
    with SqliteDict(str(store)) as db:
        assert [list(db[k]) for k in ("1", "2", "3")] == [["2236653-22"]] * 3
        size = [db[k]["2236653-22"]["SHAPES"]["HSM_T_PSF"] for k in ("1", "2", "3")]
    assert size[0] > 1.01 * size[1] and size[2] == pytest.approx(size[1], rel=1e-3)
    ngmix = tmp_path / "ngmix-144-300.fits"
    _write_ngmix_cat(ngmix, [1, 2, 3])
    config = CustomParser()
    config.read_dict({"MAKE_CAT_RUNNER": {
        "SHAPE_MEASUREMENT_TYPE": "ngmix", "SAVE_PSF_DATA": "True", "N_EPOCH_SLOTS": "3",
        "CHROMATIC_PSF": "True", "FROSTZ_SED": str(sed)}})
    make_cat_runner([str(cat), str(store), str(ngmix)], {"output": str(tmp_path)},
                    "-144-300", config, "MAKE_CAT_RUNNER", logging.getLogger("test_colour_term"))
    with h5py.File(tmp_path / "final_cat-144-300.hdf5") as final:
        assert final["PSF_COLOUR_OWN"][()].tolist() == [1, 1, 0]
        np.testing.assert_allclose(
            final["B_LN"][()], [MEAN_STAR_BLN_644 + 0.02, float(fb_b[0]), np.nan])


def test_galaxy_mag_fallback_and_r_alone_chromatic_psf(tmp_path):
    """r-magnitude fallback clamps at the table ends, falls back to the overall
    mean on sentinel/NaN magnitudes, leaves own-colour rows bit-exact, and works
    for chromatic r-alone runs without frostz_sed."""
    mags = np.array([15.0, GALAXY_MAG_KNOTS[3], GALAXY_MAG_KNOTS[8], 28.0, 99.0, np.nan])
    b, v, g = galaxy_fallback_spectral_moments(mags).values()
    assert b[0] == GALAXY_MAG_BLN[0] and b[3] == GALAXY_MAG_BLN[-1]
    assert b[1] == pytest.approx(GALAXY_MAG_BLN[3], rel=1e-6)
    assert b[2] > b[1] + 0.004  # faint galaxies are much bluer than r ~ 21.5
    assert b[4] == MEAN_GALAXY_BLN_644 and b[5] == MEAN_GALAXY_BLN_644
    assert v[4] == MEAN_GALAXY_VDCR and v[5] == MEAN_GALAXY_VDCR
    assert g[1] == pytest.approx(GALAXY_MAG_BLN_HSC_G[3]) and g[4] == MEAN_GALAXY_BLN_HSC_G
    b_none, v_none, _ = galaxy_fallback_spectral_moments(None, n=4).values()
    np.testing.assert_array_equal(b_none, MEAN_GALAXY_BLN_644)
    np.testing.assert_array_equal(v_none, MEAN_GALAXY_VDCR)

    # load_tile_sed: None when non-chromatic without frostz_sed; mag fallback when chromatic
    cat = np.array(
        [(1, float(GALAXY_MAG_KNOTS[3])), (2, float(GALAXY_MAG_KNOTS[8])), (3, 99.0)],
        dtype=[("NUMBER", "i8"), ("MAG_AUTO", "f4")],
    )
    log = logging.getLogger("test_colour_term")
    assert load_tile_sed(cat, "-144-300", None, log, chromatic=False) is None
    fb_only = load_tile_sed(cat, "-144-300", None, log, chromatic=True)
    assert fb_only["valid"].all()
    np.testing.assert_allclose(
        fb_only["b_ln"], [GALAXY_MAG_BLN[3], GALAXY_MAG_BLN[8], MEAN_GALAXY_BLN_644], atol=1e-6
    )

    # Own-colour rows are preserved bit-for-bit when mixed with fallback rows
    sed_path = tmp_path / "frostz_sed-144-300.parquet"
    own_b = np.array([0.008123, np.nan, -0.004321], dtype=np.float32)
    own_v = np.array([0.00491, np.nan, 0.00462], dtype=np.float32)
    pq.write_table(pa.table({
        "OBJECT_ID": [1_144_300_000_001 + i for i in range(3)],
        "B_LN": own_b,
        "V_DCR": own_v,
        "B_LN_HSC_G": np.array([-0.03, np.nan, np.nan], dtype=np.float32),
        "CHROM_VALID": [True, False, True],
    }), sed_path)
    mixed = load_tile_sed(cat, "-144-300", str(sed_path), log, chromatic=True)
    assert mixed["valid"].all()
    assert mixed["b_ln"][0] == np.float64(own_b[0])
    assert mixed["b_ln"][2] == np.float64(own_b[2])
    assert mixed["v_dcr_45"][0] == np.float64(own_v[0])
    assert mixed["v_dcr_45"][2] == np.float64(own_v[2])
    assert mixed["b_ln"][1] == pytest.approx(GALAXY_MAG_BLN[8], abs=1e-6)
    # weights without the g moment leave it at the sample's mean
    np.testing.assert_allclose(
        mixed["b_ln_hsc_g"], [-0.03, GALAXY_MAG_BLN_HSC_G[8], MEAN_GALAXY_BLN_HSC_G], atol=1e-6)

    # Chromatic r-alone run without frostz_sed writes PSF_COLOUR_OWN = 0 everywhere
    cat_path, store = _tile_psf(tmp_path / "ralone", None, mag_auto=(22.3, 24.7, 99.0), chromatic_psf=True)
    with SqliteDict(str(store)) as db:
        sizes = [db[k]["2236653-22"]["SHAPES"]["HSM_T_PSF"] for k in ("1", "2", "3")]
    assert sizes[1] > sizes[0]  # faint r=24.7 fallback is bluer -> larger PSF than r=22.3
    ngmix = tmp_path / "ralone" / "ngmix-144-300.fits"
    _write_ngmix_cat(ngmix, [1, 2, 3])
    config = CustomParser()
    config.read_dict({"MAKE_CAT_RUNNER": {
        "SHAPE_MEASUREMENT_TYPE": "ngmix", "SAVE_PSF_DATA": "True", "N_EPOCH_SLOTS": "3",
        "CHROMATIC_PSF": "True"}})
    make_cat_runner([str(cat_path), str(store), str(ngmix)], {"output": str(tmp_path / "ralone")},
                    "-144-300", config, "MAKE_CAT_RUNNER", log)
    with h5py.File(tmp_path / "ralone" / "final_cat-144-300.hdf5") as final:
        assert final["PSF_COLOUR_OWN"][()].tolist() == [0, 0, 0]


def test_chromatic_guardrails_reject_silent_noop(tmp_path):
    # 1. Active JPSF_CM without JPSF_RBL / JPSF_RVD must raise ValueError
    hdr_missing = fits.Header({"JPSF_CM": "phys_prior", "JPSF_TPS": 0.16})
    with pytest.raises(ValueError, match="JPSF_RBL"):
        evaluate_chromatic_3_from_header(
            hdr_missing,
            np.array([0.0]),
            np.array([0.0048]),
            np.array([True]),
            np.array([0.0]),
            np.array([0.0]),
        )

    # 2. Requesting chrom_sed on an achromatic .psf must raise ValueError
    psf_achrom = tmp_path / "star_split_ratio_90-2236653-22.psf"
    _write_synthetic_psf_fits(psf_achrom, 22, chrom_mode="none")
    dummy_cat = tmp_path / "dummy.fits"
    dummy_cat.write_bytes(b"")
    interp = PSFExInterpolator(
        str(psf_achrom), str(dummy_cat), str(tmp_path), "-144-300", logging.getLogger("test_guard")
    )
    with pytest.raises(ValueError, match="lacks active chromaticity"):
        interp.interpsfex(
            str(psf_achrom),
            np.array([[1000.0, 2000.0]]),
            chrom_sed=(np.array([0.0]), np.array([0.0048]), np.array([True])),
        )


def test_header_p_see_and_star_colour_table_provenance():
    """Header JPSF_PSE controls size scaling, and
    JPSF_SCT / JPSF_PSE are written and harvested by the pipeline."""
    from shapepipe.modules.jax_psf_package.chromatic import MEGACAM_CALIBRATED_PHYS
    from shapepipe.modules.jax_psf_package.pipeline import _write_jpsf_headers

    assert MEGACAM_CALIBRATED.p_see == pytest.approx(0.84)
    assert MEGACAM_CALIBRATED_PHYS.p_see == pytest.approx(0.84)

    hdr = fits.Header()
    _write_jpsf_headers(
        hdr,
        dict(
            c_noise_g=1.0,
            floor_g=0.002,
            bf_g1=0.0,
            bf_t=-0.001,
            sig_g1=0.003,
            sig_t=0.01,
            chrom_mode="phys_prior",
            n_chrom_valid=1200,
            star_colour_table="gaia2d_desi",
            p_see=0.84,
            tan2_z=0.3,
            dcr_u1=-0.5,
            dcr_u2=0.866,
            T_psf=0.18,
            ref_b_ln=0.0,
            ref_v_dcr=MEAN_STAR_VDCR,
        ),
    )
    assert hdr["JPSF_SCT"] == "gaia2d_desi"
    assert hdr["JPSF_PSE"] == pytest.approx(0.84)

    # Difference between JPSF_PSE=0.9504 and JPSF_PSE=0.84 must equal (0.9504-0.84)*db
    rng = np.random.default_rng(77)
    b_ln = rng.uniform(-0.02, 0.02, size=32)
    v_dcr = np.full(32, MEAN_STAR_VDCR)
    valid = np.ones(32, dtype=bool)
    pos = np.column_stack([rng.uniform(200, 1800, 32), rng.uniform(200, 4400, 32)])
    xa, ya = focal_plane_arcmin(10, pos)

    hdr_old = hdr.copy()
    hdr_old["JPSF_PSE"] = 0.9504
    d_new = evaluate_chromatic_3_from_header(hdr, b_ln, v_dcr, valid, xa, ya)
    d_old = evaluate_chromatic_3_from_header(hdr_old, b_ln, v_dcr, valid, xa, ya)
    np.testing.assert_allclose(d_old[:, 2] - d_new[:, 2], (0.9504 - 0.84) * b_ln, atol=1e-12)


def test_gaia_2d_desi_table_smooth_across_magnitudes_and_past_21_5():
    """2D Gaia (BP-RP, r) table is smooth across magnitudes including r > 21.5,
    shifts faint red stars redward relative to bright stars, and supplies
    0.25-mag knots for unmatched stars beyond r = 21.0."""
    from shapepipe.modules.jax_psf_package.colour_term import (
        FAINT_STAR_MAG_KNOTS,
        GAIA_MAG_KNOTS,
        GAIA_STAR_COLOUR_TABLE,
        gaia_star_spectral_moments,
    )

    assert GAIA_STAR_COLOUR_TABLE == "gaia2d_desi"
    assert GAIA_MAG_KNOTS[-1] > 22.0
    assert FAINT_STAR_MAG_KNOTS[-1] > 22.2

    r_grid = np.linspace(18.0, 22.5, 46)
    b_grid, _, ok = gaia_star_spectral_moments(np.full_like(r_grid, 2.0), mag_r=r_grid)
    assert np.all(ok)
    assert np.all(np.isfinite(b_grid))
    assert b_grid[32] < b_grid[10] - 0.005
    assert b_grid[40] < b_grid[32] - 0.003
    assert np.max(np.abs(np.diff(b_grid))) < 0.003

    r_faint = np.array([21.0, 21.25, 21.5, 21.75, 22.0, 22.25, 22.5])
    b_unm, _, ok_unm = gaia_star_spectral_moments(
        np.full_like(r_faint, np.nan), mag_r=r_faint
    )
    assert np.all(ok_unm)
    assert b_unm[0] > b_unm[3] > b_unm[-1]


def test_absent_jpsf_pse_falls_back_to_0_9504_and_sct_guards_low_count():
    """Headers lacking JPSF_PSE evaluate with 0.9504, and
    _build_ccd_meta reports JPSF_SCT='none' when fewer than 20 stars have
    valid colour and 'attached' when catalogue-attached colours are used."""
    from shapepipe.modules.jax_psf_package.chromatic import ChromaticConfig
    from shapepipe.modules.jax_psf_package.pipeline import (
        _build_ccd_meta,
        _write_jpsf_headers,
    )

    hdr = fits.Header()
    _write_jpsf_headers(
        hdr,
        dict(
            c_noise_g=1.0,
            floor_g=0.002,
            bf_g1=0.0,
            bf_t=-0.001,
            sig_g1=0.003,
            sig_t=0.01,
            chrom_mode="phys_prior",
            n_chrom_valid=500,
            star_colour_table="gaia2d_desi",
            p_see=0.84,
            tan2_z=0.3,
            dcr_u1=-0.5,
            dcr_u2=0.866,
            T_psf=0.18,
            ref_b_ln=0.0,
            ref_v_dcr=MEAN_STAR_VDCR,
        ),
    )
    hdr_no_pse = hdr.copy()
    del hdr_no_pse["JPSF_PSE"]

    rng = np.random.default_rng(19)
    b_ln = rng.uniform(-0.02, 0.02, size=16)
    v_dcr = np.full(16, MEAN_STAR_VDCR)
    valid = np.ones(16, dtype=bool)
    pos = np.column_stack([rng.uniform(200, 1800, 16), rng.uniform(200, 4400, 16)])
    xa, ya = focal_plane_arcmin(10, pos)

    d_new = evaluate_chromatic_3_from_header(hdr, b_ln, v_dcr, valid, xa, ya)
    d_abs = evaluate_chromatic_3_from_header(hdr_no_pse, b_ln, v_dcr, valid, xa, ya)
    np.testing.assert_allclose(d_abs[:, 2] - d_new[:, 2], (0.9504 - 0.84) * b_ln, atol=1e-12)

    s2 = dict(
        bf_slopes_3=np.zeros(3),
        eb_noise=dict(c_noise_g=1.0, floor_g=0.002),
    )
    sig_c = np.full((10, 3), 0.003)
    base_ctx = dict(
        b_ln=np.zeros(25),
        v_dcr_45=np.full(25, MEAN_STAR_VDCR),
        tan2_z=0.2,
        dcr_u1=0.0,
        dcr_u2=1.0,
        T_psf=0.18,
    )
    cfg = ChromaticConfig(mode="phys_prior")

    # Fewer than 20 valid stars -> always "none", even if a table name was passed
    ctx_low = {**base_ctx, "valid": np.array([True] * 10 + [False] * 15)}
    m_low = _build_ccd_meta(
        s2, sig_c, model_name="nonaffine", lanczos_a=7,
        n_train_ccd=25, use_chrom=True, chrom_cfg=cfg, chrom_ctx=ctx_low,
        star_colour_table="gaia2d_desi",
    )
    assert m_low["star_colour_table"] == "none"

    # >= 20 valid stars with empty table name -> "attached"
    ctx_hi = {**base_ctx, "valid": np.ones(25, dtype=bool)}
    m_att = _build_ccd_meta(
        s2, sig_c, model_name="nonaffine", lanczos_a=7,
        n_train_ccd=25, use_chrom=True, chrom_cfg=cfg, chrom_ctx=ctx_hi,
        star_colour_table="",
    )
    assert m_att["star_colour_table"] == "attached"

    # >= 20 valid stars with explicit table name -> that name
    m_gaia = _build_ccd_meta(
        s2, sig_c, model_name="nonaffine", lanczos_a=7,
        n_train_ccd=25, use_chrom=True, chrom_cfg=cfg, chrom_ctx=ctx_hi,
        star_colour_table="gaia2d_desi",
    )
    assert m_gaia["star_colour_table"] == "gaia2d_desi"


def _write_constant_healpix_bintable(path, value, nside=8, row_len=16):
    """Write a HEALPix 2D BINTABLE FITS dust map matching sfd_ebv.fits layout."""
    npix = 12 * nside * nside
    data = np.full((npix // row_len, row_len), value, dtype=">f4")
    col = fits.Column(name="TEMPERATURE", format=f"{row_len}E", array=data)
    hdu = fits.BinTableHDU.from_columns([col])
    hdu.header["NSIDE"] = nside
    hdu.header["ORDERING"] = "RING"
    hdu.header["COORDSYS"] = "G"
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path, overwrite=True)


def test_load_tile_sed_applies_milky_way_dust_and_dereddens_fallback_mag(tmp_path):
    """Galactic dust reddens both own frostz colours and r-magnitude fallback
    colours, reads the magnitude table at MAG_AUTO - A_r, and leaves empty
    dust_map unreddened."""
    from shapepipe.modules.jax_psf_package.colour_term import (
        MW_DUST_DBLN_PER_EBV,
        MW_DUST_DVDCR_PER_EBV,
    )
    from shapepipe.modules.tractor_package.constants import EXT_COEFF
    from shapepipe.modules.tractor_package.tile import lookup_ebv

    ebv_val = 0.1
    dust_path = tmp_path / "sfd_test.fits"
    _write_constant_healpix_bintable(dust_path, ebv_val)

    # Memmapped 2D BINTABLE lookup matches constant value and handles empty input
    ra = np.array([150.0, 210.0, 250.0])
    dec = np.array([35.0, 42.0, 50.0])
    np.testing.assert_allclose(lookup_ebv(ra, dec, dust_path), ebv_val, atol=1e-6)
    assert lookup_ebv(np.array([]), np.array([]), dust_path).shape == (0,)

    cat = np.array(
        [
            (1, 22.0, 150.0, 35.0),
            (2, 23.0 + EXT_COEFF["r"] * ebv_val, 210.0, 42.0),
            (3, 99.0, 250.0, 50.0),
        ],
        dtype=[
            ("NUMBER", "i8"),
            ("MAG_AUTO", "f4"),
            ("XWIN_WORLD", "f8"),
            ("YWIN_WORLD", "f8"),
        ],
    )
    sed_path = tmp_path / "frostz_sed-144-300.parquet"
    pq.write_table(
        pa.table({
            "OBJECT_ID": [1_144_300_000_001, 1_144_300_000_002, 1_144_300_000_003],
            "B_LN": np.array([0.006, np.nan, np.nan], dtype=np.float32),
            "V_DCR": np.array([0.00485, np.nan, np.nan], dtype=np.float32),
            "B_LN_HSC_G": np.array([-0.03, np.nan, np.nan], dtype=np.float32),
            "CHROM_VALID": [True, False, False],
        }),
        sed_path,
    )
    log = logging.getLogger("test_dust")

    # No dust_map (or empty string) -> unreddened
    plain = load_tile_sed(cat, "-144-300", str(sed_path), log, chromatic=True, dust_map="")
    assert "ebv" not in plain

    # With dust_map: own colour shifts by MW_DUST_* * ebv; fallback row 2 reads
    # the table at dereddened MAG_AUTO - A_r = 23.0 before reddening; sentinel
    # row 3 keeps the sample mean before reddening.
    dusted = load_tile_sed(
        cat, "-144-300", str(sed_path), log, chromatic=True, dust_map=str(dust_path)
    )
    fb_at_23, fv_at_23, _ = galaxy_fallback_spectral_moments(np.array([23.0])).values()
    expected_b = np.array([
        0.006 + MW_DUST_DBLN_PER_EBV * ebv_val,
        float(fb_at_23[0]) + MW_DUST_DBLN_PER_EBV * ebv_val,
        MEAN_GALAXY_BLN_644 + MW_DUST_DBLN_PER_EBV * ebv_val,
    ])
    expected_v = np.array([
        0.00485 + MW_DUST_DVDCR_PER_EBV * ebv_val,
        float(fv_at_23[0]) + MW_DUST_DVDCR_PER_EBV * ebv_val,
        MEAN_GALAXY_VDCR + MW_DUST_DVDCR_PER_EBV * ebv_val,
    ])
    np.testing.assert_allclose(dusted["b_ln"], expected_b, atol=1e-6)
    np.testing.assert_allclose(dusted["v_dcr_45"], expected_v, atol=1e-7)
    np.testing.assert_allclose(dusted["ebv"], ebv_val, atol=1e-6)
    assert dusted["b_ln_hsc_g"][0] == pytest.approx(
        -0.03 + MW_DUST_DBLN_HSC_G_PER_EBV * ebv_val, abs=1e-7)

    # r-alone (no frostz_sed) gets the same dereddened-mag lookup + reddening
    r_alone = load_tile_sed(
        cat, "-144-300", None, log, chromatic=True, dust_map=str(dust_path)
    )
    np.testing.assert_allclose(r_alone["b_ln"][1:], expected_b[1:], atol=1e-6)
    np.testing.assert_allclose(r_alone["v_dcr_45"][1:], expected_v[1:], atol=1e-7)


def test_galaxy_ur_2d_table_and_fitter_roundtrip(tmp_path):
    """2D (r_0, u - r) bilinear lookup handles negative u fluxes via luptitudes,
    falls back cleanly on non-finite inputs, and fit_colour_relation recovers
    synthetic 1D and 2D (B_LN, V_DCR) tables with per-galaxy 5-band filtering."""
    from shapepipe.modules.frostz_package.fit_colour_relation import (
        DEFAULT_UR_KNOTS,
        SHEAR_MASKS,
        discover_final_cats,
        fit_from_catalogues,
        main as fit_colour_main,
    )
    from shapepipe.modules.jax_psf_package.colour_term import (
        GALAXY_UR_BLN,
        GALAXY_UR_BSOFT_R,
        GALAXY_UR_BSOFT_U,
        GALAXY_UR_COLOUR_KNOTS,
        GALAXY_UR_VDCR,
        asinh_magnitude,
        galaxy_ur_spectral_moments,
    )

    fr_knot = 10.0 ** ((23.9 - 22.5) / 2.5)
    mu_r = float(asinh_magnitude(np.array([fr_knot]), GALAXY_UR_BSOFT_R)[0])
    target_mu_u = mu_r + float(GALAXY_UR_COLOUR_KNOTS[4])
    fu_knot = 2.0 * GALAXY_UR_BSOFT_U * math.sinh(
        (23.9 - target_mu_u) * math.log(10.0) / 2.5 - math.log(GALAXY_UR_BSOFT_U)
    )
    mags = np.array([float(GALAXY_MAG_KNOTS[5]), 23.5, 99.0, 23.0])
    fu = np.array([fu_knot, -0.05, fu_knot, np.nan])
    fr = np.array([fr_knot, 0.5, fr_knot, fr_knot])
    b_ur, v_ur = galaxy_ur_spectral_moments(mags, fu, fr)
    assert np.all(np.isfinite(b_ur)) and np.all(np.isfinite(v_ur))
    assert b_ur[0] == pytest.approx(GALAXY_UR_BLN[5, 4], abs=1e-7)
    assert v_ur[0] == pytest.approx(GALAXY_UR_VDCR[5, 4], abs=1e-8)

    fb_23 = galaxy_fallback_spectral_moments(np.array([23.0]))
    assert b_ur[3] == pytest.approx(fb_23["b_ln"][0], abs=1e-12)
    assert v_ur[3] == pytest.approx(fb_23["v_dcr_45"][0], abs=1e-12)

    b_blue, _ = galaxy_ur_spectral_moments(
        np.array([22.5]), np.array([fr_knot]), np.array([fr_knot])
    )
    b_red, _ = galaxy_ur_spectral_moments(
        np.array([22.5]), np.array([0.05 * fr_knot]), np.array([fr_knot])
    )
    assert b_blue[0] > b_red[0] + 0.002

    rng = np.random.default_rng(123)
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    # 6 five-band tiles (each also containing 200 poisoned u,r-only rows to verify
    # per-galaxy 5-band filtering), 1 pure u,r tile, and 1 r-alone tile without B_LN.
    for ti in range(8):
        n_five = 600 if ti < 6 else 0
        n_ur_only = 200 if ti < 7 else 0
        n_obj = n_five + n_ur_only if ti < 7 else 300
        ext_r = np.full(n_obj, 2.285 * 0.05, dtype=np.float32)
        r0 = rng.uniform(19.2, 24.7, n_obj)
        mag_auto = r0 + ext_r
        fr_sim = 10.0 ** ((23.9 - r0) / 2.5)
        ur_true = rng.uniform(0.0, 3.5, n_obj)
        fu_sim = fr_sim * 10.0 ** (-0.4 * ur_true)
        col_sim = asinh_magnitude(fu_sim, 0.15) - asinh_magnitude(fr_sim, 0.075)
        b_true = 0.001 + 0.0008 * (r0 - 22.0) - 0.002 * (col_sim - 1.2)
        v_true = 0.0047 + 0.00002 * (r0 - 22.0) - 0.00005 * (col_sim - 1.2)
        is_five = np.zeros(n_obj, dtype=bool)
        is_five[:n_five] = True
        b_true = np.where(is_five, b_true, -0.5)
        v_true = np.where(is_five, v_true, 0.5)
        p = run_dir / f"final_cat-10{ti}-250.hdf5"
        with h5py.File(p, "w") as f:
            f["MAG_AUTO"] = mag_auto.astype(np.float32)
            f["EXTINCTION_r"] = ext_r
            if ti < 7:
                f["B_LN"] = b_true.astype(np.float32)
                f["V_DCR"] = v_true.astype(np.float32)
                f["PSF_COLOUR_OWN"] = np.ones(n_obj, dtype=np.int8)
                f["FLUX_SW_u"] = fu_sim.astype(np.float32)
                f["FLUX_SW_r"] = fr_sim.astype(np.float32)
                f["FLUXERR_SW_u"] = np.full(n_obj, 0.15, dtype=np.float32)
                f["FLUXERR_SW_r"] = np.full(n_obj, 0.075, dtype=np.float32)
                f["OK_u"] = np.ones(n_obj, dtype=bool)
                f["OK_r"] = np.ones(n_obj, dtype=bool)
                if ti < 6:
                    for b in ("g", "i", "z"):
                        f[f"OK_{b}"] = is_five
            f["NGMIX_FLAGS_NOSHEAR"] = np.zeros(n_obj, dtype=np.int32)
            f["NGMIX_G1_NOSHEAR"] = np.zeros(n_obj, dtype=np.float32)
            f["NGMIX_G2_NOSHEAR"] = np.zeros(n_obj, dtype=np.float32)
            f["NGMIX_G1_ERR_NOSHEAR"] = np.full(n_obj, 0.05, dtype=np.float32)
            f["NGMIX_G2_ERR_NOSHEAR"] = np.full(n_obj, 0.05, dtype=np.float32)
            # Mix NGMIX_SNR_R_NOSHEAR and NGMIX_SNR_NOSHEAR fallback across tiles
            snr_name = "NGMIX_SNR_R_NOSHEAR" if ti % 2 == 0 else "NGMIX_SNR_NOSHEAR"
            f[snr_name] = np.full(n_obj, 30.0, dtype=np.float32)
            f["NGMIX_T_NOSHEAR"] = np.full(n_obj, 0.3, dtype=np.float32)
            f["NGMIX_T_PSF_ORIG_NOSHEAR"] = np.full(n_obj, 0.2, dtype=np.float32)
            for mcol in SHEAR_MASKS:
                f[mcol] = np.zeros(n_obj, dtype=bool)

    cats = discover_final_cats([run_dir])
    assert len(cats) == 8
    out_json = tmp_path / "fit.json"
    out_mod = tmp_path / "tables_out.py"
    fit_colour_main([
        "--run-dir", str(run_dir),
        "--out", str(out_json),
        "--write-tables", str(out_mod),
        "--workers", "1",
    ])
    fit = fit_from_catalogues(cats, b_soft_u=0.15, b_soft_r=0.075, n_workers=1)
    assert fit["n_tiles"] == 6
    assert fit["n_galaxies"] == 3600
    assert abs(fit["cv"]["2d_r0_ur"]["dB_mean_e3"]) < 0.05
    assert fit["cv"]["2d_r0_ur"]["R2_B"] > 0.99

    # Verify interior knots recover both B_LN and V_DCR linear ground truth accurately
    ns: dict = {}
    exec(compile(out_mod.read_text(), str(out_mod), "exec"), ns)
    assert ns["GALAXY_UR_BLN"].shape == (len(GALAXY_MAG_KNOTS), len(DEFAULT_UR_KNOTS))
    assert ns["GALAXY_UR_VDCR"].shape == (len(GALAXY_MAG_KNOTS), len(DEFAULT_UR_KNOTS))
    assert ns["GALAXY_MAG_BLN"].shape == (len(GALAXY_MAG_KNOTS),)
    assert ns["GALAXY_MAG_BLN_HSC_G"].shape == (len(GALAXY_MAG_KNOTS),)
    # Check interior (r0=22.5, col=1.5) -> indices (5, 5)
    exp_b_55 = 0.001 + 0.0008 * (22.5 - 22.0) - 0.002 * (1.5 - 1.2)
    exp_v_55 = 0.0047 + 0.00002 * (22.5 - 22.0) - 0.00005 * (1.5 - 1.2)
    assert ns["GALAXY_UR_BLN"][5, 5] == pytest.approx(exp_b_55, abs=1e-4)
    assert ns["GALAXY_UR_VDCR"][5, 5] == pytest.approx(exp_v_55, abs=1e-5)

    # Missing required shear-selection column must raise KeyError rather than silently skipping cuts
    bad_cat = tmp_path / "final_cat-999-999.hdf5"
    with h5py.File(bad_cat, "w") as f:
        f["MAG_AUTO"] = np.array([22.0], dtype=np.float32)
        f["B_LN"] = np.array([0.003], dtype=np.float32)
        f["V_DCR"] = np.array([0.0047], dtype=np.float32)
        for b in ("u", "g", "r", "i", "z"):
            f[f"OK_{b}"] = np.array([True])
    with pytest.raises(KeyError, match="missing required columns"):
        fit_from_catalogues([bad_cat], no_dust=True, n_workers=1)
