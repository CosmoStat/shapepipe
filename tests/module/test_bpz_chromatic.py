"""Unit and property tests for pure-NumPy PhotoPipe BPZ chromatic PSF hooks."""

import logging
import math
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from shapepipe.modules.jax_psf_package.bpz_chromatic import (
    LAM_REF_NM,
    MEAN_STAR_BLN_644,
    MEAN_STAR_VDCR,
    MEGACAM_CALIBRATED,
    BPZChromaticTable,
    candidate_tiles_for_sky_box,
    evaluate_chromatic_3_from_header,
    focal_plane_arcmin,
    load_tile_bpz,
    parse_tile_id,
    star_spectral_moments,
)
from shapepipe.modules.psfex_interp_package.psfex_interp import (
    PSFExInterpolator,
    native_psf_stamps,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R


def _write_synthetic_bpz_npz(path: Path, lam0: float = 640.0):
    z_grid = np.linspace(0.0, 3.5, 36)
    tb_grid = np.linspace(1.0, 6.0, 11)
    zz, tt = np.meshgrid(z_grid, tb_grid, indexing="ij")
    # Smooth realistic lam_eff [nm] in MegaCam r.MP9602
    lam_eff = 640.0 + 4.0 * np.sin(zz) - 1.5 * (tt - 3.0)
    var_ln = np.full_like(lam_eff, 0.0044)
    # b_ln(lam0) = -<ln(lam/lam0)> = -ln(lam_eff/lam0) + 0.5*var_ln
    b_ln = -np.log(lam_eff / lam0) + 0.5 * var_ln
    v_dcr = 0.0048 + 0.0002 * (tt - 3.5) / 2.5
    np.savez(
        path,
        z_grid=z_grid,
        tb_grid=tb_grid,
        lam_eff=lam_eff,
        b_ln=b_ln,
        var_ln=var_ln,
        V_dcr=v_dcr,
    )
    return z_grid, tb_grid, lam_eff, b_ln, var_ln, v_dcr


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
    hdr["JPSF_CDT"] = 0.0
    hdr["JPSF_CG1"] = 0.0
    hdr["JPSF_CG2"] = 0.0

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


def test_bpz_table_reference_alignment_and_validity(tmp_path):
    p640 = tmp_path / "bpz_640.npz"
    p644 = tmp_path / "bpz_644.npz"
    _write_synthetic_bpz_npz(p640, lam0=640.0)
    _write_synthetic_bpz_npz(p644, lam0=LAM_REF_NM)

    t640 = BPZChromaticTable(p640)
    t644 = BPZChromaticTable(p644)
    np.testing.assert_allclose(t640.b_ln, t644.b_ln, atol=1e-12)

    rng = np.random.default_rng(42)
    zb = rng.uniform(0.0, 3.5, size=200)
    tb = rng.uniform(1.0, 6.0, size=200)
    nf = rng.integers(0, 6, size=200)
    b1, v1, ok1 = t640.evaluate(zb, tb, nf, min_filt=2)
    b2, v2, ok2 = t644.evaluate(zb, tb, nf, min_filt=2)
    np.testing.assert_array_equal(ok1, nf >= 2)
    np.testing.assert_array_equal(ok1, ok2)
    np.testing.assert_allclose(b1, b2, atol=1e-12)
    np.testing.assert_allclose(v1, v2, atol=1e-12)

    # Out-of-bounds and NaN inputs fall back cleanly to valid=False and reference SED
    zb_bad = np.array([-0.1, 3.8, 0.5, np.nan, 1.0])
    tb_bad = np.array([2.0, 2.0, 0.5, 2.0, 2.0])
    nf_bad = np.array([4, 4, 4, 4, 1])
    b_bad, v_bad, ok_bad = t640.evaluate(zb_bad, tb_bad, nf_bad, min_filt=2)
    assert not np.any(ok_bad)
    np.testing.assert_allclose(b_bad, MEAN_STAR_BLN_644)
    np.testing.assert_allclose(v_bad, MEAN_STAR_VDCR)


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
            "JPSF_CM": "phys_eb",
            "JPSF_TZ2": 0.42,
            "JPSF_DU1": -0.71,
            "JPSF_DU2": 0.70,
            "JPSF_TPS": 0.15,
            "JPSF_RBL": MEAN_STAR_BLN_644,
            "JPSF_RVD": MEAN_STAR_VDCR,
            "JPSF_CG1": 0.012,
            "JPSF_CG2": -0.008,
            "JPSF_CDT": 0.05,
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
        logging.getLogger("test_bpz_chrom"),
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


def test_tile_parsing_and_ra_wrap():
    assert parse_tile_id("-144-300") == ("144.300", "144")
    assert parse_tile_id("000.227") == ("000.227", "000")
    assert parse_tile_id("12-234") == ("012.234", "012")

    # RA wrapping across 359.8 -> 0.2 at Dec ~ 23.5 deg
    tiles = candidate_tiles_for_sky_box(np.array([359.8, 0.2]), np.array([23.4, 23.6]))
    tids = {t for _, t in tiles}
    assert "000.227" in tids
    assert len(tiles) < 30

    # Missing bpz_dir returns clean empty fallback
    t_path = Path("/scratch/cdaley/stack5-validation/bpz_sed_table_calibrated.npz")
    if t_path.is_file():
        tbl = BPZChromaticTable(t_path)
        res = load_tile_bpz("/nonexistent/bpz/dir", "-144-300", np.array([144.0]), np.array([60.0]), tbl)
        assert not res["tile_found"]
        assert not np.any(res["valid"])

    # Pickles star spectral moments sanity: bluer star has larger b_ln
    b, v, ok = star_spectral_moments(r_i=np.array([0.05, 1.0]), g_r=np.array([0.3, 1.4]))
    assert np.all(ok)
    assert b[0] > b[1]
    assert v[0] > v[1]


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

    # 3. Disabled no-op prior_mode='jax_pixel_chromatic' must raise ValueError
    with pytest.raises(ValueError, match="jax_pixel_chromatic"):
        R.regularize_exposure_psfs(
            psf_paths=[],
            cat_paths=[],
            lambda_quad=0.0,
            prior_mode="jax_pixel_chromatic",
        )


def test_header_p_see_and_star_colour_table_provenance():
    """Header JPSF_PSE controls size scaling in both header evaluators, and
    JPSF_SCT / JPSF_PSE are written and harvested by the pipeline."""
    from shapepipe.modules.jax_psf_package.chromatic import (
        MEGACAM_CALIBRATED_PHYS,
        evaluate_chromatic_from_header,
    )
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
            chrom_dg1=0.0,
            chrom_dg2=0.0,
            chrom_dT=0.0,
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

    d_new_ch = evaluate_chromatic_from_header(hdr, b_ln, v_dcr, 10, pos, chrom_valid=valid)
    d_old_ch = evaluate_chromatic_from_header(hdr_old, b_ln, v_dcr, 10, pos, chrom_valid=valid)
    np.testing.assert_allclose(d_new_ch, d_new, atol=1e-12)
    np.testing.assert_allclose(d_old_ch, d_old, atol=1e-12)
