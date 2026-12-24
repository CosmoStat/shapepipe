"""Unit and property tests for pure-NumPy PhotoPipe BPZ chromatic PSF hooks."""

import json
import logging
import math
from pathlib import Path

import h5py
import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS
from sqlitedict import SqliteDict

from shapepipe.modules.jax_psf_package.bpz_chromatic import (
    LAM_REF_NM,
    MEAN_STAR_BLN_644,
    MEAN_STAR_VDCR,
    MEGACAM_CALIBRATED,
    BPZChromaticTable,
    _read_photopipe_row_group,
    candidate_tiles_for_sky_box,
    evaluate_chromatic_3_from_header,
    focal_plane_arcmin,
    load_exposure_star_colours,
    load_tile_bpz,
    parse_tile_id,
    star_spectral_moments,
)
from shapepipe.modules.make_cat_runner import make_cat_runner
from shapepipe.modules.psfex_interp_package.psfex_interp import (
    PSFExInterpolator,
    native_psf_stamps,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R
from shapepipe.pipeline.config import CustomParser
from tests.module.test_make_cat import _write_ngmix_cat

CONFIG = Path(__file__).resolve().parents[2] / "workflow" / "config" / "cfis"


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

    # Pickles star spectral moments sanity: bluer star has larger b_ln
    b, v, ok = star_spectral_moments(r_i=np.array([0.05, 1.0]), g_r=np.array([0.3, 1.4]))
    assert np.all(ok)
    assert b[0] > b[1]
    assert v[0] > v[1]


def _write_extract(directory, tile, ra, dec, status="ok"):
    """A photo-z extract of one RA strip: ``tile`` with one row per position."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    directory.mkdir(exist_ok=True)
    n = len(ra)
    pq.write_table(
        pa.table({"ALPHA_J2000": ra, "DELTA_J2000": dec, "Z_B": np.full(n, 0.6),
                  "T_B": np.full(n, 2.5), "NBPZ_FILT": np.full(n, 5)}),
        directory / f"ra={tile[:3]}.parquet")
    entry = {"status": status, "row_group": 0 if status == "ok" else None}
    (directory / f"ra={tile[:3]}.json").write_text(json.dumps({"tiles": {tile: entry}}))
    return directory


def _write_manifest(directory, **tiles):
    """An extract of the strip ra=144 without a Parquet file."""
    directory.mkdir()
    (directory / "ra=144.json").write_text(json.dumps(
        {"tiles": {name.replace("_", "."): entry for name, entry in tiles.items()}}))
    return directory


TILE_RA, TILE_DEC = np.array([144.0, 144.1]), np.array([60.0, 60.0])


@pytest.fixture
def load(tmp_path):
    path = tmp_path / "bpz.npz"
    _write_synthetic_bpz_npz(path)
    table = BPZChromaticTable(path)
    return lambda directory, tile="-144-300": load_tile_bpz(
        directory, tile, TILE_RA, TILE_DEC, table)


def test_a_listed_tile_gives_its_photoz(tmp_path, load):
    got = load(_write_extract(tmp_path / "x", "144.300", TILE_RA[:1], TILE_DEC[:1]))
    assert got["tile_found"] and got["valid"].tolist() == [True, False]


@pytest.mark.parametrize("entry", [
    {"status": "missing", "rows": 0, "row_group": None},
    {"status": "ok", "rows": 0, "row_group": None},
])
def test_a_tile_the_release_has_no_photoz_for_falls_back(tmp_path, load, entry):
    """Listed without a catalogue or without a row, whether or not its strip has
    a Parquet file; the reader of star colours passes over it too."""
    bare = _write_manifest(tmp_path / "bare", **{"144_300": entry})
    beside = _write_extract(tmp_path / "beside", "144.301", TILE_RA, TILE_DEC)
    manifest = json.loads((beside / "ra=144.json").read_text())
    manifest["tiles"]["144.300"] = entry
    (beside / "ra=144.json").write_text(json.dumps(manifest))
    for extract in (bare, beside):
        got = load(extract)
        assert not got["tile_found"] and not got["valid"].any()
        assert _read_photopipe_row_group(extract, "144", "144.300", ["Z_B"]) is None


@pytest.mark.parametrize("tile", ["-144-301", "-145-300"])
def test_an_unlisted_tile_falls_back_in_a_complete_extract_only(tmp_path, load, tile):
    """PhotoPipe never processed it, or the extract stops short of it."""
    extract = _write_extract(tmp_path / "x", "144.300", TILE_RA, TILE_DEC)
    name = tile[1:].replace("-", ".")
    with pytest.raises(ValueError, match=rf"{name} is not in .*/x', .*COMPLETE.*partial"):
        load(extract, tile)
    (extract / "COMPLETE").touch()
    got = load(extract, tile)
    assert not got["tile_found"] and not got["valid"].any()


def test_a_damaged_extract_raises_even_when_complete(tmp_path, load):
    for status in ("unreadable", "queued"):
        extract = _write_manifest(
            tmp_path / status, **{"144_300": {"status": status, "row_group": None}})
        (extract / "COMPLETE").touch()
        with pytest.raises(ValueError, match=rf"144\.300 is {status} .*ra=144\.json"):
            load(extract)
    extract = _write_manifest(tmp_path / "x", **{"144_300": {"status": "ok", "row_group": 0}})
    (extract / "COMPLETE").touch()
    with pytest.raises(FileNotFoundError, match=r"x/ra=144\.parquet.*144\.300"):
        load(extract)


def test_a_path_that_is_no_extract_raises(tmp_path, load):
    """For the galaxies and for the PSF stars, which read the tiles around them."""
    empty = tmp_path / "empty"
    empty.mkdir()
    (empty / "COMPLETE").touch()
    for path, error in ((tmp_path / "nowhere", NotADirectoryError), (empty, FileNotFoundError)):
        with pytest.raises(error, match=path.name):
            load(path)
        with pytest.raises(error, match=path.name):
            load_exposure_star_colours(path, TILE_RA, TILE_DEC)


class _Log:
    def __init__(self):
        self.lines = []

    def info(self, msg, *args):
        self.lines.append(msg)

    warning = info


def _tile_psf(tmp_path, bpz_dir, table):
    """The multi-epoch PSF of three objects on two exposures of tile 144.300,
    the second without a PSF model; returns the interpolator's log."""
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
        list(zip(number, np.full(3, 2), ra, dec)),
        dtype=[("NUMBER", "i8"), ("N_EPOCH", "i4"), ("XWIN_WORLD", "f8"), ("YWIN_WORLD", "f8")])
    cat = tmp_path / "sexcat-144-300.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU(name="LDAC_IMHEAD"),
                  fits.BinTableHDU(objects, name="LDAC_OBJECTS"), *epochs]).writeto(
                      cat, overwrite=True)
    log = _Log()
    PSFExInterpolator(
        None, str(cat), str(tmp_path), "-144-300", log,
        pos_params=["XWIN_WORLD", "YWIN_WORLD"], get_shapes=True, star_thresh=22,
        chi2_thresh=2, bpz_dir=str(bpz_dir), bpz_table=str(table),
    ).process_me([str(d) for d in dirs], "star_split_ratio_90", str(headers))
    return cat, tmp_path / "galaxy_psf-144-300.sqlite", ra, dec, log


@pytest.mark.parametrize("status", ["ok", "missing"])
def test_a_tile_without_photoz_says_so_in_its_log(tmp_path, status):
    table = tmp_path / "bpz.npz"
    _write_synthetic_bpz_npz(table)
    extract = _write_extract(
        tmp_path / "extract", "144.300", np.array([144.0]), np.array([60.0]), status)
    _, store, _, _, log = _tile_psf(tmp_path, extract, table)
    said = [m for m in log.lines if "has no photo-z in" in m]
    assert len(said) == (status == "missing")
    with SqliteDict(str(store)) as db:
        assert [list(db[k]) for k in ("1", "2", "3")] == [["2236653-22"]] * 3


def test_the_catalogue_keeps_the_colour_each_psf_was_evaluated_at(tmp_path):
    """B_LN and V_DCR are the object's own from the photo-z table, and the
    reference colour of its PSF model where it has none."""
    table = tmp_path / "bpz.npz"
    _write_synthetic_bpz_npz(table)
    probe = tmp_path / "probe"
    probe.mkdir()
    _, _, ra, dec, _ = _tile_psf(
        probe, _write_extract(probe / "e", "144.300", np.zeros(1), np.zeros(1)), table)
    extract = _write_extract(tmp_path / "extract", "144.300", ra[:2], dec[:2])
    cat, store, _, _, log = _tile_psf(tmp_path, extract, table)
    ngmix = tmp_path / "ngmix-144-300.fits"
    _write_ngmix_cat(ngmix, [1, 2, 3])
    config = CustomParser()
    config.read_dict({"MAKE_CAT_RUNNER": {
        "SHAPE_MEASUREMENT_TYPE": "ngmix", "SAVE_PSF_DATA": "True", "N_EPOCH_SLOTS": "3",
        "CHROMATIC_PSF": "True", "BPZ_DIR": str(extract), "BPZ_TABLE": str(table)}})
    make_cat_runner([str(cat), str(store), str(ngmix)], {"output": str(tmp_path)},
                    "-144-300", config, "MAKE_CAT_RUNNER", log)
    b_own, v_own, _ = BPZChromaticTable(table).evaluate(np.array([0.6]), np.array([2.5]))
    with h5py.File(tmp_path / "final_cat-144-300.hdf5") as final:
        assert final["PSF_COLOUR_OWN"][()].tolist() == [1, 1, 0]
        # The synthetic model's header puts its reference at the mean star.
        np.testing.assert_allclose(final["B_LN"][()], [*b_own, *b_own, MEAN_STAR_BLN_644])
        np.testing.assert_allclose(final["V_DCR"][()], [*v_own, *v_own, MEAN_STAR_VDCR])
        assert abs(b_own[0] - MEAN_STAR_BLN_644) > 1e-4
        listed = [line for p in ("final_cat_colour", "final_cat_photoz_table")
                  for line in (CONFIG / f"{p}.param").read_text().split()
                  if line in final]
        assert set(listed) >= {"PSF_COLOUR_OWN", "B_LN", "V_DCR"}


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


def test_gaia_2d_desi_table_smooth_across_magnitudes_and_past_21_5():
    """2D Gaia (BP-RP, r) table is smooth across magnitudes including r > 21.5,
    shifts faint red stars redward relative to bright stars, and supplies
    0.25-mag knots for unmatched stars beyond r = 21.0."""
    from shapepipe.modules.jax_psf_package.bpz_chromatic import (
        FAINT_STAR_MAG_KNOTS,
        GAIA_MAG_KNOTS,
        GAIA_STAR_COLOUR_TABLE,
        OWN_STAR_COLOUR_TABLE,
        gaia_star_spectral_moments,
        star_spectral_moments,
    )

    assert GAIA_STAR_COLOUR_TABLE == "gaia2d_desi"
    assert OWN_STAR_COLOUR_TABLE == "own_desi"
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

    b_own, _, ok_own = star_spectral_moments(
        r_i=np.array([0.0, 0.5, 1.2]),
        g_r=np.array([0.4, 1.0, 1.4]),
    )
    assert np.all(ok_own)
    assert b_own[0] > b_own[1] > b_own[2]


def test_absent_jpsf_pse_falls_back_to_0_9504_and_sct_guards_low_count():
    """Headers lacking JPSF_PSE evaluate with 0.9504 in both evaluators, and
    _build_ccd_meta reports JPSF_SCT='none' when fewer than 20 stars have
    valid colour and 'attached' when catalogue-attached colours are used."""
    from shapepipe.modules.jax_psf_package.chromatic import (
        ChromaticConfig,
        evaluate_chromatic_from_header,
    )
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
            chrom_dg1=0.0,
            chrom_dg2=0.0,
            chrom_dT=0.0,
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

    d_abs_ch = evaluate_chromatic_from_header(hdr_no_pse, b_ln, v_dcr, 10, pos, chrom_valid=valid)
    np.testing.assert_allclose(d_abs_ch, d_abs, atol=1e-12)

    s2 = dict(
        bf_slopes_3=np.zeros(3),
        eb_noise=dict(c_noise_g=1.0, floor_g=0.002),
        chrom_fit=dict(chrom_delta_coef=np.zeros((3, 1))),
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
        s2, sig_c, model_name="nonaffine", lanczos_a=7, norm_half="",
        n_train_ccd=25, use_chrom=True, chrom_cfg=cfg, chrom_ctx=ctx_low,
        star_colour_table="gaia2d_desi",
    )
    assert m_low["star_colour_table"] == "none"

    # >= 20 valid stars with empty table name -> "attached"
    ctx_hi = {**base_ctx, "valid": np.ones(25, dtype=bool)}
    m_att = _build_ccd_meta(
        s2, sig_c, model_name="nonaffine", lanczos_a=7, norm_half="",
        n_train_ccd=25, use_chrom=True, chrom_cfg=cfg, chrom_ctx=ctx_hi,
        star_colour_table="",
    )
    assert m_att["star_colour_table"] == "attached"

    # >= 20 valid stars with explicit table name -> that name
    m_gaia = _build_ccd_meta(
        s2, sig_c, model_name="nonaffine", lanczos_a=7, norm_half="",
        n_train_ccd=25, use_chrom=True, chrom_cfg=cfg, chrom_ctx=ctx_hi,
        star_colour_table="gaia2d_desi",
    )
    assert m_gaia["star_colour_table"] == "gaia2d_desi"
