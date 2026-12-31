"""Tests for HSM adaptive-moment and Gaia binary star-selection predicates."""

import importlib.util
from pathlib import Path

import galsim
import hpgeom
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from shapepipe.modules.jax_psf_package.colour_term import load_exposure_gaia_colours
from shapepipe.pipeline.str_handler import StrInterpreter, gaia_binary, gaia_single, hsm_t_rel
from shapepipe.utilities.gaia import stars_near

BUILD_SCRIPT = (
    Path(__file__).resolve().parents[2]
    / "workflow/scripts/build_gaia_dr3_unions.py"
)


def _make_vignet(sigma, flux=1e4, size=51, noise=1.0, seed=0):
    rng = np.random.default_rng(seed)
    im = galsim.Gaussian(sigma=sigma, flux=flux).drawImage(
        nx=size, ny=size, scale=1.0
    ).array
    return im + rng.normal(0.0, noise, (size, size))


def test_hsm_t_rel_selects_stars_and_rejects_galaxies():
    vigs = np.stack(
        [_make_vignet(2.0, seed=i) for i in range(8)]
        + [_make_vignet(2.5, seed=10 + i) for i in range(2)]
    )
    # Raw-zero block in corner should be masked below -6 sigma sky
    vigs[0, :6, :6] = -100.0
    # Sentinel pixels in another star corner
    vigs[1, -4:, -4:] = -1e30

    cat = {
        "VIGNET": vigs,
        "MAG_AUTO": np.array(
            [18.5, 19.0, 19.2, 19.5, 19.8, 20.1, 21.5, 22.2, 19.3, 21.0]
        ),
        "FLAGS": np.zeros(10, dtype=int),
        "IMAFLAGS_ISO": np.zeros(10, dtype=int),
        "MASK_EXT": np.zeros(10, dtype=int),
    }
    rel = hsm_t_rel(cat["VIGNET"], cat["MAG_AUTO"], cat["FLAGS"])
    assert np.all(rel[:8] < 0.05)
    assert np.all(rel[8:] > 0.4)

    mask = StrInterpreter(
        "hsm_t_rel(VIGNET,MAG_AUTO,FLAGS+IMAFLAGS_ISO+MASK_EXT) < 0.12",
        cat,
        make_compare=True,
    ).result
    assert list(mask) == [True] * 8 + [False] * 2


def test_hsm_t_rel_handles_too_few_bright_stars():
    vigs = np.stack([_make_vignet(2.0, seed=i) for i in range(2)])
    rel = hsm_t_rel(vigs, np.array([19.0, 19.5]))
    assert np.all(np.isinf(rel))


def test_gaia_binary_matches_within_1_arcsec(tmp_path, monkeypatch):
    cat_file = tmp_path / "binaries.npz"
    np.savez(
        cat_file,
        ra=np.array([150.0, 151.0]),
        dec=np.array([30.0, 31.0]),
    )
    monkeypatch.setenv("SP_GAIA_BINARY_CAT", str(cat_file))

    ra = np.array([150.0, 150.0 + 0.5 / 3600.0, 150.0 + 3.0 / 3600.0, 151.0, np.nan])
    dec = np.array([30.0, 30.0, 30.0, 31.0, 31.0])
    flags = gaia_binary(ra, dec)
    assert list(flags) == [1, 1, 0, 1, 0]

    mask = StrInterpreter(
        "gaia_binary(XWIN_WORLD,YWIN_WORLD) == 0",
        {"XWIN_WORLD": ra, "YWIN_WORLD": dec},
        make_compare=True,
    ).result
    assert list(mask) == [False, False, True, False, True]


def test_gaia_binary_handles_empty_catalogue(tmp_path, monkeypatch):
    cat_file = tmp_path / "empty.npz"
    np.savez(cat_file, ra=np.empty(0, dtype=np.float64), dec=np.empty(0, dtype=np.float64))
    monkeypatch.setenv("SP_GAIA_BINARY_CAT", str(cat_file))
    flags = gaia_binary(np.array([150.0, 151.0]), np.array([30.0, 31.0]))
    assert list(flags) == [0, 0]


def test_gaia_binary_fails_loudly_when_catalogue_is_off_sky(tmp_path, monkeypatch):
    cat_file = tmp_path / "other_patch.npz"
    np.savez(cat_file, ra=np.array([250.0, 250.2]), dec=np.array([40.0, 40.2]))
    monkeypatch.setenv("SP_GAIA_BINARY_CAT", str(cat_file))
    # Nearby CCD with no 1-arcsec binary match still passes.
    flags = gaia_binary(np.array([250.5]), np.array([40.0]))
    assert list(flags) == [0]
    # Uncovered sky patch raises and names the file.
    with pytest.raises(ValueError, match=r"other_patch\.npz.*within 1 deg"):
        gaia_binary(np.array([150.0, 150.1]), np.array([30.0, 30.1]))


def test_the_table_of_dr3_gives_the_stars_around_a_position(tmp_path):
    """As its builder writes it: moved to 2020.0, with and without a colour, and only
    for the sky it covers."""
    spec = importlib.util.spec_from_file_location("build_gaia_dr3_unions", BUILD_SCRIPT)
    builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(builder)
    pq.write_table(pa.table({
        "ra": [150.0, 150.1, 150.2, 250.0], "dec": [30.0] * 4, "pmra": [900.0, None, 0.0, 0.0],
        "pmdec": [0.0, None, 0.0, 0.0], "phot_g_mean_mag": [15.0, 18.0, 21.0, 12.0],
        "bp_rp": [0.8, 1.6, None, 1.0]}), tmp_path / "2_0.parquet")
    (tmp_path / "COMPLETE").write_text("2_0")
    footprint = np.zeros(builder.N_PIXELS, bool)
    footprint[hpgeom.query_circle(64, 150.1, 30.0, 1.0, nest=True, inclusive=True)] = True
    table = tmp_path / "stars.h5"
    builder.assemble(tmp_path, table, footprint)

    ra, dec = np.array([150.0 + 3.6 / 3600 / np.cos(np.radians(30)), 150.1, 150.2]), np.full(3, 30.0)
    star_ra, g, colour = stars_near(table, ra, dec, ["ra", "phot_g_mean_mag", "bp_rp"])
    order = np.argsort(star_ra)
    np.testing.assert_allclose(star_ra[order], ra, atol=1e-9)
    np.testing.assert_array_equal(g[order], [15.0, 18.0, 21.0])
    np.testing.assert_allclose(colour[order], [0.8, 1.6, np.nan], rtol=1e-6)
    np.testing.assert_allclose(load_exposure_gaia_colours(table, ra, dec),
                               [0.8, 1.6, np.nan], rtol=1e-6)
    with pytest.raises(ValueError, match="does not cover"):
        stars_near(table, np.array([250.0]), np.array([30.0]), ["ra"])


def test_gaia_binary_reads_healpix_hdf5_with_cut_a_and_pm(tmp_path, monkeypatch):
    """Offline HEALPix-indexed Gaia DR4 HDF5 lookup filters on veto_cut_a and propagates PM."""
    h5py = pytest.importorskip("h5py")
    hp = pytest.importorskip("healpy")

    nside = 64
    n_pix = 12 * nside * nside
    # 3 sources:
    # 0: clean single star at (185.0, 40.0) -> veto_cut_a = 0 (must NOT flag)
    # 1: binary at (185.1, 40.0) with zero PM -> veto_cut_a = 1 (must flag)
    # 2: high-PM binary at (185.2, 40.0) at 2017.5 moving +1000 mas/yr in Dec
    #    -> at 2020.0 (dt=2.5 yr) sits at dec = 40.0 + 2.5"/3600
    ra = np.array([185.0, 185.1, 185.2], dtype=np.float64)
    dec = np.array([40.0, 40.0, 40.0], dtype=np.float64)
    pmra = np.array([0.0, 0.0, 0.0], dtype=np.float32)
    pmdec = np.array([0.0, 0.0, 1000.0], dtype=np.float32)
    veto = np.array([0, 1, 1], dtype=np.uint8)

    pix = hp.ang2pix(nside, ra, dec, nest=True, lonlat=True)
    order = np.argsort(pix, kind="mergesort")
    pix = pix[order]
    offsets = np.searchsorted(pix, np.arange(n_pix + 1, dtype=np.int64))

    h5_path = tmp_path / "gaia_dr4_test.h5"
    with h5py.File(h5_path, "w") as h:
        h.attrs["healpix_nside"] = nside
        h.create_dataset("hpx6_offsets", data=offsets)
        h.create_dataset("footprint_pix6", data=np.unique(pix))
        h.create_dataset("ra", data=ra[order])
        h.create_dataset("dec", data=dec[order])
        h.create_dataset("pmra", data=pmra[order])
        h.create_dataset("pmdec", data=pmdec[order])
        h.create_dataset("veto_cut_a", data=veto[order])
        for name in ("phot_g_mean_mag", "sep2_arcsec", "nss_flags"):
            h[name] = np.zeros(3)

    monkeypatch.setenv("SP_GAIA_BINARY_CAT", str(h5_path))

    q_ra = np.array([185.0, 185.1, 185.2, 185.2, 10.0, 185.1])
    q_dec = np.array([40.0, 40.0, 40.0, 40.0 + 2.5 / 3600.0, 50.0, -99.0])
    flags = gaia_binary(q_ra, q_dec)
    # 0: clean single -> 0; 1: binary -> 1; 2: old 2017.5 pos (2.5" away at 2020) -> 0;
    # 3: propagated 2020.0 pos -> 1; 4: empty sky -> 0; 5: sentinel dec -> 0
    assert list(flags) == [0, 1, 0, 1, 0, 0]

    # Covered sky without a source near is no binary; sky off the catalogue raises.
    assert list(gaia_binary(np.array([185.0]), np.array([40.5]))) == [0]
    with pytest.raises(ValueError, match=r"gaia_dr4_test\.h5.* does not cover .*Dec 50\.000"):
        gaia_binary(np.array([10.0]), np.array([50.0]))


def test_build_gaia_dr4_unions_region_decoding_and_cut_a():
    """Verify ESA DR4 CDN region decoding and Calibrated DR4 Cut A definition."""
    dr4_script = (
        Path(__file__).resolve().parents[2]
        / "workflow/scripts/build_gaia_dr4_unions.py"
    )
    spec = importlib.util.spec_from_file_location("build_gaia_dr4_unions", dr4_script)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    # Known Gaia DR4 CDN nested HEALPix region strings (verified against ESA source_id >> 35)
    assert mod.region_to_order_pix("A") == (0, 10)
    assert mod.region_to_order_pix("000") == (2, 0)
    assert mod.region_to_order_pix("0010") == (3, 4)
    assert mod.region_to_order_pix("2213") == (3, 167)
    assert mod.region_to_order_pix("B333") == (3, 11 * 64 + 63)

    # Cut A threshold constants match unions/psf/gaia-binary-veto-psfex-refit-test
    assert mod.CUT_A_RUWE == 1.4
    assert mod.CUT_A_FMP == 2
    assert mod.CUT_A_SEP2_ARCSEC == 1.5
    assert mod.CUT_A_NSS_MASK == 0x1F  # bits 0..4 (5 NSS/OpticalPair tables), excludes GalaxyCandidates bit 5


def test_gaia_single_needs_a_moving_star_alone_in_the_dr4_file(tmp_path, monkeypatch):
    """One source fails each condition; a list of binaries counts all others as single."""
    h5py = pytest.importorskip("h5py")
    hp = pytest.importorskip("healpy")

    ra, dec = 185.0 + 0.01 * np.arange(6), np.full(6, 40.0)
    #            single, binary, galaxy, still, neighbour, faint and slow for its error
    columns = dict(
        veto_cut_a=np.array([0, 1, 0, 0, 0, 0], np.uint8),
        nss_flags=np.array([0, 0, 32, 0, 0, 0], np.uint8),
        pmra=np.array([-3, 9, 9, 0.1, 9, 2], np.float32),
        pmdec=np.array([2, 0, 0, 0.1, 0, 2], np.float32),
        sep2_arcsec=np.array([30, 30, 30, 30, 3, 30], np.float32),
        phot_g_mean_mag=np.array([20, 20, 20, 20, 20, 21], np.float32),
    )
    pix = hp.ang2pix(64, ra, dec, nest=True, lonlat=True)
    order = np.argsort(pix, kind="stable")
    path = tmp_path / "gaia_dr4_test.h5"
    with h5py.File(path, "w") as h:
        h.attrs["healpix_nside"] = 64
        h["hpx6_offsets"] = np.searchsorted(pix[order], np.arange(12 * 64**2 + 1))
        h["footprint_pix6"] = np.unique(pix)
        for name, value in dict(columns, ra=ra, dec=dec).items():
            h[name] = value[order]
    monkeypatch.setenv("SP_GAIA_BINARY_CAT", str(path))
    # The last position has no source near.
    single = gaia_single(np.append(ra, 185.5), np.append(dec, 40.0))
    np.testing.assert_array_equal(single, [1, 0, 0, 0, 0, 0, 0])

    np.savez(tmp_path / "binaries.npz", ra=ra[1:2], dec=dec[1:2])
    monkeypatch.setenv("SP_GAIA_BINARY_CAT", str(tmp_path / "binaries.npz"))
    np.testing.assert_array_equal(gaia_single(ra, dec), [1, 0, 1, 1, 1, 1])

    # A simulation .npz with single_ra/single_dec separates binaries from uncertified stars:
    # star 0 is single, star 1 is a binary (even if also listed in single_ra, binary wins),
    # stars 2-5 are neither binary nor certified single.
    sep_path = tmp_path / "gaia_separated.npz"
    np.savez(
        sep_path,
        ra=ra[1:2],
        dec=dec[1:2],
        single_ra=ra[:2],
        single_dec=dec[:2],
    )
    monkeypatch.setenv("SP_GAIA_BINARY_CAT", str(sep_path))
    np.testing.assert_array_equal(gaia_binary(ra, dec), [0, 1, 0, 0, 0, 0])
    np.testing.assert_array_equal(gaia_single(ra, dec), [1, 0, 0, 0, 0, 0])

    # Empty binaries with populated singles works cleanly.
    no_bin = tmp_path / "singles_only.npz"
    np.savez(
        no_bin,
        ra=np.empty(0, dtype=np.float64),
        dec=np.empty(0, dtype=np.float64),
        single_ra=ra[:2],
        single_dec=dec[:2],
    )
    monkeypatch.setenv("SP_GAIA_BINARY_CAT", str(no_bin))
    np.testing.assert_array_equal(gaia_binary(ra, dec), [0, 0, 0, 0, 0, 0])
    np.testing.assert_array_equal(gaia_single(ra, dec), [1, 1, 0, 0, 0, 0])

    # Off-sky single_ra/single_dec raises loudly just like off-sky binaries.
    with pytest.raises(ValueError, match=r"singles_only\.npz.*within 1 deg"):
        gaia_single(np.array([10.0]), np.array([50.0]))


def test_neighbor_sep_and_gaia_psf_veto_and_golden_single(tmp_path, monkeypatch):
    """neighbor_sep measures nearest other detection in arcsec, gaia_psf_veto
    vetoes binaries, galaxy candidates, and <= 2 arcsec Gaia pairs, and
    psf_golden_single requires Gaia single, > 4 arcsec isolation, mag < 22.5,
    and adaptive-moment size within 12% of the locus."""
    h5py = pytest.importorskip("h5py")
    hp = pytest.importorskip("healpy")
    from shapepipe.pipeline.str_handler import (
        gaia_psf_veto,
        neighbor_sep,
        psf_golden_single,
    )

    # 6 detections on a grid at dec=40 deg: detections 4 and 5 sit 3.0" apart
    # (pass > 2.5" candidate cut, fail > 4.0" golden cut); detections 6 and 7 sit
    # 1.5" apart (fail both).
    cos_d = np.cos(np.deg2rad(40.0))
    ra = np.array([
        185.00, 185.02, 185.04, 185.06,
        185.08, 185.08 + (3.0 / 3600.0) / cos_d,
        185.10, 185.10 + (1.5 / 3600.0) / cos_d,
    ])
    dec = np.full(len(ra), 40.0)
    sep = neighbor_sep(ra, dec)
    assert np.all(sep[:4] > 30.0)
    assert np.isclose(sep[4], 3.0, atol=0.05) and np.isclose(sep[5], 3.0, atol=0.05)
    assert np.isclose(sep[6], 1.5, atol=0.05) and np.isclose(sep[7], 1.5, atol=0.05)
    assert np.all(np.isinf(neighbor_sep(ra[:1], dec[:1])))

    # Gaia DR4 HDF5 table: 0=golden, 1=binary, 2=galaxy candidate, 3=close Gaia pair (1.8"),
    # 4=Gaia single with 3" SExtractor neighbour, 5=faint golden (>22.5).
    g_ra = ra[:6]
    g_dec = dec[:6]
    cols = dict(
        veto_cut_a=np.array([0, 1, 0, 0, 0, 0], np.uint8),
        nss_flags=np.array([0, 0, 32, 0, 0, 0], np.uint8),
        pmra=np.array([8, 8, 8, 8, 8, 8], np.float32),
        pmdec=np.array([0, 0, 0, 0, 0, 0], np.float32),
        sep2_arcsec=np.array([30, 30, 30, 1.8, 30, 30], np.float32),
        phot_g_mean_mag=np.array([19.5, 19.5, 19.5, 19.5, 19.5, 19.5], np.float32),
    )
    pix = hp.ang2pix(64, g_ra, g_dec, nest=True, lonlat=True)
    order = np.argsort(pix, kind="stable")
    path = tmp_path / "gaia_dr4_veto.h5"
    with h5py.File(path, "w") as h:
        h.attrs["healpix_nside"] = 64
        h["hpx6_offsets"] = np.searchsorted(pix[order], np.arange(12 * 64**2 + 1))
        h["footprint_pix6"] = np.unique(pix)
        for name, value in dict(cols, ra=g_ra, dec=g_dec).items():
            h[name] = value[order]
    monkeypatch.setenv("SP_GAIA_BINARY_CAT", str(path))

    np.testing.assert_array_equal(gaia_psf_veto(ra, dec), [0, 1, 1, 1, 0, 0, 0, 0])

    # Build clean Gaussian vignets on the stellar locus (sigma=2.0 px)
    vsize = 25
    g = np.arange(vsize, dtype=float) - vsize // 2
    rr2 = g[:, None] ** 2 + g[None, :] ** 2
    vigs = np.repeat((1e4 * np.exp(-0.5 * rr2 / 4.0))[None], len(ra), axis=0)
    mags = np.array([19.5, 19.5, 19.5, 19.5, 19.5, 22.7, 19.5, 19.5])
    # Only index 0 is Gaia single, >4" isolated, mag<22.5, and on the size locus.
    np.testing.assert_array_equal(
        psf_golden_single(ra, dec, mags, vigs, np.zeros(len(ra), dtype=int)),
        [1, 0, 0, 0, 0, 0, 0, 0],
    )
