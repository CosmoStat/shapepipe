"""Tests for HSM adaptive-moment and Gaia binary star-selection predicates."""

import importlib.util
from pathlib import Path

import galsim
import numpy as np
import pytest

from shapepipe.pipeline.str_handler import StrInterpreter, gaia_binary, hsm_t_rel

BUILD_SCRIPT = (
    Path(__file__).resolve().parents[2]
    / "workflow/scripts/build_gaia_binaries.py"
)


def _load_builder():
    spec = importlib.util.spec_from_file_location("build_gaia_binaries", BUILD_SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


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


def test_gaia_binary_fails_loudly_when_unset(monkeypatch):
    monkeypatch.delenv("SP_GAIA_BINARY_CAT", raising=False)
    with pytest.raises(ValueError, match="SP_GAIA_BINARY_CAT is not set"):
        gaia_binary(np.array([150.0]), np.array([30.0]))


def test_gaia_binary_fails_loudly_when_missing(tmp_path, monkeypatch):
    missing = tmp_path / "does_not_exist.npz"
    monkeypatch.setenv("SP_GAIA_BINARY_CAT", str(missing))
    with pytest.raises(FileNotFoundError, match="does not exist"):
        gaia_binary(np.array([150.0]), np.array([30.0]))


def test_build_gaia_binaries_definition_and_clustering():
    mod = _load_builder()
    # 6 synthetic Gaia sources:
    # 0: clean single star
    # 1: RUWE > 1.4
    # 2: ipd_frac_multi_peak > 2
    # 3: non_single_star > 0
    # 4, 5: clean individually, separated by 1.2 arcsec (< 2.0 arcsec close pair)
    ra = np.array([150.0, 150.1, 150.2, 150.3, 150.4, 150.4 + 1.2 / 3600.0])
    dec = np.array([30.0, 30.0, 30.0, 30.0, 30.0, 30.0])
    pmra = np.array([10.0, np.nan, 0.0, 0.0, 0.0, 0.0])
    pmdec = np.array([-5.0, np.nan, 0.0, 0.0, 0.0, 0.0])
    ruwe = np.array([1.0, 1.5, 1.0, 1.0, 1.0, 1.0])
    ipd = np.array([0.0, 0.0, 3.0, 0.0, 0.0, 0.0])
    nss = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0])

    ra_b, dec_b, mask = mod.classify_gaia_binaries(
        ra, dec, pmra, pmdec, ruwe, ipd, nss, epoch=2020.0, pair_arcsec=2.0
    )
    assert list(mask) == [False, True, True, True, True, True]
    assert len(ra_b) == 5 and len(dec_b) == 5

    # Two widely separated patches must produce distinct query boxes
    boxes = mod.cluster_tile_boxes(["280.240", "281.240", "050.240", "051.240"])
    assert len(boxes) == 2


def test_build_gaia_binaries_write_npz_readable_by_gaia_binary(tmp_path, monkeypatch):
    mod = _load_builder()
    out = tmp_path / "built.npz"
    mod.write_npz(
        out,
        [150.0, 151.0],
        [30.0, 31.0],
        epoch=2020.0,
        gmax=21.5,
        pair_arcsec=2.0,
        n_tiles=2,
        n_gaia_total=10,
    )
    with np.load(out) as z:
        np.testing.assert_allclose(z["ra"], [150.0, 151.0])
        np.testing.assert_allclose(z["dec"], [30.0, 31.0])
        assert int(z["n_binaries"]) == 2
        assert int(z["n_gaia_total"]) == 10
    monkeypatch.setenv("SP_GAIA_BINARY_CAT", str(out))
    flags = gaia_binary(np.array([150.0, 152.0]), np.array([30.0, 30.0]))
    assert list(flags) == [1, 0]
