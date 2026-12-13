"""Tests for HSM adaptive-moment and Gaia binary star-selection predicates."""

import os

import galsim
import numpy as np
import pytest

from shapepipe.pipeline.str_handler import StrInterpreter, gaia_binary, hsm_t_rel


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


def test_gaia_binary_noop_without_env(monkeypatch):
    monkeypatch.delenv("SP_GAIA_BINARY_CAT", raising=False)
    flags = gaia_binary(np.array([150.0, 151.0]), np.array([30.0, 31.0]))
    assert list(flags) == [0, 0]
