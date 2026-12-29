"""Unit tests for per-tile Gaia DR4 stellar-locus zero-point calibration."""

from __future__ import annotations

import pickle
from pathlib import Path

import h5py
import hpgeom
import numpy as np

from shapepipe.modules.tractor_package import gaia_zp
from shapepipe.modules.tractor_package.constants import AB_UJY_ZP, BANDS


def _write_gaia_dr4_fixture(path: Path, ra, dec, g_mag, bp_rp, veto=None, blended=None):
    nside = 64
    npix = hpgeom.nside_to_npixel(nside)
    pix = hpgeom.angle_to_pixel(nside, ra, dec, nest=True)
    order = np.argsort(pix, kind="stable")
    pix_s = pix[order]
    counts = np.bincount(pix_s, minlength=npix)
    offsets = np.zeros(npix + 1, dtype=np.int64)
    offsets[1:] = np.cumsum(counts)
    n = len(ra)
    veto_a = np.zeros(n, dtype=np.int8) if veto is None else np.asarray(veto, dtype=np.int8)
    blend_a = np.zeros(n, dtype=np.int8) if blended is None else np.asarray(blended, dtype=np.int8)
    with h5py.File(path, "w") as h5:
        h5.attrs["healpix_nside"] = nside
        h5.create_dataset("ra", data=np.asarray(ra, dtype=np.float64)[order])
        h5.create_dataset("dec", data=np.asarray(dec, dtype=np.float64)[order])
        h5.create_dataset("phot_g_mean_mag", data=np.asarray(g_mag, dtype=np.float32)[order])
        h5.create_dataset("bp_rp", data=np.asarray(bp_rp, dtype=np.float32)[order])
        h5.create_dataset("veto_cut_a", data=veto_a[order])
        h5.create_dataset("blended", data=blend_a[order])
        h5.create_dataset("hpx6_offsets", data=offsets)
        h5.create_dataset("footprint_pix6", data=np.unique(pix_s).astype(np.int64))


D_TRUE = {"u": 0.025, "g": -0.030, "r": 0.0, "i": 0.020, "z": -0.015, "z2": 0.018}


def _calibrate(tmp_path, rng, ra, dec, g0, bp0, abs_b, row=None):
    """The factors and info of stars on the locus, each in its own row of the
    tables or all in ``row``, whose bands are off by ``D_TRUE``."""
    n = len(ra)
    ebv = np.full(n, 0.025)
    h5_path = tmp_path / "gaia_dr4.h5"
    _write_gaia_dr4_fixture(
        h5_path, ra, dec, g0 + gaia_zp.GAIA_A_G * ebv, bp0 + gaia_zp.GAIA_E_BPRP * ebv)
    mr = g0 + 0.1
    g_bin = np.clip(np.digitize(g0, gaia_zp.G_EDGES) - 1, 0, len(gaia_zp.G_EDGES) - 2)
    if row is not None:
        g_bin[:] = row

    flux_by_band, err_by_band, ok_by_band = {}, {}, {}
    for b in BANDS:
        if b == "r":
            mb = mr.copy()
        else:
            tbl = gaia_zp.LOCUS_TABLES[b]
            pred = np.array([np.interp(bp0[i], gaia_zp.BPRP_KNOTS, tbl[g_bin[i]]) for i in range(n)])
            mb = mr + pred + D_TRUE[b]
            if b == "u":
                mb = mb + float(np.polyval(gaia_zp.U_GALB_POLY, abs_b))
            mb = mb + rng.normal(0.0, 0.005, n)
        fl = 10.0 ** (-0.4 * (mb - AB_UJY_ZP))
        flux_by_band[b] = fl
        err_by_band[b] = 0.01 * fl
        ok_by_band[b] = np.ones(n, dtype=bool)

    return gaia_zp.calibrate_gaia_zeropoints(
        ra, dec, flux_by_band, err_by_band, ok_by_band,
        np.ones(n, dtype=bool), ebv, gaia_cat=h5_path,
    )


def _assert_recovered(factors):
    assert factors["r"] == 1.0
    for b in ("u", "g", "i", "z", "z2"):
        recovered = 2.5 * np.log10(factors[b])
        assert abs(recovered - D_TRUE[b]) < 0.0025, f"{b}: got {recovered}, want {D_TRUE[b]}"


def test_recovers_injected_offsets_and_u_galb(tmp_path):
    rng = np.random.default_rng(42)
    n = 160
    ra = 215.0 + rng.uniform(-0.2, 0.2, n)
    dec = 52.0 + rng.uniform(-0.2, 0.2, n)
    g0 = rng.uniform(17.5, 19.6, n)
    bp0 = rng.uniform(0.6, 2.6, n)
    factors, info = _calibrate(
        tmp_path, rng, ra, dec, g0, bp0, gaia_zp._abs_galactic_lat_deg(215.0, 52.0))
    _assert_recovered(factors)
    assert all(info[b]["n_stars"] == n for b in BANDS)


def test_bright_blue_stars_have_the_next_row_s_colors(tmp_path):
    """Stars of 17.5 < G_0 < 17.8 and every color short of the red dwarfs': the
    locus of the stars just fainter gives the zero points."""
    rng = np.random.default_rng(43)
    n = 160
    ra = 215.0 + rng.uniform(-0.2, 0.2, n)
    dec = 52.0 + rng.uniform(-0.2, 0.2, n)
    factors, _ = _calibrate(
        tmp_path, rng, ra, dec, rng.uniform(17.5, 17.79, n), rng.uniform(0.6, 2.1, n),
        gaia_zp._abs_galactic_lat_deg(215.0, 52.0), row=1)
    _assert_recovered(factors)


def test_a_tile_across_right_ascension_zero(tmp_path):
    """Half the stars on either side of 0: u's metallicity term is that of the
    tile's own Galactic latitude."""
    rng = np.random.default_rng(44)
    n = 160
    ra = np.tile([-1.0, 1.0], n // 2) * rng.uniform(0.01, 0.2, n) % 360
    factors, _ = _calibrate(
        tmp_path, rng, ra, 30.0 + rng.uniform(-0.2, 0.2, n), rng.uniform(18.0, 19.6, n),
        rng.uniform(0.6, 2.6, n), gaia_zp._abs_galactic_lat_deg(0.0, 30.0))
    _assert_recovered(factors)


def test_graceful_noop_for_non_dr4_and_few_stars(tmp_path):
    ra = np.array([215.0, 215.1])
    dec = np.array([52.0, 52.1])
    fl = {"r": np.array([100.0, 100.0]), "i": np.array([100.0, 100.0])}
    er = {"r": np.array([1.0, 1.0]), "i": np.array([1.0, 1.0])}
    ok = {"r": np.ones(2, bool), "i": np.ones(2, bool)}
    ebv = np.zeros(2)

    fac, info = gaia_zp.calibrate_gaia_zeropoints(
        ra, dec, fl, er, ok, np.ones(2, bool), ebv, gaia_cat=None,
    )
    assert all(v == 1.0 for v in fac.values()) and info == {}

    npz_path = tmp_path / "sim_binaries.npz"
    np.savez(npz_path, ra=ra, dec=dec)
    fac, info = gaia_zp.calibrate_gaia_zeropoints(
        ra, dec, fl, er, ok, np.ones(2, bool), ebv, gaia_cat=npz_path,
    )
    assert all(v == 1.0 for v in fac.values()) and info == {}

    h5_path = tmp_path / "gaia_dr4.h5"
    _write_gaia_dr4_fixture(
        h5_path, np.full(20, 10.0), np.full(20, -20.0), np.full(20, 18.0), np.full(20, 1.2)
    )
    fac, info = gaia_zp.calibrate_gaia_zeropoints(
        np.full(20, 215.0), np.full(20, 52.0),
        {"r": np.full(20, 100.0), "i": np.full(20, 100.0)},
        {"r": np.ones(20), "i": np.ones(20)},
        {"r": np.ones(20, bool), "i": np.ones(20, bool)},
        np.ones(20, bool), np.zeros(20), gaia_cat=h5_path,
    )
    assert all(v == 1.0 for v in fac.values()) and info == {}


def test_aperture_metacal_symmetry(tmp_path, monkeypatch):
    """All five metacal images receive the exact same per-band scalar factor."""
    from shapepipe.modules.aperture_photometry_package import aperture_photometry as ap_mod

    monkeypatch.setattr(
        gaia_zp,
        "calibrate_gaia_zeropoints",
        lambda *a, **kw: (
            {b: (1.05 if b == "i" else 1.0) for b in BANDS},
            {"i": {"d_mag": 0.053, "n_stars": 50}},
        ),
    )
    n = 4
    flux_base = {
        "r": (np.full(n, 50.0), np.full(n, 1.0)),
        "i": (np.full(n, 40.0), np.full(n, 1.0)),
    }
    monkeypatch.setattr(
        ap_mod,
        "metacal_flux",
        lambda cat, name, band="r": (
            flux_base[band][0] * (1.01 if name == "1P" else 1.0),
            flux_base[band][1],
        ),
    )
    monkeypatch.setattr(
        ap_mod,
        "measure_band",
        lambda band, cat, prepared, coadds: [
            (flux_base["i"][0] * (1.02 if t == 1 else 1.0), flux_base["i"][1])
            for t in range(5)
        ],
    )

    class _DummyBundle:
        def fit(self, flux, err, ok, mag, **kw):
            return {"Z_PHOT": np.full(len(mag), 0.5, dtype=np.float32)}

    monkeypatch.setattr(ap_mod, "load_bundle", lambda path: _DummyBundle())

    (tmp_path / "bands.pkl").write_bytes(
        pickle.dumps({"psf": {"i": np.ones((1, 5, 5))}, "wings": {"i": 1.0}})
    )

    cat = {
        "NUMBER": np.arange(1, n + 1),
        "OBJECT_ID": np.arange(1, n + 1, dtype=np.int64),
        "TILE_OBJECT_DIST": np.zeros(n),
        "XWIN_WORLD": np.full(n, 215.0),
        "YWIN_WORLD": np.full(n, 52.0),
        "STAR_FLAG": np.ones(n, dtype=bool),
        **{f"EXTINCTION_{b}": np.zeros(n) for b in BANDS},
    }
    out_on = ap_mod.measure(cat, tmp_path, tmp_path / "b.npz", n_workers=1, gaia_cat=tmp_path / "dummy.h5")
    out_off = ap_mod.measure(cat, tmp_path, tmp_path / "b.npz", n_workers=1, gaia_cat=None)

    for shear_name in ("NOSHEAR", "1P", "1M", "2P", "2M"):
        np.testing.assert_allclose(
            out_on[f"FLUX_AP_i_{shear_name}"], out_off[f"FLUX_AP_i_{shear_name}"] * 1.05, rtol=1e-6
        )
        np.testing.assert_allclose(
            out_on[f"FLUXERR_AP_i_{shear_name}"], out_off[f"FLUXERR_AP_i_{shear_name}"] * 1.05, rtol=1e-6
        )
        np.testing.assert_allclose(
            out_on[f"FLUX_AP_r_{shear_name}"], out_off[f"FLUX_AP_r_{shear_name}"], rtol=1e-6
        )
