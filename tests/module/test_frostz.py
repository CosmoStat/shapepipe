"""Tests of the frostz photo-z and spectral-moment module."""

import logging

import h5py
import numpy as np
import pytest

from shapepipe.modules.frostz_package.frostz import (
    BANDS,
    FrostzBundle,
    load_bundle,
    load_frostz_sed,
    prior_magnitude,
)

N_TEMPLATE = 12
Z_GRID = np.expm1(np.arange(np.log(1.005), np.log(3.0), 0.02))


@pytest.fixture(scope="module")
def bundle_path(tmp_path_factory):
    """Write a small bundle: power laws with a redshifted step."""
    lam = np.array([0.37, 0.48, 0.64, 0.75, 0.89, 0.87])
    slope = np.linspace(-1, 3, N_TEMPLATE)
    rest = lam[None, :] / (1 + Z_GRID[:, None])
    step = 1 / (1 + np.exp(-(rest - 0.4) / 0.01))
    flux = (lam / 0.64) ** slope[:, None] * (0.2 + step[:, None, :])
    b_ln = 0.01 * np.sin(5 * Z_GRID)[:, None] - 0.004 * slope
    prior = dict(
        lnw=np.zeros(N_TEMPLATE),
        pc=np.zeros(2),
        pd=np.array([0.1, -0.1]),
        pal=np.full(2, np.log(2.0)),
        pz0=np.full(2, 0.5),
        pzk=np.full(2, 0.1),
        pdb=np.zeros(2),
    )
    path = tmp_path_factory.mktemp("frostz") / "bundle.npz"
    np.savez(
        path,
        bands=np.array(BANDS),
        prior_mix=0.5,
        z_grid=Z_GRID,
        group=np.arange(N_TEMPLATE) * 2 // N_TEMPLATE,
        flux=flux.astype(np.float32),
        b_ln=b_ln.astype(np.float32),
        v_dcr=(0.0048 + 0.1 * b_ln).astype(np.float32),
        err_scale=np.ones(6),
        err_floor=np.full(6, 0.01),
        **{f"prior{i}_{k}": v for i in (0, 1) for k, v in prior.items()},
    )
    return path


@pytest.fixture(scope="module")
def galaxies(bundle_path):
    """Return noiseless fluxes of known templates at grid redshifts."""
    bundle = FrostzBundle(bundle_path)
    rng = np.random.default_rng(1)
    iz = rng.integers(10, 35, 200)
    cell = iz * N_TEMPLATE + rng.integers(0, N_TEMPLATE, 200)
    flux = bundle.model.flux.reshape(-1, 6)[cell].astype(float) * 10
    return dict(
        flux=flux,
        err=0.005 * flux,
        ok=np.ones_like(flux, bool),
        mag=np.full(200, 21.5),
        z=Z_GRID[iz],
        b_ln=bundle.model.averages["b_ln"].ravel()[cell],
    )


def _fit(bundle_path, g, **kwargs):
    args = {k: g[k] for k in ("flux", "err", "ok", "mag")} | kwargs
    return FrostzBundle(bundle_path).fit(**args)


def test_recovers_redshift_and_moments(bundle_path, galaxies):
    """Noiseless galaxies return their own redshift and ``b_ln``."""
    res = _fit(bundle_path, galaxies)
    assert np.median(np.abs(res["Z_PHOT"] - galaxies["z"])) < 0.01
    assert np.median(np.abs(res["B_LN"] - galaxies["b_ln"])) < 5e-4
    assert res["CHROM_VALID"].all()


def test_moments_are_joint_posterior_means(bundle_path, galaxies):
    """Compare with a direct sum over every redshift and template."""
    model = FrostzBundle(bundle_path).model
    g = {k: galaxies[k][:5] for k in ("flux", "err", "ok", "mag")}
    g["err"] = 0.3 * g["flux"]
    var = g["err"] ** 2 + (0.01 * g["flux"]) ** 2
    num = np.einsum("nb,zkb->nzk", g["flux"] / var, model.flux)
    den = np.einsum("nb,zkb->nzk", 1 / var, model.flux.astype(float) ** 2)
    amp = np.maximum(num / den, den**-0.5)
    post = np.exp(amp * num - amp**2 * den / 2) / (amp * den**0.5)
    post *= np.exp(model.prior.log_density(g["mag"], Z_GRID))
    dz = np.gradient(Z_GRID)
    dz[[0, -1]] /= 2
    post *= dz[:, None]
    expected = (post * model.averages["b_ln"]).sum((1, 2)) / post.sum((1, 2))
    res = FrostzBundle(bundle_path).fit(**g)
    np.testing.assert_allclose(res["B_LN"], expected, rtol=1e-4)


def test_flux_scale_does_not_matter(bundle_path, galaxies):
    """Only the magnitude passed to the prior carries the flux scale."""
    g = galaxies
    ref = _fit(bundle_path, g)
    scaled = _fit(bundle_path, g, flux=0.7 * g["flux"], err=0.7 * g["err"])
    np.testing.assert_allclose(scaled["Z_PHOT"], ref["Z_PHOT"], rtol=2e-3)
    np.testing.assert_allclose(scaled["B_LN"], ref["B_LN"], atol=1e-5)
    # Extreme flux scales (1e25 or 1e-25) must not overflow float32 matmul.
    huge = _fit(bundle_path, g, flux=1e25 * g["flux"], err=1e25 * g["err"])
    np.testing.assert_allclose(huge["Z_PHOT"], ref["Z_PHOT"], rtol=2e-3)
    assert huge["CHROM_VALID"].all()


def test_masked_band_is_ignored_and_too_few_bands_is_nan(
    bundle_path, galaxies
):
    """A masked band carries no weight; one band alone gives NaN."""
    g = galaxies
    ok = g["ok"].copy()
    ok[:, 4] = False
    flux = g["flux"].copy()
    ref = _fit(bundle_path, g, ok=ok)
    flux[:, 4] = np.nan
    np.testing.assert_array_equal(
        _fit(bundle_path, g, ok=ok, flux=flux)["Z_PHOT"], ref["Z_PHOT"]
    )
    ok[0, :4] = False
    res = _fit(bundle_path, g, ok=ok)
    assert np.isnan(res["B_LN"][0]) and not res["CHROM_VALID"][0]
    assert res["NBAND"][0] == 1 and res["CHROM_VALID"][1:].all()


def test_threads_and_batches_do_not_change_the_result(bundle_path, galaxies):
    """One thread and four give identical columns."""
    one, four = (_fit(bundle_path, galaxies, n_workers=n) for n in (1, 4))
    for name in one:
        np.testing.assert_array_equal(one[name], four[name])


def test_each_bundle_is_fitted_with_its_own_templates(
    bundle_path, galaxies, tmp_path
):
    """Two bundles of one shape in one process: JAX gives each its own."""
    with np.load(bundle_path) as data:
        mirrored = dict(data)
    mirrored["b_ln"] = -mirrored["b_ln"]
    np.savez(tmp_path / "mirrored.npz", **mirrored)
    first, second = (
        _fit(path, galaxies, backend="jax")["B_LN"]
        for path in (bundle_path, tmp_path / "mirrored.npz")
    )
    assert np.abs(first).max() > 1e-3
    np.testing.assert_allclose(second, -first, rtol=1e-5)


def test_process_writes_one_row_per_object(bundle_path, galaxies, tmp_path):
    """Rows keep the order of the input, unfitted objects included."""
    pq = pytest.importorskip("pyarrow.parquet")
    n = len(galaxies["z"])
    cols = {"OBJECT_ID": 10**12 + np.arange(n)[::-1]}
    for i, band in enumerate(BANDS):
        flux = galaxies["flux"][:, i].astype(np.float32)
        cols[f"FLUX_{band}"] = flux
        cols[f"FLUXERR_{band}"] = 0.01 * flux
        cols[f"FLUX_GAAP_{band}"] = 0.7 * flux
        cols[f"OK_{band}"] = np.ones(n, bool)
    cols["OK_r"][3] = False
    for band in BANDS:
        cols[f"OK_{band}"][7] = False
    out = tmp_path / "frostz_sed-000-000.parquet"
    load_bundle(bundle_path).fit_catalogue(cols, output_path=out)
    table = pq.read_table(out).to_pydict()
    assert table["OBJECT_ID"] == cols["OBJECT_ID"].tolist()
    assert np.isnan(table["Z_PHOT"][7]) and not table["CHROM_VALID"][7]
    assert np.isfinite(table["Z_PHOT"][3]) and table["NBAND"][3] == 5


def test_prior_magnitude_is_gaap_r_then_i():
    """The prior magnitude falls back from r to i, then to NaN."""
    cat = {"OBJECT_ID": np.arange(3)}
    for band, flux in (("r", 10.0), ("i", 20.0), ("g", 5.0)):
        cat[f"FLUX_GAAP_{band}"] = np.full(3, flux, np.float32)
        cat[f"OK_{band}"] = np.ones(3, bool)
    cat["OK_r"][1] = False
    for band in "rig":
        cat[f"OK_{band}"][2] = False
    mag = prior_magnitude(cat)
    np.testing.assert_allclose(
        mag, [23.9 - 2.5, 23.9 - 2.5 * np.log10(20), np.nan]
    )


def test_load_sed_checks_the_objects(tmp_path):
    """A file with other objects, or another order, is refused."""
    pa = pytest.importorskip("pyarrow")
    pq = pytest.importorskip("pyarrow.parquet")
    cat = np.array([(4,), (9,)], dtype=[("NUMBER", "i4")])
    path = tmp_path / "frostz_sed-144-300.parquet"
    table = {
        "OBJECT_ID": [1_144_300_000_004, 1_144_300_000_009],
        "B_LN": [0.01, np.nan],
        "V_DCR": [0.0048, np.nan],
        "B_LN_HSC_G": [-0.02, np.nan],
        "CHROM_VALID": [True, False],
    }
    pq.write_table(pa.table(table), path)
    sed = load_frostz_sed(path, cat, "-144-300")
    np.testing.assert_array_equal(sed["valid"], [True, False])
    assert sed["b_ln"][0] == 0.01
    assert np.all(np.isnan(sed["b_ln_hsc_z"]))
    with pytest.raises(ValueError, match="does not hold"):
        load_frostz_sed(path, cat[::-1], "-144-300")


def test_gaia_star_spectral_moments_and_faint_fallback():
    """Gaia (BP-RP, r) maps smoothly to DESI-calibrated b_ln, including past r=21.5."""
    from shapepipe.modules.jax_psf_package.colour_term import (
        FAINT_STAR_MAG_BLN,
        FAINT_STAR_MAG_KNOTS,
        gaia_star_spectral_moments,
    )

    bprp = np.array([0.5, 1.5, 2.5, np.nan, np.nan, 1.8, 1.8])
    mag_r = np.array([18.5, 18.8, 19.0, 21.25, 18.2, 18.5, 21.2])
    b_ln, v_dcr, valid = gaia_star_spectral_moments(bprp, mag_r=mag_r)

    # Blue -> red stars decrease in b_ln and v_dcr at bright magnitudes
    assert b_ln[0] > b_ln[1] > b_ln[2]
    assert v_dcr[0] > v_dcr[1] > v_dcr[2]
    # Matched stars and faint unmatched (r >= 19.5) are valid; bright miss is not
    np.testing.assert_array_equal(valid, [True, True, True, True, False, True, True])
    expected_nan = np.interp(21.25, FAINT_STAR_MAG_KNOTS, FAINT_STAR_MAG_BLN)
    np.testing.assert_allclose(b_ln[3], expected_nan, atol=1e-6)
    # Same Gaia BP-RP at faint magnitude is redder (lower b_ln) due to Eddington bias
    assert b_ln[6] < b_ln[5] - 0.005

    # Smoothness across magnitudes for both matched and unmatched stars past r=21.5
    rng = np.random.default_rng(2026)
    r_grid = np.linspace(18.0, 22.5, 451)
    for col_val in (0.8, 1.6, 2.4, np.nan):
        b_curve, v_curve, ok_curve = gaia_star_spectral_moments(
            np.full_like(r_grid, col_val), mag_r=r_grid
        )
        assert np.all(np.isfinite(b_curve)) and np.all(np.isfinite(v_curve))
        if np.isnan(col_val):
            assert np.all(ok_curve[r_grid >= 19.5])
            assert b_curve[r_grid >= 22.2].mean() < 0.001
            assert np.max(np.abs(np.diff(b_curve[r_grid >= 21.0]))) < 3e-4
        else:
            assert np.all(ok_curve)
            assert np.max(np.abs(np.diff(b_curve))) < 5e-4

    # mag_r=None uses bright reference slice and marks unmatched stars invalid
    b_nomag, _, ok_nomag = gaia_star_spectral_moments(
        rng.uniform(0.0, 3.0, size=20), mag_r=None
    )
    assert np.all(ok_nomag) and np.all(np.isfinite(b_nomag))


def test_load_exposure_gaia_colours_matches_npz(tmp_path):
    """Read Gaia BP-RP from .npz and match within radius."""
    from shapepipe.modules.jax_psf_package.colour_term import (
        load_exposure_gaia_colours,
    )

    ra = np.array([150.0, 150.1, 150.2])
    dec = np.array([45.0, 45.1, 45.2])
    bp = np.array([18.0, 19.2, 20.5])
    rp = np.array([17.0, 17.5, 18.0])

    npz_path = tmp_path / "gaia.npz"
    np.savez(npz_path, ra=ra, dec=dec, bp_rp=bp - rp)

    # Query: exact match, 0.5" offset (within 1.0"), and 5" offset (miss)
    dra_hit = 0.5 / 3600.0 / np.cos(np.radians(45.1))
    q_ra = np.array([150.0, 150.1 + dra_hit, 150.2 + 5.0 / 3600.0])
    q_dec = np.array([45.0, 45.1, 45.2])
    got = load_exposure_gaia_colours(
        npz_path, q_ra, q_dec, match_radius_arcsec=1.0
    )
    np.testing.assert_allclose(got[:2], [1.0, 1.7], atol=1e-6)
    assert np.isnan(got[2])

    # A catalogue covering a different part of the sky raises and names the file.
    with pytest.raises(ValueError, match=r"gaia\.npz.*no rows inside the exposure footprint"):
        load_exposure_gaia_colours(
            npz_path, np.array([250.0, 250.1]), np.array([10.0, 10.1])
        )

    # A named colour file that does not exist stops rather than returning NaN.
    missing = tmp_path / "missing_gaia.npz"
    with pytest.raises(FileNotFoundError, match=r"missing_gaia\.npz"):
        load_exposure_gaia_colours(missing, q_ra, q_dec)


def test_frostz_flux_modes_partial_bands_and_the_final_catalogue(
    bundle_path, tmp_path
):
    """frostz reads FLUX_SW in shape_weighted mode, handles 2-band
    partial tiles, marks r-only rows CHROM_VALID=False, and make_cat carries
    its columns and Tractor's into the final catalogue, row for row."""
    pa = pytest.importorskip("pyarrow")
    pq = pytest.importorskip("pyarrow.parquet")
    from shapepipe.modules.make_cat_package.make_cat import (
        save_tile_table,
        write_final_cat,
    )

    # 3 objects: (0) 5-band with distinct SW vs Tractor colour, (1) 2-band r+i,
    # (2) r-only (single band -> CHROM_VALID=False, PSF_COLOUR_OWN=0).
    oids = np.array(
        [10**12 + 144300 * 10**6 + i for i in (1, 2, 3)], dtype=np.int64
    )
    cols = {"OBJECT_ID": oids}
    tr_f = {
        "u": [12.0, np.nan, np.nan],
        "g": [25.0, np.nan, np.nan],
        "r": [20.0, 18.0, 22.0],
        "i": [10.0, 28.0, np.nan],
        "z": [9.0, np.nan, np.nan],
        "z2": [np.nan, np.nan, np.nan],
    }
    sw_f = {
        "u": [3.0, np.nan, np.nan],
        "g": [6.0, np.nan, np.nan],
        "r": [15.0, 18.0, 22.0],
        "i": [35.0, 28.0, np.nan],
        "z": [42.0, np.nan, np.nan],
        "z2": [np.nan, np.nan, np.nan],
    }
    for b in BANDS:
        ok = np.isfinite(tr_f[b])
        cols[f"FLUX_{b}"] = np.array(tr_f[b], dtype=np.float32)
        cols[f"FLUXERR_{b}"] = np.where(ok, 0.5, np.nan).astype(np.float32)
        cols[f"FLUX_GAAP_{b}"] = np.array(tr_f[b], dtype=np.float32)
        cols[f"FLUXERR_GAAP_{b}"] = np.where(ok, 0.5, np.nan).astype(np.float32)
        cols[f"FLUX_SW_{b}"] = np.array(sw_f[b], dtype=np.float32)
        cols[f"FLUXERR_SW_{b}"] = np.where(ok, 0.5, np.nan).astype(np.float32)
        cols[f"OK_{b}"] = ok

    phot_path = tmp_path / "tractor_phot-144-300.parquet"
    pq.write_table(
        pa.table(cols).replace_schema_metadata(
            {"shapepipe_tractor":
             '{"bands_present": ["r", "i"], "n_psf_stars_sel": 41}'}
        ),
        phot_path,
    )

    sw_out = tmp_path / "frostz_sw.parquet"
    fit = load_bundle(bundle_path).fit_catalogue
    res_sw = fit(cols, output_path=sw_out, flux_mode="shape_weighted")
    res_tr = fit(cols, flux_mode="tractor")

    np.testing.assert_array_equal(res_sw["CHROM_VALID"], [True, True, False])
    np.testing.assert_array_equal(res_sw["NBAND"], [5, 2, 1])
    assert np.isnan(res_sw["B_LN"][2]) and np.isnan(res_sw["V_DCR"][2])
    assert res_sw["B_LN"][0] < res_tr["B_LN"][0]

    log = logging.getLogger("test")
    final_cat = {"NUMBER": np.array([1, 2, 3], dtype=np.int64)}
    bands = save_tile_table(final_cat, str(phot_path), "-144-300", log)
    assert bands == {"PHOTOMETRY_BANDS": "r,i", "PHOTOMETRY_PSF_STARS": 41}
    assert save_tile_table(final_cat, str(sw_out), "-144-300", log) == {}
    write_final_cat(tmp_path / "final_cat.hdf5", final_cat, bands)
    with h5py.File(tmp_path / "final_cat.hdf5") as cat:
        assert cat.attrs["PHOTOMETRY_BANDS"] == "r,i"
    assert "OBJECT_ID" not in final_cat
    np.testing.assert_array_equal(final_cat["CHROM_VALID"], [1, 1, 0])
    np.testing.assert_array_equal(final_cat["Z_PHOT"], res_sw["Z_PHOT"])
    np.testing.assert_array_equal(final_cat["FLUX_r"], cols["FLUX_r"])

    # Per-image detection repeats tile rows, one per slot.
    slots = {
        "NUMBER": np.array([1, 2, 2, 3, 3], dtype=np.int64),
        "NGMIX_SLOT": np.array([0, 0, 1, 0, 1]),
    }
    save_tile_table(slots, str(phot_path), "-144-300", log)
    np.testing.assert_array_equal(
        slots["FLUX_r"], cols["FLUX_r"][[0, 1, 1, 2, 2]])

    with pytest.raises(ValueError, match="does not hold the objects"):
        save_tile_table({"NUMBER": np.array([1, 3, 2])}, str(phot_path),
                        "-144-300", log)


@pytest.mark.parametrize("mode", ["ag", "ak"])
def test_training_recipe_writes_loadable_weights(tmp_path, mode):
    """The recipe learns zero points, corrections and priors from photometry and
    spectra, and its weights load and give the redshifts back."""
    import frostz
    from shapepipe.modules.frostz_package.train import (
        Photometry,
        lensing_r_weights,
        train,
        untrained_bank,
    )

    wave_um = np.geomspace(0.0912, 2.0, 240)
    slope = np.linspace(-1.0, 2.5, N_TEMPLATE)
    step = 1.0 / (1.0 + np.exp(-(wave_um - 0.40) / 0.015))
    f_nu = (wave_um / 0.64) ** slope[:, None] * (0.2 + step)
    bank = untrained_bank(wave_um, f_nu)
    filters = frostz.FilterBank([
        frostz.Filter(x, np.exp(-0.5 * ((x / lam0 - 1) / 0.04) ** 2), band)
        for band, lam0 in zip(BANDS, (0.368, 0.482, 0.640, 0.754, 0.891, 0.868))
        for x in [lam0 * np.linspace(0.85, 1.15, 61)]
    ])
    raw_flux = bank.grid(filters, Z_GRID, igm=True).flux

    rng = np.random.default_rng(7)
    n_obj = 160
    iz = rng.integers(8, len(Z_GRID) - 10, n_obj)
    zero_point = np.array([1.0, 1.10, 1.0, 0.92, 1.0, 1.0])
    flux = 10.0 * raw_flux[iz, rng.integers(0, N_TEMPLATE, n_obj)] * zero_point
    phot = Photometry(flux, 0.02 * flux, np.ones(flux.shape, bool),
                      np.full(n_obj, 21.5))
    zs = Z_GRID[iz]
    model = train(bank, filters, Z_GRID, phot, zs, np.arange(n_obj) < 80,
                  mode=mode, epochs=(12, 6, 12, 12, 12))
    model.save(tmp_path / "trained.npz")

    learnt = np.median(model.flux / raw_flux, axis=(0, 1))
    np.testing.assert_allclose(learnt / learnt[2], zero_point, atol=0.05)
    trained = FrostzBundle(tmp_path / "trained.npz")
    res = trained.fit(phot.flux, phot.err, phot.ok, phot.mag)
    assert np.median(np.abs(res["Z_PHOT"] - zs)) < 0.03
    assert res["CHROM_VALID"].all() and np.isfinite(res["B_LN_HSC_G"]).all()
    assert np.isfinite(res["B_LN_HSC_Z"]).all()

    weights = lensing_r_weights(zs, phot.mag, phot.mag, np.ones(n_obj))
    assert np.isfinite(weights).all() and (weights > 0).all()


def test_hsc_z_moment_loads_directly_or_via_fsps512_fallback(bundle_path, galaxies, tmp_path):
    """Bundles with b_ln_hsc_z (e.g. v4) load it directly; FSPS-512 bundles
    without it (v3-own) populate it from the rank-16 SVD fallback."""
    with np.load(bundle_path) as data:
        with_z = dict(data)
    with_z["b_ln_hsc_z"] = (0.5 * with_z["b_ln"]).astype(np.float32)
    z_path = tmp_path / "bundle_with_hsc_z.npz"
    np.savez(z_path, **with_z)

    b_direct = FrostzBundle(z_path)
    assert "b_ln_hsc_z" in b_direct.model.averages
    g = {k: galaxies[k][:8] for k in ("flux", "err", "ok", "mag")}
    res = b_direct.fit(**g)
    np.testing.assert_allclose(res["B_LN_HSC_Z"], 0.5 * res["B_LN"], rtol=1e-4)

    # FSPS-512 grid without b_ln_hsc_z triggers the SVD fallback.
    from shapepipe.modules.frostz_package._hsc_z_moment_fsps512 import (
        _NT,
        _NZ,
        _Z_GRID_B85,
        fsps512_hsc_z_moment,
    )
    import base64
    import zlib

    z512 = np.frombuffer(zlib.decompress(base64.b85decode(_Z_GRID_B85)), dtype=np.float64)
    assert len(z512) == _NZ
    expected_z = fsps512_hsc_z_moment(z512, _NT)
    assert expected_z is not None
    prior = dict(
        lnw=np.zeros(_NT),
        pc=np.zeros(2),
        pd=np.zeros(2),
        pal=np.full(2, np.log(2.0)),
        pz0=np.full(2, 0.5),
        pzk=np.full(2, 0.1),
        pdb=np.zeros(2),
    )
    v3_path = tmp_path / "fsps512_v3.npz"
    np.savez(
        v3_path,
        bands=np.array(BANDS),
        prior_mix=0.5,
        z_grid=z512,
        group=np.arange(_NT) * 2 // _NT,
        flux=np.ones((_NZ, _NT, 6), dtype=np.float32),
        b_ln=np.zeros((_NZ, _NT), dtype=np.float32),
        v_dcr=np.full((_NZ, _NT), 0.0048, dtype=np.float32),
        b_ln_hsc_g=np.zeros((_NZ, _NT), dtype=np.float32),
        err_scale=np.ones(6),
        err_floor=np.full(6, 0.01),
        **{f"prior{i}_{k}": v for i in (0, 1) for k, v in prior.items()},
    )
    b_v3 = FrostzBundle(v3_path)
    assert "b_ln_hsc_z" in b_v3.model.averages
    np.testing.assert_array_equal(b_v3.model.averages["b_ln_hsc_z"], expected_z)
    res_v3 = b_v3.fit(
        flux=np.ones((2, 6)),
        err=np.full((2, 6), 0.1),
        ok=np.ones((2, 6), bool),
        mag=np.full(2, 22.0),
    )
    assert np.all(np.isfinite(res_v3["B_LN_HSC_Z"]))


def test_training_weights_have_fixed_bins():
    """Spectra at z = 3 share a bin with those at z = 2, and one more spectrum, at
    a lower redshift and brighter than the rest, leaves the other weights alone."""
    from shapepipe.modules.frostz_package.train import (
        flat_weights,
        lensing_r_weights,
    )

    rng = np.random.default_rng(1)
    zs = np.r_[rng.uniform(0.3, 1.5, 3000), np.full(100, 2.0), 3.0]
    mag = rng.uniform(20.0, 23.0, len(zs))
    mag[-101:] = 22.0
    shear_mag, ones = rng.uniform(20.0, 23.0, 5000), np.ones(5000)
    for weigh in (flat_weights,
                  lambda z, m: lensing_r_weights(z, m, shear_mag, ones)):
        weights = weigh(zs, mag)
        np.testing.assert_allclose(weights[-101:], weights[-1])
        more = weigh(np.r_[zs, 0.013], np.r_[mag, 18.13])[:-1]
        ratio = more / weights
        np.testing.assert_allclose(ratio, ratio[0], rtol=0.01)


def test_numba_survives_a_prior_far_from_the_likelihood(
    bundle_path, galaxies, tmp_path
):
    """A galaxy whose best template the prior all but excludes, which underflows
    float32 where likelihood and prior are summed apart, gets the redshift of
    the double-precision engine, and leaves the other rows as they were."""
    pytest.importorskip("numba")
    with np.load(bundle_path) as data:
        steep = dict(data)
    # Steep group-0 magnitude slope: at mag=26.5 (dm=+4.5), group 0 prior is
    # ~180 nats below group 1, underflowing float32 exp(ln_gz - pmax_z) while
    # a high-S/N group-0 galaxy underflows float32 exp(hchi2 - hchi2_max) on
    # group 1.
    steep["prior0_pd"] = np.array([-40.0, 0.0], dtype=np.float64)
    steep["prior1_pd"] = np.array([-40.0, 0.0], dtype=np.float64)
    steep_path = tmp_path / "steep.npz"
    np.savez(steep_path, **steep)

    bundle = FrostzBundle(steep_path)
    # Row 0: high-S/N group-0 template (k=0, iz=20) at mag=26.5 -> underflows Numba.
    # Rows 1..4: ordinary galaxies at mag=21.5 -> must not underflow.
    cell0 = 20 * N_TEMPLATE + 0
    f0 = bundle.model.flux.reshape(-1, 6)[cell0].astype(np.float64) * 10.0
    flux = np.vstack([f0[None, :], galaxies["flux"][:4]])
    err = np.vstack([(1e-4 * f0)[None, :], galaxies["err"][:4]])
    ok = np.ones_like(flux, dtype=bool)
    mag = np.array([26.5, 21.5, 21.5, 21.5, 21.5])

    res_nb = bundle.fit(flux, err, ok, mag, seed=7, backend="numba")
    res_np = bundle.fit(flux, err, ok, mag, seed=7, backend="numpy")

    assert res_nb["CHROM_VALID"][0]
    # chi2 is a float32 difference of terms as large as sum(S/N^2) = 6e4.
    atol = dict(CHI2_MIN=4 * np.finfo(np.float32).eps * 6e4)
    for col in ("Z_PHOT", "Z_MC", "Z_SIGMA", "ODDS", "CHI2_MIN", "B_LN", "V_DCR"):
        assert np.isfinite(res_nb[col][0]), col
        np.testing.assert_allclose(res_nb[col][0], res_np[col][0], rtol=1e-5,
                                   atol=atol.get(col, 1e-6))

    # Normal rows fitted alongside the underflowing row match normal-only numba bit-for-bit.
    # Use the same random draws by running numba on the normal subset with seed=7 and
    # checking all non-MC deterministic columns.
    res_norm = bundle.fit(flux[1:], err[1:], ok[1:], mag[1:], seed=7, backend="numba")
    for col in ("Z_PHOT", "Z_SIGMA", "ODDS", "CHI2_MIN", "B_LN", "V_DCR"):
        np.testing.assert_array_equal(res_nb[col][1:], res_norm[col])


def test_fit_catalogue_uses_2d_table_for_ur_only_and_keeps_other_bands_exact(
    bundle_path, galaxies
):
    """u,r-only rows in fit_catalogue take (B_LN, V_DCR) from the 2D (r_0, u - r)
    table while keeping frostz Z_PHOT; 5-band, r+i, NaN-flux, and min_bands=3
    rows behave untouched."""
    from shapepipe.modules.jax_psf_package.colour_term import (
        galaxy_ur_spectral_moments,
    )

    n = 9
    oids = np.array([10**12 + 144300 * 10**6 + i for i in range(1, n + 1)], dtype=np.int64)
    cols = {"OBJECT_ID": oids}
    base_f = galaxies["flux"][:n].copy()
    base_e = galaxies["err"][:n].copy()
    ok = np.zeros((n, len(BANDS)), dtype=bool)
    ok[0, :5] = True  # 5-band
    ok[1, [0, 2]] = True  # u,r valid
    ok[2, [0, 2]] = True  # u,r with negative u flux
    base_f[2, 0] = -0.04
    ok[3, [2, 3]] = True  # r,i valid
    ok[4, [0, 2]] = True  # u,r with NaN u flux -> unusable
    base_f[4, 0] = np.nan
    ok[5, [0, 2]] = True  # u,r with non-positive r flux -> invalid in frostz, must stay invalid
    base_f[5, 2] = -0.05
    ok[6, [0, 2, 5]] = True  # u,r,z2 -> 3-band, must stay untouched
    ok[7, [0, 2]] = True  # u,r with err <= 0 in u -> unusable
    base_e[7, 0] = 0.0
    ok[8, [0, 2]] = True  # u,r valid with sentinel MAG_AUTO=99.0 -> r luptitude fallback
    for bi, b in enumerate(BANDS):
        cols[f"FLUX_SW_{b}"] = base_f[:, bi].astype(np.float32)
        cols[f"FLUXERR_SW_{b}"] = base_e[:, bi].astype(np.float32)
        cols[f"FLUX_GAAP_{b}"] = base_f[:, bi].astype(np.float32)
        cols[f"FLUXERR_GAAP_{b}"] = base_e[:, bi].astype(np.float32)
        cols[f"OK_{b}"] = ok[:, bi]

    mag_r_dered = np.array([22.0, 22.5, 24.0, 23.0, 23.0, 23.0, 22.0, 23.0, 99.0], dtype=np.float64)
    bundle = load_bundle(bundle_path)
    res_cat = bundle.fit_catalogue(
        cols,
        flux_mode="shape_weighted",
        mag_r_dered=mag_r_dered,
        ur_moments_fn=galaxy_ur_spectral_moments,
    )
    res_raw = bundle.fit(
        base_f.astype(np.float32).astype(float),
        base_e.astype(np.float32).astype(float),
        ok,
        prior_magnitude(cols),
        seed=int(oids[0]),
    )

    for idx in (0, 3, 6):
        for col in ("Z_PHOT", "B_LN", "V_DCR", "CHROM_VALID"):
            assert res_cat[col][idx] == res_raw[col][idx], (idx, col)

    ur_idx = [1, 2, 8]
    exp_b, exp_v = galaxy_ur_spectral_moments(
        mag_r_dered[ur_idx],
        base_f[ur_idx, 0].astype(np.float32),
        base_f[ur_idx, 2].astype(np.float32),
    )
    np.testing.assert_array_equal(res_cat["Z_PHOT"][ur_idx], res_raw["Z_PHOT"][ur_idx])
    np.testing.assert_allclose(res_cat["B_LN"][ur_idx], exp_b.astype(np.float32), atol=0.0)
    np.testing.assert_allclose(res_cat["V_DCR"][ur_idx], exp_v.astype(np.float32), atol=0.0)
    assert np.all(res_cat["CHROM_VALID"][ur_idx])

    for bad_idx in (4, 5, 7):
        assert not res_cat["CHROM_VALID"][bad_idx]
        assert np.isnan(res_cat["B_LN"][bad_idx]) and np.isnan(res_cat["V_DCR"][bad_idx])

    # Omitting mag_r_dered, ur_moments_fn, or using non-shape_weighted flux_mode leaves frostz untouched
    res_nomag = bundle.fit_catalogue(
        cols,
        flux_mode="shape_weighted",
        mag_r_dered=None,
        ur_moments_fn=galaxy_ur_spectral_moments,
    )
    np.testing.assert_array_equal(res_nomag["B_LN"], res_raw["B_LN"])
    np.testing.assert_array_equal(res_nomag["V_DCR"], res_raw["V_DCR"])
    res_nofn = bundle.fit_catalogue(
        cols, flux_mode="shape_weighted", mag_r_dered=mag_r_dered
    )
    np.testing.assert_array_equal(res_nofn["B_LN"], res_raw["B_LN"])
    np.testing.assert_array_equal(res_nofn["V_DCR"], res_raw["V_DCR"])
    res_gaap = bundle.fit_catalogue(
        cols,
        flux_mode="gaap",
        mag_r_dered=mag_r_dered,
        ur_moments_fn=galaxy_ur_spectral_moments,
    )
    np.testing.assert_array_equal(res_gaap["B_LN"], res_raw["B_LN"])

    res_m3 = bundle.fit_catalogue(
        cols,
        flux_mode="shape_weighted",
        min_bands=3,
        mag_r_dered=mag_r_dered,
        ur_moments_fn=galaxy_ur_spectral_moments,
    )
    assert res_m3["CHROM_VALID"][0] and res_m3["CHROM_VALID"][6]
    assert not res_m3["CHROM_VALID"][1] and not res_m3["CHROM_VALID"][2]


@pytest.mark.parametrize("backend", ["numpy", "numba", "jax"])
def test_v3_own_parity(backend):
    """Real 188x512 v3-own weights agree with the frozen reference within rounding."""
    import os
    from pathlib import Path

    env = os.environ.get("SP_FROSTZ_PARITY_BUNDLE", "").strip()
    candidates = [
        *( [Path(env)] if env else [] ),
        Path("/n23data1/cdaley/unions-pipeline/inputs/aux/frostz_bundle-v3-own.npz"),
    ]
    bundle_file = next((p for p in candidates if p.is_file()), None)
    if bundle_file is None:
        pytest.skip("Set SP_FROSTZ_PARITY_BUNDLE to frostz_bundle-v3-own.npz")
    if backend == "numba":
        pytest.importorskip("numba")
    if backend == "jax":
        pytest.importorskip("jax")

    ref_path = Path(__file__).parents[1] / "fixtures" / "frostz_reference.npz"
    with np.load(ref_path) as data:
        ref = {k: data[k] for k in data.files}

    res = FrostzBundle(bundle_file).fit(
        ref["flux"], ref["err"], ref["ok"], ref["mag"], seed=0, backend=backend
    )
    np.testing.assert_array_equal(res["NBAND"], ref["ref_NBAND"])
    np.testing.assert_array_equal(res["CHROM_VALID"], ref["ref_CHROM_VALID"])

    valid = ref["ref_CHROM_VALID"].astype(bool)
    tol_max = (
        dict(
            Z_PHOT=1e-4, Z_SIGMA=1e-4, ODDS=1e-4,
            B_LN=1e-5, V_DCR=1e-5, B_LN_HSC_G=1e-5, B_LN_HSC_Z=1e-5,
            CHI2_MIN=1e-2,
        )
        if backend == "numpy"
        else dict(
            Z_PHOT=2e-3, Z_SIGMA=2e-3, ODDS=2e-3,
            B_LN=2e-4, V_DCR=2e-4, B_LN_HSC_G=2e-4, B_LN_HSC_Z=2e-4,
            CHI2_MIN=0.5,
        )
    )
    for col, limit in tol_max.items():
        got, exp = res[col], ref[f"ref_{col}"]
        np.testing.assert_array_equal(np.isnan(got), np.isnan(exp), err_msg=col)
        diff = np.abs(got[valid].astype(float) - exp[valid].astype(float))
        assert float(diff.max()) <= limit, (
            f"{backend} {col}: max={diff.max():.3e} > {limit:.3e}, "
            f"med={np.median(diff):.3e}"
        )
