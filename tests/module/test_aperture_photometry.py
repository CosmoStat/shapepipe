"""Tests of the apertures laid on a coadd for each metacalibrated image."""

import galsim
import numpy as np
import pytest

from shapepipe.modules.aperture_photometry_package import apertures
from shapepipe.modules.aperture_photometry_package.aperture_photometry import (
    fitted_flux,
    sky_level,
)
from shapepipe.modules.ngmix_package.batches import shear_matrices
from shapepipe.modules.tractor_package.tile import (
    PSF_CELLS,
    cell_index,
    nearest_star_psfs,
)

PIXEL = 0.1857
SIGMA = 0.65 / PIXEL
SIDE = 161
PSFS = {"u": (0.95, 0.04), "r": (0.72, -0.05), "i": (1.15, 0.03)}
RED = {"u": 0.05, "r": 0.5, "i": 0.65}


def psf(band):
    fwhm, g = PSFS[band]
    return galsim.Moffat(beta=3, fwhm=fwhm).shear(g1=g, g2=-g / 2)


def flux(profile, band, xy, cov):
    """The aperture flux of ``profile`` drawn at ``xy`` from the middle."""
    image = galsim.Convolve(profile, psf(band)).drawImage(
        nx=SIDE, ny=SIDE, scale=PIXEL, offset=tuple(xy), dtype=float
    ).array
    stamp = psf(band).drawImage(nx=41, ny=41, scale=PIXEL, dtype=float).array
    psf_k = apertures.psf_transforms(stamp[None])
    x, y = (SIDE - 1) / 2 + np.asarray(xy)[:, None]
    return apertures.aperture_fluxes(
        image, np.ones_like(image), x, y, np.zeros(1, int), psf_k,
        apertures.weight_transforms(psf_k, cov),
    )[0][0]


def galaxy(band, gradient):
    red = RED[band] if gradient else 0.4
    disk = galsim.Exponential(half_light_radius=0.5).shear(g1=0.35, g2=0.1)
    bulge = galsim.DeVaucouleurs(half_light_radius=0.25)
    return disk * (1 - red) + bulge * red


@pytest.mark.parametrize("gradient", [False, True])
def test_opposite_aperture_is_a_sheared_sky(gradient):
    """An aperture sheared the opposite way gives a sheared sky's fluxes, and
    only a galaxy with a color gradient changes color."""
    xy = np.array([0.31, -0.22])
    mags = []
    for matrix in shear_matrices():
        here = [
            flux(galaxy(b, gradient), b, xy,
                 SIGMA**2 * np.linalg.inv(matrix.T @ matrix))
            for b in PSFS
        ]
        sheared = [
            flux(galaxy(b, gradient).transform(*matrix.ravel()), b,
                 matrix @ xy, SIGMA**2 * np.eye(2))
            for b in PSFS
        ]
        np.testing.assert_allclose(here, sheared, rtol=1e-6)
        mags.append(-2.5 * np.log10(here))
    color = np.array(mags)[:, 0] - np.array(mags)[:, 2]
    change = np.abs(color - color[0]).max()
    assert change > 1e-3 if gradient else change < 1e-5


def test_missing_light_and_noise():
    """The share on missing pixels, and the error, are those of the weights."""
    stamp = psf("r").drawImage(nx=41, ny=41, scale=PIXEL, dtype=float).array
    psf_k = apertures.psf_transforms(stamp[None])
    weight_k = apertures.weight_transforms(psf_k, SIGMA**2 * np.eye(2))
    rng = np.random.default_rng(1)
    noise = rng.normal(0, 2, (1000, 1000))
    ivar = np.full_like(noise, 0.25)
    x, y = rng.uniform(40, 960, (2, 3000))
    x[0], y[0] = 499.5, 500.0
    ivar[:, 500:] = 0
    f, v, missing = apertures.aperture_fluxes(
        noise, ivar, x, y, np.zeros(3000, int), psf_k, weight_k
    )
    assert missing[0] == pytest.approx(0.5, abs=0.01)
    whole = x < 460
    assert np.all(missing[whole] == 0) and np.all(missing[x > 540] > 0.999)
    assert np.std(f[whole] / np.sqrt(v[whole])) == pytest.approx(1, abs=0.06)


def test_zero_is_read_between_the_galaxies():
    """A flat sky under galaxies comes out as its light in the aperture."""
    rng = np.random.default_rng(4)
    side, level = 2000, 0.02
    x, y = rng.uniform(100, side - 100, (2, 150))
    yy, xx = np.mgrid[:side, :side]
    image = level + 0.05 * rng.standard_normal((side, side))
    for a, b in zip(x, y):
        image += np.exp(-0.5 * ((xx - a) ** 2 + (yy - b) ** 2) / 3**2)
    stamp = np.exp(-0.5 * (np.arange(-20, 21) ** 2) / 2**2)
    psf_k = apertures.psf_transforms(np.outer(stamp, stamp)[None])
    psf_k = np.repeat(psf_k, PSF_CELLS**2, axis=0)
    sky = sky_level(image, np.full_like(image, 0.05**-2), x, y, psf_k)
    expected = 2 * np.pi * SIGMA**2 * level
    assert abs(sky / expected - 1) < 0.1


def test_stars_keep_their_flux_where_the_seeing_changes():
    """Half a coadd has another PSF, and faint stars are left out of it."""
    rng = np.random.default_rng(5)
    side, noise = 2000, 0.05
    x, y = rng.uniform(60, side - 60, (2, 400))
    true = np.where(np.arange(400) < 300, 400.0, 5.0)
    width = np.where(x < side / 2, 1.6, 2.1)
    image = noise * rng.standard_normal((side, side))
    for a, b, f, s in zip(x, y, true, width):
        i, j = int(a) - 40, int(b) - 40
        yy, xx = np.mgrid[j:j + 81, i:i + 81]
        image[j:j + 81, i:i + 81] += f / (2 * np.pi * s**2) * np.exp(
            -0.5 * ((xx - a) ** 2 + (yy - b) ** 2) / s**2
        )
    ivar = np.full_like(image, noise**-2)
    psf, used, _, scatter = nearest_star_psfs(image, ivar, x, y)
    # Two PSFs side by side make the stars' fluxes scatter where they meet.
    assert 0.0 <= scatter < 0.05
    assert len(used) < 320  # a few faint ones lie beside a bright one
    psf_k = apertures.psf_transforms(psf)
    flux, _, _ = apertures.aperture_fluxes(
        image, ivar, x, y, cell_index(x, y, image.shape, PSF_CELLS), psf_k,
        apertures.weight_transforms(psf_k, SIGMA**2 * np.eye(2)),
    )
    far = (true > 5) & (np.abs(x - side / 2) > 300)
    apart = np.hypot(x[:, None] - x, y[:, None] - y) + 1e9 * np.eye(400)
    alone = far & (apart.min(axis=1) > 48)
    ratio = flux[alone] / true[alone]
    assert alone.sum() > 40
    assert np.std(ratio) < 0.02 and abs(np.mean(ratio) - 1) < 0.01


def test_fitted_flux_is_each_bands_own():
    """A Gaussian's light in the aperture, with each band's S/N in a joint fit."""
    g, size = 0.4, 0.6
    cat = {f"NGMIX_{k}_1P": np.array([v]) for k, v in dict(
        FLUX=90.0, FLUX_Z=50.0, SNR=13.0, SNR_R=12.0, T=size, G1=g, G2=0.0,
        FLAGS=0).items()}
    # drawn: the Gaussian times the aperture
    x = np.arange(-6, 6, 0.02)
    e = 2 * g / (1 + g**2)
    a, b = size / 2 * (1 + e), size / 2 * (1 - e)
    share = np.prod([
        np.sum(np.exp(-x**2 / 2 * (1 / s + 1 / 0.65**2))) * 0.02
        / np.sqrt(2 * np.pi * s) for s in (a, b)
    ])
    for band, flux, snr in (("r", 90.0, 12.0), ("z", 50.0, 5.0)):
        f, v = fitted_flux(cat, "1P", band)
        assert f[0] == pytest.approx(flux * share, rel=1e-6)
        assert f[0] / np.sqrt(v[0]) == pytest.approx(snr)
    del cat["NGMIX_SNR_R_1P"]
    f, v = fitted_flux(cat, "1P")
    assert f[0] / np.sqrt(v[0]) == pytest.approx(13.0)


def test_fitted_flux_z_falls_back_when_snr_not_above_snr_r():
    """Valid joint r+z fits with snr <= snr_r or zero z flux use NGMIX_FLUX_ERR_Z
    rather than turning FLUX_AP_z to NaN."""
    cat = {
        "NGMIX_FLUX_NOSHEAR": np.array([100.0, 5000.0, 50.0]),
        "NGMIX_FLUX_Z_NOSHEAR": np.array([0.0066, 391.5, 0.0]),
        "NGMIX_FLUX_ERR_Z_NOSHEAR": np.array([0.5, 1.2, 0.4]),
        "NGMIX_SNR_NOSHEAR": np.array([5.88132455, 1286.78, 10.0]),
        "NGMIX_SNR_R_NOSHEAR": np.array([5.88132460, 1293.53, 9.0]),
        "NGMIX_T_NOSHEAR": np.array([0.13, 0.0, 0.25]),
        "NGMIX_G1_NOSHEAR": np.array([0.0, 0.2, -0.1]),
        "NGMIX_G2_NOSHEAR": np.array([0.0, -0.1, 0.1]),
        "NGMIX_FLAGS_NOSHEAR": np.zeros(3, dtype=int),
    }
    f, v = fitted_flux(cat, "NOSHEAR", "z")
    assert np.all(np.isfinite(f))
    assert np.all(np.isfinite(v) & (v > 0))
    # Row 1 has T = 0 so scale = 1.0 and aperture flux/err equal fitted z values.
    assert f[1] == pytest.approx(391.5, rel=1e-6)
    assert np.sqrt(v[1]) == pytest.approx(1.2, rel=1e-6)


def test_parallel_bands_match_serial(tmp_path, monkeypatch):
    """Measuring coadd bands across threads matches serial execution bit for bit."""
    import h5py
    from shapepipe.modules.aperture_photometry_package import aperture_photometry as ap_mod
    from shapepipe.modules.ngmix_package.batches import TYPES

    cat_path = tmp_path / "final_cat.hdf5"
    n = 6
    with h5py.File(cat_path, "w") as f:
        f["OBJECT_ID"] = np.arange(n, dtype=np.int64)
        f["NGMIX_SLOT"] = np.zeros(n, dtype=np.int32)
        f["XWIN_WORLD"] = np.linspace(10.0, 10.1, n)
        f["YWIN_WORLD"] = np.linspace(20.0, 20.1, n)
        f["MAG_AUTO"] = np.full(n, 21.0)
        f["FLAGS"] = np.zeros(n, dtype=np.int32)
        for t in TYPES:
            u = t.upper()
            f[f"NGMIX_T_{u}"] = np.full(n, 0.4)
            f[f"NGMIX_G1_{u}"] = np.full(n, 0.1)
            f[f"NGMIX_G2_{u}"] = np.full(n, -0.05)
            f[f"NGMIX_FLUX_{u}"] = np.linspace(50.0, 100.0, n)
            f[f"NGMIX_SNR_{u}"] = np.full(n, 20.0)
            f[f"NGMIX_FLAGS_{u}"] = np.zeros(n, dtype=np.int32)
            f[f"NGMIX_DETECTED_{u}"] = np.ones(n, dtype=np.int32)
            f[f"NGMIX_RA_{u}"] = np.linspace(10.0, 10.1, n)
            f[f"NGMIX_DEC_{u}"] = np.linspace(20.0, 20.1, n)

    monkeypatch.setattr(ap_mod.tile, "lookup_ebv", lambda ra, dec, _p: np.full(len(ra), 0.02))

    class FakeBundle:
        def fit(self, flux, err, ok, mag, n_workers=1, backend="cpu"):
            return {"Z_PHOT": np.nanmean(flux, axis=1).astype(np.float32)}

    monkeypatch.setattr(ap_mod, "load_bundle", lambda _p: FakeBundle())

    def fake_measure(self, band, cat, r_light):
        base = float(ap_mod.BANDS.index(band) + 10)
        for i, _t in enumerate(TYPES):
            yield np.full(n, base + i, dtype=float), np.full(n, 0.25, dtype=float)

    monkeypatch.setattr(ap_mod.AperturePhotometry, "measure_band", fake_measure)
    blank = np.zeros((40, 40)), np.ones((40, 40)), None
    monkeypatch.setattr(ap_mod.AperturePhotometry, "load_coadd", lambda *_: blank)

    out_serial = ap_mod.AperturePhotometry(
        cat_path, "000.000", [str(tmp_path)], str(tmp_path / "ebv"),
        str(tmp_path / "bundle"), tmp_path / "s.parquet", n_workers=1,
    ).process()
    out_par = ap_mod.AperturePhotometry(
        cat_path, "000.000", [str(tmp_path)], str(tmp_path / "ebv"),
        str(tmp_path / "bundle"), tmp_path / "p.parquet", n_workers=4,
    ).process()

    assert set(out_serial) == set(out_par)
    for k in out_serial:
        np.testing.assert_array_equal(out_serial[k], out_par[k])


def test_sky_level_returns_nan_without_warning_when_no_empty_sky_is_covered():
    """A narrow covered strip with no clean sky grid point yields NaN cleanly."""
    import warnings

    side = 400
    image = np.zeros((side, side), dtype=np.float32)
    ivar = np.zeros((side, side), dtype=np.float32)
    ivar[:, :30] = 1.0  # narrower than the 64-px aperture at the x=50 grid
    stamp = np.exp(-0.5 * (np.arange(-20, 21) ** 2) / 2**2)
    psf_k = np.repeat(
        apertures.psf_transforms(np.outer(stamp, stamp)[None]),
        PSF_CELLS**2,
        axis=0,
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        sky = sky_level(image, ivar, np.array([200.0]), np.array([200.0]), psf_k)
    assert np.isnan(sky)
    assert not [w for w in caught if issubclass(w.category, RuntimeWarning)]


@pytest.mark.parametrize("reason", ["no_stars", "no_empty_sky"])
def test_partial_band_without_stars_or_empty_sky_is_empty_and_photoz_uses_others(
    tmp_path, monkeypatch, caplog, reason
):
    """When a partial coadd band has no clean PSF stars or no empty sky grid
    point, its coadd fluxes stay NaN, any joint HSC-z rows survive, and
    photo-z uses the remaining bands."""
    import h5py
    from astropy.wcs import WCS
    from shapepipe.modules.aperture_photometry_package import (
        aperture_photometry as ap_mod,
    )
    from shapepipe.modules.frostz_package.frostz import BANDS as FZ_BANDS
    from shapepipe.modules.ngmix_package.batches import TYPES

    side = 300
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [side / 2.0, side / 2.0]
    wcs.wcs.crval = [180.0, 30.0]
    wcs.wcs.cd = np.array([[-PIXEL / 3600.0, 0.0], [0.0, PIXEL / 3600.0]])
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    hdr = wcs.to_header()

    # Place one bright star at (60, 60) and four galaxies elsewhere; in
    # "no_empty_sky", the covered corner covers the star (so PSF succeeds)
    # while a galaxy sits right on the only covered 100-px sky grid point (50, 50).
    xs = np.array([60.0, 50.0, 180.0, 200.0, 220.0])
    ys = np.array([60.0, 50.0, 180.0, 200.0, 160.0])
    ra, dec = wcs.all_pix2world(xs, ys, 0)
    n = len(xs)

    cat_path = tmp_path / "final_cat.hdf5"
    with h5py.File(cat_path, "w") as f:
        f["OBJECT_ID"] = np.arange(1, n + 1, dtype=np.int64)
        f["NGMIX_SLOT"] = np.zeros(n, dtype=np.int32)
        f["XWIN_WORLD"] = ra
        f["YWIN_WORLD"] = dec
        f["MAG_AUTO"] = np.array([19.0, 21.0, 21.5, 22.0, 21.2])
        f["FLAGS"] = np.zeros(n, dtype=np.int32)
        for t in TYPES:
            u = t.upper()
            f[f"NGMIX_T_{u}"] = np.array([0.0, 0.3, 0.4, 0.35, 0.45])
            f[f"NGMIX_G1_{u}"] = np.zeros(n)
            f[f"NGMIX_G2_{u}"] = np.zeros(n)
            f[f"NGMIX_FLUX_{u}"] = np.array([4000.0, 400.0, 300.0, 250.0, 350.0])
            f[f"NGMIX_SNR_{u}"] = np.array([150.0, 25.0, 20.0, 18.0, 22.0])
            f[f"NGMIX_FLAGS_{u}"] = np.zeros(n, dtype=np.int32)
            f[f"NGMIX_DETECTED_{u}"] = np.ones(n, dtype=np.int32)
            f[f"NGMIX_RA_{u}"] = ra
            f[f"NGMIX_DEC_{u}"] = dec
            # Row 1 has a joint HSC-z shape fit that must survive empty coadd z.
            f[f"NGMIX_HSC_Z_{u}"] = np.array([0, 1, 0, 0, 0], dtype=np.int32)
            f[f"NGMIX_SNR_R_{u}"] = np.array([150.0, 20.0, 20.0, 18.0, 22.0])
            f[f"NGMIX_FLUX_Z_{u}"] = np.array([0.0, 500.0, 0.0, 0.0, 0.0])

    rng = np.random.default_rng(11)
    yy, xx = np.mgrid[:side, :side]
    img_full = rng.normal(0.0, 0.05, (side, side)).astype(np.float32)
    for x0, y0, flx in zip(xs, ys, [4000.0, 400.0, 300.0, 250.0, 350.0]):
        img_full += (
            flx / (2 * np.pi * 2.0**2) * np.exp(-0.5 * ((xx - x0) ** 2 + (yy - y0) ** 2) / 4.0)
        ).astype(np.float32)
    iv_full = np.full((side, side), 400.0, dtype=np.float32)

    iv_z = np.zeros_like(iv_full)
    if reason == "no_stars":
        iv_z[:, :15] = 400.0
    else:
        iv_z[:120, :120] = 400.0
    img_z = np.where(iv_z > 0, img_full, 0.0).astype(np.float32)

    coadds = {
        "r": (img_full, iv_full, hdr),
        "z2": (img_full, iv_full, hdr),
        "z": (img_z, iv_z, hdr),
    }
    monkeypatch.setattr(
        ap_mod.AperturePhotometry, "load_coadd", lambda self, b: (
            coadds[b][0].copy(), coadds[b][1].copy(), coadds[b][2]
        )
    )
    monkeypatch.setattr(
        ap_mod.tile, "lookup_ebv", lambda ra_in, dec_in, _p: np.zeros(len(ra_in))
    )

    z_grid = np.linspace(0.05, 1.5, 30).astype(np.float32)
    lam = np.array([0.37, 0.48, 0.64, 0.75, 0.89, 0.87])
    slope = np.linspace(-1.0, 2.0, 6)
    f_grid = (lam / 0.64) ** slope[:, None] * (1.0 + 0.1 * z_grid[:, None, None])
    prior = dict(
        lnw=np.zeros(6), pc=np.zeros(2), pd=np.zeros(2),
        pal=np.full(2, np.log(2.0)), pz0=np.full(2, 0.5),
        pzk=np.full(2, 0.1), pdb=np.zeros(2),
    )
    bundle = tmp_path / "bundle.npz"
    np.savez(
        bundle, bands=np.array(FZ_BANDS), prior_mix=0.5, z_grid=z_grid,
        group=np.arange(6) * 2 // 6, flux=f_grid.astype(np.float32),
        b_ln=np.zeros((len(z_grid), 6), dtype=np.float32),
        v_dcr=np.full((len(z_grid), 6), 0.005, dtype=np.float32),
        err_scale=np.ones(6), err_floor=np.full(6, 0.01),
        **{f"prior{i}_{k}": v for i in (0, 1) for k, v in prior.items()},
    )

    with caplog.at_level("WARNING"):
        out = ap_mod.AperturePhotometry(
            cat_path, "123.456", [str(tmp_path)], str(tmp_path / "ebv"),
            str(bundle), tmp_path / "ap.parquet", bands=("r", "z", "z2"), n_workers=1,
        ).process()

    expected_msg = "no clean PSF stars" if reason == "no_stars" else "no clear sky"
    assert any(
        "band z" in r.getMessage() and expected_msg in r.getMessage()
        for r in caplog.records
    )

    for t in TYPES:
        u = t.upper()
        # Coadd-only rows have NaN z flux and error; joint HSC-z row 1 keeps its own.
        assert np.all(np.isnan(out[f"FLUX_AP_z_{u}"][[0, 2, 3, 4]]))
        assert np.all(np.isnan(out[f"FLUXERR_AP_z_{u}"][[0, 2, 3, 4]]))
        assert np.isfinite(out[f"FLUX_AP_z_{u}"][1])
        assert np.isfinite(out[f"FLUXERR_AP_z_{u}"][1])
        # Remaining bands and photo-z succeed for every row.
        assert np.all(np.isfinite(out[f"FLUX_AP_r_{u}"]))
        assert np.all(np.isfinite(out[f"FLUX_AP_z2_{u}"]))
        assert np.all(np.isfinite(out[f"Z_PHOT_{u}"]))

    # An unrelated ValueError outside nearest_star_psfs still stops the tile.
    if reason == "no_empty_sky":
        monkeypatch.setattr(
            ap_mod, "sky_level", lambda *a, **k: (_ for _ in ()).throw(ValueError("boom"))
        )
        with pytest.raises(ValueError, match="boom"):
            ap_mod.AperturePhotometry(
                cat_path, "123.456", [str(tmp_path)], str(tmp_path / "ebv"),
                str(bundle), tmp_path / "ap2.parquet", bands=("r", "z", "z2"), n_workers=1,
            ).process()


def test_neighbor_subtraction_is_exact_and_shear_equivariant_for_point_sources():
    """Subtracting PSF-fitted neighbors removes a 3x brighter close neighbor
    across every metacalibration shear and leaves isolated rows untouched."""
    nbr_rad_px = 3.5 / PIXEL
    xy0 = np.array([0.25, -0.18])
    sep_px = np.array([1.4 / PIXEL, 0.3 / PIXEL])
    iso_px = np.array([6.0 / PIXEL, -5.0 / PIXEL])
    f_target, f_nbr, f_iso = 100.0, 300.0, 80.0

    for band in ("g", "i"):
        p_band = psf("r" if band == "g" else "i")
        stamp = p_band.drawImage(nx=41, ny=41, scale=PIXEL, dtype=float).array
        psf_k = apertures.psf_transforms(stamp[None])

        def draw_scene(offsets, fluxes):
            img = np.zeros((SIDE, SIDE), dtype=float)
            for off, flx in zip(offsets, fluxes):
                img += (
                    galsim.Convolve(galsim.DeltaFunction(flux=flx), p_band)
                    .drawImage(nx=SIDE, ny=SIDE, scale=PIXEL, offset=tuple(off), dtype=float)
                    .array
                )
            return img

        offs_unsheared = [xy0, xy0 + sep_px, xy0 + iso_px]
        img_here = draw_scene(offs_unsheared, [f_target, f_nbr, f_iso])
        img_target_alone = draw_scene([xy0], [f_target])
        img_nbr_alone = draw_scene([xy0 + sep_px], [f_nbr])
        ivar = np.ones_like(img_here)
        x_here = (SIDE - 1) / 2 + np.array([o[0] for o in offs_unsheared])
        y_here = (SIDE - 1) / 2 + np.array([o[1] for o in offs_unsheared])
        cell = np.zeros(3, dtype=int)

        for matrix in shear_matrices():
            wk_here = apertures.weight_transforms(
                psf_k, SIGMA**2 * np.linalg.inv(matrix.T @ matrix)
            )
            f_alone_t = apertures.aperture_fluxes(
                img_target_alone, ivar, x_here[:1], y_here[:1], cell[:1], psf_k, wk_here
            )[0][0]
            f_alone_n = apertures.aperture_fluxes(
                img_nbr_alone, ivar, x_here[1:2], y_here[1:2], cell[:1], psf_k, wk_here
            )[0][0]
            f_plain, v_plain, _ = apertures.aperture_fluxes(
                img_here, ivar, x_here, y_here, cell, psf_k, wk_here
            )
            f_sub, v_sub, _ = apertures.aperture_fluxes(
                img_here, ivar, x_here, y_here, cell, psf_k, wk_here,
                neighbor_radius=nbr_rad_px, shear=matrix,
            )
            # Isolated row is bit-for-bit identical to plain.
            assert f_sub[2] == f_plain[2]
            assert v_sub[2] == v_plain[2]
            # Target recovers isolated flux (while plain is strongly biased high).
            assert f_plain[0] > f_alone_t * 1.15
            assert f_sub[0] == pytest.approx(f_alone_t, rel=2e-3)
            assert f_sub[1] == pytest.approx(f_alone_n, rel=2e-3)

            # Compare against explicitly sheared sky with circular aperture.
            offs_sh = [matrix @ o for o in offs_unsheared]
            img_sh = draw_scene(offs_sh, [f_target, f_nbr, f_iso])
            x_sh = (SIDE - 1) / 2 + np.array([o[0] for o in offs_sh])
            y_sh = (SIDE - 1) / 2 + np.array([o[1] for o in offs_sh])
            wk_sh = apertures.weight_transforms(psf_k, SIGMA**2 * np.eye(2))
            f_sh, _, _ = apertures.aperture_fluxes(
                img_sh, ivar, x_sh, y_sh, cell, psf_k, wk_sh,
                neighbor_radius=nbr_rad_px, shear=np.eye(2),
            )
            np.testing.assert_allclose(f_sub, f_sh, rtol=1e-5)


def test_neighbor_subtraction_variance_and_collinear_guard():
    """Deblended variance matches Monte Carlo noise scatter and handles
    duplicate/collinear neighbor coordinates without blowing up."""
    p_i = psf("i")
    stamp = p_i.drawImage(nx=41, ny=41, scale=PIXEL, dtype=float).array
    psf_k = apertures.psf_transforms(stamp[None])
    weight_k = apertures.weight_transforms(psf_k, SIGMA**2 * np.eye(2))
    nbr_rad_px = 3.5 / PIXEL

    rng = np.random.default_rng(7)
    side, sigma_noise = 1200, 1.5
    noise = rng.normal(0.0, sigma_noise, (side, side))
    ivar = np.full_like(noise, sigma_noise**-2)
    # 484 well-separated close pairs (1.4" apart inside each pair, >8.9" between pairs)
    gx, gy = np.meshgrid(np.arange(80, 1120, 48), np.arange(80, 1120, 48))
    gx, gy = gx.ravel().astype(float), gy.ravel().astype(float)
    n_pairs = len(gx)
    x0 = gx + rng.uniform(-0.5, 0.5, n_pairs)
    y0 = gy + rng.uniform(-0.5, 0.5, n_pairs)
    x = np.concatenate([x0, x0 + 1.4 / PIXEL])
    y = np.concatenate([y0, y0])
    f, v, _ = apertures.aperture_fluxes(
        noise, ivar, x, y, np.zeros(len(x), int), psf_k, weight_k,
        neighbor_radius=nbr_rad_px, shear=np.eye(2),
    )
    assert np.all(v > 0)
    assert np.std(f[:n_pairs] / np.sqrt(v[:n_pairs])) == pytest.approx(1.0, abs=0.08)

    # Coincident duplicate neighbor is dropped by MAX_NEIGHBOR_CORR cleanly.
    f_dup, v_dup, _ = apertures.aperture_fluxes(
        noise, ivar, np.array([200.0, 200.0]), np.array([200.0, 200.0]),
        np.zeros(2, int), psf_k, weight_k,
        neighbor_radius=nbr_rad_px, shear=np.eye(2),
    )
    f_one, v_one, _ = apertures.aperture_fluxes(
        noise, ivar, np.array([200.0]), np.array([200.0]),
        np.zeros(1, int), psf_k, weight_k,
    )
    assert f_dup[0] == f_one[0] and v_dup[0] == v_one[0]
