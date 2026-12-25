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
