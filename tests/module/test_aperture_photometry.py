"""Tests of the apertures laid on a coadd for each metacalibrated image."""

import pickle

from astropy.wcs import WCS
import galsim
import numpy as np
import pytest

from shapepipe.modules.aperture_photometry_package import (
    aperture_photometry,
    apertures,
    measure,
)
from shapepipe.modules.frostz_package.frostz import BANDS as FROSTZ_BANDS
from shapepipe.modules.ngmix_package.batches import TYPES, shear_matrices
from shapepipe.modules.tractor_package import BANDS
from shapepipe.modules.tractor_package.calibration import counts_to_ujy_factor
from shapepipe.modules.tractor_package.tile import (
    PSF_CELLS,
    STAR_PSF_CELLS,
    cell_index,
    nearest_star_psfs,
)
from shapepipe.modules.tractor_package.tractor import save_bands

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
        image, ivar, x, y, cell_index(x, y, image.shape), psf_k,
        apertures.weight_transforms(psf_k, SIGMA**2 * np.eye(2)),
    )
    far = (true > 5) & (np.abs(x - side / 2) > 300)
    apart = np.hypot(x[:, None] - x, y[:, None] - y) + 1e9 * np.eye(400)
    alone = far & (apart.min(axis=1) > 48)
    ratio = flux[alone] / true[alone]
    assert alone.sum() > 40
    assert np.std(ratio) < 0.02 and abs(np.mean(ratio) - 1) < 0.01


def test_rows_are_measured_on_the_prepared_bands(tmp_path):
    """A band that Tractor prepared gives each row its flux, with the PSF and
    the wings saved beside it; one it left out is empty but for the rows whose
    shape was fitted in z too, and the photo-z use the rest."""
    side, width = 400, 2.0
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [side / 2, side / 2]
    wcs.wcs.crval = [180.0, 30.0]
    wcs.wcs.cd = np.array([[-PIXEL / 3600, 0], [0, PIXEL / 3600]])
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    x, y = np.array([[90.3, 200.0, 310.6], [100.0, 290.2, 150.7]])
    true = np.array([400.0, 300.0, 250.0])
    yy, xx = np.mgrid[:side, :side]
    image = sum(
        f / (2 * np.pi * width**2)
        * np.exp(-0.5 * ((xx - a) ** 2 + (yy - b) ** 2) / width**2)
        for a, b, f in zip(x, y, true)
    ).astype("f4")
    stamp = np.exp(-0.5 * np.arange(-20, 21) ** 2 / width**2)
    psf = np.repeat(np.outer(stamp, stamp)[None], PSF_CELLS**2, axis=0)
    save_bands(tmp_path, wcs.to_header(), {
        "z2": (image, np.full_like(image, 400.0), psf, 1.02),
    }, {"z2": STAR_PSF_CELLS})

    ra, dec = wcs.all_pix2world(x, y, 0)
    cat = {"NUMBER": np.arange(1, 4)}
    cat |= {f"EXTINCTION_{band}": np.full(3, 0.1, "f4") for band in BANDS}
    for name in TYPES:
        cat |= {f"NGMIX_{k}_{name.upper()}": np.array(v) for k, v in dict(
            T=[0.3, 0.4, 0.35], G1=[0.0] * 3, G2=[0.0] * 3, FLUX=true,
            SNR=[25.0] * 3, FLAGS=[0] * 3, DETECTED=[1, 1, 0], RA=ra, DEC=dec,
            HSC_Z=[0, 1, 0], SNR_R=[20.0] * 3, FLUX_Z=[0.0, 500.0, 0.0],
            SNR_Z=[0.0, 15.0, 0.0], FLUX_ERR_Z=[30.0] * 3,
            FLUX_AP=true, FLUX_AP_ERR=true / 20, FLUX_AP_Z=[np.nan, 500.0, np.nan],
            FLUX_AP_ERR_Z=[np.nan, 33.0, np.nan],
        ).items()}

    z_grid = np.linspace(0.05, 1.5, 30).astype("f4")
    lam = np.array([0.37, 0.48, 0.64, 0.75, 0.89, 0.87])
    slope = np.linspace(-1.0, 2.0, 6)
    prior = dict(
        lnw=np.zeros(6), pc=np.zeros(2), pd=np.zeros(2),
        pal=np.full(2, np.log(2.0)), pz0=np.full(2, 0.5),
        pzk=np.full(2, 0.1), pdb=np.zeros(2),
    )
    bundle = tmp_path / "bundle.npz"
    np.savez(
        bundle, bands=np.array(FROSTZ_BANDS), prior_mix=0.5, z_grid=z_grid,
        group=np.arange(6) * 2 // 6,
        flux=((lam / 0.64) ** slope[:, None]
              * (1 + 0.1 * z_grid[:, None, None])).astype("f4"),
        b_ln=np.zeros((len(z_grid), 6), "f4"),
        v_dcr=np.full((len(z_grid), 6), 0.005, "f4"),
        err_scale=np.ones(6), err_floor=np.full(6, 0.01),
        **{f"prior{i}_{k}": v for i in (0, 1) for k, v in prior.items()},
    )

    out = measure(cat, tmp_path, bundle)
    expected = true * 1.02 * counts_to_ujy_factor("z2", 0.1)
    for name in map(str.upper, TYPES):
        np.testing.assert_allclose(
            out[f"FLUX_AP_z2_{name}"][:2], expected[:2], rtol=2e-3)
        assert np.isnan(out[f"FLUX_AP_z2_{name}"][2])  # not on this image
        for kind in ("FLUX", "FLUXERR"):
            np.testing.assert_array_equal(
                np.isfinite(out[f"{kind}_AP_z_{name}"]), [False, True, False])
            assert np.isnan(out[f"{kind}_AP_g_{name}"]).all()
        assert np.isfinite(out[f"FLUX_AP_r_{name}"]).all()
        # r alone gives no photo-z
        np.testing.assert_array_equal(
            np.isfinite(out[f"Z_PHOT_{name}"]), [True, True, False])
    threaded = measure(cat, tmp_path, bundle, n_workers=4)
    for key, values in out.items():
        np.testing.assert_array_equal(values, threaded[key])


def subaru_z(tmp_path, monkeypatch, epochs, coadd):
    """Flux and error [uJy] that :func:`measure` gives in Subaru's z on the five
    images, ``(5, n)`` each, from the ``(5, 2, n)`` fluxes and variances of the
    fit's epochs and of the coadd."""
    n = epochs.shape[-1]
    cat = {"NUMBER": np.arange(n)} | {f"EXTINCTION_{b}": np.zeros(n) for b in BANDS}
    for name, (flux, var) in zip(map(str.upper, TYPES), epochs):
        cat |= {
            f"NGMIX_FLUX_AP_{name}": np.full(n, 100.0),
            f"NGMIX_FLUX_AP_ERR_{name}": np.ones(n),
            f"NGMIX_HSC_Z_{name}": np.ones(n, int),
            f"NGMIX_FLUX_AP_Z_{name}": flux,
            f"NGMIX_FLUX_AP_ERR_Z_{name}": np.sqrt(var),
        }

    class Bundle:
        def fit(self, flux, *args, **kwargs):
            return {"Z_PHOT": np.zeros(len(flux))}

    monkeypatch.setattr(aperture_photometry, "load_bundle", lambda path: Bundle())
    monkeypatch.setattr(aperture_photometry, "measure_band", lambda *args: coadd)
    (tmp_path / "bands.pkl").write_bytes(pickle.dumps({"psf": {"z": None}}))
    out = measure(cat, tmp_path, None)
    return (
        np.array([out[f"{kind}_AP_z_{name.upper()}"] for name in TYPES])
        / counts_to_ujy_factor("z", 0.0)
        for kind in ("FLUX", "FLUXERR")
    )


def test_a_fit_without_a_flux_takes_the_coadd_s(tmp_path, monkeypatch):
    """A row whose shape was fitted in z too, on a coadd whose seeing leaves the
    aperture no weight, has the coadd's flux, on each of the five images."""
    epochs = np.stack([np.full((5, 4), 50.0), np.full((5, 4), 4.0)], axis=1)
    coadd = np.stack([np.full((5, 4), 60.0), np.full((5, 4), 9.0)], axis=1)
    epochs[:, :, 1] = np.nan
    epochs[3, :, 2] = np.nan
    flux, err = subaru_z(tmp_path, monkeypatch, epochs, coadd)
    expected = np.full((5, 4), 50.0)
    expected[:, 1] = expected[3, 2] = 60.0
    np.testing.assert_allclose(flux, expected, rtol=1e-6)
    np.testing.assert_allclose(err, np.where(expected == 60, 3.0, 2.0), rtol=1e-6)


@pytest.mark.parametrize("n_both, factor", [(20, 0.98), (19, 1.0)])
def test_the_coadd_comes_onto_the_scale_of_the_fit(tmp_path, monkeypatch, n_both, factor):
    """The rows that the unsheared image measures in both ways at S/N above 30
    give the coadd's scale, the same for the five images; too few give none."""
    flux = np.linspace(100.0, 200.0, 60)
    both, faint, alone = np.split(np.arange(60), [n_both, n_both + 10])
    epochs = np.stack([np.tile(flux * 0.98, (5, 1)), np.full((5, 60), 4.0)], axis=1)
    coadd = np.stack([np.tile(flux, (5, 1)), np.full((5, 60), 9.0)], axis=1)
    epochs[1:, 0] *= 1.01
    epochs[:, 0, faint], epochs[:, 1, faint] = 500.0, 400.0
    epochs[:, :, alone] = np.nan
    out, err = subaru_z(tmp_path, monkeypatch, epochs, coadd)
    np.testing.assert_allclose(out[:, both], epochs[:, 0, both], rtol=1e-6)
    np.testing.assert_allclose(out[:, alone], coadd[:, 0, alone] * factor, rtol=1e-6)
    np.testing.assert_allclose(err[:, alone], 3.0 * factor, rtol=1e-6)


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


def test_sheared_photoz_dispatches_to_gpu_server_and_matches_direct(tmp_path, monkeypatch):
    """With SP_JAX_SERVER set and frostz_backend='auto', measure() dispatches
    op='frostz' through gpu_server._dispatch_request with bit-identical results;
    frostz_backend='cpu' stays local."""
    from shapepipe.modules.jax_psf_package import gpu_server

    side, width = 200, 2.0
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [side / 2, side / 2]
    wcs.wcs.crval = [180.0, 30.0]
    wcs.wcs.cd = np.array([[-PIXEL / 3600, 0], [0, PIXEL / 3600]])
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    x, y = np.array([[70.3, 130.0], [80.0, 120.2]])
    true = np.array([400.0, 300.0])
    yy, xx = np.mgrid[:side, :side]
    image = sum(
        f / (2 * np.pi * width**2)
        * np.exp(-0.5 * ((xx - a) ** 2 + (yy - b) ** 2) / width**2)
        for a, b, f in zip(x, y, true)
    ).astype("f4")
    stamp = np.exp(-0.5 * np.arange(-20, 21) ** 2 / width**2)
    psf_arr = np.repeat(np.outer(stamp, stamp)[None], PSF_CELLS**2, axis=0)
    save_bands(tmp_path, wcs.to_header(), {
        "z2": (image, np.full_like(image, 400.0), psf_arr, 1.02),
    }, {"z2": STAR_PSF_CELLS})

    ra, dec = wcs.all_pix2world(x, y, 0)
    cat = {"NUMBER": np.arange(1, 3)}
    cat |= {f"EXTINCTION_{band}": np.full(2, 0.1, "f4") for band in BANDS}
    for name in TYPES:
        cat |= {f"NGMIX_{k}_{name.upper()}": np.array(v) for k, v in dict(
            DETECTED=[1, 1], RA=ra, DEC=dec,
            FLUX_AP=true, FLUX_AP_ERR=true / 20,
        ).items()}

    z_grid = np.linspace(0.05, 1.5, 30).astype("f4")
    lam = np.array([0.37, 0.48, 0.64, 0.75, 0.89, 0.87])
    slope = np.linspace(-1.0, 2.0, 6)
    prior = dict(
        lnw=np.zeros(6), pc=np.zeros(2), pd=np.zeros(2),
        pal=np.full(2, np.log(2.0)), pz0=np.full(2, 0.5),
        pzk=np.full(2, 0.1), pdb=np.zeros(2),
    )
    bundle = tmp_path / "bundle.npz"
    np.savez(
        bundle, bands=np.array(FROSTZ_BANDS), prior_mix=0.5, z_grid=z_grid,
        group=np.arange(6) * 2 // 6,
        flux=((lam / 0.64) ** slope[:, None]
              * (1 + 0.1 * z_grid[:, None, None])).astype("f4"),
        b_ln=np.zeros((len(z_grid), 6), "f4"),
        v_dcr=np.full((len(z_grid), 6), 0.005, "f4"),
        err_scale=np.ones(6), err_floor=np.full(6, 0.01),
        **{f"prior{i}_{k}": v for i in (0, 1) for k, v in prior.items()},
    )

    monkeypatch.delenv("SP_JAX_SERVER", raising=False)
    ref_auto = measure(cat, tmp_path, bundle, frostz_backend="auto")
    ref_cpu = measure(cat, tmp_path, bundle, frostz_backend="cpu")

    calls = []

    def fake_submit(sock, payload):
        calls.append((sock, payload["op"], payload["backend"]))
        return gpu_server._dispatch_request(payload)

    monkeypatch.setenv("SP_JAX_SERVER", "/dev/shm/fake.sock")
    monkeypatch.setattr(gpu_server, "submit_to_server", fake_submit)

    via_srv = measure(cat, tmp_path, bundle, frostz_backend="auto")
    assert calls == [("/dev/shm/fake.sock", "frostz", "auto")]
    for name in map(str.upper, TYPES):
        np.testing.assert_allclose(via_srv[f"Z_PHOT_{name}"], ref_auto[f"Z_PHOT_{name}"], atol=1e-6)

    calls.clear()
    cpu_only = measure(cat, tmp_path, bundle, frostz_backend="cpu")
    assert calls == []
    for name in map(str.upper, TYPES):
        np.testing.assert_array_equal(cpu_only[f"Z_PHOT_{name}"], ref_cpu[f"Z_PHOT_{name}"])
