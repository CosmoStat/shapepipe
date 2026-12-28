"""Tests of per-star radial halo and sky-moat subtraction in tile calibration."""

import numpy as np

from shapepipe.modules.tractor_package import tile
from shapepipe.modules.tractor_package.constants import PIX_SCALE


def test_subtract_star_radial_sky_flattens_halo_moat_and_preserves_core_and_galaxies():
    rng = np.random.default_rng(42)
    h, w = 1200, 1200
    yy, xx = np.mgrid[:h, :w]

    # Background noise + strong linear sky gradient (must not become fake rings)
    grad = 0.02 * (xx - w / 2.0) - 0.015 * (yy - h / 2.0)
    noise = rng.normal(0.0, 2.0, size=(h, w)).astype(np.float32)

    # Inject a G=14.5 star at (600, 600) with a bright r^-3 halo and a 25-60" negative moat
    sx, sy, sg = np.array([600.0]), np.array([600.0]), np.array([14.5])
    rr_arc = np.hypot(xx - sx[0], yy - sy[0]) * PIX_SCALE
    halo = np.where(rr_arc > 1.0, 80000.0 / (rr_arc ** 3 + 8.0), 10000.0)
    moat = -12.0 * np.exp(-0.5 * ((rr_arc - 38.0) / 12.0) ** 2)
    star_bg = (halo + moat).astype(np.float32)

    # Inject a compact galaxy at 16" from the star and another far away
    gx = np.array([600.0 + 16.0 / PIX_SCALE, 200.0])
    gy = np.array([600.0, 200.0])
    gal_img = np.zeros((h, w), dtype=np.float32)
    for x0, y0 in zip(gx, gy):
        gal_img += (500.0 * np.exp(-0.5 * ((xx - x0) ** 2 + (yy - y0) ** 2) / 3.0 ** 2)).astype(np.float32)

    img = (grad + noise + star_bg + gal_img).astype(np.float32)
    good = np.ones((h, w), dtype=bool)
    clear_gal = tile.clear_of_galaxies(
        (h, w),
        np.concatenate([sx, gx]),
        np.concatenate([sy, gy]),
        np.array([14.5, 20.5, 20.5]),
        np.array([4.0, 3.0, 3.0]),
        sx,
        sy,
    )

    cured = tile.subtract_star_radial_sky(img, good, clear_gal, sx, sy, sg, stride=3, inplace=False)
    res = cured - (grad + noise + gal_img)

    # 1. Tractor 41x41 PSF stamp (r <= 3.81") is exact 0.0 unchanged
    in_psf = rr_arc <= 3.81
    assert np.all(cured[in_psf] == img[in_psf])

    # 2. Inner halo (10-20") and outer moat (30-60") are flattened to < 1.5 counts
    m_inner = (rr_arc >= 10.0) & (rr_arc < 20.0) & clear_gal
    m_moat = (rr_arc >= 30.0) & (rr_arc < 60.0) & clear_gal
    assert abs(float(np.median(res[m_inner]))) < 1.5
    assert abs(float(np.median(res[m_moat]))) < 1.5

    # 3. Far from the star (r > 85"), pixels are exact 0.0 unchanged despite sky gradient
    far = rr_arc > 85.0
    assert np.all(cured[far] == img[far])

    # 4. Bright galaxy far from star is bit-for-bit unchanged, and near star recovers true flux
    for k, (x0, y0) in enumerate(zip(gx, gy)):
        ap = ((xx - x0) ** 2 + (yy - y0) ** 2) <= 9.0 ** 2
        if k == 1:
            assert np.all(cured[ap] == img[ap])
        else:
            true_f = float(gal_img[ap].sum())
            got_f = float((cured - grad - noise)[ap].sum())
            assert abs(got_f - true_f) / true_f < 0.01


def test_the_sky_around_a_star_does_not_hang_on_which_pixels_are_masked():
    """The halo's noise is that of all pixels of its rings: masking one pixel in 10,000
    hardly moves it, and where a star has no halo the model stays far below the noise."""
    rng = np.random.default_rng(3)
    shape = (1800, 1800)
    img = rng.normal(0.0, 1.0, shape).astype(np.float32)
    every = np.ones(shape, dtype=bool)
    star = np.array([900.0]), np.array([900.0]), np.array([13.0])

    model = tile.star_radial_sky_model(img, every, every, *star)
    fewer = rng.random(shape) > 1e-4
    moved = tile.star_radial_sky_model(img, fewer, every, *star) - model

    rr_arc = np.hypot(*(np.mgrid[:1800, :1800] - 900.0)) * PIX_SCALE
    wide = (rr_arc > 30.0) & (rr_arc < 130.0)
    assert np.std(model[wide]) < 0.005
    assert np.std(moved[wide & fewer]) < 0.001


def test_subtract_star_radial_sky_noop_without_bright_stars():
    img = np.arange(100, dtype=np.float32).reshape(10, 10)
    good = np.ones((10, 10), dtype=bool)
    out = tile.subtract_star_radial_sky(
        img, good, good, np.array([5.0]), np.array([5.0]), np.array([19.5])
    )
    assert np.array_equal(out, img)
