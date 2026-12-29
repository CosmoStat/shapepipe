"""Tests of the single-exposure shape-fit sky map (``detection.exposure_sky``)."""

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from shapepipe.modules.detection_package import detection as det_pkg
from shapepipe.modules.tractor_package import tile
from shapepipe.modules.tractor_package.constants import PIX_SCALE

GAUSS = np.exp(
    -0.5 * np.add.outer(np.arange(-3, 4) ** 2, np.arange(-3, 4) ** 2) / 1.3**2
)


def _header(shape=(1024, 1024)):
    h, w = shape
    hdr = fits.Header()
    hdr.update(
        CTYPE1="RA---TAN",
        CTYPE2="DEC--TAN",
        CRVAL1=180.0,
        CRVAL2=40.0,
        CRPIX1=w / 2.0,
        CRPIX2=h / 2.0,
        CD1_1=-PIX_SCALE / 3600.0,
        CD2_2=PIX_SCALE / 3600.0,
        CD1_2=0.0,
        CD2_1=0.0,
        GAIN=1.6,
        SATURATE=60000.0,
        PHOTZP=30.0,
    )
    return hdr


def _empty_cols():
    e = np.empty(0, dtype=np.float64)
    return {"X_IMAGE": e, "Y_IMAGE": e, "MAG_AUTO": e, "FLUX_RADIUS": e}


def test_pure_gaussian_and_poisson_noise_unbiased():
    """Clipped-mean exposure sky has negligible bias on both Gaussian and Poisson sky."""
    rng = np.random.default_rng(7)
    shape = (1024, 1024)
    sky_adu = 300.0
    gain = 1.6
    # ~30 nJy/arcsec^2 per ADU at typical MegaCam ZP=30, pixel scale 0.1857"
    wt = np.ones(shape, dtype=np.float32)
    fl = np.zeros(shape, dtype=np.int32)
    hdr = _header(shape)

    g_img = (sky_adu + rng.normal(0.0, np.sqrt(sky_adu / gain), shape)).astype(np.float32)
    p_img = (rng.poisson(sky_adu * gain, shape) / gain).astype(np.float32)

    cols_g, _, _, _, faint_g = det_pkg.detect_exposure(
        g_img, wt, hdr, GAUSS, nsigma=4.0, minarea=5, mesh=64, mesh_filter=3, flags=fl
    )
    sky_g = det_pkg.exposure_sky(g_img, wt, fl, hdr, cols_g, faint_xy=faint_g)
    assert abs(float(np.mean(g_img - sky_g))) < 0.06  # < 0.005 sigma

    cols_p, _, _, _, faint_p = det_pkg.detect_exposure(
        p_img, wt, hdr, GAUSS, nsigma=4.0, minarea=5, mesh=64, mesh_filter=3, flags=fl
    )
    sky_p = det_pkg.exposure_sky(p_img, wt, fl, hdr, cols_p, faint_xy=faint_p)
    assert abs(float(np.mean(p_img - sky_p))) < 0.08  # < 0.006 sigma


def test_bright_star_on_and_off_ccd_flattened(tmp_path):
    """Bright-star halos and moats are flattened for both on-CCD and off-CCD stars."""
    rng = np.random.default_rng(19)
    h, w = 1024, 1024
    yy, xx = np.mgrid[:h, :w]
    hdr = _header((h, w))
    wcs = WCS(hdr)

    # Star 1 on CCD at (600, 600); Star 2 across a CCD gap at (-40, 400) (~7.4" off left edge)
    sx = np.array([600.0, -40.0])
    sy = np.array([600.0, 400.0])
    sg = np.array([14.5, 13.5])
    sra, sdec = wcs.all_pix2world(sx, sy, 0)
    gaia_npz = tmp_path / "gaia.npz"
    np.savez(gaia_npz, ra=sra, dec=sdec, phot_g_mean_mag=sg)

    base_sky = 250.0 + 0.01 * (xx - w / 2.0) - 0.008 * (yy - h / 2.0)
    noise = rng.normal(0.0, 2.0, size=(h, w))
    star_bg = np.zeros((h, w), dtype=np.float64)
    for x0, y0 in zip(sx, sy):
        rr_arc = np.hypot(xx - x0, yy - y0) * PIX_SCALE
        star_bg += np.where(rr_arc > 1.0, 60000.0 / (rr_arc**3 + 8.0), 8000.0)
        star_bg += -10.0 * np.exp(-0.5 * ((rr_arc - 35.0) / 10.0) ** 2)

    img = (base_sky + noise + star_bg).astype(np.float32)
    wt = np.ones((h, w), dtype=np.float32)
    fl = np.zeros((h, w), dtype=np.int32)

    sky = det_pkg.exposure_sky(
        img, wt, fl, hdr, _empty_cols(), gaia_star_cat=str(gaia_npz)
    )
    res = img - sky - noise

    # On-CCD star: inner halo (10-20") and moat (28-45") flattened
    rr1 = np.hypot(xx - sx[0], yy - sy[0]) * PIX_SCALE
    assert abs(float(np.median(res[(rr1 >= 10.0) & (rr1 < 20.0)]))) < 1.5
    assert abs(float(np.median(res[(rr1 >= 28.0) & (rr1 < 45.0)]))) < 1.5

    # Off-CCD star: halo reaching onto the CCD at 12-25" is also flattened
    rr2 = np.hypot(xx - sx[1], yy - sy[1]) * PIX_SCALE
    assert abs(float(np.median(res[(rr2 >= 12.0) & (rr2 < 25.0)]))) < 2.0


def test_orientation_invariance_under_90deg_rotation():
    """Masking uses circular disks only: rotating an elliptical-galaxy field by 90 deg
    rotates the sky map identically (zero e1 orientation bias)."""
    rng = np.random.default_rng(31)
    n = 600
    yy, xx = np.mgrid[:n, :n]
    img = (200.0 + rng.normal(0.0, 2.0, (n, n))).astype(np.float32)
    # Place strongly elliptical (e1 > 0) galaxies on a grid
    for y0 in range(100, n - 50, 120):
        for x0 in range(100, n - 50, 120):
            img += (400.0 * np.exp(-0.5 * (((xx - x0) / 5.0) ** 2 + ((yy - y0) / 2.0) ** 2))).astype(np.float32)

    wt = np.ones((n, n), dtype=np.float32)
    fl = np.zeros((n, n), dtype=np.int32)
    hdr = _header((n, n))

    cols1, _, _, _, faint1 = det_pkg.detect_exposure(
        img, wt, hdr, GAUSS, nsigma=4.0, minarea=5, mesh=64, mesh_filter=3, flags=fl
    )
    sky1 = det_pkg.exposure_sky(img, wt, fl, hdr, cols1, faint_xy=faint1)

    img_r = np.rot90(img)
    cols2, _, _, _, faint2 = det_pkg.detect_exposure(
        img_r, wt, hdr, GAUSS, nsigma=4.0, minarea=5, mesh=64, mesh_filter=3, flags=fl
    )
    sky2 = det_pkg.exposure_sky(img_r, wt, fl, hdr, cols2, faint_xy=faint2)

    assert abs(float(np.mean(sky1) - np.mean(sky2))) < 0.02


def test_detect_exposure_matches_detect_image_bit_for_bit():
    """detect_exposure leaves the search catalogue, labels, level and noise identical."""
    rng = np.random.default_rng(99)
    shape = (512, 512)
    img = (300.0 + rng.normal(0.0, 5.0, shape)).astype(np.float32)
    yy, xx = np.mgrid[:512, :512]
    img += (500.0 * np.exp(-0.5 * ((xx - 250) ** 2 + (yy - 250) ** 2) / 4.0)).astype(np.float32)
    wt = np.ones(shape, dtype=np.float32)
    fl = np.zeros(shape, dtype=np.int32)
    hdr = _header(shape)

    c1, l1, b1, n1 = det_pkg.detect_image(
        img, wt, hdr, GAUSS, nsigma=4.0, minarea=5, mesh=64, mesh_filter=3, flags=fl, stamp=51
    )
    c2, l2, b2, n2, _ = det_pkg.detect_exposure(
        img, wt, hdr, GAUSS, nsigma=4.0, minarea=5, mesh=64, mesh_filter=3, flags=fl, stamp=51
    )
    assert np.array_equal(l1, l2)
    assert np.array_equal(b1, b2)
    assert np.array_equal(n1, n2)
    assert set(c1) == set(c2)
    for k in c1:
        assert np.array_equal(c1[k], c2[k])


def test_star_radial_sky_model_matches_subtract():
    rng = np.random.default_rng(11)
    img = rng.normal(0.0, 2.0, (400, 400)).astype(np.float32)
    good = np.ones((400, 400), dtype=bool)
    sx, sy, sg = np.array([200.0]), np.array([200.0]), np.array([14.5])
    model = tile.star_radial_sky_model(img, good, good, sx, sy, sg)
    sub = tile.subtract_star_radial_sky(img, good, good, sx, sy, sg, inplace=False)
    assert np.array_equal(sub, (img - model).astype(np.float32))


def test_compact_exposure_sky_matches_full_array_bit_for_bit(tmp_path):
    """Compact exposure sky FITS reproduces exposure_sky bit-identically across
    full images, edge cutouts, bright-star halos, single-mesh and empty skies."""
    from shapepipe.modules.ngmix_package import exposures

    rng = np.random.default_rng(43)
    # Non-multiple-of-3 dimensions exercise edge clamping in stride-3 upsampling.
    h, w = 610, 608
    yy, xx = np.mgrid[:h, :w]
    hdr = _header((h, w))
    wcs = WCS(hdr)

    sx = np.array([300.0, -30.0])
    sy = np.array([310.0, 250.0])
    sg = np.array([14.5, 13.8])
    sra, sdec = wcs.all_pix2world(sx, sy, 0)
    gaia_npz = tmp_path / "gaia.npz"
    np.savez(gaia_npz, ra=sra, dec=sdec, phot_g_mean_mag=sg)

    base = 240.0 + 0.02 * (xx - w / 2.0) - 0.015 * (yy - h / 2.0)
    img = (base + rng.normal(0.0, 2.5, (h, w))).astype(np.float32)
    for x0, y0 in zip(sx, sy):
        rr = np.hypot(xx - x0, yy - y0) * PIX_SCALE
        img += np.where(rr > 1.0, 40000.0 / (rr**3 + 8.0), 6000.0).astype(np.float32)
    wt = np.ones((h, w), dtype=np.float32)
    fl = np.zeros((h, w), dtype=np.int32)

    for tag, gaia_cat in (("no_stars", None), ("with_stars", str(gaia_npz))):
        sky, compact = det_pkg.exposure_sky_components(
            img, wt, fl, hdr, _empty_cols(), gaia_star_cat=gaia_cat
        )
        path = tmp_path / f"background-{tag}.fits"
        det_pkg.write_compact_sky(path, hdr, *compact)
        loaded = exposures._image(str(path))
        assert loaded.shape == (h, w)
        assert np.array_equal(np.asarray(loaded), sky)
        assert path.stat().st_size < sky.nbytes // 10
        for row, col, size in (
            (0, 0, 51),
            (h - 1, w - 1, 51),
            (310, 300, 255),
            (17, 595, 101),
            (-5, 200, 51),
        ):
            assert np.array_equal(
                exposures.cut(loaded, row, col, size),
                exposures.cut(sky, row, col, size),
            )

    # All-masked CCD (empty mesh) and small single-mesh CCD both round-trip cleanly.
    for shape, wt_arr in (((120, 120), np.ones((120, 120), np.float32)),
                          ((250, 250), np.zeros((250, 250), np.float32))):
        h_s = _header(shape)
        img_s = np.full(shape, 100.0, dtype=np.float32)
        fl_s = np.zeros(shape, dtype=np.int32)
        sky_s, comp_s = det_pkg.exposure_sky_components(
            img_s, wt_arr, fl_s, h_s, _empty_cols()
        )
        p = tmp_path / f"bg-{shape[0]}-{int(wt_arr[0, 0])}.fits"
        det_pkg.write_compact_sky(p, h_s, *comp_s)
        loaded_s = exposures._image(str(p))
        assert np.array_equal(np.asarray(loaded_s), sky_s)
        assert np.array_equal(
            exposures.cut(loaded_s, 10, 10, 51),
            exposures.cut(sky_s, 10, 10, 51),
        )

