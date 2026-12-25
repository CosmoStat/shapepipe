"""Unit tests for shapepipe.modules.detection_package.psf_filter."""

import math

import galsim
import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage

from shapepipe.modules.detection_package import psf_filter as pf
from shapepipe.modules.psfex_interp_package.psfex_interp import (
    BAD_CHI2,
    BAD_RESERVE,
    NOT_ENOUGH_STARS,
    evaluate_psfex,
)


def _gauss_stamp(size, sigma=1.8, g1=0.0, g2=0.0, sampling=1.0):
    obj = galsim.Gaussian(sigma=sigma).shear(g1=g1, g2=g2)
    img = obj.drawImage(nx=size, ny=size, scale=sampling, method="sb").array
    return (img / img.sum()).astype(np.float64)


def _write_psf(
    path,
    basis,
    *,
    polnaxis=2,
    poldeg=2,
    sampling=1.0,
    n_acc=40,
    chi2=1.0,
    rsv_ok=None,
    star_field=None,
):
    ny, nx = basis.shape[-2:]
    n_terms = basis.shape[0] if basis.ndim == 3 else 1
    arr = basis if basis.ndim == 3 else basis[None, ...]
    col = fits.Column(
        name="PSF_MASK",
        format=f"{arr.size}E",
        dim=f"({nx},{ny},{n_terms})",
        array=arr.astype(np.float32)[None, ...],
    )
    hdu = fits.BinTableHDU.from_columns([col], name="PSF_DATA")
    hdr = hdu.header
    hdr["POLNAXIS"] = polnaxis
    if polnaxis >= 2:
        hdr["POLNAME1"] = "XWIN_IMAGE"
        hdr["POLZERO1"] = 1000.0
        hdr["POLSCAL1"] = 1000.0
        hdr["POLNAME2"] = "YWIN_IMAGE"
        hdr["POLZERO2"] = 1000.0
        hdr["POLSCAL2"] = 1000.0
        hdr["POLGRP1"] = 1
        hdr["POLGRP2"] = 1
        hdr["POLNGRP"] = 1
        hdr["POLDEG1"] = poldeg
    hdr["PSF_SAMP"] = sampling
    hdr["ACCEPTED"] = n_acc
    hdr["CHI2"] = chi2
    if rsv_ok is not None:
        hdr["RSV_OK"] = rsv_ok
    hdus = [fits.PrimaryHDU(), hdu]
    if star_field is not None:
        sf_grid, sf_stamps = star_field
        hdus.append(fits.ImageHDU(sf_grid.astype(np.float32), name="STAR_FIELD"))
        hdus.append(fits.ImageHDU(sf_stamps.astype(np.float32), name="STAR_FIELD_STAMPS"))
    fits.HDUList(hdus).writeto(path, overwrite=True)


def _make_wcs(crval=(180.0, 30.0), scale_arcsec=0.187, rot_deg=0.0, flip_x=False):
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = list(crval)
    w.wcs.crpix = [500.0, 500.0]
    s = scale_arcsec / 3600.0
    th = math.radians(rot_deg)
    c, sn = math.cos(th), math.sin(th)
    sx = -s if flip_x else s
    w.wcs.cd = np.array([[sx * c, -s * sn], [sx * sn, s * c]])
    return w


def test_evaluate_psfex_gates_and_star_field(tmp_path):
    base = np.zeros((6, 25, 25), dtype=np.float64)
    base[0] = _gauss_stamp(25, sigma=1.8, g1=0.05)
    base[2] = 0.02 * _gauss_stamp(25, sigma=2.2, g1=-0.05)
    pos = np.array([[1000.0, 1000.0]])

    p_low = tmp_path / "low_stars.psf"
    _write_psf(p_low, base, n_acc=21)
    assert evaluate_psfex(str(p_low), pos, star_thresh=22, chi2_thresh=2.0) == NOT_ENOUGH_STARS

    p_chi2 = tmp_path / "bad_chi2.psf"
    _write_psf(p_chi2, base, n_acc=40, chi2=2.5)
    assert evaluate_psfex(str(p_chi2), pos, star_thresh=22, chi2_thresh=2.0) == BAD_CHI2

    p_rsv_bad = tmp_path / "rsv_bad.psf"
    _write_psf(p_rsv_bad, base, rsv_ok=False)
    assert (
        evaluate_psfex(
            str(p_rsv_bad), pos, star_thresh=22, chi2_thresh=2.0, reserve_verdict=True
        )
        == BAD_RESERVE
    )
    assert isinstance(
        evaluate_psfex(
            str(p_rsv_bad), pos, star_thresh=22, chi2_thresh=2.0, reserve_verdict=False
        ),
        np.ndarray,
    )

    # STAR_FIELD correction is applied through evaluate_psfex and coadd_psf_grid.
    delta = _gauss_stamp(25, sigma=1.8, g1=-0.05) - base[0]
    sf_grid = np.zeros((2, 3, 4, 4), dtype=np.float64)
    sf_grid[:, 0, :, :] = 1.0
    sf_stamps = np.zeros((3, 25, 25), dtype=np.float64)
    sf_stamps[0] = delta
    p_sf = tmp_path / "star_field.psf"
    _write_psf(p_sf, base, star_field=(sf_grid, sf_stamps))
    st_sf = evaluate_psfex(str(p_sf), pos, star_thresh=22, chi2_thresh=2.0)
    assert pf.moments(st_sf[0])[0] == pytest.approx(-0.05, abs=2e-3)


def test_evaluate_psfex_constant_and_oversampled(tmp_path):
    # Constant model (POLNAXIS=0)
    s0 = _gauss_stamp(25, sigma=1.8, g1=0.06)
    p0 = tmp_path / "const.psf"
    _write_psf(p0, s0[None, ...], polnaxis=0, poldeg=0)
    out0 = evaluate_psfex(
        str(p0), np.array([[500.0, 500.0]]), star_thresh=22, chi2_thresh=2.0
    )
    assert out0.shape == (1, 25, 25)
    g1, g2, sig = pf.moments(out0[0])
    assert g1 == pytest.approx(0.06, abs=2e-3)
    assert g2 == pytest.approx(0.0, abs=2e-3)
    assert sig == pytest.approx(1.8, abs=0.05)

    # Oversampled model (PSF_SAMP=0.7) resamples back to native pixels
    s07 = _gauss_stamp(35, sigma=1.8, g1=-0.04, g2=0.05, sampling=0.7)
    p07 = tmp_path / "over.psf"
    _write_psf(p07, s07[None, ...], polnaxis=0, poldeg=0, sampling=0.7)
    out07 = evaluate_psfex(
        str(p07), np.array([[1000.0, 1000.0]]), star_thresh=22, chi2_thresh=2.0
    )
    g1, g2, sig = pf.moments(out07[0])
    assert g1 == pytest.approx(-0.04, abs=2e-3)
    assert g2 == pytest.approx(0.05, abs=2e-3)
    assert sig == pytest.approx(1.8, abs=0.05)


def test_to_tile_grid_handles_wcs_rotation_and_flip():
    stamp = _gauss_stamp(31, sigma=2.0, g1=0.10, g2=0.0)
    w_tile = _make_wcs(rot_deg=0.0, flip_x=False)
    # CCD rotated 45 deg: CCD +x aligns with tile +45 deg, so g1 -> g2
    w_ccd = _make_wcs(rot_deg=45.0, flip_x=False)
    jt = pf.jacobians_batch(w_tile, [500.0], [500.0])[0]
    jc = pf.jacobians_batch(w_ccd, [500.0], [500.0])[0]
    res = pf.to_tile_grid(stamp, jc, jt, 25)
    assert res.sum() == pytest.approx(1.0)
    g1, g2, _ = pf.moments(res)
    assert g1 == pytest.approx(0.0, abs=3e-3)
    assert g2 == pytest.approx(0.10, abs=3e-3)

    # CCD rotated 180 deg preserves (g1, g2)
    w_rot180 = _make_wcs(rot_deg=180.0, flip_x=False)
    jr = pf.jacobians_batch(w_rot180, [500.0], [500.0])[0]
    res_r = pf.to_tile_grid(stamp, jr, jt, 25)
    g1r, g2r, _ = pf.moments(res_r)
    assert g1r == pytest.approx(0.10, abs=3e-3)
    assert g2r == pytest.approx(0.0, abs=3e-3)

    # Genuine mirror reflection (flip_x=True) preserves g1 and negates g2
    stamp_oblique = _gauss_stamp(31, sigma=2.0, g1=0.06, g2=0.08)
    w_mirror = _make_wcs(rot_deg=0.0, flip_x=True)
    jm = pf.jacobians_batch(w_mirror, [500.0], [500.0])[0]
    res_m = pf.to_tile_grid(stamp_oblique, jm, jt, 25)
    g1m, g2m, _ = pf.moments(res_m)
    assert g1m == pytest.approx(0.06, abs=3e-3)
    assert g2m == pytest.approx(-0.08, abs=3e-3)


def test_psf_filtered_uniform_matches_correlate_and_tracks_local_psf():
    ny, nx = 128, 128
    xs = (np.arange(4) + 0.5) * nx / 4
    ys = (np.arange(4) + 0.5) * ny / 4
    X, Y = [a.ravel() for a in np.meshgrid(xs, ys)]

    # 1. Uniform PSF grid matches scipy.ndimage.correlate to float32 precision
    ker25 = _gauss_stamp(25, sigma=1.9, g1=0.07, g2=-0.04)
    grid_u = dict(
        x=X,
        y=Y,
        psf=np.repeat(ker25[None, ...], len(X), axis=0),
        n_exp=np.full(len(X), 3, dtype=int),
    )
    rng = np.random.default_rng(123)
    img = rng.normal(size=(ny, nx))
    wt = np.ones((ny, nx), dtype=np.float32)
    det = pf.psf_filtered(img, wt, grid_u, size=15)
    assert det.dtype == np.float32
    ker15 = ker25[5:20, 5:20]
    ker15 = ker15 / ker15.sum()
    ref = ndimage.correlate(img, ker15, mode="constant", cval=0.0)
    np.testing.assert_allclose(det, ref, atol=1e-5)

    # 2. Zero-weight pixel is masked before cross-correlation
    img_bad = img.copy()
    wt_bad = wt.copy()
    img_bad[64, 64] = 1e9
    wt_bad[64, 64] = 0.0
    det_masked = pf.psf_filtered(img_bad, wt_bad, grid_u, size=15)
    assert np.isfinite(det_masked).all()
    assert abs(det_masked[64, 64]) < 10.0

    # 3. Spatially varying grid: left side g1=+0.12, right side g1=-0.12
    psfs = np.array(
        [_gauss_stamp(25, sigma=2.0, g1=0.12 if x < nx / 2 else -0.12) for x in X]
    )
    # Also verify an uncovered grid point (n_exp=0) falls back to tile mean cleanly
    n_exp = np.full(len(X), 2, dtype=int)
    psfs[0] = np.nan
    n_exp[0] = 0
    grid_v = dict(x=X, y=Y, psf=psfs, n_exp=n_exp)
    pt = np.zeros((ny, nx), dtype=np.float64)
    pt[64, 16] = 100.0
    pt[64, 112] = 100.0
    det_v = pf.psf_filtered(pt, wt, grid_v, size=15)
    assert np.isfinite(det_v).all()
    g1_left, _, _ = pf.moments(det_v[56:73, 8:25])
    g1_right, _, _ = pf.moments(det_v[56:73, 104:121])
    assert g1_left > 0.08
    assert g1_right < -0.08


def test_grid_averages_accepted_models(tmp_path):
    w = _make_wcs()
    basis = np.zeros((6, 25, 25))
    basis[0] = _gauss_stamp(25, sigma=1.8, g1=0.04, g2=0.06)
    ccds = []
    for k, gate in enumerate(({}, {"n_acc": 5}, {"chi2": 5.0})):
        path = tmp_path / f"{k}.psf"
        _write_psf(path, basis, **gate)
        ccds.append(dict(
            exp=f"236522{k}", ccd=0, wcs=w, shape=(1000, 1000), psf_path=str(path)
        ))
    grid = pf.coadd_psf_grid(w, (1000, 1000), ccds, n_grid=4, size=25)
    assert (grid["n_exp"] == 1).all()
    assert grid["n_ccd_models"] == 1
    image = np.zeros((1000, 1000), np.float32)
    filtered, mean = pf.tile_filtered(image, image + 1, w, ccds)
    assert filtered.shape == image.shape
    assert pf.moments(mean)[:2] == pytest.approx((0.04, 0.06), abs=5e-3)
    with pytest.raises(ValueError, match="no accepted PSF"):
        pf.tile_filtered(image, image + 1, w, ccds[1:])


def _moffat_stamp(size, fwhm=3.6, beta=2.5):
    obj = galsim.Moffat(beta=beta, fwhm=fwhm)
    img = obj.drawImage(nx=size, ny=size, scale=1.0, method="sb").array
    return (img / img.sum()).astype(np.float64)


def test_solve_coadd_exposure_weights_recovers_swarp_weights():
    w_tile = _make_wcs()
    ny, nx = 400, 400
    # Three exposures covering overlapping sub-rectangles with unequal weights
    # that intentionally disagree with 1/FSCALE^2.
    rects = [
        ("exp0", (0, 260, 0, 400), 0.05, 0.50),
        ("exp1", (140, 400, 0, 400), 0.15, 0.80),
        ("exp2", (0, 400, 180, 400), 0.08, 0.40),
    ]
    tile_wt = np.zeros((ny, nx), dtype=np.float32)
    ccds = []
    for exp, (x0, x1, y0, y1), wt, fsc in rects:
        tile_wt[y0:y1, x0:x1] += wt
        w_c = w_tile.deepcopy()
        w_c.wcs.crpix = [w_tile.wcs.crpix[0] - x0, w_tile.wcs.crpix[1] - y0]
        ccds.append(
            dict(
                exp=exp,
                ccd=0,
                wcs=w_c,
                shape=(y1 - y0, x1 - x0),
                psf_path="",
                fscale=fsc,
            )
        )
    # Add 5% cosmic-ray / bad-pixel weight drops to verify median robustness.
    rng = np.random.default_rng(11)
    tile_wt[rng.random((ny, nx)) < 0.05] *= 0.2

    solved, info = pf.solve_coadd_exposure_weights(w_tile, tile_wt, ccds, n_grid=64)
    assert info["rank"] == 3
    assert info["rel_resid"] < 0.01
    for exp, _, wt, _ in rects:
        assert solved[exp] == pytest.approx(wt, rel=0.01)

    # Weightless fallback uses 1 / FSCALE.
    fb, fb_info = pf.solve_coadd_exposure_weights(w_tile, None, ccds)
    assert fb_info["n_regions"] == 0
    assert fb["exp0"] / fb["exp1"] == pytest.approx(0.80 / 0.50, rel=1e-6)


def test_solve_coadd_exposure_weights_excludes_ccd_edges_and_outliers():
    w_tile = _make_wcs()
    ny, nx = 400, 400
    # exp0 covers the whole tile; exp1 covers the left half (x < 200); exp2 covers
    # the bottom half (y < 200). On the strip x in [185, 200) inside exp1's CCD
    # border, exp1 is still present in tile_wt; excluding near_edge points avoids
    # mislabeling that strip as {exp0} or {exp0, exp2}.
    rects = [
        ("exp0", (0, 400, 0, 400), 0.10),
        ("exp1", (0, 200, 0, 400), 0.25),
        ("exp2", (0, 400, 0, 200), 0.07),
    ]
    tile_wt = np.zeros((ny, nx), dtype=np.float32)
    ccds = []
    for exp, (x0, x1, y0, y1), wt in rects:
        tile_wt[y0:y1, x0:x1] += wt
        w_c = w_tile.deepcopy()
        w_c.wcs.crpix = [w_tile.wcs.crpix[0] - x0, w_tile.wcs.crpix[1] - y0]
        ccds.append(
            dict(
                exp=exp,
                ccd=0,
                wcs=w_c,
                shape=(y1 - y0, x1 - x0),
                psf_path="",
                fscale=1.0,
            )
        )
    # Add a 4th exposure that only overlaps exp0 in the top-right corner, with a
    # corrupted weight pocket covering a sub-region to exercise Cauchy IRLS.
    w_c3 = w_tile.deepcopy()
    w_c3.wcs.crpix = [w_tile.wcs.crpix[0] - 260, w_tile.wcs.crpix[1] - 260]
    ccds.append(
        dict(exp="exp3", ccd=0, wcs=w_c3, shape=(140, 140), psf_path="", fscale=1.0)
    )
    tile_wt[260:400, 260:400] += 0.18
    # Corrupt a small corner where exp1+exp2+exp0 overlap (does not match additive sum)
    tile_wt[20:60, 20:60] *= 0.4

    solved, info = pf.solve_coadd_exposure_weights(w_tile, tile_wt, ccds, n_grid=80)
    assert info["rank"] == 4
    assert info["rel_resid"] < 0.01
    for exp, _, wt in rects:
        assert solved[exp] == pytest.approx(wt, rel=0.01)
    assert solved["exp3"] == pytest.approx(0.18, rel=0.01)


def test_coadd_r_psfs_weights_wing_and_medoid(tmp_path):
    from shapepipe.modules.ngmix_package.exposures import WING_SIZE, with_wing

    w_tile = _make_wcs()
    ny, nx = 400, 400
    # Exposure 0: sharp Moffat split into two CCDs with a 20-px vertical gap
    # right down the middle of the tile (x=190..210) so a naive mean/median
    # position of objects straddling the gap would land inside the gap.
    # Exposure 1: broad Moffat covering the whole tile.
    p_sharp = _moffat_stamp(51, fwhm=2.8, beta=2.5)
    p_broad = _moffat_stamp(51, fwhm=5.2, beta=2.5)
    f_sharp = tmp_path / "sharp.psf"
    f_broad = tmp_path / "broad.psf"
    _write_psf(f_sharp, p_sharp[None], polnaxis=0, poldeg=0)
    _write_psf(f_broad, p_broad[None], polnaxis=0, poldeg=0)

    w0_l = w_tile.deepcopy()
    w0_r = w_tile.deepcopy()
    w0_r.wcs.crpix = [w_tile.wcs.crpix[0] - 210.0, w_tile.wcs.crpix[1]]

    tile_wt = np.full((ny, nx), 1.0, dtype=np.float32)  # exp1 weight = 1.0
    tile_wt[:, :190] += 3.0                              # exp0 weight = 3.0
    tile_wt[:, 210:] += 3.0
    ccds = [
        dict(exp="exp0", ccd=0, wcs=w0_l, shape=(ny, 190), psf_path=str(f_sharp), fscale=1.0),
        dict(exp="exp0", ccd=1, wcs=w0_r, shape=(ny, 190), psf_path=str(f_sharp), fscale=1.0),
        dict(exp="exp1", ccd=0, wcs=w_tile, shape=(ny, nx), psf_path=str(f_broad), fscale=1.0),
    ]

    # Symmetric objects on left & right of the gap inside one 1x1 cell, plus
    # objects inside the gap (exp1 only).
    x_pix = np.array([100.0, 300.0, 120.0, 280.0, 200.0, 200.0])
    y_pix = np.array([200.0, 200.0, 200.0, 200.0, 150.0, 250.0])
    res = pf.coadd_r_psfs(
        w_tile, (ny, nx), tile_wt, ccds, x_pix, y_pix, size=41, n_cell=1, wing=True
    )
    assert res is not None
    assert res["n_groups"] == 2  # {exp0, exp1} and {exp1}

    # Exact reference from with_wing(101)
    w_sharp = with_wing(p_sharp[None], None, WING_SIZE)[0]
    w_broad = with_wing(p_broad[None], None, WING_SIZE)[0]
    c = WING_SIZE // 2
    yy, xx = np.mgrid[-20:21, -20:21]
    in41 = np.hypot(xx, yy) < 20.5

    ref_both = 0.75 * w_sharp[c - 20 : c + 21, c - 20 : c + 21] + 0.25 * w_broad[c - 20 : c + 21, c - 20 : c + 21]
    ref_both = np.where(in41, ref_both, 0.0)
    ref_fin_both = float(ref_both.sum())
    ref_both /= ref_fin_both

    ref_gap = np.where(in41, w_broad[c - 20 : c + 21, c - 20 : c + 21], 0.0)
    ref_fin_gap = float(ref_gap.sum())
    ref_gap /= ref_fin_gap

    g_both = res["index"][0]
    g_gap = res["index"][4]
    assert g_both != g_gap
    assert np.all(res["index"][:4] == g_both)
    assert np.all(res["index"][4:] == g_gap)
    np.testing.assert_allclose(res["psf"][g_both], ref_both, atol=2e-4)
    np.testing.assert_allclose(res["psf"][g_gap], ref_gap, atol=2e-4)
    assert res["wing_scale"][g_both] == pytest.approx(1.0 / ref_fin_both, rel=5e-4)
    assert res["wing_scale"][g_gap] == pytest.approx(1.0 / ref_fin_gap, rel=5e-4)
    assert res["wing_scale"][g_gap] > res["wing_scale"][g_both] > 1.005
