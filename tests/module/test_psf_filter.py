"""Unit tests for shapepipe.modules.detection_package.psf_filter."""

import math
from pathlib import Path

import galsim
import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage
from scipy.signal import fftconvolve

from shapepipe.modules.detection_package import psf_filter as pf
from shapepipe.modules.detection_package.detection import read_kernel
from shapepipe.modules.psfex_interp_package.psfex_interp import (
    BAD_CHI2,
    BAD_RESERVE,
    NOT_ENOUGH_STARS,
    evaluate_psfex,
)
from shapepipe.modules.psfex_reg_package.psfex_reg import regularize_exposure_psfs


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
    chromatic=False,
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
    hdr["POLNAXIS"] = 3 if chromatic else polnaxis
    if polnaxis >= 2 or chromatic:
        hdr["POLNAME1"] = "XWIN_IMAGE"
        hdr["POLZERO1"] = 1000.0
        hdr["POLSCAL1"] = 1000.0
        hdr["POLNAME2"] = "YWIN_IMAGE"
        hdr["POLZERO2"] = 1000.0
        hdr["POLSCAL2"] = 1000.0
        hdr["POLGRP1"] = 1
        hdr["POLGRP2"] = 1
    if chromatic:
        hdr["POLNAME3"] = "GI_COLOR"
        hdr["POLZERO3"] = 1.0
        hdr["POLSCAL3"] = 1.0
        hdr["POLNGRP"] = 2
        hdr["POLGRP3"] = 2
        hdr["POLDEG1"] = poldeg
        hdr["POLDEG2"] = 1
    elif polnaxis >= 2:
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


def test_evaluate_psfex_gates_star_field_and_regularized_in_place(tmp_path):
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

    # Regularized in place by psfex_reg_runner: evaluate_psfex reads the updated basis.
    p_reg = tmp_path / "star_split_ratio_80-2365220-0.psf"
    p_cat = tmp_path / "psfex_cat-2365220-0.cat"
    _write_psf(p_reg, base, n_acc=40)
    rng = np.random.default_rng(42)
    vc = np.column_stack([rng.uniform(100, 1900, 40), rng.uniform(100, 4500, 40)])
    imhead = fits.BinTableHDU.from_columns(
        [fits.Column(name="Field Header Card", format="80A", array=["SIMPLE  = T"])],
        name="LDAC_IMHEAD",
    )
    objs = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="FLAGS_PSF", format="I", array=np.zeros(40, dtype=np.int16)),
            fits.Column(name="SNR_PSF", format="E", array=np.full(40, 100.0, dtype=np.float32)),
            fits.Column(name="VECTOR_CONTEXT", format="2D", array=vc),
        ],
        name="LDAC_OBJECTS",
    )
    fits.HDUList([fits.PrimaryHDU(), imhead, objs]).writeto(p_cat, overwrite=True)

    before = evaluate_psfex(str(p_reg), np.array([[1500.0, 1500.0]]), star_thresh=22, chi2_thresh=2.0)
    summary = regularize_exposure_psfs(
        [str(p_reg)], [str(p_cat)], lambda_quad=120.0, prior_mode="zero"
    )
    assert summary["n_regularized"] == 1
    after = evaluate_psfex(str(p_reg), np.array([[1500.0, 1500.0]]), star_thresh=22, chi2_thresh=2.0)
    assert fits.getheader(p_reg, 1)["PSFREG_L"] == pytest.approx(120.0)
    assert not np.allclose(before, after)


def test_evaluate_psfex_constant_oversampled_and_chromatic(tmp_path):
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

    # Chromatic model (POLNAXIS=3, groups=(1,1,2), degrees=(1,1) -> 6 terms)
    bc = np.zeros((6, 25, 25))
    bc[0] = _gauss_stamp(25, sigma=1.8, g1=0.02)
    bc[3] = _gauss_stamp(25, sigma=1.8, g1=0.08) - bc[0]
    pc = tmp_path / "chrom.psf"
    _write_psf(pc, bc, poldeg=1, chromatic=True)
    out_c1 = evaluate_psfex(
        str(pc),
        np.array([[1000.0, 1000.0]]),
        star_thresh=22,
        chi2_thresh=2.0,
        default_colour=1.0,
    )
    out_c2 = evaluate_psfex(
        str(pc),
        np.array([[1000.0, 1000.0]]),
        star_thresh=22,
        chi2_thresh=2.0,
        default_colour=2.0,
    )
    assert pf.moments(out_c1[0])[0] == pytest.approx(0.02, abs=2e-3)
    assert pf.moments(out_c2[0])[0] == pytest.approx(0.08, abs=2e-3)
    with pytest.raises(ValueError, match="DEFAULT_COLOUR"):
        evaluate_psfex(
            str(pc),
            np.array([[1000.0, 1000.0]]),
            star_thresh=22,
            chi2_thresh=2.0,
            default_colour=None,
        )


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
    kernel, filtered, mean = pf.tile_filters(image, image + 1, w, ccds)
    assert filtered.shape == image.shape
    assert pf.moments(mean)[:2] == pytest.approx((0.04, 0.06), abs=5e-3)
    g1, g2, _ = pf.moments(kernel)
    assert g1 < 0 and g2 < 0
    with pytest.raises(ValueError, match="no accepted PSF"):
        pf.tile_filters(image, image + 1, w, ccds[1:])


def _moffat_stamp(fwhm, g1, g2):
    psf = galsim.Moffat(beta=3.5, fwhm=fwhm).shear(g1=g1, g2=g2)
    img = psf.drawImage(nx=25, ny=25, scale=1.0).array.astype(float)
    return img / img.sum()


@pytest.mark.parametrize("fwhm, g1, g2", [
    (4.0, 0.0, 0.0), (3.5, 0.04, 0.0), (4.2, -0.05, 0.04), (5.0, 0.03, -0.06),
    (5.5, -0.07, -0.03),
])
def test_counter_kernel_rounds_the_psf_and_keeps_the_noise(fwhm, g1, g2):
    """At full strength the filtered PSF is round, and the noise is that of the
    round filter."""
    psf = _moffat_stamp(fwhm, g1, g2)
    kernel = pf.counter_kernel(psf, strength=1.0)
    assert kernel.shape == (15, 15) and kernel.sum() == pytest.approx(1)
    assert np.hypot(*pf.moments(fftconvolve(psf, kernel))[:2]) < 2e-4
    round_filter = read_kernel(
        Path(__file__).parents[2] / "workflow/config/cfis/gauss_3.0_7x7.conv"
    )
    round_filter /= round_filter.sum()
    assert np.sum(kernel**2) == pytest.approx(np.sum(round_filter**2), rel=0.05)
    # The default strength leaves 0.4 of what the round filter does.
    left = pf.moments(fftconvolve(psf, pf.counter_kernel(psf)))
    alone = pf.moments(fftconvolve(psf, pf.counter_kernel(psf, strength=0)))
    np.testing.assert_allclose(left[:2], 0.4 * np.array(alone[:2]), atol=3e-3)
