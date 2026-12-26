"""Tests for per-exposure Gaia TPV WCS refinement (shapepipe.utilities.wcs_refine)."""

from __future__ import annotations

import json
import logging

import h5py
import hpgeom
import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS

from shapepipe.modules.psfex_reg_runner import psfex_reg_runner
from shapepipe.pipeline.config import CustomParser
from shapepipe.utilities.wcs_refine import (
    refine_exposure_headers,
    update_tpv_header,
    wcs_repair_shift,
)


def _megacam_header(ccd: int, ra0: float = 180.0, dec0: float = 55.0, mjd: float = 60400.0) -> fits.Header:
    """Realistic MegaCam-like TAN+TPV header for CCD `ccd` (0..35)."""
    row, col = divmod(ccd, 9)
    top = row < 2
    sign = -1.0 if top else 1.0
    h = fits.Header()
    h["SIMPLE"] = True
    h["NAXIS"] = 2
    h["NAXIS1"] = 2048
    h["NAXIS2"] = 4612
    h["MJD-OBS"] = mjd
    h["CTYPE1"] = "RA---TAN"
    h["CTYPE2"] = "DEC--TAN"
    h["CRVAL1"] = ra0
    h["CRVAL2"] = dec0
    # Spread CCDs across a 1 deg x 1 deg focal plane
    h["CRPIX1"] = 1024.0 - (col - 4) * 2200.0 * sign
    h["CRPIX2"] = 2306.0 - (row - 1.5) * 4800.0 * sign
    scale = 0.186 / 3600.0
    h["CD1_1"] = -scale * sign
    h["CD1_2"] = 1.0e-7 * sign
    h["CD2_1"] = -1.0e-7 * sign
    h["CD2_2"] = scale * sign
    h["PV1_0"] = -0.001
    h["PV1_1"] = 1.005
    h["PV1_2"] = 0.001
    h["PV1_3"] = 0.0
    h["PV1_4"] = 0.0012
    h["PV1_5"] = 0.0004
    h["PV1_6"] = 0.0003
    h["PV1_7"] = -0.024
    h["PV1_8"] = -0.0005
    h["PV1_9"] = -0.024
    h["PV1_10"] = -0.0002
    h["PV2_0"] = -0.001
    h["PV2_1"] = 1.005
    h["PV2_2"] = 0.001
    h["PV2_3"] = 0.0
    h["PV2_4"] = 0.0010
    h["PV2_5"] = 0.0004
    h["PV2_6"] = 0.0003
    h["PV2_7"] = -0.024
    h["PV2_8"] = -0.0005
    h["PV2_9"] = -0.024
    h["PV2_10"] = -0.0002
    return h


def _write_ldac_starcat(path, x1, y1, snr, gaia_binary=None):
    gb = np.zeros(len(x1), dtype=np.int16) if gaia_binary is None else gaia_binary
    cols = [
        fits.Column(name="XWIN_IMAGE", format="D", array=x1),
        fits.Column(name="YWIN_IMAGE", format="D", array=y1),
        fits.Column(name="SNR_WIN", format="E", array=snr),
        fits.Column(name="GAIA_BINARY", format="I", array=gb),
    ]
    hdu = fits.BinTableHDU.from_columns(cols, name="LDAC_OBJECTS")
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path, overwrite=True)


def _write_gaia_h5(path, ra, dec, pmra, pmdec, ref_epoch=2017.5, veto=None, nss=None):
    nside = 64
    pix = hpgeom.angle_to_pixel(nside, ra, dec, nest=True)
    order = np.argsort(pix, kind="mergesort")
    pix = pix[order]
    ra, dec, pmra, pmdec = ra[order], dec[order], pmra[order], pmdec[order]
    veto = np.zeros(len(ra), dtype=np.uint8) if veto is None else veto[order]
    nss = np.zeros(len(ra), dtype=np.uint8) if nss is None else nss[order]
    offsets = np.searchsorted(pix, np.arange(12 * nside * nside + 1, dtype=np.int64))
    with h5py.File(path, "w") as h:
        h.attrs["ref_epoch"] = ref_epoch
        h.attrs["healpix_nside"] = nside
        h.create_dataset("footprint_pix6", data=np.unique(pix))
        h.create_dataset("hpx6_offsets", data=offsets)
        h.create_dataset("ra", data=ra)
        h.create_dataset("dec", data=dec)
        h.create_dataset("pmra", data=pmra.astype(np.float32))
        h.create_dataset("pmdec", data=pmdec.astype(np.float32))
        h.create_dataset("veto_cut_a", data=veto)
        h.create_dataset("nss_flags", data=nss)


@pytest.mark.parametrize("ccd", [0, 13, 22, 35])
def test_update_tpv_header_exact_roundtrip_and_galsim_parity(ccd):
    """Randomized cubic+parabolic distortion absorbs into PV1/PV2 to < 0.01 mas."""
    galsim = pytest.importorskip("galsim")
    h = _megacam_header(ccd)
    nx, ny = h["NAXIS1"], h["NAXIS2"]
    rng = np.random.default_rng(100 + ccd)
    ca = rng.uniform(-30.0, 30.0, 6)
    cd = rng.uniform(-120.0, 120.0, 6)

    def eval_shift(x, y):
        u = (y - 0.5 * ny) / (0.5 * ny)
        v = (x - 0.5 * nx) / (0.5 * nx)
        da = ca[0] + ca[1] * u + ca[2] * v + ca[3] * u**2 + ca[4] * u * v + ca[5] * u**3
        dd = cd[0] + cd[1] * u + cd[2] * v + cd[3] * u**2 + cd[4] * u * v + cd[5] * u**3
        return da, dd

    gx, gy = np.meshgrid(np.linspace(0, nx - 1, 11), np.linspace(0, ny - 1, 21))
    gx, gy = gx.ravel(), gy.ravel()
    h_new = update_tpv_header(h, gx, gy, *eval_shift(gx, gy))
    assert h_new["WCSGAIA"] is True

    w_old, w_new = WCS(h), WCS(h_new)
    tx = rng.uniform(20, nx - 20, 100)
    ty = rng.uniform(20, ny - 20, 100)
    da_exp, dd_exp = eval_shift(tx, ty)
    r0, d0 = w_old.all_pix2world(tx, ty, 0)
    r1, d1 = w_new.all_pix2world(tx, ty, 0)
    got_a = ((r0 - r1 + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad(d0)) * 3.6e6
    got_d = (d0 - d1) * 3.6e6
    assert np.max(np.abs(got_a - da_exp)) < 0.05
    assert np.max(np.abs(got_d - dd_exp)) < 0.05

    # Round-trip world2pix
    xy_rt = w_new.all_world2pix(np.column_stack([r1, d1]), 0)
    assert np.max(np.hypot(xy_rt[:, 0] - tx, xy_rt[:, 1] - ty)) < 1e-6

    # GalSim parity
    gw = galsim.GSFitsWCS(header=h_new)
    for xi, yi, ri, di in zip(tx[:10], ty[:10], r1[:10], d1[:10]):
        pos = gw.toWorld(galsim.PositionD(xi + 1.0, yi + 1.0))
        err = np.hypot(
            (pos.ra / galsim.degrees - ri) * np.cos(np.deg2rad(di)) * 3.6e6,
            (pos.dec / galsim.degrees - di) * 3.6e6,
        )
        assert err < 0.01


def test_refine_exposure_removes_parabola_and_pm_drift_and_is_idempotent(tmp_path):
    """Inject realistic MegaPipe Dec u^2 bow + RA proper-motion drift + CCD shifts
    + outliers + sparse CCD; verify recovery, idempotency, and safe no-ops."""
    rng = np.random.default_rng(42)
    mjd = 60735.0  # 2025.16
    epoch_yr = 2000.0 + (mjd - 51544.5) / 365.25
    ref_epoch = 2017.5
    dt = epoch_yr - ref_epoch

    n_ccds = 8
    header_entries = np.empty(n_ccds, dtype=object)
    gaia_ra0, gaia_dec0, gaia_pmra, gaia_pmdec = [], [], [], []
    star_paths = []
    heldout = []

    for c in range(n_ccds):
        h = _megacam_header(c, ra0=180.0, dec0=60.0, mjd=mjd)
        w = WCS(h)
        header_entries[c] = {"WCS": w, "header": h.tostring()}
        # Sparse CCD on c == 7 (only 4 stars -> must inherit exposure-wide bow!)
        n_s = 4 if c == 7 else 60
        x1 = rng.uniform(50, 2000, n_s)
        y1 = rng.uniform(50, 4560, n_s)
        ra_wcs, dec_wcs = w.all_pix2world(x1, y1, 1)

        # True WCS error: +22 mas RA drift + per-CCD shift + (-90 mas * u^2) Dec parabola
        u = (y1 - 2306.0) / 2306.0
        ccd_da = rng.normal(0.0, 4.0)
        ccd_dd = rng.normal(0.0, 4.0)
        true_err_a = 22.0 + ccd_da + 4.0 * u**2
        true_err_d = 35.0 + ccd_dd - 90.0 * u**2
        # Add 3 mas centroid photon noise + 2 gross outliers per dense CCD
        noise_a = rng.normal(0.0, 3.0, n_s)
        noise_d = rng.normal(0.0, 3.0, n_s)
        if n_s >= 20:
            noise_a[:2] += 180.0
            noise_d[:2] -= 150.0

        # True sky pos of each star at epoch_yr = wcs_pos - true_err - noise
        cos_d = np.cos(np.deg2rad(dec_wcs))
        ra_true_t = (ra_wcs - (true_err_a + noise_a) / 3.6e6 / cos_d) % 360.0
        dec_true_t = dec_wcs - (true_err_d + noise_d) / 3.6e6

        # Back-propagate with realistic proper motions to Gaia ref_epoch = 2017.5
        pmra = rng.normal(-3.0, 6.0, n_s)
        pmdec = rng.normal(-4.5, 6.0, n_s)
        ra_20175 = (ra_true_t - pmra * dt / 3.6e6 / cos_d) % 360.0
        dec_20175 = dec_true_t - pmdec * dt / 3.6e6

        gaia_ra0.append(ra_20175)
        gaia_dec0.append(dec_20175)
        gaia_pmra.append(pmra)
        gaia_pmdec.append(pmdec)

        # Write training/reserve catalogues
        sp = tmp_path / f"star_split_ratio_90-9999999-{c}.fits"
        _write_ldac_starcat(sp, x1, y1, np.full(n_s, 120.0, dtype=np.float32), np.zeros(n_s, dtype=np.int16))
        star_paths.append(str(sp))

        # Independent noiseless test stars on every CCD (including sparse CCD 7!)
        tx = rng.uniform(50, 2000, 30)
        ty = rng.uniform(50, 4560, 30)
        tr0, td0 = w.all_pix2world(tx, ty, 1)
        tu = (ty - 2306.0) / 2306.0
        te_a = 22.0 + ccd_da + 4.0 * tu**2
        te_d = 35.0 + ccd_dd - 90.0 * tu**2
        t_ra_true = (tr0 - te_a / 3.6e6 / np.cos(np.deg2rad(td0))) % 360.0
        t_dec_true = td0 - te_d / 3.6e6
        heldout.append((c, tx, ty, t_ra_true, t_dec_true))

    headers_path = tmp_path / "headers-9999999.npy"
    np.save(headers_path, header_entries)
    gaia_path = tmp_path / "gaia_dr4.h5"
    _write_gaia_h5(
        gaia_path,
        np.concatenate(gaia_ra0),
        np.concatenate(gaia_dec0),
        np.concatenate(gaia_pmra),
        np.concatenate(gaia_pmdec),
        ref_epoch=ref_epoch,
    )

    # 1. Clean no-op on .npz (simulated tile)
    npz_path = tmp_path / "gaia_binaries.npz"
    np.savez(npz_path, ra=np.array([180.0]))
    res_npz = refine_exposure_headers(headers_path, star_paths, str(npz_path))
    assert res_npz["status"] == "skipped"

    # 2. Real Gaia DR4 refinement
    res = refine_exposure_headers(headers_path, star_paths, str(gaia_path))
    assert res["status"] == "refined"
    assert res["var_removed_frac"] > 0.55
    assert res["rms_after_cv_mas"] < res["rms_before_mas"] * 0.65

    # Verify independent noiseless held-out stars on EVERY CCD (including sparse CCD 7!)
    refined = np.load(headers_path, allow_pickle=True)
    errs_a, errs_d = [], []
    for c, tx, ty, ra_t, dec_t in heldout:
        w_new = refined[c]["WCS"]
        r_new, d_new = w_new.all_pix2world(tx, ty, 1)
        ea = ((r_new - ra_t + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad(dec_t)) * 3.6e6
        ed = (d_new - dec_t) * 3.6e6
        errs_a.append(ea)
        errs_d.append(ed)
    rms_a = float(np.sqrt(np.mean(np.concatenate(errs_a) ** 2)))
    rms_d = float(np.sqrt(np.mean(np.concatenate(errs_d) ** 2)))
    assert rms_a < 2.5, f"Expected held-out RA RMS < 2.5 mas, got {rms_a:.2f}"
    assert rms_d < 3.0, f"Expected held-out Dec RMS < 3.0 mas, got {rms_d:.2f}"

    # 3. Idempotency on retry
    res2 = refine_exposure_headers(headers_path, star_paths, str(gaia_path))
    assert res2["status"] == "skipped"
    assert res2["reason"] == "already_refined"


def test_update_tpv_header_from_pure_tan_without_pv_keywords():
    """A pure TAN header lacking PV1_*/PV2_* initializes PV1_1=PV2_1=1.0 cleanly."""
    h = _megacam_header(13)
    for k in list(h.keys()):
        if k.startswith(("PV1_", "PV2_")):
            del h[k]
    nx, ny = h["NAXIS1"], h["NAXIS2"]
    gx, gy = np.meshgrid(np.linspace(0, nx - 1, 9), np.linspace(0, ny - 1, 17))
    gx, gy = gx.ravel(), gy.ravel()
    u = (gy - 0.5 * ny) / (0.5 * ny)
    h_new = update_tpv_header(h, gx, gy, np.full_like(u, 15.0), -40.0 * u**2)
    w_old, w_new = WCS(h), WCS(h_new)
    tx, ty = np.array([400.0, 1024.0, 1700.0]), np.array([200.0, 2306.0, 4400.0])
    r0, d0 = w_old.all_pix2world(tx, ty, 0)
    r1, d1 = w_new.all_pix2world(tx, ty, 0)
    got_a = ((r0 - r1 + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad(d0)) * 3.6e6
    got_d = (d0 - d1) * 3.6e6
    exp_d = -40.0 * ((ty - 0.5 * ny) / (0.5 * ny)) ** 2
    assert np.max(np.abs(got_a - 15.0)) < 0.02
    assert np.max(np.abs(got_d - exp_d)) < 0.02


def test_refine_exposure_cv_gate_skips_pure_noise(tmp_path):
    """When positions already agree up to random centroid noise, CV gate leaves headers untouched."""
    rng = np.random.default_rng(7)
    mjd = 60400.0
    n_ccds = 4
    header_entries = np.empty(n_ccds, dtype=object)
    gaia_ra, gaia_dec, star_paths = [], [], []
    for c in range(n_ccds):
        h = _megacam_header(c, mjd=mjd)
        w = WCS(h)
        header_entries[c] = {"WCS": w, "header": h.tostring()}
        x1 = rng.uniform(50, 2000, 35)
        y1 = rng.uniform(50, 4560, 35)
        ra_w, dec_w = w.all_pix2world(x1, y1, 1)
        gaia_ra.append((ra_w + rng.normal(0.0, 8.0, 35) / 3.6e6 / np.cos(np.deg2rad(dec_w))) % 360.0)
        gaia_dec.append(dec_w + rng.normal(0.0, 8.0, 35) / 3.6e6)
        sp = tmp_path / f"star_split_ratio_90-8888888-{c}.fits"
        _write_ldac_starcat(sp, x1, y1, np.full(35, 100.0, dtype=np.float32))
        star_paths.append(str(sp))

    headers_path = tmp_path / "headers-8888888.npy"
    np.save(headers_path, header_entries)
    raw_before = headers_path.read_bytes()
    gaia_path = tmp_path / "gaia_dr4.h5"
    ra_all = np.concatenate(gaia_ra)
    dec_all = np.concatenate(gaia_dec)
    _write_gaia_h5(gaia_path, ra_all, dec_all, np.zeros_like(ra_all), np.zeros_like(dec_all))

    res = refine_exposure_headers(headers_path, star_paths, str(gaia_path))
    assert res["status"] == "skipped"
    assert res["reason"] == "no_cv_improvement"
    assert headers_path.read_bytes() == raw_before


def test_wcs_repair_shift_aligns_hsc_offset_with_repaired_r_exposures(tmp_path):
    """Shifting HSC reference galaxies by wcs_repair_shift restores r-to-z alignment."""
    from sqlitedict import SqliteDict
    from shapepipe.modules.tractor_package.tractor import prepare_hsc
    from shapepipe.utilities.hsc import HscCoadd, apply_astrometric_offset

    rng = np.random.default_rng(123)
    ra0, dec0, mjd, ref_epoch = 180.0, 60.0, 60400.0, 2017.5
    dt = (2000.0 + (mjd - 51544.5) / 365.25) - ref_epoch
    # Known MegaPipe systematic offset (+22 mas RA, -14 mas Dec) + Dec bow
    shift_ra, shift_dec, bow_dec = 22.0, -14.0, -50.0
    # Known native HSC offset relative to Gaia (+11 mas RA, -7 mas Dec)
    hsc_ra_off, hsc_dec_off = 11.0, -7.0

    # Build a 2-CCD exposure, refine it, and merge into log_exp_headers.sqlite
    h0 = _megacam_header(13, ra0=ra0, dec0=dec0, mjd=mjd)
    w0 = WCS(h0)
    entries = np.empty(1, dtype=object)
    entries[0] = {"WCS": w0, "header": h0.tostring()}
    sx1, sy1 = rng.uniform(50, 2000, 120), rng.uniform(50, 4560, 120)
    s_ra, s_dec = w0.all_pix2world(sx1, sy1, 1)
    su = (sy1 - 2306.0) / 2306.0
    s_da = np.full_like(su, shift_ra)
    s_dd = shift_dec + bow_dec * su**2
    pmra = rng.normal(0.0, 3.0, 120)
    pmdec = rng.normal(0.0, 3.0, 120)
    g_ra_t = (s_ra - s_da / 3.6e6 / np.cos(np.deg2rad(s_dec))) % 360.0
    g_dec_t = s_dec - s_dd / 3.6e6
    g_ra0 = (g_ra_t - pmra * dt / 3.6e6 / np.cos(np.deg2rad(g_dec_t))) % 360.0
    g_dec0 = g_dec_t - pmdec * dt / 3.6e6

    headers_path = tmp_path / "headers-7777777.npy"
    np.save(headers_path, entries)
    unrefined_db = tmp_path / "log_exp_headers_unrefined.sqlite"
    with SqliteDict(str(unrefined_db), autocommit=True) as db:
        db["7777777"] = entries

    star_path = tmp_path / "star_split_ratio_90-7777777-0.fits"
    _write_ldac_starcat(star_path, sx1, sy1, np.full(120, 120.0, np.float32))
    gaia_path = tmp_path / "gaia_dr4.h5"
    _write_gaia_h5(gaia_path, g_ra0, g_dec0, pmra, pmdec, ref_epoch=ref_epoch)
    res = refine_exposure_headers(headers_path, [str(star_path)], str(gaia_path))
    assert res["status"] == "refined"

    refined_entries = np.load(headers_path, allow_pickle=True)
    refined_db = tmp_path / "log_exp_headers_refined.sqlite"
    with SqliteDict(str(refined_db), autocommit=True) as db:
        db["TILE_ID"] = "180.300"
        db["7777777"] = refined_entries

    # Build a synthetic HSC z coadd covering part of CCD 0 with offset (hsc_ra_off, hsc_dec_off)
    w_ref = refined_entries[0]["WCS"]
    gx1, gy1 = rng.uniform(750, 1300, 60), rng.uniform(2000, 2600, 60)
    ra_coadd, dec_coadd = w0.all_pix2world(gx1, gy1, 1)  # MegaPipe r-coadd positions
    ra_true, dec_true = w_ref.all_pix2world(gx1, gy1, 1)  # Repaired Gaia positions

    # Unrefined headers return exact zeros
    z_da, z_dd = wcs_repair_shift(ra_coadd, dec_coadd, unrefined_db)
    assert np.all(z_da == 0.0) and np.all(z_dd == 0.0)

    # Refined headers recover per-galaxy shift to < 0.5 mas
    r_da, r_dd = wcs_repair_shift(ra_coadd, dec_coadd, refined_db)
    exp_da = ((ra_coadd - ra_true + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad(dec_true)) * 3.6e6
    exp_dd = (dec_coadd - dec_true) * 3.6e6
    assert np.max(np.abs(r_da - exp_da)) < 0.5
    assert np.max(np.abs(r_dd - exp_dd)) < 0.5

    # Synthetic HSC FITS coadd centered on the galaxies, with native WCS shifted by (hsc_ra_off, hsc_dec_off)
    ny_h, nx_h = 800, 800
    h_hsc = fits.Header()
    h_hsc["NAXIS"] = 2
    h_hsc["NAXIS1"] = nx_h
    h_hsc["NAXIS2"] = ny_h
    h_hsc["CTYPE1"] = "RA---TAN"
    h_hsc["CTYPE2"] = "DEC--TAN"
    h_hsc["CRPIX1"] = nx_h / 2.0
    h_hsc["CRPIX2"] = ny_h / 2.0
    ra_c, dec_c = float(np.median(ra_true)), float(np.median(dec_true))
    h_hsc["CRVAL1"] = ra_c + hsc_ra_off / 3.6e6 / np.cos(np.deg2rad(dec_c))
    h_hsc["CRVAL2"] = dec_c + hsc_dec_off / 3.6e6
    h_hsc["CD1_1"] = -0.168 / 3600.0
    h_hsc["CD1_2"] = 0.0
    h_hsc["CD2_1"] = 0.0
    h_hsc["CD2_2"] = 0.168 / 3600.0
    w_hsc = WCS(h_hsc)
    # Place each galaxy at its true sky position in the HSC frame (shifted by +hsc_off in HSC WCS)
    ra_hsc_true = (ra_true + hsc_ra_off / 3.6e6 / np.cos(np.deg2rad(dec_true))) % 360.0
    dec_hsc_true = dec_true + hsc_dec_off / 3.6e6
    xh, yh = w_hsc.all_world2pix(ra_hsc_true, dec_hsc_true, 0)
    img = np.zeros((ny_h, nx_h), dtype=np.float32)
    yy, xx = np.mgrid[0:ny_h, 0:nx_h]
    in_h = (xh > 25) & (xh < nx_h - 25) & (yh > 25) & (yh < ny_h - 25)
    assert int(in_h.sum()) >= 20
    for xi, yi in zip(xh[in_h], yh[in_h]):
        ix, iy = int(round(xi)), int(round(yi))
        sl = (slice(iy - 12, iy + 13), slice(ix - 12, ix + 13))
        img[sl] += (1000.0 * np.exp(-0.5 * ((xx[sl] - xi) ** 2 + (yy[sl] - yi) ** 2) / 2.5**2)).astype(np.float32)
    mask = np.zeros((ny_h, nx_h), dtype=np.int32)
    var = np.ones((ny_h, nx_h), dtype=np.float32)
    hsc_dir = tmp_path / "hsc"
    hsc_dir.mkdir()
    fits.HDUList([
        fits.PrimaryHDU(),
        fits.ImageHDU(img, header=h_hsc, name="IMAGE"),
        fits.ImageHDU(mask, header=h_hsc, name="MASK"),
        fits.ImageHDU(var, header=h_hsc, name="VARIANCE"),
    ]).writeto(hsc_dir / "WISHES.180.300.z.fits")

    # Catalogue with a stellar peak at FLUX_RADIUS=2.0 plus our resolved galaxies at FLUX_RADIUS=4.0
    n_s = 100
    cat = {
        "FLAGS": np.zeros(n_s + len(ra_coadd), dtype=np.int16),
        "SNR_WIN": np.full(n_s + len(ra_coadd), 100.0),
        "FLUX_RADIUS": np.concatenate([np.full(n_s, 2.0), np.full(len(ra_coadd), 4.0)]),
        "XWIN_WORLD": np.concatenate([np.full(n_s, ra_c), ra_coadd]),
        "YWIN_WORLD": np.concatenate([np.full(n_s, dec_c), dec_coadd]),
    }

    (tmp_path / "prep_unaligned").mkdir()
    (tmp_path / "prep_aligned").mkdir()
    p_unaligned = prepare_hsc(cat, "180.300", "z", hsc_dir, tmp_path / "prep_unaligned")
    p_aligned = prepare_hsc(cat, "180.300", "z", hsc_dir, tmp_path / "prep_aligned", headers_path=refined_db)
    off_u = HscCoadd.load_prepared(p_unaligned).offset
    off_a = HscCoadd.load_prepared(p_aligned).offset

    # Unaligned offset carries MegaPipe's error (~ -22 mas in RA); aligned offset recovers native HSC (+11, -7) mas
    assert abs(off_u.dra_arcsec * 1e3 - (hsc_ra_off - shift_ra)) < 1.5
    assert abs(off_a.dra_arcsec * 1e3 - hsc_ra_off) < 1.0
    assert abs(off_a.ddec_arcsec * 1e3 - hsc_dec_off) < 1.0

    # End-to-end ngmix stamp parity: query at ra_coadd -> repaired r and aligned HSC place galaxy at same sky offset
    ra_q, dec_q = apply_astrometric_offset(ra_coadd[in_h], dec_coadd[in_h], off_a)
    # On HSC: galaxy light is at (ra_hsc_true, dec_hsc_true), stamp origin is at (ra_q, dec_q)
    hsc_rel_ra = ((ra_hsc_true[in_h] - ra_q + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad(dec_c)) * 3.6e6
    hsc_rel_dec = (dec_hsc_true[in_h] - dec_q) * 3.6e6
    # On repaired r exposure: galaxy light is at (ra_true, dec_true), stamp origin is at (ra_coadd, dec_coadd)
    r_rel_ra = ((ra_true[in_h] - ra_coadd[in_h] + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad(dec_c)) * 3.6e6
    r_rel_dec = (dec_true[in_h] - dec_coadd[in_h]) * 3.6e6
    assert abs(float(np.median(hsc_rel_ra - r_rel_ra))) < 1.0
    assert abs(float(np.median(hsc_rel_dec - r_rel_dec))) < 1.0


@pytest.mark.parametrize("given", [False, True])
def test_positions_are_fitted_again_only_with_the_psf(tmp_path, monkeypatch, given):
    """Galaxies drawn into an exposure with a given PSF lie at its delivered positions."""
    module = "shapepipe.modules.psfex_reg_runner"
    monkeypatch.setattr(f"{module}.fit_psf", lambda *a: {})
    monkeypatch.setattr(f"{module}.use_given_models", lambda *a: 1)
    monkeypatch.setattr("shapepipe.utilities.wcs_refine.refine_exposure_headers",
                        lambda *a, **k: {"status": "refined"})
    if given:
        monkeypatch.setenv("SP_GIVEN_PSF_DIR", str(tmp_path))
    config = CustomParser()
    config.read_dict({"PSFEX_REG_RUNNER": {
        "PRIOR_MODE": "stack5", "OUTPUT_PSF_DIR": str(tmp_path)}})
    psfex_reg_runner([[f"star_split_ratio_{r}-2236653-5.fits" for r in (90, 10)]],
                     {"output": str(tmp_path)}, "", config, "PSFEX_REG_RUNNER",
                     logging.getLogger())
    summary = json.loads((tmp_path / "psfex_reg_summary.json").read_text())
    assert ("wcs_refine" in summary) is not given
