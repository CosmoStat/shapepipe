"""Per-exposure Gaia DR4 TPV WCS refinement and tile-level HSC alignment shift."""

from __future__ import annotations

import os
import re
import time
from pathlib import Path

import h5py
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.wcs import InvalidCoordinateError
from scipy.spatial import cKDTree

from shapepipe.utilities.gaia import stars_near

# TPV polynomial indices (axis 1 in (x, y); axis 2 in (y, x)), omitting radial index 3.
_PV_INDICES = (0, 1, 2, 4, 5, 6, 7, 8, 9, 10)
_EXP_PRIOR_PREC = np.array([0.0, 2.0, 2.0, 2.0, 2.0, 2.0, 5.0, 5.0, 5.0, 5.0])
_CCD_PRIOR_PREC = np.array([2.0, 6.0, 6.0, 8.0, 10.0, 10.0, 14.0, 14.0, 14.0, 14.0])
_CCD_FILE_RE = re.compile(r"-(\d+)\.fits$")


def _huber_var(a, d=None, delta=40.0):
    """Smooth convex Huber mean-square proxy (mas^2), bounded-influence on outliers."""
    ax = np.abs(a)
    tot = np.where(ax <= delta, a * a, 2.0 * delta * ax - delta * delta)
    if d is not None:
        ad = np.abs(d)
        tot = tot + np.where(ad <= delta, d * d, 2.0 * delta * ad - delta * delta)
    return float(np.mean(tot))


def _radec_to_xyz(ra_deg, dec_deg):
    ra, dec = np.deg2rad(ra_deg), np.deg2rad(dec_deg)
    cd = np.cos(dec)
    return np.column_stack([cd * np.cos(ra), cd * np.sin(ra), np.sin(dec)])


def _cubic_design(u, v):
    return np.column_stack([
        np.ones_like(u), u, v, u * u, u * v, v * v,
        u * u * u, u * u * v, u * v * v, v * v * v,
    ])


def _fit_ridge_cubic(X, y, prior_mean, prior_prec):
    P = np.diag(prior_prec)
    w = np.linalg.solve(X.T @ X + P, X.T @ y + prior_prec * prior_mean)
    res = y - X @ w
    inlier = np.abs(res) < 3.5 * max(float(np.sqrt(_huber_var(res))), 6.0)
    if int(inlier.sum()) >= 6:
        Xi, yi = X[inlier], y[inlier]
        w = np.linalg.solve(Xi.T @ Xi + P, Xi.T @ yi + prior_prec * prior_mean)
    return w


def gnomonic_project(ra_deg, dec_deg, ra0_deg, dec0_deg):
    """Spherical gnomonic (TAN) projection (ra, dec) -> (xi, eta) in degrees."""
    ra, dec = np.deg2rad(ra_deg), np.deg2rad(dec_deg)
    ra0, dec0 = np.deg2rad(ra0_deg), np.deg2rad(dec0_deg)
    dra = ra - ra0
    sd, cd, sd0, cd0 = np.sin(dec), np.cos(dec), np.sin(dec0), np.cos(dec0)
    denom = sd0 * sd + cd0 * cd * np.cos(dra)
    return np.rad2deg(cd * np.sin(dra) / denom), np.rad2deg((cd0 * sd - sd0 * cd * np.cos(dra)) / denom)


def update_tpv_header(header, x_grid, y_grid, dra_corr_mas, ddec_corr_mas, wcs=None):
    """Absorb sky residuals (dra_corr_mas, ddec_corr_mas) into a TAN/TPV header."""
    h = header.copy()
    ra_old, dec_old = (wcs if wcs is not None else WCS(h)).all_pix2world(x_grid, y_grid, 0)
    ra_tgt = (ra_old - dra_corr_mas / 3.6e6 / np.cos(np.deg2rad(dec_old))) % 360.0
    dec_tgt = dec_old - ddec_corr_mas / 3.6e6
    ra0, dec0 = float(h["CRVAL1"]), float(h["CRVAL2"])
    xi_old, eta_old = gnomonic_project(ra_old, dec_old, ra0, dec0)
    xi_tgt, eta_tgt = gnomonic_project(ra_tgt, dec_tgt, ra0, dec0)
    dx, dy = (x_grid + 1.0) - float(h["CRPIX1"]), (y_grid + 1.0) - float(h["CRPIX2"])
    x_lin = float(h["CD1_1"]) * dx + float(h["CD1_2"]) * dy
    y_lin = float(h["CD2_1"]) * dx + float(h["CD2_2"]) * dy
    dpv1, *_ = np.linalg.lstsq(_cubic_design(x_lin, y_lin), xi_tgt - xi_old, rcond=None)
    dpv2, *_ = np.linalg.lstsq(_cubic_design(y_lin, x_lin), eta_tgt - eta_old, rcond=None)
    for k, dv1, dv2 in zip(_PV_INDICES, dpv1, dpv2):
        default = 1.0 if k == 1 else 0.0
        h[f"PV1_{k}"] = float(h.get(f"PV1_{k}", default)) + float(dv1)
        h[f"PV2_{k}"] = float(h.get(f"PV2_{k}", default)) + float(dv2)
    h["WCSGAIA"] = (True, "TPV WCS refined against Gaia DR4 at MJD-OBS")
    return h


def _fit_exposure_model(u, v, ccd, da, dd, min_ccd_stars=10):
    X, zeros = _cubic_design(u, v), np.zeros(10)
    pa = _fit_ridge_cubic(X, da, zeros, _EXP_PRIOR_PREC)
    pd = _fit_ridge_cubic(X, dd, zeros, _EXP_PRIOR_PREC)
    cc = {
        int(c): (
            _fit_ridge_cubic(X[m], da[m], pa, _CCD_PRIOR_PREC),
            _fit_ridge_cubic(X[m], dd[m], pd, _CCD_PRIOR_PREC),
        )
        for c in np.unique(ccd) if int((m := ccd == c).sum()) >= min_ccd_stars
    }
    return pa, pd, cc


def _eval_model(u, v, ccd, pa, pd, cc):
    X = _cubic_design(u, v)
    out_a, out_d = X @ pa, X @ pd
    for c, (wa, wd) in cc.items():
        if np.any(m := ccd == c):
            out_a[m], out_d[m] = X[m] @ wa, X[m] @ wd
    return out_a, out_d


def _read_star_positions(star_cat_paths, min_snr):
    by_ccd = {}
    for path in star_cat_paths:
        if not (m := _CCD_FILE_RE.search(os.path.basename(path))):
            continue
        d = fits.getdata(path, extname="LDAC_OBJECTS")
        if d is None or len(d) == 0:
            continue
        keep = (d["GAIA_BINARY"] == 0) & (np.asarray(d["SNR_WIN"], float) >= min_snr)
        x, y = np.asarray(d["XWIN_IMAGE"][keep], float), np.asarray(d["YWIN_IMAGE"][keep], float)
        ok = np.isfinite(x) & np.isfinite(y)
        if np.any(ok):
            by_ccd.setdefault(int(m.group(1)), []).append((x[ok], y[ok]))
    out = {}
    for ccd, parts in by_ccd.items():
        x, y = np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts])
        _, uidx = np.unique(np.round(x).astype(np.int64) * 100000 + np.round(y).astype(np.int64), return_index=True)
        out[ccd] = (x[uidx], y[uidx])
    return out


def refine_exposure_headers(headers_path, star_cat_paths, gaia_h5_path, min_stars=50, min_snr=50.0, w_log=None):
    """Refine per-CCD TPV WCSs in headers-<exp>.npy against Gaia DR4 at MJD-OBS.

    @sc [decision:preparation.astrometric_solution_source]
    """
    t0 = time.perf_counter()
    headers_path = Path(headers_path)
    if not gaia_h5_path or not str(gaia_h5_path).endswith((".h5", ".hdf5")) or not os.path.isfile(gaia_h5_path):
        return {"status": "skipped", "reason": "no_gaia_h5"}
    if not headers_path.is_file():
        return {"status": "skipped", "reason": "no_headers_file"}

    entries = np.load(headers_path, allow_pickle=True)
    headers = [
        fits.Header.fromstring(e["header"].decode("ascii", "ignore") if isinstance(e["header"], bytes) else e["header"])
        if isinstance(e, dict) and "header" in e else None
        for e in entries
    ]
    valid = [h for h in headers if h is not None]
    if not valid or valid[0].get("WCSGAIA", False):
        return {"status": "skipped", "reason": "already_refined" if valid else "empty_headers"}

    epoch_yr = 2000.0 + (float(valid[0]["MJD-OBS"]) - 51544.5) / 365.25
    wcs_list = [
        e["WCS"] if isinstance(e, dict) and isinstance(e.get("WCS"), WCS) else (WCS(h) if h is not None else None)
        for e, h in zip(entries, headers)
    ]
    ra_l, dec_l, u_l, v_l, ccd_l = [], [], [], [], []
    for ccd, (x1, y1) in sorted(_read_star_positions(star_cat_paths, min_snr).items()):
        if ccd >= len(headers) or headers[ccd] is None:
            continue
        nx, ny = float(headers[ccd]["NAXIS1"]), float(headers[ccd]["NAXIS2"])
        ra_c, dec_c = wcs_list[ccd].all_pix2world(x1, y1, 1)
        ok = np.isfinite(ra_c) & np.isfinite(dec_c)
        if np.any(ok):
            ra_l.append(ra_c[ok])
            dec_l.append(dec_c[ok])
            u_l.append((y1[ok] - 0.5 * ny) / (0.5 * ny))
            v_l.append((x1[ok] - 0.5 * nx) / (0.5 * nx))
            ccd_l.append(np.full(int(ok.sum()), ccd, dtype=np.int32))
    if not ra_l:
        return {"status": "skipped", "reason": "no_stars"}

    ra, dec, u, v, ccd_arr = map(np.concatenate, (ra_l, dec_l, u_l, v_l, ccd_l))
    with h5py.File(gaia_h5_path, "r") as gh:
        ref_epoch = float(gh.attrs["ref_epoch"])
    g_ra0, g_dec0, pmra, pmdec, veto, nss = stars_near(
        gaia_h5_path, ra, dec, ["ra", "dec", "pmra", "pmdec", "veto_cut_a", "nss_flags"],
    )
    clean = np.isfinite(pmra) & np.isfinite(pmdec) & (veto == 0) & ((nss & 32) == 0)
    if not np.any(clean):
        return {"status": "skipped", "reason": "no_gaia_pm_stars"}
    dt = epoch_yr - ref_epoch
    g_ra = (g_ra0[clean].astype(float) + pmra[clean] * dt / 3.6e6 / np.cos(np.deg2rad(g_dec0[clean]))) % 360.0
    g_dec = g_dec0[clean].astype(float) + pmdec[clean] * dt / 3.6e6

    max_chord = 2.0 * np.sin(np.deg2rad(2.0 / 3600.0) / 2.0)
    dist, idx = cKDTree(_radec_to_xyz(g_ra, g_dec)).query(_radec_to_xyz(ra, dec), distance_upper_bound=max_chord)
    m = np.isfinite(dist) & (idx < len(g_ra))
    if int(m.sum()) < min_stars:
        return {"status": "skipped", "reason": "too_few_matches", "n_matched": int(m.sum())}
    gi = idx[m]
    da = ((ra[m] - g_ra[gi] + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad(g_dec[gi])) * 3.6e6
    dd = (dec[m] - g_dec[gi]) * 3.6e6
    good = (np.abs(da - np.median(da)) < 500.0) & (np.abs(dd - np.median(dd)) < 500.0)
    if int(good.sum()) < min_stars:
        return {"status": "skipped", "reason": "too_few_inliers", "n_inliers": int(good.sum())}
    da, dd, u_m, v_m, c_m = da[good], dd[good], u[m][good], v[m][good], ccd_arr[m][good]

    n = len(da)
    folds = np.random.default_rng(17).integers(0, 5, size=n)
    pred_a, pred_d = np.zeros(n), np.zeros(n)
    for k in range(5):
        te = folds == k
        if int((~te).sum()) >= 20 and np.any(te):
            pred_a[te], pred_d[te] = _eval_model(
                u_m[te], v_m[te], c_m[te], *_fit_exposure_model(u_m[~te], v_m[~te], c_m[~te], da[~te], dd[~te]),
            )
    var_before, var_after = _huber_var(da, dd), _huber_var(da - pred_a, dd - pred_d)
    if not np.isfinite(var_after) or var_after >= 0.98 * var_before:
        return {"status": "skipped", "reason": "no_cv_improvement", "n_stars": n}

    pa_exp, pd_exp, ccd_coeffs = _fit_exposure_model(u_m, v_m, c_m, da, dd)
    updated = np.empty(len(entries), dtype=object)
    for ccd, entry in enumerate(entries):
        if (h := headers[ccd]) is None:
            updated[ccd] = entry
            continue
        nx, ny = int(h["NAXIS1"]), int(h["NAXIS2"])
        gx, gy = np.meshgrid(np.linspace(0.0, nx - 1.0, 11), np.linspace(0.0, ny - 1.0, 21))
        gx, gy = gx.ravel(), gy.ravel()
        wa, wd = ccd_coeffs.get(ccd, (pa_exp, pd_exp))
        Xg = _cubic_design((gy + 1.0 - 0.5 * ny) / (0.5 * ny), (gx + 1.0 - 0.5 * nx) / (0.5 * nx))
        h_new = update_tpv_header(h, gx, gy, Xg @ wa, Xg @ wd, wcs=wcs_list[ccd])
        updated[ccd] = {"WCS": WCS(h_new), "header": h_new.tostring(), "wcs_corr": (wa.astype(np.float32), wd.astype(np.float32))}

    tmp_path = headers_path.with_name(f".{headers_path.stem}.tmp.{os.getpid()}.npy")
    np.save(tmp_path, updated)
    os.replace(tmp_path, headers_path)
    summary = {
        "status": "refined", "epoch_yr": round(epoch_yr, 5), "n_stars": n,
        "exp_shift_mas": [round(float(np.median(da)), 2), round(float(np.median(dd)), 2)],
        "rms_before_mas": round(float(np.sqrt(var_before / 2.0)), 2),
        "rms_after_cv_mas": round(float(np.sqrt(var_after / 2.0)), 2),
        "var_removed_frac": round(1.0 - var_after / var_before, 4),
        "elapsed_s": round(time.perf_counter() - t0, 4),
    }
    if w_log is not None:
        w_log.info(f"wcs_refine: {summary}")
    return summary


def wcs_repair_shift(ra_deg, dec_deg, headers_path):
    """Mean (dra_mas, ddec_mas) taken off covering r exposures by WCS refinement."""
    from shapepipe.pipeline.sqlite_store import read_sqlitedict

    ra, dec = np.asarray(ra_deg, float), np.asarray(dec_deg, float)
    if len(ra) == 0:
        return np.zeros(0), np.zeros(0)
    f_wcs = read_sqlitedict(str(headers_path))
    if not any(isinstance(e, dict) and "wcs_corr" in e for k, es in f_wcs.items() if k != "TILE_ID" for e in es):
        return np.zeros_like(ra), np.zeros_like(dec)

    pts = _radec_to_xyz(ra, dec)
    sum_a, sum_d, cnt = np.zeros_like(ra), np.zeros_like(dec), np.zeros(len(ra), dtype=np.int32)
    for k, entries in f_wcs.items():
        if k == "TILE_ID":
            continue
        for entry in entries:
            if not isinstance(entry, dict):
                continue
            w = entry["WCS"]
            nx, ny = w.pixel_shape
            c_ra, c_dec = w.all_pix2world([0, 0, nx, nx, nx / 2.0], [0, ny, 0, ny, ny / 2.0], 0)
            c_xyz = _radec_to_xyz(c_ra, c_dec)
            rad = float(np.arccos(np.clip(c_xyz[:4] @ c_xyz[4], -1.0, 1.0)).max())
            near = np.flatnonzero(pts @ c_xyz[4] > np.cos(1.5 * rad))
            if len(near) == 0:
                continue
            try:
                x, y = w.all_world2pix(ra[near], dec[near], 0, quiet=True)
            except InvalidCoordinateError:
                continue
            ok = (x >= 0.0) & (x < nx) & (y >= 0.0) & (y < ny)
            if not np.any(ok):
                continue
            idx = near[ok]
            cnt[idx] += 1
            if (corr := entry.get("wcs_corr")) is not None:
                wa, wd = corr
                X = _cubic_design((y[ok] + 1.0 - 0.5 * ny) / (0.5 * ny), (x[ok] + 1.0 - 0.5 * nx) / (0.5 * nx))
                sum_a[idx] += X @ wa
                sum_d[idx] += X @ wd
    return np.where(cnt > 0, sum_a / np.maximum(cnt, 1), 0.0), np.where(cnt > 0, sum_d / np.maximum(cnt, 1), 0.0)
