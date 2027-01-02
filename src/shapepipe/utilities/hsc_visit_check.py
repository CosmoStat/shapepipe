#!/usr/bin/env python3
"""Check Subaru single-visit PSF models against their stars and Subaru's PSFEx.

Subcommands:
  measure  Evaluate one visit or a directory of visits; write one row per (visit, chip).
  decide   Apply data-driven limits to a measured chip table; write exclude_visits.txt,
           exclude_chips.txt, and a per-visit summary CSV.
  one      Check a single (<visit>.npz, <visit>_stars.npz) pair and print its verdict.

One row per (visit, chip) for all 104 HSC science CCDs (0..103). Uses only numpy,
scipy, galsim and tael.visit_file (no JAX).
"""

import argparse
import csv
import gzip
import json
import os
import re
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import galsim
import numpy as np
from scipy.ndimage import map_coordinates
from tael.visit_file import read_visit_psf

N_CHIPS = 104
ELECTRONS_AT_18 = 4e6
BF_NORM = 0.4 * np.log(10.0)
BF_X_FAINT = 1.0 / BF_NORM

_Y51, _X51 = np.mgrid[:51, :51] - 25
_DISK10 = np.hypot(_X51, _Y51) <= 10.0

# S/N bins for checking brightness-dependent residuals (e.g. bf_t errors).
SNR_BINS = (("lo", 20.0, 60.0), ("mid", 60.0, 250.0), ("hi", 250.0, np.inf))

# Data-driven limits derived from 212 all-stars Subaru visits (152 g + 60 z, 22,048 chips)
# and visual inspection of the worst visits and chips.
DEFAULT_LIMITS = {
    # Per-chip limits (applied to chips with stars)
    "chip_min_eval": 5,
    "chip_min_train": 3,
    "chip_wrms_dg_hard_max": 0.025,
    "chip_wrms_dg_rel_max": 0.018,
    "chip_wrms_dg_ratio_sub_max": 1.25,
    "chip_abs_med_dlnT_max": 0.025,
    "chip_mad_dlnT_max": 0.050,
    "chip_mad_dlnT_ratio_sub_max": 1.30,
    "chip_chi2_max": 1.80,
    "chip_max_grid0_max": 0.60,
    "chip_frac_mom_fail_max": 0.10,
    # Visit-level limits (applied across the camera)
    "visit_min_star_chips": 80,
    "visit_max_bad_star_chips": 10,
    "visit_max_nonfinite_chips": 10,
    "visit_min_n_train": 500,
    "visit_wrms_dg_max": 0.012,
    "visit_ratio_sub_min_wrms": 0.006,
    "visit_ratio_sub_max": 1.05,
    "visit_abs_med_dlnT_max": 0.015,
    "visit_mad_dlnT_max": 0.040,
    "visit_chi2_max": 1.50,
    "visit_bf_t_range": [-0.030, 0.015],
    "visit_floor_g_max": 0.010,
    "visit_c_noise_g_range": [0.60, 2.50],
    "visit_sig_g1_max": 0.015,
    "visit_sig_t_max": 0.045,
    "visit_fwhm_pix_range": [2.0, 12.0],
    "visit_abs_snr_slope_max": 0.030,
}

COLUMNS = [
    "visit", "band", "chip",
    "has_psf", "has_finite_psf", "no_stars",
    "n_stars", "n_gaia", "n_own", "n_eval", "n_mom_fail", "n_outlier",
    "n_train", "n_train_ccd", "n_gold_ccd", "two_pass_ccd",
    "fwhm_pix", "chi2", "bf_t", "c_noise_g", "floor_g", "sig_g1", "sig_g2", "sig_t",
    "max_grid0", "center_g1", "center_g2", "center_T",
    "med_star_T", "med_star_g1", "med_star_g2", "med_sky_std", "med_gain",
    "rms_dg", "wrms_dg", "med_dg", "mean_dg1", "mean_dg2", "med_dlnT", "mad_dlnT", "p95_dg", "p95_abs_dlnT",
    "rms_sub_g", "wrms_sub_g", "med_sub_dg", "med_sub_dlnT", "mad_sub_dlnT",
    "rms_vs_sub_g", "wrms_vs_sub_g", "med_vs_sub_g", "med_vs_sub_lnT", "mad_vs_sub_lnT",
    "n_snr_lo", "med_dlnT_lo", "rms_dg_lo",
    "n_snr_mid", "med_dlnT_mid", "rms_dg_mid",
    "n_snr_hi", "med_dlnT_hi", "rms_dg_hi",
    "airmass", "exptime", "date_obs",
    "read_error",
]


def _adaptive_moments(stamp):
    """Adaptive moments (g1, g2, T_stamp) of a 2D stamp, or (nan, nan, nan) on failure."""
    m = galsim.hsm.FindAdaptiveMom(
        galsim.ImageD(np.ascontiguousarray(stamp, np.float64)), strict=False
    )
    if m.moments_status != 0:
        return np.nan, np.nan, np.nan
    s = m.observed_shape
    return float(s.g1), float(s.g2), float(2.0 * m.moments_sigma**2 / np.sqrt(1.0 - s.e**2))


def _eval_chip_stamps(chip, xy, slot=0):
    """Evaluate a chip's PSF stamps at positions ``xy`` (N, 2) for grid ``slot``."""
    basis = chip["B_loc"].astype(np.float64)
    maps = chip["grid"][slot].astype(np.float64)
    stamps = chip["stamps"].astype(np.float64)
    u = (xy[:, 0] - float(chip["polzero1"])) / float(chip["polscal1"])
    v = (xy[:, 1] - float(chip["polzero2"])) / float(chip["polscal2"])
    # Degree-2 PSFEx monomials: (1, u, u^2, v, u*v, v^2)
    mono = np.stack([np.ones_like(u), u, u * u, v, u * v, v * v], axis=1)
    out = np.tensordot(mono, basis, axes=([1], [0]))
    rows, cols = maps.shape[1:]
    ry = (v + 1.0) * 0.5 * (rows - 1)
    rx = (u + 1.0) * 0.5 * (cols - 1)
    coords = np.vstack([ry, rx])
    amount = np.column_stack([map_coordinates(m, coords, order=1, mode="nearest") for m in maps])
    out += np.tensordot(amount, stamps, axes=([1], [0]))
    return out


def _eval_chip_moments(chip, xy, slot=0):
    """Evaluate (g1, g2, T_pix) of a chip's PSF at ``xy`` (N, 2)."""
    stamps = _eval_chip_stamps(chip, xy, slot=slot)
    s2 = float(chip["sampling"]) ** 2
    res = np.empty((len(xy), 3), dtype=np.float64)
    for i in range(len(xy)):
        g1, g2, t = _adaptive_moments(stamps[i])
        res[i, 0] = g1
        res[i, 1] = g2
        res[i, 2] = t * s2
    return res


def _mad(x):
    if len(x) == 0:
        return np.nan
    med = np.median(x)
    return float(1.4826 * np.median(np.abs(x - med)))


def _rms_comp(dg1, dg2, w=None):
    if len(dg1) == 0:
        return np.nan
    e2 = 0.5 * (dg1 * dg1 + dg2 * dg2)
    return float(np.sqrt(np.mean(e2) if w is None else np.average(e2, weights=w)))


def _empty_row(visit, band, ccd, read_error=""):
    row = {k: np.nan for k in COLUMNS}
    row.update(
        visit=visit, band=band, chip=ccd,
        has_psf=0, has_finite_psf=0, no_stars=1,
        n_stars=0, n_gaia=0, n_own=0, n_eval=0, n_mom_fail=0, n_outlier=0,
        n_train=0, n_train_ccd=0, n_gold_ccd=0, two_pass_ccd=0,
        n_snr_lo=0, n_snr_mid=0, n_snr_hi=0,
        date_obs="", read_error=read_error,
    )
    return row


def measure_visit(psf_path, stars_path, band_hint=""):
    """Measure per-chip diagnostics for one visit. Returns list of 104 dicts."""
    psf_path, stars_path = Path(psf_path), Path(stars_path)
    m = re.search(r"(\d+)", psf_path.stem)
    visit = int(m.group(1)) if m else -1
    band = band_hint

    try:
        chips = read_visit_psf(psf_path)
        with np.load(psf_path) as pf:
            visit = int(pf["visit"])
            band = str(pf["band"])
            meta_all = json.loads(str(pf["meta"]))
    except Exception as exc:
        return [_empty_row(visit, band, c, f"psf_read:{type(exc).__name__}:{exc}") for c in range(N_CHIPS)]

    try:
        with np.load(stars_path) as sf:
            ccd_arr = sf["ccd"].astype(np.int64)
            pos = sf["pos"].astype(np.float64)
            snr = sf["snr"].astype(np.float64)
            star_mom = sf["moments"].astype(np.float64)
            sub_psf = sf["subaru_psf"].astype(np.float64)
            vignet = sf["vignet"]
            good = sf["good"]
            gain = sf["gain"].astype(np.float64)
            sky_std = sf["sky_std"].astype(np.float64)
            single = sf["single"].astype(bool) if "single" in sf.files else np.ones(len(ccd_arr), bool)
            header = json.loads(str(sf["header"])) if "header" in sf.files else {}
    except Exception as exc:
        return [_empty_row(visit, band, c, f"stars_read:{type(exc).__name__}:{exc}") for c in range(N_CHIPS)]

    # Instrumental magnitude matching hsc_visit.fit for exact brighter-fatter shift
    light = (vignet * (good & _DISK10)).sum(axis=(1, 2), dtype=np.float64) * gain
    mag_inst = 18.0 - 2.5 * np.log10(np.maximum(light, 1.0) / ELECTRONS_AT_18)
    x_star = (1.0 - 10.0 ** (-0.4 * np.clip(mag_inst - 20.0, -2.5, 10.0))) / BF_NORM

    airmass = float(header["AIRMASS"]) if "AIRMASS" in header else np.nan
    exptime = float(header["EXPTIME"]) if "EXPTIME" in header else np.nan
    date_obs = str(header.get("DATE-OBS", ""))

    by_ccd = {c: [] for c in range(N_CHIPS)}
    for idx, c in enumerate(ccd_arr):
        if 0 <= c < N_CHIPS:
            by_ccd[int(c)].append(idx)

    rows = []
    for c in range(N_CHIPS):
        row = _empty_row(visit, band, c)
        row["airmass"] = airmass
        row["exptime"] = exptime
        row["date_obs"] = date_obs

        chip = chips.get(c)
        if chip is not None:
            row["has_psf"] = 1
            finite = bool(
                np.isfinite(chip["B_loc"]).all()
                and np.isfinite(chip["grid"][0]).all()
                and np.isfinite(chip["stamps"]).all()
            )
            row["has_finite_psf"] = int(finite)
            row["n_train"] = int(chip["n_train"])
            row["fwhm_pix"] = float(chip["fwhm_pix"])
            row["chi2"] = float(chip["chi2"])
            row["max_grid0"] = float(np.nanmax(np.abs(chip["grid"][0]))) if finite else np.nan
            cm = meta_all.get(str(c), {})
            row["n_train_ccd"] = int(cm.get("n_train_ccd", 0))
            row["n_gold_ccd"] = int(cm.get("n_gold_ccd", 0))
            row["two_pass_ccd"] = int(bool(cm.get("two_pass_ccd", False)))
            for k in ("bf_t", "c_noise_g", "floor_g", "sig_g1", "sig_g2", "sig_t"):
                if k in cm:
                    row[k] = float(cm[k])
            if finite:
                center_xy = np.array([[float(chip["polzero1"]), float(chip["polzero2"])]])
                cmom = _eval_chip_moments(chip, center_xy, slot=0)[0]
                row["center_g1"], row["center_g2"], row["center_T"] = cmom[0], cmom[1], cmom[2]

        idxs = by_ccd[c]
        n_s = len(idxs)
        row["n_stars"] = n_s
        row["no_stars"] = int(n_s == 0)
        if n_s == 0:
            rows.append(row)
            continue

        idxs = np.array(idxs, dtype=np.int64)
        row["n_gaia"] = int(single[idxs].sum())
        row["n_own"] = int((~single[idxs]).sum())

        sm = star_mom[idxs]
        sp = sub_psf[idxs]
        sn = snr[idxs]
        row["med_star_g1"] = float(np.nanmedian(sm[:, 0]))
        row["med_star_g2"] = float(np.nanmedian(sm[:, 1]))
        row["med_star_T"] = float(np.nanmedian(sm[:, 2]))
        row["med_sky_std"] = float(np.nanmedian(sky_std[idxs]))
        row["med_gain"] = float(np.nanmedian(gain[idxs]))

        if chip is None or not row["has_finite_psf"]:
            rows.append(row)
            continue

        # Evaluate our PSF at zero flux (slot 0), then shift T to each star's flux via bf_t
        psf0 = _eval_chip_moments(chip, pos[idxs], slot=0)
        bf_t = row["bf_t"] if np.isfinite(row["bf_t"]) else 0.0
        psf_T = psf0[:, 2] * np.exp(bf_t * (x_star[idxs] - BF_X_FAINT))

        ok_star = np.isfinite(sm).all(axis=1) & (sm[:, 2] > 0)
        ok_psf = np.isfinite(psf0).all(axis=1) & (psf_T > 0)
        row["n_mom_fail"] = int((ok_star & ~ok_psf).sum())

        ok = ok_star & ok_psf
        if not ok.any():
            rows.append(row)
            continue

        dg1 = sm[:, 0] - psf0[:, 0]
        dg2 = sm[:, 1] - psf0[:, 1]
        dlnT = np.where(ok, np.log(np.maximum(sm[:, 2], 1e-12) / np.maximum(psf_T, 1e-12)), np.nan)
        dg_abs = np.hypot(dg1, dg2)

        outlier = ok & ((dg_abs > 0.10) | (np.abs(dlnT) > 0.15))
        row["n_outlier"] = int(outlier.sum())

        use = ok & (sn >= 30.0)
        if use.sum() < 5:
            use = ok
        row["n_eval"] = int(use.sum())

        row["rms_dg"] = _rms_comp(dg1[use], dg2[use])
        clean = use & ~outlier
        if clean.any():
            w_cl = 1.0 / (0.006**2 + (0.985 / sn[clean]) ** 2)
            row["wrms_dg"] = _rms_comp(dg1[clean], dg2[clean], w=w_cl)
        row["med_dg"] = float(np.median(dg_abs[use]))
        row["mean_dg1"] = float(np.mean(dg1[use]))
        row["mean_dg2"] = float(np.mean(dg2[use]))
        row["med_dlnT"] = float(np.median(dlnT[use]))
        row["mad_dlnT"] = _mad(dlnT[use])
        row["p95_dg"] = float(np.percentile(dg_abs[use], 95))
        row["p95_abs_dlnT"] = float(np.percentile(np.abs(dlnT[use]), 95))

        ok_sub = use & np.isfinite(sp).all(axis=1) & (sp[:, 2] > 0)
        if ok_sub.any():
            sdg1 = sm[ok_sub, 0] - sp[ok_sub, 0]
            sdg2 = sm[ok_sub, 1] - sp[ok_sub, 1]
            sdlnT = np.log(sm[ok_sub, 2] / sp[ok_sub, 2])
            row["rms_sub_g"] = _rms_comp(sdg1, sdg2)
            row["med_sub_dg"] = float(np.median(np.hypot(sdg1, sdg2)))
            row["med_sub_dlnT"] = float(np.median(sdlnT))
            row["mad_sub_dlnT"] = _mad(sdlnT)

            vg1 = psf0[ok_sub, 0] - sp[ok_sub, 0]
            vg2 = psf0[ok_sub, 1] - sp[ok_sub, 1]
            vlnT = np.log(psf_T[ok_sub] / sp[ok_sub, 2])
            row["rms_vs_sub_g"] = _rms_comp(vg1, vg2)
            row["med_vs_sub_g"] = float(np.median(np.hypot(vg1, vg2)))
            row["med_vs_sub_lnT"] = float(np.median(vlnT))
            row["mad_vs_sub_lnT"] = _mad(vlnT)

            sub_cl = ok_sub & ~outlier & (np.hypot(sm[:, 0] - sp[:, 0], sm[:, 1] - sp[:, 1]) < 0.10)
            if sub_cl.any():
                w_sc = 1.0 / (0.006**2 + (0.985 / sn[sub_cl]) ** 2)
                row["wrms_sub_g"] = _rms_comp(sm[sub_cl, 0] - sp[sub_cl, 0], sm[sub_cl, 1] - sp[sub_cl, 1], w=w_sc)
                row["wrms_vs_sub_g"] = _rms_comp(psf0[sub_cl, 0] - sp[sub_cl, 0], psf0[sub_cl, 1] - sp[sub_cl, 1], w=w_sc)

        for label, lo, hi in SNR_BINS:
            sel = ok & (sn >= lo) & (sn < hi)
            cnt = int(sel.sum())
            row[f"n_snr_{label}"] = cnt
            if cnt > 0:
                row[f"med_dlnT_{label}"] = float(np.median(dlnT[sel]))
                row[f"rms_dg_{label}"] = _rms_comp(dg1[sel], dg2[sel])

        rows.append(row)
    return rows


def _fval(r, k):
    v = r.get(k, np.nan)
    if v == "" or v is None:
        return np.nan
    try:
        return float(v)
    except (ValueError, TypeError):
        return np.nan


def _ival(r, k):
    v = r.get(k, 0)
    if v == "" or v is None:
        return 0
    return int(float(v))


def flag_chip(row, lim=DEFAULT_LIMITS):
    """Return list of failure reason tags for one chip row (empty list = usable)."""
    reasons = []
    if row.get("read_error"):
        return ["read_error"]
    if _ival(row, "has_psf") == 0:
        return ["missing_psf"]
    if _ival(row, "has_finite_psf") == 0:
        return ["nonfinite_psf"]
    max_g0 = _fval(row, "max_grid0")
    if np.isfinite(max_g0) and max_g0 > lim["chip_max_grid0_max"]:
        reasons.append("max_grid0")
    if _ival(row, "no_stars") == 1:
        # Dead/empty chips (e.g. HSC CCD 9) do not enter coadds; only flag if grid blew up.
        return reasons
    n_stars = _ival(row, "n_stars")
    n_eval = _ival(row, "n_eval")
    n_train = _ival(row, "n_train")
    n_mf = _ival(row, "n_mom_fail")
    if n_stars > 0 and n_mf / n_stars > lim["chip_frac_mom_fail_max"]:
        reasons.append("mom_fail")
    if n_train < lim["chip_min_train"]:
        reasons.append("few_train")
    chi2 = _fval(row, "chi2")
    if np.isfinite(chi2) and chi2 > lim["chip_chi2_max"]:
        reasons.append("chi2")
    if n_eval < lim["chip_min_eval"]:
        return reasons
    wrms = _fval(row, "wrms_dg")
    wsub = _fval(row, "wrms_sub_g")
    if np.isfinite(wrms):
        if wrms > lim["chip_wrms_dg_hard_max"]:
            reasons.append("wrms_dg")
        elif (
            wrms > lim["chip_wrms_dg_rel_max"]
            and np.isfinite(wsub)
            and wsub > 0
            and wrms > lim["chip_wrms_dg_ratio_sub_max"] * wsub
        ):
            reasons.append("wrms_dg_vs_sub")
    dlnT = _fval(row, "med_dlnT")
    if np.isfinite(dlnT) and abs(dlnT) > lim["chip_abs_med_dlnT_max"]:
        reasons.append("med_dlnT")
    madT = _fval(row, "mad_dlnT")
    madSub = _fval(row, "mad_sub_dlnT")
    if (
        np.isfinite(madT)
        and madT > lim["chip_mad_dlnT_max"]
        and np.isfinite(madSub)
        and madSub > 0
        and madT > lim["chip_mad_dlnT_ratio_sub_max"] * madSub
    ):
        reasons.append("mad_dlnT")
    return reasons


def evaluate_visit_rows(vrows, lim=DEFAULT_LIMITS):
    """Classify one visit's 104 chip rows into (visit_reasons, bad_chips_dict, summary_dict)."""
    visit = _ival(vrows[0], "visit")
    band = str(vrows[0].get("band", ""))
    reasons = []
    if any(r.get("read_error") for r in vrows):
        reasons.append("read_error")

    nonfin = sum(1 for r in vrows if _ival(r, "has_finite_psf") == 0)
    if nonfin >= lim["visit_max_nonfinite_chips"]:
        reasons.append("nonfinite_psf")

    star_rows = [r for r in vrows if _ival(r, "no_stars") == 0]
    n_star_chips = len(star_rows)
    if n_star_chips < lim["visit_min_star_chips"]:
        reasons.append("few_star_chips")

    bad_chips = {}
    for r in vrows:
        cr = flag_chip(r, lim)
        if cr:
            bad_chips[_ival(r, "chip")] = cr
    n_bad_star_chips = sum(1 for r in star_rows if _ival(r, "chip") in bad_chips)
    if n_bad_star_chips > lim["visit_max_bad_star_chips"]:
        reasons.append("many_bad_chips")

    n_train = sum(_ival(r, "n_train") for r in vrows)
    if n_train < lim["visit_min_n_train"]:
        reasons.append("few_train")

    def _med(k):
        vals = [_fval(r, k) for r in star_rows]
        vals = [x for x in vals if np.isfinite(x)]
        return float(np.median(vals)) if vals else np.nan

    wrms_dg = _med("wrms_dg")
    wrms_sub = _med("wrms_sub_g")
    ratio_sub = wrms_dg / wrms_sub if (np.isfinite(wrms_dg) and np.isfinite(wrms_sub) and wrms_sub > 0) else np.nan
    med_dlnT = _med("med_dlnT")
    mad_dlnT = _med("mad_dlnT")
    chi2 = _med("chi2")
    bf_t = _med("bf_t")
    floor_g = _med("floor_g")
    c_noise_g = _med("c_noise_g")
    sig_g1 = _med("sig_g1")
    sig_t = _med("sig_t")
    fwhm_pix = _med("fwhm_pix")
    dlnT_hi = _med("med_dlnT_hi")
    dlnT_lo = _med("med_dlnT_lo")
    snr_slope = dlnT_hi - dlnT_lo if (np.isfinite(dlnT_hi) and np.isfinite(dlnT_lo)) else np.nan

    if np.isfinite(wrms_dg) and wrms_dg > lim["visit_wrms_dg_max"]:
        reasons.append("wrms_dg")
    if (
        np.isfinite(wrms_dg) and wrms_dg > lim["visit_ratio_sub_min_wrms"]
        and np.isfinite(ratio_sub) and ratio_sub > lim["visit_ratio_sub_max"]
    ):
        reasons.append("worse_than_subaru")
    if np.isfinite(med_dlnT) and abs(med_dlnT) > lim["visit_abs_med_dlnT_max"]:
        reasons.append("med_dlnT")
    if np.isfinite(mad_dlnT) and mad_dlnT > lim["visit_mad_dlnT_max"]:
        reasons.append("mad_dlnT")
    if np.isfinite(chi2) and chi2 > lim["visit_chi2_max"]:
        reasons.append("chi2")
    lo_bf, hi_bf = lim["visit_bf_t_range"]
    if np.isfinite(bf_t) and not (lo_bf <= bf_t <= hi_bf):
        reasons.append("bf_t")
    if np.isfinite(floor_g) and floor_g > lim["visit_floor_g_max"]:
        reasons.append("floor_g")
    lo_cn, hi_cn = lim["visit_c_noise_g_range"]
    if np.isfinite(c_noise_g) and not (lo_cn <= c_noise_g <= hi_cn):
        reasons.append("c_noise_g")
    if np.isfinite(sig_g1) and sig_g1 > lim["visit_sig_g1_max"]:
        reasons.append("sig_g1")
    if np.isfinite(sig_t) and sig_t > lim["visit_sig_t_max"]:
        reasons.append("sig_t")
    lo_fw, hi_fw = lim["visit_fwhm_pix_range"]
    if np.isfinite(fwhm_pix) and not (lo_fw <= fwhm_pix <= hi_fw):
        reasons.append("fwhm_pix")
    if np.isfinite(snr_slope) and abs(snr_slope) > lim["visit_abs_snr_slope_max"]:
        reasons.append("snr_slope")

    summary = dict(
        visit=visit, band=band, usable=int(len(reasons) == 0),
        reasons=";".join(reasons),
        n_star_chips=n_star_chips, n_bad_chips=n_bad_star_chips, n_train=n_train,
        fwhm_pix=fwhm_pix, wrms_dg=wrms_dg, wrms_sub_g=wrms_sub, ratio_sub=ratio_sub,
        med_dlnT=med_dlnT, mad_dlnT=mad_dlnT, chi2=chi2, bf_t=bf_t,
        floor_g=floor_g, c_noise_g=c_noise_g, sig_g1=sig_g1, sig_t=sig_t, snr_slope=snr_slope,
    )
    return reasons, bad_chips, summary


def discover_visits(root):
    """Find (psf_path, stars_path) pairs under ``root`` (flat or visit_NNNNNNN/ subdirs)."""
    root = Path(root)
    pairs = []
    for p in sorted(root.glob("[0-9]*.npz")):
        if p.name.endswith("_stars.npz"):
            continue
        s = p.with_name(f"{p.stem}_stars.npz")
        if s.exists():
            pairs.append((p, s))
    for d in sorted(root.glob("visit_*")):
        if not d.is_dir():
            continue
        for p in sorted(d.glob("[0-9]*.npz")):
            if p.name.endswith("_stars.npz"):
                continue
            s = p.with_name(f"{p.stem}_stars.npz")
            if s.exists():
                pairs.append((p, s))
    return pairs


def _worker(args):
    psf_path, stars_path, band_hint = args
    t0 = time.time()
    rows = measure_visit(psf_path, stars_path, band_hint)
    return psf_path.stem, time.time() - t0, rows


def _fmt(v):
    if isinstance(v, (float, np.floating)):
        return "" if not np.isfinite(v) else f"{v:.6g}"
    return str(v)


def write_rows(out_path, rows, cols=COLUMNS):
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_name(f".{out_path.name}.part")
    opener = gzip.open if out_path.suffix == ".gz" else open
    with opener(tmp, "wt", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for r in rows:
            w.writerow([_fmt(r[k]) for k in cols])
    os.replace(tmp, out_path)


def cmd_measure(args):
    if args.psf and args.stars:
        pairs = [(Path(args.psf), Path(args.stars))]
    elif args.dir:
        pairs = discover_visits(args.dir)
    else:
        raise SystemExit("Give --dir or both --psf and --stars")

    if args.shard:
        idx, total = (int(x) for x in args.shard.split("/"))
        pairs = pairs[idx::total]

    if not pairs:
        print("No visit pairs found.", flush=True)
        return

    t0 = time.time()
    all_rows = []
    work = [(p, s, args.band) for p, s in pairs]
    if args.workers > 1:
        with ProcessPoolExecutor(args.workers) as pool:
            for stem, dt, rows in pool.map(_worker, work):
                all_rows.extend(rows)
    else:
        for item in work:
            stem, dt, rows = _worker(item)
            all_rows.extend(rows)

    write_rows(args.out, all_rows)
    elapsed = time.time() - t0
    print(
        f"Measured {len(pairs)} visits ({len(all_rows)} chip rows) in {elapsed:.1f} s "
        f"({elapsed / len(pairs):.2f} s/visit wall, {elapsed * args.workers / len(pairs):.2f} core-s/visit) -> {args.out}",
        flush=True,
    )


def cmd_decide(args):
    lim = dict(DEFAULT_LIMITS)
    if args.limits:
        lim.update(json.loads(Path(args.limits).read_text()))

    by_visit = defaultdict(list)
    for inp in args.tables:
        p = Path(inp)
        opener = gzip.open if p.suffix == ".gz" else open
        with opener(p, "rt", newline="") as f:
            for r in csv.DictReader(f):
                by_visit[(r["band"], int(r["visit"]))].append(r)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    bad_visits, bad_chips, summaries = [], [], []
    tot_star_chips = 0
    excl_star_chips = 0

    for (band, visit), vrows in sorted(by_visit.items()):
        reasons, bchips, summ = evaluate_visit_rows(vrows, lim)
        summaries.append(summ)
        n_sc = summ["n_star_chips"]
        tot_star_chips += n_sc
        if reasons:
            bad_visits.append((visit, band, ";".join(reasons)))
            excl_star_chips += n_sc
        else:
            for cid, cr in sorted(bchips.items()):
                bad_chips.append((visit, cid, band, ";".join(cr)))
                excl_star_chips += 1

    v_path = out_dir / "exclude_visits.txt"
    with open(v_path, "w") as f:
        f.write("# visit  # band  reasons\n")
        for v, b, rs in bad_visits:
            f.write(f"{v}  # {b}  {rs}\n")

    c_path = out_dir / "exclude_chips.txt"
    with open(c_path, "w") as f:
        f.write("# visit chip  # band  reasons\n")
        for v, c, b, rs in bad_chips:
            f.write(f"{v} {c}  # {b}  {rs}\n")

    s_cols = list(summaries[0].keys()) if summaries else []
    if summaries:
        write_rows(out_dir / "visit_summary.csv", summaries, cols=s_cols)

    n_vis = len(by_visit)
    sky_frac = 100.0 * excl_star_chips / max(tot_star_chips, 1)
    print(
        f"Decided {n_vis} visits ({tot_star_chips} star-chips): "
        f"{len(bad_visits)} bad visits ({100*len(bad_visits)/max(n_vis,1):.2f}%), "
        f"{len(bad_chips)} bad single chips on good visits "
        f"-> total chip-sky cost {sky_frac:.3f}%",
        flush=True,
    )


def cmd_one(args):
    lim = dict(DEFAULT_LIMITS)
    if args.limits:
        lim.update(json.loads(Path(args.limits).read_text()))
    rows = measure_visit(args.psf, args.stars)
    reasons, bchips, summ = evaluate_visit_rows(rows, lim)
    verdict = "USABLE" if not reasons else f"EXCLUDE ({'; '.join(reasons)})"
    print(
        f"{summ['band']}{summ['visit']}: {verdict} | "
        f"wrms_dg={summ['wrms_dg']:.4f} (sub={summ['wrms_sub_g']:.4f}) "
        f"med_dlnT={summ['med_dlnT']:+.4f} mad_dlnT={summ['mad_dlnT']:.4f} "
        f"bf_t={summ['bf_t']:+.4f} fwhm={summ['fwhm_pix']:.2f} "
        f"bad_chips={len(bchips)}/{summ['n_star_chips']}",
        flush=True,
    )
    for cid, cr in sorted(bchips.items()):
        print(f"  chip {cid:3d}: {'; '.join(cr)}", flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)

    m = sub.add_parser("measure", help="Measure per-chip diagnostics for one or more visits")
    m.add_argument("--dir", help="Directory containing <visit>.npz and <visit>_stars.npz")
    m.add_argument("--psf", help="Single <visit>.npz file")
    m.add_argument("--stars", help="Single <visit>_stars.npz file")
    m.add_argument("--band", default="", help="Fallback band label if PSF cannot be read")
    m.add_argument("--out", required=True, help="Output CSV or CSV.GZ path")
    m.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 1)))
    m.add_argument("--shard", default="", help="Optional I/M shard slice (0-indexed)")

    d = sub.add_parser("decide", help="Apply limits to measured chip table(s) and write exclusion lists")
    d.add_argument("tables", nargs="+", help="One or more measured CSV / CSV.GZ tables")
    d.add_argument("--out-dir", required=True, help="Output directory for exclude_visits.txt, exclude_chips.txt, visit_summary.csv")
    d.add_argument("--limits", default="", help="Optional JSON file overriding DEFAULT_LIMITS")

    o = sub.add_parser("one", help="Check a single visit and print its verdict")
    o.add_argument("psf", help="<visit>.npz")
    o.add_argument("stars", help="<visit>_stars.npz")
    o.add_argument("--limits", default="", help="Optional JSON file overriding DEFAULT_LIMITS")

    args = ap.parse_args(argv)
    if args.cmd == "measure":
        cmd_measure(args)
    elif args.cmd == "decide":
        cmd_decide(args)
    elif args.cmd == "one":
        cmd_one(args)


if __name__ == "__main__":
    main()
