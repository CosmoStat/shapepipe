"""Fit the 1D ``r_0`` and 2D ``(r_0, u - r)`` galaxy PSF colour lookup tables
from five-band own-colour shear galaxies in finished ``final_cat-*.hdf5`` tiles.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import re
import time
from pathlib import Path
from typing import Iterable

import h5py
import numpy as np

from shapepipe.modules.jax_psf_package.colour_term import (
    GALAXY_MAG_BLN_HSC_G,
    GALAXY_MAG_BLN_HSC_Z,
    GALAXY_MAG_KNOTS,
    GALAXY_UR_BSOFT_R,
    GALAXY_UR_BSOFT_U,
    MEAN_GALAXY_BLN_HSC_G,
    MEAN_GALAXY_BLN_HSC_Z,
    asinh_magnitude,
)
from shapepipe.modules.tractor_package.constants import EXT_COEFF

DEFAULT_R0_KNOTS = np.asarray(GALAXY_MAG_KNOTS, dtype=np.float64)
DEFAULT_UR_KNOTS = np.array(
    [-0.3, 0.2, 0.6, 0.9, 1.2, 1.5, 1.8, 2.2, 2.7, 3.3, 4.2], dtype=np.float64
)
SHEAR_MASKS = ("MASK_4_Stars", "MASK_8_Manual", "MASK_1024_Maximask", "MASK_64_r")
SIGMA_INT_SHEAR = 0.27
RIDGE_1D, RIDGE_2D_PRIOR, RIDGE_2D_SMOOTH = 1e-6, 1e-3, 3e-4
import tael._galaxy_colour_tables as _tael_colour_tables

DEFAULT_TABLES_MODULE = Path(_tael_colour_tables.__file__).resolve()
_TILE_RE = re.compile(r"final_cat-([^/]+)\.hdf5$")
_REQUIRED = (
    "MAG_AUTO", "B_LN", "V_DCR",
    "NGMIX_FLAGS_NOSHEAR", "NGMIX_G1_NOSHEAR", "NGMIX_G2_NOSHEAR",
    "NGMIX_G1_ERR_NOSHEAR", "NGMIX_G2_ERR_NOSHEAR",
    "NGMIX_T_NOSHEAR", "NGMIX_T_PSF_ORIG_NOSHEAR", *SHEAR_MASKS,
)
_WANTED = (
    *_REQUIRED, "OBJECT_ID", "EXTINCTION_r", "EBV", "B_LN_HSC_G", "B_LN_HSC_Z",
    "PSF_COLOUR_OWN", "CHROM_VALID", "NBAND",
    "NGMIX_SNR_R_NOSHEAR", "NGMIX_SNR_NOSHEAR",
    "FLUX_SW_u", "FLUX_SW_r", "FLUXERR_SW_u", "FLUXERR_SW_r",
    "OK_u", "OK_g", "OK_r", "OK_i", "OK_z", "OK_z2",
)


def discover_final_cats(
    run_dirs: Iterable[Path] = (), catalogues: Iterable[Path] = ()
) -> list[Path]:
    """Return sorted, deduplicated ``final_cat-*.hdf5`` paths across inputs."""
    by_key: dict[str, Path] = {}
    globs = (
        "products/tiles/*/*/final_cat-*.hdf5",
        "*/products/tiles/*/*/final_cat-*.hdf5",
        "tiles/*/*/final_cat-*.hdf5",
        "final_cat-*.hdf5",
    )

    def _add(paths: Iterable[Path]) -> int:
        n = 0
        for p in map(Path, paths):
            m = _TILE_RE.search(p.name)
            by_key[m.group(1) if m else str(p.resolve())] = p
            n += 1
        return n

    _add(catalogues)
    for root in map(Path, run_dirs):
        if sum(_add(sorted(root.glob(pat))) for pat in globs) == 0:
            _add(sorted(root.rglob("final_cat-*.hdf5")))
    return [by_key[k] for k in sorted(by_key)]


def _accum_1d(
    x: np.ndarray, ys: tuple[np.ndarray, ...], w: np.ndarray, knots: np.ndarray
) -> tuple[np.ndarray, list[np.ndarray]]:
    m = len(knots)
    xc = np.clip(x, knots[0], knots[-1])
    i = np.clip(np.searchsorted(knots, xc, side="right") - 1, 0, m - 2)
    t = (xc - knots[i]) / (knots[i + 1] - knots[i])
    w0, w1 = 1.0 - t, t
    A = np.zeros((m, m), dtype=np.float64)
    np.add.at(A, (i, i), w * w0 * w0)
    np.add.at(A, (i, i + 1), w * w0 * w1)
    np.add.at(A, (i + 1, i), w * w1 * w0)
    np.add.at(A, (i + 1, i + 1), w * w1 * w1)
    rhs = []
    for y in ys:
        r = np.zeros(m, dtype=np.float64)
        np.add.at(r, i, w * w0 * y)
        np.add.at(r, i + 1, w * w1 * y)
        rhs.append(r)
    return A, rhs


def _accum_2d(
    x1: np.ndarray, x2: np.ndarray, y_b: np.ndarray, y_v: np.ndarray,
    w: np.ndarray, k1: np.ndarray, k2: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n1, n2 = len(k1), len(k2)
    p = n1 * n2
    c1, c2 = np.clip(x1, k1[0], k1[-1]), np.clip(x2, k2[0], k2[-1])
    i1 = np.clip(np.searchsorted(k1, c1, side="right") - 1, 0, n1 - 2)
    i2 = np.clip(np.searchsorted(k2, c2, side="right") - 1, 0, n2 - 2)
    t1 = (c1 - k1[i1]) / (k1[i1 + 1] - k1[i1])
    t2 = (c2 - k2[i2]) / (k2[i2 + 1] - k2[i2])
    j00 = i1 * n2 + i2
    js = (j00, j00 + 1, j00 + n2, j00 + n2 + 1)
    bs = ((1 - t1) * (1 - t2), (1 - t1) * t2, t1 * (1 - t2), t1 * t2)
    A = np.zeros((p, p), dtype=np.float64)
    rb = np.zeros(p, dtype=np.float64)
    rv = np.zeros(p, dtype=np.float64)
    for a in range(4):
        wa = w * bs[a]
        rb += np.bincount(js[a], weights=wa * y_b, minlength=p)
        rv += np.bincount(js[a], weights=wa * y_v, minlength=p)
        for b in range(a, 4):
            v = np.bincount(js[a] * p + js[b], weights=wa * bs[b], minlength=p * p).reshape(p, p)
            A += v if a == b else v + v.T
    return A, rb, rv


def solve_1d_table(A: np.ndarray, rhs: np.ndarray, wsum: float, y_mean: float) -> np.ndarray:
    A_reg = A.copy()
    lam = RIDGE_1D * max(wsum, 1.0)
    A_reg[np.diag_indices_from(A_reg)] += lam
    return np.linalg.solve(A_reg, rhs + lam * y_mean)


def solve_2d_table(
    A: np.ndarray, rhs: np.ndarray, wsum: float, n1: int, n2: int, prior_1d: np.ndarray
) -> np.ndarray:
    p = n1 * n2
    prior = np.repeat(np.asarray(prior_1d, dtype=np.float64), n2)
    A_reg, r_reg = A.copy(), rhs.copy()
    lam_p = RIDGE_2D_PRIOR * max(wsum, 1.0) / p
    A_reg[np.diag_indices(p)] += lam_p
    r_reg += lam_p * prior
    lam_s = RIDGE_2D_SMOOTH * max(wsum, 1.0) / p
    edges = [(a * n2 + b, a * n2 + b + 1) for a in range(n1) for b in range(n2 - 1)]
    edges += [(a * n2 + b, (a + 1) * n2 + b) for a in range(n1 - 1) for b in range(n2)]
    for u, v in edges:
        A_reg[u, u] += lam_s
        A_reg[v, v] += lam_s
        A_reg[u, v] -= lam_s
        A_reg[v, u] -= lam_s
        duv = prior[u] - prior[v]
        r_reg[u] += lam_s * duv
        r_reg[v] -= lam_s * duv
    return np.linalg.solve(A_reg, r_reg).reshape(n1, n2)


def _five_band_mask(d: dict[str, np.ndarray], path: Path) -> np.ndarray:
    n = len(d["MAG_AUTO"])
    if all(f"OK_{b}" in d for b in ("u", "g", "r", "i")) and ("OK_z" in d or "OK_z2" in d):
        ok_z = d["OK_z"].astype(bool) if "OK_z" in d else np.zeros(n, dtype=bool)
        ok_z2 = d["OK_z2"].astype(bool) if "OK_z2" in d else np.zeros(n, dtype=bool)
        return (
            d["OK_u"].astype(bool) & d["OK_g"].astype(bool)
            & d["OK_r"].astype(bool) & d["OK_i"].astype(bool) & (ok_z | ok_z2)
        )
    if any(f"OK_{b}" in d for b in ("u", "g", "r", "i", "z", "z2")):
        return np.zeros(n, dtype=bool)
    if "NBAND" in d:
        return np.asarray(d["NBAND"] >= 5, dtype=bool)
    raise KeyError(f"{path} lacks OK_* and NBAND columns for five-band filtering")


def _select_shear(d: dict[str, np.ndarray], require_five_band: bool, path: Path) -> np.ndarray:
    missing = [c for c in _REQUIRED if c not in d]
    snr_col = "NGMIX_SNR_R_NOSHEAR" if "NGMIX_SNR_R_NOSHEAR" in d else (
        "NGMIX_SNR_NOSHEAR" if "NGMIX_SNR_NOSHEAR" in d else None
    )
    own_col = "PSF_COLOUR_OWN" if "PSF_COLOUR_OWN" in d else (
        "CHROM_VALID" if "CHROM_VALID" in d else None
    )
    if snr_col is None:
        missing.append("NGMIX_SNR_R_NOSHEAR|NGMIX_SNR_NOSHEAR")
    if own_col is None:
        missing.append("PSF_COLOUR_OWN|CHROM_VALID")
    if missing:
        raise KeyError(f"{path} is missing required columns: {', '.join(missing)}")

    sel = _five_band_mask(d, path) if require_five_band else np.ones(len(d["MAG_AUTO"]), dtype=bool)
    if not np.any(sel):
        return sel
    for m in SHEAR_MASKS:
        sel &= ~d[m].astype(bool)
    sel &= d["NGMIX_FLAGS_NOSHEAR"] == 0
    sel &= np.hypot(d["NGMIX_G1_NOSHEAR"], d["NGMIX_G2_NOSHEAR"]) < 1.0
    snr = d[snr_col].astype(np.float64)
    sel &= (snr > 7.0) & (snr < 500.0)
    tr = d["NGMIX_T_NOSHEAR"].astype(np.float64) / np.maximum(
        d["NGMIX_T_PSF_ORIG_NOSHEAR"].astype(np.float64), 1e-9
    )
    sel &= (tr > 0.2) & (tr < 9.0)
    mag = d["MAG_AUTO"].astype(np.float64)
    sel &= np.isfinite(mag) & (mag > 15.0) & (mag < 28.0)
    sel &= (d[own_col] == 1) if own_col == "PSF_COLOUR_OWN" else d[own_col].astype(bool)
    return sel & np.isfinite(d["B_LN"]) & np.isfinite(d["V_DCR"])


def _recompute_moments(path: Path, d: dict[str, np.ndarray], sel: np.ndarray, bundle) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Recompute (B_LN, V_DCR, B_LN_HSC_G, B_LN_HSC_Z) for selected rows from tractor_phot-<tile>.parquet."""
    import pyarrow.parquet as pq
    from shapepipe.modules.frostz_package import BANDS

    m = _TILE_RE.search(path.name)
    tr_path = path.parent / f"tractor_phot-{m.group(1)}.parquet"
    cols = ["OBJECT_ID", "FLUX_GAAP_r"] + [f"{p}_{b}" for p in ("FLUX_SW", "FLUXERR_SW", "OK") for b in BANDS]
    tr = pq.read_table(tr_path, columns=cols).to_pandas().set_index("OBJECT_ID")
    sub = tr.reindex(d["OBJECT_ID"][sel])
    flux = np.column_stack([sub[f"FLUX_SW_{b}"].values for b in BANDS]).astype(np.float64)
    err = np.column_stack([sub[f"FLUXERR_SW_{b}"].values for b in BANDS]).astype(np.float64)
    ok = np.column_stack([sub[f"OK_{b}"].fillna(False).values.astype(bool) for b in BANDS])
    ok &= np.isfinite(flux) & np.isfinite(err) & (err > 0)
    fg = sub["FLUX_GAAP_r"].values.astype(np.float64)
    fr = np.where(ok[:, 2] & np.isfinite(fg) & (fg > 0), fg, flux[:, 2])
    mag = 23.9 - 2.5 * np.log10(np.maximum(np.where(np.isfinite(fr) & (fr > 0), fr, 1e-9), 1e-9))
    res = bundle.fit(flux, err, ok, mag, backend="cpu", n_workers=1)
    return (
        res["B_LN"].astype(np.float64),
        res["V_DCR"].astype(np.float64),
        res["B_LN_HSC_G"].astype(np.float64),
        res["B_LN_HSC_Z"].astype(np.float64),
    )


def fit_from_catalogues(
    cat_paths: list[Path],
    *,
    no_dust: bool = False,
    r0_knots: np.ndarray = DEFAULT_R0_KNOTS,
    ur_knots: np.ndarray = DEFAULT_UR_KNOTS,
    b_soft_u: float | None = None,
    b_soft_r: float | None = None,
    require_five_band: bool = True,
    weights: Path | None = None,
    n_cv_folds: int = 5,
    n_workers: int = 4,
) -> dict:
    """Stream ``final_cat-*.hdf5`` tiles and fit the 1D ``r_0`` and 2D ``(r_0, u-r)`` tables."""
    if not cat_paths:
        raise ValueError("No final_cat HDF5 files found.")

    r0_k, ur_k = np.asarray(r0_knots, np.float64), np.asarray(ur_knots, np.float64)
    n1, n2, p2 = len(r0_k), len(ur_k), len(r0_k) * len(ur_k)
    bu = GALAXY_UR_BSOFT_U if b_soft_u is None else float(b_soft_u)
    br = GALAXY_UR_BSOFT_R if b_soft_r is None else float(b_soft_r)
    if b_soft_u is None or b_soft_r is None:
        med_u, med_r = [], []
        for p in cat_paths[:: max(1, len(cat_paths) // 25)]:
            with h5py.File(p, "r") as f:
                for band, out_l in (("u", med_u), ("r", med_r)):
                    if f"FLUXERR_SW_{band}" in f and f"OK_{band}" in f:
                        ev = f[f"FLUXERR_SW_{band}"][:].astype(np.float64)
                        ov = f[f"OK_{band}"][:].astype(bool) & np.isfinite(ev) & (ev > 0)
                        if np.any(ov):
                            out_l.append(float(np.median(ev[ov])))
        if b_soft_u is None and med_u:
            bu = float(np.median(med_u))
        if b_soft_r is None and med_r:
            br = float(np.median(med_r))

    bundle = None
    if weights is not None:
        from shapepipe.modules.frostz_package import FrostzBundle
        bundle = FrostzBundle(weights)

    def _process(args_ti: tuple[int, Path]):
        ti, path = args_ti
        with h5py.File(path, "r") as f:
            d = {c: f[c][:] for c in _WANTED if c in f}
        if "MAG_AUTO" not in d or len(d["MAG_AUTO"]) == 0:
            return None
        if require_five_band and ("B_LN" not in d or "V_DCR" not in d):
            return None
        sel = _select_shear(d, require_five_band, path)
        if not np.any(sel):
            return None

        mag = d["MAG_AUTO"][sel].astype(np.float64)
        if no_dust:
            ext_r = np.zeros(len(mag), dtype=np.float64)
        elif "EXTINCTION_r" in d:
            ext_r = np.clip(np.nan_to_num(d["EXTINCTION_r"][sel].astype(np.float64)), 0.0, 5.0)
        elif "EBV" in d:
            ext_r = EXT_COEFF["r"] * np.clip(np.nan_to_num(d["EBV"][sel].astype(np.float64)), 0.0, 2.0)
        else:
            raise ValueError(f"{path} lacks EXTINCTION_r and EBV; pass --no-dust for dust-free sims.")

        e1 = d["NGMIX_G1_ERR_NOSHEAR"][sel].astype(np.float64)
        e2 = d["NGMIX_G2_ERR_NOSHEAR"][sel].astype(np.float64)
        sig2 = 0.5 * (e1 * e1 + e2 * e2)
        ok_w = np.isfinite(sig2) & (sig2 >= 0.0)
        w = np.where(ok_w, 1.0 / (SIGMA_INT_SHEAR**2 + np.where(ok_w, sig2, 0.0)), 0.0)
        gw = w > 0.0
        if not np.any(gw):
            return None

        if bundle is not None:
            b_ln, v_dcr, b_g, b_z = _recompute_moments(path, d, sel, bundle)
            b_ln, v_dcr, b_g, b_z = b_ln[gw], v_dcr[gw], b_g[gw], b_z[gw]
            ok_m = np.isfinite(b_ln) & np.isfinite(v_dcr)
            if not np.any(ok_m):
                return None
            r0, w = (mag - ext_r)[gw][ok_m], w[gw][ok_m]
            b_ln, v_dcr, b_g, b_z = b_ln[ok_m], v_dcr[ok_m], b_g[ok_m], b_z[ok_m]
            gw_idx = np.flatnonzero(sel)[gw][ok_m]
        else:
            r0, w = (mag - ext_r)[gw], w[gw]
            b_ln = d["B_LN"][sel].astype(np.float64)[gw]
            v_dcr = d["V_DCR"][sel].astype(np.float64)[gw]
            b_g = d["B_LN_HSC_G"][sel].astype(np.float64)[gw] if "B_LN_HSC_G" in d else None
            b_z = d["B_LN_HSC_Z"][sel].astype(np.float64)[gw] if "B_LN_HSC_Z" in d else None
            gw_idx = np.flatnonzero(sel)[gw]

        a1, (rb1, rv1) = _accum_1d(r0, (b_ln, v_dcr), w, r0_k)
        g_pack = None
        if b_g is not None and np.any(np.isfinite(b_g)):
            mg = np.isfinite(b_g)
            ag, (rbg,) = _accum_1d(r0[mg], (b_g[mg],), w[mg], r0_k)
            g_pack = (ag, rbg, float(w[mg].sum()), float((w[mg] * b_g[mg]).sum()))
        z_pack = None
        if b_z is not None and np.any(np.isfinite(b_z)):
            mz = np.isfinite(b_z)
            az, (rbz,) = _accum_1d(r0[mz], (b_z[mz],), w[mz], r0_k)
            z_pack = (az, rbz, float(w[mz].sum()), float((w[mz] * b_z[mz]).sum()))

        ur_pack = None
        if "FLUX_SW_u" in d and "FLUX_SW_r" in d:
            fu, fr = d["FLUX_SW_u"][gw_idx].astype(np.float64), d["FLUX_SW_r"][gw_idx].astype(np.float64)
            ok_ur = np.isfinite(fu) & np.isfinite(fr)
            if "OK_u" in d:
                ok_ur &= d["OK_u"][gw_idx].astype(bool)
            if "OK_r" in d:
                ok_ur &= d["OK_r"][gw_idx].astype(bool)
            if np.any(ok_ur):
                col = np.clip(asinh_magnitude(fu[ok_ur], bu) - asinh_magnitude(fr[ok_ur], br), -4.0, 6.0)
                w2, b2, v2 = w[ok_ur], b_ln[ok_ur], v_dcr[ok_ur]
                a2, rb2, rv2 = _accum_2d(r0[ok_ur], col, b2, v2, w2, r0_k, ur_k)
                ur_pack = (a2, rb2, rv2, float(w2.sum()), float((w2 * b2).sum()), float((w2 * b2 * b2).sum()), int(ok_ur.sum()))

        return (ti, a1, rb1, rv1, float(w.sum()), float((w * b_ln).sum()), float((w * v_dcr).sum()), float((w * b_ln * b_ln).sum()), len(w), ur_pack, g_pack, z_pack)

    A1, rb1, rv1 = np.zeros((n1, n1)), np.zeros(n1), np.zeros(n1)
    Ag, rbg = np.zeros((n1, n1)), np.zeros(n1)
    Az, rbz = np.zeros((n1, n1)), np.zeros(n1)
    A2, rb2, rv2 = np.zeros((p2, p2)), np.zeros(p2), np.zeros(p2)
    w1 = wb1 = wv1 = wb2_1 = wg = wbg = wz = wbz = w2 = wb2 = wb2_2 = 0.0
    n_tiles = n_gal = n_ur = 0
    kf = max(0, int(n_cv_folds))
    folds = [{"A1": np.zeros((n1, n1)), "rb1": np.zeros(n1), "A2": np.zeros((p2, p2)), "rb2": np.zeros(p2),
              "w1": 0.0, "wb1": 0.0, "wb2_1": 0.0, "w2": 0.0, "wb2": 0.0, "wb2_2": 0.0} for _ in range(kf)]

    indexed = list(enumerate(cat_paths))
    it = ThreadPoolExecutor(max_workers=max(1, n_workers)).map(_process, indexed) if n_workers > 1 and len(indexed) > 1 else map(_process, indexed)
    for item in it:
        if item is None:
            continue
        ti, a1_t, rb1_t, rv1_t, ws_t, wb_t, wv_t, wb2_t, ng_t, ur_p, g_p, z_p = item
        A1 += a1_t; rb1 += rb1_t; rv1 += rv1_t
        w1 += ws_t; wb1 += wb_t; wv1 += wv_t; wb2_1 += wb2_t
        n_tiles += 1; n_gal += ng_t
        if kf >= 2:
            fs = folds[ti % kf]
            fs["A1"] += a1_t; fs["rb1"] += rb1_t; fs["w1"] += ws_t; fs["wb1"] += wb_t; fs["wb2_1"] += wb2_t
        if g_p is not None:
            Ag += g_p[0]; rbg += g_p[1]; wg += g_p[2]; wbg += g_p[3]
        if z_p is not None:
            Az += z_p[0]; rbz += z_p[1]; wz += z_p[2]; wbz += z_p[3]
        if ur_p is not None:
            A2 += ur_p[0]; rb2 += ur_p[1]; rv2 += ur_p[2]
            w2 += ur_p[3]; wb2 += ur_p[4]; wb2_2 += ur_p[5]; n_ur += ur_p[6]
            if kf >= 2:
                fs = folds[ti % kf]
                fs["A2"] += ur_p[0]; fs["rb2"] += ur_p[1]; fs["w2"] += ur_p[3]; fs["wb2"] += ur_p[4]; fs["wb2_2"] += ur_p[5]

    if n_gal == 0:
        raise ValueError("No eligible own-colour shear galaxies found in inputs.")

    mean_b, mean_v = wb1 / w1, wv1 / w1
    mag_b, mag_v = solve_1d_table(A1, rb1, w1, mean_b), solve_1d_table(A1, rv1, w1, mean_v)
    hsc_g_fitted = wg > 0.0
    mean_g = wbg / wg if hsc_g_fitted else float(MEAN_GALAXY_BLN_HSC_G)
    mag_g = solve_1d_table(Ag, rbg, wg, mean_g) if hsc_g_fitted else np.interp(r0_k, GALAXY_MAG_KNOTS, GALAXY_MAG_BLN_HSC_G)
    hsc_z_fitted = wz > 0.0
    mean_z = wbz / wz if hsc_z_fitted else float(MEAN_GALAXY_BLN_HSC_Z)
    mag_z = solve_1d_table(Az, rbz, wz, mean_z) if hsc_z_fitted else np.interp(r0_k, GALAXY_MAG_KNOTS, GALAXY_MAG_BLN_HSC_Z)
    ur_b = solve_2d_table(A2, rb2, w2, n1, n2, mag_b) if n_ur > 0 else np.repeat(mag_b[:, None], n2, axis=1)
    ur_v = solve_2d_table(A2, rv2, w2, n1, n2, mag_v) if n_ur > 0 else np.repeat(mag_v[:, None], n2, axis=1)

    cv = {}
    active = [f for f in folds if f["w1"] > 0]
    if len(active) >= 2:
        sd1 = s1 = we1 = wb1e = wb21e = sd2 = s2 = we2 = wb2e = wb22e = 0.0
        for fs in active:
            if w1 - fs["w1"] <= 0:
                continue
            th1 = solve_1d_table(A1 - fs["A1"], rb1 - fs["rb1"], w1 - fs["w1"], (wb1 - fs["wb1"]) / (w1 - fs["w1"]))
            sd1 += float(np.sum(fs["A1"] @ th1) - fs["wb1"])
            s1 += max(float(th1 @ (fs["A1"] @ th1) - 2 * (th1 @ fs["rb1"]) + fs["wb2_1"]), 0.0)
            we1 += fs["w1"]; wb1e += fs["wb1"]; wb21e += fs["wb2_1"]
            if fs["w2"] > 0 and w2 - fs["w2"] > 0:
                th2 = solve_2d_table(A2 - fs["A2"], rb2 - fs["rb2"], w2 - fs["w2"], n1, n2, th1).ravel()
                sd2 += float(np.sum(fs["A2"] @ th2) - fs["wb2"])
                s2 += max(float(th2 @ (fs["A2"] @ th2) - 2 * (th2 @ fs["rb2"]) + fs["wb2_2"]), 0.0)
                we2 += fs["w2"]; wb2e += fs["wb2"]; wb22e += fs["wb2_2"]
        if we1 > 0:
            v1 = max(wb21e / we1 - (wb1e / we1) ** 2, 1e-18)
            cv["1d_r0"] = {"dB_mean_e3": 1e3 * sd1 / we1, "dB_rms_e3": 1e3 * float(np.sqrt(s1 / we1)), "R2_B": 1.0 - (s1 / we1) / v1}
        if we2 > 0:
            v2 = max(wb22e / we2 - (wb2e / we2) ** 2, 1e-18)
            cv["2d_r0_ur"] = {"dB_mean_e3": 1e3 * sd2 / we2, "dB_rms_e3": 1e3 * float(np.sqrt(s2 / we2)), "R2_B": 1.0 - (s2 / we2) / v2}

    return {
        "n_tiles": n_tiles, "n_galaxies": n_gal, "n_galaxies_ur": n_ur,
        "require_five_band": require_five_band, "dust_corrected": not no_dust,
        "hsc_g_fitted": hsc_g_fitted, "hsc_z_fitted": hsc_z_fitted,
        "mean_galaxy_bln_644": mean_b, "mean_galaxy_vdcr": mean_v,
        "mean_galaxy_bln_hsc_g": mean_g, "mean_galaxy_bln_hsc_z": mean_z,
        "galaxy_mag_knots": r0_k.tolist(), "galaxy_mag_bln": mag_b.tolist(),
        "galaxy_mag_vdcr": mag_v.tolist(), "galaxy_mag_bln_hsc_g": mag_g.tolist(),
        "galaxy_mag_bln_hsc_z": mag_z.tolist(),
        "galaxy_ur_colour_knots": ur_k.tolist(), "galaxy_ur_bsoft_u": bu, "galaxy_ur_bsoft_r": br,
        "galaxy_ur_bln": ur_b.tolist(), "galaxy_ur_vdcr": ur_v.tolist(), "cv": cv,
    }


def render_tables_module(fit: dict) -> str:
    """Format fitted 1D and 2D galaxy colour tables as a Python source module."""
    f1 = lambda vals, p: ", ".join(f"{v:.{p}f}" for v in vals)
    f2 = lambda rows, p: "\n".join(f"        [{f1(row, p)}]," for row in rows)
    return (
        '"""Empirical r-band and Subaru g, z galaxy PSF spectral-moment lookup tables.\n\n'
        f"Fitted by ``shapepipe.modules.frostz_package.fit_colour_relation`` on\n"
        f"{fit['n_tiles']} tiles ({fit['n_galaxies']:,} shear galaxies; {fit['n_galaxies_ur']:,} with u, r)\n"
        'against dereddened Kron ``r_0`` and Tractor ``u - r`` luptitude colour on ``LAM_REF_NM = 644.20 nm``.\n'
        '"""\n\nfrom __future__ import annotations\n\nimport numpy as np\n\n'
        f"MEAN_GALAXY_BLN_644: float = {fit['mean_galaxy_bln_644']:.6f}\n"
        f"MEAN_GALAXY_VDCR: float = {fit['mean_galaxy_vdcr']:.7f}\n"
        f"MEAN_GALAXY_BLN_HSC_G: float = {fit['mean_galaxy_bln_hsc_g']:.5f}\n"
        f"MEAN_GALAXY_BLN_HSC_Z: float = {fit['mean_galaxy_bln_hsc_z']:.5f}\n\n"
        f"GALAXY_MAG_KNOTS = np.array(\n    [{f1(fit['galaxy_mag_knots'], 4)}],\n    dtype=np.float64,\n)\n"
        f"GALAXY_MAG_BLN = np.array(\n    [{f1(fit['galaxy_mag_bln'], 7)}],\n    dtype=np.float64,\n)\n"
        f"GALAXY_MAG_VDCR = np.array(\n    [{f1(fit['galaxy_mag_vdcr'], 8)}],\n    dtype=np.float64,\n)\n"
        f"GALAXY_MAG_BLN_HSC_G = np.array(\n    [{f1(fit['galaxy_mag_bln_hsc_g'], 5)}],\n    dtype=np.float64,\n)\n"
        f"GALAXY_MAG_BLN_HSC_Z = np.array(\n    [{f1(fit['galaxy_mag_bln_hsc_z'], 5)}],\n    dtype=np.float64,\n)\n\n"
        f"GALAXY_UR_BSOFT_U: float = {fit['galaxy_ur_bsoft_u']:.4f}\n"
        f"GALAXY_UR_BSOFT_R: float = {fit['galaxy_ur_bsoft_r']:.4f}\n"
        f"GALAXY_UR_COLOUR_KNOTS = np.array(\n    [{f1(fit['galaxy_ur_colour_knots'], 4)}],\n    dtype=np.float64,\n)\n"
        f"GALAXY_UR_BLN = np.array(\n    [\n{f2(fit['galaxy_ur_bln'], 7)}\n    ],\n    dtype=np.float64,\n)\n"
        f"GALAXY_UR_VDCR = np.array(\n    [\n{f2(fit['galaxy_ur_vdcr'], 8)}\n    ],\n    dtype=np.float64,\n)\n"
    )


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run-dir", type=Path, action="append", default=[])
    ap.add_argument("--catalogues", type=Path, nargs="*", default=[])
    ap.add_argument("--weights", type=Path, default=None, help="Recompute moments with this frostz bundle")
    ap.add_argument("--no-dust", action="store_true")
    ap.add_argument("--allow-partial-bands", action="store_true")
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--write-tables", nargs="?", const=DEFAULT_TABLES_MODULE, type=Path, default=None)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args(argv)

    t0 = time.time()
    cats = discover_final_cats(args.run_dir, args.catalogues)
    if not cats:
        ap.error("Provide --run-dir and/or --catalogues containing final_cat-*.hdf5")
    fit = fit_from_catalogues(
        cats, no_dust=args.no_dust, require_five_band=not args.allow_partial_bands,
        weights=args.weights, n_workers=args.workers,
    )
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(fit, indent=2) + "\n")
    if args.write_tables is not None:
        args.write_tables.parent.mkdir(parents=True, exist_ok=True)
        args.write_tables.write_text(render_tables_module(fit))
    cv = fit.get("cv", {})
    msg = (
        f"Fitted {fit['n_tiles']} tiles ({fit['n_galaxies']:,} gal, {fit['n_galaxies_ur']:,} u,r) "
        f"in {time.time() - t0:.1f}s | mean B_LN={fit['mean_galaxy_bln_644']:+.6f} "
        f"V_DCR={fit['mean_galaxy_vdcr']:.7f} B_LN_HSC_G={fit['mean_galaxy_bln_hsc_g']:+.5f} B_LN_HSC_Z={fit['mean_galaxy_bln_hsc_z']:+.5f}"
    )
    for k, lbl in (("1d_r0", "1D r0"), ("2d_r0_ur", "2D u-r")):
        if k in cv:
            msg += f" | CV {lbl}: dB={cv[k]['dB_mean_e3']:+.3f}e-3 rms={cv[k]['dB_rms_e3']:.2f}e-3 R2={cv[k]['R2_B']:.4f}"
    print(msg)


if __name__ == "__main__":
    main()
