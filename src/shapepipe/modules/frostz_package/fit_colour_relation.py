"""FIT GALAXY PSF COLOUR TABLES FROM A FINISHED RUN'S CATALOGUES.

Fits the two empirical r-band chromatic PSF lookup tables used by ShapePipe
when a galaxy lacks multi-band photometry:

1. A 1D 10-knot piecewise-linear relation in dereddened Kron magnitude
   ``r_0 = MAG_AUTO - A_r``, used on r-alone tiles and for individual
   galaxies without a valid multi-band colour.
2. A 2D ``10 x 11`` bilinear relation in ``(r_0, u - r)``, where ``u - r`` is
   the difference of Tractor shape-weighted asinh magnitudes (luptitudes),
   used for galaxies observed only in ``u`` and ``r``.

Both tables are solved by shear-weighted least squares directly on the exact
piecewise-linear / bilinear interpolation basis evaluated at runtime, using
own-colour five-band shear galaxies from a finished ShapePipe run. When
catalogues include ``B_LN_HSC_G``, the 1D Subaru g table is refitted on the
same knots; otherwise the existing Subaru g values are interpolated onto the
fitted ``r_0`` knots.

Usage::

    python -m shapepipe.modules.frostz_package.fit_colour_relation \\
        --run-dir /path/to/finished_run \\
        --out galaxy_colour_relation.json \\
        --write-tables
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import re
import time
from pathlib import Path
from typing import Iterable

from astropy.coordinates import SkyCoord
from astropy.io import fits
import h5py
import numpy as np

from shapepipe.modules.jax_psf_package.colour_term import (
    GALAXY_MAG_BLN_HSC_G,
    GALAXY_MAG_KNOTS,
    GALAXY_UR_BSOFT_R,
    GALAXY_UR_BSOFT_U,
    MEAN_GALAXY_BLN_HSC_G,
    asinh_magnitude,
)
from shapepipe.modules.tractor_package.constants import EXT_COEFF

DEFAULT_R0_KNOTS = np.asarray(GALAXY_MAG_KNOTS, dtype=np.float64)
DEFAULT_UR_KNOTS = np.array(
    [-0.3, 0.2, 0.6, 0.9, 1.2, 1.5, 1.8, 2.2, 2.7, 3.3, 4.2],
    dtype=np.float64,
)
SHEAR_MASKS = ("MASK_4_Stars", "MASK_8_Manual", "MASK_1024_Maximask", "MASK_64_r")
SIGMA_INT_SHEAR = 0.27
RIDGE_1D = 1e-6
RIDGE_2D_PRIOR = 1e-3
RIDGE_2D_SMOOTH = 3e-4
DEFAULT_TABLES_MODULE = (
    Path(__file__).resolve().parents[1]
    / "jax_psf_package"
    / "_galaxy_colour_tables.py"
)

_TILE_RE = re.compile(r"final_cat-([^/]+)\.hdf5$")
_REQUIRED_SHEAR_COLS = (
    "MAG_AUTO",
    "B_LN",
    "V_DCR",
    "NGMIX_FLAGS_NOSHEAR",
    "NGMIX_G1_NOSHEAR",
    "NGMIX_G2_NOSHEAR",
    "NGMIX_G1_ERR_NOSHEAR",
    "NGMIX_G2_ERR_NOSHEAR",
    "NGMIX_T_NOSHEAR",
    "NGMIX_T_PSF_ORIG_NOSHEAR",
    *SHEAR_MASKS,
)


def discover_final_cats(
    run_dirs: Iterable[Path] = (),
    catalogues: Iterable[Path] = (),
) -> list[Path]:
    """Return sorted, deduplicated ``final_cat-*.hdf5`` files across inputs.

    Checks standard ShapePipe product layouts before falling back to recursive
    search so run trees with many exposure work directories scan quickly.
    """
    by_key: dict[str, Path] = {}

    def _add(paths: Iterable[Path]) -> int:
        added = 0
        for p in paths:
            path = Path(p)
            m = _TILE_RE.search(path.name)
            key = m.group(1) if m else str(path.resolve())
            by_key[key] = path
            added += 1
        return added

    _add(catalogues)
    fast_globs = (
        "products/tiles/*/*/final_cat-*.hdf5",
        "*/products/tiles/*/*/final_cat-*.hdf5",
        "tiles/*/*/final_cat-*.hdf5",
        "final_cat-*.hdf5",
    )
    for root in run_dirs:
        root_p = Path(root)
        found = 0
        for pat in fast_globs:
            found += _add(sorted(root_p.glob(pat)))
        if found == 0:
            _add(sorted(root_p.rglob("final_cat-*.hdf5")))
    return [by_key[k] for k in sorted(by_key)]


def _accumulate_1d(
    x: np.ndarray,
    y_b: np.ndarray,
    y_v: np.ndarray,
    w: np.ndarray,
    knots: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Accumulate normal equations ``(A, rhs_b, rhs_v)`` for 1D linear interp."""
    m = len(knots)
    xc = np.clip(x, knots[0], knots[-1])
    idx = np.clip(np.searchsorted(knots, xc, side="right") - 1, 0, m - 2)
    t = (xc - knots[idx]) / (knots[idx + 1] - knots[idx])
    w0 = 1.0 - t
    w1 = t

    A = np.zeros((m, m), dtype=np.float64)
    rb = np.zeros(m, dtype=np.float64)
    rv = np.zeros(m, dtype=np.float64)
    np.add.at(A, (idx, idx), w * w0 * w0)
    np.add.at(A, (idx, idx + 1), w * w0 * w1)
    np.add.at(A, (idx + 1, idx), w * w1 * w0)
    np.add.at(A, (idx + 1, idx + 1), w * w1 * w1)
    np.add.at(rb, idx, w * w0 * y_b)
    np.add.at(rb, idx + 1, w * w1 * y_b)
    np.add.at(rv, idx, w * w0 * y_v)
    np.add.at(rv, idx + 1, w * w1 * y_v)
    return A, rb, rv


def _accumulate_1d_scalar(
    x: np.ndarray,
    y: np.ndarray,
    w: np.ndarray,
    knots: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Accumulate 1D piecewise-linear normal equations ``(A, rhs)`` for one target."""
    m = len(knots)
    xc = np.clip(x, knots[0], knots[-1])
    idx = np.clip(np.searchsorted(knots, xc, side="right") - 1, 0, m - 2)
    t = (xc - knots[idx]) / (knots[idx + 1] - knots[idx])
    w0 = 1.0 - t
    w1 = t

    A = np.zeros((m, m), dtype=np.float64)
    rhs = np.zeros(m, dtype=np.float64)
    np.add.at(A, (idx, idx), w * w0 * w0)
    np.add.at(A, (idx, idx + 1), w * w0 * w1)
    np.add.at(A, (idx + 1, idx), w * w1 * w0)
    np.add.at(A, (idx + 1, idx + 1), w * w1 * w1)
    np.add.at(rhs, idx, w * w0 * y)
    np.add.at(rhs, idx + 1, w * w1 * y)
    return A, rhs


def _accumulate_2d(
    x1: np.ndarray,
    x2: np.ndarray,
    y_b: np.ndarray,
    y_v: np.ndarray,
    w: np.ndarray,
    k1: np.ndarray,
    k2: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Accumulate normal equations ``(A, rhs_b, rhs_v)`` for 2D bilinear interp."""
    n1, n2 = len(k1), len(k2)
    p = n1 * n2
    c1 = np.clip(x1, k1[0], k1[-1])
    c2 = np.clip(x2, k2[0], k2[-1])
    i1 = np.clip(np.searchsorted(k1, c1, side="right") - 1, 0, n1 - 2)
    i2 = np.clip(np.searchsorted(k2, c2, side="right") - 1, 0, n2 - 2)
    t1 = (c1 - k1[i1]) / (k1[i1 + 1] - k1[i1])
    t2 = (c2 - k2[i2]) / (k2[i2 + 1] - k2[i2])

    j00 = i1 * n2 + i2
    js = (j00, j00 + 1, j00 + n2, j00 + n2 + 1)
    bs = (
        (1.0 - t1) * (1.0 - t2),
        (1.0 - t1) * t2,
        t1 * (1.0 - t2),
        t1 * t2,
    )

    A = np.zeros((p, p), dtype=np.float64)
    rb = np.zeros(p, dtype=np.float64)
    rv = np.zeros(p, dtype=np.float64)
    for a in range(4):
        wa = w * bs[a]
        rb += np.bincount(js[a], weights=wa * y_b, minlength=p)
        rv += np.bincount(js[a], weights=wa * y_v, minlength=p)
        for b in range(a, 4):
            pair = js[a] * p + js[b]
            vals = np.bincount(
                pair, weights=wa * bs[b], minlength=p * p
            ).reshape(p, p)
            A += vals
            if b != a:
                A += vals.T
    return A, rb, rv


def solve_1d_table(
    A: np.ndarray,
    rhs: np.ndarray,
    wsum: float,
    y_mean: float,
    *,
    ridge: float = RIDGE_1D,
) -> np.ndarray:
    """Solve regularized 1D piecewise-linear normal equations."""
    m = A.shape[0]
    lam = ridge * max(wsum, 1.0)
    A_reg = A.copy()
    A_reg[np.arange(m), np.arange(m)] += lam
    return np.linalg.solve(A_reg, rhs + lam * y_mean)


def solve_2d_table(
    A: np.ndarray,
    rhs: np.ndarray,
    wsum: float,
    n1: int,
    n2: int,
    prior_1d: np.ndarray,
    *,
    ridge_prior: float = RIDGE_2D_PRIOR,
    ridge_smooth: float = RIDGE_2D_SMOOTH,
) -> np.ndarray:
    """Solve regularized 2D bilinear normal equations with shrinkage toward ``prior_1d``."""
    p = n1 * n2
    prior_flat = np.repeat(np.asarray(prior_1d, dtype=np.float64), n2)
    A_reg = A.copy()
    rhs_reg = rhs.copy()

    lam_p = ridge_prior * max(wsum, 1.0) / p
    A_reg[np.arange(p), np.arange(p)] += lam_p
    rhs_reg += lam_p * prior_flat

    lam_s = ridge_smooth * max(wsum, 1.0) / p
    for a in range(n1):
        for b in range(n2 - 1):
            u, v = a * n2 + b, a * n2 + b + 1
            A_reg[u, u] += lam_s
            A_reg[v, v] += lam_s
            A_reg[u, v] -= lam_s
            A_reg[v, u] -= lam_s
            duv = prior_flat[u] - prior_flat[v]
            rhs_reg[u] += lam_s * duv
            rhs_reg[v] -= lam_s * duv
    for a in range(n1 - 1):
        for b in range(n2):
            u, v = a * n2 + b, (a + 1) * n2 + b
            A_reg[u, u] += lam_s
            A_reg[v, v] += lam_s
            A_reg[u, v] -= lam_s
            A_reg[v, u] -= lam_s
            duv = prior_flat[u] - prior_flat[v]
            rhs_reg[u] += lam_s * duv
            rhs_reg[v] -= lam_s * duv

    return np.linalg.solve(A_reg, rhs_reg).reshape(n1, n2)


def _five_band_row_mask(d: dict[str, np.ndarray], path: Path | str = "<tile>") -> np.ndarray:
    """Return boolean mask of rows with valid five-band photometry."""
    n = len(d["MAG_AUTO"])
    if n == 0:
        return np.zeros(0, dtype=bool)
    ok_cols = [c for c in ("OK_u", "OK_g", "OK_r", "OK_i", "OK_z", "OK_z2") if c in d]
    if all(f"OK_{b}" in d for b in ("u", "g", "r", "i")) and (
        "OK_z" in d or "OK_z2" in d
    ):
        ok_z = d["OK_z"].astype(bool) if "OK_z" in d else np.zeros(n, dtype=bool)
        ok_z2 = d["OK_z2"].astype(bool) if "OK_z2" in d else np.zeros(n, dtype=bool)
        return (
            d["OK_u"].astype(bool)
            & d["OK_g"].astype(bool)
            & d["OK_r"].astype(bool)
            & d["OK_i"].astype(bool)
            & (ok_z | ok_z2)
        )
    if ok_cols:
        # Partial-band tile whose photometry lacks one or more of u, g, r, i, z/z2.
        return np.zeros(n, dtype=bool)
    if "NBAND" in d:
        return np.asarray(d["NBAND"] >= 5, dtype=bool)
    raise KeyError(
        f"{path} lacks OK_{{u,g,r,i,z/z2}} and NBAND columns required to verify "
        "five-band photometry; pass --allow-partial-bands to bypass."
    )


def _select_shear_sample(
    d: dict[str, np.ndarray],
    *,
    require_five_band: bool = True,
    path: Path | str = "<tile>",
) -> np.ndarray:
    """Return boolean mask of own-colour shear galaxies, raising on missing columns."""
    missing = [c for c in _REQUIRED_SHEAR_COLS if c not in d]
    if "NGMIX_SNR_R_NOSHEAR" in d:
        snr_col = "NGMIX_SNR_R_NOSHEAR"
    elif "NGMIX_SNR_NOSHEAR" in d:
        snr_col = "NGMIX_SNR_NOSHEAR"
    else:
        missing.append("NGMIX_SNR_R_NOSHEAR|NGMIX_SNR_NOSHEAR")
    if "PSF_COLOUR_OWN" in d:
        own_col = "PSF_COLOUR_OWN"
    elif "CHROM_VALID" in d:
        own_col = "CHROM_VALID"
    else:
        missing.append("PSF_COLOUR_OWN|CHROM_VALID")
    if missing:
        raise KeyError(
            f"{path} is missing required columns for shear selection: {', '.join(missing)}"
        )

    n = len(d["MAG_AUTO"])
    sel = np.ones(n, dtype=bool)
    if require_five_band:
        sel &= _five_band_row_mask(d, path=path)
        if not np.any(sel):
            return sel
    for m in SHEAR_MASKS:
        sel &= ~d[m].astype(bool)
    sel &= d["NGMIX_FLAGS_NOSHEAR"] == 0
    g1 = d["NGMIX_G1_NOSHEAR"].astype(np.float64)
    g2 = d["NGMIX_G2_NOSHEAR"].astype(np.float64)
    sel &= np.hypot(g1, g2) < 1.0
    snr = d[snr_col].astype(np.float64)
    sel &= (snr > 7.0) & (snr < 500.0)
    tr = d["NGMIX_T_NOSHEAR"].astype(np.float64) / np.maximum(
        d["NGMIX_T_PSF_ORIG_NOSHEAR"].astype(np.float64), 1e-9
    )
    sel &= (tr > 0.2) & (tr < 9.0)
    mag = d["MAG_AUTO"].astype(np.float64)
    sel &= np.isfinite(mag) & (mag > 15.0) & (mag < 28.0)
    if own_col == "PSF_COLOUR_OWN":
        sel &= d["PSF_COLOUR_OWN"] == 1
    else:
        sel &= d["CHROM_VALID"].astype(bool)
    sel &= np.isfinite(d["B_LN"]) & np.isfinite(d["V_DCR"])
    return sel


def _shear_weights(d: dict[str, np.ndarray], sel: np.ndarray) -> np.ndarray:
    e1 = d["NGMIX_G1_ERR_NOSHEAR"][sel].astype(np.float64)
    e2 = d["NGMIX_G2_ERR_NOSHEAR"][sel].astype(np.float64)
    sig2 = 0.5 * (e1 * e1 + e2 * e2)
    ok = np.isfinite(sig2) & (sig2 >= 0.0)
    return np.where(ok, 1.0 / (SIGMA_INT_SHEAR**2 + np.where(ok, sig2, 0.0)), 0.0)


def _load_hdf5_tile(path: Path) -> dict[str, np.ndarray]:
    wanted = (
        "RA", "DEC", "MAG_AUTO", "EXTINCTION_r", "EBV",
        "B_LN", "V_DCR", "B_LN_HSC_G",
        "PSF_COLOUR_OWN", "CHROM_VALID", "NBAND",
        "FLUX_SW_u", "FLUX_SW_r", "FLUXERR_SW_u", "FLUXERR_SW_r",
        "OK_u", "OK_g", "OK_r", "OK_i", "OK_z", "OK_z2",
        "NGMIX_FLAGS_NOSHEAR", "NGMIX_G1_NOSHEAR", "NGMIX_G2_NOSHEAR",
        "NGMIX_G1_ERR_NOSHEAR", "NGMIX_G2_ERR_NOSHEAR",
        "NGMIX_SNR_R_NOSHEAR", "NGMIX_SNR_NOSHEAR",
        "NGMIX_T_NOSHEAR", "NGMIX_T_PSF_ORIG_NOSHEAR",
        *SHEAR_MASKS,
    )
    with h5py.File(path, "r") as f:
        avail = set(f.keys())
        return {c: f[c][:] for c in wanted if c in avail}


class _CachedDustMap:
    """In-memory HEALPix E(B-V) map loaded once across many tiles."""

    def __init__(self, path: Path) -> None:
        with fits.open(path) as hdul:
            hdu = hdul[1] if hdul[0].data is None else hdul[0]
            hdr = hdu.header
            self.nside = int(hdr["NSIDE"])
            self.nest = (
                str(hdr.get("ORDERING") or "RING")
                .strip()
                .upper()
                .startswith("NEST")
            )
            self.galactic = (
                str(hdr.get("COORDSYS") or "G").strip().upper().startswith("G")
            )
            if hdu.data.dtype.names:
                raw = np.asarray(hdu.data[hdu.data.dtype.names[0]], dtype=np.float64)
            else:
                raw = np.asarray(hdu.data, dtype=np.float64)
            self.values = raw.ravel()

    def lookup(self, ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
        ra = np.asarray(ra_deg, dtype=np.float64)
        dec = np.asarray(dec_deg, dtype=np.float64)
        if ra.size == 0:
            return np.empty(0, dtype=np.float64)
        if self.galactic:
            coord = SkyCoord(ra=ra, dec=dec, unit="deg", frame="icrs")
            lon, lat = coord.galactic.l.deg, coord.galactic.b.deg
        else:
            lon, lat = ra, dec
        try:
            import hpgeom

            pix, weights = hpgeom.get_interpolation_weights(
                self.nside, lon, lat, nest=self.nest, lonlat=True
            )
            return np.sum(self.values[pix] * weights, axis=-1)
        except ImportError:
            import healpy as hp

            return hp.get_interp_val(self.values, lon, lat, nest=self.nest, lonlat=True)


def fit_from_catalogues(
    cat_paths: list[Path],
    *,
    dust_map: Path | None = None,
    no_dust: bool = False,
    r0_knots: np.ndarray = DEFAULT_R0_KNOTS,
    ur_knots: np.ndarray = DEFAULT_UR_KNOTS,
    b_soft_u: float | None = None,
    b_soft_r: float | None = None,
    require_five_band: bool = True,
    n_cv_folds: int = 5,
    n_workers: int = 4,
) -> dict:
    """Stream ``final_cat-*.hdf5`` tiles and fit the 1D ``r_0`` and 2D ``(r_0, u-r)`` tables."""
    if not cat_paths:
        raise ValueError("No final_cat HDF5 files found.")

    r0_k = np.asarray(r0_knots, dtype=np.float64)
    ur_k = np.asarray(ur_knots, dtype=np.float64)
    n1, n2 = len(r0_k), len(ur_k)
    p2 = n1 * n2

    bu = GALAXY_UR_BSOFT_U if b_soft_u is None else float(b_soft_u)
    br = GALAXY_UR_BSOFT_R if b_soft_r is None else float(b_soft_r)
    if b_soft_u is None or b_soft_r is None:
        med_u, med_r = [], []
        step = max(1, len(cat_paths) // 25)
        for p in cat_paths[::step]:
            with h5py.File(p, "r") as f:
                if "FLUXERR_SW_u" in f and "OK_u" in f:
                    eu = f["FLUXERR_SW_u"][:].astype(np.float64)
                    ou = f["OK_u"][:].astype(bool) & np.isfinite(eu) & (eu > 0.0)
                    if np.any(ou):
                        med_u.append(float(np.median(eu[ou])))
                if "FLUXERR_SW_r" in f and "OK_r" in f:
                    er = f["FLUXERR_SW_r"][:].astype(np.float64)
                    or_ = f["OK_r"][:].astype(bool) & np.isfinite(er) & (er > 0.0)
                    if np.any(or_):
                        med_r.append(float(np.median(er[or_])))
        if b_soft_u is None and med_u:
            bu = float(np.median(med_u))
        if b_soft_r is None and med_r:
            br = float(np.median(med_r))

    cached_dust = None if (no_dust or dust_map is None) else _CachedDustMap(Path(dust_map))

    def _process_tile(args_ti: tuple[int, Path]):
        ti, path = args_ti
        d = _load_hdf5_tile(path)
        if "MAG_AUTO" not in d or len(d["MAG_AUTO"]) == 0:
            return None
        if require_five_band:
            if "B_LN" not in d or "V_DCR" not in d:
                return None
            five_mask = _five_band_row_mask(d, path=path)
            if not np.any(five_mask):
                return None
        sel = _select_shear_sample(d, require_five_band=require_five_band, path=path)
        n_sel = int(np.sum(sel))
        if n_sel == 0:
            return None

        mag = d["MAG_AUTO"][sel].astype(np.float64)
        if no_dust:
            ext_r = np.zeros(n_sel, dtype=np.float64)
        elif cached_dust is not None:
            if "RA" not in d or "DEC" not in d:
                raise KeyError(f"{path} lacks RA/DEC needed for --dust-map lookup")
            ebv = cached_dust.lookup(d["RA"][sel], d["DEC"][sel])
            ebv = np.where(np.isfinite(ebv), np.clip(ebv, 0.0, 2.0), 0.0)
            ext_r = EXT_COEFF["r"] * ebv
        elif "EXTINCTION_r" in d:
            ext_r = d["EXTINCTION_r"][sel].astype(np.float64)
            ext_r = np.where(np.isfinite(ext_r), np.clip(ext_r, 0.0, 5.0), 0.0)
        elif "EBV" in d:
            ebv = d["EBV"][sel].astype(np.float64)
            ebv = np.where(np.isfinite(ebv), np.clip(ebv, 0.0, 2.0), 0.0)
            ext_r = EXT_COEFF["r"] * ebv
        else:
            raise ValueError(
                f"{path} has neither EXTINCTION_r nor EBV; pass --dust-map "
                "<sfd_ebv.fits> or --no-dust for dust-free simulations."
            )

        r0 = mag - ext_r
        b_ln = d["B_LN"][sel].astype(np.float64)
        v_dcr = d["V_DCR"][sel].astype(np.float64)
        w = _shear_weights(d, sel)
        good_w = w > 0.0
        if not np.any(good_w):
            return None
        if not np.all(good_w):
            r0, b_ln, v_dcr, w = r0[good_w], b_ln[good_w], v_dcr[good_w], w[good_w]

        a1_t, rb1_t, rv1_t = _accumulate_1d(r0, b_ln, v_dcr, w, r0_k)
        ws_t = float(np.sum(w))
        wb_t = float(np.sum(w * b_ln))
        wv_t = float(np.sum(w * v_dcr))
        wb2_t = float(np.sum(w * b_ln * b_ln))

        g_pack = None
        if "B_LN_HSC_G" in d:
            bg_all = d["B_LN_HSC_G"][sel].astype(np.float64)[good_w]
            ok_g = np.isfinite(bg_all)
            if np.any(ok_g):
                ag_t, rbg_t = _accumulate_1d_scalar(r0[ok_g], bg_all[ok_g], w[ok_g], r0_k)
                g_pack = (ag_t, rbg_t, float(np.sum(w[ok_g])), float(np.sum(w[ok_g] * bg_all[ok_g])))

        ur_pack = None
        if "FLUX_SW_u" in d and "FLUX_SW_r" in d:
            fu_all = d["FLUX_SW_u"][sel].astype(np.float64)[good_w]
            fr_all = d["FLUX_SW_r"][sel].astype(np.float64)[good_w]
            ok_ur = np.isfinite(fu_all) & np.isfinite(fr_all)
            if "OK_u" in d:
                ok_ur &= d["OK_u"][sel].astype(bool)[good_w]
            if "OK_r" in d:
                ok_ur &= d["OK_r"][sel].astype(bool)[good_w]
            if np.any(ok_ur):
                col = np.clip(
                    asinh_magnitude(fu_all[ok_ur], bu)
                    - asinh_magnitude(fr_all[ok_ur], br),
                    -4.0,
                    6.0,
                )
                w_ur = w[ok_ur]
                b_ur = b_ln[ok_ur]
                v_ur = v_dcr[ok_ur]
                a2_t, rb2_t, rv2_t = _accumulate_2d(
                    r0[ok_ur], col, b_ur, v_ur, w_ur, r0_k, ur_k
                )
                ur_pack = (
                    a2_t, rb2_t, rv2_t,
                    float(np.sum(w_ur)),
                    float(np.sum(w_ur * b_ur)),
                    float(np.sum(w_ur * b_ur * b_ur)),
                    int(np.sum(ok_ur)),
                )
        return (ti, a1_t, rb1_t, rv1_t, ws_t, wb_t, wv_t, wb2_t, len(w), ur_pack, g_pack)

    A1 = np.zeros((n1, n1), dtype=np.float64)
    rb1 = np.zeros(n1, dtype=np.float64)
    rv1 = np.zeros(n1, dtype=np.float64)
    Ag = np.zeros((n1, n1), dtype=np.float64)
    rbg = np.zeros(n1, dtype=np.float64)
    A2 = np.zeros((p2, p2), dtype=np.float64)
    rb2 = np.zeros(p2, dtype=np.float64)
    rv2 = np.zeros(p2, dtype=np.float64)

    wsum_1 = wb_1 = wv_1 = wb2_1 = 0.0
    wsum_g = wbg = 0.0
    wsum_2 = wb_2 = wb2_2 = 0.0
    n_tiles_used = n_gal = n_gal_ur = 0

    k_folds = max(0, int(n_cv_folds))
    fold_stats = [
        {
            "A1": np.zeros((n1, n1), dtype=np.float64),
            "rb1": np.zeros(n1, dtype=np.float64),
            "A2": np.zeros((p2, p2), dtype=np.float64),
            "rb2": np.zeros(p2, dtype=np.float64),
            "w1": 0.0, "wb1": 0.0, "wb2_1": 0.0,
            "w2": 0.0, "wb2": 0.0, "wb2_2": 0.0,
        }
        for _ in range(k_folds)
    ]

    def _merge(item) -> None:
        nonlocal wsum_1, wb_1, wv_1, wb2_1, wsum_g, wbg, wsum_2, wb_2, wb2_2
        nonlocal n_tiles_used, n_gal, n_gal_ur
        if item is None:
            return
        ti, a1_t, rb1_t, rv1_t, ws_t, wb_t, wv_t, wb2_t, ng_t, ur_pack, g_pack = item
        A1[:] += a1_t
        rb1[:] += rb1_t
        rv1[:] += rv1_t
        wsum_1 += ws_t
        wb_1 += wb_t
        wv_1 += wv_t
        wb2_1 += wb2_t
        n_tiles_used += 1
        n_gal += ng_t
        fi = ti % k_folds if k_folds >= 2 else -1
        if fi >= 0:
            fs = fold_stats[fi]
            fs["A1"] += a1_t
            fs["rb1"] += rb1_t
            fs["w1"] += ws_t
            fs["wb1"] += wb_t
            fs["wb2_1"] += wb2_t
        if g_pack is not None:
            ag_t, rbg_t, wsg_t, wbg_t = g_pack
            Ag[:] += ag_t
            rbg[:] += rbg_t
            wsum_g += wsg_t
            wbg += wbg_t
        if ur_pack is not None:
            a2_t, rb2_t, rv2_t, ws2_t, wb2_s, wb2_q, nur_t = ur_pack
            A2[:] += a2_t
            rb2[:] += rb2_t
            rv2[:] += rv2_t
            wsum_2 += ws2_t
            wb_2 += wb2_s
            wb2_2 += wb2_q
            n_gal_ur += nur_t
            if fi >= 0:
                fs = fold_stats[fi]
                fs["A2"] += a2_t
                fs["rb2"] += rb2_t
                fs["w2"] += ws2_t
                fs["wb2"] += wb2_s
                fs["wb2_2"] += wb2_q

    indexed = list(enumerate(cat_paths))
    workers = max(1, int(n_workers))
    if workers > 1 and len(indexed) > 1:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for item in pool.map(_process_tile, indexed):
                _merge(item)
    else:
        for pair in indexed:
            _merge(_process_tile(pair))

    if n_gal == 0:
        raise ValueError("No eligible own-colour shear galaxies found in inputs.")

    mean_b = wb_1 / wsum_1
    mean_v = wv_1 / wsum_1
    mag_b = solve_1d_table(A1, rb1, wsum_1, mean_b)
    mag_v = solve_1d_table(A1, rv1, wsum_1, mean_v)
    if wsum_g > 0.0:
        hsc_g_fitted = True
        mean_g = wbg / wsum_g
        mag_g = solve_1d_table(Ag, rbg, wsum_g, mean_g)
    else:
        hsc_g_fitted = False
        mean_g = float(MEAN_GALAXY_BLN_HSC_G)
        mag_g = np.interp(r0_k, GALAXY_MAG_KNOTS, GALAXY_MAG_BLN_HSC_G)

    if n_gal_ur > 0:
        ur_b = solve_2d_table(A2, rb2, wsum_2, n1, n2, mag_b)
        ur_v = solve_2d_table(A2, rv2, wsum_2, n1, n2, mag_v)
    else:
        ur_b = np.repeat(mag_b[:, None], n2, axis=1)
        ur_v = np.repeat(mag_v[:, None], n2, axis=1)

    cv_summary = _cv_from_folds(fold_stats, A1, rb1, wsum_1, wb_1, A2, rb2, wsum_2, n1, n2)
    return {
        "n_tiles": int(n_tiles_used),
        "n_galaxies": int(n_gal),
        "n_galaxies_ur": int(n_gal_ur),
        "require_five_band": bool(require_five_band),
        "dust_corrected": not no_dust,
        "hsc_g_fitted": hsc_g_fitted,
        "mean_galaxy_bln_644": float(mean_b),
        "mean_galaxy_vdcr": float(mean_v),
        "mean_galaxy_bln_hsc_g": float(mean_g),
        "galaxy_mag_knots": r0_k.tolist(),
        "galaxy_mag_bln": mag_b.tolist(),
        "galaxy_mag_vdcr": mag_v.tolist(),
        "galaxy_mag_bln_hsc_g": mag_g.tolist(),
        "galaxy_ur_colour_knots": ur_k.tolist(),
        "galaxy_ur_bsoft_u": float(bu),
        "galaxy_ur_bsoft_r": float(br),
        "galaxy_ur_bln": ur_b.tolist(),
        "galaxy_ur_vdcr": ur_v.tolist(),
        "cv": cv_summary,
    }


def _cv_from_folds(fold_stats, A1, rb1, w1_tot, wb1_tot, A2, rb2, w2_tot, n1, n2) -> dict:
    """Compute exact held-out mean residual, RMS, and R^2 from fold normal equations."""
    active = [f for f in fold_stats if f["w1"] > 0.0]
    if len(active) < 2:
        return {}

    def _eval_fold(theta, A_te, rb_te, wb_te, wb2_te):
        sse = float(theta @ (A_te @ theta) - 2.0 * (theta @ rb_te) + wb2_te)
        sdiff = float(np.sum(A_te @ theta) - wb_te)
        return sdiff, max(sse, 0.0)

    sd1 = sse1 = w1_ev = wb1_ev = wb2_1_ev = 0.0
    sd2 = sse2 = w2_ev = wb2_ev = wb2_2_ev = 0.0
    for fs in active:
        w1_tr = w1_tot - fs["w1"]
        if w1_tr <= 0.0:
            continue
        th1 = solve_1d_table(A1 - fs["A1"], rb1 - fs["rb1"], w1_tr, (wb1_tot - fs["wb1"]) / w1_tr)
        d1, s1 = _eval_fold(th1, fs["A1"], fs["rb1"], fs["wb1"], fs["wb2_1"])
        sd1 += d1
        sse1 += s1
        w1_ev += fs["w1"]
        wb1_ev += fs["wb1"]
        wb2_1_ev += fs["wb2_1"]
        if fs["w2"] > 0.0 and (w2_tot - fs["w2"]) > 0.0:
            th2 = solve_2d_table(
                A2 - fs["A2"], rb2 - fs["rb2"], w2_tot - fs["w2"], n1, n2, th1
            ).ravel()
            d2, s2 = _eval_fold(th2, fs["A2"], fs["rb2"], fs["wb2"], fs["wb2_2"])
            sd2 += d2
            sse2 += s2
            w2_ev += fs["w2"]
            wb2_ev += fs["wb2"]
            wb2_2_ev += fs["wb2_2"]

    out = {}
    if w1_ev > 0.0:
        var1 = max(wb2_1_ev / w1_ev - (wb1_ev / w1_ev) ** 2, 1e-18)
        out["1d_r0"] = {
            "dB_mean_e3": 1e3 * (sd1 / w1_ev),
            "dB_rms_e3": 1e3 * float(np.sqrt(sse1 / w1_ev)),
            "R2_B": 1.0 - (sse1 / w1_ev) / var1,
        }
    if w2_ev > 0.0:
        var2 = max(wb2_2_ev / w2_ev - (wb2_ev / w2_ev) ** 2, 1e-18)
        out["2d_r0_ur"] = {
            "dB_mean_e3": 1e3 * (sd2 / w2_ev),
            "dB_rms_e3": 1e3 * float(np.sqrt(sse2 / w2_ev)),
            "R2_B": 1.0 - (sse2 / w2_ev) / var2,
        }
    return out


def render_tables_module(fit: dict) -> str:
    """Format fitted 1D and 2D galaxy colour tables as a Python source module."""
    def _fmt_1d(vals: list[float], prec: int) -> str:
        return ", ".join(f"{v:.{prec}f}" for v in vals)

    def _fmt_2d(rows: list[list[float]], prec: int) -> str:
        lines = [f"        [{_fmt_1d(row, prec)}]," for row in rows]
        return "\n".join(lines)

    n_t = fit["n_tiles"]
    n_g = fit["n_galaxies"]
    n_ur = fit["n_galaxies_ur"]
    mean_g = fit.get("mean_galaxy_bln_hsc_g", MEAN_GALAXY_BLN_HSC_G)
    mag_g = fit.get(
        "galaxy_mag_bln_hsc_g",
        np.interp(fit["galaxy_mag_knots"], GALAXY_MAG_KNOTS, GALAXY_MAG_BLN_HSC_G).tolist(),
    )
    mag_desc = (
        "dereddened Kron magnitude ``r_0 = MAG_AUTO - A_r``"
        if fit.get("dust_corrected", True)
        else "observed Kron magnitude ``MAG_AUTO`` (no dust dereddening)"
    )
    sample_desc = (
        "five-band own-colour shear galaxies"
        if fit.get("require_five_band", True)
        else "own-colour shear galaxies"
    )
    hsc_g_note = (
        "``GALAXY_MAG_BLN_HSC_G`` is fitted on the same sample."
        if fit.get("hsc_g_fitted", False)
        else "``GALAXY_MAG_BLN_HSC_G`` is interpolated onto ``GALAXY_MAG_KNOTS`` from the Subaru g calibration."
    )
    return (
        '"""Empirical r-band galaxy PSF spectral-moment lookup tables.\n\n'
        f"Fitted by ``shapepipe.modules.frostz_package.fit_colour_relation`` on\n"
        f"{n_t} tiles ({n_g:,} {sample_desc}; {n_ur:,} with\n"
        f"u and r shape-weighted fluxes) against {mag_desc}\n"
        "and Tractor ``u - r`` asinh colour (luptitude difference), on\n"
        f"``LAM_REF_NM = 644.20 nm``. {hsc_g_note}\n"
        '"""\n\n'
        "from __future__ import annotations\n\n"
        "import numpy as np\n\n"
        f"MEAN_GALAXY_BLN_644: float = {fit['mean_galaxy_bln_644']:.6f}\n"
        f"MEAN_GALAXY_VDCR: float = {fit['mean_galaxy_vdcr']:.7f}\n"
        f"MEAN_GALAXY_BLN_HSC_G: float = {mean_g:.5f}\n\n"
        "GALAXY_MAG_KNOTS = np.array(\n"
        f"    [{_fmt_1d(fit['galaxy_mag_knots'], 4)}],\n"
        "    dtype=np.float64,\n"
        ")\n"
        "GALAXY_MAG_BLN = np.array(\n"
        f"    [{_fmt_1d(fit['galaxy_mag_bln'], 7)}],\n"
        "    dtype=np.float64,\n"
        ")\n"
        "GALAXY_MAG_VDCR = np.array(\n"
        f"    [{_fmt_1d(fit['galaxy_mag_vdcr'], 8)}],\n"
        "    dtype=np.float64,\n"
        ")\n"
        "GALAXY_MAG_BLN_HSC_G = np.array(\n"
        f"    [{_fmt_1d(mag_g, 5)}],\n"
        "    dtype=np.float64,\n"
        ")\n\n"
        f"GALAXY_UR_BSOFT_U: float = {fit['galaxy_ur_bsoft_u']:.4f}\n"
        f"GALAXY_UR_BSOFT_R: float = {fit['galaxy_ur_bsoft_r']:.4f}\n"
        "GALAXY_UR_COLOUR_KNOTS = np.array(\n"
        f"    [{_fmt_1d(fit['galaxy_ur_colour_knots'], 4)}],\n"
        "    dtype=np.float64,\n"
        ")\n"
        "GALAXY_UR_BLN = np.array(\n"
        "    [\n"
        f"{_fmt_2d(fit['galaxy_ur_bln'], 7)}\n"
        "    ],\n"
        "    dtype=np.float64,\n"
        ")\n"
        "GALAXY_UR_VDCR = np.array(\n"
        "    [\n"
        f"{_fmt_2d(fit['galaxy_ur_vdcr'], 8)}\n"
        "    ],\n"
        "    dtype=np.float64,\n"
        ")\n"
    )


def main(argv: list[str] | None = None) -> None:
    """CLI entry point to fit galaxy PSF colour tables from finished catalogues."""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--run-dir",
        type=Path,
        action="append",
        default=[],
        help="Finished ShapePipe run directory (searched for final_cat-*.hdf5)",
    )
    ap.add_argument(
        "--catalogues",
        type=Path,
        nargs="*",
        default=[],
        help="Explicit final_cat-*.hdf5 paths",
    )
    ap.add_argument(
        "--dust-map",
        type=Path,
        default=None,
        help="Optional HEALPix SFD E(B-V) FITS map (overrides catalogue EXTINCTION_r / EBV)",
    )
    ap.add_argument(
        "--no-dust",
        action="store_true",
        help="Skip Milky Way dust dereddening (for dust-free simulations only)",
    )
    ap.add_argument(
        "--allow-partial-bands",
        action="store_true",
        help="Do not restrict training galaxies to five-band detections",
    )
    ap.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Optional JSON summary output path",
    )
    ap.add_argument(
        "--write-tables",
        nargs="?",
        const=DEFAULT_TABLES_MODULE,
        type=Path,
        default=None,
        help=(
            "Write fitted tables to a Python module "
            f"(default: {DEFAULT_TABLES_MODULE})"
        ),
    )
    ap.add_argument(
        "--workers",
        type=int,
        default=4,
        help="Worker threads for HDF5 tile reads (default: 4)",
    )
    args = ap.parse_args(argv)

    t0 = time.time()
    cats = discover_final_cats(args.run_dir, args.catalogues)
    if not cats:
        ap.error("Provide --run-dir and/or --catalogues containing final_cat-*.hdf5")

    fit = fit_from_catalogues(
        cats,
        dust_map=args.dust_map,
        no_dust=args.no_dust,
        require_five_band=not args.allow_partial_bands,
        n_workers=args.workers,
    )
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(fit, indent=2) + "\n")
    if args.write_tables is not None:
        args.write_tables.parent.mkdir(parents=True, exist_ok=True)
        args.write_tables.write_text(render_tables_module(fit))

    cv = fit.get("cv", {})
    msg = (
        f"Fitted {fit['n_tiles']} tiles ({fit['n_galaxies']:,} shear gal, "
        f"{fit['n_galaxies_ur']:,} with u,r) in {time.time() - t0:.1f}s | "
        f"mean B_LN={fit['mean_galaxy_bln_644']:+.6f}, V_DCR={fit['mean_galaxy_vdcr']:.7f}"
    )
    if "1d_r0" in cv:
        c1 = cv["1d_r0"]
        msg += f" | CV 1D r0: dB={c1['dB_mean_e3']:+.3f}e-3 rms={c1['dB_rms_e3']:.2f}e-3 R2={c1['R2_B']:.4f}"
    if "2d_r0_ur" in cv:
        c2 = cv["2d_r0_ur"]
        msg += f" | CV 2D u-r: dB={c2['dB_mean_e3']:+.3f}e-3 rms={c2['dB_rms_e3']:.2f}e-3 R2={c2['R2_B']:.4f}"
    print(msg)


if __name__ == "__main__":
    main()
