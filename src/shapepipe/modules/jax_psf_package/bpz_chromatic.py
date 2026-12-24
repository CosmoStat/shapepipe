"""PURE-NUMPY PHOTOPIPE BPZ CHROMATIC PSF LAYER FOR SHAPEPIPE.

Provides zero-JAX-dependency chromatic PSF shift evaluation for both
``tile_vignets`` (per-galaxy PhotoPipe BPZ ``(Z_B, T_B) -> (b_ln, V_DCR)``)
and ``exp_psf`` (per-star PhotoPipe ``(g-r, r-i)`` Pickles stellar locus).

All ``b_ln`` values are expressed on the ``LAM_REF_NM = 644.20 nm`` scale
(``b_ln = -<ln(lam / 644.20)>``) so stellar and galaxy spectral moments sit on
one exact physical axis, and each ``.psf`` header records its own reference
point ``(JPSF_RBL, JPSF_RVD)`` for exact star-to-galaxy cancellation.
"""

from __future__ import annotations

from dataclasses import dataclass
import json
import math
import os
from pathlib import Path
import re
from typing import Optional

import numpy as np
from scipy.spatial import cKDTree

from shapepipe.modules.psfex_reg_package import psfex_reg as R
from shapepipe.utilities.gaia import stars_near

ARCMIN_PER_PIX: float = 0.187 / 60.0
LAM_REF_NM: float = 644.20
V_DCR_REF_ARCSEC2: float = 47.86e-4

# Mean North UNIONS PSF-star spectral moments on the LAM_REF_NM=644.20 scale
# (716-exposure UNIONS benchmark: <lam_eff> = 644.20 nm, <g-i> = 1.52).
MEAN_STAR_BLN_644: float = 0.002638
MEAN_STAR_VDCR: float = 47.52e-4

# Calibrated Gaia DR3 BP-RP -> (b_ln, V_DCR) running-median locus on LAM_REF_NM=644.20
# (132,957 unique UNIONS PSF stars across 716 exposures; held-out NMAD 0.0007-0.0008).
GAIA_BPRP_KNOTS = np.array(
    [
        -0.2, 0.0, 0.2, 0.4, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4,
        1.6, 1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.3, 3.6, 4.0,
    ],
    dtype=np.float64,
)
GAIA_BPRP_BLN = np.array(
    [
        0.018164, 0.018164, 0.017378, 0.015103, 0.013155, 0.012832, 0.011900, 0.010978,
        0.009975, 0.007937, 0.006045, 0.004695, 0.003052, 0.000270, -0.000863, -0.003502,
        -0.005198, -0.007356, -0.010032, -0.013735, -0.014675, -0.016287,
    ],
    dtype=np.float64,
)
GAIA_BPRP_VDCR = np.array(
    [
        0.005019, 0.005019, 0.005015, 0.004990, 0.004959, 0.004945, 0.004940, 0.004932,
        0.004910, 0.004862, 0.004852, 0.004798, 0.004744, 0.004741, 0.004709, 0.004581,
        0.004549, 0.004549, 0.004527, 0.004463, 0.004409, 0.004324,
    ],
    dtype=np.float64,
)

# Calibrated faint-star locus for PSF stars beyond Gaia DR3 completeness (r >= 19.5;
# 1.38M star observations across 716 UNIONS exposures).
FAINT_STAR_MAG_KNOTS = np.array([19.75, 20.25, 20.75, 21.25, 21.75, 22.25], dtype=np.float64)
FAINT_STAR_MAG_BLN = np.array([0.003247, 0.002847, 0.002540, 0.002119, 0.001822, 0.001685], dtype=np.float64)
FAINT_STAR_MAG_VDCR = np.array([0.004761, 0.004753, 0.004748, 0.004741, 0.004737, 0.004735], dtype=np.float64)
FAINT_STAR_BLN_644: float = 0.002510
FAINT_STAR_VDCR: float = 47.49e-4

# 28-star Pickles stellar locus (A0V..M6V) through CFHT MegaCam g, r.MP9602, i
PICKLES_GR = np.array(
    [
        -0.2566, -0.2274, -0.1566, -0.1034, -0.0217, 0.1045, 0.1909, 0.2574,
        0.2904, 0.3642, 0.3875, 0.4580, 0.4904, 0.5783, 0.6284, 0.7791,
        0.8658, 1.0099, 1.1742, 1.3268, 1.3236, 1.3265, 1.4352, 1.4793,
        1.4967, 1.5738, 1.6740, 1.8527,
    ],
    dtype=np.float64,
)
PICKLES_RI = np.array(
    [
        -0.1840, -0.1671, -0.1496, -0.1135, -0.0869, -0.0228, 0.0190, 0.0242,
        0.0611, 0.0778, 0.1181, 0.1303, 0.1391, 0.1601, 0.1798, 0.2063,
        0.2712, 0.3282, 0.3674, 0.5034, 0.5993, 0.7561, 0.8238, 1.0016,
        1.1641, 1.4260, 1.6903, 2.0668,
    ],
    dtype=np.float64,
)
PICKLES_BLN = np.array(
    [
        0.018164, 0.017739, 0.017248, 0.016605, 0.015808, 0.013989, 0.013009, 0.012771,
        0.011931, 0.011254, 0.010783, 0.010209, 0.009897, 0.009014, 0.008090, 0.007506,
        0.006091, 0.004564, 0.004832, 0.001991, 0.000299, -0.000444, -0.002853, -0.005276,
        -0.008139, -0.014338, -0.014907, -0.020767,
    ],
    dtype=np.float64,
)
PICKLES_VDCR = np.array(
    [
        0.00501852, 0.00501390, 0.00500876, 0.00502731, 0.00499303, 0.00498399, 0.00495433, 0.00493094,
        0.00495247, 0.00492539, 0.00493569, 0.00492480, 0.00490500, 0.00490470, 0.00486531, 0.00485141,
        0.00485443, 0.00483259, 0.00476660, 0.00472875, 0.00474813, 0.00473238, 0.00459690, 0.00453790,
        0.00456010, 0.00445287, 0.00437934, 0.00414563,
    ],
    dtype=np.float64,
)
_PICKLES_S = 0.5 * PICKLES_GR + PICKLES_RI
_PICKLES_GI = PICKLES_GR + PICKLES_RI
_PICKLES_GR_ORDER = np.argsort(PICKLES_GR)
_PICKLES_GR_SORTED = PICKLES_GR[_PICKLES_GR_ORDER]
_PICKLES_S_BY_GR = _PICKLES_S[_PICKLES_GR_ORDER]


@dataclass(frozen=True)
class MegacamChromaticTensor:
    """12-parameter MegaCam WFC optical chromaticity + Maunakea DCR parameters."""

    p_see: float = 0.9504
    dT_opt_arcsec2: float = -0.00125
    dT_opt_x_arcsec2: float = +0.04149
    dT_opt_y_arcsec2: float = +0.03618
    c_dcr_size: float = 1.13
    c_dcr_ellip: float = 1.13
    M1_opt_arcsec2: float = -0.00632
    M1_opt_x_arcsec2: float = +0.01715
    M1_opt_y_arcsec2: float = +0.00155
    M2_opt_arcsec2: float = -0.00179
    M2_opt_x_arcsec2: float = -0.00735
    M2_opt_y_arcsec2: float = +0.00717


MEGACAM_CALIBRATED = MegacamChromaticTensor()


def _unit_xyz(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    ra = np.radians(np.asarray(ra_deg, dtype=np.float64))
    dec = np.radians(np.asarray(dec_deg, dtype=np.float64))
    cdec = np.cos(dec)
    return np.column_stack([cdec * np.cos(ra), cdec * np.sin(ra), np.sin(dec)])


def parse_tile_id(tile_token: str) -> tuple[str, str]:
    """Normalize a ShapePipe tile token (e.g. ``'-144-300'`` or ``'144.300'``)
    into ``(tile_id, ra_prefix)`` such as ``('144.300', '144')``.
    """
    nums = re.findall(r"\d+", str(tile_token))
    if len(nums) < 2:
        raise ValueError(f"Cannot parse UNIONS tile id from {tile_token!r}")
    ix = int(nums[-2])
    iy = int(nums[-1])
    return f"{ix:03d}.{iy:03d}", f"{ix:03d}"


def star_spectral_moments(
    r_i: Optional[np.ndarray] = None,
    g_r: Optional[np.ndarray] = None,
    g_i: Optional[np.ndarray] = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Map stellar MegaCam ``(g-r, r-i)`` or ``g-i`` onto Pickles ``(b_ln, v_dcr_45, valid)``
    on the ``LAM_REF_NM = 644.20 nm`` scale.
    """
    arr = r_i if r_i is not None else (g_i if g_i is not None else g_r)
    if arr is None:
        raise ValueError("Provide at least one of r_i, g_r, or g_i")
    n = len(arr)
    ri = np.full(n, np.nan) if r_i is None else np.asarray(r_i, dtype=np.float64)
    gr = np.full(n, np.nan) if g_r is None else np.asarray(g_r, dtype=np.float64)
    gi = np.full(n, np.nan) if g_i is None else np.asarray(g_i, dtype=np.float64)

    ok_ri = np.isfinite(ri) & (ri > -1.0) & (ri < 3.5)
    ok_gr = np.isfinite(gr) & (gr > -1.0) & (gr < 3.5)
    ok_gi = np.isfinite(gi) & (gi > -1.0) & (gi < 5.0)

    s_val = np.full(n, np.nan, dtype=np.float64)
    both = ok_ri & ok_gr
    s_val = np.where(both, 0.5 * gr + ri, s_val)
    s_val = np.where((~np.isfinite(s_val)) & ok_gi, np.interp(gi, _PICKLES_GI, _PICKLES_S), s_val)
    s_val = np.where((~np.isfinite(s_val)) & ok_ri, np.interp(ri, PICKLES_RI, _PICKLES_S), s_val)
    s_val = np.where((~np.isfinite(s_val)) & ok_gr, np.interp(gr, _PICKLES_GR_SORTED, _PICKLES_S_BY_GR), s_val)

    valid = np.isfinite(s_val)
    s_clip = np.clip(np.where(valid, s_val, _PICKLES_S[19]), _PICKLES_S[0], _PICKLES_S[-1])
    b_ln = np.where(valid, np.interp(s_clip, _PICKLES_S, PICKLES_BLN), MEAN_STAR_BLN_644)
    v_dcr = np.where(valid, np.interp(s_clip, _PICKLES_S, PICKLES_VDCR), MEAN_STAR_VDCR)
    return b_ln, v_dcr, valid


def gaia_star_spectral_moments(
    bp_rp: np.ndarray,
    mag_r: Optional[np.ndarray] = None,
    *,
    faint_mag_cut: float = 19.5,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Map Gaia DR3 ``BP - RP`` onto MegaCam r.MP9602 ``(b_ln, v_dcr_45, valid)``.

    Stars without a Gaia ``BP - RP`` match that are fainter than ``faint_mag_cut``
    receive the calibrated magnitude-dependent faint-star mean so they do not
    inherit the bluer mean of Gaia-bright stars.
    """
    col = np.asarray(bp_rp, dtype=np.float64)
    has_gaia = np.isfinite(col) & (col > -1.0) & (col < 5.0)
    col_c = np.clip(np.where(has_gaia, col, 1.5), GAIA_BPRP_KNOTS[0], GAIA_BPRP_KNOTS[-1])

    b_ln = np.where(has_gaia, np.interp(col_c, GAIA_BPRP_KNOTS, GAIA_BPRP_BLN), MEAN_STAR_BLN_644)
    v_dcr = np.where(has_gaia, np.interp(col_c, GAIA_BPRP_KNOTS, GAIA_BPRP_VDCR), MEAN_STAR_VDCR)
    valid = has_gaia.copy()

    if mag_r is not None:
        mr = np.asarray(mag_r, dtype=np.float64)
        faint = (~has_gaia) & np.isfinite(mr) & (mr >= float(faint_mag_cut))
        if np.any(faint):
            mr_c = np.clip(np.where(faint, mr, FAINT_STAR_MAG_KNOTS[0]), FAINT_STAR_MAG_KNOTS[0], FAINT_STAR_MAG_KNOTS[-1])
            b_ln = np.where(faint, np.interp(mr_c, FAINT_STAR_MAG_KNOTS, FAINT_STAR_MAG_BLN), b_ln)
            v_dcr = np.where(faint, np.interp(mr_c, FAINT_STAR_MAG_KNOTS, FAINT_STAR_MAG_VDCR), v_dcr)
            valid = valid | faint

    return b_ln, v_dcr, valid


def _read_gaia_table(
    path: Path, ra: np.ndarray, dec: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Read ``(ra, dec, bp_rp)`` arrays from a Gaia DR3 file: the stars near ``ra``,
    ``dec`` from the survey-wide table (`.h5`), all of an `.npz`, `.parquet`, `.fits`
    or CSV file.
    """
    suf = "".join(path.suffixes).lower()
    if suf.endswith(".h5"):
        return stars_near(path, ra, dec, ["ra", "dec", "bp_rp"])

    def _extract(cols_map):
        keys = {k.lower(): k for k in cols_map}
        ra = keys.get("ra") or keys["alpha_j2000"]
        dec = keys.get("dec") or keys["delta_j2000"]
        ra = np.asarray(cols_map[ra], dtype=np.float64)
        dec = np.asarray(cols_map[dec], dtype=np.float64)
        if "bp_rp" in keys:
            bprp = np.asarray(cols_map[keys["bp_rp"]], dtype=np.float64)
        elif "bprp" in keys:
            bprp = np.asarray(cols_map[keys["bprp"]], dtype=np.float64)
        else:
            bp = np.asarray(cols_map[keys["phot_bp_mean_mag"]], dtype=np.float64)
            rp = np.asarray(cols_map[keys["phot_rp_mean_mag"]], dtype=np.float64)
            bprp = bp - rp
        return ra, dec, bprp

    if suf.endswith(".npz"):
        with np.load(path, allow_pickle=False) as z:
            return _extract({k: z[k] for k in z.files})
    if suf.endswith(".parquet"):
        import pyarrow.parquet as pq

        pf = pq.ParquetFile(path)
        names = {n.lower(): n for n in pf.schema.names}
        want = [names.get("ra") or names["alpha_j2000"], names.get("dec") or names["delta_j2000"]]
        if "bp_rp" in names:
            want.append(names["bp_rp"])
        elif "bprp" in names:
            want.append(names["bprp"])
        else:
            want.extend([names["phot_bp_mean_mag"], names["phot_rp_mean_mag"]])
        tbl = pq.read_table(path, columns=want)
        return _extract({c: tbl[c].to_numpy(zero_copy_only=False) for c in want})
    if suf.endswith(".fits") or suf.endswith(".fit"):
        from astropy.io import fits

        with fits.open(path, memmap=True) as hdul:
            data = hdul[1].data
            return _extract({c: data[c] for c in data.names})
    import pandas as pd

    hdr = pd.read_csv(path, nrows=0)
    names = {n.lower(): n for n in hdr.columns}
    want = [names.get("ra") or names["alpha_j2000"], names.get("dec") or names["delta_j2000"]]
    if "bp_rp" in names:
        want.append(names["bp_rp"])
    elif "bprp" in names:
        want.append(names["bprp"])
    else:
        want.extend([names["phot_bp_mean_mag"], names["phot_rp_mean_mag"]])
    df = pd.read_csv(path, usecols=want)
    return _extract({c: df[c].to_numpy() for c in want})


def load_exposure_gaia_colours(
    gaia_cat: str | os.PathLike,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    *,
    match_radius_arcsec: float = 1.0,
    w_log=None,
) -> np.ndarray:
    """Match stars to Gaia DR3 ``BP - RP`` within ``match_radius_arcsec``.

    A catalogue without a row around the stars raises. For the stars of one CCD,
    which may lie past the edge of a catalogue that covers its exposure, pass
    ``w_log``: they are left without a colour, with a warning there.
    """
    n = len(ra_deg)
    out = np.full(n, np.nan, dtype=np.float64)
    if n == 0 or not gaia_cat:
        return out
    base = Path(gaia_cat)
    if not base.exists():
        return out

    ra_q = np.asarray(ra_deg, dtype=np.float64)
    dec_q = np.asarray(dec_deg, dtype=np.float64)
    ok_q = np.isfinite(ra_q) & np.isfinite(dec_q)
    if not np.any(ok_q):
        return out

    pad = 0.05  # deg (~3 arcmin margin around exposure stars)
    dec_lo, dec_hi = float(dec_q[ok_q].min()) - pad, float(dec_q[ok_q].max()) + pad
    q_xyz = _unit_xyz(ra_q[ok_q], dec_q[ok_q])
    center = q_xyz.mean(axis=0)
    center /= max(float(np.linalg.norm(center)), 1e-12)
    max_cos = float((q_xyz @ center).min())
    cos_cut = math.cos(min(math.acos(max(-1.0, min(1.0, max_cos))) + math.radians(pad), math.pi))

    files = (
        sorted(
            p for p in base.iterdir()
            if p.is_file() and (p.suffix in (".npz", ".parquet", ".fits", ".csv") or p.name.endswith(".csv.gz"))
        )
        if base.is_dir()
        else [base]
    )
    g_xyz_parts, g_col_parts = [], []
    for fpath in files:
        gra, gdec, gbprp = _read_gaia_table(fpath, ra_q[ok_q], dec_q[ok_q])
        sel = np.isfinite(gra) & np.isfinite(gdec) & np.isfinite(gbprp) & (gdec >= dec_lo) & (gdec <= dec_hi)
        if not np.any(sel):
            continue
        xyz = _unit_xyz(gra[sel], gdec[sel])
        in_cap = (xyz @ center) >= cos_cut
        if np.any(in_cap):
            g_xyz_parts.append(xyz[in_cap])
            g_col_parts.append(gbprp[sel][in_cap])

    if not g_xyz_parts:
        msg = (
            f"Gaia colour catalogue {str(gaia_cat)!r} has no rows inside the "
            f"{'CCD' if w_log else 'exposure'} footprint "
            f"(dec [{dec_lo:.3f}, {dec_hi:.3f}] deg)."
        )
        if w_log is None:
            raise ValueError(msg)
        w_log.warning(msg)
        return out

    g_xyz = np.concatenate(g_xyz_parts, axis=0)
    g_col = np.concatenate(g_col_parts, axis=0)
    tree = cKDTree(g_xyz)
    rad = 2.0 * math.sin(math.radians(float(match_radius_arcsec) / 3600.0) / 2.0)
    dist, idx = tree.query(q_xyz, distance_upper_bound=rad)
    matched = np.isfinite(dist)
    safe = np.where(matched, idx, 0)
    vals = np.where(matched, g_col[safe], np.nan)
    out[ok_q] = vals
    return out


def _read_own_star_colour_table(
    path: Path,
    flux_prefix: str = "FLUX_SW",
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Read ``(ra, dec, r_i, g_r, g_i)`` from an own-photometry table.

    Accepts ``.npz`` or ``.parquet`` tables holding either precomputed ``r_i``,
    ``g_r``, ``g_i`` columns or dereddened fluxes (``FLUX_SW_{g,r,i}``,
    ``FLUX_{g,r,i}``, or ``FLUX_GAAP_{g,r,i}``) with ``RA``/``DEC`` (or
    ``XWIN_WORLD``/``YWIN_WORLD``).
    """
    suf = "".join(path.suffixes).lower()
    if suf.endswith(".npz"):
        with np.load(path, allow_pickle=False) as z:
            cols_map = {k: np.asarray(z[k]) for k in z.files}
    elif suf.endswith(".parquet"):
        import pyarrow.parquet as pq

        tbl = pq.read_table(path)
        cols_map = {
            c: tbl[c].to_numpy(zero_copy_only=False) for c in tbl.column_names
        }
    else:
        raise ValueError(f"Unsupported own star-colour table format: {path}")

    keys = {k.lower(): k for k in cols_map}
    ra = np.asarray(
        cols_map[keys.get("ra") or keys["xwin_world"]], dtype=np.float64
    )
    dec = np.asarray(
        cols_map[keys.get("dec") or keys["ywin_world"]], dtype=np.float64
    )
    n = len(ra)

    if "r_i" in keys or "g_r" in keys or "g_i" in keys:
        r_i = (
            np.asarray(cols_map[keys["r_i"]], dtype=np.float64)
            if "r_i" in keys
            else np.full(n, np.nan)
        )
        g_r = (
            np.asarray(cols_map[keys["g_r"]], dtype=np.float64)
            if "g_r" in keys
            else np.full(n, np.nan)
        )
        g_i = (
            np.asarray(cols_map[keys["g_i"]], dtype=np.float64)
            if "g_i" in keys
            else np.full(n, np.nan)
        )
        return ra, dec, r_i, g_r, g_i

    def _band_mag(band: str) -> np.ndarray:
        for pref in (flux_prefix, "FLUX_SW", "FLUX", "FLUX_GAAP"):
            k = f"{pref}_{band}".lower()
            if k in keys:
                f = np.asarray(cols_map[keys[k]], dtype=np.float64)
                ok_k = f"ok_{band}"
                ok = (
                    np.asarray(cols_map[keys[ok_k]], dtype=bool)
                    if ok_k in keys
                    else np.ones(n, dtype=bool)
                )
                pos = ok & np.isfinite(f) & (f > 0.0)
                return np.where(
                    pos,
                    23.9 - 2.5 * np.log10(np.where(pos, f, 1.0)),
                    np.nan,
                )
        return np.full(n, np.nan, dtype=np.float64)

    mg, mr, mi = _band_mag("g"), _band_mag("r"), _band_mag("i")
    return ra, dec, mr - mi, mg - mr, mg - mi


def load_exposure_own_star_colours(
    own_cat: str | os.PathLike,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    *,
    flux_prefix: str = "FLUX_SW",
    match_radius_arcsec: float = 0.75,
) -> dict[str, np.ndarray]:
    """Match an exposure's stars to own multi-band photometry ``(r-i, g-r, g-i)``."""
    n = len(ra_deg)
    empty = {
        "r_i": np.full(n, np.nan, dtype=np.float64),
        "g_r": np.full(n, np.nan, dtype=np.float64),
        "g_i": np.full(n, np.nan, dtype=np.float64),
    }
    if n == 0 or not own_cat:
        return empty
    base = Path(own_cat)
    if not base.exists():
        return empty

    ra_q = np.asarray(ra_deg, dtype=np.float64)
    dec_q = np.asarray(dec_deg, dtype=np.float64)
    ok_q = np.isfinite(ra_q) & np.isfinite(dec_q)
    if not np.any(ok_q):
        return empty

    pad = 0.05
    dec_lo = float(dec_q[ok_q].min()) - pad
    dec_hi = float(dec_q[ok_q].max()) + pad
    q_xyz = _unit_xyz(ra_q[ok_q], dec_q[ok_q])
    center = q_xyz.mean(axis=0)
    center /= max(float(np.linalg.norm(center)), 1e-12)
    max_cos = float((q_xyz @ center).min())
    cos_cut = math.cos(
        min(math.acos(max(-1.0, min(1.0, max_cos))) + math.radians(pad), math.pi)
    )

    files = (
        sorted(
            p
            for p in base.iterdir()
            if p.is_file() and p.suffix in (".npz", ".parquet")
        )
        if base.is_dir()
        else [base]
    )
    xyz_parts, ri_parts, gr_parts, gi_parts = [], [], [], []
    for fpath in files:
        sra, sdec, sri, sgr, sgi = _read_own_star_colour_table(
            fpath, flux_prefix=flux_prefix
        )
        has_col = np.isfinite(sri) | np.isfinite(sgr) | np.isfinite(sgi)
        sel = (
            np.isfinite(sra)
            & np.isfinite(sdec)
            & has_col
            & (sdec >= dec_lo)
            & (sdec <= dec_hi)
        )
        if not np.any(sel):
            continue
        xyz = _unit_xyz(sra[sel], sdec[sel])
        in_cap = (xyz @ center) >= cos_cut
        if np.any(in_cap):
            xyz_parts.append(xyz[in_cap])
            ri_parts.append(sri[sel][in_cap])
            gr_parts.append(sgr[sel][in_cap])
            gi_parts.append(sgi[sel][in_cap])

    if not xyz_parts:
        return empty

    s_xyz = np.concatenate(xyz_parts, axis=0)
    s_ri = np.concatenate(ri_parts, axis=0)
    s_gr = np.concatenate(gr_parts, axis=0)
    s_gi = np.concatenate(gi_parts, axis=0)
    tree = cKDTree(s_xyz)
    rad = 2.0 * math.sin(math.radians(float(match_radius_arcsec) / 3600.0) / 2.0)
    dist, idx = tree.query(q_xyz, distance_upper_bound=rad)
    matched = np.isfinite(dist)
    safe = np.where(matched, idx, 0)
    out = {k: v.copy() for k, v in empty.items()}
    out["r_i"][ok_q] = np.where(matched, s_ri[safe], np.nan)
    out["g_r"][ok_q] = np.where(matched, s_gr[safe], np.nan)
    out["g_i"][ok_q] = np.where(matched, s_gi[safe], np.nan)
    return out


class BPZChromaticTable:
    """Fast bilinear interpolator for calibrated PhotoPipe BPZ ``(Z_B, T_B)``
    to MegaCam r.MP9602 ``(b_ln, V_dcr)`` on the ``LAM_REF_NM = 644.20 nm`` scale.
    """

    def __init__(self, path: str | os.PathLike):
        self.path = str(path)
        with np.load(self.path, allow_pickle=False) as d:
            self.z_grid = np.asarray(d["z_grid"], dtype=np.float64)
            self.tb_grid = np.asarray(d["tb_grid"], dtype=np.float64)
            b_raw = np.asarray(d["b_ln"], dtype=np.float64)
            self.v_dcr = np.asarray(d["V_dcr"], dtype=np.float64)
            self.lam_eff = np.asarray(d["lam_eff"], dtype=np.float64)
            var_ln = np.asarray(d["var_ln"], dtype=np.float64) if "var_ln" in d else np.zeros_like(b_raw)

        # Align b_ln to LAM_REF_NM = 644.20 nm regardless of table reference wavelength.
        # Since b_ln(lam0) = -<ln(lam / lam0)>, shifting lam0 -> LAM_REF_NM adds ln(LAM_REF_NM / lam0).
        lam0_est = float(np.median(self.lam_eff * np.exp(b_raw - 0.5 * var_ln)))
        if abs(lam0_est - 640.0) < 0.5:
            shift = math.log(LAM_REF_NM / 640.0)
        elif abs(lam0_est - LAM_REF_NM) < 0.5:
            shift = 0.0
        else:
            shift = math.log(LAM_REF_NM / lam0_est)
        self.b_ln = b_raw + shift
        self.dz = float(self.z_grid[1] - self.z_grid[0])
        self.dtb = float(self.tb_grid[1] - self.tb_grid[0])

    def evaluate(
        self,
        z_b: np.ndarray,
        t_b: np.ndarray,
        nbpz_filt: Optional[np.ndarray] = None,
        *,
        min_filt: int = 2,
        ref_b_ln: float = MEAN_STAR_BLN_644,
        ref_v_dcr: float = MEAN_STAR_VDCR,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Interpolate ``(b_ln, v_dcr_45, valid)`` for arrays of BPZ ``(Z_B, T_B)``."""
        zb = np.asarray(z_b, dtype=np.float64)
        tb = np.asarray(t_b, dtype=np.float64)
        valid = (
            np.isfinite(zb)
            & np.isfinite(tb)
            & (zb >= self.z_grid[0])
            & (zb <= self.z_grid[-1])
            & (tb >= self.tb_grid[0])
            & (tb <= self.tb_grid[-1])
        )
        if nbpz_filt is not None:
            valid = valid & (np.asarray(nbpz_filt) >= int(min_filt))

        nz, nt = self.b_ln.shape
        fz = np.where(valid, (zb - self.z_grid[0]) / self.dz, 0.0)
        ft = np.where(valid, (tb - self.tb_grid[0]) / self.dtb, 0.0)
        iz = np.clip(np.floor(fz).astype(np.int64), 0, nz - 2)
        it = np.clip(np.floor(ft).astype(np.int64), 0, nt - 2)
        wz = np.clip(fz - iz, 0.0, 1.0)
        wt = np.clip(ft - it, 0.0, 1.0)

        w00 = (1.0 - wz) * (1.0 - wt)
        w01 = (1.0 - wz) * wt
        w10 = wz * (1.0 - wt)
        w11 = wz * wt

        b_interp = (
            w00 * self.b_ln[iz, it]
            + w01 * self.b_ln[iz, it + 1]
            + w10 * self.b_ln[iz + 1, it]
            + w11 * self.b_ln[iz + 1, it + 1]
        )
        v_interp = (
            w00 * self.v_dcr[iz, it]
            + w01 * self.v_dcr[iz, it + 1]
            + w10 * self.v_dcr[iz + 1, it]
            + w11 * self.v_dcr[iz + 1, it + 1]
        )
        b_out = np.where(valid, b_interp, ref_b_ln)
        v_out = np.where(valid, v_interp, ref_v_dcr)
        return b_out, v_out, valid


def _photopipe_extract(bpz_dir: str | os.PathLike) -> Path:
    """``bpz_dir`` as a path, raising where it is not a photo-z extract."""
    base = Path(bpz_dir)
    if not base.is_dir():
        raise NotADirectoryError(f"bpz_dir={str(bpz_dir)!r} is not a directory.")
    if not any(base.glob("ra=*.json")):
        raise FileNotFoundError(f"bpz_dir={str(bpz_dir)!r} holds no ra=NNN.json file.")
    return base


def _read_photopipe_row_group(
    bpz_dir: str | os.PathLike,
    ra_pfx: str,
    tile_id: str,
    columns: list[str],
):
    """Read a single tile row group from ``photopipe-dr6-extract``."""
    base = _photopipe_extract(bpz_dir)
    jpath = base / f"ra={ra_pfx}.json"
    ppath = base / f"ra={ra_pfx}.parquet"
    if not (jpath.is_file() and ppath.is_file()):
        return None
    meta = json.loads(jpath.read_text())
    tinfo = meta.get("tiles", {}).get(tile_id)
    if not tinfo or tinfo.get("status") != "ok" or tinfo["row_group"] is None:
        return None
    import pyarrow.parquet as pq

    pf = pq.ParquetFile(ppath)
    return pf.read_row_group(int(tinfo["row_group"]), columns=columns)


def _tile_has_photoz(bpz_dir: str | os.PathLike, ra_pfx: str, tile_id: str) -> bool:
    """Whether ``bpz_dir`` holds photo-z for a tile, raising where it should and does not.

    The manifests ``ra=NNN.json`` list the tiles of the PhotoPipe release: ``ok``
    with a row group, ``ok`` without one (no objects), ``missing`` (no photo-z
    catalogue) or ``unreadable``. A tile PhotoPipe never processed is not listed,
    and its strip may have no manifest. The extraction writes ``COMPLETE`` last,
    so an extract with that file has nothing to say on an unlisted tile, and one
    without it is taken to be partial.
    """
    base = _photopipe_extract(bpz_dir)
    jpath = base / f"ra={ra_pfx}.json"
    tiles = json.loads(jpath.read_text())["tiles"] if jpath.is_file() else {}
    if tile_id not in tiles:
        if (base / "COMPLETE").is_file():
            return False
        raise ValueError(
            f"Tile {tile_id} is not in the photo-z extract {str(base)!r}, which has no "
            "COMPLETE file and is taken to be partial."
        )
    status = tiles[tile_id]["status"]
    if status not in ("ok", "missing"):
        raise ValueError(f"Tile {tile_id} is {status} in the photo-z manifest {str(jpath)!r}.")
    if status == "missing" or tiles[tile_id]["row_group"] is None:
        return False
    ppath = jpath.with_suffix(".parquet")
    if not ppath.is_file():
        raise FileNotFoundError(f"No photo-z file {str(ppath)!r} for tile {tile_id}.")
    return True


def load_tile_bpz(
    bpz_dir: str | os.PathLike,
    tile_token: str,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    bpz_table: BPZChromaticTable,
    *,
    match_radius_arcsec: float = 0.5,
    min_filt: int = 2,
) -> dict:
    """Match a tile's galaxy positions to PhotoPipe DR6 BPZ and return
    per-object ``(b_ln, v_dcr_45, valid)`` arrays. No object of a tile the
    release has no photo-z for is ``valid``; a damaged or partial extract raises (:func:`_tile_has_photoz`).
    """
    n = len(ra_deg)
    empty = dict(
        b_ln=np.full(n, MEAN_STAR_BLN_644, dtype=np.float64),
        v_dcr_45=np.full(n, MEAN_STAR_VDCR, dtype=np.float64),
        valid=np.zeros(n, dtype=bool),
        n_matched=0,
        n_valid=0,
        tile_found=False,
    )
    if n == 0 or not bpz_dir:
        return empty
    tile_id, ra_pfx = parse_tile_id(tile_token)
    if not _tile_has_photoz(bpz_dir, ra_pfx, tile_id):
        return empty
    tbl = _read_photopipe_row_group(
        bpz_dir,
        ra_pfx,
        tile_id,
        ["ALPHA_J2000", "DELTA_J2000", "Z_B", "T_B", "NBPZ_FILT"],
    )
    if tbl is None or len(tbl) == 0:
        return empty

    pp_ra = tbl["ALPHA_J2000"].to_numpy(zero_copy_only=False)
    pp_dec = tbl["DELTA_J2000"].to_numpy(zero_copy_only=False)
    pp_zb = tbl["Z_B"].to_numpy(zero_copy_only=False)
    pp_tb = tbl["T_B"].to_numpy(zero_copy_only=False)
    pp_nf = tbl["NBPZ_FILT"].to_numpy(zero_copy_only=False)

    tree = cKDTree(_unit_xyz(pp_ra, pp_dec))
    rad = math.radians(float(match_radius_arcsec) / 3600.0)
    dist, idx = tree.query(_unit_xyz(ra_deg, dec_deg), distance_upper_bound=rad)
    matched = np.isfinite(dist)
    safe_idx = np.where(matched, idx, 0)

    zb = np.where(matched, pp_zb[safe_idx], np.nan)
    tb = np.where(matched, pp_tb[safe_idx], np.nan)
    nf = np.where(matched, pp_nf[safe_idx], 0)
    b_ln, v_dcr, valid = bpz_table.evaluate(zb, tb, nf, min_filt=min_filt)
    return dict(
        b_ln=b_ln,
        v_dcr_45=v_dcr,
        valid=valid,
        n_matched=int(matched.sum()),
        n_valid=int(valid.sum()),
        tile_found=True,
    )


def candidate_tiles_for_sky_box(ra_deg: np.ndarray, dec_deg: np.ndarray) -> list[tuple[str, str]]:
    """Enumerate UNIONS ``(ra_pfx, tile_id)`` tiles overlapping ``(ra_deg, dec_deg)``."""
    ok = np.isfinite(ra_deg) & np.isfinite(dec_deg)
    if not np.any(ok):
        return []
    ra = np.mod(np.asarray(ra_deg[ok], dtype=np.float64), 360.0)
    dec = np.asarray(dec_deg[ok], dtype=np.float64)
    iy_min = int(math.floor(2.0 * (float(dec.min()) + 90.0))) - 1
    iy_max = int(math.ceil(2.0 * (float(dec.max()) + 90.0))) + 1

    # Handle RA wrap across 0/360 cleanly by checking angular span
    ra_sorted = np.sort(ra)
    gaps = np.diff(np.concatenate([ra_sorted, [ra_sorted[0] + 360.0]]))
    max_gap_i = int(np.argmax(gaps))
    ra_lo = float(ra_sorted[(max_gap_i + 1) % len(ra_sorted)])
    ra_hi = float(ra_sorted[max_gap_i])
    if ra_hi < ra_lo:
        ra_hi += 360.0

    out: list[tuple[str, str]] = []
    seen = set()
    for iy in range(max(0, iy_min), min(360, iy_max) + 1):
        dec_c = 0.5 * iy - 90.0
        cos_d = max(math.cos(math.radians(dec_c)), 1e-3)
        n_ra = max(1, int(round(720.0 * cos_d)))
        ix_lo = int(math.floor(2.0 * ra_lo * cos_d)) - 1
        ix_hi = int(math.ceil(2.0 * ra_hi * cos_d)) + 1
        for ix_raw in range(ix_lo, ix_hi + 1):
            ix = ix_raw % n_ra
            key = (f"{ix:03d}", f"{ix:03d}.{iy:03d}")
            if key not in seen:
                seen.add(key)
                out.append(key)
    return out


def load_exposure_star_colours(
    bpz_dir: str | os.PathLike,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    *,
    match_radius_arcsec: float = 0.5,
) -> dict[str, np.ndarray]:
    """Match an exposure's stars to PhotoPipe DR6 GAaP ``(g-r, r-i, g-i)`` colours."""
    n = len(ra_deg)
    nan_arr = lambda: np.full(n, np.nan, dtype=np.float64)
    if n == 0 or not bpz_dir:
        return dict(r_i=nan_arr(), g_r=nan_arr(), g_i=nan_arr())

    cols = ["ALPHA_J2000", "DELTA_J2000", "MAG_GAAP_g", "MAG_GAAP_r", "MAG_GAAP_i"]
    pp_ra, pp_dec, pp_g, pp_r, pp_i = [], [], [], [], []
    for ra_pfx, tile_id in candidate_tiles_for_sky_box(ra_deg, dec_deg):
        tbl = _read_photopipe_row_group(bpz_dir, ra_pfx, tile_id, cols)
        if tbl is None or len(tbl) == 0:
            continue
        pp_ra.append(tbl["ALPHA_J2000"].to_numpy(zero_copy_only=False))
        pp_dec.append(tbl["DELTA_J2000"].to_numpy(zero_copy_only=False))
        pp_g.append(tbl["MAG_GAAP_g"].to_numpy(zero_copy_only=False))
        pp_r.append(tbl["MAG_GAAP_r"].to_numpy(zero_copy_only=False))
        pp_i.append(tbl["MAG_GAAP_i"].to_numpy(zero_copy_only=False))

    if not pp_ra:
        return dict(r_i=nan_arr(), g_r=nan_arr(), g_i=nan_arr())

    ra_cat = np.concatenate(pp_ra)
    dec_cat = np.concatenate(pp_dec)
    mg = np.concatenate(pp_g).astype(np.float64)
    mr = np.concatenate(pp_r).astype(np.float64)
    mi = np.concatenate(pp_i).astype(np.float64)

    mg = np.where((mg > 10.0) & (mg < 35.0), mg, np.nan)
    mr = np.where((mr > 10.0) & (mr < 35.0), mr, np.nan)
    mi = np.where((mi > 10.0) & (mi < 35.0), mi, np.nan)

    tree = cKDTree(_unit_xyz(ra_cat, dec_cat))
    rad = math.radians(float(match_radius_arcsec) / 3600.0)
    dist, idx = tree.query(_unit_xyz(ra_deg, dec_deg), distance_upper_bound=rad)
    matched = np.isfinite(dist)
    safe = np.where(matched, idx, 0)
    g_m = np.where(matched, mg[safe], np.nan)
    r_m = np.where(matched, mr[safe], np.nan)
    i_m = np.where(matched, mi[safe], np.nan)
    return dict(r_i=r_m - i_m, g_r=g_m - r_m, g_i=g_m - i_m)


def focal_plane_arcmin(ccd: int, pos_ccd: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Map CCD pixel positions ``(N, 2)`` to sky-aligned focal-plane ``(xa, ya)`` [arcmin]."""
    u_loc, v_loc = R.ccd_coordinates(np.asarray(pos_ccd, dtype=np.float64))
    sign = -1.0 if R.is_top_ccd(int(ccd)) else 1.0
    cx, cy = R.ccd_center_fp(int(ccd))
    fx = cx + (sign * u_loc) * R.LX
    fy = cy + (sign * v_loc) * R.LY
    return fx * ARCMIN_PER_PIX, fy * ARCMIN_PER_PIX


def evaluate_chromatic_3_from_header(
    hdr,
    b_ln: np.ndarray,
    v_dcr_45: np.ndarray,
    chrom_valid: np.ndarray,
    xa_arcmin: np.ndarray,
    ya_arcmin: np.ndarray,
    *,
    params: MegacamChromaticTensor = MEGACAM_CALIBRATED,
) -> np.ndarray:
    """Evaluate per-object ``(dg1, dg2, dlnT)`` shifts from ``.psf`` ``JPSF_*`` header cards.

    Returns an all-zero ``(N, 3)`` array when ``JPSF_CM`` is missing or ``'none'``,
    and zeroes any row with ``chrom_valid == False`` or non-finite inputs.
    """
    b = np.asarray(b_ln, dtype=np.float64)
    v = np.asarray(v_dcr_45, dtype=np.float64)
    n = len(b)
    mode = str(hdr.get("JPSF_CM", "none")).strip().lower()
    if mode in ("", "none") or n == 0:
        return np.zeros((n, 3), dtype=np.float64)

    valid = np.asarray(chrom_valid, dtype=bool) & np.isfinite(b) & np.isfinite(v)
    if not np.any(valid):
        return np.zeros((n, 3), dtype=np.float64)

    if "JPSF_RBL" not in hdr or "JPSF_RVD" not in hdr:
        raise ValueError(
            f"Chromatic PSF header sets JPSF_CM={mode!r} without required "
            "reference cards JPSF_RBL and JPSF_RVD"
        )
    ref_b = float(hdr["JPSF_RBL"])
    ref_v = float(hdr["JPSF_RVD"])
    tan2_z = float(hdr.get("JPSF_TZ2", 0.0))
    dcr_u1 = float(hdr.get("JPSF_DU1", 0.0))
    dcr_u2 = float(hdr.get("JPSF_DU2", 0.0))
    T_safe = max(float(hdr.get("JPSF_TPS", 0.20)), 0.03)

    db = np.where(valid, b - ref_b, 0.0)
    dv = np.where(valid, v - ref_v, 0.0)
    x_deg = np.asarray(xa_arcmin, dtype=np.float64) / 60.0
    y_deg = np.asarray(ya_arcmin, dtype=np.float64) / 60.0

    dT_opt = (
        params.dT_opt_arcsec2
        + params.dT_opt_x_arcsec2 * x_deg
        + params.dT_opt_y_arcsec2 * y_deg
    )
    dlnT = (params.p_see + dT_opt / T_safe) * db + params.c_dcr_size * (dv * tan2_z / T_safe)

    dcr_e = params.c_dcr_ellip * (dv * tan2_z / (2.0 * T_safe))
    M1_opt = params.M1_opt_arcsec2 + params.M1_opt_x_arcsec2 * x_deg + params.M1_opt_y_arcsec2 * y_deg
    M2_opt = params.M2_opt_arcsec2 + params.M2_opt_x_arcsec2 * x_deg + params.M2_opt_y_arcsec2 * y_deg
    dg1 = dcr_e * dcr_u1 + (M1_opt / T_safe) * db
    dg2 = dcr_e * dcr_u2 + (M2_opt / T_safe) * db

    if mode in ("phys_eb", "phys_pixel"):
        dg1 = dg1 + float(hdr.get("JPSF_CG1", 0.0)) * db
        dg2 = dg2 + float(hdr.get("JPSF_CG2", 0.0)) * db
        dlnT = dlnT + float(hdr.get("JPSF_CDT", 0.0)) * db

    out = np.column_stack([dg1, dg2, dlnT])
    return np.where(valid[:, None], out, 0.0)
