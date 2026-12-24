"""THE COLOUR TERM OF THE PIXEL PSF, WITHOUT JAX.

The colours of an exposure's stars, from Gaia's ``BP - RP``, as r-band spectral moments
``(b_ln, V_DCR)``, and the change of a PSF model with them, from the ``JPSF_*`` cards of
its ``.psf`` file. ``psfex_interp`` evaluates it at the moments of each star or galaxy.

All ``b_ln`` values are expressed on the ``LAM_REF_NM = 644.20 nm`` scale
(``b_ln = -<ln(lam / 644.20)>``) so stellar and galaxy spectral moments sit on
one exact physical axis, and each ``.psf`` header records its own reference
point ``(JPSF_RBL, JPSF_RVD)`` for exact star-to-galaxy cancellation.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import os
from pathlib import Path
from typing import Optional

import numpy as np
from scipy.spatial import cKDTree

from shapepipe.modules.psfex_reg_package import psfex_reg as R
from shapepipe.utilities.gaia import stars_near

ARCMIN_PER_PIX: float = 0.187 / 60.0
LAM_REF_NM: float = 644.20
V_DCR_REF_ARCSEC2: float = 47.86e-4

# Mean North UNIONS PSF-star spectral moments on the LAM_REF_NM=644.20 nm scale
# (DESI-spectra-calibrated zero-flux PSF star mean).
MEAN_STAR_BLN_644: float = 0.001000
MEAN_STAR_VDCR: float = 47.52e-4

# The star colour table recorded in .psf headers (JPSF_SCT).
GAIA_STAR_COLOUR_TABLE: str = "gaia2d_desi"
# Seeing exponent used when a .psf header lacks JPSF_PSE.
ABSENT_HEADER_P_SEE: float = 0.9504

# DESI-spectra-calibrated 2D Gaia DR3 (BP-RP, r) -> b_ln lookup table on
# LAM_REF_NM=644.20 nm (82 real MegaCam exposures, smooth across magnitudes
# including beyond r=21.5 where Gaia BP-RP Eddington bias and completeness
# shift rapidly).
GAIA_BPRP_KNOTS = np.array(
    [0.0, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.45, 2.8, 4.0],
    dtype=np.float64,
)
GAIA_MAG_KNOTS = np.array(
    [18.2622, 18.7579, 19.2612, 19.7577, 20.2560, 20.7566, 21.1118, 21.3657, 21.6628, 22.1553],
    dtype=np.float64,
)
GAIA_BPRP_MAG_BLN = np.array(
    [
        [0.015791, 0.015506, 0.014718, 0.014229, 0.013020, 0.010962, 0.009423, 0.005701, -0.003997, -0.012357],
        [0.012363, 0.012251, 0.012179, 0.011949, 0.011442, 0.010360, 0.008294, 0.000984, -0.006794, -0.014347],
        [0.010634, 0.010647, 0.010665, 0.010697, 0.010391, 0.009239, 0.006762, -0.001451, -0.008047, -0.015010],
        [0.008950, 0.009026, 0.009032, 0.008946, 0.008563, 0.007469, 0.004342, -0.004828, -0.010235, -0.015673],
        [0.007050, 0.007122, 0.007013, 0.006839, 0.005970, 0.004625, 0.001249, -0.006188, -0.010473, -0.016336],
        [0.005222, 0.005162, 0.005132, 0.004692, 0.003590, 0.001592, -0.001474, -0.007657, -0.011259, -0.017000],
        [0.003342, 0.003309, 0.003209, 0.002880, 0.001304, -0.001652, -0.004404, -0.008345, -0.012490, -0.017663],
        [0.001578, 0.001511, 0.001270, 0.000723, -0.001404, -0.004296, -0.006587, -0.009430, -0.012881, -0.018326],
        [-0.000909, -0.000985, -0.001163, -0.002042, -0.004068, -0.006714, -0.008036, -0.010721, -0.014067, -0.018989],
        [-0.003612, -0.003683, -0.003955, -0.004744, -0.006496, -0.008755, -0.009525, -0.011479, -0.013648, -0.019652],
        [-0.006241, -0.006441, -0.006681, -0.007404, -0.009068, -0.011020, -0.010383, -0.011185, -0.014167, -0.020481],
        [-0.009736, -0.010031, -0.010369, -0.011085, -0.012365, -0.013403, -0.010338, -0.010890, -0.013834, -0.021642],
        [-0.012529, -0.013800, -0.013788, -0.014562, -0.015765, -0.016127, -0.006215, -0.007731, -0.013788, -0.023963],
    ],
    dtype=np.float64,
)
# Reference 1D slice at bright magnitudes (r = 19.26) where Gaia BP-RP is unbiased.
GAIA_BPRP_BLN = GAIA_BPRP_MAG_BLN[:, 2]

# Gaia DR3 BP-RP -> V_DCR running-median locus (716 UNIONS exposures).
GAIA_VDCR_BPRP_KNOTS = np.array(
    [
        -0.2, 0.0, 0.2, 0.4, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4,
        1.6, 1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.3, 3.6, 4.0,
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

# DESI-spectra-calibrated b_ln(r) fallback for stars without Gaia BP-RP:
# all-star means for r < 20.5 and 0.25-mag unmatched-star bins from r=20.9 to 22.4.
FAINT_STAR_MAG_KNOTS = np.array(
    [18.2622, 18.7579, 19.2612, 19.7577, 20.2560, 20.9128, 21.1604, 21.3827, 21.6279, 21.8775, 22.1264, 22.3757],
    dtype=np.float64,
)
FAINT_STAR_MAG_BLN = np.array(
    [0.003141, 0.002517, 0.002074, 0.001900, 0.001523, 0.009625, 0.007145, 0.005569, 0.003204, 0.001542, 0.000797, 0.000721],
    dtype=np.float64,
)
_FAINT_VDCR_MAG_KNOTS = np.array([19.75, 20.25, 20.75, 21.25, 21.75, 22.25], dtype=np.float64)
_FAINT_VDCR_VALUES = np.array([0.004761, 0.004753, 0.004748, 0.004741, 0.004737, 0.004735], dtype=np.float64)
FAINT_STAR_MAG_VDCR = np.interp(FAINT_STAR_MAG_KNOTS, _FAINT_VDCR_MAG_KNOTS, _FAINT_VDCR_VALUES)


@dataclass(frozen=True)
class MegacamChromaticTensor:
    """12-parameter MegaCam WFC optical chromaticity + Maunakea DCR parameters."""

    p_see: float = 0.84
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


def gaia_star_spectral_moments(
    bp_rp: np.ndarray,
    mag_r: Optional[np.ndarray] = None,
    *,
    faint_mag_cut: float = 19.5,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Map Gaia DR3 ``BP - RP`` and MegaCam ``r`` magnitude onto ``(b_ln, v_dcr_45, valid)``.

    Uses the DESI-calibrated 2D ``(BP - RP, r)`` table with bilinear interpolation
    across magnitude so faint-star Gaia ``BP - RP`` Eddington bias is removed.
    Stars without a Gaia ``BP - RP`` match that are fainter than ``faint_mag_cut``
    receive the smooth magnitude-dependent mean for unmatched stars.
    """
    col = np.asarray(bp_rp, dtype=np.float64)
    has_gaia = np.isfinite(col) & (col > -1.0) & (col < 5.0)
    col_b = np.clip(np.where(has_gaia, col, 1.5), GAIA_BPRP_KNOTS[0], GAIA_BPRP_KNOTS[-1])
    col_v = np.clip(np.where(has_gaia, col, 1.5), GAIA_VDCR_BPRP_KNOTS[0], GAIA_VDCR_BPRP_KNOTS[-1])

    if mag_r is None:
        b_has = np.interp(col_b, GAIA_BPRP_KNOTS, GAIA_BPRP_BLN)
        mr = None
    else:
        mr = np.asarray(mag_r, dtype=np.float64)
        # Bright reference mag (19.0) where a Gaia-matched star has non-finite mag_r
        mr_for_has = np.where(np.isfinite(mr), mr, 19.0)
        n_r = len(GAIA_MAG_KNOTS)
        r_idx = np.clip(
            np.interp(mr_for_has, GAIA_MAG_KNOTS, np.arange(n_r, dtype=np.float64)),
            0.0,
            n_r - 1.0,
        )
        lo = np.minimum(r_idx.astype(np.int64), n_r - 2)
        hi = lo + 1
        frac = r_idx - lo
        # Evaluate 1D colour interpolation on each magnitude column, then blend
        c_idx = np.clip(
            np.interp(col_b, GAIA_BPRP_KNOTS, np.arange(len(GAIA_BPRP_KNOTS), dtype=np.float64)),
            0.0,
            len(GAIA_BPRP_KNOTS) - 1.0,
        )
        c_lo = np.minimum(c_idx.astype(np.int64), len(GAIA_BPRP_KNOTS) - 2)
        c_hi = c_lo + 1
        c_f = c_idx - c_lo
        b_lo = (1.0 - c_f) * GAIA_BPRP_MAG_BLN[c_lo, lo] + c_f * GAIA_BPRP_MAG_BLN[c_hi, lo]
        b_hi = (1.0 - c_f) * GAIA_BPRP_MAG_BLN[c_lo, hi] + c_f * GAIA_BPRP_MAG_BLN[c_hi, hi]
        b_has = (1.0 - frac) * b_lo + frac * b_hi

    b_ln = np.where(has_gaia, b_has, MEAN_STAR_BLN_644)
    v_dcr = np.where(has_gaia, np.interp(col_v, GAIA_VDCR_BPRP_KNOTS, GAIA_BPRP_VDCR), MEAN_STAR_VDCR)
    valid = has_gaia.copy()

    if mr is not None:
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
    p_see = float(hdr["JPSF_PSE"]) if "JPSF_PSE" in hdr else ABSENT_HEADER_P_SEE
    dlnT = (p_see + dT_opt / T_safe) * db + params.c_dcr_size * (dv * tan2_z / T_safe)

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
