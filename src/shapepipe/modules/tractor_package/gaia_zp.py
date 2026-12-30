"""PER-TILE ZERO-POINT CALIBRATION FROM GAIA DR4 STARS.

Aligns each tile's u, g, i, z, and z2 photometry to r using clean single
Gaia DR4 stars placed on a universal 2D ((BP - RP)_0, G_0) stellar color locus.
r stays anchored to its own zero point (factor 1.0); u removes the universal
halo-metallicity trend with Galactic latitude |b| so only its tile-to-tile
zero-point offset enters.
"""

from __future__ import annotations

import os
from pathlib import Path

import h5py
import numpy as np
from scipy.spatial import cKDTree

from shapepipe.utilities.gaia import stars_near

from .constants import AB_UJY_ZP, BANDS

# Gaia DR4 Galactic extinction coefficients A_G / E(B-V) and E(BP-RP) / E(B-V).
GAIA_A_G: float = 2.740
GAIA_E_BPRP: float = 1.339

# Clean calibration star selection bounds.
R_MAG_MIN: float = 17.5
R_MAG_MAX: float = 21.0
BPRP_MIN: float = 0.5
BPRP_MAX: float = 2.8
MAX_MAG_ERR: float = 0.15
MATCH_RADIUS_ARCSEC: float = 1.0
MIN_STARS_DEFAULT: int = 8
MAX_SHIFT_MAG: float = 0.25

# IAU J2000 North Galactic Pole [radians].
_NGP_RA_RAD: float = float(np.deg2rad(192.85948))
_NGP_DEC_RAD: float = float(np.deg2rad(27.12825))

# Required HDF5 datasets in gaia_dr4_unions.h5.
_REQUIRED_DR4_KEYS: tuple[str, ...] = (
    "ra",
    "dec",
    "phot_g_mean_mag",
    "bp_rp",
    "veto_cut_a",
    "blended",
    "hpx6_offsets",
    "footprint_pix6",
)

# Per-band empirical-Bayes prior scatter [mag] for low-star-count shrinkage.
SIG_PRIOR_MAG: dict[str, float] = {
    "u": 0.025,
    "g": 0.020,
    "r": 0.010,
    "i": 0.030,
    "z": 0.012,
    "z2": 0.030,
}

# Universal (BP - RP)_0 grid knots [mag] and dereddened G_0 bin edges [mag].
BPRP_KNOTS: np.ndarray = np.array(
    (0.525, 0.575, 0.625, 0.675, 0.725, 0.775, 0.825, 0.875, 0.925, 0.975, 1.025, 1.075, 1.125, 1.175, 1.225, 1.275, 1.325, 1.375, 1.425, 1.475, 1.525, 1.575, 1.625, 1.675, 1.725, 1.775, 1.825, 1.875, 1.925, 1.975, 2.025, 2.075, 2.125, 2.175, 2.225, 2.275, 2.325, 2.375, 2.425, 2.475, 2.525, 2.575, 2.625, 2.675, 2.725, 2.775),
    dtype=np.float64,
)
G_EDGES: np.ndarray = np.array(
    (17.0, 17.8, 18.4, 19.0, 19.8),
    dtype=np.float64,
)

# Universal quadratic polynomial in |b| [deg] for halo metallicity in u - r.
U_GALB_POLY: np.ndarray = np.array(
    (3.4158e-05, -0.004495075, 0.1273947627),
    dtype=np.float64,
)

# Expected dereddened (m_b - m_r) [mag] on the 4 x 46 (G_0, (BP - RP)_0) grid,
# anchored externally to the PS1 DR2 / SDSS DR17 AB photometric system.
LOCUS_TABLES: dict[str, np.ndarray] = {
    "u": np.array(
    (
        (3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.90404, 3.91522, 3.92739, 3.97089, 3.92139, 3.98242, 3.93861, 3.97699, 4.01322, 4.02177, 4.02791, 3.98013, 4.00096),
        (0.76977, 0.86586, 0.93497, 1.01048, 1.11445, 1.28628, 1.41288, 1.56172, 1.73002, 1.88894, 2.07801, 2.25368, 2.43268, 2.58836, 2.76413, 2.90396, 3.06327, 3.19969, 3.32077, 3.44011, 3.53252, 3.60193, 3.67840, 3.72746, 3.77045, 3.80555, 3.85163, 3.86497, 3.87845, 3.90857, 3.91566, 3.91760, 3.92273, 3.92811, 3.93309, 3.95428, 3.94981, 3.96253, 3.96250, 3.96575, 4.00266, 4.00300, 4.01440, 4.02018, 4.02115, 4.06063),
        (0.61951, 0.86142, 0.94338, 1.00920, 1.09069, 1.22187, 1.36474, 1.50843, 1.66502, 1.83868, 2.02260, 2.20059, 2.36256, 2.55036, 2.72320, 2.85665, 3.01136, 3.14711, 3.27041, 3.38957, 3.46886, 3.55783, 3.63219, 3.69522, 3.73372, 3.77722, 3.81663, 3.83856, 3.87067, 3.87614, 3.88656, 3.89886, 3.91588, 3.92373, 3.92943, 3.93192, 3.94842, 3.94245, 3.95485, 3.96447, 3.96349, 3.97978, 3.99328, 4.02480, 4.01323, 4.05446),
        (0.58836, 0.89948, 0.95672, 1.01116, 1.06955, 1.16144, 1.29113, 1.43692, 1.58406, 1.75844, 1.92497, 2.12973, 2.30132, 2.47908, 2.64237, 2.79744, 2.95821, 3.10739, 3.22379, 3.33828, 3.43416, 3.51728, 3.58109, 3.64431, 3.69379, 3.72784, 3.75875, 3.79374, 3.81451, 3.82419, 3.83627, 3.84915, 3.85883, 3.86967, 3.88588, 3.88574, 3.88019, 3.88196, 3.87744, 3.90851, 3.90834, 3.89624, 3.93153, 3.90353, 3.93154, 3.94002),
    ),
        dtype=np.float64,
    ),
    "g": np.array(
    (
        (1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37384, 1.37599, 1.37123, 1.38663, 1.38341, 1.39752, 1.39126, 1.38965, 1.38686, 1.41535, 1.42418, 1.41711, 1.42774),
        (0.13171, 0.17994, 0.22714, 0.26525, 0.30848, 0.35924, 0.39901, 0.44467, 0.49159, 0.53818, 0.58658, 0.63778, 0.68602, 0.74044, 0.79328, 0.85033, 0.90327, 0.95146, 1.01271, 1.05569, 1.10308, 1.14648, 1.18382, 1.22177, 1.25425, 1.28451, 1.30608, 1.32669, 1.34005, 1.35398, 1.35965, 1.36625, 1.36539, 1.37725, 1.37564, 1.38228, 1.38395, 1.38557, 1.39200, 1.38810, 1.39142, 1.40123, 1.41356, 1.41571, 1.41957, 1.42735),
        (0.12043, 0.19458, 0.23229, 0.26322, 0.30161, 0.34798, 0.39067, 0.43848, 0.48429, 0.52793, 0.57546, 0.63016, 0.67725, 0.72963, 0.78771, 0.83744, 0.89181, 0.94198, 0.99452, 1.04604, 1.08967, 1.13586, 1.17460, 1.21250, 1.24849, 1.27744, 1.29825, 1.31792, 1.33224, 1.34585, 1.35216, 1.36537, 1.36542, 1.37049, 1.37235, 1.37638, 1.38115, 1.38291, 1.38263, 1.38803, 1.39356, 1.40104, 1.40105, 1.40854, 1.41781, 1.43064),
        (0.17081, 0.21144, 0.23989, 0.26563, 0.29418, 0.33415, 0.38307, 0.42776, 0.47093, 0.52018, 0.56430, 0.61647, 0.66915, 0.71981, 0.77598, 0.82573, 0.88237, 0.93468, 0.98607, 1.03755, 1.08196, 1.12507, 1.16726, 1.20694, 1.23775, 1.26651, 1.28794, 1.30897, 1.32505, 1.33584, 1.34606, 1.35561, 1.36336, 1.36769, 1.37432, 1.37744, 1.38055, 1.38215, 1.38414, 1.38928, 1.39156, 1.39461, 1.40289, 1.40588, 1.41343, 1.42530),
    ),
        dtype=np.float64,
    ),
    "i": np.array(
    (
        (-0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.82470, -0.85393, -0.88633, -0.91480, -0.96025, -0.98018, -1.00605, -1.04889, -1.07208, -1.10917, -1.13960, -1.18139, -1.17611),
        (-0.02813, -0.03348, -0.05126, -0.06388, -0.07708, -0.09410, -0.10791, -0.12670, -0.13678, -0.15372, -0.17114, -0.18432, -0.20316, -0.21997, -0.23568, -0.25336, -0.27317, -0.29014, -0.31172, -0.33847, -0.35841, -0.38399, -0.41797, -0.44334, -0.47774, -0.50624, -0.54125, -0.57489, -0.60925, -0.64358, -0.68221, -0.72408, -0.75765, -0.79340, -0.83263, -0.86952, -0.90453, -0.94629, -0.97807, -1.01638, -1.04880, -1.08125, -1.10866, -1.14845, -1.17289, -1.19368),
        (-0.01033, -0.04505, -0.05205, -0.06612, -0.07758, -0.09392, -0.10906, -0.12677, -0.13779, -0.15474, -0.17030, -0.18385, -0.20212, -0.21914, -0.23564, -0.25106, -0.27194, -0.28859, -0.30944, -0.33410, -0.35319, -0.38685, -0.40878, -0.43880, -0.47284, -0.49802, -0.53421, -0.57263, -0.60339, -0.64024, -0.68275, -0.72102, -0.75746, -0.79209, -0.83676, -0.87004, -0.90891, -0.94455, -0.98033, -1.01596, -1.04832, -1.08455, -1.11252, -1.14222, -1.16684, -1.20182),
        (-0.03629, -0.05680, -0.06619, -0.07182, -0.08025, -0.09511, -0.10976, -0.12665, -0.14244, -0.15750, -0.17354, -0.18766, -0.20197, -0.21796, -0.23776, -0.25487, -0.27348, -0.29221, -0.31447, -0.33506, -0.35616, -0.38188, -0.41015, -0.43804, -0.47251, -0.50011, -0.53597, -0.57003, -0.60968, -0.64819, -0.68298, -0.72316, -0.76236, -0.80183, -0.84373, -0.87661, -0.91341, -0.95277, -0.98722, -1.01840, -1.04612, -1.08130, -1.11497, -1.14213, -1.16679, -1.19552),
    ),
        dtype=np.float64,
    ),
    "z": np.array(
    (
        (-1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.35949, -1.41871, -1.47480, -1.52273, -1.57599, -1.61619, -1.68031, -1.73331, -1.76979, -1.84161, -1.90634, -1.93262),
        (0.04013, -0.02342, -0.04159, -0.06015, -0.08775, -0.11181, -0.13788, -0.16544, -0.19919, -0.22719, -0.25177, -0.27870, -0.31105, -0.34129, -0.37025, -0.40733, -0.43707, -0.46649, -0.50221, -0.54890, -0.58377, -0.62512, -0.67548, -0.71708, -0.76631, -0.81901, -0.86796, -0.92840, -0.98083, -1.03890, -1.09552, -1.15470, -1.21343, -1.27382, -1.33500, -1.38884, -1.44529, -1.50756, -1.56585, -1.62373, -1.68223, -1.73603, -1.78978, -1.84917, -1.89561, -1.94226),
        (0.02107, -0.01857, -0.04349, -0.06399, -0.08611, -0.11121, -0.13937, -0.16742, -0.19507, -0.22649, -0.25463, -0.28111, -0.31222, -0.33975, -0.37140, -0.40288, -0.42981, -0.46705, -0.50414, -0.54071, -0.57915, -0.62409, -0.66485, -0.70918, -0.76270, -0.80946, -0.85666, -0.91755, -0.97445, -1.03101, -1.09674, -1.14873, -1.21199, -1.26919, -1.33079, -1.39013, -1.45124, -1.50798, -1.56167, -1.62182, -1.67784, -1.73351, -1.78217, -1.83673, -1.88854, -1.94381),
        (-0.03699, -0.04535, -0.05434, -0.06754, -0.08541, -0.11051, -0.13986, -0.17204, -0.20034, -0.22648, -0.25894, -0.28916, -0.31495, -0.34369, -0.37472, -0.40776, -0.43873, -0.47394, -0.50547, -0.54683, -0.58132, -0.62217, -0.66429, -0.71239, -0.76746, -0.80926, -0.86630, -0.91708, -0.97990, -1.03752, -1.09292, -1.15527, -1.21657, -1.27371, -1.34077, -1.39284, -1.45168, -1.51001, -1.56524, -1.61512, -1.66299, -1.72461, -1.77650, -1.82047, -1.86845, -1.91352),
    ),
        dtype=np.float64,
    ),
    "z2": np.array(
    (
        (-1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.35609, -1.37983, -1.43518, -1.47598, -1.53555, -1.56983, -1.63874, -1.66534, -1.72770, -1.79844, -1.78825),
        (0.01584, -0.04145, -0.03841, -0.06056, -0.08660, -0.10591, -0.13761, -0.16329, -0.18295, -0.21212, -0.23775, -0.26916, -0.28714, -0.31781, -0.34321, -0.37545, -0.40381, -0.44455, -0.46225, -0.52248, -0.55044, -0.59215, -0.64002, -0.67449, -0.72941, -0.78643, -0.82613, -0.86896, -0.93323, -0.98982, -1.04517, -1.10507, -1.15696, -1.20833, -1.27078, -1.32526, -1.37862, -1.43607, -1.47646, -1.54056, -1.58706, -1.65064, -1.69083, -1.74628, -1.79349, -1.82958),
        (0.01498, -0.03211, -0.04786, -0.06461, -0.08969, -0.11227, -0.13165, -0.16271, -0.18577, -0.21125, -0.23729, -0.26736, -0.29421, -0.32341, -0.35224, -0.37671, -0.40873, -0.43893, -0.46666, -0.50885, -0.54391, -0.59114, -0.63126, -0.67679, -0.71814, -0.76644, -0.82005, -0.87686, -0.92982, -0.97981, -1.04827, -1.09927, -1.15932, -1.20617, -1.26908, -1.32000, -1.37375, -1.43234, -1.49243, -1.55103, -1.61055, -1.63704, -1.69482, -1.74440, -1.78471, -1.83360),
        (-0.03548, -0.06282, -0.06594, -0.07808, -0.09161, -0.11533, -0.13850, -0.16622, -0.19016, -0.21765, -0.24407, -0.27249, -0.29819, -0.32344, -0.35413, -0.38374, -0.41361, -0.44819, -0.47447, -0.51842, -0.55134, -0.58978, -0.63092, -0.67814, -0.72060, -0.77131, -0.82285, -0.87527, -0.93147, -0.99169, -1.04258, -1.10620, -1.15181, -1.21681, -1.28014, -1.33419, -1.39006, -1.44443, -1.49550, -1.53874, -1.59916, -1.64090, -1.69142, -1.73557, -1.77731, -1.81968),
    ),
        dtype=np.float64,
    ),
}
# The row of the brightest stars has values of its own from the last of its equal
# entries on, near (BP - RP)_0 = 2.2; bluer stars as bright have the next row's.
for _table in LOCUS_TABLES.values():
    _own = np.flatnonzero(_table[0] == _table[0, 0])[-1]
    _table[0, :_own] = _table[1, :_own]


def _unit_xyz(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    ra_rad = np.deg2rad(ra_deg)
    dec_rad = np.deg2rad(dec_deg)
    cos_d = np.cos(dec_rad)
    return np.column_stack((cos_d * np.cos(ra_rad), cos_d * np.sin(ra_rad), np.sin(dec_rad)))


def _abs_galactic_lat_deg(ra_deg: float, dec_deg: float) -> float:
    ra_rad = np.deg2rad(ra_deg)
    dec_rad = np.deg2rad(dec_deg)
    sin_b = (
        np.sin(dec_rad) * np.sin(_NGP_DEC_RAD)
        + np.cos(dec_rad) * np.cos(_NGP_DEC_RAD) * np.cos(ra_rad - _NGP_RA_RAD)
    )
    return float(np.abs(np.rad2deg(np.arcsin(np.clip(sin_b, -1.0, 1.0)))))


def _is_gaia_dr4_h5(path: str | os.PathLike | None) -> bool:
    if not path:
        return False
    p = Path(path)
    if not p.is_file() or p.suffix.lower() not in (".h5", ".hdf5"):
        return False
    try:
        with h5py.File(p, "r") as handle:
            return all(k in handle for k in _REQUIRED_DR4_KEYS)
    except OSError:
        return False


def calibrate_gaia_zeropoints(
    ra: np.ndarray,
    dec: np.ndarray,
    flux_by_band: dict[str, np.ndarray],
    err_by_band: dict[str, np.ndarray],
    ok_by_band: dict[str, np.ndarray],
    star_mask: np.ndarray,
    ebv: np.ndarray,
    gaia_cat: str | os.PathLike | None = None,
    min_stars: int = MIN_STARS_DEFAULT,
    max_shift_mag: float = MAX_SHIFT_MAG,
) -> tuple[dict[str, float], dict[str, dict[str, float | int]]]:
    """Estimate per-band multiplicative zero-point factors from Gaia DR4 stars.

    Measures each band's median color residual ``(m_b - m_r) - locus_b`` on
    clean single Gaia DR4 stars, removes the halo-metallicity ``|b|`` trend in
    ``u``, applies empirical-Bayes shrinkage for low star counts, and returns
    ``factor_b = 10**(0.4 * d_b)`` with ``r`` fixed to ``1.0``.

    Returns unity factors when ``gaia_cat`` is absent, not a Gaia DR4 HDF5
    table, does not cover the tile, or has fewer than ``min_stars`` matches.
    """
    factors = {b: 1.0 for b in BANDS}
    info: dict[str, dict[str, float | int]] = {}
    if "r" not in flux_by_band or not _is_gaia_dr4_h5(gaia_cat):
        return factors, info

    sel_stars = np.asarray(star_mask, dtype=bool)
    idx_s = np.flatnonzero(sel_stars)
    if len(idx_s) < min_stars:
        return factors, info

    ra_s = np.asarray(ra, dtype=np.float64)[idx_s]
    dec_s = np.asarray(dec, dtype=np.float64)[idx_s]
    ebv_s = np.asarray(ebv, dtype=np.float64)[idx_s]
    finite_pos = np.isfinite(ra_s) & np.isfinite(dec_s) & np.isfinite(ebv_s)
    if int(np.sum(finite_pos)) < min_stars:
        return factors, info
    idx_s = idx_s[finite_pos]
    ra_s = ra_s[finite_pos]
    dec_s = dec_s[finite_pos]
    ebv_s = ebv_s[finite_pos]

    try:
        g_ra, g_dec, g_mag, g_bprp, g_veto, g_blend = stars_near(
            str(gaia_cat),
            ra_s,
            dec_s,
            ["ra", "dec", "phot_g_mean_mag", "bp_rp", "veto_cut_a", "blended"],
        )
    except ValueError:
        return factors, info

    good_g = (
        (np.asarray(g_veto) == 0)
        & (np.asarray(g_blend) == 0)
        & np.isfinite(g_ra)
        & np.isfinite(g_dec)
        & np.isfinite(g_mag)
        & np.isfinite(g_bprp)
    )
    n_good_g = int(np.sum(good_g))
    if n_good_g < min_stars:
        return factors, info

    tree = cKDTree(_unit_xyz(g_ra[good_g], g_dec[good_g]))
    rad = 2.0 * np.sin(np.deg2rad(MATCH_RADIUS_ARCSEC / 3600.0) / 2.0)
    dist, match = tree.query(_unit_xyz(ra_s, dec_s), distance_upper_bound=rad)
    hit = np.isfinite(dist) & (match < n_good_g)
    if int(np.sum(hit)) < min_stars:
        return factors, info

    g_mag_ok = np.asarray(g_mag[good_g], dtype=np.float64)[match[hit]]
    g_bp_ok = np.asarray(g_bprp[good_g], dtype=np.float64)[match[hit]]
    idx_m = idx_s[hit]
    ebv_m = ebv_s[hit]

    g0 = g_mag_ok - GAIA_A_G * ebv_m
    bp0 = g_bp_ok - GAIA_E_BPRP * ebv_m

    fr = np.asarray(flux_by_band["r"], dtype=np.float64)[idx_m]
    er = np.asarray(err_by_band["r"], dtype=np.float64)[idx_m]
    okr = np.asarray(ok_by_band["r"], dtype=bool)[idx_m]
    good_r = okr & np.isfinite(fr) & np.isfinite(er) & (fr > 0.0) & (er > 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        mr = np.where(good_r, AB_UJY_ZP - 2.5 * np.log10(np.maximum(fr, 1e-30)), np.nan)
        emr = np.where(good_r, 1.0857362 * er / np.maximum(fr, 1e-30), np.nan)

    base = (
        good_r
        & (mr > R_MAG_MIN)
        & (mr < R_MAG_MAX)
        & (emr < MAX_MAG_ERR)
        & (g0 >= G_EDGES[0])
        & (g0 < G_EDGES[-1])
        & (bp0 > BPRP_MIN)
        & (bp0 < BPRP_MAX)
    )
    n_r = int(np.sum(base))
    if n_r < min_stars:
        return factors, info

    info["r"] = {"d_mag": 0.0, "n_stars": n_r}
    # right ascensions about the first star's: a tile may lie across 0
    ra_mid = ra_s[0] + np.median((ra_s - ra_s[0] + 180.0) % 360.0 - 180.0)
    abs_b = _abs_galactic_lat_deg(float(ra_mid), float(np.median(dec_s)))
    g_bin = np.clip(np.digitize(g0, G_EDGES) - 1, 0, len(G_EDGES) - 2)

    for b in ("u", "g", "i", "z", "z2"):
        if b not in flux_by_band:
            continue
        fb = np.asarray(flux_by_band[b], dtype=np.float64)[idx_m]
        eb = np.asarray(err_by_band[b], dtype=np.float64)[idx_m]
        okb = np.asarray(ok_by_band[b], dtype=bool)[idx_m]
        good_b = base & okb & np.isfinite(fb) & np.isfinite(eb) & (fb > 0.0) & (eb > 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            mb = np.where(good_b, AB_UJY_ZP - 2.5 * np.log10(np.maximum(fb, 1e-30)), np.nan)
            emb = np.where(good_b, 1.0857362 * eb / np.maximum(fb, 1e-30), np.nan)
        sel = good_b & (emb < MAX_MAG_ERR) & np.isfinite(mb)
        n_b = int(np.sum(sel))
        if n_b < min_stars:
            continue

        tbl = LOCUS_TABLES[b]
        pred = np.empty(n_b, dtype=np.float64)
        bp_sel = bp0[sel]
        gb_sel = g_bin[sel]
        for q in range(tbl.shape[0]):
            in_q = gb_sel == q
            if np.any(in_q):
                pred[in_q] = np.interp(bp_sel[in_q], BPRP_KNOTS, tbl[q])

        res = (mb[sel] - mr[sel]) - pred
        med = float(np.median(res))
        nmad = float(1.4826 * np.median(np.abs(res - med)))
        sem = float(1.2533 * nmad / np.sqrt(n_b))
        if not np.isfinite(med) or not np.isfinite(sem):
            continue

        sig_p = SIG_PRIOR_MAG[b]
        weight = (sig_p * sig_p) / (sig_p * sig_p + sem * sem)
        raw_shift = med - float(np.polyval(U_GALB_POLY, abs_b)) if b == "u" else med
        d_mag = float(np.clip(weight * raw_shift, -max_shift_mag, max_shift_mag))
        factors[b] = float(10.0 ** (0.4 * d_mag))
        info[b] = {
            "d_mag": round(d_mag, 5),
            "raw_mag": round(raw_shift, 5),
            "sem_mag": round(sem, 5),
            "n_stars": n_b,
        }

    return factors, info
