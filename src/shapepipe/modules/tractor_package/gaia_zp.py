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
    "i": 0.012,
    "z": 0.012,
    "z2": 0.012,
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

# Universal quadratic polynomial in |b| [deg] for halo metallicity in u - r
# (constant term includes centering on the photo-z training spectra).
U_GALB_POLY: np.ndarray = np.array(
    (3.4158e-05, -0.004495075, 0.1273947627),
    dtype=np.float64,
)

# Expected dereddened (m_b - m_r) [mag] on the 4 x 46 (G_0, (BP - RP)_0) grid,
# centered on the frostz-v2 training spectra.
LOCUS_TABLES: dict[str, np.ndarray] = {
    "u": np.array(
    (
        (3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.92694, 3.93812, 3.95029, 3.99379, 3.94429, 4.00532, 3.96151, 3.99989, 4.03612, 4.04467, 4.05081, 4.00303, 4.02386),
        (0.79267, 0.88876, 0.95787, 1.03338, 1.13735, 1.30918, 1.43578, 1.58462, 1.75292, 1.91184, 2.10091, 2.27658, 2.45558, 2.61126, 2.78703, 2.92686, 3.08617, 3.22259, 3.34367, 3.46301, 3.55542, 3.62483, 3.70130, 3.75036, 3.79335, 3.82845, 3.87453, 3.88787, 3.90135, 3.93147, 3.93856, 3.94050, 3.94563, 3.95101, 3.95599, 3.97718, 3.97271, 3.98543, 3.98540, 3.98865, 4.02556, 4.02590, 4.03730, 4.04308, 4.04405, 4.08353),
        (0.64241, 0.88432, 0.96628, 1.03210, 1.11359, 1.24477, 1.38764, 1.53133, 1.68792, 1.86158, 2.04550, 2.22349, 2.38546, 2.57326, 2.74610, 2.87955, 3.03426, 3.17001, 3.29331, 3.41247, 3.49176, 3.58073, 3.65509, 3.71812, 3.75662, 3.80012, 3.83953, 3.86146, 3.89357, 3.89904, 3.90946, 3.92176, 3.93878, 3.94663, 3.95233, 3.95482, 3.97132, 3.96535, 3.97775, 3.98737, 3.98639, 4.00268, 4.01618, 4.04770, 4.03613, 4.07736),
        (0.61126, 0.92238, 0.97962, 1.03406, 1.09245, 1.18434, 1.31403, 1.45982, 1.60696, 1.78134, 1.94787, 2.15263, 2.32422, 2.50198, 2.66527, 2.82034, 2.98111, 3.13029, 3.24669, 3.36118, 3.45706, 3.54018, 3.60399, 3.66721, 3.71669, 3.75074, 3.78165, 3.81664, 3.83741, 3.84709, 3.85917, 3.87205, 3.88173, 3.89257, 3.90878, 3.90864, 3.90309, 3.90486, 3.90034, 3.93141, 3.93124, 3.91914, 3.95443, 3.92643, 3.95444, 3.96292),
    ),
        dtype=np.float64,
    ),
    "g": np.array(
    (
        (1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37774, 1.37989, 1.37513, 1.39053, 1.38731, 1.40142, 1.39516, 1.39355, 1.39076, 1.41925, 1.42808, 1.42101, 1.43164),
        (0.13561, 0.18384, 0.23104, 0.26915, 0.31238, 0.36314, 0.40291, 0.44857, 0.49549, 0.54208, 0.59048, 0.64168, 0.68992, 0.74434, 0.79718, 0.85423, 0.90717, 0.95536, 1.01661, 1.05959, 1.10698, 1.15038, 1.18772, 1.22567, 1.25815, 1.28841, 1.30998, 1.33059, 1.34395, 1.35788, 1.36355, 1.37015, 1.36929, 1.38115, 1.37954, 1.38618, 1.38785, 1.38947, 1.39590, 1.39200, 1.39532, 1.40513, 1.41746, 1.41961, 1.42347, 1.43125),
        (0.12433, 0.19848, 0.23619, 0.26712, 0.30551, 0.35188, 0.39457, 0.44238, 0.48819, 0.53183, 0.57936, 0.63406, 0.68115, 0.73353, 0.79161, 0.84134, 0.89571, 0.94588, 0.99842, 1.04994, 1.09357, 1.13976, 1.17850, 1.21640, 1.25239, 1.28134, 1.30215, 1.32182, 1.33614, 1.34975, 1.35606, 1.36927, 1.36932, 1.37439, 1.37625, 1.38028, 1.38505, 1.38681, 1.38653, 1.39193, 1.39746, 1.40494, 1.40495, 1.41244, 1.42171, 1.43454),
        (0.17471, 0.21534, 0.24379, 0.26953, 0.29808, 0.33805, 0.38697, 0.43166, 0.47483, 0.52408, 0.56820, 0.62037, 0.67305, 0.72371, 0.77988, 0.82963, 0.88627, 0.93858, 0.98997, 1.04145, 1.08586, 1.12897, 1.17116, 1.21084, 1.24165, 1.27041, 1.29184, 1.31287, 1.32895, 1.33974, 1.34996, 1.35951, 1.36726, 1.37159, 1.37822, 1.38134, 1.38445, 1.38605, 1.38804, 1.39318, 1.39546, 1.39851, 1.40679, 1.40978, 1.41733, 1.42920),
    ),
        dtype=np.float64,
    ),
    "i": np.array(
    (
        (-0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.75010, -0.77933, -0.81173, -0.84020, -0.88565, -0.90558, -0.93145, -0.97429, -0.99748, -1.03457, -1.06500, -1.10679, -1.10151),
        (0.04647, 0.04112, 0.02334, 0.01072, -0.00248, -0.01950, -0.03331, -0.05210, -0.06218, -0.07912, -0.09654, -0.10972, -0.12856, -0.14537, -0.16108, -0.17876, -0.19857, -0.21554, -0.23712, -0.26387, -0.28381, -0.30939, -0.34337, -0.36874, -0.40314, -0.43164, -0.46665, -0.50029, -0.53465, -0.56898, -0.60761, -0.64948, -0.68305, -0.71880, -0.75803, -0.79492, -0.82993, -0.87169, -0.90347, -0.94178, -0.97420, -1.00665, -1.03406, -1.07385, -1.09829, -1.11908),
        (0.06427, 0.02955, 0.02255, 0.00848, -0.00298, -0.01932, -0.03446, -0.05217, -0.06319, -0.08014, -0.09570, -0.10925, -0.12752, -0.14454, -0.16104, -0.17646, -0.19734, -0.21399, -0.23484, -0.25950, -0.27859, -0.31225, -0.33418, -0.36420, -0.39824, -0.42342, -0.45961, -0.49803, -0.52879, -0.56564, -0.60815, -0.64642, -0.68286, -0.71749, -0.76216, -0.79544, -0.83431, -0.86995, -0.90573, -0.94136, -0.97372, -1.00995, -1.03792, -1.06762, -1.09224, -1.12722),
        (0.03831, 0.01780, 0.00841, 0.00278, -0.00565, -0.02051, -0.03516, -0.05205, -0.06784, -0.08290, -0.09894, -0.11306, -0.12737, -0.14336, -0.16316, -0.18027, -0.19888, -0.21761, -0.23987, -0.26046, -0.28156, -0.30728, -0.33555, -0.36344, -0.39791, -0.42551, -0.46137, -0.49543, -0.53508, -0.57359, -0.60838, -0.64856, -0.68776, -0.72723, -0.76913, -0.80201, -0.83881, -0.87817, -0.91262, -0.94380, -0.97152, -1.00670, -1.04037, -1.06753, -1.09219, -1.12092),
    ),
        dtype=np.float64,
    ),
    "z": np.array(
    (
        (-1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.36939, -1.42861, -1.48470, -1.53263, -1.58589, -1.62609, -1.69021, -1.74321, -1.77969, -1.85151, -1.91624, -1.94252),
        (0.03023, -0.03332, -0.05149, -0.07005, -0.09765, -0.12171, -0.14778, -0.17534, -0.20909, -0.23709, -0.26167, -0.28860, -0.32095, -0.35119, -0.38015, -0.41723, -0.44697, -0.47639, -0.51211, -0.55880, -0.59367, -0.63502, -0.68538, -0.72698, -0.77621, -0.82891, -0.87786, -0.93830, -0.99073, -1.04880, -1.10542, -1.16460, -1.22333, -1.28372, -1.34490, -1.39874, -1.45519, -1.51746, -1.57575, -1.63363, -1.69213, -1.74593, -1.79968, -1.85907, -1.90551, -1.95216),
        (0.01117, -0.02847, -0.05339, -0.07389, -0.09601, -0.12111, -0.14927, -0.17732, -0.20497, -0.23639, -0.26453, -0.29101, -0.32212, -0.34965, -0.38130, -0.41278, -0.43971, -0.47695, -0.51404, -0.55061, -0.58905, -0.63399, -0.67475, -0.71908, -0.77260, -0.81936, -0.86656, -0.92745, -0.98435, -1.04091, -1.10664, -1.15863, -1.22189, -1.27909, -1.34069, -1.40003, -1.46114, -1.51788, -1.57157, -1.63172, -1.68774, -1.74341, -1.79207, -1.84663, -1.89844, -1.95371),
        (-0.04689, -0.05525, -0.06424, -0.07744, -0.09531, -0.12041, -0.14976, -0.18194, -0.21024, -0.23638, -0.26884, -0.29906, -0.32485, -0.35359, -0.38462, -0.41766, -0.44863, -0.48384, -0.51537, -0.55673, -0.59122, -0.63207, -0.67419, -0.72229, -0.77736, -0.81916, -0.87620, -0.92698, -0.98980, -1.04742, -1.10282, -1.16517, -1.22647, -1.28361, -1.35067, -1.40274, -1.46158, -1.51991, -1.57514, -1.62502, -1.67289, -1.73451, -1.78640, -1.83037, -1.87835, -1.92342),
    ),
        dtype=np.float64,
    ),
    "z2": np.array(
    (
        (-1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.30149, -1.32523, -1.38058, -1.42138, -1.48095, -1.51523, -1.58414, -1.61074, -1.67310, -1.74384, -1.73365),
        (0.07044, 0.01315, 0.01619, -0.00596, -0.03200, -0.05131, -0.08301, -0.10869, -0.12835, -0.15752, -0.18315, -0.21456, -0.23254, -0.26321, -0.28861, -0.32085, -0.34921, -0.38995, -0.40765, -0.46788, -0.49584, -0.53755, -0.58542, -0.61989, -0.67481, -0.73183, -0.77153, -0.81436, -0.87863, -0.93522, -0.99057, -1.05047, -1.10236, -1.15373, -1.21618, -1.27066, -1.32402, -1.38147, -1.42186, -1.48596, -1.53246, -1.59604, -1.63623, -1.69168, -1.73889, -1.77498),
        (0.06958, 0.02249, 0.00674, -0.01001, -0.03509, -0.05767, -0.07705, -0.10811, -0.13117, -0.15665, -0.18269, -0.21276, -0.23961, -0.26881, -0.29764, -0.32211, -0.35413, -0.38433, -0.41206, -0.45425, -0.48931, -0.53654, -0.57666, -0.62219, -0.66354, -0.71184, -0.76545, -0.82226, -0.87522, -0.92521, -0.99367, -1.04467, -1.10472, -1.15157, -1.21448, -1.26540, -1.31915, -1.37774, -1.43783, -1.49643, -1.55595, -1.58244, -1.64022, -1.68980, -1.73011, -1.77900),
        (0.01912, -0.00822, -0.01134, -0.02348, -0.03701, -0.06073, -0.08390, -0.11162, -0.13556, -0.16305, -0.18947, -0.21789, -0.24359, -0.26884, -0.29953, -0.32914, -0.35901, -0.39359, -0.41987, -0.46382, -0.49674, -0.53518, -0.57632, -0.62354, -0.66600, -0.71671, -0.76825, -0.82067, -0.87687, -0.93709, -0.98798, -1.05160, -1.09721, -1.16221, -1.22554, -1.27959, -1.33546, -1.38983, -1.44090, -1.48414, -1.54456, -1.58630, -1.63682, -1.68097, -1.72271, -1.76508),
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
