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
MAUNAKEA_LAT_DEG: float = 19.825252

# Mean North UNIONS PSF-star spectral moments on the LAM_REF_NM=644.20 nm scale
# (DESI-spectra-calibrated zero-flux PSF star mean).
MEAN_STAR_BLN_644: float = 0.001000
MEAN_STAR_VDCR: float = 47.33e-4

# The star colour table recorded in .psf headers (JPSF_SCT).
GAIA_STAR_COLOUR_TABLE: str = "gaia2d_desi"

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

# DESI DR1 stellar b_ln -> V_DCR locus evaluated on MEGACAM_R_TRANS and
# maunakea_refraction_arcsec (5,437 high-S/N DESI stars across 87 healpix coadds),
# capturing the F/G/K continuum, early-M TiO flattening, and late-M steepening on
# the same physical scale as frostz galaxy spectral moments.
STAR_BLN_VDCR_KNOTS = np.array(
    [
        -0.024, -0.018, -0.014, -0.011, -0.008, -0.006, -0.004, -0.002,
        0.000, 0.002, 0.004, 0.006, 0.008, 0.010, 0.012, 0.015, 0.018,
    ],
    dtype=np.float64,
)
STAR_BLN_VDCR = np.array(
    [
        0.004102, 0.004300, 0.004424, 0.004524, 0.004605, 0.004645, 0.004674, 0.004695,
        0.004718, 0.004747, 0.004789, 0.004835, 0.004876, 0.004910, 0.004938, 0.004978, 0.005008,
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


def _vdcr_from_bln(b_ln: np.ndarray) -> np.ndarray:
    """Map stellar ``b_ln`` directly onto ``V_DCR`` along the DESI DR1 stellar locus."""
    return np.interp(b_ln, STAR_BLN_VDCR_KNOTS, STAR_BLN_VDCR)


FAINT_STAR_MAG_VDCR = _vdcr_from_bln(FAINT_STAR_MAG_BLN)

from shapepipe.modules.jax_psf_package._galaxy_colour_tables import (
    GALAXY_MAG_BLN,
    GALAXY_MAG_BLN_HSC_G,
    GALAXY_MAG_BLN_HSC_Z,
    GALAXY_MAG_KNOTS,
    GALAXY_MAG_VDCR,
    GALAXY_UR_BLN,
    GALAXY_UR_BSOFT_R,
    GALAXY_UR_BSOFT_U,
    GALAXY_UR_COLOUR_KNOTS,
    GALAXY_UR_VDCR,
    MEAN_GALAXY_BLN_644,
    MEAN_GALAXY_BLN_HSC_G,
    MEAN_GALAXY_BLN_HSC_Z,
    MEAN_GALAXY_VDCR,
)

# Milky Way dust reddening shift of r-band spectral moments per unit SFD E(B-V)
# (Fitzpatrick 1999 R_V=3.1 with the 0.86 Schlafly & Finkbeiner 2011 factor
# across the MegaCam r transmission): dust reddens the observed spectrum,
# lowering b_ln and V_DCR relative to the dereddened galaxy moments.
MW_DUST_DBLN_PER_EBV: float = -0.01299
MW_DUST_DVDCR_PER_EBV: float = -1.15e-4

# The colour term of Subaru g. The PSF model that comes with the coadds is one for
# every object; T of an object's PSF is the model's times exp(hsc_g_dlnT). Fitted on
# 195,054 clean single Gaia DR4 stars in 743 coadds (using the coadd WCS pixel scale
# and 51x51 stamps), against the visit-aware PSF that utilities/hsc.py stacks: fit
# again when its weights of the visits change. ``b_ln_hsc_g`` is -<ln(lam / 480 nm)> of the
# photons in the band; HSC_G_BLN_REF is the mean of stars of G = 18 to 20, and
# HSC_G_OFFSET the model's error there.
LAM_REF_HSC_G_NM: float = 480.0
HSC_G_P_SEE: float = 0.500
HSC_G_DT_OPT_ARCSEC2: float = -0.0181
HSC_G_BLN_REF: float = -0.02445
HSC_G_OFFSET: float = -0.00201
MW_DUST_DBLN_HSC_G_PER_EBV: float = -0.0253

# The colour term of Subaru z. Fitted on 88,362 clean single Gaia DR4 stars
# (G = 18 to 19.5 for slopes; 127,372 stars G = 18 to 20 for offset) in 742
# coadds, using the coadd WCS pixel scale and 51x51 stamps matching ngmix.
# ``b_ln_hsc_z`` is -<ln(lam / 890 nm)> of the photons in the band;
# HSC_Z_BLN_REF is the mean of stars of G = 18 to 20, and HSC_Z_OFFSET the
# model's error there. HSC_Z_P_SEE and HSC_Z_DT_OPT_ARCSEC2 are strongly
# anti-correlated (r = -0.95) and must be used together.
LAM_REF_HSC_Z_NM: float = 890.0
HSC_Z_P_SEE: float = 0.249
HSC_Z_DT_OPT_ARCSEC2: float = 0.1119
HSC_Z_BLN_REF: float = -0.00160
HSC_Z_OFFSET: float = 0.00085
MW_DUST_DBLN_HSC_Z_PER_EBV: float = -0.00137

_HSC_COLOUR_LAW: dict[str, tuple[float, float, float, float]] = {
    "g": (HSC_G_OFFSET, HSC_G_P_SEE, HSC_G_DT_OPT_ARCSEC2, HSC_G_BLN_REF),
    "z": (HSC_Z_OFFSET, HSC_Z_P_SEE, HSC_Z_DT_OPT_ARCSEC2, HSC_Z_BLN_REF),
}


@dataclass(frozen=True)
class MegacamChromaticTensor:
    """12-parameter MegaCam WFC optical chromaticity and Maunakea DCR parameters.

    ``p_see`` and ``dT_opt_arcsec2`` are fitted to the size of 241,652 held-out single
    stars of r = 18 to 20.25 on 1,766 UNIONS exposures (errors 0.025 and 0.004 arcsec2),
    on the DESI-calibrated stellar colour scale. The seven ellipticity constants
    (``c_dcr_ellip`` and ``M{1,2}_opt*``) are calibrated jointly with chromatic seeing
    dilution and magnitude-corrected ``V_DCR(b_ln)`` on 488,316 held-out single stars
    across 2,049 exposures.
    """

    p_see: float = 0.61
    dT_opt_arcsec2: float = +0.027
    dT_opt_x_arcsec2: float = +0.04149
    dT_opt_y_arcsec2: float = +0.03618
    c_dcr_size: float = 1.13
    c_dcr_ellip: float = 1.906
    M1_opt_arcsec2: float = -0.00407
    M1_opt_x_arcsec2: float = +0.01010
    M1_opt_y_arcsec2: float = +0.00309
    M2_opt_arcsec2: float = -0.00151
    M2_opt_x_arcsec2: float = -0.00739
    M2_opt_y_arcsec2: float = +0.00230


MEGACAM_CALIBRATED = MegacamChromaticTensor()

# Subaru Hyper Suprime-Cam chromatic tensors: keep the refraction term with a
# free strength (defaulting to the 3% residual astrometric DCR fraction of the
# prime-focus ADC until per-visit star ellipticity/size tests in g and z bound
# it below the shear-bias threshold), alongside each band's calibrated seeing
# and optical chromatic size law (HSC_G_* and HSC_Z_*).
HSC_ADC_RESIDUAL_DCR_FRACTION: float = 0.03


def hsc_chromatic_tensor(
    band: str,
    *,
    dcr_size_scale: float = HSC_ADC_RESIDUAL_DCR_FRACTION,
    dcr_ellip_scale: float = HSC_ADC_RESIDUAL_DCR_FRACTION,
    m1_opt_arcsec2: float = 0.0,
    m1_opt_x_arcsec2: float = 0.0,
    m1_opt_y_arcsec2: float = 0.0,
    m2_opt_arcsec2: float = 0.0,
    m2_opt_x_arcsec2: float = 0.0,
    m2_opt_y_arcsec2: float = 0.0,
) -> MegacamChromaticTensor:
    """Build an HSC chromatic tensor with configurable ADC-residual DCR strength."""
    b = str(band).strip().lower()
    if b == "g":
        p_see, dt_opt = HSC_G_P_SEE, HSC_G_DT_OPT_ARCSEC2
    elif b == "z":
        p_see, dt_opt = HSC_Z_P_SEE, HSC_Z_DT_OPT_ARCSEC2
    else:
        raise ValueError(f"Unsupported HSC band {band!r}; expected 'g' or 'z'")
    return MegacamChromaticTensor(
        p_see=p_see,
        dT_opt_arcsec2=dt_opt,
        dT_opt_x_arcsec2=0.0,
        dT_opt_y_arcsec2=0.0,
        c_dcr_size=float(dcr_size_scale),
        c_dcr_ellip=float(dcr_ellip_scale),
        M1_opt_arcsec2=float(m1_opt_arcsec2),
        M1_opt_x_arcsec2=float(m1_opt_x_arcsec2),
        M1_opt_y_arcsec2=float(m1_opt_y_arcsec2),
        M2_opt_arcsec2=float(m2_opt_arcsec2),
        M2_opt_x_arcsec2=float(m2_opt_x_arcsec2),
        M2_opt_y_arcsec2=float(m2_opt_y_arcsec2),
    )


HSC_G_CALIBRATED = hsc_chromatic_tensor("g")
HSC_Z_CALIBRATED = hsc_chromatic_tensor("z")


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
    across magnitude so faint-star Gaia ``BP - RP`` Eddington bias is removed, and
    maps ``V_DCR`` directly from ``b_ln`` along the DESI DR1 stellar locus for both
    Gaia-matched and unmatched faint stars. Stars without a Gaia
    ``BP - RP`` match that are fainter than ``faint_mag_cut`` receive the smooth
    magnitude-dependent mean for unmatched stars.
    """
    col = np.asarray(bp_rp, dtype=np.float64)
    has_gaia = np.isfinite(col) & (col > -1.0) & (col < 5.0)
    col_b = np.clip(np.where(has_gaia, col, 1.5), GAIA_BPRP_KNOTS[0], GAIA_BPRP_KNOTS[-1])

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
    v_dcr = np.where(has_gaia, _vdcr_from_bln(b_has), MEAN_STAR_VDCR)
    valid = has_gaia.copy()

    if mr is not None:
        faint = (~has_gaia) & np.isfinite(mr) & (mr >= float(faint_mag_cut))
        if np.any(faint):
            mr_c = np.clip(np.where(faint, mr, FAINT_STAR_MAG_KNOTS[0]), FAINT_STAR_MAG_KNOTS[0], FAINT_STAR_MAG_KNOTS[-1])
            b_faint = np.interp(mr_c, FAINT_STAR_MAG_KNOTS, FAINT_STAR_MAG_BLN)
            b_ln = np.where(faint, b_faint, b_ln)
            v_dcr = np.where(faint, _vdcr_from_bln(b_faint), v_dcr)
            valid = valid | faint

    return b_ln, v_dcr, valid


def hsc_dlnT(band: str, b_ln, T_psf_arcsec2):
    """ln(T of an object's PSF in Subaru ``band`` / T of the coadd's PSF model)."""
    offset, p_see, dt_opt, b_ref = _HSC_COLOUR_LAW[band]
    slope = p_see + dt_opt / T_psf_arcsec2
    return offset + slope * (b_ln - b_ref)


def hsc_g_dlnT(b_ln_hsc_g, T_psf_arcsec2):
    """ln(T of an object's PSF in Subaru g / T of the coadd's PSF model)."""
    return hsc_dlnT("g", b_ln_hsc_g, T_psf_arcsec2)


def hsc_z_dlnT(b_ln_hsc_z, T_psf_arcsec2):
    """ln(T of an object's PSF in Subaru z / T of the coadd's PSF model)."""
    return hsc_dlnT("z", b_ln_hsc_z, T_psf_arcsec2)


def galaxy_fallback_spectral_moments(
    mag_r: Optional[np.ndarray],
    n: Optional[int] = None,
) -> dict[str, np.ndarray]:
    """Mean five-band shear-sample ``b_ln``, ``v_dcr_45`` and ``b_ln_hsc_g`` at each
    galaxy's r magnitude.

    Interpolates each moment's table linearly in ``mag_r`` with flat clamping beyond
    the end knots. Non-finite or unphysical magnitudes (such as SExtractor's ``99.0``
    sentinel), or ``mag_r is None``, receive the sample's mean.
    """
    if mag_r is None:
        if n is None:
            raise ValueError("n is required when mag_r is None")
        mag_r = np.full(int(n), np.nan)
    mr = np.asarray(mag_r, dtype=np.float64)
    ok = np.isfinite(mr) & (mr > 0.0) & (mr < 50.0)
    safe = np.where(ok, mr, GALAXY_MAG_KNOTS[0])
    return {
        name: np.where(ok, np.interp(safe, GALAXY_MAG_KNOTS, table), mean)
        for name, table, mean in (
            ("b_ln", GALAXY_MAG_BLN, MEAN_GALAXY_BLN_644),
            ("v_dcr_45", GALAXY_MAG_VDCR, MEAN_GALAXY_VDCR),
            ("b_ln_hsc_g", GALAXY_MAG_BLN_HSC_G, MEAN_GALAXY_BLN_HSC_G),
            ("b_ln_hsc_z", GALAXY_MAG_BLN_HSC_Z, MEAN_GALAXY_BLN_HSC_Z),
        )
    }


def redden_moments(moments, ebv):
    """Galaxy spectral ``moments`` as seen through the Milky Way's dust ``ebv``."""
    slopes = (
        ("b_ln", MW_DUST_DBLN_PER_EBV),
        ("v_dcr_45", MW_DUST_DVDCR_PER_EBV),
        ("b_ln_hsc_g", MW_DUST_DBLN_HSC_G_PER_EBV),
        ("b_ln_hsc_z", MW_DUST_DBLN_HSC_Z_PER_EBV),
    )
    return {
        name: np.asarray(moments[name], dtype=np.float64) + slope * ebv
        for name, slope in slopes
        if name in moments
    }


def asinh_magnitude(flux: np.ndarray, b_soft: float) -> np.ndarray:
    """Return AB asinh magnitude (luptitude) for flux in microJy."""
    f = np.asarray(flux, dtype=np.float64)
    b = float(b_soft)
    return 23.9 - (2.5 / math.log(10.0)) * (np.arcsinh(f / (2.0 * b)) + math.log(b))


def galaxy_ur_spectral_moments(
    mag_r: Optional[np.ndarray],
    flux_u: np.ndarray,
    flux_r: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Mean five-band shear-sample ``(b_ln, v_dcr_45)`` from dereddened ``(r_0, u - r)``.

    Evaluates bilinear interpolation on ``(GALAXY_MAG_KNOTS, GALAXY_UR_COLOUR_KNOTS)``
    using the difference of ``u`` and ``r`` asinh magnitudes so low-S/N and
    negative ``u`` fluxes remain finite without selection bias. Rows lacking
    valid ``mag_r`` use ``asinh_magnitude(flux_r, GALAXY_UR_BSOFT_R)``; rows
    with non-finite ``flux_u`` or ``flux_r`` fall back to
    :func:`galaxy_fallback_spectral_moments`.
    """
    fu = np.asarray(flux_u, dtype=np.float64)
    fr = np.asarray(flux_r, dtype=np.float64)
    n = len(fu)
    fb = galaxy_fallback_spectral_moments(mag_r, n=n)
    fb_b, fb_v = fb["b_ln"], fb["v_dcr_45"]

    ok_f = np.isfinite(fu) & np.isfinite(fr)
    if not np.any(ok_f):
        return fb_b, fb_v

    mu_u = asinh_magnitude(np.where(ok_f, fu, 0.0), GALAXY_UR_BSOFT_U)
    mu_r = asinh_magnitude(np.where(ok_f, fr, 0.0), GALAXY_UR_BSOFT_R)
    col = mu_u - mu_r

    if mag_r is None:
        r0 = mu_r
    else:
        mr = np.asarray(mag_r, dtype=np.float64)
        ok_m = np.isfinite(mr) & (mr > 0.0) & (mr < 50.0)
        r0 = np.where(ok_m, mr, mu_r)

    k1 = GALAXY_MAG_KNOTS
    k2 = GALAXY_UR_COLOUR_KNOTS
    n1, n2 = len(k1), len(k2)
    c1 = np.clip(r0, k1[0], k1[-1])
    c2 = np.clip(col, k2[0], k2[-1])
    i1 = np.clip(np.searchsorted(k1, c1, side="right") - 1, 0, n1 - 2)
    i2 = np.clip(np.searchsorted(k2, c2, side="right") - 1, 0, n2 - 2)
    t1 = (c1 - k1[i1]) / (k1[i1 + 1] - k1[i1])
    t2 = (c2 - k2[i2]) / (k2[i2 + 1] - k2[i2])

    b0 = (1.0 - t2) * GALAXY_UR_BLN[i1, i2] + t2 * GALAXY_UR_BLN[i1, i2 + 1]
    b1 = (1.0 - t2) * GALAXY_UR_BLN[i1 + 1, i2] + t2 * GALAXY_UR_BLN[i1 + 1, i2 + 1]
    b_ur = (1.0 - t1) * b0 + t1 * b1

    v0 = (1.0 - t2) * GALAXY_UR_VDCR[i1, i2] + t2 * GALAXY_UR_VDCR[i1, i2 + 1]
    v1 = (1.0 - t2) * GALAXY_UR_VDCR[i1 + 1, i2] + t2 * GALAXY_UR_VDCR[i1 + 1, i2 + 1]
    v_ur = (1.0 - t1) * v0 + t1 * v1

    return np.where(ok_f, b_ur, fb_b), np.where(ok_f, v_ur, fb_v)


def _read_gaia_table(
    path: Path, ra: np.ndarray, dec: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(ra, dec, bp_rp)`` from a Gaia file: the stars near ``ra``, ``dec`` from the
    survey-wide table (``.h5``), or all of a simulation's (``.npz``)."""
    names = ["ra", "dec", "bp_rp"]
    if path.suffix == ".h5":
        return stars_near(path, ra, dec, names)
    with np.load(path) as z:
        return tuple(np.asarray(z[name], dtype=np.float64) for name in names)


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
    if not gaia_cat:
        return out
    base = Path(gaia_cat)
    if not base.exists():
        raise FileNotFoundError(f"Gaia colour catalogue not found: {base}")
    if n == 0:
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

    gra, gdec, gbprp = _read_gaia_table(base, ra_q[ok_q], dec_q[ok_q])
    sel = np.isfinite(gra) & np.isfinite(gdec) & np.isfinite(gbprp) & (gdec >= dec_lo) & (gdec <= dec_hi)
    g_xyz, g_col = _unit_xyz(gra[sel], gdec[sel]), gbprp[sel]
    in_cap = (g_xyz @ center) >= cos_cut
    g_xyz, g_col = g_xyz[in_cap], g_col[in_cap]

    if not len(g_xyz):
        msg = (
            f"Gaia colour catalogue {str(gaia_cat)!r} has no rows inside the "
            f"{'CCD' if w_log else 'exposure'} footprint "
            f"(dec [{dec_lo:.3f}, {dec_hi:.3f}] deg)."
        )
        if w_log is None:
            raise ValueError(msg)
        w_log.warning(msg)
        return out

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


def parse_sexagesimal(val: str | float, is_hours: bool = False) -> float:
    """Parse FITS sexagesimal string or float into degrees."""
    if isinstance(val, (int, float, np.floating)):
        return float(val) * (15.0 if is_hours else 1.0)
    s = str(val).strip().strip("'\"")
    if ":" not in s:
        return float(s) * (15.0 if is_hours else 1.0)
    sign = -1.0 if s.startswith("-") else 1.0
    parts = [float(p) for p in s.lstrip("+-").split(":")]
    deg = parts[0] + (parts[1] / 60.0 if len(parts) > 1 else 0.0) + (parts[2] / 3600.0 if len(parts) > 2 else 0.0)
    return sign * deg * (15.0 if is_hours else 1.0)


def observing_geometry(
    ha_deg: float,
    dec_deg: float,
    *,
    airmass: Optional[float] = None,
    lat_deg: float = MAUNAKEA_LAT_DEG,
) -> dict[str, float]:
    """Compute zenith angle, tan(z), parallactic angle q, and FP/sky DCR spin-2 unit vector."""
    ha = math.radians(float(ha_deg))
    dec = math.radians(float(dec_deg))
    lat = math.radians(float(lat_deg))
    cos_z = max(1e-4, min(1.0, math.sin(lat) * math.sin(dec) + math.cos(lat) * math.cos(dec) * math.cos(ha)))
    z_rad = math.acos(cos_z)
    if airmass is not None and np.isfinite(airmass) and airmass >= 1.0:
        tan_z = math.sqrt(max(float(airmass) ** 2 - 1.0, 0.0))
        z_deg = math.degrees(math.atan(tan_z))
    else:
        tan_z = math.tan(z_rad)
        z_deg = math.degrees(z_rad)
        airmass = 1.0 / cos_z

    num = math.sin(ha) * math.cos(lat)
    den = math.sin(lat) * math.cos(dec) - math.cos(lat) * math.sin(dec) * math.cos(ha)
    q_rad = math.atan2(num, den)
    return dict(
        airmass=float(airmass),
        zenith_deg=float(z_deg),
        tan_z=float(tan_z),
        tan2_z=float(tan_z * tan_z),
        parang_rad=float(q_rad),
        parang_deg=float(math.degrees(q_rad)),
        dcr_u1=float(-math.cos(2.0 * q_rad)),
        dcr_u2=float(-math.sin(2.0 * q_rad)),
    )


def exposure_geometry_from_header(hdr, *, lat_deg: float = MAUNAKEA_LAT_DEG) -> dict[str, float]:
    """Extract observing geometry from a MegaCam FITS header.

    When hour angle (``HA`` / ``OBJCTHA``) is absent, sets ``dcr_u1 = dcr_u2 = 0``
    (zero directional DCR ellipticity rather than assuming a meridian angle) while
    still computing ``tan2_z`` from ``AIRMASS`` when available.
    """
    ha_raw = hdr.get("HA", hdr.get("OBJCTHA", None))
    has_ha = ha_raw is not None and (not isinstance(ha_raw, str) or bool(ha_raw.strip()))
    ha_deg = 0.0
    if has_ha:
        try:
            ha_deg = parse_sexagesimal(ha_raw, is_hours=isinstance(ha_raw, str) and ":" in ha_raw)
            if not math.isfinite(ha_deg):
                has_ha = False
                ha_deg = 0.0
        except (TypeError, ValueError):
            has_ha = False
            ha_deg = 0.0

    dec_raw = hdr.get("DEC", hdr.get("DEC_DEG", 45.0))
    ra_raw = hdr.get("RA", hdr.get("RA_DEG", 0.0))
    try:
        dec_deg = parse_sexagesimal(dec_raw, is_hours=False)
        if not math.isfinite(dec_deg):
            dec_deg = 45.0
    except (TypeError, ValueError):
        dec_deg = 45.0
    try:
        ra_deg = parse_sexagesimal(ra_raw, is_hours=isinstance(ra_raw, str) and ":" in ra_raw)
        if not math.isfinite(ra_deg):
            ra_deg = 0.0
    except (TypeError, ValueError):
        ra_deg = 0.0

    airmass_raw = hdr.get("AIRMASS", None)
    airmass_val: Optional[float] = None
    if airmass_raw is not None and (not isinstance(airmass_raw, str) or bool(airmass_raw.strip())):
        try:
            am_f = float(airmass_raw)
            if math.isfinite(am_f) and am_f >= 1.0:
                airmass_val = am_f
        except (TypeError, ValueError):
            airmass_val = None

    g = observing_geometry(ha_deg, dec_deg, airmass=airmass_val, lat_deg=lat_deg)
    if not has_ha:
        g["dcr_u1"] = 0.0
        g["dcr_u2"] = 0.0
        if airmass_val is None:
            g["tan_z"] = 0.0
            g["tan2_z"] = 0.0
    g["ha_valid"] = bool(has_ha)
    g["ra_deg"] = float(ra_deg)
    g["dec_deg"] = float(dec_deg)
    g["ha_deg"] = float(ha_deg)
    g["exptime"] = float(hdr.get("EXPTIME", 180.0))
    g["mjd"] = float(hdr.get("MJD-OBS", 0.0))
    return g


def predict_physical_chromatic_moments(
    b_ln: np.ndarray,
    v_dcr_45: np.ndarray,
    tan2_z: float,
    dcr_u1: float,
    dcr_u2: float,
    T_psf_arcsec2: float,
    *,
    xa_arcmin: Optional[np.ndarray] = None,
    ya_arcmin: Optional[np.ndarray] = None,
    params: MegacamChromaticTensor = MEGACAM_CALIBRATED,
    b_ln_ref: float = 0.0,
    v_dcr_ref: float = V_DCR_REF_ARCSEC2,
    g_psf: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Predict physical chromatic PSF moment shifts ``(N, 3) = (dg1, dg2, dlnT)``.

    Combines seeing and optical chromatic size scaling, parallactic differential
    chromatic refraction (DCR), the MegaCam WFC chromatic ellipticity tensor, and
    dilution of the achromatic PSF ellipticity ``g_psf`` (shape ``(2,)`` or ``(N, 2)``),
    when it is supplied, by the round broadening: ``-(p_see + dT_opt / T) * g_psf * d(b_ln)``.
    """
    db = np.asarray(b_ln, dtype=np.float64) - float(b_ln_ref)
    dv = np.asarray(v_dcr_45, dtype=np.float64) - float(v_dcr_ref)
    T_safe = max(float(T_psf_arcsec2), 0.03)
    x_deg = np.zeros_like(db) if xa_arcmin is None else np.asarray(xa_arcmin, dtype=np.float64) / 60.0
    y_deg = np.zeros_like(db) if ya_arcmin is None else np.asarray(ya_arcmin, dtype=np.float64) / 60.0

    dT_opt_fp = params.dT_opt_arcsec2 + params.dT_opt_x_arcsec2 * x_deg + params.dT_opt_y_arcsec2 * y_deg
    broadening = (params.p_see + dT_opt_fp / T_safe) * db
    dlnT = broadening + params.c_dcr_size * (dv * float(tan2_z) / T_safe)

    dcr_e_amp = params.c_dcr_ellip * (dv * float(tan2_z) / (2.0 * T_safe))
    M1_opt_fp = params.M1_opt_arcsec2 + params.M1_opt_x_arcsec2 * x_deg + params.M1_opt_y_arcsec2 * y_deg
    M2_opt_fp = params.M2_opt_arcsec2 + params.M2_opt_x_arcsec2 * x_deg + params.M2_opt_y_arcsec2 * y_deg
    dg1 = dcr_e_amp * float(dcr_u1) + (M1_opt_fp / T_safe) * db
    dg2 = dcr_e_amp * float(dcr_u2) + (M2_opt_fp / T_safe) * db
    if g_psf is not None:
        g_arr = np.asarray(g_psf, dtype=np.float64)
        dg1 = dg1 - broadening * g_arr[..., 0]
        dg2 = dg2 - broadening * g_arr[..., 1]
    return np.column_stack([dg1, dg2, dlnT])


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
    g_psf = (
        np.array([float(hdr["JPSF_G1"]), float(hdr["JPSF_G2"])], dtype=np.float64)
        if ("JPSF_G1" in hdr and "JPSF_G2" in hdr)
        else None
    )

    out = predict_physical_chromatic_moments(
        np.where(valid, b, ref_b),
        np.where(valid, v, ref_v),
        tan2_z,
        dcr_u1,
        dcr_u2,
        T_safe,
        xa_arcmin=xa_arcmin,
        ya_arcmin=ya_arcmin,
        params=params,
        b_ln_ref=ref_b,
        v_dcr_ref=ref_v,
        g_psf=g_psf,
    )
    return np.where(valid[:, None], out, 0.0)
