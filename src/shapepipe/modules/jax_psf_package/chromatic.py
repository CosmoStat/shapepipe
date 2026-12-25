"""PHYSICALLY GROUNDED CHROMATIC PSF LAYER FOR JAX PIXEL PSF.

Models chromatic PSF variations across the 40-CCD MegaCam focal plane using
in-band spectral moments through CFHT MegaCam r.MP9602 and Maunakea
atmospheric refraction: a physical atmospheric + MegaCam WFC optics + Maunakea DCR
model in spectral-moment space ``(b_ln, V_DCR)``:

   - Seeing & 7-year-stable fixed-quadrature WFC optics size scaling:
       ``d(ln T)_see+opt = (p_see + dT_opt(x, y) / T_psf) * d(b_ln)``
   - Parallactic differential chromatic refraction (DCR):
       ``d(ln T)_dcr = c_dcr_size * d(V_DCR) * tan^2(z) / T_psf``
       ``(dg1, dg2)_dcr = c_dcr_ellip * d(V_DCR) * tan^2(z) / (2 * T_psf) * (-cos 2q, -sin 2q)``
   - Fixed-on-sky WFC optical chromatic ellipticity tensor:
       ``(dg1, dg2)_opt = (M1_opt(x, y), M2_opt(x, y)) / T_psf * d(b_ln)``
   where ``b_ln = -<ln(lam / lam_0)>_r`` and ``V_DCR = Var_r[R(lam; z=45 deg)]``
   come from Gaia's colours for stars (``colour_term``) and from ``frostz``'s
   templates for galaxies.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Optional

import jax.numpy as jnp
import numpy as np

from shapepipe.modules.jax_psf_package.render import (
    jax_adaptive_moments,
    render_lanczos_batch,
)
from shapepipe.modules.jax_psf_package.colour_term import (
    LAM_REF_NM as LAM_REF_NM,
    MAUNAKEA_LAT_DEG as MAUNAKEA_LAT_DEG,
    MEAN_STAR_BLN_644 as REF_BLN_MEAN_PSF_STAR,  # noqa: F401
    MEAN_STAR_VDCR as REF_VDCR_MEAN_PSF_STAR,  # noqa: F401
    V_DCR_REF_ARCSEC2 as V_DCR_REF_ARCSEC2,
    exposure_geometry_from_header as exposure_geometry_from_header,
    observing_geometry as observing_geometry,
    parse_sexagesimal as parse_sexagesimal,
    predict_physical_chromatic_moments as _predict_physical_chromatic_moments,
)

ARCMIN: float = 0.187 / 60.0

# CFHT / Maunakea site constants
MAUNAKEA_PRESSURE_KPA: float = 61.5
MAUNAKEA_TEMP_K: float = 275.0
MAUNAKEA_H2O_KPA: float = 0.2

# SVO / CFHT MegaCam r.MP9602 throughput (wavelength [nm], transmission)
MEGACAM_R_LAM_NM = np.array(
    [
        553.51, 555.54, 557.56, 559.57, 561.63, 563.61, 565.61, 567.70,
        569.86, 571.94, 574.01, 576.07, 578.20, 580.25, 582.28, 584.32,
        586.40, 588.41, 590.41, 592.40, 594.45, 596.42, 598.38, 600.32,
        602.32, 604.24, 606.15, 608.11, 610.00, 611.87, 613.73, 615.64,
        617.47, 619.28, 621.09, 622.93, 624.71, 626.46, 628.21, 630.14,
        632.05, 633.97, 635.87, 637.82, 639.70, 641.58, 643.44, 645.35,
        647.20, 649.03, 650.85, 652.71, 654.51, 656.29, 658.13, 659.89,
        661.63, 663.37, 665.15, 666.85, 668.55, 670.23, 672.02, 673.82,
        675.60, 677.38, 679.20, 680.96, 682.70, 684.44, 686.22, 687.93,
        689.63, 691.32, 693.05, 694.71, 696.36, 698.05, 699.68, 701.29,
        702.89, 704.65, 706.33, 708.01, 709.68, 711.39, 713.04, 714.67,
        716.30, 717.96, 719.56, 721.15, 722.72, 724.33, 725.88, 727.42,
    ],
    dtype=np.float64,
)
MEGACAM_R_TRANS = np.array(
    [
        0.003300, 0.002738, 0.002723, 0.003251, 0.005402, 0.016706, 0.152137, 0.428175,
        0.516203, 0.511003, 0.515959, 0.524681, 0.503122, 0.501828, 0.518571, 0.521151,
        0.522946, 0.515165, 0.517717, 0.509513, 0.493245, 0.496832, 0.511831, 0.515100,
        0.515431, 0.514802, 0.508991, 0.506596, 0.503443, 0.505553, 0.508204, 0.514899,
        0.513805, 0.510567, 0.514161, 0.509479, 0.504785, 0.507682, 0.494257, 0.505950,
        0.503107, 0.507596, 0.509263, 0.512275, 0.510731, 0.507505, 0.501515, 0.499865,
        0.499250, 0.503938, 0.511925, 0.514382, 0.512462, 0.511364, 0.512137, 0.509057,
        0.504394, 0.502923, 0.506617, 0.511894, 0.515465, 0.514187, 0.510927, 0.508138,
        0.508358, 0.509264, 0.508759, 0.506249, 0.505171, 0.502527, 0.481921, 0.423924,
        0.427613, 0.473899, 0.480315, 0.484340, 0.486616, 0.495136, 0.488354, 0.487017,
        0.483200, 0.487501, 0.488770, 0.488434, 0.479464, 0.449843, 0.370803, 0.230092,
        0.103435, 0.037409, 0.014551, 0.006608, 0.003350, 0.001840, 0.001388, 0.000917,
    ],
    dtype=np.float64,
)

PIVOT_G_NM: float = 475.0
PIVOT_I_NM: float = 770.0


@dataclass(frozen=True)
class PhysicalChromaticParams:
    """UNIONS-calibrated physical atmospheric + MegaCam focal-plane chromatic optics parameters."""

    p_see: float = 0.78
    dT_opt_arcsec2: float = 0.010
    dT_opt_x_arcsec2: float = 0.0
    dT_opt_y_arcsec2: float = 0.0
    c_dcr_size: float = 1.13
    c_dcr_ellip: float = 1.00
    M1_opt_arcsec2: float = 0.0
    M1_opt_x_arcsec2: float = 0.0
    M1_opt_y_arcsec2: float = 0.0
    M2_opt_arcsec2: float = 0.0
    M2_opt_x_arcsec2: float = 0.0
    M2_opt_y_arcsec2: float = 0.0


# Calibrated 7-year-stable MegaCam r.MP9602 WFC chromatic tensor with seeing
# exponent p_see=0.84 matched to the DESI-spectra-calibrated stellar b_ln scale.
MEGACAM_CALIBRATED_PHYS = PhysicalChromaticParams(
    p_see=0.84,
    dT_opt_arcsec2=-0.00125,
    dT_opt_x_arcsec2=+0.04149,
    dT_opt_y_arcsec2=+0.03618,
    c_dcr_size=1.13,
    c_dcr_ellip=1.13,
    M1_opt_arcsec2=-0.00632,
    M1_opt_x_arcsec2=+0.01715,
    M1_opt_y_arcsec2=+0.00155,
    M2_opt_arcsec2=-0.00179,
    M2_opt_x_arcsec2=-0.00735,
    M2_opt_y_arcsec2=+0.00717,
)


@dataclass
class ChromaticConfig:
    """Configuration for chromatic modelling inside JAX pixel PSF."""

    mode: str = "none"  # "none" | "phys_prior"
    phys: PhysicalChromaticParams = field(default_factory=lambda: MEGACAM_CALIBRATED_PHYS)
    ref_b_ln: float = 0.0
    ref_v_dcr_45: float = V_DCR_REF_ARCSEC2


def maunakea_refraction_arcsec(
    lam_nm: np.ndarray | float,
    zenith_deg: float = 45.0,
    *,
    pressure_kpa: float = MAUNAKEA_PRESSURE_KPA,
    temp_k: float = MAUNAKEA_TEMP_K,
    h2o_kpa: float = MAUNAKEA_H2O_KPA,
) -> np.ndarray | float:
    """Atmospheric refraction R(lam, z) [arcsec] via Filippenko (1982) / Edlen (1953)."""
    scalar = np.ndim(lam_nm) == 0
    lam_um = np.atleast_1d(np.asarray(lam_nm, dtype=np.float64)) * 1e-3
    sig2 = 1.0 / (lam_um * lam_um)

    P = pressure_kpa * 7.50061683
    T = temp_k - 273.15
    W = h2o_kpa * 7.50061683

    nm1 = (64.328 + 29498.1 / (146.0 - sig2) + 255.4 / (41.0 - sig2)) * 1e-6
    nm1 *= P * (1.0 + (1.049 - 0.0157 * T) * 1e-6 * P) / (720.883 * (1.0 + 0.003661 * T))
    nm1 -= (0.0624 - 0.000680 * sig2) / (1.0 + 0.003661 * T) * W * 1e-6

    r0 = nm1 * (nm1 + 2.0) / (2.0 * (nm1 * nm1 + 2.0 * nm1 + 1.0))
    r_arcsec = r0 * math.tan(math.radians(float(zenith_deg))) * (180.0 * 3600.0 / math.pi)
    return float(r_arcsec[0]) if scalar else r_arcsec


def spectral_moments_from_sed(
    wave_nm: np.ndarray,
    sed_flam: np.ndarray,
    *,
    redshift: float = 0.0,
    lam_ref_nm: float = LAM_REF_NM,
    bp_lam_nm: np.ndarray = MEGACAM_R_LAM_NM,
    bp_trans: np.ndarray = MEGACAM_R_TRANS,
) -> dict[str, float]:
    """Compute exact photon-weighted MegaCam r-band spectral & Maunakea DCR moments."""
    w_obs = np.asarray(wave_nm, dtype=np.float64) * (1.0 + float(redshift))
    f_lam = np.maximum(np.asarray(sed_flam, dtype=np.float64), 0.0)
    in_band = w_obs[(w_obs > bp_lam_nm[0]) & (w_obs < bp_lam_nm[-1])]
    fine = np.linspace(bp_lam_nm[0], bp_lam_nm[-1], 256)
    grid = np.unique(np.concatenate([bp_lam_nm, in_band, fine]))
    fl = np.interp(grid, w_obs, f_lam, left=0.0, right=0.0)
    tr = np.interp(grid, bp_lam_nm, bp_trans, left=0.0, right=0.0)
    rate = grid * fl * tr
    norm = float(np.trapezoid(rate, grid))
    if norm <= 0.0:
        return dict(
            lam_eff_nm=float(lam_ref_nm),
            b_ln=0.0,
            dcr_mean_45=0.0,
            v_dcr_45=float(V_DCR_REF_ARCSEC2),
        )
    w_pdf = rate / norm
    lam_eff = float(np.trapezoid(w_pdf * grid, grid))
    b_ln = float(-np.trapezoid(w_pdf * np.log(grid / float(lam_ref_nm)), grid))
    r45 = maunakea_refraction_arcsec(grid, zenith_deg=45.0)
    r_ref = float(maunakea_refraction_arcsec(float(lam_ref_nm), zenith_deg=45.0))
    dr = r45 - r_ref
    dcr_mean = float(np.trapezoid(w_pdf * dr, grid))
    v_dcr = float(np.trapezoid(w_pdf * (dr - dcr_mean) ** 2, grid))
    return dict(lam_eff_nm=lam_eff, b_ln=b_ln, dcr_mean_45=dcr_mean, v_dcr_45=v_dcr)


def _precompute_powerlaw_lut():
    betas = np.linspace(-6.0, 12.0, 361)
    lam_g = MEGACAM_R_LAM_NM
    tr_g = MEGACAM_R_TRANS
    r45 = maunakea_refraction_arcsec(lam_g, zenith_deg=45.0)
    r_ref = float(maunakea_refraction_arcsec(LAM_REF_NM, zenith_deg=45.0))
    dr = r45 - r_ref
    ln_ratio = np.log(lam_g / LAM_REF_NM)

    lam_eff = np.empty_like(betas)
    b_ln = np.empty_like(betas)
    dcr_m = np.empty_like(betas)
    v_dcr = np.empty_like(betas)
    for i, beta in enumerate(betas):
        rate = (lam_g / 640.0) ** beta * lam_g * tr_g
        w = rate / float(np.trapezoid(rate, lam_g))
        lam_eff[i] = float(np.trapezoid(w * lam_g, lam_g))
        b_ln[i] = float(-np.trapezoid(w * ln_ratio, lam_g))
        dm = float(np.trapezoid(w * dr, lam_g))
        dcr_m[i] = dm
        v_dcr[i] = float(np.trapezoid(w * (dr - dm) ** 2, lam_g))
    return betas, lam_eff, b_ln, dcr_m, v_dcr


_PL_BETAS, _PL_LAM, _PL_BLN, _PL_DCRM, _PL_VDCR = _precompute_powerlaw_lut()


def spectral_moments_from_beta(beta: np.ndarray | float) -> dict[str, np.ndarray]:
    """Evaluate exact MegaCam r-band moments for power-law SED ``f_lam ~ lam^beta``."""
    b = np.clip(np.asarray(beta, dtype=np.float64), _PL_BETAS[0], _PL_BETAS[-1])
    return dict(
        lam_eff_nm=np.interp(b, _PL_BETAS, _PL_LAM),
        b_ln=np.interp(b, _PL_BETAS, _PL_BLN),
        dcr_mean_45=np.interp(b, _PL_BETAS, _PL_DCRM),
        v_dcr_45=np.interp(b, _PL_BETAS, _PL_VDCR),
    )


def spectral_moments_from_powerlaw_gi(gi: np.ndarray | float) -> dict[str, np.ndarray]:
    """Exact power-law SED moments from AB g-i colour (matches Narcissus pixel_sim)."""
    beta = -2.0 + np.asarray(gi, dtype=np.float64) / (2.5 * math.log10(PIVOT_I_NM / PIVOT_G_NM))
    return spectral_moments_from_beta(beta)


def resolve_exposure_chromatic(
    exp,
    mean_model: np.ndarray,
    sampling: float,
    n_nat: int,
    chrom_cfg: ChromaticConfig,
    *,
    lanczos_a: int = 3,
) -> dict:
    """Which stars have a colour (``valid``), the shift ``(N, 3) = (dg1, dg2, dlnT)`` of the
    PSF with it (zero for the others), the observing geometry and the exposure-mean
    ``T_psf`` [arcsec^2]."""
    N = exp.n_stars
    if exp.b_ln is not None and exp.v_dcr_45 is not None:
        b_ln = np.asarray(exp.b_ln, dtype=np.float64)
        v_dcr = np.asarray(exp.v_dcr_45, dtype=np.float64)
        valid = (
            np.asarray(exp.chrom_valid, dtype=bool)
            if exp.chrom_valid is not None
            else (np.isfinite(b_ln) & np.isfinite(v_dcr))
        )
    else:
        b_ln = np.full(N, chrom_cfg.ref_b_ln, dtype=np.float64)
        v_dcr = np.full(N, chrom_cfg.ref_v_dcr_45, dtype=np.float64)
        valid = np.zeros(N, dtype=bool)

    b_ln = np.where(valid, b_ln, chrom_cfg.ref_b_ln)
    v_dcr = np.where(valid, v_dcr, chrom_cfg.ref_v_dcr_45)

    geom = exp.obs_geom or {}
    mean_nat = render_lanczos_batch(
        jnp.asarray(mean_model, dtype=jnp.float64)[None],
        jnp.zeros((1, 2), dtype=jnp.float64),
        float(sampling),
        int(n_nat),
        int(lanczos_a),
    )
    _, _, T_px = jax_adaptive_moments(mean_nat)
    at = dict(
        tan2_z=float(geom.get("tan2_z", 0.0)),
        dcr_u1=float(geom.get("dcr_u1", 0.0)),
        dcr_u2=float(geom.get("dcr_u2", 0.0)),
    )
    T_psf = max(float(T_px[0]) * (0.187**2), 0.03)
    shift = predict_physical_chromatic_moments(
        b_ln, v_dcr, **at, T_psf_arcsec2=T_psf, xa_arcmin=exp.xa, ya_arcmin=exp.ya,
        params=chrom_cfg.phys, b_ln_ref=chrom_cfg.ref_b_ln, v_dcr_ref=chrom_cfg.ref_v_dcr_45,
    )
    return dict(valid=valid, shift=np.where(valid[:, None], shift, 0.0), T_psf=T_psf, **at)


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
    params: PhysicalChromaticParams = PhysicalChromaticParams(),
    b_ln_ref: float = 0.0,
    v_dcr_ref: float = V_DCR_REF_ARCSEC2,
) -> np.ndarray:
    """Predict physical chromatic PSF moment shifts ``(N, 3) = (dg1, dg2, dlnT)``."""
    return _predict_physical_chromatic_moments(
        b_ln,
        v_dcr_45,
        tan2_z,
        dcr_u1,
        dcr_u2,
        T_psf_arcsec2,
        xa_arcmin=xa_arcmin,
        ya_arcmin=ya_arcmin,
        params=params,
        b_ln_ref=b_ln_ref,
        v_dcr_ref=v_dcr_ref,
    )
