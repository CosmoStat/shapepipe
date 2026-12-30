"""Photon-weighted in-band spectral and Maunakea DCR moments for galaxy SEDs."""

from __future__ import annotations

import math

import numpy as np

# Reference wavelengths and DCR variance on the MegaCam r / Subaru HSC g, z scales.
LAM_REF_NM: float = 644.20
LAM_REF_HSC_G_NM: float = 480.0
LAM_REF_HSC_Z_NM: float = 890.0
V_DCR_REF_ARCSEC2: float = 47.86e-4

# CFHT / Maunakea site constants.
MAUNAKEA_PRESSURE_KPA: float = 61.5
MAUNAKEA_TEMP_K: float = 275.0
MAUNAKEA_H2O_KPA: float = 0.2

# SVO / CFHT MegaCam r.MP9602 throughput (wavelength [nm], transmission).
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

    p_mmhg = pressure_kpa * 7.50061683
    t_c = temp_k - 273.15
    w_mmhg = h2o_kpa * 7.50061683

    nm1 = (64.328 + 29498.1 / (146.0 - sig2) + 255.4 / (41.0 - sig2)) * 1e-6
    nm1 *= (
        p_mmhg
        * (1.0 + (1.049 - 0.0157 * t_c) * 1e-6 * p_mmhg)
        / (720.883 * (1.0 + 0.003661 * t_c))
    )
    nm1 -= (0.0624 - 0.000680 * sig2) / (1.0 + 0.003661 * t_c) * w_mmhg * 1e-6

    r0 = nm1 * (nm1 + 2.0) / (2.0 * (nm1 * nm1 + 2.0 * nm1 + 1.0))
    r_arcsec = (
        r0
        * math.tan(math.radians(float(zenith_deg)))
        * (180.0 * 3600.0 / math.pi)
    )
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
    """Compute exact photon-weighted MegaCam r-band spectral and Maunakea DCR moments."""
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
    r_ref = float(
        maunakea_refraction_arcsec(float(lam_ref_nm), zenith_deg=45.0)
    )
    dr = r45 - r_ref
    dcr_mean = float(np.trapezoid(w_pdf * dr, grid))
    v_dcr = float(np.trapezoid(w_pdf * (dr - dcr_mean) ** 2, grid))
    return dict(
        lam_eff_nm=lam_eff,
        b_ln=b_ln,
        dcr_mean_45=dcr_mean,
        v_dcr_45=v_dcr,
    )
