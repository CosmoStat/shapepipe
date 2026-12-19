"""PHYSICALLY GROUNDED CHROMATIC PSF LAYER FOR JAX PIXEL PSF.

Models chromatic PSF variations across the 40-CCD MegaCam focal plane using
in-band spectral moments through CFHT MegaCam r.MP9602 and Maunakea
atmospheric refraction:

1. Physical atmospheric + MegaCam WFC optics + Maunakea DCR model in
   spectral-moment space ``(b_ln, V_DCR)``:
   - Seeing & 7-year-stable fixed-quadrature WFC optics size scaling:
       ``d(ln T)_see+opt = (p_see + dT_opt(x, y) / T_psf) * d(b_ln)``
   - Parallactic differential chromatic refraction (DCR):
       ``d(ln T)_dcr = c_dcr_size * d(V_DCR) * tan^2(z) / T_psf``
       ``(dg1, dg2)_dcr = c_dcr_ellip * d(V_DCR) * tan^2(z) / (2 * T_psf) * (-cos 2q, -sin 2q)``
   - Fixed-on-sky WFC optical chromatic ellipticity tensor:
       ``(dg1, dg2)_opt = (M1_opt(x, y), M2_opt(x, y)) / T_psf * d(b_ln)``
   where ``b_ln = -<ln(lam / lam_0)>_r`` and ``V_DCR = Var_r[R(lam; z=45 deg)]``
   come from the 28-star Pickles locus for stars or PhotoPipe BPZ ``(Z_B, T_B)``
   lookup table (``bpz_sed_table_calibrated.npz``) for galaxies.
2. Optional per-exposure Empirical-Bayes shrinkage around the physical prior,
   jointly decoupled from flux-linear Brighter-Fatter inside IRLS.
3. Optional regularized 2D pixel-space chromatic derivative ``dP/d(b_ln)``
   solved via matrix-free CG and orthogonalized against the 6 affine base modes.
4. Direct downstream helpers (``spectral_moments_from_bpz``,
   ``evaluate_chromatic_from_header``, ``apply_chromatic_psf_shift``) for
   ``psfex_interp`` / ``tile_vignets`` / ``ngmix``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from pathlib import Path
from typing import Optional

import jax.numpy as jnp
import numpy as np

from shapepipe.modules.jax_psf_package.render import (
    jax_adaptive_moments,
    orthogonalize_against_base6,
    render_lanczos_batch,
    solve_weighted_pixel_image_cg,
    stamp_lie_derivatives,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R

ARCMIN: float = 0.187 / 60.0

# CFHT / Maunakea site constants
MAUNAKEA_LAT_DEG: float = 19.825252
MAUNAKEA_PRESSURE_KPA: float = 61.5
MAUNAKEA_TEMP_K: float = 275.0
MAUNAKEA_H2O_KPA: float = 0.2

# North UNIONS PSF-star reference spectral moments in MegaCam r.MP9602
LAM_REF_NM: float = 644.20
BPZ_TABLE_LAM0_NM: float = 640.0  # bpz_sed_table_calibrated.npz zero-point (sed_moments.py)
V_DCR_REF_ARCSEC2: float = 47.86e-4  # arcsec^2 at z = 45 deg (tan^2 z = 1)
# SNR^2-weighted mean UNIONS PSF star on the 644.20 nm scale (1.84M stars, 716 exposures);
# used as JPSF_RBL / JPSF_RVD when exp_psf has no per-star colours attached.
REF_BLN_MEAN_PSF_STAR: float = 0.003412
REF_VDCR_MEAN_PSF_STAR: float = 0.004766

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
PIVOT_R_NM: float = 640.0
PIVOT_I_NM: float = 770.0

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


def spectral_moments_for_stars(
    r_i: Optional[np.ndarray] = None,
    g_r: Optional[np.ndarray] = None,
    g_i: Optional[np.ndarray] = None,
) -> dict[str, np.ndarray]:
    """Map stellar ``(g-r, r-i)`` photometry onto exact Pickles MegaCam r.MP9602
    in-band spectral moments ``(lam_eff_nm, b_ln, v_dcr_45)``.
    """
    c_ri = None if r_i is None else np.asarray(r_i, dtype=np.float64)
    c_gr = None if g_r is None else np.asarray(g_r, dtype=np.float64)
    c_gi = None if g_i is None else np.asarray(g_i, dtype=np.float64)
    if c_ri is None and c_gr is None and c_gi is None:
        raise ValueError("At least one of r_i, g_r, g_i must be provided")

    ref_arr = c_ri if c_ri is not None else (c_gr if c_gr is not None else c_gi)
    shape = ref_arr.shape
    N = ref_arr.size
    ri_f = np.full(N, np.nan) if c_ri is None else np.ravel(c_ri)
    gr_f = np.full(N, np.nan) if c_gr is None else np.ravel(c_gr)
    gi_f = np.full(N, np.nan) if c_gi is None else np.ravel(c_gi)

    gr_f = np.where(np.isfinite(gr_f), gr_f, gi_f - ri_f)
    ri_f = np.where(np.isfinite(ri_f), ri_f, gi_f - gr_f)
    gi_f = np.where(np.isfinite(gi_f), gi_f, gr_f + ri_f)

    ok_both = np.isfinite(gr_f) & np.isfinite(ri_f)
    s_val = np.full(N, np.nan, dtype=np.float64)
    s_val = np.where(ok_both, 0.5 * gr_f + ri_f, s_val)
    s_val = np.where((~np.isfinite(s_val)) & np.isfinite(ri_f), np.interp(ri_f, PICKLES_RI, _PICKLES_S), s_val)
    s_val = np.where((~np.isfinite(s_val)) & np.isfinite(gi_f), np.interp(gi_f, _PICKLES_GI, _PICKLES_S), s_val)
    s_val = np.where((~np.isfinite(s_val)) & np.isfinite(gr_f), np.interp(gr_f, PICKLES_GR, _PICKLES_S), s_val)

    valid = np.isfinite(s_val)
    s_clip = np.clip(np.where(valid, s_val, _PICKLES_S[19]), _PICKLES_S[0], _PICKLES_S[-1])
    b_ln = np.where(valid, np.interp(s_clip, _PICKLES_S, PICKLES_BLN), 0.0)
    v_dcr = np.where(valid, np.interp(s_clip, _PICKLES_S, PICKLES_VDCR), V_DCR_REF_ARCSEC2)
    lam_eff = LAM_REF_NM * np.exp(-b_ln)
    return dict(
        lam_eff_nm=lam_eff.reshape(shape),
        b_ln=b_ln.reshape(shape),
        v_dcr_45=v_dcr.reshape(shape),
    )


_BPZ_TABLE_CACHE: dict[str, dict] = {}


def _load_bpz_table(table_path: str | Path) -> dict:
    key = str(Path(table_path).resolve())
    if key not in _BPZ_TABLE_CACHE:
        with np.load(key) as z:
            _BPZ_TABLE_CACHE[key] = dict(
                z_grid=np.asarray(z["z_grid"], dtype=np.float64),
                tb_grid=np.asarray(z["tb_grid"], dtype=np.float64),
                b_ln=np.asarray(z["b_ln"], dtype=np.float64),
                v_dcr=np.asarray(z["V_dcr"], dtype=np.float64),
                lam_eff=np.asarray(z["lam_eff"], dtype=np.float64),
            )
    return _BPZ_TABLE_CACHE[key]


def spectral_moments_from_bpz(
    z_b: np.ndarray,
    t_b: np.ndarray,
    table_path: str | Path,
    *,
    lam_ref_nm: float = LAM_REF_NM,
    table_lam0_nm: float = BPZ_TABLE_LAM0_NM,
) -> dict[str, np.ndarray]:
    """Bilinear lookup of MegaCam r.MP9602 spectral moments ``(b_ln, v_dcr_45, lam_eff_nm)``
    from PhotoPipe BPZ ``(Z_B, T_B)`` using ``bpz_sed_table_calibrated.npz``.

    Converts the table's ``b_ln = -<ln(lam / 640 nm)>`` onto the ``lam_ref_nm``
    (default ``644.20 nm``) scale used throughout ``chromatic.py`` via the exact
    additive shift ``+ln(lam_ref_nm / table_lam0_nm)`` (``+0.006541``). ``V_DCR``
    is a central variance and is invariant to the reference wavelength.
    """
    tbl = _load_bpz_table(table_path)
    zb_in = np.asarray(z_b, dtype=np.float64)
    tb_in = np.asarray(t_b, dtype=np.float64)
    shape = np.broadcast_shapes(zb_in.shape, tb_in.shape)
    zb = np.ravel(np.broadcast_to(zb_in, shape))
    tb = np.ravel(np.broadcast_to(tb_in, shape))

    valid = np.isfinite(zb) & np.isfinite(tb) & (zb >= 0.0) & (tb > 0.0)
    zg = tbl["z_grid"]
    tg = tbl["tb_grid"]
    zb_c = np.clip(np.where(valid, zb, zg[0]), zg[0], zg[-1])
    tb_c = np.clip(np.where(valid, tb, tg[0]), tg[0], tg[-1])

    iz = np.clip(np.searchsorted(zg, zb_c, side="right") - 1, 0, len(zg) - 2)
    it = np.clip(np.searchsorted(tg, tb_c, side="right") - 1, 0, len(tg) - 2)
    wz = (zb_c - zg[iz]) / np.maximum(zg[iz + 1] - zg[iz], 1e-12)
    wt = (tb_c - tg[it]) / np.maximum(tg[it + 1] - tg[it], 1e-12)

    def _interp2(arr: np.ndarray) -> np.ndarray:
        return (
            (1.0 - wz) * (1.0 - wt) * arr[iz, it]
            + (1.0 - wz) * wt * arr[iz, it + 1]
            + wz * (1.0 - wt) * arr[iz + 1, it]
            + wz * wt * arr[iz + 1, it + 1]
        )

    b_shift = math.log(float(lam_ref_nm) / float(table_lam0_nm))
    b_ln = np.where(valid, _interp2(tbl["b_ln"]) + b_shift, 0.0)
    v_dcr = np.where(valid, _interp2(tbl["v_dcr"]), V_DCR_REF_ARCSEC2)
    lam_eff = np.where(valid, _interp2(tbl["lam_eff"]), lam_ref_nm)
    return dict(
        b_ln=b_ln.reshape(shape),
        v_dcr_45=v_dcr.reshape(shape),
        lam_eff_nm=lam_eff.reshape(shape),
        valid=valid.reshape(shape),
    )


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


# Calibrated 7-year-stable MegaCam r.MP9602 WFC chromatic tensor (fitted on the
# 716-exposure UNIONS MegaCam sample with the Pickles stellar locus; reserve-star
# checks of these constants on those exposures are in-sample).
MEGACAM_CALIBRATED_PHYS = PhysicalChromaticParams(
    p_see=0.9504,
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

    # "none" | "phys_prior" | "phys_eb" | "phys_pixel" | "linear_eb"
    mode: str = "none"
    phys: PhysicalChromaticParams = field(default_factory=lambda: MEGACAM_CALIBRATED_PHYS)

    fit_size_slope: bool = True
    fit_ellip_slopes: bool = True
    fit_fp_wedge: bool = False
    fit_ccd_slopes: bool = False
    fit_dcr_scale: bool = False
    fit_pixel_mode: bool = False
    fit_higher_chrom: bool = False

    prior_sigma_p_see: float = 0.25
    prior_sigma_g_slope: float = 0.025
    prior_sigma_fp_wedge: float = 0.15
    prior_sigma_ccd_g: float = 0.010
    prior_sigma_ccd_t: float = 0.15
    pixel_lap_reg: float = 5e-3
    pixel_outer_reg: float = 1e-1
    pixel_cg_maxiter: int = 25

    ref_b_ln: float = 0.0
    ref_v_dcr_45: float = V_DCR_REF_ARCSEC2
    feature_mode: str = "bln_dcr"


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


def spectral_moments_from_colours(
    r_i: Optional[np.ndarray] = None,
    g_r: Optional[np.ndarray] = None,
    g_i: Optional[np.ndarray] = None,
) -> dict[str, np.ndarray]:
    """Estimate in-band MegaCam r spectral moments from 2-colour ``(g-r, r-i)`` photometry."""
    c_gr = None if g_r is None else np.asarray(g_r, dtype=np.float64)
    c_ri = None if r_i is None else np.asarray(r_i, dtype=np.float64)
    c_gi = None if g_i is None else np.asarray(g_i, dtype=np.float64)
    if c_gr is None and c_ri is None and c_gi is None:
        raise ValueError("At least one of r_i, g_r, g_i must be provided")

    if c_gr is None and c_gi is not None and c_ri is not None:
        c_gr = c_gi - c_ri
    if c_ri is None and c_gi is not None and c_gr is not None:
        c_ri = c_gi - c_gr

    if c_gr is None and c_ri is not None:
        return spectral_moments_from_beta(-2.0 + c_ri / (2.5 * math.log10(PIVOT_I_NM / PIVOT_R_NM)))
    if c_ri is None and c_gr is not None:
        return spectral_moments_from_beta(-2.0 + c_gr / (2.5 * math.log10(PIVOT_R_NM / PIVOT_G_NM)))
    if c_gr is None and c_ri is None:
        return spectral_moments_from_powerlaw_gi(c_gi)

    n = c_ri.shape
    c_ri_f = np.ravel(c_ri)
    c_gr_f = np.ravel(c_gr)
    N = len(c_ri_f)

    d_gr = 2.5 * math.log10(PIVOT_R_NM / PIVOT_G_NM)
    d_ri = 2.5 * math.log10(PIVOT_I_NM / PIVOT_R_NM)
    beta_gr = np.where(np.isfinite(c_gr_f), -2.0 + np.clip(c_gr_f, -1.0, 3.0) / d_gr, np.nan)
    beta_ri = np.where(np.isfinite(c_ri_f), -2.0 + np.clip(c_ri_f, -1.0, 3.5) / d_ri, np.nan)
    beta_gr = np.where(np.isfinite(beta_gr), beta_gr, beta_ri)
    beta_ri = np.where(np.isfinite(beta_ri), beta_ri, beta_gr)
    both_missing = ~np.isfinite(beta_gr)
    beta_gr = np.where(both_missing, -0.5, beta_gr)
    beta_ri = np.where(both_missing, -0.5, beta_ri)

    lam = MEGACAM_R_LAM_NM
    tr = MEGACAM_R_TRANS
    r45 = maunakea_refraction_arcsec(lam, zenith_deg=45.0)
    dr = r45 - float(maunakea_refraction_arcsec(LAM_REF_NM, zenith_deg=45.0))
    ln_ratio = np.log(lam / LAM_REF_NM)
    ln_piv = np.log(lam / PIVOT_R_NM)
    blue_mask = lam <= PIVOT_R_NM

    dl = np.empty_like(lam)
    dl[0] = 0.5 * (lam[1] - lam[0])
    dl[-1] = 0.5 * (lam[-1] - lam[-2])
    dl[1:-1] = 0.5 * (lam[2:] - lam[:-2])
    base_w = lam * tr * dl

    lam_eff = np.empty(N, dtype=np.float64)
    b_ln = np.empty(N, dtype=np.float64)
    dcr_m = np.empty(N, dtype=np.float64)
    v_dcr = np.empty(N, dtype=np.float64)

    for s in range(0, N, 8192):
        e = min(N, s + 8192)
        expo = np.where(blue_mask[None, :], beta_gr[s:e, None] * ln_piv[None, :], beta_ri[s:e, None] * ln_piv[None, :])
        w = np.exp(np.clip(expo, -40.0, 40.0)) * base_w[None, :]
        w /= np.maximum(np.sum(w, axis=1, keepdims=True), 1e-30)
        lam_eff[s:e] = w @ lam
        b_ln[s:e] = -(w @ ln_ratio)
        dm = w @ dr
        dcr_m[s:e] = dm
        v_dcr[s:e] = np.sum(w * (dr[None, :] - dm[:, None]) ** 2, axis=1)

    if np.any(both_missing):
        lam_eff[both_missing] = LAM_REF_NM
        b_ln[both_missing] = 0.0
        dcr_m[both_missing] = 0.0
        v_dcr[both_missing] = V_DCR_REF_ARCSEC2

    return dict(
        lam_eff_nm=lam_eff.reshape(n),
        b_ln=b_ln.reshape(n),
        dcr_mean_45=dcr_m.reshape(n),
        v_dcr_45=v_dcr.reshape(n),
    )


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


def exposure_geometry_from_header(hdr) -> dict[str, float]:
    """Extract observing geometry from a MegaCam LDAC_IMHEAD FITS header.

    When hour angle (``HA`` / ``OBJCTHA``) is absent, sets ``dcr_u1 = dcr_u2 = 0``
    (zero directional DCR ellipticity rather than assuming a meridian angle) while
    still computing ``tan2_z`` from ``AIRMASS`` when available.
    """
    has_ha = ("HA" in hdr) or ("OBJCTHA" in hdr)
    ha_raw = hdr.get("HA", hdr.get("OBJCTHA", 0.0))
    dec_raw = hdr.get("DEC", hdr.get("DEC_DEG", 45.0))
    ra_raw = hdr.get("RA", hdr.get("RA_DEG", 0.0))
    ha_deg = parse_sexagesimal(ha_raw, is_hours=isinstance(ha_raw, str) and ":" in ha_raw)
    dec_deg = parse_sexagesimal(dec_raw, is_hours=False)
    ra_deg = parse_sexagesimal(ra_raw, is_hours=isinstance(ra_raw, str) and ":" in ra_raw)
    airmass = hdr.get("AIRMASS", None)
    g = observing_geometry(ha_deg, dec_deg, airmass=float(airmass) if airmass is not None else None)
    if not has_ha:
        g["dcr_u1"] = 0.0
        g["dcr_u2"] = 0.0
        if airmass is None:
            g["tan_z"] = 0.0
            g["tan2_z"] = 0.0
    g["ha_valid"] = bool(has_ha)
    g["ra_deg"] = float(ra_deg)
    g["dec_deg"] = float(dec_deg)
    g["ha_deg"] = float(ha_deg)
    g["exptime"] = float(hdr.get("EXPTIME", 180.0))
    g["mjd"] = float(hdr.get("MJD-OBS", 0.0))
    return g


def resolve_exposure_chromatic(
    exp,
    mean_model: np.ndarray,
    sampling: float,
    n_nat: int,
    chrom_cfg: ChromaticConfig,
    *,
    lanczos_a: int = 3,
) -> dict:
    """Resolve per-star spectral moments, observing geometry, and exposure-mean ``T_psf`` [arcsec^2]."""
    N = exp.n_stars
    if exp.b_ln is not None and exp.v_dcr_45 is not None:
        b_ln = np.asarray(exp.b_ln, dtype=np.float64)
        v_dcr = np.asarray(exp.v_dcr_45, dtype=np.float64)
        valid = (
            np.asarray(exp.chrom_valid, dtype=bool)
            if exp.chrom_valid is not None
            else (np.isfinite(b_ln) & np.isfinite(v_dcr))
        )
    elif exp.r_i is not None or exp.g_r is not None or exp.g_i is not None:
        moms = spectral_moments_for_stars(r_i=exp.r_i, g_r=exp.g_r, g_i=exp.g_i)
        b_ln = moms["b_ln"]
        v_dcr = moms["v_dcr_45"]
        valid = np.zeros(N, dtype=bool)
        for arr in (exp.r_i, exp.g_r, exp.g_i):
            if arr is not None:
                valid |= np.isfinite(arr)
        if exp.chrom_valid is not None:
            valid &= np.asarray(exp.chrom_valid, dtype=bool)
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
    T_psf = float(T_px[0]) * (0.187**2)
    return dict(
        b_ln=b_ln,
        v_dcr_45=v_dcr,
        valid=valid,
        tan2_z=float(geom.get("tan2_z", 0.0)),
        dcr_u1=float(geom.get("dcr_u1", 0.0)),
        dcr_u2=float(geom.get("dcr_u2", 0.0)),
        T_psf=max(T_psf, 0.03),
    )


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
    db = np.asarray(b_ln, dtype=np.float64) - float(b_ln_ref)
    dv = np.asarray(v_dcr_45, dtype=np.float64) - float(v_dcr_ref)
    T_safe = max(float(T_psf_arcsec2), 0.03)
    x_deg = np.zeros_like(db) if xa_arcmin is None else np.asarray(xa_arcmin, dtype=np.float64) / 60.0
    y_deg = np.zeros_like(db) if ya_arcmin is None else np.asarray(ya_arcmin, dtype=np.float64) / 60.0

    dT_opt_fp = params.dT_opt_arcsec2 + params.dT_opt_x_arcsec2 * x_deg + params.dT_opt_y_arcsec2 * y_deg
    dlnT = (params.p_see + dT_opt_fp / T_safe) * db + params.c_dcr_size * (dv * float(tan2_z) / T_safe)

    dcr_e_amp = params.c_dcr_ellip * (dv * float(tan2_z) / (2.0 * T_safe))
    M1_opt_fp = params.M1_opt_arcsec2 + params.M1_opt_x_arcsec2 * x_deg + params.M1_opt_y_arcsec2 * y_deg
    M2_opt_fp = params.M2_opt_arcsec2 + params.M2_opt_x_arcsec2 * x_deg + params.M2_opt_y_arcsec2 * y_deg
    dg1 = dcr_e_amp * float(dcr_u1) + (M1_opt_fp / T_safe) * db
    dg2 = dcr_e_amp * float(dcr_u2) + (M2_opt_fp / T_safe) * db
    return np.column_stack([dg1, dg2, dlnT])


def _weighted_ridge_huber(
    X: np.ndarray,
    y: np.ndarray,
    w0: np.ndarray,
    prior_mean: np.ndarray,
    prior_prec: np.ndarray,
    huber_k: float = 2.5,
    n_iter: int = 5,
) -> tuple[np.ndarray, np.ndarray]:
    """Huber-robust weighted MAP linear regression."""
    p = X.shape[1]
    ok = np.all(np.isfinite(X), axis=1) & np.isfinite(y) & np.isfinite(w0) & (w0 > 0)
    if ok.sum() < max(10, p + 2):
        return prior_mean.copy(), np.linalg.inv(np.diag(np.maximum(prior_prec, 1e-12)))

    Xo, yo, wo = X[ok], y[ok], w0[ok]
    P = np.diag(np.asarray(prior_prec, dtype=np.float64))
    Pmu = P @ prior_mean
    rw = np.ones_like(wo)
    beta = prior_mean.copy()
    A = P.copy()
    for _ in range(n_iter):
        wt = wo * rw
        Xw = Xo * wt[:, None]
        A = Xo.T @ Xw + P
        beta = np.linalg.solve(A, Xw.T @ yo + Pmu)
        res = yo - Xo @ beta
        sig = 1.4826 * float(np.median(np.abs(res))) + 1e-8
        rw = np.minimum(1.0, huber_k * sig / np.maximum(np.abs(res), 1e-12))
    return beta, np.linalg.inv(A)


def build_chromatic_design(
    b_ln: np.ndarray,
    xa_arcmin: np.ndarray,
    ya_arcmin: np.ndarray,
    *,
    b_ln_ref: float = 0.0,
    fit_fp_wedge: bool = False,
) -> np.ndarray:
    """Build chromatic residual design matrix ``X_c`` on top of physical prior."""
    db = np.asarray(b_ln, dtype=np.float64) - float(b_ln_ref)
    if not fit_fp_wedge:
        return db[:, None]
    x_deg = np.asarray(xa_arcmin, dtype=np.float64) / 60.0
    y_deg = np.asarray(ya_arcmin, dtype=np.float64) / 60.0
    return np.column_stack([db, db * x_deg, db * y_deg])


def fit_joint_bf_and_chromatic_3(
    residuals_3: np.ndarray,
    weights_3: np.ndarray,
    x_bf: np.ndarray,
    bf_mask: np.ndarray,
    b_ln: np.ndarray,
    v_dcr_45: np.ndarray,
    xa_arcmin: np.ndarray,
    ya_arcmin: np.ndarray,
    ccd: np.ndarray,
    tan2_z: float,
    dcr_u1: float,
    dcr_u2: float,
    T_psf_arcsec2: float,
    *,
    use_bf: bool,
    chrom_cfg: ChromaticConfig,
    chrom_valid: np.ndarray,
) -> dict:
    """Jointly estimate Brighter-Fatter and Empirical-Bayes chromatic slopes for ``(g1, g2, ln T)``."""
    N = len(residuals_3)
    phys_tr = predict_physical_chromatic_moments(
        b_ln, v_dcr_45, tan2_z, dcr_u1, dcr_u2, T_psf_arcsec2,
        xa_arcmin=xa_arcmin, ya_arcmin=ya_arcmin,
        params=chrom_cfg.phys,
        b_ln_ref=chrom_cfg.ref_b_ln,
        v_dcr_ref=chrom_cfg.ref_v_dcr_45,
    )
    phys_tr = np.where(chrom_valid[:, None], phys_tr, 0.0)

    X_c_raw = build_chromatic_design(
        b_ln, xa_arcmin, ya_arcmin,
        b_ln_ref=chrom_cfg.ref_b_ln,
        fit_fp_wedge=chrom_cfg.fit_fp_wedge,
    )
    X_c = np.where(chrom_valid[:, None], X_c_raw, 0.0)
    n_c = X_c.shape[1]

    bf_slopes = np.zeros(3, dtype=np.float64)
    chrom_delta_coef = np.zeros((3, n_c), dtype=np.float64)
    chrom_ccd_coef = {}
    fit_chrom_mode = chrom_cfg.mode in ("phys_eb", "phys_pixel", "linear_eb")

    for m_i in range(3):
        y_m = residuals_3[:, m_i] - (0.0 if chrom_cfg.mode == "linear_eb" else phys_tr[:, m_i])
        w_m = np.where(np.isfinite(weights_3[:, m_i]) & (weights_3[:, m_i] > 0), weights_3[:, m_i], 0.0)
        do_chrom_m = fit_chrom_mode and (
            (m_i < 2 and chrom_cfg.fit_ellip_slopes) or (m_i == 2 and chrom_cfg.fit_size_slope)
        )

        cols = [np.ones(N, dtype=np.float64)]
        mu = [0.0]
        prec = [1e-4]

        idx_bf = -1
        if use_bf:
            idx_bf = len(cols)
            cols.append(x_bf)
            mu.append(0.0)
            prec.append(1e-4)

        idx_c0 = -1
        if do_chrom_m:
            idx_c0 = len(cols)
            for j in range(n_c):
                cols.append(X_c[:, j])
                mu.append(0.0)
                if j == 0:
                    sig = chrom_cfg.prior_sigma_g_slope if m_i < 2 else chrom_cfg.prior_sigma_p_see
                    if chrom_cfg.mode == "linear_eb" and m_i == 2:
                        sig = max(sig, 2.0)
                else:
                    sig = chrom_cfg.prior_sigma_fp_wedge
                prec.append(1.0 / max(sig * sig, 1e-12))

        X_mat = np.column_stack(cols)
        # Exclude stars outside bf_mask from the joint regression when fitting BF
        # rather than zeroing x_bf on retained rows (which attenuates the BF slope).
        row_ok = bf_mask if use_bf else chrom_valid
        w_fit = np.where(row_ok, w_m, 0.0)
        beta, _ = _weighted_ridge_huber(
            X_mat, y_m, w_fit, np.asarray(mu, dtype=np.float64), np.asarray(prec, dtype=np.float64)
        )
        if idx_bf >= 0:
            bf_slopes[m_i] = float(beta[idx_bf])
        if idx_c0 >= 0:
            chrom_delta_coef[m_i] = beta[idx_c0 : idx_c0 + n_c]

    if fit_chrom_mode and chrom_cfg.fit_ccd_slopes:
        db = X_c[:, 0]
        for c in np.unique(ccd):
            c_int = int(c)
            sel = (ccd == c_int) & chrom_valid
            if sel.sum() < 8:
                continue
            ccd_vec = np.zeros(3, dtype=np.float64)
            for m_i in range(3):
                do_m = (m_i < 2 and chrom_cfg.fit_ellip_slopes) or (m_i == 2 and chrom_cfg.fit_size_slope)
                if not do_m:
                    continue
                pred_m = (
                    (0.0 if chrom_cfg.mode == "linear_eb" else phys_tr[sel, m_i])
                    + (x_bf[sel] * bf_slopes[m_i] if use_bf else 0.0)
                    + X_c[sel] @ chrom_delta_coef[m_i]
                )
                r_m = residuals_3[sel, m_i] - pred_m
                w_m = weights_3[sel, m_i]
                sig_c = chrom_cfg.prior_sigma_ccd_g if m_i < 2 else chrom_cfg.prior_sigma_ccd_t
                num = float(np.sum(w_m * db[sel] * r_m))
                den = float(np.sum(w_m * db[sel] * db[sel])) + 1.0 / (sig_c * sig_c)
                ccd_vec[m_i] = num / max(den, 1e-12)
            chrom_ccd_coef[c_int] = ccd_vec

    return dict(
        bf_slopes_3=bf_slopes,
        chrom_delta_coef=chrom_delta_coef,
        chrom_ccd_coef=chrom_ccd_coef,
    )


def evaluate_chromatic_3(
    b_ln: np.ndarray,
    v_dcr_45: np.ndarray,
    xa_arcmin: np.ndarray,
    ya_arcmin: np.ndarray,
    ccd: np.ndarray,
    tan2_z: float,
    dcr_u1: float,
    dcr_u2: float,
    T_psf_arcsec2: float,
    chrom_fit: dict,
    chrom_cfg: ChromaticConfig,
    chrom_valid: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Evaluate total chromatic moment shift ``(N, 3) = (dg1, dg2, dlnT)`` at any target set."""
    N = len(b_ln)
    if chrom_cfg.mode == "none":
        return np.zeros((N, 3), dtype=np.float64)

    valid = np.isfinite(b_ln) & np.isfinite(v_dcr_45)
    if chrom_valid is not None:
        valid = valid & np.asarray(chrom_valid, dtype=bool)

    if chrom_cfg.mode == "linear_eb":
        out = np.zeros((N, 3), dtype=np.float64)
    else:
        out = predict_physical_chromatic_moments(
            b_ln, v_dcr_45, tan2_z, dcr_u1, dcr_u2, T_psf_arcsec2,
            xa_arcmin=xa_arcmin, ya_arcmin=ya_arcmin,
            params=chrom_cfg.phys,
            b_ln_ref=chrom_cfg.ref_b_ln,
            v_dcr_ref=chrom_cfg.ref_v_dcr_45,
        )

    if chrom_cfg.mode in ("phys_eb", "phys_pixel", "linear_eb"):
        X_c = build_chromatic_design(
            b_ln, xa_arcmin, ya_arcmin,
            b_ln_ref=chrom_cfg.ref_b_ln,
            fit_fp_wedge=chrom_cfg.fit_fp_wedge,
        )
        out = out + X_c @ chrom_fit["chrom_delta_coef"].T
        for c_int, c_vec in chrom_fit.get("chrom_ccd_coef", {}).items():
            sel = ccd == c_int
            if np.any(sel):
                out[sel] += X_c[sel, 0:1] * c_vec[None, :]

    return np.where(valid[:, None], out, 0.0)


def evaluate_chromatic_from_header(
    hdr,
    b_ln: np.ndarray,
    v_dcr_45: np.ndarray,
    ccd: int | np.ndarray,
    pos_ccd: np.ndarray,
    *,
    chrom_valid: Optional[np.ndarray] = None,
    params: PhysicalChromaticParams = MEGACAM_CALIBRATED_PHYS,
) -> np.ndarray:
    """Evaluate chromatic moment shifts ``(N, 3) = (dg1, dg2, dlnT)`` from ``.psf`` FITS headers.

    Reads ``JPSF_CM``, ``JPSF_TZ2``, ``JPSF_DU1``, ``JPSF_DU2``, ``JPSF_TPS``,
    ``JPSF_CDT``, ``JPSF_CG1``, ``JPSF_CG2`` from HDU 1's header, converts native
    CCD pixel positions ``pos_ccd`` ``(N, 2)`` into sky-aligned focal-plane
    ``(xa_arcmin, ya_arcmin)`` (handling MegaCam top-CCD 180-deg orientation),
    and returns ``(N, 3)`` ready to contract with ``STAR_FIELD_STAMPS``.
    Returns all zeros when ``JPSF_CM`` is missing or ``'none'``.
    """
    b_ln_arr = np.asarray(b_ln, dtype=np.float64)
    v_dcr_arr = np.asarray(v_dcr_45, dtype=np.float64)
    N = len(b_ln_arr)
    mode = str(hdr.get("JPSF_CM", "none")).strip()
    if not mode or mode == "none" or N == 0:
        return np.zeros((N, 3), dtype=np.float64)

    pos = np.asarray(pos_ccd, dtype=np.float64)
    u_loc, v_loc = R.ccd_coordinates(pos)
    if np.ndim(ccd) == 0:
        c_int = int(ccd)
        sign = -1.0 if R.is_top_ccd(c_int) else 1.0
        cx, cy = R.ccd_center_fp(c_int)
        xa = (cx + sign * u_loc * R.LX) * ARCMIN
        ya = (cy + sign * v_loc * R.LY) * ARCMIN
        ccd_arr = np.full(N, c_int, dtype=np.int32)
    else:
        ccd_arr = np.asarray(ccd, dtype=np.int32)
        top = np.array([R.is_top_ccd(int(c)) for c in ccd_arr], dtype=bool)
        sign = np.where(top, -1.0, 1.0)
        centers = np.array([R.ccd_center_fp(int(c)) for c in ccd_arr], dtype=np.float64)
        xa = (centers[:, 0] + sign * u_loc * R.LX) * ARCMIN
        ya = (centers[:, 1] + sign * v_loc * R.LY) * ARCMIN

    cfg = ChromaticConfig(
        mode=mode,
        phys=params,
        fit_fp_wedge=False,
        ref_b_ln=float(hdr.get("JPSF_RBL", 0.0)),
        ref_v_dcr_45=float(hdr.get("JPSF_RVD", V_DCR_REF_ARCSEC2)),
    )
    chrom_fit = dict(
        chrom_delta_coef=np.array(
            [
                [float(hdr.get("JPSF_CG1", 0.0))],
                [float(hdr.get("JPSF_CG2", 0.0))],
                [float(hdr.get("JPSF_CDT", 0.0))],
            ],
            dtype=np.float64,
        ),
        chrom_ccd_coef={},
    )
    return evaluate_chromatic_3(
        b_ln_arr,
        v_dcr_arr,
        xa,
        ya,
        ccd_arr,
        float(hdr.get("JPSF_TZ2", 0.0)),
        float(hdr.get("JPSF_DU1", 0.0)),
        float(hdr.get("JPSF_DU2", 0.0)),
        float(hdr.get("JPSF_TPS", 0.18)),
        chrom_fit,
        cfg,
        chrom_valid=chrom_valid,
    )


def fit_chromatic_pixel_mode_cg(
    vignets_tr: np.ndarray,
    masks_tr: np.ndarray,
    s_cur_tr: np.ndarray,
    f_hat_tr: np.ndarray,
    var_tr: np.ndarray,
    offsets_tr: np.ndarray,
    db_tr: np.ndarray,
    valid_tr: np.ndarray,
    mean_model: np.ndarray,
    sampling: float,
    chrom_cfg: ChromaticConfig,
    *,
    lanczos_a: int = 3,
) -> np.ndarray:
    """Solve for a regularized 2D oversampled pixel-space chromatic derivative ``dP/d(b_ln)``
    via matrix-free CG, strictly orthogonalized against the 6 affine/centroid/flux base modes.
    """
    n_mod = mean_model.shape[-1]
    n_nat = vignets_tr.shape[-1]
    use = valid_tr & np.isfinite(db_tr) & (f_hat_tr > 100.0)
    if use.sum() < 40 or float(np.std(db_tr[use])) < 1e-4:
        return np.zeros((n_mod, n_mod), dtype=np.float64)

    yy, xx = np.mgrid[:n_nat, :n_nat]
    ap = np.hypot(xx - n_nat // 2, yy - n_nat // 2) <= 16.0

    res_u = vignets_tr[use] - f_hat_tr[use, None, None] * s_cur_tr[use]
    r2_u = np.mean((res_u * res_u) / np.maximum(var_tr[use], 1e-12), axis=(1, 2))
    idx = np.flatnonzero(use)[r2_u < np.percentile(r2_u, 92)]

    dP_dc = np.asarray(
        solve_weighted_pixel_image_cg(
            jnp.asarray(vignets_tr[idx] - f_hat_tr[idx, None, None] * s_cur_tr[idx], dtype=jnp.float64),
            jnp.asarray((masks_tr[idx] & ap[None, :, :]).astype(np.float64) / var_tr[idx], dtype=jnp.float64),
            jnp.asarray(f_hat_tr[idx] * db_tr[idx], dtype=jnp.float64),
            jnp.asarray(offsets_tr[idx], dtype=jnp.float64),
            lap_reg=float(chrom_cfg.pixel_lap_reg),
            outer_reg=float(chrom_cfg.pixel_outer_reg),
            n_mod=n_mod,
            sampling=float(sampling),
            a=int(lanczos_a),
            maxiter=int(chrom_cfg.pixel_cg_maxiter),
        ),
        dtype=np.float64,
    )
    return orthogonalize_against_base6(dP_dc, mean_model)


def apply_chromatic_psf_shift(
    stamps_fp: np.ndarray,
    offsets_fp: np.ndarray,
    b_ln: np.ndarray,
    v_dcr_45: np.ndarray,
    xa_arcmin: np.ndarray,
    ya_arcmin: np.ndarray,
    obs_geom: dict,
    T_psf_arcsec2: float,
    *,
    params: PhysicalChromaticParams = MEGACAM_CALIBRATED_PHYS,
    chrom_cfg: Optional[ChromaticConfig] = None,
    chrom_fit: Optional[dict] = None,
    ccd: Optional[np.ndarray] = None,
    chrom_valid: Optional[np.ndarray] = None,
    dP_dc_native: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Apply chromatic PSF shifts to sky-aligned focal-plane stamps."""
    N = len(stamps_fp)
    cfg = chrom_cfg if chrom_cfg is not None else ChromaticConfig(mode="phys_prior", phys=params)
    fit = chrom_fit if chrom_fit is not None else dict(
        chrom_delta_coef=np.zeros((3, 3 if cfg.fit_fp_wedge else 1), dtype=np.float64),
        chrom_ccd_coef={},
    )
    ccd_arr = np.zeros(N, dtype=np.int32) if ccd is None else np.asarray(ccd, dtype=np.int32)
    delta3 = evaluate_chromatic_3(
        b_ln, v_dcr_45, xa_arcmin, ya_arcmin, ccd_arr,
        float(obs_geom.get("tan2_z", 0.0)),
        float(obs_geom.get("dcr_u1", 0.0)),
        float(obs_geom.get("dcr_u2", 0.0)),
        float(T_psf_arcsec2),
        fit, cfg, chrom_valid=chrom_valid,
    )
    _, _, dg1, dg2, dlnT = stamp_lie_derivatives(
        jnp.asarray(stamps_fp, dtype=jnp.float64),
        jnp.asarray(offsets_fp, dtype=jnp.float64),
    )
    out = (
        np.asarray(stamps_fp, dtype=np.float64)
        + delta3[:, 0, None, None] * np.asarray(dg1)
        + delta3[:, 1, None, None] * np.asarray(dg2)
        + delta3[:, 2, None, None] * np.asarray(dlnT)
    )
    if dP_dc_native is not None:
        valid = np.isfinite(b_ln) if chrom_valid is None else (np.isfinite(b_ln) & np.asarray(chrom_valid, dtype=bool))
        db = np.where(valid, np.asarray(b_ln, dtype=np.float64) - cfg.ref_b_ln, 0.0)
        out = out + db[:, None, None] * np.asarray(dP_dc_native, dtype=np.float64)[None, :, :]
    return out
