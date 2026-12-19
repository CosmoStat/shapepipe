"""PAIRED RESERVE-STAR EVALUATION SUITE FOR PIXEL-LEVEL PSF MODELS.

Scores any PSF model producing native CCD-frame stamps at reserve stars using
the exact ShapePipe conventions:
- Sky-coordinate HSM reduced shear (g1, g2, T = 2*sigma^2),
- Sky-coordinate ShapePipe psfex_interp._fourth_moments (M4_1, M4_2, RHO4),
- Two-point rho1 (same-CCD & cross-CCD 0.5-5'), rho2-rho5, rhoT, B/E band power
  (ell 1000-2048 & 2048-4096), per-star variance,
- 4th-moment bias, variance, rho^(4)_1, and cross-correlation with g_PSF,
- Vectorized radial profile residuals r=0..25 px and core/wing pixel reduced chi2/dof,
- Brighter-fatter residual slope d(dT/T)/d(mag),
- Exposure-jackknifed paired differences against rc.2.
"""

import galsim
import numpy as np

from shapepipe.modules.psfex_interp_package.psfex_interp import _fourth_moments
from shapepipe.modules.psfex_reg_package import psfex_reg as R

ELL_BANDS = [(1000, 2048), (2048, 4096)]
AM = np.pi / 180.0 / 60.0
_ELL_GRID = []
for _lo, _hi in ELL_BANDS:
    _g = np.arange(-_hi, _hi + 1, 180.0)
    _lx, _ly = [v.ravel() for v in np.meshgrid(_g, _g)]
    _l = np.hypot(_lx, _ly)
    _k = (_l >= _lo) & (_l < _hi) & ((_ly > 0) | ((_ly == 0) & (_lx > 0)))
    _ELL_GRID.append((_lx[_k], _ly[_k]))

RADIAL_BINS = np.array([0.0, 1.5, 3.0, 5.0, 8.0, 12.0, 16.0, 20.0, 25.5])

STAT_NAMES = [
    "rho_same",
    "rho_cross",
    "rhoT_same",
    "rhoT_cross",
    "rho2_same",
    "rho3_same",
    "rho4_same",
    "rho5_same",
    "BB1",
    "EE1",
    "BB2",
    "EE2",
    "var_e",
    "var_T",
    "mean_dT",
    "var_m4",
    "mean_m4_1",
    "mean_m4_2",
    "mean_drho4",
    "var_drho4",
    "rho4_m4_same",
    "cross_g_dm4_same",
    "chi2_core",
    "chi2_wing",
    "bf_slope_T",
]


def measure_hsm_and_m4(stamps_ccd: np.ndarray, wcs_jacs: np.ndarray, masks_ccd: np.ndarray = None):
    """Measure sky-coordinate HSM (g1, g2, T, M4_1, M4_2, RHO4, flag) on CCD-frame stamps."""
    n = len(stamps_ccd)
    out = np.full((n, 7), np.nan, dtype=np.float64)
    out[:, 6] = 1.0
    for i in range(n):
        J = wcs_jacs[i]
        w = galsim.JacobianWCS(float(J[0, 0]), float(J[0, 1]), float(J[1, 0]), float(J[1, 1]))
        img = galsim.Image(np.ascontiguousarray(stamps_ccd[i], dtype=np.float64), wcs=w)
        bad = galsim.Image(np.ascontiguousarray(~masks_ccd[i], dtype=np.int32)) if masks_ccd is not None else None
        m = galsim.hsm.FindAdaptiveMom(img, badpix=bad, strict=False, use_sky_coords=True)
        if not m.error_message:
            m4_1, m4_2, rho4 = _fourth_moments(stamps_ccd[i], m, wcs=w)
            out[i] = (
                m.observed_shape.g1,
                m.observed_shape.g2,
                2.0 * m.moments_sigma**2,
                m4_1,
                m4_2,
                rho4,
                0.0,
            )
    return out


def fp_to_ccd_stamps(stamps_fp: np.ndarray, ccd: np.ndarray) -> np.ndarray:
    """Rotate sky-aligned focal-plane stamps back to each CCD's native pixel orientation."""
    out = np.array(stamps_fp, dtype=np.float64, copy=True)
    for i, c in enumerate(ccd):
        if R.is_top_ccd(int(c)):
            out[i] = out[i, ::-1, ::-1]
    return out


def pixel_chi2_and_radial(
    star_vignets_fp: np.ndarray,
    star_masks_fp: np.ndarray,
    model_stamps_fp: np.ndarray,
    sky_std: np.ndarray,
    gain: np.ndarray,
):
    """Vectorized per-star optimal flux fit -> core/wing reduced chi2 and radial profile residuals."""
    v = np.asarray(star_vignets_fp, dtype=np.float64)
    m = np.asarray(star_masks_fp, dtype=bool)
    s0 = np.asarray(model_stamps_fp, dtype=np.float64)
    n, H, W = v.shape
    mf = m.astype(np.float64)

    denom0 = np.sum(mf * s0 * s0, axis=(1, 2))
    f0 = np.where(denom0 > 1e-12, np.sum(mf * v * s0, axis=(1, 2)) / np.maximum(denom0, 1e-12), 0.0)
    sky_v = (np.asarray(sky_std, dtype=np.float64) ** 2)[:, None, None]
    inv_g = (1.0 / np.asarray(gain, dtype=np.float64))[:, None, None]

    var0 = sky_v + np.maximum(f0[:, None, None] * s0, 0.0) * inv_g
    w0 = mf / np.maximum(var0, 1e-18)
    f_hat = np.where(
        f0 > 0.0,
        np.sum(w0 * v * s0, axis=(1, 2)) / np.maximum(np.sum(w0 * s0 * s0, axis=(1, 2)), 1e-12),
        0.0,
    )
    ok = (denom0 > 1e-12) & (f0 > 0.0) & (f_hat > 0.0)
    var = sky_v + np.maximum(f_hat[:, None, None] * s0, 0.0) * inv_g
    res = v - f_hat[:, None, None] * s0
    r2 = (res * res) / np.maximum(var, 1e-18)

    yy, xx = np.mgrid[:H, :W]
    rr = np.hypot(xx - W // 2, yy - H // 2)
    cm = (rr < 6.0)[None] & m
    wm = ((rr >= 6.0) & (rr < 18.0))[None] & m
    c_cnt = np.sum(cm, axis=(1, 2))
    w_cnt = np.sum(wm, axis=(1, 2))
    chi2_core = np.where(ok & (c_cnt > 5), np.sum(r2 * cm, axis=(1, 2)) / np.maximum(c_cnt, 1), np.nan)
    chi2_wing = np.where(ok & (w_cnt > 10), np.sum(r2 * wm, axis=(1, 2)) / np.maximum(w_cnt, 1), np.nan)

    n_rbins = len(RADIAL_BINS) - 1
    rad_diff = np.full((n, n_rbins), np.nan, dtype=np.float64)
    rad_mod = np.full((n, n_rbins), np.nan, dtype=np.float64)
    f_safe = np.where(ok, f_hat, 1.0)
    for b in range(n_rbins):
        bm = ((rr >= RADIAL_BINS[b]) & (rr < RADIAL_BINS[b + 1]))[None] & m
        bc = np.sum(bm, axis=(1, 2))
        has_b = ok & (bc > 0)
        rad_diff[:, b] = np.where(has_b, np.sum(res * bm, axis=(1, 2)) / np.maximum(bc, 1) / f_safe, np.nan)
        rad_mod[:, b] = np.where(has_b, np.sum(s0 * bm, axis=(1, 2)) / np.maximum(bc, 1), np.nan)
    return chi2_core, chi2_wing, rad_diff, rad_mod


def exposure_score_sums(
    star_hsm: np.ndarray,
    psf_hsm: np.ndarray,
    ccd: np.ndarray,
    xa: np.ndarray,
    ya: np.ndarray,
    mag: np.ndarray,
    snr: np.ndarray,
    chi2_core: np.ndarray,
    chi2_wing: np.ndarray,
):
    """Compute numerator and denominator sums for one exposure's reserve stars."""
    n = len(ccd)
    g_star = star_hsm[:, 0:2]
    g_psf = psf_hsm[:, 0:2]
    T_star = star_hsm[:, 2]
    T_psf = psf_hsm[:, 2]
    m4_star = star_hsm[:, 3:5]
    m4_psf = psf_hsm[:, 3:5]
    rho4_star = star_hsm[:, 5]
    rho4_psf = psf_hsm[:, 5]

    dg = g_star - g_psf
    dT = (T_star - T_psf) / T_psf
    dm4 = m4_star - m4_psf
    drho4 = rho4_star - rho4_psf
    g_dT = g_star * dT[:, None]

    N_list, D_list = [], []
    r = np.hypot(xa[:, None] - xa[None, :], ya[:, None] - ya[None, :])
    iu = np.triu_indices(n, 1)
    near = (r[iu] > 0.5) & (r[iu] < 5.0)
    same = (ccd[:, None] == ccd[None, :])[iu]
    ns = near & same
    nc = near & (~same)

    pe = (dg @ dg.T)[iu]
    pt = np.outer(dT, dT)[iu]
    N_list += [pe[ns].sum() * 1e6, pe[nc].sum() * 1e6, pt[ns].sum() * 1e6, pt[nc].sum() * 1e6]
    D_list += [ns.sum(), nc.sum(), ns.sum(), nc.sum()]

    p2 = 0.5 * ((g_star @ dg.T) + (dg @ g_star.T))[iu]
    p3 = (g_dT @ g_dT.T)[iu]
    p4 = 0.5 * ((dg @ g_dT.T) + (g_dT @ dg.T))[iu]
    p5 = 0.5 * ((g_star @ g_dT.T) + (g_dT @ g_star.T))[iu]
    N_list += [p2[ns].sum() * 1e6, p3[ns].sum() * 1e6, p4[ns].sum() * 1e6, p5[ns].sum() * 1e6]
    D_list += [ns.sum(), ns.sum(), ns.sum(), ns.sum()]

    A = len(np.unique(ccd)) * 6.383 * 14.373 * AM**2
    s2 = 0.5 * (dg**2).sum()
    for lx, ly in _ELL_GRID:
        ph = np.exp(-1j * AM * (np.outer(lx, xa) + np.outer(ly, ya)))
        f1, f2 = ph @ dg[:, 0], ph @ dg[:, 1]
        c2 = np.cos(2.0 * np.arctan2(ly, lx))
        s22 = np.sin(2.0 * np.arctan2(ly, lx))
        E = f1 * c2 + f2 * s22
        B = -f1 * s22 + f2 * c2
        N_list += [
            A / n**2 * np.sum(np.abs(B) ** 2 - s2) * 1e11,
            A / n**2 * np.sum(np.abs(E) ** 2 - s2) * 1e11,
        ]
        D_list += [len(lx), len(lx)]

    N_list += [0.5 * (dg**2).sum() * 1e6, (dT**2).sum() * 1e6, dT.sum() * 100.0]
    D_list += [n, n, n]

    pm4 = (dm4 @ dm4.T)[iu]
    pg_m4 = 0.5 * ((g_psf @ dm4.T) + (dm4 @ g_psf.T))[iu]
    N_list += [
        0.5 * (dm4**2).sum() * 1e4,
        dm4[:, 0].sum() * 1e3,
        dm4[:, 1].sum() * 1e3,
        drho4.sum() * 1e3,
        (drho4**2).sum() * 1e4,
        pm4[ns].sum() * 1e4,
        pg_m4[ns].sum() * 1e5,
    ]
    D_list += [n, n, n, n, n, ns.sum(), ns.sum()]

    cc_ok = np.isfinite(chi2_core)
    cw_ok = np.isfinite(chi2_wing)
    N_list += [
        np.clip(chi2_core[cc_ok], 0, 20.0).sum(),
        np.clip(chi2_wing[cw_ok], 0, 20.0).sum(),
    ]
    D_list += [cc_ok.sum(), cw_ok.sum()]

    w_bf = np.clip(snr, 5.0, 400.0) ** 2
    dm = mag - np.average(mag, weights=w_bf)
    N_list.append(float(np.sum(w_bf * dm * dT) * 100.0))
    D_list.append(float(np.sum(w_bf * dm * dm)))

    return np.asarray(N_list, dtype=np.float64), np.asarray(D_list, dtype=np.float64)


def jackknife_summary(arm_sums: dict, ref_arm: str = "rc2"):
    """Compute exposure-jackknifed values and paired differences against ``ref_arm``."""
    def _jk(N, D):
        val = N.sum(0) / np.maximum(D.sum(0), 1e-30)
        rep = (N.sum(0) - N) / np.maximum(D.sum(0) - D, 1e-30)
        return val, rep

    def _se(rep):
        n = len(rep)
        return np.sqrt((n - 1.0) / n * np.sum((rep - rep.mean(0)) ** 2, axis=0))

    J = {a: _jk(*nd) for a, nd in arm_sums.items()}
    out = {}
    for a, (val, rep) in J.items():
        err = _se(rep)
        out[a] = {s: [float(val[i]), float(err[i])] for i, s in enumerate(STAT_NAMES)}
        if a != ref_arm and ref_arm in J:
            dval = val - J[ref_arm][0]
            derr = _se(rep - J[ref_arm][1])
            out[a]["minus_" + ref_arm] = {
                s: [float(dval[i]), float(derr[i])] for i, s in enumerate(STAT_NAMES)
            }
    return out


def format_leaderboard(summary: dict, ref_arm: str = "rc2", cols=None) -> str:
    """Pretty-print paired reserve-star leaderboard."""
    if cols is None:
        cols = [
            "rho_same", "rho_cross", "BB1", "var_e", "var_T", "mean_dT",
            "var_m4", "mean_drho4", "chi2_core", "bf_slope_T",
        ]
    lines = [f"{'arm':18s}" + "".join(f"{c:>18s}" for c in cols)]
    for a, d in summary.items():
        lines.append(f"{a:18s}" + "".join(f"{d[c][0]:9.3f}±{d[c][1]:<7.3f}" for c in cols))
    lines.append(f"-- minus {ref_arm} (paired jackknife)")
    for a, d in summary.items():
        if a == ref_arm or ("minus_" + ref_arm) not in d:
            continue
        md = d["minus_" + ref_arm]
        lines.append(f"{a:18s}" + "".join(f"{md[c][0]:+9.3f}±{md[c][1]:<7.3f}" for c in cols))
    return "\n".join(lines)
