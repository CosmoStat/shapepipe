"""NARCISSUS PIXEL-TWIN ADAPTER FOR UNIFIED JAX PIXEL PSF.

Implements the ``fit_predict`` callable interface expected by
``cailmdaley/narcissus`` so our standalone zero-PSFEx ``rung2_nonaffine`` model
(with optional 12-parameter MegaCam chromatic WFC + DCR) can be verified
directly against noiseless pixel-twin ground truth at galaxy positions and
colours.
"""

from typing import Optional

import numpy as np

from shapepipe.modules.jax_psf_package.chromatic import (
    ChromaticConfig,
    spectral_moments_from_powerlaw_gi,
)
from shapepipe.modules.jax_psf_package.data import ARCMIN, ExposureData
from shapepipe.modules.jax_psf_package.rung2_nonaffine import (
    Rung2NonAffineConfig,
    fit_rung2_nonaffine_exposure,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R


def _narcissus_exp_to_exposure_data(
    sim_exp,
    target_ccd: np.ndarray,
    target_x_px: np.ndarray,
    target_y_px: np.ndarray,
    target_dx_px: np.ndarray,
    target_dy_px: np.ndarray,
    train_mask: Optional[np.ndarray] = None,
    target_gi: Optional[np.ndarray] = None,
) -> ExposureData:
    """Convert a Narcissus simulated exposure and target coordinates into ``ExposureData``."""
    stamps_tr = np.asarray(sim_exp.stamps, dtype=np.float32)
    n_tr, H, W = stamps_tr.shape
    masks_tr = (
        np.asarray(sim_exp.masks, dtype=bool)
        if getattr(sim_exp, "masks", None) is not None
        else np.ones((n_tr, H, W), dtype=bool)
    )
    ccd_tr = np.asarray(sim_exp.ccd, dtype=np.int32)
    x_tr = np.asarray(sim_exp.x_px, dtype=np.float64)
    y_tr = np.asarray(sim_exp.y_px, dtype=np.float64)
    dx_tr = np.asarray(sim_exp.dx_px, dtype=np.float64)
    dy_tr = np.asarray(sim_exp.dy_px, dtype=np.float64)
    sky_tr = np.full(n_tr, float(sim_exp.sky_sigma), dtype=np.float64)
    gain_tr = np.full(n_tr, float(sim_exp.gain), dtype=np.float64)
    snr_tr = (
        np.asarray(sim_exp.snr, dtype=np.float64)
        if getattr(sim_exp, "snr", None) is not None
        else np.full(n_tr, 100.0)
    )
    mag_tr = (
        np.asarray(sim_exp.mag, dtype=np.float64)
        if getattr(sim_exp, "mag", None) is not None
        else np.full(n_tr, 20.0)
    )
    acc_tr = np.ones(n_tr, dtype=bool) if train_mask is None else np.asarray(train_mask, dtype=bool)

    n_tgt = len(target_ccd)
    ccd_all = np.concatenate([ccd_tr, np.asarray(target_ccd, dtype=np.int32)])
    x_all = np.concatenate([x_tr, np.asarray(target_x_px, dtype=np.float64)])
    y_all = np.concatenate([y_tr, np.asarray(target_y_px, dtype=np.float64)])
    dx_all = np.concatenate([dx_tr, np.asarray(target_dx_px, dtype=np.float64)])
    dy_all = np.concatenate([dy_tr, np.asarray(target_dy_px, dtype=np.float64)])
    pos_ccd = np.column_stack([x_all, y_all])
    off_ccd = np.column_stack([dx_all, dy_all])

    vignets = np.zeros((n_tr + n_tgt, H, W), dtype=np.float32)
    masks = np.ones((n_tr + n_tgt, H, W), dtype=bool)
    vignets[:n_tr] = np.where(masks_tr, stamps_tr, 0.0)
    masks[:n_tr] = masks_tr

    top = np.array([R.is_top_ccd(int(c)) for c in ccd_all], dtype=bool)
    sign = np.where(top, -1.0, 1.0)
    off_fp = off_ccd * sign[:, None]
    for i in np.flatnonzero(top[:n_tr]):
        vignets[i] = vignets[i, ::-1, ::-1]
        masks[i] = masks[i, ::-1, ::-1]

    u_loc, v_loc = R.ccd_coordinates(pos_ccd)
    u_fp = sign * u_loc
    v_fp = sign * v_loc
    centers = np.array([R.ccd_center_fp(int(c)) for c in ccd_all], dtype=np.float64)
    fx = centers[:, 0] + u_fp * R.LX
    fy = centers[:, 1] + v_fp * R.LY

    reserve = np.zeros(n_tr + n_tgt, dtype=bool)
    reserve[n_tr:] = True

    g_i = b_ln = v_dcr_45 = chrom_valid = None
    tr_gi = getattr(sim_exp, "g_i", None)
    if tr_gi is not None or target_gi is not None:
        g_i = np.concatenate([
            np.asarray(tr_gi, dtype=np.float64) if tr_gi is not None else np.full(n_tr, np.nan),
            np.asarray(target_gi, dtype=np.float64) if target_gi is not None else np.full(n_tgt, np.nan),
        ])
        chrom_valid = np.isfinite(g_i)
        moms = spectral_moments_from_powerlaw_gi(np.where(chrom_valid, g_i, 1.1))
        b_ln = np.where(chrom_valid, moms["b_ln"], 0.0)
        v_dcr_45 = np.where(chrom_valid, moms["v_dcr_45"], 47.86e-4)

    return ExposureData(
        eid=int(getattr(sim_exp, "eid", 0)),
        vignets=vignets,
        masks=masks,
        sky_std=np.concatenate([sky_tr, np.full(n_tgt, float(sim_exp.sky_sigma))]),
        gain=np.concatenate([gain_tr, np.full(n_tgt, float(sim_exp.gain))]),
        offsets_fp=off_fp,
        offsets_ccd=off_ccd,
        pos_ccd=pos_ccd,
        u_fp=u_fp,
        v_fp=v_fp,
        fx=fx,
        fy=fy,
        xa=fx * ARCMIN,
        ya=fy * ARCMIN,
        ccd=ccd_all,
        reserve=reserve,
        acc=np.concatenate([acc_tr, np.ones(n_tgt, dtype=bool)]),
        snr=np.concatenate([snr_tr, np.full(n_tgt, 100.0)]),
        mag=np.concatenate([mag_tr, np.full(n_tgt, 23.0)]),
        flux_auto=np.full(n_tr + n_tgt, 1e4),
        ra=np.zeros(n_tr + n_tgt),
        dec=np.zeros(n_tr + n_tgt),
        wcs_jac=np.zeros((n_tr + n_tgt, 2, 2)),
        obs_geom=dict(getattr(sim_exp, "obs_geom", {}) or {}),
        g_i=g_i,
        b_ln=b_ln,
        v_dcr_45=v_dcr_45,
        chrom_valid=chrom_valid,
    )


def fit_predict(
    sim_exp,
    target_ccd,
    target_x_px,
    target_y_px,
    target_dx_px,
    target_dy_px,
    *,
    train_mask=None,
    target_gi=None,
    cfg: Optional[Rung2NonAffineConfig] = None,
) -> dict:
    """Narcissus pixel-twin ``fit_predict`` callable for standalone ``rung2_nonaffine``."""
    if cfg is None:
        chrom_mode = "phys_prior" if (target_gi is not None or getattr(sim_exp, "g_i", None) is not None) else "none"
        cfg = Rung2NonAffineConfig(
            eval_bf_at_star_flux=False,
            chromatic=ChromaticConfig(mode=chrom_mode),
        )

    exp = _narcissus_exp_to_exposure_data(
        sim_exp, target_ccd, target_x_px, target_y_px, target_dx_px, target_dy_px,
        train_mask=train_mask, target_gi=target_gi,
    )
    res = fit_rung2_nonaffine_exposure(exp, cfg)
    te = np.flatnonzero(exp.reserve)
    stamps_ccd = res["pred_native_fp"][te].copy()
    for i, c in enumerate(exp.ccd[te]):
        if R.is_top_ccd(int(c)):
            stamps_ccd[i] = stamps_ccd[i, ::-1, ::-1]
    cov = res["pred_theta_cov"]
    return dict(
        stamps=stamps_ccd,
        post_var_tgt=np.diagonal(cov, axis1=1, axis2=2),
        pred_theta_cov=cov,
        seconds=res["seconds"],
    )
