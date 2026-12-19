"""NARCISSUS PIXEL-TWIN ADAPTER FOR JAX PIXEL PSF.

Implements the exact ``fit_predict`` callable interface expected by
``cailmdaley/narcissus`` (``feat/pixel-psf-loop``) so our winning standalone
Rung 2A (``JaxPixelPSF``) and Rung 1 (``Rung1Config``) models can be verified
directly against exact noiseless pixel-twin ground truth at galaxy positions
and colours.
"""

from typing import Optional

import jax
import jax.numpy as jnp
import numpy as np

from shapepipe.modules.jax_psf_package.data import ARCMIN, ExposureData
from shapepipe.modules.jax_psf_package.gp_kernel import (
    build_geometry_arrays,
    gp_covariance,
    gp_predict_coupled_fisher,
    safe_batch_inv,
)
from shapepipe.modules.jax_psf_package.render import (
    render_lanczos_batch,
    solve_weighted_pixel_image_cg,
    stamp_lie_derivatives,
)
from shapepipe.modules.jax_psf_package.rung1_fisher import (
    STAR_FIELD_SHAPE_PARAMS,
    STAR_FIELD_SIZE_PARAMS,
    _fit_eb_gp_and_noise,
    _huber_slope,
    _schur_fisher_and_score_jax,
)
from shapepipe.modules.jax_psf_package.rung2_standalone import (
    Rung2PixelConfig,
    _build_phys7_modes_oversampled,
    _initial_mean_psf,
    _refine_centroids_warped_jax,
    render_warped_lanczos_batch,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R

jax.config.update("jax_enable_x64", True)


def _narcissus_exp_to_exposure_data(
    sim_exp,
    target_ccd: np.ndarray,
    target_x_px: np.ndarray,
    target_y_px: np.ndarray,
    target_dx_px: np.ndarray,
    target_dy_px: np.ndarray,
    train_mask: Optional[np.ndarray] = None,
) -> ExposureData:
    """Convert a Narcissus simulated exposure + target galaxy/star positions into
    a unified sky-aligned ExposureData (training stars + target placeholders).
    """
    stamps_tr = np.asarray(sim_exp.stamps, dtype=np.float32)
    n_tr, H, W = stamps_tr.shape
    masks_tr = (
        np.asarray(sim_exp.masks, dtype=bool)
        if hasattr(sim_exp, "masks") and sim_exp.masks is not None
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
        if hasattr(sim_exp, "snr") and sim_exp.snr is not None
        else np.full(n_tr, 100.0)
    )
    mag_tr = (
        np.asarray(sim_exp.mag, dtype=np.float64)
        if hasattr(sim_exp, "mag") and sim_exp.mag is not None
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

    # Rotate top-half CCDs into unified sky-aligned FP frame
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
    cfg: Optional[Rung2PixelConfig] = None,
) -> dict:
    """Narcissus pixel-twin ``fit_predict`` callable for standalone JaxPixelPSF (Rung 2A V3).

    Returns
    -------
    dict with:
      ``stamps`` : (N_tgt, H, W) float64 predicted PSF stamps in CCD frame,
      ``post_var_tgt`` : (N_tgt, 3) float64 posterior variance of (g1, g2, ln T),
      ``pred_theta_cov`` : (N_tgt, 3, 3) float64 full posterior covariance Sigma_PSF(x).
    """
    from shapepipe.modules.jax_psf_package.rung2_standalone import fit_rung2_pixel_exposure

    if cfg is None:
        cfg = Rung2PixelConfig(
            sampling=0.5,
            lanczos_a=5,
            n_outer_passes=2,
            n_centroid_iters=0,
            aperture_sigma_mult=4.5,
            use_phys_modes=True,
            n_pca_modes=0,
            use_bf_pixel=True,
            use_bf_2d_stamp=False,
            kernel="aniso_exp",
            fit_gp_hyper=True,
            fit_ccd_jumps=False,
            eval_bf_at_star_flux=False,
        )

    exp = _narcissus_exp_to_exposure_data(
        sim_exp, target_ccd, target_x_px, target_y_px, target_dx_px, target_dy_px,
        train_mask=train_mask,
    )
    res = fit_rung2_pixel_exposure(exp, cfg)
    te = np.flatnonzero(exp.reserve)
    stamps_fp = res["pred_native_fp"][te]
    # Rotate top-half CCD predictions back to CCD frame
    stamps_ccd = stamps_fp.copy()
    for i, c in enumerate(exp.ccd[te]):
        if R.is_top_ccd(int(c)):
            stamps_ccd[i] = stamps_ccd[i, ::-1, ::-1]
    cov = res["pred_theta_cov"]
    post_var = np.diagonal(cov, axis1=1, axis2=2)
    return dict(
        stamps=stamps_ccd,
        post_var_tgt=post_var,
        pred_theta_cov=cov,
        seconds=res["seconds"],
    )
