"""SHAPEPIPE PIPELINE INTEGRATION FOR JAX PIXEL PSF (RUNG 3).

Drop-in replacement for ``psfex_reg_package.star_field`` selected via
``psfex_reg_prior: jax_pixel`` or ``jax_pixel_full`` in ShapePipe's workflow
config.

Computes exact per-star Schur-complement pixel Fisher sufficient statistics
once across all stars (train + reserve) on DATASEC-cleaned MegaCam vignets at
the fixed SExtractor ``XWIN_IMAGE`` origin, fits the 40-CCD wind-anisotropic
exponential GP with joint Empirical-Bayes noise calibration ``(c_noise, floor)``
and Huber IRLS, and writes standard ``STAR_FIELD`` ``(2, M, 19, 9)`` and
``STAR_FIELD_STAMPS`` ``(M, n_mod, n_mod)`` HDUs into each CCD's ``.psf`` file:
- Index 0 (``held_out=False``): trained on all stars, with brighter-fatter
  extrapolated to faint galaxy magnitudes (``mag = 23``) for ``tile_vignets`` /
  ``ngmix``.
- Index 1 (``held_out=True``): trained on training stars only, evaluated at
  median star magnitude (``mag = 20``) for held-out reserve-star validation.

Downstream ``psfex_interp``, ``tile_vignets``, ``ngmix_jax``, and scorecard
consume the output transparently without any format changes.
"""

from pathlib import Path
import os
import time
from typing import Dict, Optional

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
if (
    os.environ.get("SP_NGMIX_SERVER")
    or (not os.environ.get("CUDA_VISIBLE_DEVICES") and not os.path.exists("/dev/nvidia0"))
):
    os.environ.setdefault("JAX_PLATFORMS", "cpu")
    os.environ.setdefault(
        "XLA_FLAGS",
        "--xla_cpu_multi_thread_eigen=true intra_op_parallelism_threads=2",
    )

import jax
import jax.numpy as jnp
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

from shapepipe.modules.jax_psf_package.chromatic import (
    MEGACAM_CALIBRATED_PHYS,
    ChromaticConfig,
    PhysicalChromaticParams,
    evaluate_chromatic_3,
    fit_joint_bf_and_chromatic_3,
)
from shapepipe.modules.jax_psf_package.data import (
    ARCMIN,
    ExposureData,
    _parse_datasec,
    _robust_sky_std,
    _vignet_valid_mask,
    attach_star_colours,
)
from shapepipe.modules.jax_psf_package.gp_kernel import (
    build_geometry_arrays,
    gp_covariance,
    gp_predict_and_loo,
    gp_predict_coupled_fisher,
    safe_batch_inv,
)
from shapepipe.modules.jax_psf_package.render import (
    model_basis_derivatives,
    render_lanczos_batch,
    stamp_lie_derivatives,
)
from shapepipe.modules.jax_psf_package.rung1_fisher import (
    Rung1Config,
    STAR_FIELD_SHAPE_PARAMS,
    STAR_FIELD_SIZE_PARAMS,
    _build_physical_higher_modes,
    _fit_eb_gp_and_noise,
    _huber_slope,
    _load_external_pca_modes,
    _refine_centroids_and_flux_jax,
    _resolve_exposure_chromatic,
    _schur_fisher_and_score_jax,
)
from shapepipe.modules.psfex_interp_package.psfex_interp import (
    on_ccd_grid,
    sextractor_vignet_offsets,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R
from shapepipe.modules.psfex_reg_package import star_field as sf

jax.config.update("jax_enable_x64", True)


def _read_star_fits_fast(path: str):
    """Read star FITS catalogue directly from disk without WCS Jacobian overhead."""
    with fits.open(path) as hdul:
        imhead_cards = hdul["LDAC_IMHEAD"].data[0][0]
        hdr = fits.Header.fromstring("\n".join(imhead_cards), sep="\n")
        gain = float(hdr.get("GAIN", 1.585))
        datasec = _parse_datasec(hdr)
        d = hdul["LDAC_OBJECTS"].data
        if len(d) == 0:
            return None
        vig = np.array(d["VIGNET"], dtype=np.float32)
        pos = np.column_stack([d["XWIN_IMAGE"], d["YWIN_IMAGE"]]).astype(np.float64)
        bary = np.column_stack([d["X_IMAGE"], d["Y_IMAGE"]]).astype(np.float64)
        off = sextractor_vignet_offsets(pos, bary)
        snr = np.asarray(d["SNR_WIN"], dtype=np.float64)
        mag = np.asarray(d["MAG_AUTO"], dtype=np.float64) if "MAG_AUTO" in d.names else np.full(len(d), 20.0)
        flux = np.asarray(d["FLUX_AUTO"], dtype=np.float64) if "FLUX_AUTO" in d.names else np.full(len(d), 1e4)
        ra = np.asarray(d["XWIN_WORLD"], dtype=np.float64) if "XWIN_WORLD" in d.names else np.zeros(len(d), dtype=np.float64)
        dec = np.asarray(d["YWIN_WORLD"], dtype=np.float64) if "YWIN_WORLD" in d.names else np.zeros(len(d), dtype=np.float64)
        from shapepipe.modules.jax_psf_package.chromatic import exposure_geometry_from_header
        obs_geom = exposure_geometry_from_header(hdr)
    return dict(
        vig=vig, pos=pos, bary=bary, off=off, snr=snr, mag=mag, flux=flux,
        ra=ra, dec=dec, gain=gain, datasec=datasec, obs_geom=obs_geom,
    )


def _build_exposure_from_ccds(ccds: Dict[int, dict], train_only: bool = False) -> ExposureData:
    """Assemble sky-aligned ExposureData from psfex_reg's per-CCD dict.

    When ``train_only=True``, the reserve star catalogue is never opened or
    read, guaranteeing strict zero star overlap between disjoint star-split
    halves ``A`` and ``B``.
    """
    ccd_info = {}
    obs_geom = {}
    rows = []
    for c in sorted(ccds):
        item = ccds[c]
        L_loc = np.asarray(item["modes"], dtype=np.float64)
        L_glob = R.local_to_global(L_loc, c)
        ccd_info[c] = dict(
            L_loc=L_loc,
            L_glob=L_glob,
            sampling=float(item["sampling"]),
        )
        tr = _read_star_fits_fast(item["train"])
        te = (
            None
            if train_only
            else (
                _read_star_fits_fast(item["reserve"])
                if item.get("reserve") and os.path.exists(item["reserve"])
                else None
            )
        )
        if tr is None:
            continue
        if not obs_geom and tr.get("obs_geom"):
            obs_geom = tr["obs_geom"]
        tr_valid = _vignet_valid_mask(tr["vig"], tr["bary"], tr["datasec"])
        ccd_sky = _robust_sky_std(tr["vig"], tr_valid)
        acc_xy = np.asarray(item["accepted"], dtype=np.float64) if item.get("accepted") is not None else None

        top = R.is_top_ccd(c)
        sign = -1.0 if top else 1.0
        cx, cy = R.ccd_center_fp(c)

        for is_res, cat in ((False, tr), (True, te)):
            if cat is None:
                continue
            n = len(cat["pos"])
            valid = _vignet_valid_mask(cat["vig"], cat["bary"], cat["datasec"])
            vig = np.where(valid, cat["vig"], 0.0).astype(np.float32)
            off_ccd = cat["off"]
            if top:
                vig = vig[:, ::-1, ::-1].copy()
                valid = valid[:, ::-1, ::-1].copy()
                off_fp = -off_ccd
            else:
                off_fp = off_ccd.copy()

            u_loc, v_loc = R.ccd_coordinates(cat["pos"])
            u_fp = sign * u_loc
            v_fp = sign * v_loc
            fx = cx + u_fp * R.LX
            fy = cy + v_fp * R.LY

            if is_res or acc_xy is None or len(acc_xy) == 0:
                acc = np.ones(n, dtype=bool)
            else:
                d_acc, _ = cKDTree(acc_xy).query(cat["pos"])
                acc = d_acc < 0.5

            rows.append(dict(
                vignets=vig, masks=valid,
                sky_std=np.full(n, ccd_sky, dtype=np.float64),
                gain=np.full(n, cat["gain"], dtype=np.float64),
                offsets_fp=off_fp, offsets_ccd=off_ccd, pos_ccd=cat["pos"],
                u_fp=u_fp, v_fp=v_fp, fx=fx, fy=fy,
                xa=fx * ARCMIN, ya=fy * ARCMIN,
                ccd=np.full(n, c, dtype=np.int32),
                reserve=np.full(n, is_res, dtype=bool),
                acc=acc, snr=cat["snr"], mag=cat["mag"], flux_auto=cat["flux"],
                ra=cat["ra"],
                dec=cat["dec"],
                wcs_jac=np.zeros((n, 2, 2), dtype=np.float64),
            ))

    if not rows:
        raise RuntimeError("No valid stars found across exposure CCDs")
    cat_all = {k: np.concatenate([r[k] for r in rows], axis=0) for k in rows[0]}
    return ExposureData(eid=0, ccd_info=ccd_info, obs_geom=obs_geom, **cat_all)


def default_pipeline_config(
    full_modes: bool = False,
    external_pca_npz: str = "",
    chromatic_mode: str = "none",
    chromatic_params: Optional[PhysicalChromaticParams] = None,
) -> Rung1Config:
    """Return the validated winning Rung 1 V3 configuration for ShapePipe production."""
    chrom_cfg = ChromaticConfig(
        mode=chromatic_mode,
        phys=chromatic_params if chromatic_params is not None else MEGACAM_CALIBRATED_PHYS,
        fit_size_slope=True,
        fit_ellip_slopes=True,
        fit_fp_wedge=False,
        prior_sigma_p_see=0.15,
        prior_sigma_g_slope=0.008,
    )
    return Rung1Config(
        gain_scale=1.0,
        c_sys=0.0,
        n_centroid_iters=0,
        marginalize_centroid=True,
        aperture_radius=10.0,
        aperture_sigma_mult=4.5,
        fit_mean_pixel_resid=False,
        use_phys_higher_modes=bool(full_modes),
        n_pca_modes=0,
        external_pca_npz=external_pca_npz if full_modes else "",
        n_ext_pca=4 if (full_modes and external_pca_npz) else 0,
        use_brighter_fatter=bool(full_modes),
        kernel="aniso_exp",
        fit_gp_hyper=True,
        fit_gp_noise=True,
        gp_eb_mode="atm_and_noise",
        coupled_fisher=True,
        n_irls=2,
        huber_z=3.5,
        chromatic=chrom_cfg,
    )


def jax_pixel_star_fields(
    ccds: Dict[int, dict],
    cfg: Optional[Rung1Config] = None,
    full_modes: bool = False,
    external_pca_npz: str = "",
    train_only: bool = False,
    star_split_half: str = "",
    star_colours=None,
    chromatic_mode: str = "none",
) -> Dict[int, dict]:
    """Fit the JAX pixel-level Fisher PSF field across an exposure and return
    per-CCD ``STAR_FIELD`` grids ``(2, M, GRID_NY, GRID_NX)`` and CCD-local
    basis stamps ``(M, n_mod, n_mod)`` ready to write into ``.psf`` files.

    When ``train_only=True`` or ``star_split_half`` is ``"A"``/``"B"``, only
    each CCD's ``train`` catalogue is ever read (never ``reserve``), one GP
    solve is performed on that half alone, and both slots of ``STAR_FIELD``
    come from that solve: slot 0 evaluates brighter-fatter at faint galaxy
    magnitude (``mag = 23``) for ``tile_vignets`` / ``ngmix``, and slot 1 at
    median star magnitude (``mag = 20``) for opposite-half validation.
    """
    t0 = time.time()
    norm_half = str(star_split_half or "").strip().upper()
    if norm_half in ("", "FULL"):
        norm_half = ""
    elif norm_half not in ("A", "B"):
        raise ValueError(
            f"Unsupported star_split_half={star_split_half!r}; expected '', 'full', 'A', or 'B'"
        )
    effective_train_only = bool(train_only or norm_half)

    if cfg is None:
        cfg = default_pipeline_config(
            full_modes=full_modes,
            external_pca_npz=external_pca_npz,
            chromatic_mode=chromatic_mode,
        )

    exp = _build_exposure_from_ccds(ccds, train_only=effective_train_only)
    if star_colours is not None:
        attach_star_colours(exp, star_colours)
    valid_ccds = sorted(exp.ccd_info.keys())
    if not valid_ccds:
        return {}

    sampling = float(exp.ccd_info[valid_ccds[0]]["sampling"])
    n_mod = exp.ccd_info[valid_ccds[0]]["L_glob"].shape[-1]
    n_nat = exp.stamp_size
    mean_model = np.mean([exp.ccd_info[c]["L_glob"][0] for c in valid_ccds], axis=0)

    # Build grid nodes (GRID_NY x GRID_NX) and base model moments at nodes for every valid CCD
    u_g, v_g = sf.grid_nodes()
    n_grid = len(u_g)
    design_loc = R.ortho_design(u_g, v_g)
    zero_off = jnp.zeros((n_grid + 1, 2), dtype=jnp.float64)
    mean_j = jnp.asarray(mean_model)[None, :, :]

    node_ccds = []
    node_geom_parts = []
    node_base_theta = {}
    base_theta_stars = np.zeros((exp.n_stars, 3), dtype=np.float64)
    base_model_stars = np.empty((exp.n_stars, n_mod, n_mod), dtype=np.float64)

    for c in valid_ccds:
        info = exp.ccd_info[c]
        psfs_loc = np.tensordot(design_loc, info["L_loc"], axes=(1, 0))
        psfs_fp = psfs_loc[:, ::-1, ::-1] if R.is_top_ccd(c) else psfs_loc
        all_m = jnp.concatenate([jnp.asarray(psfs_fp), mean_j], axis=0)
        nat = np.asarray(render_lanczos_batch(all_m, zero_off, sampling, n_nat, 3))
        moms = sf.moments(nat)
        rel = sf.relative(moms[:-1], moms[-1:])
        rel[:, 2] = np.log1p(np.clip(rel[:, 2], -0.9, 5.0))
        rel = sf.fill_failed(rel, design_loc)
        if rel is None:
            continue
        node_ccds.append(c)
        node_base_theta[c] = rel
        node_geom_parts.append(sf.points(c, u_g, v_g))

        sel = exp.ccd == c
        if np.any(sel):
            psi_fp = R.ortho_design(exp.u_fp[sel], exp.v_fp[sel])
            base_model_stars[sel] = np.tensordot(psi_fp, info["L_glob"], axes=(1, 0))
            grid_3 = rel.T.reshape(3, sf.GRID_NY, sf.GRID_NX)
            base_theta_stars[sel] = on_ccd_grid(grid_3, exp.pos_ccd[sel])

    if not node_ccds:
        return {}

    # Concatenate all CCD grid target geometries into one batch for vectorized GP prediction
    geom_nodes = {
        k: np.concatenate([g[k] for g in node_geom_parts], axis=0)
        for k in node_geom_parts[0]
    }
    geom_nodes_j = {k: jnp.asarray(v) for k, v in geom_nodes.items()}

    # Seeing-adaptive core aperture
    r_ap = float(cfg.aperture_radius)
    if cfg.aperture_sigma_mult > 0.0:
        mean_nat0 = np.asarray(
            render_lanczos_batch(jnp.asarray(mean_model)[None], jnp.zeros((1, 2)), sampling, n_nat, 3)[0]
        )
        yy0, xx0 = np.mgrid[:n_nat, :n_nat]
        r2_0 = (xx0 - n_nat // 2) ** 2 + (yy0 - n_nat // 2) ** 2
        w0 = np.maximum(mean_nat0, 0.0) * (r2_0 < 36.0)
        sig_psf = np.sqrt(max(float(np.sum(w0 * r2_0) / max(np.sum(w0), 1e-12)) / 2.0, 0.8))
        r_ap = float(np.clip(cfg.aperture_sigma_mult * sig_psf, 5.0, 12.0))

    # Step 1 & 2: Compute exact per-star Schur-complement pixel Fisher ONCE across ALL stars
    # (only stars belonging to node_ccds)
    in_valid_ccd = np.isin(exp.ccd, node_ccds)
    vig_j = jnp.asarray(exp.vignets, dtype=jnp.float64)
    msk_j = jnp.asarray(exp.masks, dtype=jnp.bool_)
    bm_j = jnp.asarray(base_model_stars, dtype=jnp.float64)
    off_j = jnp.asarray(exp.offsets_fp, dtype=jnp.float64)
    sky_var_j = jnp.asarray(exp.sky_std**2, dtype=jnp.float64)
    inv_gain_j = jnp.asarray(cfg.gain_scale / exp.gain, dtype=jnp.float64)

    offsets_opt, f_hat, s0, var = _refine_centroids_and_flux_jax(
        vig_j, msk_j, bm_j, off_j, sky_var_j, inv_gain_j,
        float(cfg.c_sys), sampling, int(cfg.n_centroid_iters),
    )

    _, _, dg1, dg2, dlnT = stamp_lie_derivatives(s0, offsets_opt)
    basis_3_native = jnp.stack([dg1, dg2, dlnT], axis=1)
    F3, h3, chi2_core = _schur_fisher_and_score_jax(
        vig_j, msk_j, s0, f_hat, var, basis_3_native, offsets_opt,
        cfg.marginalize_bg, r_ap, cfg.marginalize_centroid,
    )

    F3_np = np.asarray(F3)
    h3_np = np.asarray(h3)
    chi2_np = np.asarray(chi2_core)
    f_hat_np = np.asarray(f_hat)
    F3_inv, f3_spd = safe_batch_inv(F3_np, min_eig=1e-4)
    F3_inv_diag = np.diagonal(F3_inv, axis1=1, axis2=2)
    theta3_mle = np.einsum("nij,nj->ni", F3_inv, h3_np)

    good_star = (
        in_valid_ccd
        & exp.acc
        & f3_spd
        & (exp.mag > 18.0)
        & (exp.mag < 22.5)
        & (exp.snr > 10.0)
        & np.isfinite(chi2_np)
        & (chi2_np < 15.0)
        & (f_hat_np > 100.0)
        & np.all(np.isfinite(theta3_mle), axis=1)
        & (np.abs(theta3_mle[:, 0]) < 0.10)
        & (np.abs(theta3_mle[:, 1]) < 0.10)
        & (np.abs(theta3_mle[:, 2]) < 0.35)
    )

    # Optional higher-order basis stamps (in FP frame)
    extra_modes_mod = []
    if cfg.use_phys_higher_modes:
        extra_modes_mod.append(_build_physical_higher_modes(mean_model, sampling))
    if cfg.external_pca_npz and os.path.exists(cfg.external_pca_npz) and cfg.n_ext_pca > 0:
        cur_extra = np.concatenate(extra_modes_mod, axis=0) if extra_modes_mod else None
        extra_modes_mod.append(
            _load_external_pca_modes(
                cfg.external_pca_npz, cfg.n_ext_pca, mean_model, sampling, n_nat, extra_ortho_mod=cur_extra
            )
        )
    hi_mod = np.concatenate(extra_modes_mod, axis=0) if extra_modes_mod else np.zeros((0, n_mod, n_mod))
    K_hi = hi_mod.shape[0]
    M_tot = 3 + K_hi

    geom_all = build_geometry_arrays(exp.fx, exp.fy, exp.u_fp, exp.v_fp, exp.ccd, exp.xa, exp.ya)
    geom_all_j = {k: jnp.asarray(v) for k, v in geom_all.items()}
    k_base = cfg.kernel.replace("aniso_", "")
    aniso = cfg.kernel.startswith("aniso_")
    # Physical flux-linear BF regressor (normalized to per-mag slope at mag=20; exact F -> 0 asymptote)
    bf_norm = 0.4 * np.log(10.0)
    x_bf_all = (1.0 - np.power(10.0, -0.4 * np.clip(exp.mag - 20.0, -2.5, 10.0))) / bf_norm
    x_bf_faint = 1.0 / bf_norm  # exact F -> 0 asymptote (+1.0857), avoiding linear-mag overshoot

    def _diag_k(geom, p):
        c, l, q, amp = np.exp(p[:4])
        rms2 = np.array([c**2, l**2, l**2, q**2, q**2, q**2])
        return np.sum(geom["poly"] ** 2, axis=1) + np.sum((geom["modes"] ** 2) * rms2[None, :], axis=1) + amp**2

    # Precompute higher-order Fisher blocks once if K_hi > 0 (relative to base; updated per split below)
    hi_nat = None
    if K_hi > 0:
        hi_nat = jnp.stack([
            render_lanczos_batch(
                jnp.broadcast_to(jnp.asarray(hi_mod[k])[None], (exp.n_stars, n_mod, n_mod)),
                offsets_opt, sampling, n_nat, 3,
            )
            for k in range(K_hi)
        ], axis=1)

    ccd_deriv3_fp = {
        c: np.asarray(model_basis_derivatives(jnp.asarray(exp.ccd_info[c]["L_glob"][0])))
        for c in node_ccds
    }

    grids = {c: np.zeros((2, M_tot, sf.GRID_NY, sf.GRID_NX), dtype=np.float64) for c in node_ccds}
    meta_by_ccd = {c: {} for c in node_ccds}

    # Fit EB hyperparameters ONCE on training stars (shared cleanly across which=0,1 for speed & parity)
    tr_only_idx = np.flatnonzero(good_star & (~exp.reserve))
    if len(tr_only_idx) < 20:
        return {}
    use_chrom = cfg.chromatic.mode != "none"
    chrom_ctx = (
        _resolve_exposure_chromatic(exp, mean_model, sampling, n_nat, cfg.chromatic)
        if use_chrom
        else None
    )
    geom_tr0 = {k: jnp.asarray(v[tr_only_idx]) for k, v in geom_all.items()}
    fv_g0 = 0.5 * (F3_inv_diag[tr_only_idx, 0] + F3_inv_diag[tr_only_idx, 1])
    fv_t0 = F3_inv_diag[tr_only_idx, 2]
    y3_0 = theta3_mle[tr_only_idx] + base_theta_stars[tr_only_idx]
    if use_chrom:
        w3_0 = np.column_stack([
            1.0 / (fv_g0 + cfg.shape_floor**2),
            1.0 / (fv_g0 + cfg.shape_floor**2),
            1.0 / (fv_t0 + cfg.size_floor**2),
        ])
        bf_m0 = (exp.mag[tr_only_idx] > 18.3) & (exp.mag[tr_only_idx] < 22.3)
        cfit_0 = fit_joint_bf_and_chromatic_3(
            theta3_mle[tr_only_idx], w3_0, x_bf_all[tr_only_idx], bf_m0,
            chrom_ctx["b_ln"][tr_only_idx], chrom_ctx["v_dcr_45"][tr_only_idx],
            exp.xa[tr_only_idx], exp.ya[tr_only_idx], exp.ccd[tr_only_idx],
            chrom_ctx["tan2_z"], chrom_ctx["dcr_u1"], chrom_ctx["dcr_u2"], chrom_ctx["T_psf"],
            use_bf=cfg.use_brighter_fatter, chrom_cfg=cfg.chromatic,
            chrom_valid=chrom_ctx["valid"][tr_only_idx],
        )
        c_tr0 = evaluate_chromatic_3(
            chrom_ctx["b_ln"][tr_only_idx], chrom_ctx["v_dcr_45"][tr_only_idx],
            exp.xa[tr_only_idx], exp.ya[tr_only_idx], exp.ccd[tr_only_idx],
            chrom_ctx["tan2_z"], chrom_ctx["dcr_u1"], chrom_ctx["dcr_u2"], chrom_ctx["T_psf"],
            cfit_0, cfg.chromatic, chrom_valid=chrom_ctx["valid"][tr_only_idx],
        )
        y3_0 = y3_0 - c_tr0

    p_shape = STAR_FIELD_SHAPE_PARAMS.copy()
    p_size = STAR_FIELD_SIZE_PARAMS.copy()
    c_noise_g, floor_g = 1.0, float(cfg.shape_floor)
    c_noise_t, floor_t = 1.0, float(cfg.size_floor)
    if cfg.fit_gp_hyper or cfg.fit_gp_noise:
        fit_sig = cfg.fit_gp_hyper and (cfg.gp_eb_mode != "noise_only")
        fit_ccd = cfg.gp_eb_mode == "full"
        p_shape, c_noise_g, floor_g = _fit_eb_gp_and_noise(
            geom_tr0, jnp.asarray(y3_0[:, :2]), jnp.asarray(fv_g0),
            p_shape, init_c_noise=1.0, init_floor=cfg.shape_floor,
            kernel=cfg.kernel, aniso=aniso, include_poly=True,
            fit_signal=fit_sig, fit_noise=cfg.fit_gp_noise, fit_ccd_jumps=fit_ccd,
        )
        p_size, c_noise_t, floor_t = _fit_eb_gp_and_noise(
            geom_tr0, jnp.asarray(y3_0[:, 2:3] - np.mean(y3_0[:, 2:3])),
            jnp.asarray(fv_t0),
            p_size, init_c_noise=1.0, init_floor=cfg.size_floor,
            kernel=cfg.kernel, aniso=aniso, include_poly=True,
            fit_signal=fit_sig, fit_noise=cfg.fit_gp_noise, fit_ccd_jumps=fit_ccd,
        )

    floor_3 = jnp.array([floor_g**2, floor_g**2, floor_t**2], dtype=jnp.float64)
    c_noise_3 = jnp.array([c_noise_g, c_noise_g, c_noise_t], dtype=jnp.float64)
    K_nodes_diag_3 = jnp.stack([
        jnp.asarray(_diag_k(geom_nodes, p_shape)),
        jnp.asarray(_diag_k(geom_nodes, p_shape)),
        jnp.asarray(_diag_k(geom_nodes, p_size)),
    ], axis=0)

    # Run GP solve: in train_only (star-split A/B) mode, one solve on the training
    # half populates both slot 0 (faint galaxy BF) and slot 1 (median-star validation);
    # in full mode, slot 0 uses all stars and slot 1 holds out reserve stars.
    passes = (
        [(0, good_star)]
        if effective_train_only
        else [(0, good_star), (1, good_star & (~exp.reserve))]
    )
    for which, use_mask in passes:
        tr_idx = np.flatnonzero(use_mask)
        if len(tr_idx) < 20:
            continue
        geom_tr = {k: jnp.asarray(v[tr_idx]) for k, v in geom_all.items()}
        bf_fit_mask = (exp.mag[tr_idx] > 18.3) & (exp.mag[tr_idx] < 22.3)
        fv_g_tr = 0.5 * (F3_inv_diag[tr_idx, 0] + F3_inv_diag[tr_idx, 1])
        fv_t_tr = F3_inv_diag[tr_idx, 2]

        bf_slopes_3 = np.zeros(3, dtype=np.float64)
        chrom_fit = dict(
            bf_slopes_3=np.zeros(3, dtype=np.float64),
            chrom_delta_coef=np.zeros((3, 3 if cfg.chromatic.fit_fp_wedge else 1), dtype=np.float64),
            chrom_ccd_coef={},
        )
        if use_chrom:
            w3_init = np.column_stack([
                1.0 / (c_noise_g * fv_g_tr + floor_g**2),
                1.0 / (c_noise_g * fv_g_tr + floor_g**2),
                1.0 / (c_noise_t * fv_t_tr + floor_t**2),
            ])
            chrom_fit = fit_joint_bf_and_chromatic_3(
                theta3_mle[tr_idx], w3_init, x_bf_all[tr_idx], bf_fit_mask,
                chrom_ctx["b_ln"][tr_idx], chrom_ctx["v_dcr_45"][tr_idx],
                exp.xa[tr_idx], exp.ya[tr_idx], exp.ccd[tr_idx],
                chrom_ctx["tan2_z"], chrom_ctx["dcr_u1"], chrom_ctx["dcr_u2"], chrom_ctx["T_psf"],
                use_bf=cfg.use_brighter_fatter, chrom_cfg=cfg.chromatic,
                chrom_valid=chrom_ctx["valid"][tr_idx],
            )
            bf_slopes_3 = chrom_fit["bf_slopes_3"].copy()
        elif cfg.use_brighter_fatter:
            for m_i, (cn, fv, fl) in (
                (0, (c_noise_g, fv_g_tr, floor_g)),
                (1, (c_noise_g, fv_g_tr, floor_g)),
                (2, (c_noise_t, fv_t_tr, floor_t)),
            ):
                w_m = np.where(bf_fit_mask, 1.0 / (cn * fv + fl**2), 0.0)
                bf_slopes_3[m_i] = _huber_slope(x_bf_all[tr_idx], theta3_mle[tr_idx, m_i], w_m)

        K_g_tr = gp_covariance(geom_tr, geom_tr, jnp.asarray(p_shape), kernel=k_base, include_poly=True)
        K_t_tr = gp_covariance(geom_tr, geom_tr, jnp.asarray(p_size), kernel=k_base, include_poly=True)
        K_g_nodes = gp_covariance(geom_nodes_j, geom_tr, jnp.asarray(p_shape), kernel=k_base, include_poly=True)
        K_t_nodes = gp_covariance(geom_nodes_j, geom_tr, jnp.asarray(p_size), kernel=k_base, include_poly=True)

        K_modes_3 = jnp.stack([K_g_tr, K_g_tr, K_t_tr], axis=0)
        K_te_3 = jnp.stack([K_g_nodes, K_g_nodes, K_t_nodes], axis=0)

        chi2_w = jnp.minimum(1.0, 3.0 / jnp.maximum(jnp.asarray(chi2_np[tr_idx]), 1.0))
        rob_w = chi2_w

        # Predict at nodes; compute posterior cov on which=0 (for galaxy Sigma_PSF header diagnostics)
        cov_idx_arg = jnp.arange(len(geom_nodes["ccd"]), dtype=jnp.int32) if which == 0 else jnp.zeros((1,), dtype=jnp.int32)
        for _irls in range(max(1, cfg.n_irls)):
            total_shift_np = np.zeros((len(tr_idx), 3), dtype=np.float64)
            if cfg.use_brighter_fatter:
                total_shift_np = total_shift_np + x_bf_all[tr_idx, None] * bf_slopes_3[None, :]
            if use_chrom:
                c_sh = evaluate_chromatic_3(
                    chrom_ctx["b_ln"][tr_idx], chrom_ctx["v_dcr_45"][tr_idx],
                    exp.xa[tr_idx], exp.ya[tr_idx], exp.ccd[tr_idx],
                    chrom_ctx["tan2_z"], chrom_ctx["dcr_u1"], chrom_ctx["dcr_u2"], chrom_ctx["T_psf"],
                    chrom_fit, cfg.chromatic, chrom_valid=chrom_ctx["valid"][tr_idx],
                )
                total_shift_np = total_shift_np + c_sh
            if cfg.use_brighter_fatter or use_chrom:
                h3_tr_adj = h3[tr_idx] - jnp.einsum("nij,nj->ni", F3[tr_idx], jnp.asarray(total_shift_np))
            else:
                h3_tr_adj = h3[tr_idx]
            gp3 = gp_predict_coupled_fisher(
                K_modes_3, K_te_3, K_nodes_diag_3,
                F3[tr_idx], h3_tr_adj, floor_3, rob_w,
                c_noise=c_noise_3, offset_tr=jnp.asarray(base_theta_stars[tr_idx]),
                cov_idx=cov_idx_arg,
            )
            loo_res = np.asarray(gp3["loo_resid"])
            loo_var_tot = np.asarray(gp3["loo_psf_cov"] + gp3["R_blocks"])
            loo_tot_inv, _ = safe_batch_inv(loo_var_tot, min_eig=1e-12)
            z2 = np.einsum("ni,nij,nj->n", loo_res, loo_tot_inv, loo_res)
            rob_w = jnp.asarray(np.minimum(1.0, cfg.huber_z / np.sqrt(np.maximum(z2 / 3.0, 1e-12)))) * chi2_w

            if use_chrom:
                res_for_joint = loo_res + total_shift_np
                rw = np.asarray(rob_w)
                w3_irls = np.column_stack([
                    rw / (c_noise_g * fv_g_tr + floor_g**2),
                    rw / (c_noise_g * fv_g_tr + floor_g**2),
                    rw / (c_noise_t * fv_t_tr + floor_t**2),
                ])
                chrom_fit = fit_joint_bf_and_chromatic_3(
                    res_for_joint, w3_irls, x_bf_all[tr_idx], bf_fit_mask,
                    chrom_ctx["b_ln"][tr_idx], chrom_ctx["v_dcr_45"][tr_idx],
                    exp.xa[tr_idx], exp.ya[tr_idx], exp.ccd[tr_idx],
                    chrom_ctx["tan2_z"], chrom_ctx["dcr_u1"], chrom_ctx["dcr_u2"], chrom_ctx["T_psf"],
                    use_bf=cfg.use_brighter_fatter, chrom_cfg=cfg.chromatic,
                    chrom_valid=chrom_ctx["valid"][tr_idx],
                )
                bf_slopes_3 = chrom_fit["bf_slopes_3"].copy()
            elif cfg.use_brighter_fatter:
                res_for_bf = loo_res + x_bf_all[tr_idx, None] * bf_slopes_3[None, :]
                rw = np.asarray(rob_w)
                for m_i, (cn, fv, fl) in (
                    (0, (c_noise_g, fv_g_tr, floor_g)),
                    (1, (c_noise_g, fv_g_tr, floor_g)),
                    (2, (c_noise_t, fv_t_tr, floor_t)),
                ):
                    w_m = np.where(bf_fit_mask, rw / (cn * fv + fl**2), 0.0)
                    bf_slopes_3[m_i] = _huber_slope(x_bf_all[tr_idx], res_for_bf[:, m_i], w_m)

        pred_nodes_3 = np.asarray(gp3["pred_mean"])
        pred_cov_nodes = np.asarray(gp3["pred_cov"]) if which == 0 else None

        # Evaluate BF at faint galaxy magnitude for slot 0, median star magnitude (0) for slot 1
        x_eval_grid = x_bf_faint if (which == 0 and cfg.use_brighter_fatter) else 0.0
        for ci, c in enumerate(node_ccds):
            sl = slice(ci * n_grid, (ci + 1) * n_grid)
            base_delta = pred_nodes_3[sl] - node_base_theta[c]
            delta_c = base_delta + x_eval_grid * bf_slopes_3[None, :]
            grids[c][which, :3] = delta_c.T.reshape(3, sf.GRID_NY, sf.GRID_NX)
            if effective_train_only:
                grids[c][1, :3] = base_delta.T.reshape(3, sf.GRID_NY, sf.GRID_NX)
            if which == 0 and pred_cov_nodes is not None:
                sig_c = np.sqrt(np.maximum(np.diagonal(pred_cov_nodes[sl], axis1=1, axis2=2), 0.0))
                meta_by_ccd[c] = dict(
                    c_noise_g=float(c_noise_g),
                    floor_g=float(floor_g),
                    bf_g1=float(bf_slopes_3[0]),
                    bf_g2=float(bf_slopes_3[1]),
                    bf_t=float(bf_slopes_3[2]),
                    sig_g1=float(np.median(sig_c[:, 0])),
                    sig_g2=float(np.median(sig_c[:, 1])),
                    sig_t=float(np.median(sig_c[:, 2])),
                )
                if use_chrom and chrom_ctx is not None:
                    meta_by_ccd[c].update(
                        chrom_mode=str(cfg.chromatic.mode),
                        tan2_z=float(chrom_ctx["tan2_z"]),
                        dcr_u1=float(chrom_ctx["dcr_u1"]),
                        dcr_u2=float(chrom_ctx["dcr_u2"]),
                        T_psf=float(chrom_ctx["T_psf"]),
                        chrom_dg1=float(chrom_fit["chrom_delta_coef"][0, 0]),
                        chrom_dg2=float(chrom_fit["chrom_delta_coef"][1, 0]),
                        chrom_dT=float(chrom_fit["chrom_delta_coef"][2, 0]),
                    )

        # Optional higher-order modes (physical 4th-moment/wing + clean split-half PCA)
        if K_hi > 0:
            # Evaluate updated model at training stars for clean higher-order residuals
            pm_tr = base_model_stars[tr_idx].copy()
            for ci, c in enumerate(node_ccds):
                sel_c = exp.ccd[tr_idx] == c
                if not np.any(sel_c):
                    continue
                vals_3 = on_ccd_grid(grids[c][which, :3], exp.pos_ccd[tr_idx[sel_c]])
                if cfg.use_brighter_fatter:
                    vals_3 = vals_3 + (x_bf_all[tr_idx[sel_c]] - x_eval_grid)[:, None] * bf_slopes_3[None, :]
                pm_tr[sel_c] += np.tensordot(vals_3, ccd_deriv3_fp[c], axes=(1, 0))

            s_tr_cur = render_lanczos_batch(jnp.asarray(pm_tr), offsets_opt[tr_idx], sampling, n_nat, 3)
            _, _, dg1_a, dg2_a, dlnT_a = stamp_lie_derivatives(s_tr_cur, offsets_opt[tr_idx])
            full_basis_tr = jnp.concatenate(
                [jnp.stack([dg1_a, dg2_a, dlnT_a], axis=1), hi_nat[tr_idx]], axis=1
            )
            F_full, h_full, _ = _schur_fisher_and_score_jax(
                vig_j[tr_idx], msk_j[tr_idx], s_tr_cur, f_hat[tr_idx], var[tr_idx],
                full_basis_tr, offsets_opt[tr_idx], cfg.marginalize_bg, max(r_ap, 14.0),
                cfg.marginalize_centroid,
            )
            F_aa = F_full[:, :3, :3] + 1e-8 * jnp.eye(3)[None]
            F_ab = F_full[:, :3, 3:]
            F_bb = F_full[:, 3:, 3:]
            X_ab = jnp.linalg.solve(F_aa, F_ab)
            u_a = jnp.linalg.solve(F_aa, h_full[:, :3, None])[..., 0]
            F_hi_np = np.asarray(F_bb - jnp.einsum("nki,nkj->nij", F_ab, X_ab))
            h_hi_np = np.asarray(h_full[:, 3:] - jnp.einsum("nki,nk->ni", F_ab, u_a))

            F_hi_inv, _ = safe_batch_inv(F_hi_np, min_eig=1e-4)
            c_hi_mle = np.einsum("nij,nj->ni", F_hi_inv, h_hi_np)
            var_hi_diag = np.diagonal(F_hi_inv, axis1=1, axis2=2) + cfg.higher_floor**2
            rw_np = np.asarray(rob_w)

            pred_hi_nodes = np.zeros((len(geom_nodes["ccd"]), K_hi), dtype=np.float64)
            pred_hi_nodes_star = np.zeros((len(geom_nodes["ccd"]), K_hi), dtype=np.float64)
            p_hi_init = np.array([np.log(0.005), np.log(0.002), np.log(0.001), np.log(0.01), np.log(30.0), 0.0, 0.0])

            for k in range(K_hi):
                ck = np.where(np.isfinite(c_hi_mle[:, k]), c_hi_mle[:, k], 0.0)
                med_k = float(np.median(ck))
                mad_k = 1.4826 * float(np.median(np.abs(ck - med_k))) + 1e-6
                in_k = np.isfinite(c_hi_mle[:, k]) & (np.abs(ck - med_k) < 5.0 * mad_k)
                if not np.any(in_k):
                    continue
                wk_in = (rw_np / var_hi_diag[:, k]) * in_k
                mean_k = float(np.average(ck, weights=np.maximum(wk_in, 1e-12)))
                ck_cent = ck - mean_k
                bf_hi_k = 0.0
                if cfg.use_brighter_fatter:
                    w_bf_k = np.where(bf_fit_mask & in_k, rw_np / var_hi_diag[:, k], 0.0)
                    bf_hi_k = _huber_slope(x_bf_all[tr_idx], ck_cent, w_bf_k)
                    ck_cent = ck_cent - x_bf_all[tr_idx] * bf_hi_k

                noise_k = jnp.asarray(var_hi_diag[:, k] / np.maximum(rw_np * np.where(in_k, 1.0, 0.01), 1e-4))
                red_chi2_k = float(np.mean((ck_cent[in_k] ** 2) / var_hi_diag[in_k, k]))
                if red_chi2_k > 1.03:
                    pk, cn_k, fl_k = _fit_eb_gp_and_noise(
                        geom_tr, jnp.asarray(ck_cent[:, None]), noise_k,
                        p_hi_init, init_c_noise=1.0, init_floor=cfg.higher_floor,
                        kernel="exp", aniso=False, include_poly=False,
                        fit_signal=True, fit_noise=True, prior_sigma=1.2, maxiter=25,
                    )
                    Kk_tr = gp_covariance(geom_tr, geom_tr, jnp.asarray(pk), kernel="exp", include_poly=False)
                    Kk_nodes = gp_covariance(geom_nodes_j, geom_tr, jnp.asarray(pk), kernel="exp", include_poly=False)
                    Kk_diag = jnp.full((len(geom_nodes["ccd"]),), float(np.exp(2 * pk[0]) + np.exp(2 * pk[3])))
                    out_k = gp_predict_and_loo(
                        Kk_tr, Kk_nodes, Kk_diag, jnp.asarray(ck_cent[:, None]), cn_k * noise_k + fl_k**2
                    )
                    spatial_k = np.asarray(out_k["pred_mean"][:, 0])
                else:
                    spatial_k = np.zeros(len(geom_nodes["ccd"]), dtype=np.float64)
                pred_hi_nodes_star[:, k] = mean_k + spatial_k
                pred_hi_nodes[:, k] = mean_k + spatial_k + x_eval_grid * bf_hi_k

            for ci, c in enumerate(node_ccds):
                sl = slice(ci * n_grid, (ci + 1) * n_grid)
                grids[c][which, 3:] = pred_hi_nodes[sl].T.reshape(K_hi, sf.GRID_NY, sf.GRID_NX)
                if effective_train_only:
                    grids[c][1, 3:] = pred_hi_nodes_star[sl].T.reshape(K_hi, sf.GRID_NY, sf.GRID_NX)

    # Package per-CCD CCD-local basis stamps (rotating top-CCD stamps 180 deg back to CCD frame!)
    out = {}
    for c in node_ccds:
        stamps_fp = np.concatenate([ccd_deriv3_fp[c], hi_mod], axis=0) if K_hi > 0 else ccd_deriv3_fp[c]
        stamps_loc = stamps_fp[:, ::-1, ::-1].copy() if R.is_top_ccd(c) else stamps_fp.copy()
        out[c] = dict(
            grid=grids[c],
            stamps=stamps_loc,
            meta=meta_by_ccd[c],
            seconds=round(time.time() - t0, 3),
        )
    return out


def write_jax_star_field(hdul, entry: dict):
    """Append JAX pixel-level STAR_FIELD, STAR_FIELD_STAMPS, and metadata to open .psf HDUList."""
    hdul.append(fits.ImageHDU(entry["grid"].astype(np.float32), name="STAR_FIELD"))
    hdul.append(fits.ImageHDU(entry["stamps"].astype(np.float32), name="STAR_FIELD_STAMPS"))
    hdr = hdul[1].header
    m = entry.get("meta", {})
    if m:
        hdr["JPSF_CNG"] = (round(m["c_noise_g"], 4), "JAX pixel PSF EB shape noise scale")
        hdr["JPSF_FLG"] = (round(m["floor_g"], 6), "JAX pixel PSF EB shape scatter floor")
        hdr["JPSF_BFT"] = (round(m["bf_t"], 6), "JAX pixel PSF BF d(ln T)/dmag")
        hdr["JPSF_BG1"] = (round(m["bf_g1"], 6), "JAX pixel PSF BF d(g1)/dmag")
        hdr["JPSF_SG1"] = (round(m["sig_g1"], 6), "JAX pixel PSF median posterior sigma(g1)")
        hdr["JPSF_ST"] = (round(m["sig_t"], 6), "JAX pixel PSF median posterior sigma(ln T)")
        if "lanczos_a" in m:
            hdr["JPSF_LA"] = (int(m["lanczos_a"]), "Lanczos resampling kernel order")
        if "chrom_mode" in m:
            hdr["JPSF_CM"] = (m["chrom_mode"], "JAX pixel PSF chromatic mode")
            if "n_chrom_valid" in m:
                hdr["JPSF_NCV"] = (int(m["n_chrom_valid"]), "Training stars with valid colour")
            hdr["JPSF_TZ2"] = (round(m["tan2_z"], 6), "Exposure tan^2(zenith) for DCR")
            hdr["JPSF_DU1"] = (round(m["dcr_u1"], 6), "Exposure DCR unit vector u1 = -cos(2q)")
            hdr["JPSF_DU2"] = (round(m["dcr_u2"], 6), "Exposure DCR unit vector u2 = -sin(2q)")
            hdr["JPSF_TPS"] = (round(m["T_psf"], 6), "Exposure median HSM T_psf [arcsec^2]")
            if "ref_b_ln" in m:
                hdr["JPSF_RBL"] = (round(m["ref_b_ln"], 6), "Chromatic reference b_ln (644.20 nm)")
            if "ref_v_dcr" in m:
                hdr["JPSF_RVD"] = (round(m["ref_v_dcr"], 8), "Chromatic reference V_DCR [arcsec^2]")
            hdr["JPSF_CDT"] = (round(m["chrom_dT"], 5), "EB delta p_see per b_ln")
            hdr["JPSF_CG1"] = (round(m["chrom_dg1"], 5), "EB delta dg1 per b_ln")
            hdr["JPSF_CG2"] = (round(m["chrom_dg2"], 5), "EB delta dg2 per b_ln")


def _build_exposure_from_star_paths(
    train_by_ccd: Dict[int, str],
    reserve_by_ccd: Optional[Dict[int, str]] = None,
    *,
    train_only: bool = False,
) -> ExposureData:
    """Assemble sky-aligned ExposureData directly from star FITS (zero PSFEx)."""
    obs_geom = {}
    rows = []
    for c in sorted(train_by_ccd):
        tr = _read_star_fits_fast(train_by_ccd[c])
        te = (
            None
            if (train_only or not reserve_by_ccd or c not in reserve_by_ccd)
            else (
                _read_star_fits_fast(reserve_by_ccd[c])
                if os.path.exists(reserve_by_ccd[c])
                else None
            )
        )
        if tr is None:
            continue
        if not obs_geom and tr.get("obs_geom"):
            obs_geom = tr["obs_geom"]
        tr_valid = _vignet_valid_mask(tr["vig"], tr["bary"], tr["datasec"])
        ccd_sky = _robust_sky_std(tr["vig"], tr_valid)

        top = R.is_top_ccd(c)
        sign = -1.0 if top else 1.0
        cx, cy = R.ccd_center_fp(c)

        for is_res, cat in ((False, tr), (True, te)):
            if cat is None:
                continue
            n = len(cat["pos"])
            valid = _vignet_valid_mask(cat["vig"], cat["bary"], cat["datasec"])
            vig = np.where(valid, cat["vig"], 0.0).astype(np.float32)
            off_ccd = cat["off"]
            if top:
                vig = vig[:, ::-1, ::-1].copy()
                valid = valid[:, ::-1, ::-1].copy()
                off_fp = -off_ccd
            else:
                off_fp = off_ccd.copy()

            u_loc, v_loc = R.ccd_coordinates(cat["pos"])
            u_fp = sign * u_loc
            v_fp = sign * v_loc
            fx = cx + u_fp * R.LX
            fy = cy + v_fp * R.LY

            rows.append(
                dict(
                    vignets=vig,
                    masks=valid,
                    sky_std=np.full(n, ccd_sky, dtype=np.float64),
                    gain=np.full(n, cat["gain"], dtype=np.float64),
                    offsets_fp=off_fp,
                    offsets_ccd=off_ccd,
                    pos_ccd=cat["pos"],
                    u_fp=u_fp,
                    v_fp=v_fp,
                    fx=fx,
                    fy=fy,
                    xa=fx * ARCMIN,
                    ya=fy * ARCMIN,
                    ccd=np.full(n, c, dtype=np.int32),
                    reserve=np.full(n, is_res, dtype=bool),
                    acc=np.ones(n, dtype=bool),
                    snr=cat["snr"],
                    mag=cat["mag"],
                    flux_auto=cat["flux"],
                    ra=cat["ra"],
                    dec=cat["dec"],
                    wcs_jac=np.zeros((n, 2, 2), dtype=np.float64),
                )
            )
    if not rows:
        raise RuntimeError("No valid stars found across exposure CCDs")
    cat_all = {k: np.concatenate([r[k] for r in rows], axis=0) for k in rows[0]}
    return ExposureData(eid=0, ccd_info={}, obs_geom=obs_geom, **cat_all)


def write_standalone_psf_file(
    psf_path: str,
    ccd: int,
    entry: dict,
    *,
    prior_mode: str = "stack5",
    star_split_half: str = "",
):
    """Write a standard ShapePipe/PSFEx-compatible `.psf` file atomically from
    a standalone zero-PSFEx ``rung2_nonaffine`` per-CCD fit entry.
    """
    L_loc = R.local_to_global(entry["L_glob"], ccd)
    M_inv = np.linalg.inv(R.psfex_to_ortho_matrix(R.XC, R.LX, R.YC, R.LY))
    B_loc = np.tensordot(M_inv, L_loc, axes=(1, 0)).astype(np.float32)
    n_mod = B_loc.shape[-1]

    col = fits.Column(
        name="PSF_MASK",
        format=f"{6 * n_mod * n_mod}E",
        dim=f"({n_mod},{n_mod},6)",
        array=B_loc[None, ...],
    )
    tbhdu = fits.BinTableHDU.from_columns([col], name="PSF_DATA")
    hdr = tbhdu.header
    hdr["POLNAXIS"] = (2, "Number of context parameters")
    hdr["POLNGRP"] = (1, "Number of context groups")
    hdr["POLDEG1"] = (2, "Polynomial degree for group 1")
    hdr["POLNAME1"] = ("XWIN_IMAGE", "Name of context parameter 1")
    hdr["POLNAME2"] = ("YWIN_IMAGE", "Name of context parameter 2")
    hdr["POLGRP1"] = (1, "Polynom group for context parameter 1")
    hdr["POLGRP2"] = (1, "Polynom group for context parameter 2")
    hdr["POLZERO1"] = (float(R.XC), "Offset value for context parameter 1")
    hdr["POLSCAL1"] = (float(R.LX), "Scale value for context parameter 1")
    hdr["POLZERO2"] = (float(R.YC), "Offset value for context parameter 2")
    hdr["POLSCAL2"] = (float(R.LY), "Scale value for context parameter 2")
    hdr["PSF_SAMP"] = (float(entry["sampling"]), "Sampling step of the PSF data [pix]")
    hdr["PSF_FWHM"] = (round(float(entry["fwhm_pix"]), 4), "Median PSF FWHM [pix]")
    hdr["LOADED"] = (int(entry["n_acc"]), "Training stars loaded")
    hdr["ACCEPTED"] = (int(entry["n_acc"]), "Training stars accepted")
    hdr["CHI2"] = (round(float(entry["chi2"]), 4), "Median reduced pixel chi2")
    hdr["PSFREG_L"] = (0.0, "Gram-Ridge quadratic penalty")
    hdr["PSFREG_1"] = (0.0, "Gram-Ridge linear penalty")
    hdr["PSFREG_P"] = (str(prior_mode), "Standalone JAX pixel PSF mode")
    hdr["PSFREG_D"] = (8, "Focal-plane prior polynomial degree")
    if star_split_half:
        hdr["PSFSPLIT"] = (star_split_half, "Disjoint 50/50 star-split half (A or B)")
        hdr["SFTRNONY"] = (True, "STAR_FIELD trained on training half only")

    hdul = fits.HDUList([fits.PrimaryHDU(), tbhdu])
    write_jax_star_field(hdul, entry)

    os.makedirs(os.path.dirname(psf_path), exist_ok=True)
    tmp_path = f"{psf_path}.jpsftmp.{os.getpid()}"
    hdul.writeto(tmp_path, overwrite=True)
    os.replace(tmp_path, psf_path)


def run_standalone_rung2_exposure(
    train_paths: list[str],
    reserve_paths: list[str],
    out_psf_dir: str,
    *,
    prior_mode: str = "stack5",
    bpz_dir: str = "",
    star_split_half: str = "",
    chromatic_mode: Optional[str] = None,
) -> dict:
    """Fit standalone zero-PSFEx ``rung2_nonaffine`` (+ optional 12-param chromatic
    + star-split) across an exposure and write standard ``.psf`` files directly.
    """
    from shapepipe.modules.jax_psf_package.bpz_chromatic import (
        load_exposure_star_colours,
    )
    from shapepipe.modules.jax_psf_package.rung2_nonaffine import (
        Rung2NonAffineConfig,
        fit_rung2_nonaffine_for_pipeline,
    )

    t0 = time.time()
    split = R._normalize_star_split_half(star_split_half)
    train_only = bool(split)
    train_by_ccd = {R._ccd_id_from_path(p): p for p in train_paths}
    reserve_by_ccd = (
        {} if train_only else {R._ccd_id_from_path(p): p for p in reserve_paths}
    )
    if not train_by_ccd:
        return {"status": "no_valid_ccds", "prior_mode": prior_mode, "n_regularized": 0}

    exp = _build_exposure_from_star_paths(
        train_by_ccd, reserve_by_ccd, train_only=train_only
    )
    if chromatic_mode is None:
        chromatic_mode = "phys_prior" if prior_mode == "stack5" else "none"

    if chromatic_mode != "none" and bpz_dir:
        scols = load_exposure_star_colours(bpz_dir, exp.ra, exp.dec)
        exp.r_i = scols["r_i"]
        exp.g_r = scols["g_r"]
        exp.g_i = scols["g_i"]

    cfg = Rung2NonAffineConfig(chromatic_mode=chromatic_mode)
    entries = fit_rung2_nonaffine_for_pipeline(exp, cfg=cfg, train_only=train_only)
    if not entries:
        return {"status": "no_valid_ccds", "prior_mode": prior_mode, "n_regularized": 0}

    os.makedirs(out_psf_dir, exist_ok=True)
    for ccd, entry in entries.items():
        if ccd not in train_by_ccd:
            continue
        stem = os.path.splitext(os.path.basename(train_by_ccd[ccd]))[0]
        psf_path = os.path.join(out_psf_dir, f"{stem}.psf")
        write_standalone_psf_file(
            psf_path,
            ccd,
            entry,
            prior_mode=prior_mode,
            star_split_half=split,
        )

    n_acc_med = float(np.median([e["n_acc"] for e in entries.values()]))
    chi2_med = float(np.median([e["chi2"] for e in entries.values()]))
    n_chrom_valid = int(next(iter(entries.values())).get("meta", {}).get("n_chrom_valid", 0))
    return {
        "status": "ok",
        "prior_mode": prior_mode,
        "chromatic_mode": chromatic_mode,
        "n_chrom_valid": n_chrom_valid,
        "star_split_half": split or "full",
        "n_regularized": len(entries),
        "n_skipped": 0,
        "median_n_acc": n_acc_med,
        "median_chi2": round(chi2_med, 4),
        "seconds": round(time.time() - t0, 3),
    }
