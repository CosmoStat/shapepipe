"""Unit & physics invariant tests for unified standalone zero-PSFEx Rung 2 non-affine PSF."""

import logging
from dataclasses import replace

import numpy as np
import pytest
from scipy.ndimage import convolve1d

import jax
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)

from shapepipe.modules.jax_psf_package.colour_term import (
    MEGACAM_CALIBRATED,
    gaia_star_spectral_moments,
)
from shapepipe.modules.jax_psf_package.chromatic import (
    REF_BLN_MEAN_PSF_STAR,
    observing_geometry,
    predict_physical_chromatic_moments,
)
from shapepipe.modules.jax_psf_package.data import ARCMIN, ExposureData
from shapepipe.modules.jax_psf_package.gp_kernel import (
    BF_X_FAINT,
    flux_linear_bf_coord,
)
from shapepipe.modules.jax_psf_package.pipeline import run_standalone_rung2_exposure
from shapepipe.modules.jax_psf_package.render import (
    jax_adaptive_moments,
    render_lanczos_batch,
)
from shapepipe.modules.jax_psf_package.pixel_field import (
    Rung2NonAffineConfig,
    _ellipticity_part_jax,
    fit_rung2_nonaffine_exposure,
    without_leftover_sky,
)
from shapepipe.modules.psfex_interp_package.psfex_interp import (
    PSFExInterpolator,
    native_psf_stamps,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R


def _moffat_with_nonaffine(
    n=73,
    sampling=0.7,
    fwhm_nat=2.6,
    beta=3.0,
    g1=0.0,
    g2=0.0,
    coma_x=0.0,
    coma_y=0.0,
    tref_1=0.0,
    kurt=0.0,
):
    yy, xx = np.mgrid[:n, :n]
    x = (xx - n // 2) * sampling
    y = (yy - n // 2) * sampling
    g2_sq = min(g1 * g1 + g2 * g2, 0.25)
    sc = 1.0 / np.sqrt(1.0 - g2_sq)
    xs = sc * ((1.0 - g1) * x - g2 * y)
    ys = sc * (-g2 * x + (1.0 + g1) * y)
    alpha = fwhm_nat / (2.0 * np.sqrt(2.0 ** (1.0 / beta) - 1.0))
    r2 = xs * xs + ys * ys
    base = (1.0 + r2 / (alpha * alpha)) ** (-beta)
    sig = fwhm_nat / 2.355
    u, v = xs / sig, ys / sig
    rho2 = u * u + v * v
    env = np.exp(-0.25 * rho2)
    pert = (
        coma_x * (rho2 - 2.0) * u * env
        + coma_y * (rho2 - 2.0) * v * env
        + tref_1 * (u**3 - 3.0 * u * v * v) * env
        + kurt * (rho2 * rho2 - 4.0 * rho2 + 2.0) * env
    )
    img = base * (1.0 + pert)
    ren = np.asarray(
        render_lanczos_batch(jnp.asarray(img)[None], jnp.zeros((1, 2)), sampling, 51, 7)[0]
    )
    return img / float(ren.sum())


def test_safe_lanczos_boundary_and_subpixel_shift_parity():
    rng = np.random.default_rng(2026)

    stamps_73 = np.stack([
        _moffat_with_nonaffine(73, 0.7, fwhm_nat=2.8 + 0.3 * i, g1=0.04 * (i - 2))
        for i in range(6)
    ], axis=0)
    offsets = rng.uniform(-0.5, 0.5, size=(6, 2))
    ref_l3 = native_psf_stamps(stamps_73, 0.7, offsets)
    got_l3 = np.asarray(render_lanczos_batch(jnp.asarray(stamps_73), jnp.asarray(offsets), 0.7, 51, 3))
    assert np.max(np.abs(ref_l3[:, 1:-1, 1:-1] - got_l3[:, 1:-1, 1:-1])) < 1e-13

    for samp, n_mod, a in ((0.7, 73, 3), (0.7, 73, 5), (0.7, 73, 7), (0.5, 101, 5), (0.5, 101, 7)):
        st = np.full((1, n_mod, n_mod), 1e-4, dtype=np.float64)
        st[0, n_mod // 2, n_mod // 2] = 0.1
        offs = jnp.array([[-0.499, 0.499], [0.499, -0.499], [-0.5, -0.5], [0.5, 0.5]])
        out = np.asarray(render_lanczos_batch(jnp.broadcast_to(jnp.asarray(st), (4, n_mod, n_mod)), offs, samp, 51, a))
        assert np.all(np.isfinite(out))
        assert np.max(np.abs(out)) < 0.25, f"Boundary blowup for samp={samp}, a={a}: max={np.max(np.abs(out))}"

    sharp_mod = _moffat_with_nonaffine(73, 0.7, fwhm_nat=2.45, beta=3.0, g1=0.05, g2=-0.03)
    rand_offs = rng.uniform(-0.5, 0.5, size=(12, 2))
    shifted = np.asarray(
        render_lanczos_batch(
            jnp.broadcast_to(jnp.asarray(sharp_mod)[None], (12, 73, 73)),
            jnp.asarray(rand_offs), 0.7, 51, 7,
        )
    )
    yy, xx = np.mgrid[:51, :51]
    alpha = 2.45 / (2.0 * np.sqrt(2.0 ** (1.0 / 3.0) - 1.0))
    sc = 1.0 / np.sqrt(1.0 - (0.05**2 + 0.03**2))
    exact_shifted = []
    for dx, dy in rand_offs:
        x = (xx - 25) - dx
        y = (yy - 25) - dy
        xs = sc * ((1.0 - 0.05) * x + 0.03 * y)
        ys = sc * (0.03 * x + (1.0 + 0.05) * y)
        img = (1.0 + (xs * xs + ys * ys) / (alpha * alpha)) ** (-3.0)
        exact_shifted.append(img / float(img.sum()))
    exact_shifted = np.stack(exact_shifted, axis=0)

    g1, g2, T = jax_adaptive_moments(jnp.asarray(shifted))
    g1_e, g2_e, T_e = jax_adaptive_moments(jnp.asarray(exact_shifted))
    assert float(np.max(np.abs(np.asarray(g1) - np.asarray(g1_e)))) < 3e-4
    assert float(np.max(np.abs(np.asarray(g2) - np.asarray(g2_e)))) < 3e-4
    assert float(np.max(np.abs(np.asarray(T) / np.asarray(T_e) - 1.0))) < 1e-3
    assert float(np.max(np.abs(shifted.sum(axis=(1, 2)) - 1.0))) < 2e-3


def test_jax_adaptive_moments_matches_galsim_hsm_randomized():
    import galsim

    rng = np.random.default_rng(1337)
    stamps = []
    for _ in range(16):
        fwhm = rng.uniform(2.3, 5.5)
        g1 = rng.uniform(-0.12, 0.12)
        g2 = rng.uniform(-0.12, 0.12)
        mod = _moffat_with_nonaffine(
            73, 0.7, fwhm_nat=fwhm, beta=rng.uniform(2.5, 4.0), g1=g1, g2=g2,
            coma_x=rng.uniform(-0.08, 0.08), tref_1=rng.uniform(-0.05, 0.05),
        )
        off = rng.uniform(-0.4, 0.4, size=(1, 2))
        st = np.asarray(render_lanczos_batch(jnp.asarray(mod)[None], jnp.asarray(off), 0.7, 51, 7)[0])
        stamps.append(st)
    stamps = np.stack(stamps, axis=0)
    g1_j, g2_j, T_j = [np.asarray(x) for x in jax_adaptive_moments(jnp.asarray(stamps))]
    for i in range(len(stamps)):
        m = galsim.hsm.FindAdaptiveMom(galsim.Image(stamps[i]))
        assert abs(g1_j[i] - m.observed_shape.g1) < 1e-4
        assert abs(g2_j[i] - m.observed_shape.g2) < 1e-4
        assert abs(T_j[i] - 2.0 * m.moments_sigma**2) / (2.0 * m.moments_sigma**2) < 3e-4


def test_ellipticity_projection_orthogonal_and_idempotent():
    rng = np.random.default_rng(7)
    x = jnp.asarray(rng.normal(size=(4, 6, 35, 35)))
    sh = _ellipticity_part_jax(x)
    sz = x - sh
    assert float(jnp.max(jnp.abs(_ellipticity_part_jax(sh) - sh))) < 1e-14
    assert float(jnp.max(jnp.abs(_ellipticity_part_jax(sz)))) < 1e-14
    assert abs(float(jnp.sum(sh * sz))) < 1e-11


def test_nonaffine_mode_recovery_and_top_bottom_ccd_orientation():
    rng = np.random.default_rng(42)
    ccds = [0, 4, 12, 22, 26, 31]
    n_tr_per_ccd = 55
    n_te_per_ccd = 12
    n_nat = 51
    samp = 0.7

    def _true_mod_fp(fx, fy, ccd):
        xn = (fx - 1024.5) / 1e4
        yn = (fy + 200.0) / 1e4
        ccd_focus = 0.14 if ccd in (0, 26) else (-0.10 if ccd in (12, 31) else 0.0)
        fwhm = 2.55 * np.exp(0.5 * (ccd_focus + 0.10 * xn - 0.08 * yn))
        g1 = 0.05 * xn + (0.025 if ccd == 4 else -0.02 if ccd == 22 else 0.0)
        g2 = -0.04 * yn + 0.03 * xn * yn
        coma_x = 0.18 * xn + (0.08 if ccd in (0, 22) else -0.05)
        coma_y = -0.15 * yn
        tref_1 = 0.12 * (xn - yn)
        kurt = 0.14 * (xn * xn + yn * yn - 0.5) + 0.5 * ccd_focus
        return _moffat_with_nonaffine(
            73, samp, fwhm_nat=fwhm, beta=3.0, g1=g1, g2=g2,
            coma_x=coma_x, coma_y=coma_y, tref_1=tref_1, kurt=kurt,
        )

    rows = []
    true_te_fp_list = []
    for c in ccds:
        top = R.is_top_ccd(c)
        sign = -1.0 if top else 1.0
        cx, cy = R.ccd_center_fp(c)
        nt = n_tr_per_ccd + n_te_per_ccd
        x_ccd = rng.uniform(120.0, 1920.0, size=nt)
        y_ccd = rng.uniform(120.0, 4480.0, size=nt)
        pos_ccd = np.column_stack([x_ccd, y_ccd])
        off_ccd = rng.uniform(-0.48, 0.48, size=(nt, 2))
        u_loc, v_loc = R.ccd_coordinates(pos_ccd)
        u_fp, v_fp = sign * u_loc, sign * v_loc
        fx = cx + u_fp * R.LX
        fy = cy + v_fp * R.LY

        mods_fp = np.stack([_true_mod_fp(fx[i], fy[i], c) for i in range(nt)], axis=0)
        mods_loc = mods_fp[:, ::-1, ::-1] if top else mods_fp
        st_loc = np.asarray(
            render_lanczos_batch(jnp.asarray(mods_loc), jnp.asarray(off_ccd), samp, n_nat, 7)
        )
        flux = rng.uniform(3e4, 1.5e5, size=nt)
        sky_std = 7.0
        gain = 1.585
        var_pix = sky_std**2 + np.maximum(flux[:, None, None] * st_loc, 0.0) / gain
        vig_loc = flux[:, None, None] * st_loc + rng.normal(0.0, np.sqrt(var_pix))
        snr = flux / np.sqrt(np.sum(var_pix * (st_loc**2) / np.maximum(np.sum(st_loc**2, axis=(1, 2), keepdims=True), 1e-12), axis=(1, 2)))
        mag = 20.0 - 2.5 * np.log10(flux / 6e4)

        vig_fp = vig_loc[:, ::-1, ::-1].copy() if top else vig_loc.copy()
        off_fp = -off_ccd if top else off_ccd.copy()
        true_fp = st_loc[:, ::-1, ::-1].copy() if top else st_loc.copy()

        res_flag = np.zeros(nt, dtype=bool)
        res_flag[n_tr_per_ccd:] = True
        true_te_fp_list.append(true_fp[res_flag])

        rows.append(dict(
            vignets=vig_fp.astype(np.float32),
            masks=np.ones((nt, n_nat, n_nat), dtype=bool),
            sky_std=np.full(nt, sky_std, dtype=np.float64),
            gain=np.full(nt, gain, dtype=np.float64),
            offsets_fp=off_fp,
            pos_ccd=pos_ccd,
            u_fp=u_fp,
            v_fp=v_fp,
            fx=fx,
            fy=fy,
            xa=fx * ARCMIN,
            ya=fy * ARCMIN,
            ccd=np.full(nt, c, dtype=np.int32),
            reserve=res_flag,
            acc=np.ones(nt, dtype=bool),
            snr=snr,
            mag=mag,
            ra=np.zeros(nt),
            dec=np.zeros(nt),
        ))

    merged = {k: np.concatenate([r[k] for r in rows], axis=0) for k in rows[0]}
    exp = ExposureData(eid=9999999, **merged)
    true_te_fp = np.concatenate(true_te_fp_list, axis=0)
    te = np.flatnonzero(exp.reserve)

    cfg = Rung2NonAffineConfig(
        sampling=0.7,
        lanczos_a=7,
        prior_scale_shape=1.0,
        prior_scale_size=1.0,
        kappa_fft=1.0,
        fft_eta=0.80,
        use_brighter_fatter=False,
        n_irls=1,
    )
    res = fit_rung2_nonaffine_exposure(exp, cfg)
    pred_te = res["pred_native_fp"][te]
    assert np.all(np.isfinite(pred_te))

    p0_te = np.asarray(
        render_lanczos_batch(
            jnp.broadcast_to(jnp.asarray(res["P0_mod"])[None], (len(te), 73, 73)),
            jnp.asarray(exp.offsets_fp[te]), samp, n_nat, 7,
        )
    )
    l2_rel_pred = np.linalg.norm((pred_te - true_te_fp).reshape(len(te), -1), axis=1) / np.linalg.norm(
        true_te_fp.reshape(len(te), -1), axis=1
    )
    l2_rel_p0 = np.linalg.norm((p0_te - true_te_fp).reshape(len(te), -1), axis=1) / np.linalg.norm(
        true_te_fp.reshape(len(te), -1), axis=1
    )
    assert float(np.median(l2_rel_pred)) < 0.025
    assert float(np.median(l2_rel_pred)) < 0.25 * float(np.median(l2_rel_p0))

    top_te = np.array([R.is_top_ccd(int(c)) for c in exp.ccd[te]])
    assert float(np.median(l2_rel_pred[top_te])) < 0.03
    assert float(np.median(l2_rel_pred[~top_te])) < 0.03

    g1_t, g2_t, T_t = [np.asarray(x) for x in jax_adaptive_moments(jnp.asarray(true_te_fp))]
    g1_p, g2_p, T_p = [np.asarray(x) for x in jax_adaptive_moments(jnp.asarray(pred_te))]
    assert float(np.sqrt(np.mean((g1_p - g1_t) ** 2))) < 3e-3
    assert float(np.sqrt(np.mean((g2_p - g2_t) ** 2))) < 3e-3
    assert float(np.sqrt(np.mean(((T_p - T_t) / T_t) ** 2))) < 8e-3

    true_odd_c = np.stack([
        0.5 * (_true_mod_fp(exp.fx[i], exp.fy[i], int(exp.ccd[i])) - _true_mod_fp(exp.fx[i], exp.fy[i], int(exp.ccd[i]))[::-1, ::-1])
        for i in te
    ], axis=0)
    psi_te = R.ortho_design(exp.u_fp[te], exp.v_fp[te])
    L40 = res["L_glob_40"]
    pred_mod_c = np.einsum("nm,nmij->nij", psi_te, L40[exp.ccd[te]])
    pred_odd_c = 0.5 * (pred_mod_c - pred_mod_c[:, ::-1, ::-1])
    odd_r2 = 1.0 - np.sum((pred_odd_c - true_odd_c) ** 2) / np.sum(true_odd_c ** 2)
    assert odd_r2 > 0.75, f"Non-affine odd-parity (coma+trefoil) R^2 too low: {odd_r2:.3f}"

    # Half of the fitted stars wider than the PSF, as pairs are: they widen it, and much less once they are marked
    # as not certainly single. What is left comes through the first stage's image, which every star makes.
    pair = ~exp.reserve & (np.arange(exp.n_stars) % 2 == 0)
    vignets = exp.vignets.copy()
    for axis in (1, 2):
        vignets[pair] = convolve1d(vignets[pair], [0.02, 0.96, 0.02], axis=axis)
    wider = {}
    for name, single in (("taken for single", np.ones_like(pair)), ("marked", ~pair)):
        fit = fit_rung2_nonaffine_exposure(replace(exp, vignets=vignets, single=single), cfg)
        T_f = np.asarray(jax_adaptive_moments(jnp.asarray(fit["pred_native_fp"][te]))[2])
        wider[name] = float(np.mean(np.log(T_f / T_p)))
        assert set(fit["train_idx"]) >= set(np.flatnonzero(pair))
    assert wider["taken for single"] > 0.01
    assert abs(wider["marked"]) < 0.6 * wider["taken for single"]


def test_flux_linear_bf_asymptote_and_sparse_empty_ccds():
    rng = np.random.default_rng(108)
    ccd_specs = [(0, 45, 8), (1, 45, 8), (2, 3, 6), (10, 45, 8), (11, 0, 6), (22, 45, 8)]
    n_nat = 51
    samp = 0.7
    bf_norm = 0.4 * np.log(10.0)
    bf_slope_true = -0.0045

    rows = []
    true_te_zero_T = []
    true_te_star_T = []
    for c, n_tr, n_te in ccd_specs:
        top = R.is_top_ccd(c)
        sign = -1.0 if top else 1.0
        cx, cy = R.ccd_center_fp(c)
        nt = n_tr + n_te
        x_ccd = rng.uniform(150.0, 1900.0, size=nt)
        y_ccd = rng.uniform(150.0, 4450.0, size=nt)
        pos_ccd = np.column_stack([x_ccd, y_ccd])
        off_ccd = rng.uniform(-0.45, 0.45, size=(nt, 2))
        u_loc, v_loc = R.ccd_coordinates(pos_ccd)
        u_fp, v_fp = sign * u_loc, sign * v_loc
        fx = cx + u_fp * R.LX
        fy = cy + v_fp * R.LY

        mag = rng.uniform(18.2, 22.2, size=nt)
        flux = 6e4 * np.power(10.0, -0.4 * (mag - 20.0))
        x_bf = (1.0 - np.power(10.0, -0.4 * (mag - 20.0))) / bf_norm
        x_bf_zero = 1.0 / bf_norm

        mods_fp = []
        t_zero_c = []
        t_star_c = []
        for i in range(nt):
            xn = (fx[i] - 1024.5) / 1e4
            yn = (fy[i] + 200.0) / 1e4
            fwhm_base = 2.8 * np.exp(0.5 * (0.04 * xn - 0.03 * yn))
            dlnT_star = bf_slope_true * (x_bf[i] - x_bf_zero)
            m_star = _moffat_with_nonaffine(
                73, samp, fwhm_nat=fwhm_base * np.exp(0.5 * dlnT_star),
                beta=3.0, g1=0.03 * xn, g2=-0.02 * yn,
            )
            m_zero = _moffat_with_nonaffine(
                73, samp, fwhm_nat=fwhm_base, beta=3.0, g1=0.03 * xn, g2=-0.02 * yn,
            )
            mods_fp.append(m_star)
            if i >= n_tr:
                st_z = render_lanczos_batch(jnp.asarray(m_zero)[None], jnp.zeros((1, 2)), samp, n_nat, 7)
                st_s = render_lanczos_batch(jnp.asarray(m_star)[None], jnp.zeros((1, 2)), samp, n_nat, 7)
                t_zero_c.append(float(jax_adaptive_moments(st_z)[2][0]))
                t_star_c.append(float(jax_adaptive_moments(st_s)[2][0]))

        mods_fp = np.stack(mods_fp, axis=0)
        mods_loc = mods_fp[:, ::-1, ::-1] if top else mods_fp
        st_loc = np.asarray(
            render_lanczos_batch(jnp.asarray(mods_loc), jnp.asarray(off_ccd), samp, n_nat, 7)
        )
        sky_std = 6.0
        gain = 1.6
        var_pix = sky_std**2 + np.maximum(flux[:, None, None] * st_loc, 0.0) / gain
        vig_loc = flux[:, None, None] * st_loc + rng.normal(0.0, np.sqrt(var_pix))
        snr = flux / np.sqrt(np.sum(var_pix * (st_loc**2) / np.maximum(np.sum(st_loc**2, axis=(1, 2), keepdims=True), 1e-12), axis=(1, 2)))

        vig_fp = vig_loc[:, ::-1, ::-1].copy() if top else vig_loc.copy()
        off_fp = -off_ccd if top else off_ccd.copy()
        res_flag = np.zeros(nt, dtype=bool)
        res_flag[n_tr:] = True
        true_te_zero_T.extend(t_zero_c)
        true_te_star_T.extend(t_star_c)

        rows.append(dict(
            vignets=vig_fp.astype(np.float32),
            masks=np.ones((nt, n_nat, n_nat), dtype=bool),
            sky_std=np.full(nt, sky_std, dtype=np.float64),
            gain=np.full(nt, gain, dtype=np.float64),
            offsets_fp=off_fp,
            pos_ccd=pos_ccd,
            u_fp=u_fp,
            v_fp=v_fp,
            fx=fx,
            fy=fy,
            xa=fx * ARCMIN,
            ya=fy * ARCMIN,
            ccd=np.full(nt, c, dtype=np.int32),
            reserve=res_flag,
            acc=np.ones(nt, dtype=bool),
            snr=snr,
            mag=mag,
            ra=np.zeros(nt),
            dec=np.zeros(nt),
        ))

    merged = {k: np.concatenate([r[k] for r in rows], axis=0) for k in rows[0]}
    exp = ExposureData(eid=9999998, **merged)
    te = np.flatnonzero(exp.reserve)
    true_te_zero_T = np.asarray(true_te_zero_T)
    true_te_star_T = np.asarray(true_te_star_T)

    cfg_star = Rung2NonAffineConfig(use_brighter_fatter=True, eval_bf_at_star_flux=True, bf_2d_stage1=False)
    res_star = fit_rung2_nonaffine_exposure(exp, cfg_star)
    cfg_faint = Rung2NonAffineConfig(use_brighter_fatter=True, eval_bf_at_star_flux=False, bf_2d_stage1=False)
    res_faint = fit_rung2_nonaffine_exposure(exp, cfg_faint)

    assert abs(res_star["bf_slopes_3"][2] - bf_slope_true) < 1.2e-3, f"bf_slope_T={res_star['bf_slopes_3'][2]}"

    pred_s = res_star["pred_native_fp"][te]
    pred_f = res_faint["pred_native_fp"][te]
    assert np.all(np.isfinite(pred_s)) and np.all(np.isfinite(pred_f))
    _, _, T_pred_s = [np.asarray(x) for x in jax_adaptive_moments(jnp.asarray(pred_s))]
    _, _, T_pred_f = [np.asarray(x) for x in jax_adaptive_moments(jnp.asarray(pred_f))]
    assert abs(float(np.median((T_pred_s - true_te_star_T) / true_te_star_T))) < 3e-3
    assert abs(float(np.median((T_pred_f - true_te_zero_T) / true_te_zero_T))) < 3e-3

    cov = res_star["pred_theta_cov"]
    assert cov.shape == (len(te), 3, 3)
    assert np.all(np.isfinite(cov))
    eigs = np.linalg.eigvalsh(0.5 * (cov + np.swapaxes(cov, -1, -2)))
    assert float(np.min(eigs)) > 0.0
    empty_mask = exp.ccd[te] == 11
    dense_mask = exp.ccd[te] == 10
    assert float(np.mean(np.trace(cov[empty_mask], axis1=1, axis2=2))) > float(
        np.mean(np.trace(cov[dense_mask], axis1=1, axis2=2))
    )
    assert np.all(np.isfinite(res_star["loo_resid"])) and np.all(np.isfinite(res_star["loo_psf_cov"]))


def test_rung2_nonaffine_chromatic_and_standalone_psf_interpsfex_roundtrip(tmp_path):
    """End-to-end Stack-5 unified verification:
    1. The fit reads star catalogues and their Gaia colours, fits 40-CCD non-affine + 12-param
       chromatic, and emits .psf files readable directly by PSFExInterpolator.interpsfex.
    2. Both star-colour-fitted (JPSF_RBL=0) and no-star-colour (JPSF_RBL=REF_BLN_MEAN_PSF_STAR)
       header paths work cleanly.
    3. The stars' size grows with their flux, and the two zero-flux STAR_FIELD slots,
       of every star and without the held-out ones, both take that growth out.
    """
    import galsim
    from astropy.io import fits

    rng = np.random.default_rng(202619)
    n_nat = 51
    samp = 0.7
    fwhm_nat = 3.6
    g1_true, g2_true = 0.032, -0.021
    geom = observing_geometry(ha_deg=18.0, dec_deg=52.0)
    bf_size = -0.02  # d(ln T) per unit of the brighter-fatter coordinate

    def _write_star_cat(path, x, y, vig, snr, mag, ra, dec):
        cards = [
            "SIMPLE  =                    T",
            "GAIN    =                1.585",
            "DATASEC = '[33:2080,1:4612]'   ",
            "HA      = '+01:12:00.0'        ",
            "DEC_DEG =               52.000",
        ]
        imhead_cards = np.array(cards, dtype="S80")
        h1 = fits.BinTableHDU.from_columns(
            [fits.Column(name="Field Header Card", format=f"{80*len(cards)}A", dim=f"(80, {len(cards)})", array=[imhead_cards])],
            name="LDAC_IMHEAD",
        )
        cols = [
            fits.Column(name="XWIN_IMAGE", format="D", array=x),
            fits.Column(name="YWIN_IMAGE", format="D", array=y),
            fits.Column(name="X_IMAGE", format="D", array=x),
            fits.Column(name="Y_IMAGE", format="D", array=y),
            fits.Column(name="SNR_WIN", format="D", array=snr),
            fits.Column(name="MAG_AUTO", format="D", array=mag),
            fits.Column(name="XWIN_WORLD", format="D", array=ra),
            fits.Column(name="YWIN_WORLD", format="D", array=dec),
            fits.Column(name="VIGNET", format=f"{n_nat*n_nat}E", dim=f"({n_nat},{n_nat})", array=vig.astype(np.float32)),
        ]
        h2 = fits.BinTableHDU.from_columns(cols, name="LDAC_OBJECTS")
        fits.HDUList([fits.PrimaryHDU(), h1, h2]).writeto(path, overwrite=True)

    # Build 2 CCDs (top=4, bottom=22) with chromatic Moffat stars
    base_nat0 = np.asarray(
        render_lanczos_batch(
            jnp.asarray(_moffat_with_nonaffine(73, samp, fwhm_nat=fwhm_nat, g1=g1_true, g2=g2_true))[None],
            jnp.zeros((1, 2)), samp, n_nat, 4,
        )[0]
    )
    m0 = galsim.hsm.FindAdaptiveMom(galsim.Image(np.ascontiguousarray(base_nat0)))
    T_psf = float(2.0 * (m0.moments_sigma * 0.187) ** 2)

    train_paths, res_paths = [], []
    gaia = {"ra": [], "dec": [], "bp_rp": []}
    for ccd in (4, 22):
        n_tr, n_te = 36, 10
        nt = n_tr + n_te
        top = R.is_top_ccd(ccd)
        sign = -1.0 if top else 1.0
        cx, cy = R.ccd_center_fp(ccd)
        x = rng.uniform(140.0, 1900.0, size=nt)
        y = rng.uniform(140.0, 4450.0, size=nt)
        pos = np.column_stack([x, y])
        off_x = x - 1.0 - np.floor(x - 1.0 + 0.49999)
        off_y = y - 1.0 - np.floor(y - 1.0 + 0.49999)
        offs_ccd = np.column_stack([off_x, off_y])
        u_loc, v_loc = R.ccd_coordinates(pos)
        fx, fy = cx + sign * u_loc * R.LX, cy + sign * v_loc * R.LY
        mag = 20.0 + 1.5 * np.sin(np.arange(nt))
        bp_rp = rng.uniform(0.6, 2.6, size=nt)
        b_ln, v_dcr, _ = gaia_star_spectral_moments(bp_rp, mag_r=mag)
        ra, dec = 210.0 + x * 5.2e-5, 52.0 + 0.01 * ccd + y * 5.2e-5
        for key, column in (("ra", ra), ("dec", dec), ("bp_rp", bp_rp)):
            gaia[key].append(column)
        d3 = predict_physical_chromatic_moments(
            b_ln, v_dcr,
            geom["tan2_z"], geom["dcr_u1"], geom["dcr_u2"], T_psf,
            xa_arcmin=fx * ARCMIN, ya_arcmin=fy * ARCMIN,
            params=MEGACAM_CALIBRATED,
            g_psf=np.array([g1_true, g2_true]),
        )
        d3[:, 2] += bf_size * flux_linear_bf_coord(mag)
        mods_fp = np.stack([
            _moffat_with_nonaffine(
                73, samp, fwhm_nat=fwhm_nat * np.exp(0.5 * d3[i, 2]),
                g1=g1_true + d3[i, 0], g2=g2_true + d3[i, 1],
            )
            for i in range(nt)
        ], axis=0)
        mods_loc = mods_fp[:, ::-1, ::-1] if top else mods_fp
        st_loc = np.asarray(render_lanczos_batch(jnp.asarray(mods_loc), jnp.asarray(offs_ccd), samp, n_nat, 4))
        vig = 6e4 * st_loc + rng.normal(0.0, 6.0, size=st_loc.shape)
        snr = np.full(nt, 160.0)

        p_tr = str(tmp_path / f"star_split_ratio_90-2236653-{ccd}.fits")
        p_te = str(tmp_path / f"star_split_ratio_10-2236653-{ccd}.fits")
        for path, s in ((p_tr, slice(n_tr)), (p_te, slice(n_tr, nt))):
            _write_star_cat(path, x[s], y[s], vig[s], snr[s], mag[s], ra[s], dec[s])
        train_paths.append(p_tr)
        res_paths.append(p_te)
    gaia_cat = tmp_path / "gaia.npz"
    np.savez(gaia_cat, **{key: np.concatenate(columns) for key, columns in gaia.items()})

    # 1. With star colours + chromatic headers + interpsfex roundtrip
    out_dir = tmp_path / "psf_out"
    summary = run_standalone_rung2_exposure(
        train_paths, res_paths, out_dir, prior_mode="stack5", gaia_cat=str(gaia_cat))
    assert summary["status"] == "ok"
    assert summary["n_regularized"] == 2

    for ccd in (4, 22):
        psf_path = str(out_dir / f"star_split_ratio_90-2236653-{ccd}.psf")
        with fits.open(psf_path) as hdul:
            hdr = hdul[1].header
            assert hdr["PSFREG_P"] == "stack5"
            assert hdr["JPSF_MOD"] == "rung2_nonaffine"
            assert hdr["JPSF_CM"] == "phys_prior"
            assert hdr["JPSF_RBL"] == pytest.approx(0.0, abs=1e-6)
            assert np.isfinite(hdr["JPSF_TZ2"])
            assert hdr["JPSF_G1"] == pytest.approx(g1_true, abs=4e-3)
            assert hdr["JPSF_G2"] == pytest.approx(g2_true, abs=4e-3)
            assert "STAR_FIELD" in hdul and "STAR_FIELD_STAMPS" in hdul
            sf_data = np.asarray(hdul["STAR_FIELD"].data, dtype=np.float64)
            sf_stamps = np.asarray(hdul["STAR_FIELD_STAMPS"].data, dtype=np.float64)
            assert sf_data.shape == (4, 4, 19, 9)
            assert sf_stamps.shape[0] == 4
            np.testing.assert_allclose(sf_data[0, 3] - sf_data[1, 3], BF_X_FAINT, atol=1e-10)
            # Slot 2 is slot 0 moved from zero flux to slot 1's magnitude
            np.testing.assert_array_equal(sf_data[2, 3], sf_data[1, 3])
            for row, card in ((0, "JPSF_BG1"), (2, "JPSF_BFT")):
                np.testing.assert_allclose(
                    sf_data[0, row] - sf_data[2, row], BF_X_FAINT * hdr[card], atol=2e-6
                )
            # Slot 3 is slot 1, the fit without the held-out stars, moved from the
            # reference magnitude to zero flux: by the same amount all over the CCD
            np.testing.assert_array_equal(sf_data[3, 3], sf_data[0, 3])
            shift = sf_data[3, :3] - sf_data[1, :3]
            np.testing.assert_allclose(shift, shift[:, :1, :1] * np.ones((1, 19, 9)), atol=1e-7)
            for zero_flux, reference in ((0, 2), (3, 1)):
                np.testing.assert_allclose(
                    sf_data[zero_flux, 2] - sf_data[reference, 2],
                    BF_X_FAINT * bf_size, rtol=0.3)

        # Read directly through PSFExInterpolator.interpsfex!
        interp = PSFExInterpolator(
            dotpsf_path=psf_path,
            galcat_path=train_paths[0],
            output_path=str(out_dir),
            img_number=f"-2236653-{ccd}",
            w_log=logging.getLogger("test_nonaffine_rt"),
            star_thresh=10,
            chi2_thresh=10.0,
        )
        pos_test = np.array([[1024.5, 2306.5], [600.0, 1200.0]])
        stamps_out = interp.interpsfex(psf_path, pos_test, offsets=np.zeros((2, 2)), star_field_slot=1)
        assert isinstance(stamps_out, np.ndarray) and stamps_out.shape == (2, 51, 51)
        m = galsim.hsm.FindAdaptiveMom(galsim.Image(np.ascontiguousarray(stamps_out[0])))
        assert abs(m.observed_shape.g1 - g1_true) < 4e-3
        assert abs(m.observed_shape.g2 - g2_true) < 4e-3

    # 2. Without star colours the stored PSF is the mean star's: JPSF_RBL == REF_BLN_MEAN_PSF_STAR
    out_mean = tmp_path / "psf_mean_star"
    run_standalone_rung2_exposure(train_paths, res_paths, out_mean, prior_mode="stack5")
    hdr = fits.getheader(out_mean / "star_split_ratio_90-2236653-22.psf", 1)
    assert hdr["JPSF_RBL"] == pytest.approx(REF_BLN_MEAN_PSF_STAR, abs=1e-5)


def test_leftover_sky_is_taken_off_each_star():
    """A sky level of each star's own is removed to its noise, with a faint
    neighbour's light in the outskirts and masked pixels left out. The star's
    own light in the outskirts, 1e-5 of its flux per pixel, stays."""
    rng = np.random.default_rng(4)
    n, sigma = 200, 5.0
    model = _moffat_with_nonaffine()
    offsets = rng.uniform(-0.45, 0.45, (n, 2))
    psf = np.asarray(render_lanczos_batch(jnp.asarray(np.broadcast_to(model, (n, *model.shape))), jnp.asarray(offsets), 0.7, 51, 7))
    flux = 10 ** rng.uniform(4.0, 5.3, n)
    g = np.arange(51) - 25
    clean = flux[:, None, None] * (psf + 1e-5 * (np.hypot(g[None, :], g[:, None]) > 18.0))
    clean = clean + rng.normal(0.0, 1.0, clean.shape) * np.sqrt(sigma**2 + clean.clip(0) / 1.6)
    sky = rng.uniform(-1.0, 1.0, n)
    vignets = clean + sky[:, None, None]
    vignets[:, 2:6, 2:6] += 80.0
    masks = np.ones((n, 51, 51), bool)
    masks[:, 40:44, :9] = False
    vignets[~masks] = 0.0
    x, y = rng.uniform(200, 1800, n), rng.uniform(200, 4400, n)
    exp = ExposureData(
        eid=0, vignets=vignets.astype(np.float32), masks=masks, sky_std=np.full(n, sigma), gain=np.full(n, 1.6),
        offsets_fp=offsets, pos_ccd=np.column_stack([x, y]), u_fp=np.zeros(n), v_fp=np.zeros(n),
        fx=x, fy=y, xa=x * ARCMIN, ya=y * ARCMIN, ccd=np.zeros(n, np.int32), reserve=np.zeros(n, bool),
        acc=np.ones(n, bool), snr=flux / 60.0, mag=30.0 - 2.5 * np.log10(flux), ra=x, dec=y,
    )
    out = without_leftover_sky(exp, Rung2NonAffineConfig(), np.ones(n, bool))
    removed = (exp.vignets - out.vignets)[:, 25, 25]
    # ~1,500 pixels of noise 5: 0.13 per star; the scatter of the sky leaves 0.8e-6 in the slope
    assert np.abs(np.mean(removed - sky)) < 0.08
    assert np.std(removed - sky) < 0.25
    assert np.abs(np.polyfit(flux, removed - sky, 1)[0]) < 2.5e-6
    assert np.all(out.vignets[~masks] == 0.0)


def test_leftover_sky_falls_back_when_few_stars_have_unmasked_outskirts():
    """An exposure where almost every star has masked outskirts does not crash
    the wing-slope line fit and still subtracts each unmasked star's sky."""
    rng = np.random.default_rng(17)
    n, sigma = 20, 5.0
    model = _moffat_with_nonaffine()
    offsets = rng.uniform(-0.45, 0.45, (n, 2))
    psf = np.asarray(
        render_lanczos_batch(
            jnp.asarray(np.broadcast_to(model, (n, *model.shape))),
            jnp.asarray(offsets), 0.7, 51, 7,
        )
    )
    flux = 10 ** rng.uniform(4.0, 5.0, n)
    sky = np.full(n, 2.0)
    vignets = flux[:, None, None] * psf + sky[:, None, None] + rng.normal(0.0, sigma, (n, 51, 51))
    g = np.arange(51) - 25
    outskirts = np.hypot(g[None, :], g[:, None]) > 18.0
    masks = np.ones((n, 51, 51), bool)
    # Mask the outskirts of 19 of 20 stars so fewer than 2 stars have sky pixels.
    masks[:19, outskirts] = False
    vignets[~masks] = 0.0
    x, y = rng.uniform(200, 1800, n), rng.uniform(200, 4400, n)
    exp = ExposureData(
        eid=0, vignets=vignets.astype(np.float32), masks=masks, sky_std=np.full(n, sigma), gain=np.full(n, 1.6),
        offsets_fp=offsets, pos_ccd=np.column_stack([x, y]), u_fp=np.zeros(n), v_fp=np.zeros(n),
        fx=x, fy=y, xa=x * ARCMIN, ya=y * ARCMIN, ccd=np.zeros(n, np.int32), reserve=np.zeros(n, bool),
        acc=np.ones(n, bool), snr=flux / 60.0, mag=30.0 - 2.5 * np.log10(flux), ra=x, dec=y,
    )
    out = without_leftover_sky(exp, Rung2NonAffineConfig(), np.ones(n, bool))
    assert np.all(np.isfinite(out.vignets))
    assert np.all(out.vignets[~masks] == 0.0)
    # Masked-outskirts stars keep their core unchanged (sky=0, wing=0); the lone
    # unmasked star has its 2 ADU sky removed.
    np.testing.assert_array_equal(out.vignets[:19, 25, 25], exp.vignets[:19, 25, 25])
    assert abs((exp.vignets[19, 25, 25] - out.vignets[19, 25, 25]) - 2.0) < 0.6


def test_bf_fits_size_slope_only():
    """Stage-2 brighter-fatter fits only the per-exposure size slope bf_T and holds
    the ellipticity slopes (bf_g1, bf_g2) at zero, with or without a colour term."""
    from shapepipe.modules.jax_psf_package.gp_kernel import solve_stage2_fisher_gp

    rng = np.random.default_rng(7)
    n_tr, n_te = 240, 20
    ccd_tr = rng.integers(0, 4, size=n_tr, dtype=np.int32)
    ccd_te = np.zeros(n_te, dtype=np.int32)
    xy_tr = rng.uniform(-10.0, 10.0, size=(n_tr, 2))
    xy_te = rng.uniform(-10.0, 10.0, size=(n_te, 2))
    poly_tr = np.ones((n_tr, 1), dtype=np.float64)
    poly_te = np.ones((n_te, 1), dtype=np.float64)
    modes_tr = np.zeros((n_tr, 6), dtype=np.float64)
    modes_te = np.zeros((n_te, 6), dtype=np.float64)
    modes_tr[:, 0] = 1.0
    modes_te[:, 0] = 1.0
    geom_tr = dict(poly=poly_tr, modes=modes_tr, xy=xy_tr, ccd=ccd_tr)
    geom_te = dict(poly=poly_te, modes=modes_te, xy=xy_te, ccd=ccd_te)

    mag_tr = rng.uniform(18.5, 21.8, size=n_tr)
    x_bf = flux_linear_bf_coord(mag_tr)
    true_bf_t = -0.0025
    F3_tr = np.broadcast_to(np.diag([1e5, 1e5, 1e4]), (n_tr, 3, 3)).copy()
    theta_true = np.column_stack([
        0.001 * x_bf + rng.normal(0.0, 0.005, size=n_tr),
        -0.001 * x_bf + rng.normal(0.0, 0.005, size=n_tr),
        true_bf_t * x_bf + rng.normal(0.0, 0.004, size=n_tr),
    ])
    h3_tr = np.einsum("nij,nj->ni", F3_tr, theta_true)
    base_theta_tr = np.zeros((n_tr, 3), dtype=np.float64)
    chi2_tr = np.ones(n_tr, dtype=np.float64)

    for chrom_tr in (np.zeros((n_tr, 3), dtype=np.float64), None):
        res = solve_stage2_fisher_gp(
            geom_tr_raw=geom_tr, geom_te_raw=geom_te,
            F3_tr=F3_tr, h3_tr=h3_tr, base_theta_tr=base_theta_tr,
            chi2_tr=chi2_tr, mag_tr=mag_tr, cov_idx=np.arange(5, dtype=np.int32),
            use_brighter_fatter=True, chrom_shift_tr=chrom_tr,
        )
        assert res["bf_slopes_3"][0] == 0.0
        assert res["bf_slopes_3"][1] == 0.0
        assert abs(res["bf_slopes_3"][2] - true_bf_t) < 6e-4


def test_a_chip_keeps_the_slope_of_its_psf_size():
    """Chips across which ln(PSF area) runs by +-0.015, one each way, keep at least three
    quarters of that slope with 20 stars a chip."""
    from shapepipe.modules.jax_psf_package import gp_kernel
    from shapepipe.modules.psfex_reg_package import psfex_reg as R

    rng = np.random.default_rng(0)
    slope = 0.015

    def geometry(ccd, u, v):
        xy = np.column_stack([(ccd % 4) * 6.5 + 3.2 * u, (ccd // 4) * 14.5 + 7.2 * v])
        return dict(poly=np.full((len(u), 1), 0.02), modes=R.ortho_design(u, v), xy=xy, ccd=ccd)

    ccd = np.repeat(np.arange(8, dtype=np.int32), 20)
    n = len(ccd)
    u, v = rng.uniform(-1, 1, (2, n))
    theta = rng.normal(0.0, [0.005, 0.005, 0.0038], size=(n, 3))
    theta[:, 2] += slope * u * ((ccd == 5) * 1.0 - (ccd == 2))
    F3 = np.broadcast_to(np.diag([4e4, 4e4, 7e4]), (n, 3, 3)).copy()
    borders = geometry(np.array([5, 5, 2, 2], dtype=np.int32), np.array([-1.0, 1.0, 1.0, -1.0]), np.zeros(4))
    left5, right5, right2, left2 = gp_kernel.solve_stage2_fisher_gp(
        geom_tr_raw=geometry(ccd, u, v), geom_te_raw=borders, F3_tr=F3,
        h3_tr=np.einsum("nij,nj->ni", F3, theta), base_theta_tr=np.zeros((n, 3)),
        chi2_tr=np.ones(n), mag_tr=np.full(n, 20.0), cov_idx=np.arange(2, dtype=np.int32),
        use_brighter_fatter=False, chrom_shift_tr=None,
    )["pred_mean"][:, 2]
    assert (right5 - left5 + left2 - right2) / 4 > 0.75 * slope


def test_added_size_offset_bins_anchors_zero_point_to_golden_stars():
    """Free per-magnitude-bin size offsets absorb a size bias on added (~single)
    stars while keeping the predicted PSF size anchored to golden stars."""
    from shapepipe.modules.jax_psf_package.gp_kernel import solve_stage2_fisher_gp
    from shapepipe.modules.jax_psf_package.pixel_field import ADDED_SIZE_OFFSET_BINS

    rng = np.random.default_rng(19)
    n_gold, n_add, n_te = 120, 180, 20
    n_tr = n_gold + n_add
    single = np.r_[np.ones(n_gold, dtype=bool), np.zeros(n_add, dtype=bool)]
    ccd_tr = rng.integers(0, 4, size=n_tr, dtype=np.int32)
    ccd_te = np.zeros(n_te, dtype=np.int32)
    xy_tr = rng.uniform(-10.0, 10.0, size=(n_tr, 2))
    xy_te = rng.uniform(-10.0, 10.0, size=(n_te, 2))
    modes_tr = np.zeros((n_tr, 6), dtype=np.float64)
    modes_te = np.zeros((n_te, 6), dtype=np.float64)
    modes_tr[:, 0] = 1.0
    modes_te[:, 0] = 1.0
    geom_tr = dict(poly=np.ones((n_tr, 1)), modes=modes_tr, xy=xy_tr, ccd=ccd_tr)
    geom_te = dict(poly=np.ones((n_te, 1)), modes=modes_te, xy=xy_te, ccd=ccd_te)

    mag_tr = np.r_[rng.uniform(18.5, 21.5, n_gold), rng.uniform(22.05, 22.95, n_add)]
    F3_tr = np.broadcast_to(np.diag([5e4, 5e4, 3e4]), (n_tr, 3, 3)).copy()
    injected_bias = 0.030
    theta = rng.normal(0.0, [0.004, 0.004, 0.004], size=(n_tr, 3))
    theta[~single, 2] += injected_bias
    h3_tr = np.einsum("nij,nj->ni", F3_tr, theta)

    res = solve_stage2_fisher_gp(
        geom_tr_raw=geom_tr,
        geom_te_raw=geom_te,
        F3_tr=F3_tr,
        h3_tr=h3_tr,
        base_theta_tr=np.zeros((n_tr, 3)),
        chi2_tr=np.ones(n_tr),
        mag_tr=mag_tr,
        cov_idx=np.arange(5, dtype=np.int32),
        use_brighter_fatter=False,
        chrom_shift_tr=None,
        single_tr=single,
        added_size_offset_bins=ADDED_SIZE_OFFSET_BINS,
    )
    # Bins 3 (22.0-22.5) and 4 (22.5-23.0) recover the injected +0.030 offset,
    # while predicted PSF size at test positions stays anchored near 0.
    assert abs(res["added_size_offsets"][3] - injected_bias) < 0.005
    assert abs(res["added_size_offsets"][4] - injected_bias) < 0.005
    assert abs(float(np.mean(res["pred_mean"][:, 2]))) < 0.003


def test_cap_stars_per_ccd_golden_first_and_mag_chi2():
    """Golden-first capping never drops golden stars below the cap and fills the
    remainder with added stars deterministically."""
    from shapepipe.modules.jax_psf_package.pixel_field import (
        cap_stars_per_ccd_golden_first,
        mag_calibrated_chi2_pass,
    )

    ccd = np.zeros(260, dtype=np.int32)
    gold = np.arange(260) < 80
    keep = np.ones(260, dtype=bool)
    capped = cap_stars_per_ccd_golden_first(2086537, ccd, keep, gold, max_per_ccd=200)
    assert int(np.sum(capped)) == 200
    assert np.all(capped[gold])
    assert int(np.sum(capped & ~gold)) == 120

    # Magnitude-calibrated chi2 tracks brighter stars having higher model-floor chi2.
    rng = np.random.default_rng(42)
    mag = np.r_[rng.uniform(18.0, 18.5, 40), rng.uniform(21.5, 22.5, 40), [18.2, 22.0]]
    chi2 = np.r_[rng.normal(2.5, 0.2, 40), rng.normal(1.0, 0.1, 40), [3.0, 3.0]]
    ref = np.arange(len(mag)) < 80
    ok = mag_calibrated_chi2_pass(mag, chi2, ref)
    assert ok[-2] and not ok[-1]
