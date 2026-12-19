"""Seeded property & physics invariant tests for the chromatic JAX pixel PSF layer."""

import os

import numpy as np
import pytest

jax = pytest.importorskip("jax")
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)

from shapepipe.modules.jax_psf_package.chromatic import (
    BPZ_TABLE_LAM0_NM,
    LAM_REF_NM,
    MEGACAM_CALIBRATED_PHYS,
    REF_BLN_MEAN_PSF_STAR,
    REF_VDCR_MEAN_PSF_STAR,
    V_DCR_REF_ARCSEC2,
    ChromaticConfig,
    PhysicalChromaticParams,
    apply_chromatic_psf_shift,
    evaluate_chromatic_from_header,
    fit_joint_bf_and_chromatic_3,
    maunakea_refraction_arcsec,
    observing_geometry,
    predict_physical_chromatic_moments,
    spectral_moments_from_bpz,
    spectral_moments_from_colours,
    spectral_moments_from_powerlaw_gi,
    spectral_moments_from_sed,
)
from shapepipe.modules.jax_psf_package.data import ExposureData
from shapepipe.modules.jax_psf_package.render import render_lanczos_batch
from shapepipe.modules.jax_psf_package.rung1_fisher import (
    Rung1Config,
    fit_rung1_exposure,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R


def _make_moffat(n=73, fwhm=4.5, beta=3.0, g1=0.0, g2=0.0):
    yy, xx = np.mgrid[:n, :n]
    x = (xx - n // 2).astype(float)
    y = (yy - n // 2).astype(float)
    sc = 1.0 / np.sqrt(max(1.0 - g1 * g1 - g2 * g2, 0.25))
    xs = sc * ((1.0 - g1) * x - g2 * y)
    ys = sc * (-g2 * x + (1.0 + g1) * y)
    alpha = fwhm / (2.0 * np.sqrt(2.0 ** (1.0 / beta) - 1.0))
    img = (1.0 + (xs * xs + ys * ys) / (alpha * alpha)) ** (-beta)
    return img / img.sum()


def test_maunakea_refraction_matches_galsim_dcr():
    galsim = pytest.importorskip("galsim")
    lams = np.array([560.0, 600.0, 644.2, 680.0, 720.0])
    for z_deg in (20.0, 45.0, 60.0):
        got = maunakea_refraction_arcsec(lams, zenith_deg=z_deg)
        ref = np.array([
            galsim.dcr.get_refraction(
                float(l), z_deg * galsim.degrees,
                pressure=61.5, temperature=275.0, H2O_pressure=0.2,
            ) * (galsim.radians / galsim.arcsec)
            for l in lams
        ])
        assert np.max(np.abs(got - ref)) < 1e-11


def test_spectral_moments_powerlaw_and_two_color_sensitivity():
    wave = np.linspace(500.0, 780.0, 400)
    for gi in (0.2, 0.8, 1.5, 2.4):
        m_lut = spectral_moments_from_powerlaw_gi(gi)
        beta = -2.0 + gi / (2.5 * np.log10(770.0 / 475.0))
        m_sed = spectral_moments_from_sed(wave, (wave / 640.0) ** beta)
        assert abs(float(m_lut["lam_eff_nm"]) - m_sed["lam_eff_nm"]) < 0.05
        assert abs(float(m_lut["b_ln"]) - m_sed["b_ln"]) < 1e-4
        assert abs(float(m_lut["v_dcr_45"]) - m_sed["v_dcr_45"]) < 5e-6

    m_blue = spectral_moments_from_powerlaw_gi(0.4)
    m_red = spectral_moments_from_powerlaw_gi(2.0)
    assert float(m_blue["b_ln"]) > float(m_red["b_ln"])
    assert float(m_blue["v_dcr_45"]) > float(m_red["v_dcr_45"])

    m_2c = spectral_moments_from_colours(
        g_r=np.array([1.2, 0.6]),
        r_i=np.array([0.3, 0.9]),
    )
    assert m_2c["lam_eff_nm"][1] > m_2c["lam_eff_nm"][0] + 1.2
    assert m_2c["b_ln"][1] < m_2c["b_ln"][0] - 0.002


def test_bpz_zero_point_shift_and_mean_psf_star_zero_shift_invariant(tmp_path):
    """Scientific invariant:
    1. spectral_moments_from_bpz converts 640 nm table b_ln to chromatic.py's 644.20 nm
       zero-point by adding +ln(644.20 / 640.0) = +0.006541.
    2. evaluate_chromatic_from_header produces EXACT ZERO chromatic shift for an object
       matching the stored PSF's reference spectral moments (JPSF_RBL, JPSF_RVD) — both
       when star colours were attached (JPSF_RBL=0) and when no star colours were attached
       (JPSF_RBL=REF_BLN_MEAN_PSF_STAR, JPSF_RVD=REF_VDCR_MEAN_PSF_STAR).
    """
    z_grid = np.linspace(0.0, 2.0, 21)
    t_grid = np.linspace(1.0, 6.0, 11)
    # Synthetic table where lam_eff == 644.20 nm everywhere -> b_ln_640 = ln(640/644.20)
    expected_shift = np.log(LAM_REF_NM / BPZ_TABLE_LAM0_NM)
    b_ln_640 = np.full((len(z_grid), len(t_grid)), -expected_shift, dtype=np.float64)
    v_dcr_tab = np.full((len(z_grid), len(t_grid)), V_DCR_REF_ARCSEC2, dtype=np.float64)
    lam_tab = np.full((len(z_grid), len(t_grid)), LAM_REF_NM, dtype=np.float64)
    tab_path = tmp_path / "bpz_syn.npz"
    np.savez(
        tab_path,
        z_grid=z_grid,
        tb_grid=t_grid,
        b_ln=b_ln_640,
        V_dcr=v_dcr_tab,
        lam_eff=lam_tab,
    )

    got = spectral_moments_from_bpz(
        np.array([0.5, 1.2, np.nan]),
        np.array([2.5, 4.0, 3.0]),
        str(tab_path),
    )
    assert got["valid"][0] and got["valid"][1] and (not got["valid"][2])
    # Converting 640 nm table to 644.20 nm brings lam_eff=644.20 nm to exact b_ln == 0.0!
    np.testing.assert_allclose(got["b_ln"][:2], 0.0, atol=1e-12)
    np.testing.assert_allclose(got["v_dcr_45"][:2], V_DCR_REF_ARCSEC2, atol=1e-12)

    # Also verify against the real staged calibrated BPZ table when present on Narval
    real_bpz = "/scratch/cdaley/jax-psf-pack/bpz_sed_table_calibrated.npz"
    if os.path.exists(real_bpz):
        raw = np.load(real_bpz)
        out_real = spectral_moments_from_bpz(
            np.array([0.55, 0.90]), np.array([2.5, 4.2]), real_bpz
        )
        assert np.all(out_real["valid"])
        # Verify exact +ln(644.20 / 640.0) offset relative to raw table at exact grid node
        iz = int(np.argmin(np.abs(raw["z_grid"] - 0.55)))
        it = int(np.argmin(np.abs(raw["tb_grid"] - 2.5)))
        out_node = spectral_moments_from_bpz(
            np.array([float(raw["z_grid"][iz])]),
            np.array([float(raw["tb_grid"][it])]),
            real_bpz,
        )
        assert abs(float(out_node["b_ln"][0]) - (float(raw["b_ln"][iz, it]) + expected_shift)) < 1e-12

    # Zero-shift invariant in evaluate_chromatic_from_header for both header modes
    for rbl, rvd in (
        (0.0, V_DCR_REF_ARCSEC2),
        (REF_BLN_MEAN_PSF_STAR, REF_VDCR_MEAN_PSF_STAR),
    ):
        hdr = {
            "JPSF_CM": "phys_prior",
            "JPSF_TZ2": 0.45,
            "JPSF_DU1": -0.7,
            "JPSF_DU2": 0.714143,
            "JPSF_TPS": 0.16,
            "JPSF_CDT": 0.05,
            "JPSF_CG1": -0.002,
            "JPSF_CG2": 0.001,
            "JPSF_RBL": rbl,
            "JPSF_RVD": rvd,
        }
        pos_test = np.array([[400.0, 1200.0], [1024.5, 2306.5], [1700.0, 3800.0]])
        d3_zero = evaluate_chromatic_from_header(
            hdr,
            b_ln=np.full(3, rbl),
            v_dcr_45=np.full(3, rvd),
            ccd=22,
            pos_ccd=pos_test,
        )
        np.testing.assert_allclose(d3_zero, 0.0, atol=1e-14)

        # A bluer galaxy (b_ln = rbl + 0.01) gets positive dlnT shift!
        d3_blue = evaluate_chromatic_from_header(
            hdr,
            b_ln=np.array([rbl + 0.01]),
            v_dcr_45=np.array([rvd + 5e-4]),
            ccd=4,
            pos_ccd=np.array([[1024.5, 2306.5]]),
        )
        assert float(d3_blue[0, 2]) > 0.004


def test_observing_geometry_zenith_and_parallactic_parity():
    g0 = observing_geometry(ha_deg=0.0, dec_deg=50.0)
    assert abs(g0["zenith_deg"] - (50.0 - 19.825252)) < 1e-3
    assert abs(g0["dcr_u1"] - (-1.0)) < 1e-10
    assert abs(g0["dcr_u2"]) < 1e-10

    gp = observing_geometry(ha_deg=+30.0, dec_deg=50.0)
    gm = observing_geometry(ha_deg=-30.0, dec_deg=50.0)
    assert np.isclose(gp["tan2_z"], gm["tan2_z"], atol=1e-12)
    assert np.isclose(gp["dcr_u1"], gm["dcr_u1"], atol=1e-12)
    assert np.isclose(gp["dcr_u2"], -gm["dcr_u2"], atol=1e-12)
    assert abs(gp["dcr_u1"] ** 2 + gp["dcr_u2"] ** 2 - 1.0) < 1e-12


def test_joint_bf_chromatic_decoupling_and_eb_shrinkage():
    rng = np.random.default_rng(12345)
    N = 1200
    mag = rng.uniform(18.5, 22.0, size=N)
    x_bf = mag - 20.0
    gi = 1.4 + 0.55 * x_bf + rng.normal(0.0, 0.45, size=N)
    moms = spectral_moments_from_powerlaw_gi(gi)
    b_ln = moms["b_ln"]
    v_dcr = moms["v_dcr_45"]
    xa = rng.uniform(-30.0, 30.0, size=N)
    ya = rng.uniform(-30.0, 30.0, size=N)
    ccd = rng.integers(0, 40, size=N)

    geom = observing_geometry(ha_deg=25.0, dec_deg=52.0)
    T_psf = 0.16
    true_phys = PhysicalChromaticParams(p_see=0.625, dT_opt_arcsec2=0.02274, c_dcr_size=1.13, c_dcr_ellip=1.16)
    true_bf = np.array([1.1e-4, 0.0, -1.5e-3])
    true_opt_delta = np.array([-0.035, -0.018, +0.20])

    y_clean = (
        predict_physical_chromatic_moments(
            b_ln, v_dcr, geom["tan2_z"], geom["dcr_u1"], geom["dcr_u2"], T_psf, params=true_phys
        )
        + x_bf[:, None] * true_bf[None, :]
        + b_ln[:, None] * true_opt_delta[None, :]
    )
    sig = np.array([0.0025, 0.0025, 0.008])
    y_obs = y_clean + rng.normal(0.0, sig[None, :], size=(N, 3))
    y_obs[:24] += rng.normal(0.0, 0.15, size=(24, 3))

    w = np.broadcast_to(1.0 / (sig**2), (N, 3)).copy()
    cfg = ChromaticConfig(mode="phys_eb", phys=true_phys, fit_size_slope=True, fit_ellip_slopes=True, prior_sigma_g_slope=0.10)
    fit = fit_joint_bf_and_chromatic_3(
        y_obs, w, x_bf, np.ones(N, dtype=bool),
        b_ln, v_dcr, xa, ya, ccd,
        geom["tan2_z"], geom["dcr_u1"], geom["dcr_u2"], T_psf,
        use_bf=True, chrom_cfg=cfg, chrom_valid=np.ones(N, dtype=bool),
    )

    assert abs(fit["bf_slopes_3"][2] - true_bf[2]) < 9.0e-4
    assert abs(fit["bf_slopes_3"][0] - true_bf[0]) < 2.0e-4
    assert abs(fit["chrom_delta_coef"][0, 0] - true_opt_delta[0]) < 0.012
    assert abs(fit["chrom_delta_coef"][1, 0] - true_opt_delta[1]) < 0.012
    assert abs(fit["chrom_delta_coef"][2, 0] - true_opt_delta[2]) < 0.08

    N_sp = 40
    y_null = rng.normal(0.0, sig[None, :] * 3.0, size=(N_sp, 3))
    w_sp = np.broadcast_to(1.0 / ((sig * 3.0) ** 2), (N_sp, 3)).copy()
    fit_null = fit_joint_bf_and_chromatic_3(
        y_null, w_sp, x_bf[:N_sp], np.ones(N_sp, dtype=bool),
        b_ln[:N_sp], v_dcr[:N_sp], xa[:N_sp], ya[:N_sp], ccd[:N_sp],
        0.0, 0.0, 0.0, T_psf,
        use_bf=False, chrom_cfg=ChromaticConfig(mode="phys_eb", phys=PhysicalChromaticParams(0, 0, 0, 0), prior_sigma_g_slope=0.015),
        chrom_valid=np.ones(N_sp, dtype=bool),
    )
    assert abs(fit_null["chrom_delta_coef"][0, 0]) < 0.015
    assert abs(fit_null["chrom_delta_coef"][1, 0]) < 0.015


def test_rung1_chromatic_switch_off_and_blue_galaxy_recovery():
    """End-to-end Rung 1 test on a 2-CCD (top + bottom) synthetic chromatic exposure."""
    import galsim

    rng = np.random.default_rng(202612)
    n_mod, n_nat, samp = 73, 51, 0.7
    fwhm_nat = 3.8
    base_mod = _make_moffat(n_mod, fwhm=fwhm_nat / samp, beta=3.2)
    base_mod /= float(np.sum(render_lanczos_batch(jnp.asarray(base_mod)[None], jnp.zeros((1, 2)), samp, n_nat, 3)))

    geom = observing_geometry(ha_deg=20.0, dec_deg=55.0)
    base_nat0 = np.asarray(render_lanczos_batch(jnp.asarray(base_mod)[None], jnp.zeros((1, 2)), samp, n_nat, 3)[0])
    m_base0 = galsim.hsm.FindAdaptiveMom(galsim.Image(np.ascontiguousarray(base_nat0)))
    T_psf = float(2.0 * (m_base0.moments_sigma * 0.187) ** 2)
    true_phys = PhysicalChromaticParams(
        p_see=0.78, dT_opt_arcsec2=0.010, dT_opt_x_arcsec2=0.041, dT_opt_y_arcsec2=0.034,
        c_dcr_size=1.13, c_dcr_ellip=1.00,
        M1_opt_arcsec2=-0.008, M1_opt_x_arcsec2=0.018,
        M2_opt_arcsec2=-0.002, M2_opt_x_arcsec2=-0.009, M2_opt_y_arcsec2=0.006,
    )

    rows = []
    ccd_info = {}
    for ccd in (4, 22):
        L_loc = np.zeros((6, n_mod, n_mod), dtype=np.float64)
        L_loc[0] = base_mod
        L_glob = R.local_to_global(L_loc, ccd)
        ccd_info[ccd] = dict(
            L_loc=L_loc, L_glob=L_glob, sampling=samp,
            star_field=None, star_field_stamps=None,
        )
        n_tr, n_te = 80, 30
        n_tot = n_tr + n_te
        x = rng.uniform(150.0, 1900.0, size=n_tot)
        y = rng.uniform(150.0, 4450.0, size=n_tot)
        pos = np.column_stack([x, y])
        off_fp = rng.uniform(-0.45, 0.45, size=(n_tot, 2))
        mag = rng.uniform(18.5, 21.8, size=n_tot)
        gi = np.concatenate([
            rng.uniform(0.6, 2.3, size=n_tr),
            rng.uniform(0.35, 0.75, size=n_te),
        ])
        u_loc, v_loc = R.ccd_coordinates(pos)
        sign = -1.0 if R.is_top_ccd(ccd) else 1.0
        u_fp, v_fp = sign * u_loc, sign * v_loc
        cx, cy = R.ccd_center_fp(ccd)
        fx, fy = cx + u_fp * R.LX, cy + v_fp * R.LY
        xa = fx * (0.187 / 60.0)
        ya = fy * (0.187 / 60.0)
        moms = spectral_moments_from_powerlaw_gi(gi)
        true_d3 = predict_physical_chromatic_moments(
            moms["b_ln"], moms["v_dcr_45"],
            geom["tan2_z"], geom["dcr_u1"], geom["dcr_u2"], T_psf,
            xa_arcmin=xa, ya_arcmin=ya,
            params=true_phys,
        )
        true_d3[:, 2] += -0.002 * (mag - 20.0)

        stamps = np.empty((n_tot, n_nat, n_nat), dtype=np.float64)
        for i in range(n_tot):
            m_i = _make_moffat(
                n_mod,
                fwhm=(fwhm_nat * np.exp(0.5 * true_d3[i, 2])) / samp,
                beta=3.2,
                g1=true_d3[i, 0],
                g2=true_d3[i, 1],
            )
            m_i /= float(np.sum(render_lanczos_batch(jnp.asarray(m_i)[None], jnp.zeros((1, 2)), samp, n_nat, 3)))
            stamps[i] = np.asarray(
                render_lanczos_batch(jnp.asarray(m_i)[None], jnp.asarray(off_fp[i : i + 1]), samp, n_nat, 3)[0]
            )

        flux = 8e4
        vig = (flux * stamps + rng.normal(0.0, 2.0, size=stamps.shape)).astype(np.float32)
        res_flag = np.zeros(n_tot, dtype=bool)
        res_flag[n_tr:] = True

        rows.append(dict(
            vignets=vig, masks=np.ones((n_tot, n_nat, n_nat), dtype=bool),
            sky_std=np.full(n_tot, 2.0), gain=np.full(n_tot, 1.6),
            offsets_fp=off_fp, offsets_ccd=off_fp * sign, pos_ccd=pos,
            u_fp=u_fp, v_fp=v_fp, fx=fx, fy=fy,
            xa=xa, ya=ya,
            ccd=np.full(n_tot, ccd, dtype=np.int32),
            reserve=res_flag, acc=np.ones(n_tot, dtype=bool),
            snr=np.full(n_tot, 160.0), mag=mag, flux_auto=np.full(n_tot, flux),
            ra=np.zeros(n_tot), dec=np.zeros(n_tot),
            wcs_jac=np.broadcast_to(np.diag([0.187, 0.187]), (n_tot, 2, 2)).copy(),
            g_i=gi, b_ln=moms["b_ln"], v_dcr_45=moms["v_dcr_45"],
            chrom_valid=np.ones(n_tot, dtype=bool),
            true_stamps=stamps,
        ))

    true_stamps_all = np.concatenate([r.pop("true_stamps") for r in rows], axis=0)
    merged = {k: np.concatenate([r[k] for r in rows], axis=0) for k in rows[0]}
    exp = ExposureData(eid=999999, ccd_info=ccd_info, obs_geom=geom, **merged)

    cfg_base = Rung1Config(use_brighter_fatter=True, kernel="exp", fit_gp_hyper=False, fit_gp_noise=True, gp_eb_mode="noise_only")
    cfg_none = Rung1Config(use_brighter_fatter=True, kernel="exp", fit_gp_hyper=False, fit_gp_noise=True, gp_eb_mode="noise_only", chromatic=ChromaticConfig(mode="none"))
    r_base = fit_rung1_exposure(exp, cfg_base)
    r_none = fit_rung1_exposure(exp, cfg_none)
    assert np.array_equal(r_base["pred_native_fp"], r_none["pred_native_fp"])

    cfg_prior = Rung1Config(
        use_brighter_fatter=True, kernel="exp", fit_gp_hyper=False, fit_gp_noise=True, gp_eb_mode="noise_only",
        chromatic=ChromaticConfig(mode="phys_prior", phys=true_phys),
    )
    cfg_ch = Rung1Config(
        use_brighter_fatter=True, kernel="exp", fit_gp_hyper=False, fit_gp_noise=True, gp_eb_mode="noise_only",
        chromatic=ChromaticConfig(
            mode="phys_eb",
            phys=true_phys,
            fit_size_slope=True, fit_ellip_slopes=True, prior_sigma_g_slope=0.005,
        ),
    )
    r_prior = fit_rung1_exposure(exp, cfg_prior)
    r_ch = fit_rung1_exposure(exp, cfg_ch)

    te = np.flatnonzero(exp.reserve)

    def _mean_bias(pred_stamps):
        dg1, dT = [], []
        for idx in te:
            mt = galsim.hsm.FindAdaptiveMom(galsim.Image(np.ascontiguousarray(true_stamps_all[idx])))
            mp = galsim.hsm.FindAdaptiveMom(galsim.Image(np.ascontiguousarray(pred_stamps[idx])))
            dg1.append(mt.observed_shape.g1 - mp.observed_shape.g1)
            Tt = 2.0 * mt.moments_sigma**2
            Tp = 2.0 * mp.moments_sigma**2
            dT.append((Tt - Tp) / Tp)
        return float(np.mean(dg1)), float(np.mean(dT))

    dg1_ach, dT_ach = _mean_bias(r_base["pred_native_fp"])
    dg1_pr, dT_pr = _mean_bias(r_prior["pred_native_fp"])
    dg1_chr, dT_chr = _mean_bias(r_ch["pred_native_fp"])

    assert abs(dT_ach) > 0.005
    assert abs(dg1_ach) > 3e-4
    assert abs(dT_pr) < 0.15 * abs(dT_ach), f"phys_prior dT bias: {dT_ach:.5f} -> {dT_pr:.5f}"
    assert abs(dg1_pr) < 0.15 * abs(dg1_ach), f"phys_prior dg1 bias: {dg1_ach:.5e} -> {dg1_pr:.5e}"
    assert abs(dT_chr) < 0.20 * abs(dT_ach), f"phys_eb dT bias: {dT_ach:.5f} -> {dT_chr:.5f}"
    assert abs(dg1_chr) < 0.25 * abs(dg1_ach), f"phys_eb dg1 bias: {dg1_ach:.5e} -> {dg1_chr:.5e}"


def test_apply_chromatic_psf_shift_exact_moment_recovery():
    import galsim

    n_nat = 51
    base = _make_moffat(n_nat, fwhm=3.8, beta=3.2)
    m0 = galsim.hsm.FindAdaptiveMom(galsim.Image(np.ascontiguousarray(base)))
    T_psf = float(2.0 * (m0.moments_sigma * 0.187) ** 2)
    geom = observing_geometry(ha_deg=25.0, dec_deg=53.0)

    stamps = np.broadcast_to(base[None], (3, n_nat, n_nat)).copy()
    offs = np.zeros((3, 2))
    b_ln = np.array([+0.010, -0.010, np.nan])
    v_dcr = np.array([56.0e-4, 41.0e-4, np.nan])
    xa = np.array([-20.0, +20.0, 0.0])
    ya = np.array([+10.0, -10.0, 0.0])
    valid = np.array([True, True, False])

    shifted = apply_chromatic_psf_shift(
        stamps, offs, b_ln, v_dcr, xa, ya, geom, T_psf,
        params=MEGACAM_CALIBRATED_PHYS, chrom_valid=valid,
    )
    assert np.array_equal(shifted[2], stamps[2])
    mb = galsim.hsm.FindAdaptiveMom(galsim.Image(np.ascontiguousarray(shifted[0])))
    mr = galsim.hsm.FindAdaptiveMom(galsim.Image(np.ascontiguousarray(shifted[1])))
    assert mb.moments_sigma > mr.moments_sigma
    pred_d3 = predict_physical_chromatic_moments(
        b_ln[:2], v_dcr[:2], geom["tan2_z"], geom["dcr_u1"], geom["dcr_u2"], T_psf,
        xa_arcmin=xa[:2], ya_arcmin=ya[:2], params=MEGACAM_CALIBRATED_PHYS,
    )
    got_dlnT_diff = np.log((mb.moments_sigma / mr.moments_sigma) ** 2)
    assert abs(got_dlnT_diff - (pred_d3[0, 2] - pred_d3[1, 2])) < 5e-4
    assert abs((mb.observed_shape.g1 - mr.observed_shape.g1) - (pred_d3[0, 0] - pred_d3[1, 0])) < 3e-4


def test_chromatic_header_guardrails_and_single_mean_star_source():
    """Single mean-star source of truth, case-insensitive NONE, required JPSF_RBL/RVD,
    and safe handling of empty/invalid HA and AIRMASS header cards."""
    from shapepipe.modules.jax_psf_package.bpz_chromatic import (
        MEAN_STAR_BLN_644,
        MEAN_STAR_VDCR,
    )
    from shapepipe.modules.jax_psf_package.chromatic import (
        exposure_geometry_from_header,
    )

    assert REF_BLN_MEAN_PSF_STAR == MEAN_STAR_BLN_644
    assert REF_VDCR_MEAN_PSF_STAR == MEAN_STAR_VDCR

    pos = np.array([[1024.5, 2306.5]])
    # Uppercase NONE is treated as inactive
    d_none = evaluate_chromatic_from_header(
        {"JPSF_CM": "NONE"}, np.array([0.01]), np.array([0.005]), ccd=22, pos_ccd=pos
    )
    np.testing.assert_array_equal(d_none, np.zeros((1, 3)))

    # Active chromatic mode without JPSF_RBL / JPSF_RVD must raise ValueError
    with pytest.raises(ValueError, match="JPSF_RBL"):
        evaluate_chromatic_from_header(
            {"JPSF_CM": "phys_prior"}, np.array([0.01]), np.array([0.005]), ccd=22, pos_ccd=pos
        )

    # Empty/invalid HA and AIRMASS must not crash or leak nonzero tan2_z
    for hdr in (
        {"HA": "", "AIRMASS": ""},
        {"HA": None, "AIRMASS": 0.0},
        {"AIRMASS": float("nan")},
    ):
        g = exposure_geometry_from_header(hdr)
        assert g["ha_valid"] is False
        assert g["dcr_u1"] == 0.0
        assert g["dcr_u2"] == 0.0
        assert g["tan2_z"] == 0.0

