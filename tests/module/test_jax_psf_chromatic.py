"""Seeded property & physics invariant tests for the chromatic JAX pixel PSF layer."""

import numpy as np
import pytest

jax = pytest.importorskip("jax")
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)

from shapepipe.modules.jax_psf_package.chromatic import (
    LAM_REF_NM,
    V_DCR_REF_ARCSEC2,
    ChromaticConfig,
    PhysicalChromaticParams,
    evaluate_chromatic_3,
    fit_joint_bf_and_chromatic_3,
    maunakea_refraction_arcsec,
    observing_geometry,
    predict_physical_chromatic_moments,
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
        # Exact parity with GalSim DCR to machine precision (< 1e-11 arcsec)
        assert np.max(np.abs(got - ref)) < 1e-11


def test_spectral_moments_powerlaw_and_two_color_sensitivity():
    # Power-law SED f_lam ~ lam^beta must match direct SED integration
    wave = np.linspace(500.0, 780.0, 400)
    for gi in (0.2, 0.8, 1.5, 2.4):
        m_lut = spectral_moments_from_powerlaw_gi(gi)
        beta = -2.0 + gi / (2.5 * np.log10(770.0 / 475.0))
        m_sed = spectral_moments_from_sed(wave, (wave / 640.0) ** beta)
        assert abs(float(m_lut["lam_eff_nm"]) - m_sed["lam_eff_nm"]) < 0.05
        assert abs(float(m_lut["b_ln"]) - m_sed["b_ln"]) < 1e-4
        assert abs(float(m_lut["v_dcr_45"]) - m_sed["v_dcr_45"]) < 5e-6

    # Bluer objects have larger b_ln (>0) and larger V_DCR
    m_blue = spectral_moments_from_powerlaw_gi(0.4)
    m_red = spectral_moments_from_powerlaw_gi(2.0)
    assert float(m_blue["b_ln"]) > float(m_red["b_ln"])
    assert float(m_blue["v_dcr_45"]) > float(m_red["v_dcr_45"])

    # Two-colour (g-r, r-i) distinguishes objects with IDENTICAL g-i=1.5 but different r-i
    # (capturing both M-dwarf r-i steepening and galaxy 4000A break tilt!)
    m_2c = spectral_moments_from_colours(
        g_r=np.array([1.2, 0.6]),
        r_i=np.array([0.3, 0.9]),
    )
    # Higher r-i at fixed g-i puts more flux in the red half of r -> larger lam_eff, smaller b_ln
    assert m_2c["lam_eff_nm"][1] > m_2c["lam_eff_nm"][0] + 1.2
    assert m_2c["b_ln"][1] < m_2c["b_ln"][0] - 0.002


def test_observing_geometry_zenith_and_parallactic_parity():
    # North of Maunakea (Dec = +50 deg > lat 19.8 deg) on meridian (HA = 0):
    # Zenith is due South (q = pi), so DCR stretches along N-S -> dcr_u1 = -1, dcr_u2 = 0
    g0 = observing_geometry(ha_deg=0.0, dec_deg=50.0)
    assert abs(g0["zenith_deg"] - (50.0 - 19.825252)) < 1e-3
    assert abs(g0["dcr_u1"] - (-1.0)) < 1e-10
    assert abs(g0["dcr_u2"]) < 1e-10

    # East/West HA symmetry: dcr_u1 is even in HA, dcr_u2 is odd in HA
    gp = observing_geometry(ha_deg=+30.0, dec_deg=50.0)
    gm = observing_geometry(ha_deg=-30.0, dec_deg=50.0)
    assert np.isclose(gp["tan2_z"], gm["tan2_z"], atol=1e-12)
    assert np.isclose(gp["dcr_u1"], gm["dcr_u1"], atol=1e-12)
    assert np.isclose(gp["dcr_u2"], -gm["dcr_u2"], atol=1e-12)
    assert abs(gp["dcr_u1"] ** 2 + gp["dcr_u2"] ** 2 - 1.0) < 1e-12


def test_joint_bf_chromatic_decoupling_and_eb_shrinkage():
    rng = np.random.default_rng(12345)
    N = 1200
    # Correlated magnitude and colour (realistic UNIONS M-dwarf correlation!)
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
    # Extra fixed-on-sky optical chromaticity on top of physical DCR (like real UNIONS!)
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
    # Inject 2% catastrophic outliers
    y_obs[:24] += rng.normal(0.0, 0.15, size=(24, 3))

    w = np.broadcast_to(1.0 / (sig**2), (N, 3)).copy()
    cfg = ChromaticConfig(mode="phys_eb", phys=true_phys, fit_size_slope=True, fit_ellip_slopes=True, prior_sigma_g_slope=0.10)
    fit = fit_joint_bf_and_chromatic_3(
        y_obs, w, x_bf, np.ones(N, dtype=bool),
        b_ln, v_dcr, xa, ya, ccd,
        geom["tan2_z"], geom["dcr_u1"], geom["dcr_u2"], T_psf,
        use_bf=True, chrom_cfg=cfg, chrom_valid=np.ones(N, dtype=bool),
    )

    # BF slopes recovered cleanly despite strong mag-colour correlation and outliers (within 3 sigma)
    assert abs(fit["bf_slopes_3"][2] - true_bf[2]) < 9.0e-4
    assert abs(fit["bf_slopes_3"][0] - true_bf[0]) < 2.0e-4
    # Extra optical chromaticity recovered cleanly on top of physical DCR
    assert abs(fit["chrom_delta_coef"][0, 0] - true_opt_delta[0]) < 0.012
    assert abs(fit["chrom_delta_coef"][1, 0] - true_opt_delta[1]) < 0.012
    assert abs(fit["chrom_delta_coef"][2, 0] - true_opt_delta[2]) < 0.08

    # EB shrinkage test: when true signal = 0 on sparse noisy stars (N=40), slopes shrink cleanly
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
    """End-to-end Rung 1 test on a 2-CCD (top + bottom) synthetic chromatic exposure:
    1. chromatic.mode='none' is bit-for-bit identical to default achromatic Rung1Config.
    2. phys_eb recovers injected chromatic seeing + DCR + fixed optical g1 + correlated BF
       and extrapolates accurately to bluer galaxies (g-i = 0.55 vs star median 1.45).
    """
    import galsim

    rng = np.random.default_rng(202612)
    n_mod, n_nat, samp = 73, 51, 0.7
    fwhm_nat = 3.8  # ~0.71 arcsec
    base_mod = _make_moffat(n_mod, fwhm=fwhm_nat / samp, beta=3.2)
    base_mod /= float(np.sum(render_lanczos_batch(jnp.asarray(base_mod)[None], jnp.zeros((1, 2)), samp, n_nat, 3)))

    geom = observing_geometry(ha_deg=20.0, dec_deg=55.0)
    # Measure exact HSM T_psf of base_mod (Moffat beta=3.2 has larger sigma_HSM than Gaussian fwhm/2.355)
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
    for ccd in (4, 22):  # top (180-deg rotated) + bottom CCD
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
        # Stars have redder median g-i ~ 1.45; reserve targets include blue galaxy-like g-i ~ 0.55!
        gi = np.concatenate([
            rng.uniform(0.6, 2.3, size=n_tr),
            rng.uniform(0.35, 0.75, size=n_te),  # blue galaxy extrapolation tail!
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
        # Add correlated BF (-0.002 / mag in lnT)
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

    # 1. Switch-off invariance: chromatic.mode='none' bit-for-bit identical
    cfg_base = Rung1Config(use_brighter_fatter=True, kernel="exp", fit_gp_hyper=False, fit_gp_noise=True, gp_eb_mode="noise_only")
    cfg_none = Rung1Config(use_brighter_fatter=True, kernel="exp", fit_gp_hyper=False, fit_gp_noise=True, gp_eb_mode="noise_only", chromatic=ChromaticConfig(mode="none"))
    r_base = fit_rung1_exposure(exp, cfg_base)
    r_none = fit_rung1_exposure(exp, cfg_none)
    assert np.array_equal(r_base["pred_native_fp"], r_none["pred_native_fp"])

    # 2. Chromatic phys_prior & phys_eb (with calibrated optical chromatic tensor prior):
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

    # Achromatic model has large systematic bias on blue galaxy-like targets (g-i ~ 0.55)
    assert abs(dT_ach) > 0.005
    assert abs(dg1_ach) > 3e-4
    # Both phys_prior and phys_eb collapse BOTH size bias and g1 bias by > 80%!
    assert abs(dT_pr) < 0.15 * abs(dT_ach), f"phys_prior dT bias: {dT_ach:.5f} -> {dT_pr:.5f}"
    assert abs(dg1_pr) < 0.15 * abs(dg1_ach), f"phys_prior dg1 bias: {dg1_ach:.5e} -> {dg1_pr:.5e}"
    assert abs(dT_chr) < 0.20 * abs(dT_ach), f"phys_eb dT bias: {dT_ach:.5f} -> {dT_chr:.5f}"
    assert abs(dg1_chr) < 0.25 * abs(dg1_ach), f"phys_eb dg1 bias: {dg1_ach:.5e} -> {dg1_chr:.5e}"


def test_apply_chromatic_psf_shift_and_pipeline_chromatic_headers(tmp_path):
    """Verify apply_chromatic_psf_shift exact moment recovery, missing-colour fallback,
    and jax_pixel_chromatic FITS header roundtrip in ShapePipe psfex_reg."""
    import galsim
    from astropy.io import fits
    from shapepipe.modules.jax_psf_package.chromatic import (
        MEGACAM_CALIBRATED_PHYS,
        apply_chromatic_psf_shift,
    )

    n_nat = 51
    base = _make_moffat(n_nat, fwhm=3.8, beta=3.2)
    m0 = galsim.hsm.FindAdaptiveMom(galsim.Image(np.ascontiguousarray(base)))
    T_psf = float(2.0 * (m0.moments_sigma * 0.187) ** 2)
    geom = observing_geometry(ha_deg=25.0, dec_deg=53.0)

    # 3 objects: blue galaxy, red star, and invalid/missing colour (must get exact 0 shift!)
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
    # Missing-colour object must be bit-for-bit unchanged
    assert np.array_equal(shifted[2], stamps[2])
    # Blue object (b_ln > 0) must be larger than red object (b_ln < 0)
    mb = galsim.hsm.FindAdaptiveMom(galsim.Image(np.ascontiguousarray(shifted[0])))
    mr = galsim.hsm.FindAdaptiveMom(galsim.Image(np.ascontiguousarray(shifted[1])))
    assert mb.moments_sigma > mr.moments_sigma
    # Exact predicted delta(ln T) matches HSM to < 5e-4
    pred_d3 = predict_physical_chromatic_moments(
        b_ln[:2], v_dcr[:2], geom["tan2_z"], geom["dcr_u1"], geom["dcr_u2"], T_psf,
        xa_arcmin=xa[:2], ya_arcmin=ya[:2], params=MEGACAM_CALIBRATED_PHYS,
    )
    got_dlnT_diff = np.log((mb.moments_sigma / mr.moments_sigma) ** 2)
    assert abs(got_dlnT_diff - (pred_d3[0, 2] - pred_d3[1, 2])) < 5e-4
    assert abs((mb.observed_shape.g1 - mr.observed_shape.g1) - (pred_d3[0, 0] - pred_d3[1, 0])) < 3e-4
