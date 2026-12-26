"""Seeded property & physics invariant tests for the chromatic JAX pixel PSF layer."""

import numpy as np
import pytest

import jax

jax.config.update("jax_enable_x64", True)

from shapepipe.modules.jax_psf_package.colour_term import (
    MEGACAM_CALIBRATED,
    evaluate_chromatic_3_from_header,
)
from shapepipe.modules.jax_psf_package.chromatic import (
    MEGACAM_CALIBRATED as CHROMATIC_CALIBRATED,
    REF_BLN_MEAN_PSF_STAR,
    REF_VDCR_MEAN_PSF_STAR,
    V_DCR_REF_ARCSEC2,
    maunakea_refraction_arcsec,
    observing_geometry,
    predict_physical_chromatic_moments,
    spectral_moments_from_powerlaw_gi,
    spectral_moments_from_sed,
)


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


def test_spectral_moments_of_a_power_law():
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


def test_the_reference_colour_leaves_the_psf_as_it_is():
    """evaluate_chromatic_3_from_header is exactly zero for an object at the stored PSF's
    reference spectral moments (JPSF_RBL, JPSF_RVD), both when star colours were attached
    (JPSF_RBL=0) and when none were (JPSF_RBL=REF_BLN_MEAN_PSF_STAR,
    JPSF_RVD=REF_VDCR_MEAN_PSF_STAR), and equals the fit's own evaluation elsewhere."""
    geometry = dict(tan2_z=0.45, dcr_u1=-0.7, dcr_u2=0.714143, T_psf_arcsec2=0.16)
    xa, ya = np.array([-20.0, 0.0, 12.0]), np.array([5.0, 0.0, -25.0])
    for rbl, rvd in (
        (0.0, V_DCR_REF_ARCSEC2),
        (REF_BLN_MEAN_PSF_STAR, REF_VDCR_MEAN_PSF_STAR),
    ):
        hdr = {
            "JPSF_CM": "phys_prior",
            "JPSF_TZ2": geometry["tan2_z"],
            "JPSF_DU1": geometry["dcr_u1"],
            "JPSF_DU2": geometry["dcr_u2"],
            "JPSF_TPS": geometry["T_psf_arcsec2"],
            "JPSF_PSE": MEGACAM_CALIBRATED.p_see,
            "JPSF_RBL": rbl,
            "JPSF_RVD": rvd,
            "JPSF_G1": 0.025,
            "JPSF_G2": -0.018,
        }

        def shift(db, dv):
            return evaluate_chromatic_3_from_header(
                hdr, np.full(3, rbl + db), np.full(3, rvd + dv), np.ones(3, bool), xa, ya)

        np.testing.assert_allclose(shift(0.0, 0.0), 0.0, atol=1e-14)
        # A bluer galaxy gets a larger PSF.
        blue = shift(0.01, 5e-4)
        assert np.all(blue[:, 2] > 0.004)
        np.testing.assert_allclose(blue, predict_physical_chromatic_moments(
            np.full(3, rbl + 0.01), np.full(3, rvd + 5e-4), **geometry,
            xa_arcmin=xa, ya_arcmin=ya, params=MEGACAM_CALIBRATED,
            b_ln_ref=rbl, v_dcr_ref=rvd, g_psf=np.array([0.025, -0.018])), atol=1e-14)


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


def test_brighter_fatter_slope_beside_the_colour_shift():
    """Colour correlates with magnitude: with the colour's shift taken off, the slope with
    flux comes out as drawn, outliers and an offset notwithstanding."""
    from shapepipe.modules.jax_psf_package.gp_kernel import huber_slopes_with_offset

    rng = np.random.default_rng(12345)
    n = 1200
    x_bf = rng.uniform(-1.5, 2.0, size=n)
    moms = spectral_moments_from_powerlaw_gi(1.4 + 0.55 * x_bf + rng.normal(0.0, 0.45, size=n))
    geom = observing_geometry(ha_deg=25.0, dec_deg=52.0)
    shift = predict_physical_chromatic_moments(
        moms["b_ln"], moms["v_dcr_45"], geom["tan2_z"], geom["dcr_u1"], geom["dcr_u2"], 0.16,
        params=MEGACAM_CALIBRATED)
    slopes = np.array([1.1e-4, 0.0, -1.5e-3])
    sigma = np.array([0.0025, 0.0025, 0.008])
    y = 0.01 + shift + x_bf[:, None] * slopes + rng.normal(0.0, sigma, size=(n, 3))
    y[:24] += rng.normal(0.0, 0.15, size=(24, 3))
    got = huber_slopes_with_offset(x_bf, y - shift, np.broadcast_to(sigma**-2, (n, 3)))
    np.testing.assert_array_less(np.abs(got - slopes), [2e-4, 2e-4, 9e-4])


def test_chromatic_header_guardrails_and_single_mean_star_source():
    """Single mean-star source of truth, case-insensitive NONE,
    and safe handling of empty/invalid HA and AIRMASS header cards."""
    from shapepipe.modules.jax_psf_package.colour_term import (
        MEAN_STAR_BLN_644,
        MEAN_STAR_VDCR,
    )
    from shapepipe.modules.jax_psf_package.chromatic import (
        exposure_geometry_from_header,
    )

    assert REF_BLN_MEAN_PSF_STAR == MEAN_STAR_BLN_644
    assert REF_VDCR_MEAN_PSF_STAR == MEAN_STAR_VDCR

    one = np.ones(1)
    # Uppercase NONE is treated as inactive
    np.testing.assert_array_equal(evaluate_chromatic_3_from_header(
        {"JPSF_CM": "NONE"}, 0.01 * one, 0.005 * one, one > 0, one, one), np.zeros((1, 3)))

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


def test_refraction_sign_magnitude_and_seeing_dilution():
    """Verify single home for chromatic constants, exact sign and calibrated magnitude
    of parallactic DCR ellipticity, and chromatic seeing dilution of achromatic g_psf."""
    assert CHROMATIC_CALIBRATED is MEGACAM_CALIBRATED
    # Calibrated refraction ellipticity amplitude
    assert MEGACAM_CALIBRATED.c_dcr_ellip == pytest.approx(1.906, rel=1e-3)
    # Atmospheric and optical size constants
    assert MEGACAM_CALIBRATED.p_see == pytest.approx(0.84)
    assert MEGACAM_CALIBRATED.c_dcr_size == pytest.approx(1.13)

    # DESI stellar V_DCR(b_ln) locus: strictly monotonic, consistent with MEAN_STAR_VDCR,
    # and flatter across early-M TiO bands than K dwarfs or late-M dwarfs.
    from shapepipe.modules.jax_psf_package.colour_term import (
        MEAN_STAR_BLN_644,
        MEAN_STAR_VDCR,
        STAR_BLN_VDCR,
        STAR_BLN_VDCR_KNOTS,
        _vdcr_from_bln,
        gaia_star_spectral_moments,
    )
    assert np.all(np.diff(STAR_BLN_VDCR_KNOTS) > 0.0)
    assert np.all(np.diff(STAR_BLN_VDCR) > 0.0)
    assert float(_vdcr_from_bln(MEAN_STAR_BLN_644)) == pytest.approx(MEAN_STAR_VDCR, abs=1e-6)
    slope_late_m = (float(_vdcr_from_bln(-0.008)) - float(_vdcr_from_bln(-0.014))) / 0.006
    slope_early_m = (float(_vdcr_from_bln(0.002)) - float(_vdcr_from_bln(-0.004))) / 0.006
    slope_k = (float(_vdcr_from_bln(0.008)) - float(_vdcr_from_bln(0.002))) / 0.006
    assert slope_early_m < 0.75 * slope_k
    assert slope_early_m < 0.60 * slope_late_m

    # V_DCR must track magnitude-corrected b_ln (fails if V ignores magnitude)
    b_br, v_br, _ = gaia_star_spectral_moments(np.array([1.2, 1.8]), mag_r=np.array([19.0, 19.0]))
    b_fn, v_fn, _ = gaia_star_spectral_moments(np.array([1.2, 1.8]), mag_r=np.array([21.5, 21.5]))
    assert np.all(b_fn < b_br - 0.005)
    assert np.all(v_fn < v_br - 1.0e-4)
    # Unmatched faint blue stars at r ~ 20.9 must also receive higher V_DCR matching their blue b_ln
    b_unm, v_unm, ok_unm = gaia_star_spectral_moments(np.array([np.nan, np.nan]), mag_r=np.array([20.9, 22.2]))
    assert np.all(ok_unm)
    assert b_unm[0] > b_unm[1] + 0.005
    assert v_unm[0] > v_unm[1] + 1.0e-4

    # Pure DCR test (db = 0, dv > 0) at z = 45 deg (tan^2 z = 1), T = 0.20 arcsec^2
    dv = 3.0e-4
    T = 0.20
    # On the meridian north of Maunakea (HA = 0, dec > lat): zenith is South (q = 0),
    # so refraction stretches bluer stars along North-South (y), giving dg1 < 0, dg2 = 0.
    g_mer = observing_geometry(ha_deg=0.0, dec_deg=19.825252 + 45.0)
    d_mer = predict_physical_chromatic_moments(
        np.array([0.0]), np.array([V_DCR_REF_ARCSEC2 + dv]),
        g_mer["tan2_z"], g_mer["dcr_u1"], g_mer["dcr_u2"], T,
    )[0]
    expected_amp = MEGACAM_CALIBRATED.c_dcr_ellip * dv * g_mer["tan2_z"] / (2.0 * T)
    assert d_mer[0] < 0.0
    assert d_mer[0] == pytest.approx(-expected_amp, rel=1e-12)
    assert d_mer[1] == pytest.approx(0.0, abs=1e-14)

    # Off the meridian: projection onto zenith unit vector equals +expected_amp, 45 deg null = 0
    g_off = observing_geometry(ha_deg=35.0, dec_deg=55.0)
    d_off = predict_physical_chromatic_moments(
        np.array([0.0]), np.array([V_DCR_REF_ARCSEC2 + dv]),
        g_off["tan2_z"], g_off["dcr_u1"], g_off["dcr_u2"], T,
    )[0]
    amp_off = MEGACAM_CALIBRATED.c_dcr_ellip * dv * g_off["tan2_z"] / (2.0 * T)
    along = d_off[0] * g_off["dcr_u1"] + d_off[1] * g_off["dcr_u2"]
    cross = d_off[1] * g_off["dcr_u1"] - d_off[0] * g_off["dcr_u2"]
    assert along == pytest.approx(amp_off, rel=1e-12)
    assert cross == pytest.approx(0.0, abs=1e-14)

    # Chromatic seeing dilution: a bluer star (db > 0) has a larger seeing disc, diluting
    # achromatic PSF ellipticity by -p_see * g_psf * db; redder galaxies (db < 0) get more elliptical.
    g_psf = np.array([0.04, -0.03])
    db = 0.01
    d_round = predict_physical_chromatic_moments(
        np.array([db]), np.array([V_DCR_REF_ARCSEC2]), 0.0, 0.0, 0.0, T,
    )[0]
    d_ellip = predict_physical_chromatic_moments(
        np.array([db]), np.array([V_DCR_REF_ARCSEC2]), 0.0, 0.0, 0.0, T, g_psf=g_psf,
    )[0]
    np.testing.assert_allclose(
        d_ellip[:2] - d_round[:2], -MEGACAM_CALIBRATED.p_see * g_psf * db, atol=1e-15
    )

    # Header without JPSF_G1/JPSF_G2 applies zero dilution
    hdr_old = {
        "JPSF_CM": "phys_prior", "JPSF_TZ2": 0.0, "JPSF_DU1": 0.0, "JPSF_DU2": 0.0,
        "JPSF_TPS": T, "JPSF_PSE": MEGACAM_CALIBRATED.p_see,
        "JPSF_RBL": 0.0, "JPSF_RVD": V_DCR_REF_ARCSEC2,
    }
    hdr_new = {**hdr_old, "JPSF_G1": g_psf[0], "JPSF_G2": g_psf[1]}
    ev_old = evaluate_chromatic_3_from_header(
        hdr_old, np.array([db]), np.array([V_DCR_REF_ARCSEC2]), np.array([True]),
        np.array([0.0]), np.array([0.0]),
    )[0]
    ev_new = evaluate_chromatic_3_from_header(
        hdr_new, np.array([db]), np.array([V_DCR_REF_ARCSEC2]), np.array([True]),
        np.array([0.0]), np.array([0.0]),
    )[0]
    np.testing.assert_allclose(ev_old[:2], d_round[:2], atol=1e-15)
    np.testing.assert_allclose(ev_new[:2], d_ellip[:2], atol=1e-15)
