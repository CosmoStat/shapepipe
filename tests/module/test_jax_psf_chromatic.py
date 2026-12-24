"""Seeded property & physics invariant tests for the chromatic JAX pixel PSF layer."""

import numpy as np
import pytest

import jax

jax.config.update("jax_enable_x64", True)

from shapepipe.modules.jax_psf_package.colour_term import evaluate_chromatic_3_from_header
from shapepipe.modules.jax_psf_package.chromatic import (
    MEGACAM_CALIBRATED_PHYS,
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
            "JPSF_PSE": MEGACAM_CALIBRATED_PHYS.p_see,
            "JPSF_RBL": rbl,
            "JPSF_RVD": rvd,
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
            xa_arcmin=xa, ya_arcmin=ya, params=MEGACAM_CALIBRATED_PHYS,
            b_ln_ref=rbl, v_dcr_ref=rvd), atol=1e-14)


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
        params=MEGACAM_CALIBRATED_PHYS)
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
