"""Tests for STAR_FIT tables: leave-one-out shifts, and precision rebuild."""

import logging
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from shapepipe.modules.jax_psf_package import pipeline as jax_pipe
from shapepipe.modules.psfex_interp_package.psfex_interp import PSFExInterpolator
from shapepipe.modules.psfex_reg_package import psfex_reg as reg
from shapepipe.modules.psfex_reg_package import star_fit as sf_fit

def _write_star_ldac(
    path: Path,
    ccd: int,
    rng: np.random.Generator,
    n_stars: int = 36,
    *,
    g1_base: float = 0.025,
    g2_base: float = -0.015,
):
    n_nat = 51
    yy, xx = np.mgrid[:n_nat, :n_nat]
    c = n_nat // 2
    x_img = rng.integers(200, 1850, size=n_stars).astype(np.float64)
    y_img = rng.integers(300, 4300, size=n_stars).astype(np.float64)
    dx = rng.uniform(-0.35, 0.35, size=n_stars)
    dy = rng.uniform(-0.35, 0.35, size=n_stars)
    xwin = x_img + dx
    ywin = y_img + dy

    # Spatially varying PSF across the CCD so LOO shifts are non-trivial.
    u, v = reg.ccd_coordinates(np.column_stack([xwin, ywin]))
    sig = 2.0 * np.exp(0.015 * u)
    g1 = g1_base + 0.012 * np.sin(2.5 * v + u)
    g2 = g2_base + 0.010 * np.cos(2.5 * v)
    vignets = np.empty((n_stars, n_nat, n_nat), dtype=np.float32)
    flux = rng.uniform(4.0e4, 1.5e5, size=n_stars)
    for i in range(n_stars):
        rx = (xx - c) - dx[i]
        ry = (yy - c) - dy[i]
        ux = (1.0 - g1[i]) * rx - g2[i] * ry
        uy = -g2[i] * rx + (1.0 + g1[i]) * ry
        stamp = np.exp(-0.5 * (ux * ux + uy * uy) / (sig[i] ** 2))
        stamp /= np.sum(stamp)
        vignets[i] = (
            flux[i] * stamp + rng.normal(0.0, 10.0, size=(n_nat, n_nat))
        ).astype(np.float32)

    top = reg.is_top_ccd(ccd)
    # Realistic MegaCam WCS: bottom CCDs have East left (CD1_1 < 0) and North up
    # (CD2_2 > 0); top CCDs are rotated 180 deg (CD1_1 > 0, CD2_2 < 0). Both have
    # positive sky-frame Jacobian determinant det(J_sky) > 0.
    cd11 = "5.19444E-5" if top else "-5.19444E-5"
    cd22 = "-5.19444E-5" if top else "5.19444E-5"
    hdr_cards = [
        "SIMPLE  =                    T",
        "BITPIX  =                  -32",
        "NAXIS   =                    2",
        "NAXIS1  =                 2112",
        "NAXIS2  =                 4644",
        "GAIN    =                1.585",
        "DATASEC = '[33:2080,1:4612]'",
        "RA      = '09:36:00.00'",
        "DEC     = '+60:00:00.0'",
        "HA      = '+01:00:00.0'",
        "AIRMASS =                 1.25",
        "CTYPE1  = 'RA---TAN'",
        "CTYPE2  = 'DEC--TAN'",
        "CRVAL1  =                144.0",
        "CRVAL2  =                 60.0",
        "CRPIX1  =               1024.5",
        "CRPIX2  =               2306.5",
        f"CD1_1   =          {cd11}",
        "CD1_2   =                  0.0",
        "CD2_1   =                  0.0",
        f"CD2_2   =          {cd22}",
        "END",
    ]
    imhead_arr = np.array([f"{s:<80}" for s in hdr_cards], dtype="S80")
    imhead = fits.BinTableHDU.from_columns(
        [
            fits.Column(
                name="Field Header Card",
                format=f"{80 * len(hdr_cards)}A",
                dim=f"(80,{len(hdr_cards)})",
                array=[imhead_arr],
            )
        ],
        name="LDAC_IMHEAD",
    )
    cols = [
        fits.Column(name="NUMBER", format="1J", array=np.arange(1, n_stars + 1, dtype=np.int32)),
        fits.Column(name="VIGNET", format=f"{n_nat * n_nat}E", dim=f"({n_nat},{n_nat})", array=vignets),
        fits.Column(name="XWIN_IMAGE", format="1D", array=xwin),
        fits.Column(name="YWIN_IMAGE", format="1D", array=ywin),
        fits.Column(name="X_IMAGE", format="1E", array=x_img.astype(np.float32)),
        fits.Column(name="Y_IMAGE", format="1E", array=y_img.astype(np.float32)),
        fits.Column(name="SNR_WIN", format="1E", array=np.full(n_stars, 150.0, dtype=np.float32)),
        fits.Column(name="MAG_AUTO", format="1E", array=np.full(n_stars, 20.0, dtype=np.float32)),
        fits.Column(name="FLUX_AUTO", format="1E", array=flux.astype(np.float32)),
        fits.Column(name="FLAGS", format="1I", array=np.zeros(n_stars, dtype=np.int16)),
    ]
    ra = 144.0 + (xwin - 1024.5) * (5.19444e-5 * (1 if top else -1)) / np.cos(np.deg2rad(60.0))
    dec = 60.0 + (ywin - 2306.5) * (5.19444e-5 * (-1 if top else 1))
    cols.extend(
        [
            fits.Column(name="XWIN_WORLD", format="1D", array=ra),
            fits.Column(name="YWIN_WORLD", format="1D", array=dec),
        ]
    )
    objs = fits.BinTableHDU.from_columns(cols, name="LDAC_OBJECTS")
    fits.HDUList([fits.PrimaryHDU(), imhead, objs]).writeto(path, overwrite=True)
    return xwin, ywin


@pytest.mark.parametrize("prior_mode", ["stack5", "stack5_shared_optics"])
def test_star_fit_rebuilds_the_fit_and_its_residuals(tmp_path, prior_mode):
    """From an exposure's STAR_FIT tables alone: the saved leave-one-out shifts, the
    residuals of pairs of stars left out, and the sizes in the star catalogue's units."""
    rng = np.random.default_rng(101 if prior_mode == "stack5" else 202)
    ccds = (4, 22)  # top-row (rotated) and bottom-row
    paths = {90: [], 10: []}
    for ccd in ccds:
        for ratio, n_stars in ((90, 32), (10, 8)):
            paths[ratio].append(str(tmp_path / f"star_split_ratio_{ratio}-2236653-{ccd}.fits"))
            _write_star_ldac(paths[ratio][-1], ccd, rng, n_stars=n_stars)
    out_psf = tmp_path / "psf"
    summary = jax_pipe.run_standalone_rung2_exposure(
        paths[90], paths[10], out_psf, prior_mode=prior_mode, backend="cpu")
    assert summary["status"] == "ok"

    psf_paths = [out_psf / f"star_split_ratio_90-2236653-{ccd}.psf" for ccd in ccds]
    stars, meta = sf_fit.read_star_fit_exposure(psf_paths)
    assert meta["has_reserve"] is True
    assert meta["shared_optics"] is (prior_mode == "stack5_shared_optics")
    assert meta["kernel"] == ("aniso_vonkarman" if meta["shared_optics"] else "aniso_exp")
    assert len(stars) == meta["n_stars"] >= 60
    assert np.all(np.isfinite(stars["RA"])) and np.all(np.isfinite(stars["DEC"]))

    # Rebuild (P, u) from STAR_FIT alone and verify LOO shift matches saved DG*_LOO.
    P, u = sf_fit.rebuild_exposure_precision(stars, meta)
    n_mat = np.vstack([stars["N_G1"], stars["N_G2"], stars["N_T"]])
    d = np.diagonal(P, axis1=1, axis2=2)
    rebuilt_shift = -(1.0 / d - n_mat) * u
    saved_shift = np.vstack([stars["DG1_LOO"], stars["DG2_LOO"], stars["DT_LOO"]])
    # Coupled 3x3 Fisher off-diagonals are ~1-3%, so decoupled rebuild agrees closely.
    np.testing.assert_allclose(rebuilt_shift, saved_shift, rtol=0.05, atol=2e-4)

    # Pair-out residuals against the fit without the pair: P's inverse is the covariance.
    E_pair = sf_fit.pair_out_residuals(P, u)
    y = np.vstack([stars["Y_G1"], stars["Y_G2"], stars["Y_T"]])
    for i, j in ((0, 5), (3, len(stars) - 2)):
        rest = np.delete(np.arange(len(stars)), [i, j])
        for comp in range(3):
            C = np.linalg.inv(P[comp])
            left = y[comp, [i, j]] - C[np.ix_([i, j], rest)] @ np.linalg.solve(
                C[np.ix_(rest, rest)], y[comp, rest])
            np.testing.assert_allclose([E_pair[comp, i, j], E_pair[comp, j, i]], left, atol=1e-8)

    # The match to the validation stars, and the size component in HSM_T [arcsec^2] units
    # (shear_psf_leakage.left_out.ExposureFit's ra, dec, row, P, u).
    tables = []
    for ccd, psf_p, te_p in zip(ccds, psf_paths, paths[10]):
        PSFExInterpolator(
            str(psf_p), te_p, str(tmp_path), f"-2236653-{ccd}", logging.getLogger("test_val"),
            pos_params=["XWIN_IMAGE", "YWIN_IMAGE"], star_thresh=10, chi2_thresh=10,
        ).process_validation()
        tables.append(fits.getdata(tmp_path / f"validation_psf-2236653-{ccd}.fits", 2))
    cat_t = np.concatenate([t["HSM_T_STAR"] for t in tables])
    ef = sf_fit.load_exposure_fit(
        stars, meta, cat_ccd=np.repeat(ccds, [len(t) for t in tables]),
        cat_x=np.concatenate([t["X"] for t in tables]),
        cat_y=np.concatenate([t["Y"] for t in tables]), cat_t_star=cat_t,
    )
    assert set(ef) == {"ra", "dec", "row", "P", "u"}
    held_out = ef["row"] >= 0
    np.testing.assert_array_equal(np.sort(ef["row"][held_out]), np.arange(len(cat_t)))
    E_T = sf_fit.pair_out_residuals(ef["P"], ef["u"])
    np.testing.assert_allclose(E_T[:2], E_pair[:2], rtol=1e-13, atol=1e-13)
    np.testing.assert_allclose(
        E_T[2][held_out], E_pair[2][held_out] * cat_t[ef["row"][held_out]][:, None],
        rtol=1e-11, atol=1e-11)
