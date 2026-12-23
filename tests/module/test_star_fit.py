"""Tests for STAR_FIT tables, no-reserve all-star PSF fits, LOO shifts, and precision rebuild."""

import logging
from pathlib import Path

import galsim
import numpy as np
import pytest
from astropy.io import fits

from shapepipe.modules.jax_psf_package import pipeline as jax_pipe
from shapepipe.modules.psfex_interp_package.psfex_interp import (
    PSFExInterpolator,
    native_psf_stamps,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as reg
from shapepipe.modules.psfex_reg_package import star_field as sf
from shapepipe.modules.psfex_reg_package import star_fit as sf_fit
from shapepipe.modules.setools_package.setools import SETools
from shapepipe.modules.star_colour_package.star_colour import StarColour

SAMPLING = 0.7


def _write_star_ldac(
    path: Path,
    ccd: int,
    rng: np.random.Generator,
    n_stars: int = 36,
    *,
    g1_base: float = 0.025,
    g2_base: float = -0.015,
    include_world: bool = True,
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
    if include_world:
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


def test_setools_ratio_zero_writes_all_stars_and_empty_reserve(tmp_path):
    """RATIO = 0 keeps every selected star in ratio_100 and writes an empty ratio_0."""
    src = tmp_path / "sexcat-2575638-12.fits"
    _write_star_ldac(src, 12, np.random.default_rng(7), n_stars=25)
    cfg = tmp_path / "all.setools"
    cfg.write_text(
        "[MASK:stars]\nFLAGS == 0\n\n[RAND_SPLIT:star_split]\nRATIO = 0\nMASK = stars\n"
    )
    out = tmp_path / "se_out"
    out.mkdir()
    se = SETools(str(src), str(out), "-2575638-12", str(cfg), cat_file=True)
    se.process(logging.getLogger("test_ratio0"))

    tr_path = out / "rand_split" / "star_split_ratio_100-2575638-12.fits"
    te_path = out / "rand_split" / "star_split_ratio_0-2575638-12.fits"
    assert tr_path.is_file()
    assert te_path.is_file()
    assert len(fits.getdata(tr_path, 2)) == 25
    assert len(fits.getdata(te_path, 2)) == 0

    # StarColour handles an empty reserve catalogue cleanly.
    col_cat = tmp_path / "colours.fits"
    fits.BinTableHDU.from_columns(
        [
            fits.Column("RA", "D", array=[144.0]),
            fits.Column("DEC", "D", array=[60.0]),
            fits.Column("GI", "E", array=[1.2]),
            fits.Column("REMOVE", "L", array=[False]),
        ]
    ).writeto(col_cat)
    sc_out = tmp_path / "sc_out"
    sc_out.mkdir()
    StarColour(str(col_cat)).process(
        str(tr_path),
        str(te_path),
        str(sc_out / tr_path.name),
        str(sc_out / te_path.name),
        logging.getLogger("test_sc_empty"),
    )
    assert len(fits.getdata(sc_out / tr_path.name, 2)) == 25
    assert len(fits.getdata(sc_out / te_path.name, 2)) == 0


def test_joint_stars_star_fit_rebuilds_precision_and_matches_refits(tmp_path):
    """For joint_stars across a top-row and bottom-row CCD:
    - STAR_FIT rebuilds (P, u) to machine precision,
    - saved LOO shift matches an explicit refit without each star,
    - rebuilt pair-out residuals match an explicit refit without a pair of stars,
    - reserve mode grids are bit-for-bit identical whether return_fit is on or off.
    """
    rng = np.random.default_rng(11)
    model = galsim.Moffat(beta=3.5, fwhm=4.0).drawImage(
        nx=73, ny=73, scale=SAMPLING, method="sb", dtype=float
    ).array
    modes = np.zeros((6, 73, 73))
    modes[0] = model

    ccds_all = {}
    ccds_rsv = {}
    for ccd in (4, 22):  # top-row (rotated) and bottom-row
        tr = tmp_path / f"star_split_ratio_100-2236653-{ccd}.fits"
        x, y = _write_star_ldac(tr, ccd, rng, n_stars=28)
        ccds_all[ccd] = {
            "modes": modes,
            "sampling": SAMPLING,
            "accepted": np.column_stack([x, y]),
            "train": str(tr),
            "reserve": None,
        }
        tr80 = tmp_path / f"star_split_ratio_80-2236653-{ccd}.fits"
        te20 = tmp_path / f"star_split_ratio_20-2236653-{ccd}.fits"
        x80, y80 = _write_star_ldac(tr80, ccd, rng, n_stars=22)
        _write_star_ldac(te20, ccd, rng, n_stars=6)
        ccds_rsv[ccd] = {
            "modes": modes,
            "sampling": SAMPLING,
            "accepted": np.column_stack([x80, y80]),
            "train": str(tr80),
            "reserve": str(te20),
        }

    # Reserve mode parity: return_fit=False vs return_fit=True produce identical grids.
    g_plain = sf.star_fields(ccds_rsv, return_fit=False)
    g_with, fits_rsv = sf.star_fields(ccds_rsv, return_fit=True)
    for ccd in (4, 22):
        np.testing.assert_array_equal(g_plain[ccd], g_with[ccd])
        assert fits_rsv[ccd][1]["has_reserve"] is True

    # No-reserve mode: every selected star is fitted in all 4 slots.
    grids, star_fits = sf.star_fields(ccds_all, return_fit=True)
    psf_paths = []
    for ccd in (4, 22):
        np.testing.assert_array_equal(grids[ccd][0], grids[ccd][1])
        np.testing.assert_array_equal(grids[ccd][0], grids[ccd][2])
        np.testing.assert_array_equal(grids[ccd][0], grids[ccd][3])
        psf_p = tmp_path / f"star_split_ratio_100-2236653-{ccd}.psf"
        hdul = fits.HDUList([fits.PrimaryHDU()])
        sf.write_star_field(hdul, grids[ccd], modes[0], star_fit=star_fits[ccd], ccd=ccd)
        hdul.writeto(psf_p, overwrite=True)
        psf_paths.append(psf_p)

    stars, meta = sf_fit.read_star_fit_exposure(psf_paths)
    assert meta["kernel"] == "exp"
    assert meta["has_reserve"] is False
    assert meta["shared_optics"] is False
    assert len(stars) == meta["n_stars"]
    assert np.all(np.isfinite(stars["RA"])) and np.all(np.isfinite(stars["DEC"]))

    P, u = sf_fit.rebuild_exposure_precision(stars, meta)
    y_mat = np.vstack([stars["Y_G1"], stars["Y_G2"], stars["Y_T"]])
    n_mat = np.vstack([stars["N_G1"], stars["N_G2"], stars["N_T"]])
    d = np.diagonal(P, axis1=1, axis2=2)
    rebuilt_shift = -(1.0 / d - n_mat) * u
    saved_shift = np.vstack([stars["DG1_LOO"], stars["DG2_LOO"], stars["DT_LOO"]])
    np.testing.assert_allclose(rebuilt_shift, saved_shift, rtol=1e-12, atol=1e-13)

    # Check exact pair-out residuals against direct matrix refit with pair (i, j) dropped.
    E_pair = sf_fit.pair_out_residuals(P, u)
    for i, j in ((0, 5), (3, len(stars) - 2)):
        keep = np.ones(len(stars), dtype=bool)
        keep[[i, j]] = False
        stars_sub = stars[keep]
        P_sub, u_sub = sf_fit.rebuild_exposure_precision(stars_sub, meta)
        # Recompute K(target, sub) via star_field.points/covariance for shape and size.
        pts_all = {
            q: np.concatenate([
                sf.points(c, *reg.ccd_coordinates(np.column_stack([stars["X"][stars["CCD_NB"] == c], stars["Y"][stars["CCD_NB"] == c]])))[q]
                for c in (4, 22)
            ])
            for q in ("ccd", "xy", "modes", "poly")
        }
        pts_sub = {q: v[keep] for q, v in pts_all.items()}
        pts_ij = {q: v[[i, j]] for q, v in pts_all.items()}
        for comp, scales in ((0, sf.SCALES["shape"]), (1, sf.SCALES["shape"]), (2, sf.SCALES["size"])):
            pred_ij = sf.covariance(pts_ij, pts_sub, scales) @ u_sub[comp]
            refit_e_i = y_mat[comp, i] - pred_ij[0]
            refit_e_j = y_mat[comp, j] - pred_ij[1]
            assert E_pair[comp, i, j] == pytest.approx(refit_e_i, abs=1e-12)
            assert E_pair[comp, j, i] == pytest.approx(refit_e_j, abs=1e-12)


@pytest.mark.parametrize("prior_mode", ["stack5", "stack5_shared_optics"])
def test_jax_nonaffine_no_reserve_star_fit_and_validation(tmp_path, prior_mode):
    """End-to-end no-reserve fit + STAR_FIT + LOO validation on top and bottom CCDs
    for both stack5 and stack5_shared_optics."""
    rng = np.random.default_rng(101 if prior_mode == "stack5" else 202)
    ccds = (4, 22)  # top-row (rotated) and bottom-row
    train_paths = []
    empty_rsv_paths = []
    for ccd in ccds:
        tr = tmp_path / f"star_split_ratio_100-2236653-{ccd}.fits"
        _write_star_ldac(tr, ccd, rng, n_stars=32)
        train_paths.append(str(tr))
        te = tmp_path / f"star_split_ratio_0-2236653-{ccd}.fits"
        with fits.open(tr) as hdul:
            empty_obj = fits.BinTableHDU(hdul[2].data[:0], name="LDAC_OBJECTS")
            fits.HDUList([hdul[0], hdul[1], empty_obj]).writeto(te, overwrite=True)
        empty_rsv_paths.append(str(te))

    out_psf = tmp_path / "psf"
    summary = jax_pipe.run_standalone_rung2_exposure(
        train_paths=train_paths,
        reserve_paths=empty_rsv_paths,
        out_psf_dir=str(out_psf),
        prior_mode=prior_mode,
        chromatic_mode="none",
        backend="cpu",
    )
    assert summary["status"] == "ok"

    psf_paths = [out_psf / f"star_split_ratio_100-2236653-{ccd}.psf" for ccd in ccds]
    stars, meta = sf_fit.read_star_fit_exposure(psf_paths)
    assert meta["has_reserve"] is False
    assert meta["shared_optics"] is (prior_mode == "stack5_shared_optics")
    assert meta["kernel"] == ("aniso_vonkarman" if meta["shared_optics"] else "aniso_exp")
    assert len(stars) == meta["n_stars"] >= 50

    # Rebuild (P, u) from STAR_FIT alone and verify LOO shift matches saved DG*_LOO.
    P, u = sf_fit.rebuild_exposure_precision(stars, meta)
    n_mat = np.vstack([stars["N_G1"], stars["N_G2"], stars["N_T"]])
    d = np.diagonal(P, axis1=1, axis2=2)
    rebuilt_shift = -(1.0 / d - n_mat) * u
    saved_shift = np.vstack([stars["DG1_LOO"], stars["DG2_LOO"], stars["DT_LOO"]])
    # Coupled 3x3 Fisher off-diagonals are ~1-3%, so decoupled rebuild agrees closely.
    np.testing.assert_allclose(rebuilt_shift, saved_shift, rtol=0.05, atol=2e-4)

    # Run validation on each CCD passing the EMPTY star_split_ratio_0 catalogue:
    # it resolves star_split_ratio_100 beside it, covers every fitted star, and
    # applies the saved LOO shift before rendering (preserving g2 sign on top & bottom chips).
    val_dir = tmp_path / "val"
    val_dir.mkdir()
    for ccd, psf_p, te_p in zip(ccds, psf_paths, empty_rsv_paths):
        PSFExInterpolator(
            str(psf_p),
            te_p,
            str(val_dir),
            f"-2236653-{ccd}",
            logging.getLogger("test_val_all"),
            pos_params=["XWIN_IMAGE", "YWIN_IMAGE"],
            star_thresh=10,
            chi2_thresh=10,
        ).process_validation()
        val_cat = fits.getdata(val_dir / f"validation_psf-2236653-{ccd}.fits", 2)
        sf_ccd = stars[stars["CCD_NB"] == ccd]
        assert len(val_cat) == len(sf_ccd)
        np.testing.assert_allclose(val_cat["X"], sf_ccd["X"], atol=1e-6)
        np.testing.assert_allclose(val_cat["Y"], sf_ccd["Y"], atol=1e-6)
        # HSM_*_PSF - HSM_*_PSF_GAL matches the saved LOO shift in both g1 and g2
        # (including sign on the 180-deg rotated top CCD 4!).
        dg1_cat = val_cat["HSM_G1_PSF"] - val_cat["HSM_G1_PSF_GAL"]
        dg2_cat = val_cat["HSM_G2_PSF"] - val_cat["HSM_G2_PSF_GAL"]
        dlnT_cat = np.log(val_cat["HSM_T_PSF"] / val_cat["HSM_T_PSF_GAL"])
        np.testing.assert_allclose(dg1_cat, sf_ccd["DG1_LOO"], rtol=0.15, atol=4e-4)
        np.testing.assert_allclose(dg2_cat, sf_ccd["DG2_LOO"], rtol=0.15, atol=4e-4)
        np.testing.assert_allclose(dlnT_cat, sf_ccd["DT_LOO"], rtol=0.15, atol=1e-3)
        # Verify positive correlation (catches any sign flip on top-row g2!).
        if np.std(sf_ccd["DG2_LOO"]) > 1e-5:
            assert np.corrcoef(dg2_cat, sf_ccd["DG2_LOO"])[0, 1] > 0.98

    # Verify load_exposure_fit matches shear_psf_leakage.left_out.ExposureFit contract
    # (ra, dec, row, P, u with size component scaled to HSM_T [arcsec^2] units).
    all_vals = [fits.getdata(val_dir / f"validation_psf-2236653-{c}.fits", 2) for c in ccds]
    cat_ccd = np.concatenate([np.full(len(v), c, dtype=np.int32) for c, v in zip(ccds, all_vals)])
    cat_x = np.concatenate([v["X"] for v in all_vals])
    cat_y = np.concatenate([v["Y"] for v in all_vals])
    cat_t = np.concatenate([v["HSM_T_STAR"] for v in all_vals])
    ef = sf_fit.load_exposure_fit(
        stars, meta, cat_ccd=cat_ccd, cat_x=cat_x, cat_y=cat_y, cat_t_star=cat_t
    )
    assert set(ef) == {"ra", "dec", "row", "P", "u"}
    assert ef["P"].shape == (3, len(stars), len(stars))
    assert ef["u"].shape == (3, len(stars))
    assert np.all(ef["row"] >= 0)
    # Check that size scaling transforms shift by exactly T_star [arcsec^2].
    P_rel, u_rel = sf_fit.rebuild_exposure_precision(stars, meta, size_units="relative")
    E_rel = sf_fit.pair_out_residuals(P_rel, u_rel)
    E_T = sf_fit.pair_out_residuals(ef["P"], ef["u"])
    np.testing.assert_allclose(E_T[:2], E_rel[:2], rtol=1e-13, atol=1e-13)
    np.testing.assert_allclose(E_T[2], E_rel[2] * cat_t[ef["row"]][:, None], rtol=1e-11, atol=1e-11)
