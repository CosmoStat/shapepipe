"""Unit tests for Subaru HSC support in jax_psf_package and utilities.hsc."""

import numpy as np
import pytest

from shapepipe.modules.jax_psf_package.colour_term import (
    HSC_ADC_RESIDUAL_DCR_FRACTION,
    HSC_G_DT_OPT_ARCSEC2,
    HSC_G_P_SEE,
    HSC_Z_DT_OPT_ARCSEC2,
    HSC_Z_P_SEE,
)
from shapepipe.modules.jax_psf_package.data import build_camera_exposure
from shapepipe.modules.jax_psf_package.pipeline import (
    hsc_nonaffine_config,
    jax_nonaffine_star_fields,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R
from shapepipe.modules.psfex_reg_package.camera import HSC, MEGACAM, get_camera
from shapepipe.utilities.hsc import AstSkyWcs, HscCoaddPsf, _CcdPsfEntry


def test_megacam_camera_matches_psfex_reg():
    assert get_camera("megacam") is MEGACAM
    assert MEGACAM.n_ccds == 40
    for c in range(40):
        assert MEGACAM.ccd_center_fp(c) == R.ccd_center_fp(c)
        assert (MEGACAM.rot90(c) == 2) == R.is_top_ccd(c)
    fx = np.array([-5000.0, 0.0, 7500.0])
    fy = np.array([-8000.0, 1200.0, 6000.0])
    np.testing.assert_allclose(
        MEGACAM.focal_plane_poly(fx, fy), R.focal_plane_poly(fx, fy), rtol=0, atol=1e-13
    )


def test_hsc_camera_rotations_and_legendre_equivariance():
    assert get_camera("hsc") is HSC
    assert HSC.n_ccds == 104
    assert HSC.pixel_scale_arcsec == pytest.approx(0.168)
    # Representative CCDs covering all 4 quarter-turn orientations: 0, 1, 2, 3
    test_ccds = {0: 16, 1: 102, 2: 0, 3: 100}
    rng = np.random.default_rng(42)
    basis_fp = rng.normal(size=(6, 15, 15))
    u_loc = np.array([-0.7, 0.2, 0.85])
    v_loc = np.array([0.4, -0.6, 0.15])
    psi_loc = R.ortho_design(u_loc, v_loc)

    for k, c in test_ccds.items():
        assert HSC.rot90(c) == k
        u_fp, v_fp = HSC.local_uv_to_fp_uv(c, u_loc, v_loc)
        psi_fp = R.ortho_design(u_fp, v_fp)

        # Evaluate in FP frame then rotate stamp to local
        st_fp = np.einsum("nm,mij->nij", psi_fp, basis_fp)
        st_loc_expected = HSC.rotate_stamp_to_local(st_fp, c)

        # Transform basis to local then evaluate in local frame
        basis_loc = HSC.global_basis_to_local(basis_fp, c)
        st_loc_got = np.einsum("nm,mij->nij", psi_loc, basis_loc)

        np.testing.assert_allclose(st_loc_got, st_loc_expected, atol=1e-12)

        # Verify offset rotation matches stamp rotation on an off-center dot
        dot_loc = np.zeros((11, 11))
        dx, dy = 3, 1
        dot_loc[5 + dy, 5 + dx] = 1.0
        dot_fp = HSC.rotate_stamp_to_fp(dot_loc, c)
        off_fp = HSC.local_offset_to_fp(c, np.array([[float(dx), float(dy)]]))[0]
        yy, xx = np.argwhere(dot_fp > 0.5)[0]
        assert (xx - 5, yy - 5) == (int(round(off_fp[0])), int(round(off_fp[1])))


def test_hsc_nonaffine_config_preserves_free_dcr_strength():
    cfg_g = hsc_nonaffine_config("g")
    assert cfg_g.camera is HSC
    assert cfg_g.chromatic.phys.p_see == pytest.approx(HSC_G_P_SEE)
    assert cfg_g.chromatic.phys.dT_opt_arcsec2 == pytest.approx(HSC_G_DT_OPT_ARCSEC2)
    assert cfg_g.chromatic.phys.c_dcr_size == pytest.approx(HSC_ADC_RESIDUAL_DCR_FRACTION)
    assert cfg_g.chromatic.phys.c_dcr_ellip == pytest.approx(HSC_ADC_RESIDUAL_DCR_FRACTION)
    assert cfg_g.use_brighter_fatter is True
    assert cfg_g.bf_2d_stage1 is True

    cfg_z_free = hsc_nonaffine_config("z", dcr_size_scale=0.12, dcr_ellip_scale=0.08)
    assert cfg_z_free.chromatic.phys.p_see == pytest.approx(HSC_Z_P_SEE)
    assert cfg_z_free.chromatic.phys.dT_opt_arcsec2 == pytest.approx(HSC_Z_DT_OPT_ARCSEC2)
    assert cfg_z_free.chromatic.phys.c_dcr_size == pytest.approx(0.12)
    assert cfg_z_free.chromatic.phys.c_dcr_ellip == pytest.approx(0.08)


def test_hsc_end_to_end_fit_and_coadd_entry_injection():
    """Smoke test: fit 104-CCD HSC visit (including 90-deg CCDs 100-103) and inject into HscCoaddPsf."""
    rng = np.random.default_rng(7)
    n_nat = 35
    half = n_nat // 2
    yy, xx = np.mgrid[:n_nat, :n_nat]
    # Place 6 stars per CCD across all 104 CCDs (624 stars total) for fast smoke test
    ccds = np.repeat(np.arange(104, dtype=np.int32), 6)
    n = len(ccds)
    pos_x = rng.uniform(100.0, 1948.0, size=n)
    pos_y = rng.uniform(100.0, 4076.0, size=n)
    pos_ccd = np.column_stack([pos_x, pos_y])
    off_loc = rng.uniform(-0.4, 0.4, size=(n, 2))
    mag = rng.uniform(18.5, 21.5, size=n)
    flux = 10.0 ** (-0.4 * (mag - 28.0))
    sky_std = np.full(n, 8.0)
    gain = np.full(n, 3.0)

    # Known smooth Gaussian PSF in focal-plane frame with slight radial e1
    vig_loc = np.empty((n, n_nat, n_nat), dtype=np.float32)
    msk_loc = np.ones((n, n_nat, n_nat), dtype=bool)
    for i in range(n):
        c = int(ccds[i])
        u_l, v_l = HSC.ccd_coordinates(pos_ccd[i : i + 1])
        u_f, v_f = HSC.local_uv_to_fp_uv(c, u_l, v_l)
        cx, cy = HSC.ccd_center_fp(c)
        lx_f, ly_f = HSC.ccd_half_size_fp(c)
        fx = cx + float(u_f[0]) * lx_f
        fy = cy + float(v_f[0]) * ly_f
        sig = 2.0 * (1.0 + 0.03 * (fx / 17500.0) ** 2)
        g1 = 0.02 * (fx / 17500.0)
        g2 = -0.015 * (fy / 17500.0)
        off_fp = HSC.local_offset_to_fp(c, off_loc[i : i + 1])[0]
        dx = xx - half - off_fp[0]
        dy = yy - half - off_fp[1]
        # Elliptical Gaussian in FP frame
        q = ((1.0 - g1) * dx**2 + (1.0 + g1) * dy**2 - 2.0 * g2 * dx * dy) / (2.0 * sig**2)
        st_fp = np.exp(-q)
        st_fp /= st_fp.sum()
        st_loc = HSC.rotate_stamp_to_local(st_fp, c)
        vig_loc[i] = (flux[i] * st_loc + rng.normal(0.0, sky_std[i], size=(n_nat, n_nat))).astype(np.float32)

    snr = flux / (sky_std * np.sqrt(4.0 * np.pi * 2.0**2))
    exp = build_camera_exposure(
        eid=999001,
        ccd=ccds,
        vignets_local=vig_loc,
        masks_local=msk_loc,
        pos_ccd=pos_ccd,
        offsets_local=off_loc,
        sky_std=sky_std,
        gain=gain,
        snr=snr,
        mag=mag,
        camera=HSC,
    )
    cfg = hsc_nonaffine_config("g", chromatic_mode="none")
    cfg.n_pcg_pass1 = 15
    cfg.n_pcg_pass2 = 10
    cfg.eb_max_stars = 256
    cfg.two_pass_selection = False
    out = jax_nonaffine_star_fields(exp, cfg)
    assert len(out) == 104
    assert 102 in out and 100 in out
    assert out[102]["B_loc"].shape[0] == 6
    assert out[102]["grid"].shape[0] == 4
    assert out[102]["camera"] == "hsc"
    assert np.all(np.isfinite(out[102]["B_loc"]))
    assert np.all(np.isfinite(out[102]["grid"]))


def test_hsc_coadd_psf_set_entry_jax_psf_all_rotations():
    """Verify HscCoaddPsf.set_entry_jax_psf + evaluate() across all 4 CCD orientations."""
    from astropy.wcs import WCS

    coadd_wcs = WCS(naxis=2)
    coadd_wcs.wcs.crpix = [500.0, 500.0]
    coadd_wcs.wcs.cdelt = [-0.168 / 3600.0, 0.168 / 3600.0]
    coadd_wcs.wcs.crval = [180.0, 30.0]
    coadd_wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]

    class _SimpleWcs:
        def __init__(self, rot_k):
            self.rot_k = rot_k

        def sky_to_pixel(self, ra, dec):
            cx, cy = coadd_wcs.all_world2pix(ra, dec, 0)
            dx, dy = np.asarray(cx) - 500.0, np.asarray(cy) - 500.0
            # Map FP (dx, dy) to local CCD coords rotated by -k
            if self.rot_k == 0:
                lx, ly = dx, dy
            elif self.rot_k == 1:
                lx, ly = dy, -dx
            elif self.rot_k == 2:
                lx, ly = -dx, -dy
            else:
                lx, ly = -dy, dx
            return HSC.xc + lx, HSC.yc + ly

    # Build an asymmetric Gaussian stamp in FP frame on a 0.7-px grid
    n_mod = 51
    half = n_mod // 2
    yy, xx = np.mgrid[:n_mod, :n_mod]
    dx = (xx - half) * 0.7
    dy = (yy - half) * 0.7
    base_fp = np.exp(-((dx - 0.3) ** 2 / (2.0 * 2.2**2) + (dy + 0.1) ** 2 / (2.0 * 1.8**2)))
    base_fp /= base_fp.sum()
    deriv_fp = np.zeros((3, n_mod, n_mod), dtype=np.float64)
    deriv_fp[0] = (dx**2 - dy**2) * base_fp * 0.05

    coadd_stamps = {}
    for k, cid in ((0, 16), (1, 102), (2, 0), (3, 100)):
        psf = object.__new__(HscCoaddPsf)
        psf.wcs = coadd_wcs
        psf.warp_order = 3
        psf.ap12_normalize = True
        psf.band = "g"
        psf.entries = [
            _CcdPsfEntry(
                ccd_id=cid,
                weight=1.0,
                bbox=(0.0, 0.0, 2047.0, 4175.0),
                polygon=None,
                wcs=_SimpleWcs(k),
                basis=np.zeros((6, 5, 5)),
                pixstep=0.5,
                degree=2,
                ctx_offset=np.array([1023.5, 2087.5]),
                ctx_scale=np.array([1024.0, 2088.0]),
                coadd_bbox=(0.0, 1000.0, 0.0, 1000.0),
                f_ap12=1.0,
            )
        ]
        B_loc = np.zeros((6, n_mod, n_mod), dtype=np.float64)
        B_loc[0] = HSC.rotate_stamp_to_local(base_fp, cid)
        grid = np.zeros((4, 3, 19, 9), dtype=np.float64)
        grid[0, 0] = 0.02
        stamps_loc = HSC.rotate_stamp_to_local(deriv_fp, cid)
        ccd_out = dict(
            B_loc=B_loc,
            grid=grid,
            stamps=stamps_loc,
            sampling=0.7,
            polzero1=HSC.xc,
            polscal1=HSC.lx,
            polzero2=HSC.yc,
            polscal2=HSC.ly,
        )
        psf.set_entry_jax_psf(0, ccd_out, slot=0)
        st = psf.evaluate(500.0, 500.0, stamp_size=35, offset=(0.2, -0.15))
        assert st is not None
        assert st.shape == (35, 35)
        assert np.isclose(st.sum(), 1.0, atol=1e-12)
        coadd_stamps[k] = st

    # All 4 CCD orientations must render the identical coadd PSF stamp
    for k in (1, 2, 3):
        np.testing.assert_allclose(coadd_stamps[k], coadd_stamps[0], atol=1e-6)
