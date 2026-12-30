"""Unit and property tests for ``shapepipe.utilities.hsc``."""

from types import SimpleNamespace

import galsim
import numpy as np
import pytest
from astropy.io import fits
from scipy.ndimage import gaussian_filter

from shapepipe.modules.ngmix_package import aperture, numba_metacal
from shapepipe.modules.ngmix_package import ngmix as sp_ngmix
from shapepipe.utilities import hsc


def _ast_frame_set(ra0_deg, dec0_deg, ccd_scale_arcsec, rot_deg, cx, cy):
    """Build a valid LSST AST FrameSet string for a rotated linear CCD."""
    ra0 = np.deg2rad(ra0_deg)
    dec0 = np.deg2rad(dec0_deg)
    # Orthogonal matrix mapping native pole [0, 0, 1] -> ICRS (ra0, dec0)
    # Matching AST's convention: col2 = v_ref, col1 = East, col0 = -North
    sin_a, cos_a = np.sin(ra0), np.cos(ra0)
    sin_d, cos_d = np.sin(dec0), np.cos(dec0)
    rot_mat = np.array(
        [
            [sin_d * cos_a, -sin_a, cos_d * cos_a],
            [sin_d * sin_a, cos_a, cos_d * sin_a],
            [-cos_d, 0.0, sin_d],
        ],
        dtype=np.float64,
    )

    # Pixel -> focal (mm, 0.015 mm/px)
    mm_per_px = 0.015
    c_f1 = -mm_per_px * cx
    c_f2 = mm_per_px
    c_f4 = -mm_per_px * cy
    c_f6 = mm_per_px
    # Inverse focal -> pixel
    inv_mm = 1.0 / mm_per_px

    # Focal (mm) -> IWC (deg), rotated by rot_deg
    deg_per_mm = (ccd_scale_arcsec / 3600.0) / mm_per_px
    th = np.deg2rad(rot_deg)
    ct, st = np.cos(th), np.sin(th)
    a11, a12 = deg_per_mm * ct, -deg_per_mm * st
    a21, a22 = deg_per_mm * st, deg_per_mm * ct
    inv_deg = 1.0 / deg_per_mm
    b11, b12 = inv_deg * ct, inv_deg * st
    b21, b22 = -inv_deg * st, inv_deg * ct

    m_lines = "\n".join(
        f"                  M{r * 3 + c} = {rot_mat[r, c]:.17g}"
        for r in range(3)
        for c in range(3)
    )
    return f"""1 SkyWcs 0  Begin FrameSet
    Map2 =
       Begin PolyMap
          Nin = 2
          NCF1 = 3
          NCF2 = 3
          CF1 = {c_f1:.17g}
          CF2 = {c_f2:.17g}
          CF3 = 0.0
          CF4 = {c_f4:.17g}
          CF5 = 0.0
          CF6 = {c_f6:.17g}
          PF3 = 1
          PF6 = 1
          PF9 = 1
          PF12 = 1
          NCI1 = 3
          NCI2 = 3
          CI1 = {cx:.17g}
          CI2 = {inv_mm:.17g}
          CI3 = 0.0
          CI4 = {cy:.17g}
          CI5 = 0.0
          CI6 = {inv_mm:.17g}
          PI3 = 1
          PI6 = 1
          PI9 = 1
          PI12 = 1
       End PolyMap
    Map3 =
       Begin PolyMap
          Nin = 2
          NCF1 = 3
          NCF2 = 3
          CF1 = 0.0
          CF2 = {a11:.17g}
          CF3 = {a12:.17g}
          CF4 = 0.0
          CF5 = {a21:.17g}
          CF6 = {a22:.17g}
          PF3 = 1
          PF6 = 1
          PF9 = 1
          PF12 = 1
          NCI1 = 3
          NCI2 = 3
          CI1 = 0.0
          CI2 = {b11:.17g}
          CI3 = {b12:.17g}
          CI4 = 0.0
          CI5 = {b21:.17g}
          CI6 = {b22:.17g}
          PI3 = 1
          PI6 = 1
          PI9 = 1
          PI12 = 1
       End PolyMap
    Map4 =
       Begin CmpMap
          MapA =
             Begin MatrixMap
{m_lines}
             End MatrixMap
          MapB =
             Begin ZoomMap
                Zoom = {180.0 / np.pi:.17g}
             End ZoomMap
       End CmpMap
 End FrameSet
"""


def _gaussian_stamp_grid(size, sigma_px, e1=0.0, e2=0.0, pixstep=0.5):
    """Render an elliptical 2D Gaussian on a PSFEx model grid."""
    half = size // 2
    coords = (np.arange(size, dtype=np.float64) - half) * pixstep
    gx, gy = np.meshgrid(coords, coords)
    # Distortion e -> axis ratio & PA via 2x2 covariance matrix
    # e1 = (Mxx - Myy)/(Mxx + Myy), e2 = 2 Mxy / (Mxx + Myy)
    # det(M)^(1/4) = sigma_px -> Mxx + Myy = 2 sigma_px^2 / sqrt(1 - e^2)
    e2_sq = e1 * e1 + e2 * e2
    tr = 2.0 * (sigma_px**2) / np.sqrt(1.0 - e2_sq)
    mxx = 0.5 * tr * (1.0 + e1)
    myy = 0.5 * tr * (1.0 - e1)
    mxy = 0.5 * tr * e2
    det = mxx * myy - mxy * mxy
    inv_xx = myy / det
    inv_yy = mxx / det
    inv_xy = -mxy / det
    q = inv_xx * gx * gx + 2.0 * inv_xy * gx * gy + inv_yy * gy * gy
    img = np.exp(-0.5 * q)
    img /= img.sum()
    return img


def _write_synthetic_hsc_coadd(
    path,
    ccd_specs,
    ra0=150.0,
    dec0=50.0,
    shape=(256, 256),
    coadd_scale=0.18577,
    band="g",
    image=None,
    mask=None,
    variance=None,
    extra_mask_bits=None,
):
    """Write a minimal valid LSST HSC coadd FITS file with CoaddPsf."""
    ny, nx = shape
    if image is None:
        image = np.zeros((ny, nx), dtype=np.float32)
    if mask is None:
        mask = np.zeros((ny, nx), dtype=np.int32)
    if variance is None:
        variance = np.full((ny, nx), 0.04, dtype=np.float32)

    # Archive layout:
    # HDU 4: ARCHIVE_INDEX (AR_HDU=5, 1-based)
    # HDU 5 (+1): FilterLabel
    # HDU 6 (+2): SkyWcs
    # HDU 7 (+3): Polygon
    # HDU 8 (+4): CoaddPsf meta (cat.persistable=0)
    # HDU 9 (+5): CoaddPsf inputs (cat.persistable=1)
    # HDU 10 (+6): PsfexPsf meta (cat.persistable=0)
    # HDU 11 (+7): PsfexPsf data (cat.persistable=1)
    pri_hdr = fits.Header()
    pri_hdr["AR_HDU"] = 5
    pri_hdr["HIERARCH FILTER_ID"] = 1
    pri_hdr["PSF_ID"] = 100
    pri_hdr["HIERARCH VARIANCE_SCALE"] = 1.05
    hdu0 = fits.PrimaryHDU(header=pri_hdr)

    img_hdr = fits.Header()
    img_hdr["EXTNAME"] = "IMAGE"
    img_hdr["WCSAXES"] = 2
    img_hdr["CTYPE1"] = "RA---TAN"
    img_hdr["CTYPE2"] = "DEC--TAN"
    img_hdr["CRPIX1"] = nx / 2.0 + 1.0
    img_hdr["CRPIX2"] = ny / 2.0 + 1.0
    img_hdr["CRVAL1"] = ra0
    img_hdr["CRVAL2"] = dec0
    img_hdr["CD1_1"] = -coadd_scale / 3600.0
    img_hdr["CD1_2"] = 0.0
    img_hdr["CD2_1"] = 0.0
    img_hdr["CD2_2"] = coadd_scale / 3600.0
    img_hdr["RADESYS"] = "ICRS"
    img_hdr["LTV1"] = 0.0
    img_hdr["LTV2"] = 0.0
    hdu1 = fits.ImageHDU(data=image, header=img_hdr, name="IMAGE")

    mask_hdr = fits.Header()
    mask_hdr["EXTNAME"] = "MASK"
    mask_hdr["MP_BAD"] = 0
    mask_hdr["MP_SAT"] = 1
    mask_hdr["MP_EDGE"] = 4
    mask_hdr["HIERARCH MP_NO_DATA"] = 8
    mask_hdr["HIERARCH MP_SUSPECT"] = 7
    mask_hdr["HIERARCH MP_UNMASKEDNAN"] = 12
    if extra_mask_bits:
        for mname, mbit in extra_mask_bits.items():
            key = f"MP_{mname}" if len(mname) <= 5 else f"HIERARCH MP_{mname}"
            mask_hdr[key] = int(mbit)
    hdu2 = fits.ImageHDU(data=mask, header=mask_hdr, name="MASK")
    hdu3 = fits.ImageHDU(data=variance, name="VARIANCE")

    idx_rows = []
    # FilterLabel (id=1, cat.archive=1)
    idx_rows.append((1, 1, 0, 0, 1, "FilterLabel", "lsst.afw.image"))
    hdu_filt = fits.BinTableHDU.from_columns(
        [fits.Column(name="band", format="16A", array=[band])],
        name="FilterLabel",
    )

    # CoaddPsf meta (id=100, cat.archive=4, persistable=0)
    idx_rows.append((100, 4, 0, 0, 1, "CoaddPsf", "lsst.meas.algorithms"))
    idx_rows.append(
        (100, 5, 1, 0, len(ccd_specs), "CoaddPsf", "lsst.meas.algorithms")
    )
    hdu_cp_meta = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="coaddwcs", format="1J", array=[0]),
            fits.Column(
                name="warpingkernelname", format="16A", array=["lanczos5"]
            ),
        ],
        name="CoaddPsf",
    )

    wcs_blobs = []
    poly_vx, poly_vy = [], []
    cp_rows = []
    psf0_rows = []
    psf1_rows = []

    next_id = 200
    poly_row_cursor = 0
    for i, spec in enumerate(ccd_specs):
        wcs_id = next_id
        next_id += 1
        poly_id = next_id
        next_id += 1
        psf_id = next_id
        next_id += 1

        ast_str = _ast_frame_set(
            ra0_deg=spec.get("ra0", ra0),
            dec0_deg=spec.get("dec0", dec0),
            ccd_scale_arcsec=spec.get("ccd_scale", 0.168),
            rot_deg=spec.get("rot_deg", 0.0),
            cx=spec.get("cx", 1000.0),
            cy=spec.get("cy", 1000.0),
        )
        wcs_blobs.append(
            np.frombuffer(ast_str.encode("ascii"), dtype=np.uint8)
        )
        idx_rows.append((wcs_id, 2, 0, i, 1, "SkyWcs", "lsst.afw.geom"))

        poly = np.asarray(spec["polygon"], dtype=np.float64)
        idx_rows.append(
            (
                poly_id,
                3,
                0,
                poly_row_cursor,
                len(poly),
                "Polygon",
                "lsst.afw.geom",
            )
        )
        poly_vx.extend(poly[:, 0].tolist())
        poly_vy.extend(poly[:, 1].tolist())
        poly_row_cursor += len(poly)

        idx_rows.append(
            (psf_id, 6, 0, i, 1, "PsfexPsf", "lsst.meas.extensions.psfex")
        )
        idx_rows.append(
            (psf_id, 7, 1, i, 1, "PsfexPsf", "lsst.meas.extensions.psfex")
        )

        bbox = spec.get("bbox", (0, 0, 2047, 4175))
        cp_rows.append(
            (
                wcs_id,
                psf_id,
                poly_id,
                spec.get("detector", i),
                bbox[0],
                bbox[1],
                bbox[2],
                bbox[3],
                spec["weight"],
            )
        )

        pixstep = spec.get("pixstep", 0.5)
        basis = np.asarray(spec["basis"], dtype=np.float32)
        ncomp, ny_b, nx_b = basis.shape
        psf0_rows.append((pixstep,))
        psf1_rows.append(
            (
                spec.get("degree", 0),
                np.array([nx_b, ny_b, ncomp], dtype=np.int32),
                basis.ravel(),
                np.asarray(
                    spec.get("ctx_offset", [1000.0, 1000.0]), dtype=np.float64
                ),
                np.asarray(
                    spec.get("ctx_scale", [1000.0, 1000.0]), dtype=np.float64
                ),
            )
        )

    hdu_idx = fits.BinTableHDU.from_columns(
        [
            fits.Column(
                name="id", format="1J", array=[r[0] for r in idx_rows]
            ),
            fits.Column(
                name="cat.archive", format="1J", array=[r[1] for r in idx_rows]
            ),
            fits.Column(
                name="cat.persistable",
                format="1J",
                array=[r[2] for r in idx_rows],
            ),
            fits.Column(
                name="row0", format="1J", array=[r[3] for r in idx_rows]
            ),
            fits.Column(
                name="nrows", format="1J", array=[r[4] for r in idx_rows]
            ),
            fits.Column(
                name="name", format="32A", array=[r[5] for r in idx_rows]
            ),
            fits.Column(
                name="module", format="32A", array=[r[6] for r in idx_rows]
            ),
        ],
        name="ARCHIVE_INDEX",
    )

    hdu_wcs = fits.BinTableHDU.from_columns(
        [
            fits.Column(
                name="wcs",
                format="QB()",
                array=np.array(wcs_blobs, dtype=object),
            )
        ],
        name="SkyWcs",
    )
    hdu_poly = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="vertices_x", format="1D", array=poly_vx),
            fits.Column(name="vertices_y", format="1D", array=poly_vy),
        ],
        name="Polygon",
    )
    hdu_cp_inp = fits.BinTableHDU.from_columns(
        [
            fits.Column(
                name="wcs", format="1J", array=[r[0] for r in cp_rows]
            ),
            fits.Column(
                name="psf", format="1J", array=[r[1] for r in cp_rows]
            ),
            fits.Column(
                name="validPolygon", format="1J", array=[r[2] for r in cp_rows]
            ),
            fits.Column(
                name="detector", format="1J", array=[r[3] for r in cp_rows]
            ),
            fits.Column(
                name="bbox_min_x", format="1J", array=[r[4] for r in cp_rows]
            ),
            fits.Column(
                name="bbox_min_y", format="1J", array=[r[5] for r in cp_rows]
            ),
            fits.Column(
                name="bbox_max_x", format="1J", array=[r[6] for r in cp_rows]
            ),
            fits.Column(
                name="bbox_max_y", format="1J", array=[r[7] for r in cp_rows]
            ),
            fits.Column(
                name="weight", format="1D", array=[r[8] for r in cp_rows]
            ),
        ],
        name="CoaddPsf",
    )
    hdu_psf0 = fits.BinTableHDU.from_columns(
        [
            fits.Column(
                name="_pixstep", format="1E", array=[r[0] for r in psf0_rows]
            )
        ],
        name="PsfexPsf",
    )
    comp_len = len(psf1_rows[0][2])
    hdu_psf1 = fits.BinTableHDU.from_columns(
        [
            fits.Column(
                name="degree", format="1J", array=[r[0] for r in psf1_rows]
            ),
            fits.Column(
                name="_size",
                format="3J",
                array=np.array([r[1] for r in psf1_rows]),
            ),
            fits.Column(
                name="_comp",
                format=f"{comp_len}E",
                array=np.array([r[2] for r in psf1_rows]),
            ),
            fits.Column(
                name="_context_first",
                format="2D",
                array=np.array([r[3] for r in psf1_rows]),
            ),
            fits.Column(
                name="_context_second",
                format="2D",
                array=np.array([r[4] for r in psf1_rows]),
            ),
        ],
        name="PsfexPsf",
    )

    hdul = fits.HDUList(
        [
            hdu0,
            hdu1,
            hdu2,
            hdu3,
            hdu_idx,
            hdu_filt,
            hdu_wcs,
            hdu_poly,
            hdu_cp_meta,
            hdu_cp_inp,
            hdu_psf0,
            hdu_psf1,
        ]
    )
    hdul.writeto(path, overwrite=True)


def test_ast_sky_wcs_roundtrip_and_handedness():
    """Seeded random CCD orientations round-trip to <1e-9 px."""
    rng = np.random.default_rng(42)
    for _ in range(10):
        ra0 = float(rng.uniform(0.0, 360.0))
        dec0 = float(rng.uniform(-60.0, 75.0))
        scale = float(rng.uniform(0.14, 0.22))
        rot = float(rng.uniform(-180.0, 180.0))
        wcs = hsc.AstSkyWcs.from_ast_string(
            _ast_frame_set(ra0, dec0, scale, rot, 1024.0, 2048.0)
        )
        xs = rng.uniform(0.0, 2048.0, size=25)
        ys = rng.uniform(0.0, 4096.0, size=25)
        ra, dec = wcs.pixel_to_sky(xs, ys)
        xr, yr = wcs.sky_to_pixel(ra, dec)
        np.testing.assert_allclose(xr, xs, atol=1e-9)
        np.testing.assert_allclose(yr, ys, atol=1e-9)

    # Handedness check at rot=0: +x moves East (+RA), +y moves North (+Dec)
    wcs0 = hsc.AstSkyWcs.from_ast_string(
        _ast_frame_set(150.0, 50.0, 0.168, 0.0, 1000.0, 1000.0)
    )
    ra_c, dec_c = wcs0.pixel_to_sky(1000.0, 1000.0)
    ra_x, dec_x = wcs0.pixel_to_sky(1010.0, 1000.0)
    ra_y, dec_y = wcs0.pixel_to_sky(1000.0, 1010.0)
    dra_x = (ra_x - ra_c) * np.cos(np.deg2rad(dec_c)) * 3600.0
    ddec_y = (dec_y - dec_c) * 3600.0
    np.testing.assert_allclose(dra_x, 1.68, atol=1e-3)
    np.testing.assert_allclose(ddec_y, 1.68, atol=1e-3)
    np.testing.assert_allclose((dec_x - dec_c) * 3600.0, 0.0, atol=1e-3)

    with pytest.raises(ValueError, match="Unsupported AST SkyWcs"):
        hsc.AstSkyWcs.from_ast_string("Begin FrameSet\nEnd FrameSet\n")


def test_coadd_psf_recovers_rotated_weighted_moments_and_culls_polygons(
    tmp_path, monkeypatch
):
    """Warped CoaddPsf recovers exact weighted rotated Gaussian moments."""
    # Two CCDs at different rotations & weights with distinct elliptical PSFs:
    # CCD 0 covers the full tile (rot=0 deg, weight=3.0, e1=+0.12, e2=0)
    # CCD 1 covers only the right half (x_ccd >= 1000 -> East, rot=90 deg,
    # weight=1.0, e1=+0.12 in CCD frame -> rotated by 2*90=180 deg -> e1=-0.12
    # in sky frame!)
    coadd_scale = 0.18577
    ccd_scale = 0.168
    sig_ccd = 2.4  # CCD pixels
    # Basis cube: degree=0 (1 component)
    b0 = _gaussian_stamp_grid(81, sig_ccd, e1=0.12, e2=0.0, pixstep=0.5)[None]
    b1 = _gaussian_stamp_grid(81, sig_ccd, e1=0.12, e2=0.0, pixstep=0.5)[None]

    specs = [
        {
            "detector": 10,
            "weight": 3.0,
            "rot_deg": 0.0,
            "ccd_scale": ccd_scale,
            "polygon": [[100, 100], [1900, 100], [1900, 1900], [100, 1900]],
            "basis": b0,
            "degree": 0,
        },
        {
            "detector": 25,
            "weight": 1.0,
            "rot_deg": 90.0,
            "ccd_scale": ccd_scale,
            "polygon": [[100, 100], [1900, 100], [1900, 1000], [100, 1000]],
            "basis": b1,
            "degree": 0,
        },
    ]
    fits_path = tmp_path / "syn_hsc.fits"
    _write_synthetic_hsc_coadd(
        fits_path, specs, coadd_scale=coadd_scale, band="g"
    )

    psf = hsc.HscCoaddPsf(fits_path)
    assert psf.band == "g"
    assert psf.n_ccds == 2

    # Coadd center (128, 128) maps to (1000, 1000) on both CCDs; offset
    # along x to test one-CCD vs two-CCD overlap across CCD1's polygon edge.
    s_both, c_both = psf.evaluate(
        150.0, 128.0, stamp_size=51, return_contributors=True
    )
    s_one, c_one = psf.evaluate(
        100.0, 128.0, stamp_size=51, return_contributors=True
    )
    # One side is in CCD 0+1, the other in CCD 0 only
    if len(c_both) == 1:
        s_both, c_both, s_one, c_one = s_one, c_one, s_both, c_both

    assert sorted(c[0] for c in c_both) == [10, 25]
    assert [c[0] for c in c_one] == [10]
    np.testing.assert_allclose(s_one.sum(), 1.0, atol=1e-12)
    np.testing.assert_allclose(s_both.sum(), 1.0, atol=1e-12)

    # Expected coadd-pixel sigma = sig_ccd * (ccd_scale / coadd_scale)
    expected_sig = sig_ccd * (ccd_scale / coadd_scale)
    m_one = galsim.hsm.FindAdaptiveMom(galsim.Image(s_one))
    m_both = galsim.hsm.FindAdaptiveMom(galsim.Image(s_both))

    np.testing.assert_allclose(m_one.moments_sigma, expected_sig, rtol=0.01)
    # CCD0 has rot=0 -> coadd has CD1_1 < 0 (East=-x), flipping x leaves e1
    # unchanged (+0.12) and e2=0.
    np.testing.assert_allclose(m_one.observed_shape.e1, 0.12, atol=0.005)
    np.testing.assert_allclose(m_one.observed_shape.e2, 0.0, atol=0.005)

    # Overlap of weight=3 (e1=+0.12) and weight=1 (e1=-0.12): weighted mean
    # e1 is (3*0.12 - 1*0.12)/4 = +0.06 (same sigma)
    np.testing.assert_allclose(m_both.observed_shape.e1, 0.06, atol=0.01)
    np.testing.assert_allclose(m_both.observed_shape.e2, 0.0, atol=0.005)

    # Sub-pixel offset shifts PSF centroid accurately while preserving shape
    off = (0.35, -0.25)
    s_off = psf.evaluate(100.0, 128.0, stamp_size=51, offset=off)
    m_off = galsim.hsm.FindAdaptiveMom(galsim.Image(s_off))
    m_zero = galsim.hsm.FindAdaptiveMom(
        galsim.Image(
            psf.evaluate(100.0, 128.0, stamp_size=51, offset=(0.0, 0.0))
        )
    )
    np.testing.assert_allclose(
        m_off.moments_centroid.x - m_zero.moments_centroid.x, off[0], atol=0.02
    )
    np.testing.assert_allclose(
        m_off.moments_centroid.y - m_zero.moments_centroid.y, off[1], atol=0.02
    )
    np.testing.assert_allclose(
        m_off.moments_sigma, m_zero.moments_sigma, rtol=0.005
    )

    # Outside all CCD polygons returns None
    assert psf.evaluate(-5000.0, -5000.0, stamp_size=51) is None

    # Astropy fallback backend parity with fitsio
    monkeypatch.setattr(hsc, "fitsio", None)
    psf_astropy = hsc.HscCoaddPsf(fits_path)
    s_ap = psf_astropy.evaluate(150.0, 128.0, stamp_size=51)
    s_fi = psf.evaluate(150.0, 128.0, stamp_size=51)
    np.testing.assert_allclose(s_ap, s_fi, atol=1e-12)


def test_coadd_psf_degree2_spatial_variation_and_header_filter(tmp_path):
    """Degree-2 PsfexPsf polynomial basis varies spatially across a CCD."""
    # Degree-2 basis (6 terms: 1, u, u^2, v, u*v, v^2) varying size with u
    # and ellipticity with v.
    g_base = _gaussian_stamp_grid(81, 2.2, e1=0.0, e2=0.0, pixstep=0.5)
    g_wide = _gaussian_stamp_grid(81, 2.6, e1=0.0, e2=0.0, pixstep=0.5)
    g_ell = _gaussian_stamp_grid(81, 2.2, e1=0.15, e2=0.0, pixstep=0.5)
    zero = np.zeros_like(g_base)
    # Basis: c0 = g_base, c1 (u) = (g_wide - g_base), c3 (v) = (g_ell - g_base)
    basis = np.stack(
        [g_base, g_wide - g_base, zero, g_ell - g_base, zero, zero]
    )

    specs = [
        {
            "detector": 5,
            "weight": 5.0,
            "rot_deg": 0.0,
            "ccd_scale": 0.168,
            "cx": 1000.0,
            "cy": 1000.0,
            "polygon": [[100, 100], [1900, 100], [1900, 1900], [100, 1900]],
            "basis": basis,
            "degree": 2,
            "ctx_offset": [1000.0, 1000.0],
            "ctx_scale": [200.0, 200.0],
        }
    ]
    fits_path = tmp_path / "syn_deg2.fits"
    _write_synthetic_hsc_coadd(fits_path, specs, shape=(512, 512), band="")
    # Mimic WISHES z: no FilterLabel band string, FILTER='z' on primary HDU
    with fits.open(fits_path, mode="update") as hdul:
        hdul[0].header["FILTER"] = "z"
        hdul.flush()

    coadd = hsc.HscCoadd(fits_path)
    assert coadd.band == "z"
    psf = coadd.psf
    assert psf.band == "z"

    # Prepared coadd maps its planes read-only and gives bit-identical stamps.
    pos = np.array([[60.2, 300.7], [90.9, 340.1], [2.0, 330.0]])
    sky = coadd.wcs.all_pix2world(pos, 0).T
    off = hsc.AstrometricOffset(0.02, -0.01, 0.003, 0.004, 0.02, 0.02, 42)
    whole = coadd.extract_stamps(*sky, astrometric_offset=off)
    coadd.save_prepared(tmp_path / "hsc_z.pkl", off)
    loaded = hsc.HscCoadd.load_prepared(tmp_path / "hsc_z.pkl")
    assert loaded.offset == off
    assert isinstance(loaded.image, np.memmap) and not loaded.image.flags.writeable
    part = loaded.extract_stamps(*sky, astrometric_offset=loaded.offset)
    for key in ("image", "weight", "flag", "mask", "psf", "int_pos", "offsets"):
        np.testing.assert_array_equal(getattr(whole, key), getattr(part, key))

    # Center (256, 256) -> (u, v) = (0, 0) -> g_base (round, sigma~2.2*scale)
    # Moving -x on coadd moves +x on CCD (+u) -> wider PSF
    # Moving +y on coadd moves +y on CCD (+v) -> elliptical PSF (e1 > 0)
    m_c = galsim.hsm.FindAdaptiveMom(
        galsim.Image(psf.evaluate(256.0, 256.0, stamp_size=51))
    )
    m_u = galsim.hsm.FindAdaptiveMom(
        galsim.Image(psf.evaluate(100.0, 256.0, stamp_size=51))
    )
    m_v = galsim.hsm.FindAdaptiveMom(
        galsim.Image(psf.evaluate(256.0, 400.0, stamp_size=51))
    )
    assert m_u.moments_sigma > m_c.moments_sigma * 1.08
    assert m_v.observed_shape.e1 > m_c.observed_shape.e1 + 0.08


@pytest.mark.parametrize("what, limit", [("light", hsc.PSF_RUNOFF), ("size", hsc.PSF_CHANGE)])
def test_a_psf_model_that_runs_off_is_held_where_it_last_held(tmp_path, what, limit):
    """Beyond a chip's stars its polynomial takes the PSF's light through zero, or
    doubles its size at the same light; the coadd's PSF there is the one at the last
    place where the model held."""
    b_star = _gaussian_stamp_grid(81, 2.2)
    change = {
        "light": -0.9 * np.roll(b_star, 6, axis=1),
        "size": 0.9 * (_gaussian_stamp_grid(81, 4.4) - b_star),
    }[what]
    path = tmp_path / "runoff.fits"
    _write_synthetic_hsc_coadd(path, [{
        "detector": 10, "weight": 2.0, "rot_deg": 0.0, "ccd_scale": 0.168,
        "polygon": [[100, 100], [1900, 100], [1900, 1900], [100, 1900]],
        "basis": np.stack([b_star, change, 0 * b_star]),
        "degree": 1,
    }], coadd_scale=0.18577, band="g")
    psf = hsc.HscCoaddPsf(path)
    e = psf.entries[0]
    for u in (-0.05, 0.0, 0.11):  # the model changes by at most 0.9 u: held
        np.testing.assert_array_equal(
            hsc.held_monomials(u, 0.3, 1, e.basis), hsc._psfex_monomials(u, 0.3, 1)
        )
    for u in (0.5, 1.1, 3.0, -2.0):
        held = hsc.held_monomials(u, 0.3, 1, e.basis)
        apart = np.linalg.norm(held @ e.basis.reshape(3, -1) - b_star.ravel())
        assert 0.5 * limit < apart / np.linalg.norm(b_star) <= limit
        assert held[2] / held[1] == pytest.approx(0.3 / u)  # on the way to the middle

    def stamp(u):
        covering = [(0, e, e.ctx_offset[0] + u * e.ctx_scale[0], e.ctx_offset[1], 1.0, 0.0, 0.0, 1.0)]
        return psf._render_from_covering(covering, 51, (0.0, 0.0))

    # Unheld, the model at 1.1 has 0.01 of the light of the middle's, or twice its size.
    middle, edge = stamp(0.0), stamp(1.1)
    assert edge.min() > -0.2 * edge.max()
    sigma = [galsim.hsm.FindAdaptiveMom(galsim.ImageD(s)).moments_sigma for s in (middle, edge)]
    assert sigma[1] == pytest.approx(sigma[0], rel=0.15)


def test_astrometric_offset_recovery_and_ra_wrap():
    """Seeded random shifts recover within 3 sigma even across RA=0/360."""
    rng = np.random.default_rng(123)
    for ra_center, dec_center in [(150.0, 50.0), (0.02, 48.0), (210.0, 72.0)]:
        n = 120
        cos_d = np.cos(np.deg2rad(dec_center))
        ra_ref = (ra_center + rng.uniform(-0.2, 0.2, n) / cos_d) % 360.0
        dec_ref = dec_center + rng.uniform(-0.2, 0.2, n)

        true_dra = float(rng.uniform(-0.15, 0.15))
        true_ddec = float(rng.uniform(-0.15, 0.15))
        ra_hsc, dec_hsc = hsc.apply_astrometric_offset(
            ra_ref, dec_ref, (true_dra, true_ddec)
        )
        # Add realistic 15 mas measurement noise + 10% outliers
        ra_hsc = (
            ra_hsc + rng.normal(0.0, 0.015, n) / (3600.0 * cos_d)
        ) % 360.0
        dec_hsc = dec_hsc + rng.normal(0.0, 0.015, n) / 3600.0
        n_out = 12
        dec_hsc[:n_out] += rng.choice([-0.35, 0.35], size=n_out) / 3600.0

        est = hsc.estimate_astrometric_offset(ra_ref, dec_ref, ra_hsc, dec_hsc)
        assert est.n_matched >= n - n_out - 15
        assert abs(est.dra_arcsec - true_dra) < max(
            4.0 * est.err_ra_arcsec, 0.008
        )
        assert abs(est.ddec_arcsec - true_ddec) < max(
            4.0 * est.err_dec_arcsec, 0.008
        )

        # Forward + inverse round-trip
        ra_f, dec_f = hsc.apply_astrometric_offset(
            ra_ref, dec_ref, est, sign=1.0
        )
        ra_b, dec_b = hsc.apply_astrometric_offset(ra_f, dec_f, est, sign=-1.0)
        dra_rt = ((ra_b - ra_ref + 180.0) % 360.0 - 180.0) * cos_d * 3600.0
        np.testing.assert_allclose(dra_rt, 0.0, atol=1e-5)
        np.testing.assert_allclose((dec_b - dec_ref) * 3600.0, 0.0, atol=1e-5)

    with pytest.raises(ValueError, match="at least"):
        hsc.estimate_astrometric_offset(
            [1.0], [1.0], [1.0], [1.0], min_matches=5
        )


def test_a_coadd_over_part_of_a_tile_is_aligned_by_the_galaxies_there(tmp_path):
    """The coadd covers the top of the tile, whose galaxies come last in the
    catalogue, after 2,000 without data."""
    shape = (256, 256)
    yy, xx = np.mgrid[0 : shape[0], 0 : shape[1]]
    x, y = (a.ravel() + 0.3 for a in np.meshgrid(np.arange(20, 240, 20), [200, 225]))
    img = np.random.default_rng(1).normal(0.0, 0.2, shape)
    for a, b in zip(x, y):
        img += 50.0 * np.exp(-0.5 * ((xx - a) ** 2 + (yy - b) ** 2) / 9.0)
    mask = np.zeros(shape, dtype=np.int32)
    mask[:180] = 1 << 8  # MP_NO_DATA
    path = tmp_path / "hsc_tile.fits"
    _write_synthetic_hsc_coadd(
        path, [{"detector": 0, "weight": 10.0, "rot_deg": 0.0, "ccd_scale": 0.168,
                "polygon": [[100, 100], [1900, 100], [1900, 1900], [100, 1900]],
                "basis": _gaussian_stamp_grid(81, 2.2)[None], "degree": 0}],
        shape=shape, image=img.astype(np.float32), mask=mask,
    )
    coadd = hsc.HscCoadd(path)
    below = np.random.default_rng(2).uniform([20, 20], [236, 160], (2000, 2)).T
    ra, dec = coadd.wcs.all_pix2world(*np.hstack([below, [x, y]]), 0)
    ra, dec = hsc.apply_astrometric_offset(ra, dec, (0.02, 0.07), sign=-1.0)
    offset = hsc.galaxy_astrometric_offset(coadd, ra, dec)
    assert offset.n_matched > 15
    np.testing.assert_allclose(
        (offset.dra_arcsec, offset.ddec_arcsec), (0.02, 0.07), atol=2e-3
    )
    with pytest.raises(hsc.TooFewMatches):
        hsc.galaxy_astrometric_offset(coadd, ra[:2000], dec[:2000])


def test_the_light_that_the_psf_lacks_is_measured_on_stars(tmp_path):
    """Stars with a wing beyond the coadd's PSF, in gaps between faint galaxies: the PSFs of the search and the fit have the wing."""
    shape = (2000, 2000)
    path = tmp_path / "hsc_tile.fits"
    spec = [{"detector": 0, "weight": 10.0, "rot_deg": 0.0, "ccd_scale": 0.168,
             "polygon": [[100, 100], [1900, 100], [1900, 1900], [100, 1900]],
             "basis": _gaussian_stamp_grid(81, 4.0)[None], "degree": 0}]
    _write_synthetic_hsc_coadd(path, spec, shape=shape)
    psf = hsc.HscCoadd(path).psf
    yy, xx = np.mgrid[-50:51, -50:51]

    def star(dx, dy):
        r = np.hypot(xx - dx, yy - dy)
        return psf.evaluate(1000, 1000, stamp_size=101, offset=(dx, dy)) + np.where(
            (r > 9) & (r < 42), 4e-3 * np.maximum(r, 1.0) ** -2.0, 0.0
        )

    rng = np.random.default_rng(3)
    x, y = (a.ravel() for a in np.meshgrid(*[np.arange(650, 1351, 100)] * 2))
    gx, gy = rng.integers(60, 1940, (2, 7000))
    apart = np.hypot(gx[:, None] - x, gy[:, None] - y).min(1) * 0.186 > hsc.EMPTY_SKY
    gx, gy = gx[apart], gy[apart]
    image = np.zeros(shape)
    np.add.at(image, (gy, gx), 500.0)
    image = gaussian_filter(image, 4.0) + rng.normal(0.0, 0.2, shape)
    for k, (a, b) in enumerate(zip(x, y)):
        image[b - 50:b + 51, a - 50:a + 51] += 1e4 * (1 + k % 4) * star(0.3, -0.2)
    _write_synthetic_hsc_coadd(path, spec, shape=shape, image=image.astype(np.float32))
    coadd = hsc.HscCoadd(path)
    ra, dec = coadd.wcs.all_pix2world(x + 0.3, y - 0.2, 0)
    everything = coadd.wcs.all_pix2world(np.r_[x, gx], np.r_[y, gy], 0)
    missing = hsc.missing_light(coadd, ra, dec, *everything)
    at = (hsc.MISSING_LIGHT_RINGS[1:] + hsc.MISSING_LIGHT_RINGS[:-1]) / 2
    # without the sky taken off, these rings read 20 to 40% low
    np.testing.assert_allclose(missing[1:6], 4e-3 * at[1:6] ** -2.0, rtol=0.12)
    full = hsc.with_missing_light(psf.evaluate(1000, 1000, stamp_size=51), missing, 101)
    truth = star(0.0, 0.0)
    r = np.hypot(xx, yy)
    for lo, hi in ((0, 6), (12, 20)):
        ring = (r >= lo) & (r < hi)
        assert full[ring].sum() == pytest.approx(truth[ring].sum(), rel=0.1)
    coadd.missing_light = missing
    coadd.save_prepared(tmp_path / "hsc.pkl", (0.0, 0.0))
    band = sp_ngmix.HscBand(tmp_path / "hsc.pkl")
    unit = lambda *_: [np.zeros((sp_ngmix.PATCH_SIZE,) * 2)] * 2  # noqa: E731
    truth = star(0.3, -0.2)[25:76, 25:76]
    r = np.hypot(yy + 0.2, xx - 0.3)[25:76, 25:76]
    core, wing = r < 5, (r >= 12) & (r < 20)
    for k, cut in enumerate(band.stamps(ra[:4], dec[:4], unit)):
        assert cut["psf"].sum() == pytest.approx(1.0, abs=1e-3)
        assert cut["psf"][wing].sum() == pytest.approx(truth[wing].sum(), rel=0.1)
        flux = np.sum((cut["gal"] * cut["psf"])[core]) / np.sum(cut["psf"][core] ** 2)
        assert flux == pytest.approx(1e4 * (1 + k), rel=0.01)
    # the search: the same stars and noise times one number, the weight with them
    fit = next(band.stamps(ra[:1], dec[:1], unit))["weight"].max()
    plain = band.patches(ra[:1], dec[:1], 1.0, unit)
    scaled = band.patches(ra[:1], dec[:1], 20.0, unit)
    for one, many in zip(plain, scaled):
        np.testing.assert_allclose(many["gal"], 20 * one["gal"])
        np.testing.assert_allclose(many["weight"], one["weight"] / 400)
        assert one["psf"].sum() == pytest.approx(1.0, abs=1e-6)
        assert fit == pytest.approx(one["weight"].max(), rel=0.01)
    # a galaxy of g - r = 0.6, r - z = 0.55 has one flux in r (zero point 30) and
    # in the coadds (27) times this
    for name, mag in (("g", 24.6), ("z", 23.45)):
        flux = 10 ** (0.4 * (27 - mag)) * sp_ngmix.DETECTION_SCALE[name]
        assert flux == pytest.approx(10 ** (0.4 * (30 - 24.0)))
    assert np.all(hsc.missing_light(coadd, [], [], *everything) == 0)


def test_the_light_beyond_the_psf_leaves_a_flux_its_error(tmp_path):
    """One noisy coadd without and with light beyond its PSF, 8% of a star's:
    the noise of the flux in the aperture over its stated error is the same,
    and the noise image is as large as the noise in the pixels."""
    size = 800
    spec = [{"detector": 0, "weight": 10.0, "rot_deg": 0.0, "ccd_scale": 0.168,
             "polygon": [[15, 15], [2032, 15], [2032, 4160], [15, 4160]],
             "basis": _gaussian_stamp_grid(81, 2.0)[None], "degree": 0}]
    path = tmp_path / "hsc_tile.fits"
    noise = np.random.default_rng(5).normal(0.0, 0.2, (size, size)).astype(np.float32)
    _write_synthetic_hsc_coadd(path, spec, shape=(size, size), image=noise)
    coadd = hsc.HscCoadd(path)
    coadd.save_prepared(tmp_path / "hsc.pkl", (0.0, 0.0))
    band = sp_ngmix.HscBand(tmp_path / "hsc.pkl")
    x, y = (a.ravel() for a in np.meshgrid(*[np.arange(100, 650, 50)] * 2))
    ra, dec = coadd.wcs.all_pix2world(x, y, 0)
    pull = []
    for light in (0.0, 3.5e-5):
        band._coadd.missing_light = np.full(len(hsc.MISSING_LIGHT_RINGS) - 1, light)
        rng = np.random.default_rng(6)
        ratio, pixels, added = [], [], []
        for cut in band.stamps(ra, dec, lambda *_: rng.normal(size=(2, 51, 51))):
            cut.pop("psf_wrong")
            cut.pop("n_visits", None)
            obs = sp_ngmix.make_ngmix_observation(
                rng=None, weight_source="exposure_weight", **cut
            )
            pixels.append(obs.image.std())
            added.append(obs.noise.std())
            jac = obs.jacobian
            jmat = np.array([[jac.dudcol, jac.dudrow], [jac.dvdcol, jac.dvdrow]])
            images, sigma, factor = numba_metacal.metacal_epoch(
                obs.image, obs.noise, obs.psf.image, jmat
            )
            flux, err = aperture.fluxes(
                images[:1], obs.weight[None] / factor, jmat[None], np.zeros((1, 2)),
                np.array([sigma**2]), np.zeros(1, int),
                np.array([0.0, 0.0, 0.0, 0.0, 0.2, 0.0]), np.zeros((6, 6)),
            )
            ratio.append(flux[0] / err[0])
        assert np.mean(added) == pytest.approx(np.mean(pixels), rel=0.01)
        pull.append(np.std(ratio))
    assert pull[1] == pytest.approx(pull[0], rel=0.01)


def test_hsc_coadd_end_to_end_ngmix_sqlite_contract(tmp_path):
    """HscCoadd -> extract_stamps -> export_ngmix_sqlite plugs into Ngmix."""
    shape = (256, 256)
    rng = np.random.default_rng(7)
    img = rng.normal(0.0, 0.2, size=shape).astype(np.float32)
    mask = np.zeros(shape, dtype=np.int32)
    var = np.full(shape, 0.04, dtype=np.float32)

    # Plant two bright Gaussians at known sub-pixel positions + mask a corner
    yy, xx = np.mgrid[0 : shape[0], 0 : shape[1]]
    centers = [(100.3, 110.7), (150.8, 140.2)]
    for cx, cy in centers:
        r2 = (xx - cx) ** 2 + (yy - cy) ** 2
        img += (50.0 * np.exp(-0.5 * r2 / (3.0**2))).astype(np.float32)
    # Mark one saturated pixel far from center of object 0
    mask[100, 90] = 1 << 1  # MP_SAT

    b0 = _gaussian_stamp_grid(81, 2.2, e1=0.03, e2=-0.02, pixstep=0.5)[None]
    specs = [
        {
            "detector": 0,
            "weight": 10.0,
            "rot_deg": 0.0,
            "ccd_scale": 0.168,
            "polygon": [[100, 100], [1900, 100], [1900, 1900], [100, 1900]],
            "basis": b0,
            "degree": 0,
        }
    ]
    fits_path = tmp_path / "hsc_tile.fits"
    _write_synthetic_hsc_coadd(
        fits_path, specs, shape=shape, image=img, mask=mask, variance=var
    )

    coadd = hsc.HscCoadd(fits_path)
    assert coadd.band == "g"

    # Verify slice_stamps extracts interior slices and zero-pads edges.
    edge_pos = np.array([[2.3, 4.7], [100.3, 110.7], [253.8, 251.2]])
    s1, ip1, off1 = hsc.slice_stamps(img, edge_pos, 16)
    assert s1.shape == (3, 33, 33)
    np.testing.assert_array_equal(s1[1], img[84:117, 95:128])
    assert np.all(s1[0, :14, :] == 0.0)
    assert np.all(s1[2, -14:, :] == 0.0)
    np.testing.assert_allclose(ip1 + off1, edge_pos, atol=1e-15)

    # Convert planted centers to sky + add an out-of-bounds object
    xs = np.array([centers[0][0], centers[1][0], -50.0])
    ys = np.array([centers[0][1], centers[1][1], -50.0])
    ra_true, dec_true = coadd.wcs.all_pix2world(xs, ys, 0)

    # Apply a synthetic +40 mas Dec offset to simulate CFIS->HSC shift
    shift = (0.015, 0.040)
    ra_ref, dec_ref = hsc.apply_astrometric_offset(
        ra_true, dec_true, shift, sign=-1.0
    )
    bundle = coadd.extract_stamps(
        ra_ref, dec_ref, stamp_size=33, astrometric_offset=shift
    )
    assert list(bundle.valid) == [True, True, False]
    np.testing.assert_allclose(bundle.pixel_pos[:2, 0], xs[:2], atol=1e-4)
    np.testing.assert_allclose(bundle.pixel_pos[:2, 1], ys[:2], atol=1e-4)

    # Masked pixel (row=100, col=90) in object 0 stamp has weight=0, flag!=0
    r0, c0 = bundle.int_pos[0]
    rad = 33 // 2
    assert bundle.weight[0, 100 - r0 + rad, 90 - c0 + rad] == 0.0
    assert bundle.flag[0, 100 - r0 + rad, 90 - c0 + rad] != 0

    obj_ids = np.array([101, 102, 103])
    out_dir = tmp_path / "ngmix_in"
    with pytest.raises(ValueError, match="must not contain '-'"):
        coadd.export_ngmix_sqlite(
            bundle, obj_ids, out_dir, "189-282", epoch_name="bad-name"
        )

    from shapepipe.pipeline.sqlite_store import ImmutableSqliteDict

    paths = coadd.export_ngmix_sqlite(bundle, obj_ids, out_dir, "189-282")
    with (
        ImmutableSqliteDict(paths["image"]) as gal_db,
        ImmutableSqliteDict(paths["galaxy_psf"]) as psf_db,
        ImmutableSqliteDict(paths["weight"]) as wt_db,
        ImmutableSqliteDict(paths["flag"]) as flg_db,
        sp_ngmix.ExposureWCSLog(paths["log_exp_headers"]) as wcs_log,
    ):
        assert gal_db["103"] == "empty"
        for i, oid in enumerate(obj_ids[:2]):
            key = str(oid)
            ep_name, gal_ep = next(iter(gal_db[key].items()))
            exp_name, ccd_s = ep_name.split("-")
            assert int(ccd_s) == 100
            jac = sp_ngmix.get_galsim_jacobian(
                wcs_log[exp_name][100]["WCS"], ra_true[i], dec_true[i]
            )
            obs = sp_ngmix.make_ngmix_observation(
                gal_ep["VIGNET"],
                wt_db[key][ep_name]["VIGNET"],
                flg_db[key][ep_name]["VIGNET"],
                psf_db[key][ep_name]["VIGNET"],
                jac,
                np.random.RandomState(sp_ngmix.position_seed(ra_true[i], dec_true[i], 100)),
                offset=gal_ep["OFFSET"],
            )
            assert obs.image.shape == (33, 33)
            np.testing.assert_allclose(obs.psf.image.sum(), 1.0, atol=1e-6)


def _moffat_stamp_grid(size, fwhm_px, beta=2.5, pixstep=0.5):
    """Unit-sum 2D Moffat PSF basis stamp sampled at ``pixstep`` native pixels."""
    half = size // 2
    coords = (np.arange(size) - half) * pixstep
    gx, gy = np.meshgrid(coords, coords)
    alpha = fwhm_px / (2.0 * np.sqrt(2.0 ** (1.0 / beta) - 1.0))
    img = (1.0 + (gx * gx + gy * gy) / (alpha * alpha)) ** (-beta)
    img /= img.sum()
    return img


def test_coadd_psf_ap12_normalization_and_bbox_margin(tmp_path):
    """12-px aperture flux normalization up-weights broad visits matching PhotoCalib."""
    # Sharp visit (FWHM=2.7 nat px = 0.45", f_ap12~0.995) + broad visit
    # (FWHM=7.7 nat px = 1.30", f_ap12~0.92), equal nominal weights.
    b_sharp = _moffat_stamp_grid(81, fwhm_px=2.7, beta=2.5, pixstep=0.5)
    b_broad = _moffat_stamp_grid(81, fwhm_px=7.7, beta=2.5, pixstep=0.5)
    yy, xx = np.mgrid[0:81, 0:81]
    m12 = np.hypot(xx - 40, yy - 40) * 0.5 <= hsc.HSC_PHOTOCALIB_APERTURE_RADIUS
    f12_s = float(b_sharp[m12].sum())
    f12_b = float(b_broad[m12].sum())
    assert f12_s > 0.99 and f12_b < 0.94

    poly = [[100, 100], [1900, 100], [1900, 1900], [100, 1900]]
    specs = [
        {"detector": 10, "weight": 2.0, "rot_deg": 0.0, "ccd_scale": 0.168, "polygon": poly, "basis": b_sharp[None]},
        {"detector": 11, "weight": 2.0, "rot_deg": 0.0, "ccd_scale": 0.168, "polygon": poly, "basis": b_broad[None]},
    ]
    fits_path = tmp_path / "ap12.fits"
    _write_synthetic_hsc_coadd(fits_path, specs, shape=(128, 128), band="z")

    psf_raw = hsc.HscCoaddPsf(fits_path, ap12_normalize=False)
    psf_ap12 = hsc.HscCoaddPsf(fits_path, ap12_normalize=True)

    # coadd_bbox carries the 12 px margin past projected vertices
    e0 = psf_ap12.entries[0]
    bra, bdec = e0.wcs.pixel_to_sky(e0.polygon[:, 0], e0.polygon[:, 1])
    cx, cy = psf_ap12.wcs.all_world2pix(bra, bdec, 0)
    assert e0.coadd_bbox[0] <= cx.min() - 11.9
    assert e0.coadd_bbox[1] >= cx.max() + 11.9

    st_raw, c_raw = psf_raw.evaluate(64.0, 64.0, stamp_size=43, return_contributors=True)
    st_ap12, c_ap12 = psf_ap12.evaluate(64.0, 64.0, stamp_size=43, return_contributors=True)
    # Effective weights are w / f_ap12
    np.testing.assert_allclose(c_ap12[0][1] / c_raw[0][1], 1.0 / f12_s, rtol=1e-6)
    np.testing.assert_allclose(c_ap12[1][1] / c_raw[1][1], 1.0 / f12_b, rtol=1e-6)
    # entry_weight uses basis[0]'s f_ap12 (chip PSF-star centroid, constant across the chip),
    # ignores runaway polynomial edge wings, and supports None/1D/2D poly inputs.
    poly1 = np.array([1.0])
    poly3 = np.ones((3, 1))
    np.testing.assert_allclose(psf_ap12.entry_weight(psf_ap12.entries[0]), c_ap12[0][1], rtol=1e-15)
    np.testing.assert_allclose(psf_ap12.entry_weight(psf_ap12.entries[0], poly1), 2.0 / f12_s, rtol=1e-6)
    np.testing.assert_allclose(psf_ap12.entry_weight(psf_ap12.entries[1], poly3), np.full(3, c_ap12[1][1]), rtol=1e-15)
    np.testing.assert_allclose(psf_raw.entry_weight(psf_raw.entries[1], poly3), np.full(3, 2.0), rtol=1e-15)
    # Polynomial terms (u, v != 0) do not change entry_weight; negative outer wings (f12 > 1.2) pass through unclipped
    wing_ring = (~m12).astype(np.float64)
    wing_ring /= wing_ring.sum()
    neg_wing_basis = (b_sharp - 0.25 * wing_ring)[None]  # f_ap12 = f12_s / 0.75 > 1.2
    np.testing.assert_allclose(
        hsc.ap12_fraction(neg_wing_basis, poly1, m12), f12_s / 0.75, rtol=1e-12
    )
    runaway_basis = np.stack([b_broad, 2.0 * wing_ring, np.zeros_like(b_broad)], axis=0)
    runaway_entry = hsc._CcdPsfEntry(
        ccd_id=53, weight=2.0, bbox=(0.0, 0.0, 2047.0, 4175.0), polygon=None,
        wcs=e0.wcs, basis=runaway_basis, pixstep=0.5, degree=1,
        ctx_offset=np.array([1024.0, 2088.0]), ctx_scale=np.array([1024.0, 2088.0]),
        coadd_bbox=e0.coadd_bbox,
        f_ap12=hsc.ap12_fraction(runaway_basis, np.array([1.0, 0.0, 0.0]), m12),
    )
    edge_poly = np.array([[1.0, 1.0, 0.0], [1.0, -0.5, 0.5]])
    np.testing.assert_allclose(
        psf_ap12.entry_weight(runaway_entry, edge_poly), np.full(2, 2.0 / f12_b), rtol=1e-12
    )
    # Up-weighting the broad visit makes the coadd PSF measurably larger
    m_raw = galsim.hsm.FindAdaptiveMom(galsim.ImageD(st_raw))
    m_ap12 = galsim.hsm.FindAdaptiveMom(galsim.ImageD(st_ap12))
    assert m_ap12.moments_sigma > m_raw.moments_sigma * 1.005


def test_hsc_coadd_repairs_dead_amp_and_marks_clipped_and_boundaries(tmp_path):
    """Dead-amp visits are dropped from the PSF, CLIPPED stays wrong, and amp boundaries stay guarded."""
    shape = (256, 256)
    extra_bits = {"DETECTED": 5, "REJECTED": 10, "CLIPPED": 14, "SENSOR_EDGE": 15}
    rej_bit = 1 << 10
    clp_bit = 1 << 14

    # Place coadd center at CCD (x=1024, y=2000) so CCD 33's dead half (amps 0 & 1,
    # x_ccd < 1024) occupies the right half of the coadd (higher col -> lower RA -> lower x_ccd?
    # Check exact mapping via AstSkyWcs so the test doesn't assume sign).
    b_dead = _gaussian_stamp_grid(81, sigma_px=1.6, pixstep=0.5)[None]
    b_live = _gaussian_stamp_grid(81, sigma_px=3.0, pixstep=0.5)[None]
    poly = [[15, 15], [2032, 15], [2032, 4160], [15, 4160]]
    specs = [
        {"detector": 33, "weight": 2.0, "rot_deg": 0.0, "ccd_scale": 0.168, "cx": 1024.0, "cy": 2000.0, "polygon": poly, "basis": b_dead},
        {"detector": 10, "weight": 2.0, "rot_deg": 0.0, "ccd_scale": 0.168, "cx": 1024.0, "cy": 2000.0, "polygon": poly, "basis": b_live},
    ]
    fits_path = tmp_path / "dead_amp.fits"
    # First write with dummy mask/var to read exact WCS mapping, then populate true REJ & 1/V step.
    _write_synthetic_hsc_coadd(fits_path, specs, shape=shape, band="z", extra_mask_bits=extra_bits)
    c0 = hsc.HscCoadd(fits_path)
    yy, xx = np.mgrid[0 : shape[0], 0 : shape[1]]
    ra_g, dec_g = c0.wcs.all_pix2world(xx.astype(float), yy.astype(float), 0)
    xc33, _ = c0.psf.entries[0].wcs.sky_to_pixel(ra_g, dec_g)
    in_dead = xc33 < 1024.0

    # Dead half (CCD 33 amp 1, x_ccd < 1024) has REJECTED set and variance = 1/w_live (vs 1/(w_dead+w_live)).
    mask = np.where(in_dead, rej_bit, 0).astype(np.int32)
    var = np.where(in_dead, 1.0 / 2.0, 1.0 / 4.0).astype(np.float32)

    # Plant one CLIPPED patch in clean region and one unexplained REJECTED patch (narrow bad col)
    clean_cols = np.flatnonzero(~in_dead[128])
    dead_cols = np.flatnonzero(in_dead[128])
    c_clean = int(clean_cols[len(clean_cols) // 2])
    c_dead = int(dead_cols[len(dead_cols) // 2])
    c_clip = int(clean_cols[min(len(clean_cols) - 25, len(clean_cols) // 2 + 30)])
    c_unrep = int(clean_cols[max(25, len(clean_cols) // 2 - 30)])
    # Also place an object 12 px inside the dead side so its 51x51 stamp crosses into live pixels
    c_near_edge = int(dead_cols[-12] if dead_cols[-1] < clean_cols[0] else dead_cols[12])
    mask[126:131, c_clip - 2 : c_clip + 3] |= clp_bit
    mask[120:136, c_unrep - 1 : c_unrep + 2] |= rej_bit

    _write_synthetic_hsc_coadd(
        fits_path, specs, shape=shape, band="z",
        image=np.zeros(shape, dtype=np.float32), mask=mask, variance=var,
        extra_mask_bits=extra_bits,
    )

    coadd = hsc.HscCoadd(fits_path)
    # Verify save_prepared / load_prepared round-trip preserves the defect model
    pkl_path = tmp_path / "hsc_z.pkl"
    coadd.save_prepared(pkl_path, (0.0, 0.0))
    loaded = hsc.HscCoadd.load_prepared(pkl_path)
    assert 0 in loaded.defect_model.dead_amps and 1 in loaded.defect_model.dead_amps[0]

    xs = np.array([c_clean, c_dead, c_clip, c_unrep, c_near_edge], dtype=float)
    ys = np.full(len(xs), 128.0)
    ra_o, dec_o = loaded.wcs.all_pix2world(xs, ys, 0)
    b = loaded.extract_stamps(ra_o, dec_o, stamp_size=51, eval_psf=True)
    assert np.all(b.valid)

    # (0) Clean: combined PSF of both visits, psf_wrong=False at center
    assert not hsc.psf_wrong_at(b.psf_wrong[0], 25.0, 25.0)
    sig_clean = galsim.hsm.FindAdaptiveMom(galsim.ImageD(b.psf[0])).moments_sigma

    # (1) Deep inside dead amp: Visit 0 (CCD 33) dropped -> recovers live Visit 1's broad sigma!
    assert not hsc.psf_wrong_at(b.psf_wrong[1], 25.0, 25.0)
    sig_dead = galsim.hsm.FindAdaptiveMom(galsim.ImageD(b.psf[1])).moments_sigma
    expected_live_sig = 3.0 * (0.168 / 0.18577)
    np.testing.assert_allclose(sig_dead, expected_live_sig, rtol=0.02)
    assert sig_dead > sig_clean * 1.15

    # (2) CLIPPED: stays psf_wrong=True at center
    assert hsc.psf_wrong_at(b.psf_wrong[2], 25.0, 25.0)

    # (3) Unexplained narrow REJECTED column in clean region: stays psf_wrong=True at center
    assert hsc.psf_wrong_at(b.psf_wrong[3], 25.0, 25.0)

    # (4) Near dead-amp boundary: center is repaired (False), live side of same 51x51 stamp is True!
    assert not hsc.psf_wrong_at(b.psf_wrong[4], 25.0, 25.0)
    # Pixel 18 px toward the live amp lies in live amp 2 where Visit 0 IS present -> psf_wrong=True!
    step_sign = 1 if c_clean > c_near_edge else -1
    assert bool(b.psf_wrong[4, 25, 25 + step_sign * 18])

    # HscBand.stamps forwards repaired psf_wrong (both dead-amp recovery and CLIPPED veto)
    band = sp_ngmix.HscBand(pkl_path)
    stamps = list(band.stamps(ra_o, dec_o, lambda *_: ()))
    assert not hsc.psf_wrong_at(stamps[1]["psf_wrong"], 25.0, 25.0)
    assert hsc.psf_wrong_at(stamps[2]["psf_wrong"], 25.0, 25.0)
    assert hsc.psf_wrong_at(stamps[3]["psf_wrong"], 25.0, 25.0)


def test_hsc_coadd_leaves_sensor_edge_unknown_amp_and_var_mismatch_wrong(tmp_path):
    """SENSOR_EDGE strips, unknown dead amps, and variance-mismatched dead amps stay psf_wrong."""
    shape = (256, 256)
    extra_bits = {"DETECTED": 5, "REJECTED": 10, "CLIPPED": 14, "SENSOR_EDGE": 15}
    rej_bit = 1 << 10
    se_bit = 1 << 15

    b_sharp = _gaussian_stamp_grid(81, sigma_px=1.6, pixstep=0.5)[None]
    b_broad = _gaussian_stamp_grid(81, sigma_px=3.0, pixstep=0.5)[None]
    poly_full = [[15.0, 15.0], [2032.0, 15.0], [2032.0, 4160.0], [15.0, 4160.0]]
    poly_edge = [[1000.0, 15.0], [2032.0, 15.0], [2032.0, 4160.0], [1000.0, 4160.0]]

    # (1) Known dead CCD 33 with a sub-region where a second visit is also missing
    #     (variance mismatch must veto repair), plus unknown CCD 20 covering the same dead half.
    specs = [
        {"detector": 20, "weight": 2.0, "rot_deg": 0.0, "ccd_scale": 0.168, "cx": 1024.0, "cy": 2000.0, "polygon": poly_full, "basis": b_sharp},
        {"detector": 33, "weight": 2.0, "rot_deg": 0.0, "ccd_scale": 0.168, "cx": 1024.0, "cy": 2000.0, "polygon": poly_full, "basis": b_sharp},
        {"detector": 21, "weight": 2.0, "rot_deg": 0.0, "ccd_scale": 0.168, "cx": 1024.0, "cy": 2000.0, "polygon": poly_full, "basis": b_broad},
    ]
    fits_path = tmp_path / "var_mismatch.fits"
    _write_synthetic_hsc_coadd(fits_path, specs, shape=shape, band="z", extra_mask_bits=extra_bits)
    c0 = hsc.HscCoadd(fits_path)
    yy, xx = np.mgrid[0 : shape[0], 0 : shape[1]]
    ra_g, dec_g = c0.wcs.all_pix2world(xx.astype(float), yy.astype(float), 0)
    xc33, _ = c0.psf.entries[1].wcs.sky_to_pixel(ra_g, dec_g)
    in_dead = xc33 < 1024.0
    in_extra_drop = in_dead & (yy < 90)
    mask = np.where(in_dead, rej_bit, 0).astype(np.int32)
    w_eff = 6.0 - np.where(in_dead, 2.0, 0.0) - np.where(in_extra_drop, 2.0, 0.0)
    var = (1.0 / w_eff).astype(np.float32)
    _write_synthetic_hsc_coadd(
        fits_path, specs, shape=shape, band="z",
        image=np.zeros(shape, dtype=np.float32), mask=mask, variance=var,
        extra_mask_bits=extra_bits,
    )
    coadd = hsc.HscCoadd(fits_path)
    # Only known dead CCD 33 is flagged, never unknown CCD 20
    assert set(coadd.defect_model.dead_amps.keys()) == {1}

    dead_cols = np.flatnonzero(in_dead[180])
    c_dead = float(dead_cols[len(dead_cols) // 2])
    ra_v, dec_v = coadd.wcs.all_pix2world(np.array([c_dead, c_dead]), np.array([180.0, 45.0]), 0)
    b = coadd.extract_stamps(ra_v, dec_v, stamp_size=41, eval_psf=True)
    assert np.all(b.valid)
    # Row 180: variance drop matches CCD 33's weight -> repaired
    assert not hsc.psf_wrong_at(b.psf_wrong[0], 20.0, 20.0)
    # Row 45: extra unmodeled visit missing -> variance gate vetoes repair -> psf_wrong=True
    assert hsc.psf_wrong_at(b.psf_wrong[1], 20.0, 20.0)

    # (2) Unknown dead CCD 20 alone (no known dead CCDs) stays unrepaired
    fits_unk = tmp_path / "unknown_amp.fits"
    _write_synthetic_hsc_coadd(
        fits_unk, [specs[0], specs[2]], shape=shape, band="z",
        image=np.zeros(shape, dtype=np.float32), mask=mask,
        variance=np.where(in_dead, 1.0 / 2.0, 1.0 / 4.0).astype(np.float32),
        extra_mask_bits=extra_bits,
    )
    c_unk = hsc.HscCoadd(fits_unk)
    assert c_unk.defect_model.dead_amps == {}
    b_unk = c_unk.extract_stamps(ra_v[:1], dec_v[:1], stamp_size=41, eval_psf=True)
    assert b_unk.valid[0] and hsc.psf_wrong_at(b_unk.psf_wrong[0], 20.0, 20.0)

    # (3) REJECTED+SENSOR_EDGE strip stays psf_wrong=True
    specs_se = [
        {"detector": 20, "weight": 2.0, "rot_deg": 0.0, "ccd_scale": 0.168, "cx": 1000.0, "cy": 2000.0, "polygon": poly_edge, "basis": b_sharp},
        {"detector": 21, "weight": 2.0, "rot_deg": 0.0, "ccd_scale": 0.168, "cx": 1000.0, "cy": 2000.0, "polygon": poly_full, "basis": b_broad},
    ]
    fits_se = tmp_path / "se_only.fits"
    _write_synthetic_hsc_coadd(fits_se, specs_se, shape=shape, band="z", extra_mask_bits=extra_bits)
    c_se0 = hsc.HscCoadd(fits_se)
    ra_s, dec_s = c_se0.wcs.all_pix2world(xx.astype(float), yy.astype(float), 0)
    xc_se, _ = c_se0.psf.entries[0].wcs.sky_to_pixel(ra_s, dec_s)
    in_strip = (xc_se >= 1000.0) & (xc_se <= 1007.0)
    _write_synthetic_hsc_coadd(
        fits_se, specs_se, shape=shape, band="z",
        image=np.zeros(shape, dtype=np.float32),
        mask=np.where(in_strip, rej_bit | se_bit, 0).astype(np.int32),
        variance=np.where((xc_se < 1000.0) | in_strip, 1.0 / 2.0, 1.0 / 4.0).astype(np.float32),
        extra_mask_bits=extra_bits,
    )
    c_se = hsc.HscCoadd(fits_se)
    assert c_se.defect_model.dead_amps == {}
    ra_pt, dec_pt = c_se.psf.entries[0].wcs.pixel_to_sky(np.array([1001.5]), np.array([2000.0]))
    b_se = c_se.extract_stamps(ra_pt, dec_pt, stamp_size=41, eval_psf=True)
    assert b_se.valid[0] and hsc.psf_wrong_at(b_se.psf_wrong[0], 20.0, 20.0)


@pytest.mark.parametrize("band, right, reach", (("g", 2013.5, 13.5), ("z", 2025.0, 0.0)))
def test_psf_leaves_out_visits_that_the_coadd_lacks(tmp_path, band, right, reach):
    """A visit doesn't count in the PSF on a dead amplifier and beyond the last
    column that enters a coadd, though only z's mask says that it is missing there.
    Where the inverse variance lacks one for another reason the PSF is marked wrong,
    and without a REJECTED plane, on a simulated coadd, every visit counts."""
    n = 256
    planes = {"DETECTED": 5, "REJECTED": 10, "CLIPPED": 14}
    outline = [[14.5, 14.5], [14.5, 4160.5], [2032.5, 4160.5], [2032.5, 14.5]]
    chips = [
        {"detector": detector, "weight": 2.0, "rot_deg": 0.0, "ccd_scale": 0.168,
         "cx": cx, "cy": 2000.0, "polygon": outline,
         "basis": _gaussian_stamp_grid(81, sigma_px=sigma, pixstep=0.5)[None]}
        for detector, cx, sigma in ((94, 1536.0, 1.6), (10, 1930.0, 2.2), (11, 1300.0, 3.0))
    ]
    path = tmp_path / "coadd.fits"
    _write_synthetic_hsc_coadd(path, chips, shape=(n, n), band=band)
    coadd = hsc.HscCoadd(path)
    row, col = np.mgrid[:n, :n]
    sky = coadd.wcs.all_pix2world(col.astype(float), row.astype(float), 0)
    x94, x10, x11 = (e.wcs.sky_to_pixel(*sky)[0] for e in coadd.psf.entries)
    hole = (np.abs(x94 - 1590) < 13) & (row < 90)
    missing = np.stack([x94 < 1535.5 + reach, (x10 > right) & (x10 < 2032.5), hole])
    weight = 2.0 * ((x10 < 2032.5) + 2.0 - missing.sum(axis=0))
    mask = np.where(missing.any(axis=0) & (band == "z"), 1 << planes["REJECTED"], 0)

    def stamps(extra_mask_bits, mask):
        _write_synthetic_hsc_coadd(
            path, chips, shape=(n, n), band=band, image=np.zeros((n, n), np.float32),
            mask=mask.astype(np.int32), variance=(1 / weight).astype(np.float32),
            extra_mask_bits=extra_mask_bits,
        )
        coadd = hsc.HscCoadd(path)
        at = [
            np.argmin(np.hypot(x - place, row - y))
            for x, place, y in (
                (x94, 1500, 128), (x94, 1535 + reach - 4, 128), (x94, 1580, 170),
                (x10, right + 4, 128), (x94, 1590, 45),
            )
        ]
        at = np.column_stack([col.flat[at], row.flat[at]]).astype(float)
        b = coadd.extract_stamps(*coadd.wcs.all_pix2world(at, 0).T)
        return coadd, at, b, [hsc.psf_wrong_at(w, 25, 25) for w in b.psf_wrong]

    coadd, at, b, wrong = stamps(planes, mask)
    assert wrong == [False, False, False, False, True]
    for (x, y), psf, lacks in zip(at, b.psf, ({0}, {0}, set(), {1})):
        np.testing.assert_allclose(
            psf, coadd.psf.evaluate(x, y, exclude_entries=lacks), atol=1e-9
        )

    # The map of the PSFs has the same visits at each place, centred where the r
    # coadd's sources appear.
    coadd.r_offset = (0.1, -0.05)
    psf, index = coadd.psf_map(41)
    ra, dec = coadd.wcs.all_pix2world(n / 2, n / 2, 0)
    moved = hsc.apply_astrometric_offset(ra, dec, coadd.r_offset)
    shift = np.array(coadd.wcs.all_world2pix(*moved, 0)) - n / 2
    inside = np.hypot(*(np.indices((41, 41)) - 20)) < 20.5
    for k, lacks in ((0, {0}), (2, set())):
        x, y = at[k]
        there = inside * coadd.psf.evaluate(
            x, y, stamp_size=41, offset=shift, exclude_entries=lacks
        )
        np.testing.assert_allclose(
            psf[index[int(y) // 16, int(x) // 16]], there / there.sum(), atol=1e-5
        )

    coadd, at, b, wrong = stamps({}, 0 * mask)
    assert not any(wrong)
    for (x, y), psf in zip(at, b.psf):
        np.testing.assert_allclose(psf, coadd.psf.evaluate(x, y), atol=1e-9)


@pytest.mark.parametrize("band", ("z", "g"))
def test_prepared_hsc_lone_light_bit_masks_ghost_and_keeps_clean(tmp_path, band):
    """Adding LONE_LIGHT to a prepared HSC z or g coadd via add_prepared_mask_plane
    excludes that band on masked cells in HscBand and leaves clean sky untouched."""
    g_base = _gaussian_stamp_grid(81, 2.2, e1=0.0, e2=0.0, pixstep=0.5)
    specs = [
        {
            "detector": 5,
            "weight": 5.0,
            "rot_deg": 0.0,
            "ccd_scale": 0.168,
            "cx": 1000.0,
            "cy": 1000.0,
            "polygon": [[100, 100], [1900, 100], [1900, 1900], [100, 1900]],
            "basis": g_base[None],
            "degree": 0,
            "ctx_offset": [1000.0, 1000.0],
            "ctx_scale": [200.0, 200.0],
        }
    ]
    fits_path = tmp_path / f"HSC.100.200.{band}.fits"
    _write_synthetic_hsc_coadd(fits_path, specs, shape=(200, 200), band=band)
    coadd = hsc.HscCoadd(fits_path)
    off = hsc.AstrometricOffset(0.0, 0.0, 0.001, 0.001, 0.01, 0.01, 20)
    prep_dir = tmp_path / "prepared"
    prep_dir.mkdir()
    pkl = prep_dir / f"hsc_{band}.pkl"
    coadd.save_prepared(pkl, off)

    mtime_before = pkl.stat().st_mtime_ns
    hsc.HscCoadd.add_prepared_mask_plane(
        pkl, "LONE_LIGHT", np.zeros((20, 20), dtype=bool), cell=10
    )
    assert pkl.stat().st_mtime_ns == mtime_before

    patch = np.zeros((20, 20), dtype=bool)
    patch[5:10, 5:10] = True
    hsc.HscCoadd.add_prepared_mask_plane(pkl, "LONE_LIGHT", patch, cell=10)

    hsc_band = sp_ngmix.HscBand(pkl)
    assert hsc_band.offset == off
    sky = coadd.wcs.all_pix2world(np.array([[75.0, 75.0], [150.0, 150.0]]), 0)
    stamps = list(hsc_band.stamps(sky[:, 0], sky[:, 1], lambda *_: ()))
    assert stamps[0] is None
    assert stamps[1] is not None
    assert np.all(stamps[1]["flag"] == 0)


def test_what_a_bright_star_trails_along_its_column_has_no_weight(tmp_path):
    """The five columns around a star are masked on each chip that saw it, from the
    star's row to the chip's last, which on chips 100 to 103 is the lowest, along the
    chip's columns and not the coadd's. The
    fit's stamps and Tractor's weights are zero there, and a stamp that one trail
    crosses keeps enough pixels to be fitted."""
    from shapepipe.modules.tractor_package.tile import hsc_phot_from_raw

    chip = {
        "weight": 5.0,
        "ccd_scale": 0.168,
        "cx": 1000.0,
        "cy": 1000.0,
        "polygon": [[850, 850], [1150, 850], [1150, 1150], [850, 1150]],
        "basis": _gaussian_stamp_grid(81, 2.2, e1=0.0, e2=0.0, pixstep=0.5)[None],
        "degree": 0,
        "ctx_offset": [1000.0, 1000.0],
        "ctx_scale": [200.0, 200.0],
    }
    specs = [
        {**chip, "detector": 5, "rot_deg": 3.0},
        {**chip, "detector": 6, "rot_deg": 93.0},
        {**chip, "detector": 102, "rot_deg": 48.0},
    ]
    path = tmp_path / "trail.fits"
    _write_synthetic_hsc_coadd(path, specs, shape=(256, 256), band="g")
    coadd = hsc.HscCoadd(path)
    star = coadd.wcs.all_pix2world([[120.0, 100.0]], 0).T
    off_chips = star + 1.0
    before = coadd.mask.copy()
    coadd.mask_star_trails(*np.hstack([star, off_chips]))

    row, col = np.nonzero(coadd.mask & coadd.bad_bitmask(("STAR_TRAIL",)))
    np.testing.assert_array_equal(
        coadd.mask & ~coadd.bad_bitmask(("STAR_TRAIL",)), before
    )
    sky = coadd.wcs.all_pix2world(col, row, 0)
    of_chip = np.zeros(len(row), dtype=bool)
    for entry in coadd.psf.entries:
        (x_star,), (y_star,) = entry.wcs.sky_to_pixel(*star)
        x, y = entry.wcs.sky_to_pixel(*sky)
        toward_last = (y - y_star) * (-1 if entry.ccd_id == 102 else 1)
        near = (np.abs(x - x_star) < 2.8) & (toward_last > -1)
        of_chip |= near
        area = near.sum() * (0.18577 / chip["ccd_scale"]) ** 2
        assert 4.5 < area / np.ptp(y[near]) < 5.8
    assert of_chip.all()

    on, beside = (
        coadd.wcs.all_pix2world([[120.0 + dx, 160.0]], 0).T for dx in (0.0, 40.0)
    )
    b = coadd.extract_stamps(*np.hstack([on, beside]))
    assert np.all((b.weight[0] == 0).sum(axis=1) >= 4)
    assert (b.weight[0] == 0).mean() < sp_ngmix.EPOCH_MASKED_FRACTION_CUT
    assert np.all(b.weight[1][:, 30:] > 0)
    _, ivar, _ = hsc_phot_from_raw(
        coadd.image, coadd.mask, coadd.variance, coadd.mask_bits
    )
    assert np.all(ivar[row, col] == 0)


def test_extract_stamps_records_contributing_visit_count(tmp_path):
    """HscStampBundle.n_visits (int16) counts contributing HSC visits at each
    position, and is 0 for out-of-bounds positions."""
    chip = {
        "weight": 5.0,
        "ccd_scale": 0.168,
        "cx": 1000.0,
        "cy": 1000.0,
        "polygon": [[850, 850], [1150, 850], [1150, 1150], [850, 1150]],
        "basis": _gaussian_stamp_grid(81, 2.2, e1=0.0, e2=0.0, pixstep=0.5)[None],
        "degree": 0,
        "ctx_offset": [1000.0, 1000.0],
        "ctx_scale": [200.0, 200.0],
    }
    specs = [
        {**chip, "detector": 5, "rot_deg": 0.0},
        {**chip, "detector": 6, "rot_deg": 45.0},
    ]
    path = tmp_path / "visits.fits"
    _write_synthetic_hsc_coadd(path, specs, shape=(256, 256), band="z")
    coadd = hsc.HscCoadd(path)
    ra_in, dec_in = coadd.wcs.all_pix2world([[128.0, 128.0]], 0)[0]
    bundle = coadd.extract_stamps(
        [ra_in, ra_in + 5.0], [dec_in, dec_in + 5.0], stamp_size=51
    )
    assert bundle.n_visits is not None
    assert bundle.n_visits.dtype == np.int16
    np.testing.assert_array_equal(bundle.valid, [True, False])
    np.testing.assert_array_equal(bundle.n_visits, [2, 0])
