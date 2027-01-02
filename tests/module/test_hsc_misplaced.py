"""Pure-header misplaced Subaru HSC chip detection and coadd masking."""

from types import SimpleNamespace

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS

from shapepipe.utilities import hsc, hsc_misplaced


def _synthetic_hsc_visits(
    inject_chip=(10002, 14, 0.55), inject_outer=(10003, 100, 0.45)
):
    """Build 12 synthetic 104-chip visits with small random shifts and two misplaced chips."""
    rng = np.random.default_rng(42)
    n_ccds = 104
    cam = np.zeros((112, 9, 2), dtype=np.float64)
    gx, gy = np.meshgrid([-170e3, 0.0, 170e3], [-350e3, 0.0, 350e3])
    grid = np.column_stack((gx.ravel(), gy.ravel()))
    for c in range(n_ccds):
        if c == 100:
            cx, cy = 49.5 * 6e4, 0.0
        else:
            row, col = divmod(c, 11)
            cx = (col - 5.0) * 4.2e5
            cy = (row - 4.5) * 5.2e5
        cam[c] = np.array([cx, cy]) + grid

    tiles, tile_idx, visit, ccd, weight, ra_all, dec_all = [], [], [], [], [], [], []
    for k in range(12):
        vis = 10000 + k
        tiles.append(f"150_{200 + k}")
        ra0 = 150.0 + 0.3 * k
        dec0 = 35.0
        cos_d0 = np.cos(np.deg2rad(dec0))
        theta = rng.uniform(-0.02, 0.02)
        rot = np.array(
            [[np.cos(theta), -np.sin(theta)], [np.sin(theta), np.cos(theta)]]
        )
        # Omit CCD 85 from visit 10000 to verify multi-visit initialization fills it.
        ccds_here = [c for c in range(n_ccds) if not (k == 0 and c == 85)]
        for c in ccds_here:
            pts = cam[c] @ rot.T + rng.normal(0.0, 8.0, size=(9, 2))
            if (vis, c) == inject_chip[:2]:
                pts[:, 0] += inject_chip[2] * 1e3
            if (vis, c) == inject_outer[:2]:
                pts[:, 1] += inject_outer[2] * 1e3
            ra = ra0 + pts[:, 0] / (3.6e6 * cos_d0)
            dec = dec0 + pts[:, 1] / 3.6e6
            tile_idx.append(k)
            visit.append(vis)
            ccd.append(c)
            weight.append(1.0)
            ra_all.append(ra)
            dec_all.append(dec)
    return (
        np.array(tiles),
        np.array(tile_idx),
        np.array(visit),
        np.array(ccd),
        np.array(weight),
        np.array(ra_all),
        np.array(dec_all),
    )


def test_detect_misplaced_chips_catches_interior_and_outer_ring_ccd100():
    """Detector flags both an interior chip and outer-ring CCD 100 (R > 48') with 0 FP."""
    args = _synthetic_hsc_visits(
        inject_chip=(10002, 14, 0.55), inject_outer=(10003, 100, 0.45)
    )
    out = hsc_misplaced.detect_misplaced_chips(*args, band="g")
    found = {(r["visit"], r["ccd"]): r for r in out["flagged"]}
    assert set(found) == {(10002, 14), (10003, 100)}
    assert 480.0 < found[(10002, 14)]["offset_mas"] < 620.0
    assert 380.0 < found[(10003, 100)]["offset_mas"] < 520.0
    assert np.isfinite(out["camera"][85]).all()


def _make_synthetic_coadd(tmp_path, ra0=150.0, dec0=30.0, size=128):
    """Create a minimal FITS coadd with WCS, image, mask, and variance."""
    w = WCS(naxis=2)
    w.wcs.crpix = [size / 2.0 + 0.5, size / 2.0 + 0.5]
    w.wcs.crval = [ra0, dec0]
    w.wcs.cdelt = [-0.168 / 3600.0, 0.168 / 3600.0]
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    hdr = w.to_header()

    rng = np.random.default_rng(7)
    im = rng.normal(0.0, 1.0, (size, size)).astype(np.float32)
    msk = np.zeros((size, size), dtype=np.int32)
    var = np.ones((size, size), dtype=np.float32)

    h0 = fits.PrimaryHDU()
    h0.header["FILTER"] = "g"
    h1 = fits.ImageHDU(im, header=hdr, name="IMAGE")
    h2 = fits.ImageHDU(msk, header=hdr, name="MASK")
    h2.header["MP_BAD"] = 0
    h2.header["MP_SAT"] = 1
    h3 = fits.ImageHDU(var, header=hdr, name="VARIANCE")

    path = tmp_path / "coadd_g.fits"
    fits.HDUList([h0, h1, h2, h3]).writeto(path)
    return path, w


def test_mask_misplaced_chips_flags_pixels_and_matches_visit_ids(tmp_path):
    """Masking flags pixels inside the misplaced chip polygon and respects visit IDs."""
    path, w = _make_synthetic_coadd(tmp_path)
    coadd = hsc.HscCoadd(path)

    # Without AR_HDU/PSF_ID (simulated coadd), default packaged lookup is a no-op.
    assert coadd.mask_misplaced_chips(band="g") == 0

    corners_ra, corners_dec = w.all_pix2world(
        [0.0, 63.0, 63.0, 0.0], [0.0, 0.0, 127.0, 127.0], 0
    )
    chip = hsc_misplaced.MisplacedChip(
        band="g",
        visit=322230,
        ccd=28,
        offset_mas=550.0,
        ra=corners_ra,
        dec=corners_dec,
        coadds=("150_240",),
    )

    # Simulate a real coadd whose PSF archive holds visit 322230 CCD 28 vs another visit.
    coadd._h0["AR_HDU"] = 5
    coadd._h0["PSF_ID"] = 1
    coadd._psf = SimpleNamespace(
        entries=[SimpleNamespace(visit=999999, ccd_id=28)]
    )
    assert coadd.mask_misplaced_chips([chip], band="g") == 0

    coadd._psf = SimpleNamespace(
        entries=[SimpleNamespace(visit=322230, ccd_id=28)]
    )
    assert coadd.mask_misplaced_chips([chip], band="g") == 1
    assert hsc_misplaced.MISPLACED_MASK_PLANE in coadd.mask_bits

    # Galaxy A sits inside the masked left half; Galaxy B sits cleanly on the right half.
    ra_ab, dec_ab = w.all_pix2world([30.0, 96.0], [64.0, 64.0], 0)
    bundle = coadd.extract_stamps(ra_ab, dec_ab, stamp_size=51, eval_psf=False)
    assert (bundle.weight[0] == 0).all()
    assert (bundle.flag[0] != 0).all()
    assert (bundle.weight[1] > 0).all()
    assert (bundle.flag[1] == 0).all()


def test_ngmix_drops_masked_g_and_keeps_galaxy_in_r(tmp_path):
    """A galaxy on a misplaced g chip loses g in ngmix while keeping its r fit."""
    pytest.importorskip("sourcier")
    import galsim

    from shapepipe.modules.ngmix_package import ngmix as sp_ngmix

    path, w = _make_synthetic_coadd(tmp_path)
    coadd = hsc.HscCoadd(path)
    corners_ra, corners_dec = w.all_pix2world(
        [0.0, 63.0, 63.0, 0.0], [0.0, 0.0, 127.0, 127.0], 0
    )
    chip = hsc_misplaced.MisplacedChip(
        band="g",
        visit=0,
        ccd=28,
        offset_mas=550.0,
        ra=corners_ra,
        dec=corners_dec,
        coadds=("150_240",),
    )
    assert coadd.mask_misplaced_chips([chip], band="g") == 1
    ra_a, dec_a = w.all_pix2world([30.0], [64.0], 0)
    bundle = coadd.extract_stamps(ra_a, dec_a, stamp_size=51, eval_psf=False)
    assert (bundle.flag[0] != 0).mean() > sp_ngmix.EPOCH_MASKED_FRACTION_CUT

    rng = np.random.RandomState(19)
    gal = galsim.Exponential(half_light_radius=0.5).shear(g1=0.08, g2=-0.04)
    stamp = sp_ngmix.Postage_stamp()
    stamp.ccd = 1
    stamp.ra, stamp.dec = [float(ra_a[0])] * 3, [float(dec_a[0])] * 3
    for k in range(3):
        wcs_r = galsim.JacobianWCS(-0.187 if k == 1 else 0.187, 0.0, 0.0, 0.187)
        psf_r = galsim.Moffat(beta=3.0, fwhm=0.7)
        clean = galsim.Convolve(gal, psf_r).drawImage(nx=51, ny=51, wcs=wcs_r).array
        sigma = np.sqrt((clean**2).sum()) / 25.0
        stamp.gals.append(clean + rng.normal(0, sigma, (51, 51)))
        stamp.weights.append(np.full((51, 51), sigma**-2))
        stamp.flags.append(np.zeros((51, 51), np.int32))
        stamp.psfs.append(psf_r.drawImage(nx=51, ny=51, wcs=wcs_r).array)
        stamp.jacobs.append(wcs_r)
        stamp.offsets.append(np.zeros(2))
        stamp.psf_offsets.append(None)
        stamp.epoch_names.append(f"{k}-1")

    prior = sp_ngmix.get_prior(0.187, rng)
    res, _, _ = sp_ngmix.do_ngmix_metacal(
        stamp, prior, rng, weight_source="exposure_weight"
    )
    assert res["noshear"]["flags"] == 0
    assert res["noshear"]["hsc_g"] == 0
    assert np.isfinite(res["noshear"]["g"][0])


def test_points_in_sky_polygons_roundtrip_and_ra_wrap(tmp_path):
    """CSV write/read and sky-polygon lookup match across RA=0 and variable vertices."""
    csv_path = tmp_path / "chips.csv"
    rows = [
        {
            "band": "g",
            "visit": 322230,
            "ccd": 28,
            "offset_mas": 1200.0,
            "mean_east_mas": 300.0,
            "mean_north_mas": 1100.0,
            "vertices": hsc_misplaced.format_vertices(
                [359.95, 0.05, 0.05, 0.00, 359.95],
                [30.0, 30.0, 30.08, 30.10, 30.10],
            ),
            "coadds": "280_251",
        }
    ]
    hsc_misplaced.write_misplaced_chips(csv_path, rows, header_comment="test")
    loaded = hsc_misplaced.read_misplaced_chips(csv_path, band="g")
    assert len(loaded) == 1
    assert len(loaded[0].ra) == 5
    assert loaded[0].visit == 322230 and loaded[0].ccd == 28
    assert hsc_misplaced.read_misplaced_chips(csv_path, band="z") == ()
    hit = hsc_misplaced.points_in_sky_polygons(
        [359.98, 0.02, 0.10], [30.05, 30.05, 30.05], csv_path
    )
    np.testing.assert_array_equal(hit, [True, True, False])


def test_cfis_footprint_clipping_whole_coadd_failure_and_coadd_matching(tmp_path):
    """Failed CFIS coadds emit one tile polygon and spare clean neighbouring coadds."""
    # Verify gnomonic tile pixel roundtrip at NEP high declination (Dec ~ 78 deg).
    ra0, dec0 = hsc_misplaced._cfis_tile_center("116_335")
    xs = np.array([0.0, 5000.0, 10000.0, 1234.5])
    ys = np.array([0.0, 5000.0, 10000.0, 8765.4])
    ra_rt, dec_rt = hsc_misplaced._pix_to_tan(xs, ys, ra0, dec0)
    x_rt, y_rt = hsc_misplaced._tan_to_pix(ra_rt, dec_rt, ra0, dec0)
    np.testing.assert_allclose(x_rt, xs, atol=1e-6)
    np.testing.assert_allclose(y_rt, ys, atol=1e-6)

    # Clipping a runaway polygon extending well past the tile stays strictly inside [0, 10000]^2.
    huge = np.array([[-5000.0, 2000.0], [15000.0, 2000.0], [15000.0, 12000.0], [-5000.0, 12000.0]])
    clipped = hsc_misplaced._clip_poly_to_rect(hsc_misplaced._convex_hull_2d(huge))
    assert len(clipped) == 4
    assert np.all((clipped >= -1e-6) & (clipped <= hsc_misplaced.CFIS_TILE_PIX + 1e-6))

    # Per-coadd filtering: a chip flagged on 116_335 must not mask 112_336, while a
    # whole-coadd failure (visit=0, coadds=('116_335',)) masks WISHES.116.335.z.fits.
    path_bad, w = _make_synthetic_coadd(tmp_path, ra0=ra0, dec0=dec0)
    bad_named = tmp_path / "WISHES.116.335.z.fits"
    good_named = tmp_path / "WISHES.112.336.z.fits"
    path_bad.rename(bad_named)
    good_named.write_bytes(bad_named.read_bytes())

    corners_ra, corners_dec = w.all_pix2world(
        [0.0, 63.0, 63.0, 0.0], [0.0, 0.0, 127.0, 127.0], 0
    )
    per_chip = hsc_misplaced.MisplacedChip(
        band="z", visit=309052, ccd=10, offset_mas=182408.0,
        ra=corners_ra, dec=corners_dec, coadds=("116_335",),
    )
    whole_tile = hsc_misplaced.MisplacedChip(
        band="z", visit=0, ccd=-1, offset_mas=4935.0,
        ra=corners_ra, dec=corners_dec, coadds=("116_335",),
    )
    c_good = hsc.HscCoadd(good_named)
    c_good._h0["AR_HDU"] = 5
    c_good._h0["PSF_ID"] = 1
    c_good._psf = SimpleNamespace(entries=[SimpleNamespace(visit=309052, ccd_id=10)])
    assert c_good.mask_misplaced_chips([per_chip, whole_tile], band="z") == 0

    c_bad = hsc.HscCoadd(bad_named)
    assert c_bad.mask_misplaced_chips([whole_tile], band="z") == 1
    assert hsc_misplaced.MISPLACED_MASK_PLANE in c_bad.mask_bits


def test_packaged_misplaced_chips_csv_loads():
    """Packaged survey-wide CSV loads cleanly for both g and z with bounded polygons."""
    g_chips = hsc_misplaced.read_misplaced_chips(band="g")
    z_chips = hsc_misplaced.read_misplaced_chips(band="z")
    assert len(g_chips) > 0 and len(z_chips) > 0
    assert all(c.offset_mas >= 200.0 for c in g_chips)
    assert all(c.offset_mas >= 200.0 for c in z_chips)
    assert any(c.visit == 322230 and c.ccd == 28 for c in g_chips)
    # No polygon may span more than one CFIS tile diagonal (~0.75 deg).
    for c in g_chips + z_chips:
        xyz = hsc_misplaced._unit_xyz(c.ra, c.dec)
        ctr = xyz.mean(axis=0)
        ctr /= np.linalg.norm(ctr)
        max_deg = np.degrees(2.0 * np.arcsin(np.clip(np.linalg.norm(xyz - ctr, axis=1).max() / 2.0, 0.0, 1.0)))
        assert max_deg < 0.45, f"Runaway polygon {c.band} {c.visit} {c.ccd} {c.coadds}: radius={max_deg:.3f} deg"
