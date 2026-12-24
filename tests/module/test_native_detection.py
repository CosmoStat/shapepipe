"""Tests for Stage 2 native detection columns, stack-5 PSF, and counter."""

import galsim
import numpy as np
from astropy.io import fits
from shapepipe.modules.make_cat_package import make_cat
from shapepipe.modules.psfex_interp_package import counter_filter as cf
from shapepipe.modules.psfex_interp_package import psfex_interp as pi
from shapepipe.modules.sextractor_package import native_detection as nd


def test_compute_blend_groups_8conn_strip_seam_and_dropped_bridge():
    """Verify 8-connectivity, strip seam merge, and ignored dropped labels."""
    # Height crosses _STRIP_ROWS (1024) so seam-handling is directly exercised.
    ny, nx = nd._STRIP_ROWS + 10, 40
    seg = np.zeros((ny, nx), dtype=np.int32)

    # Group 1 (10, 20, 30): 10 touches 20 diagonally across the strip seam;
    # 20 touches 30 horizontally.
    seg[nd._STRIP_ROWS - 2 : nd._STRIP_ROWS, 5:7] = 10
    seg[nd._STRIP_ROWS : nd._STRIP_ROWS + 2, 7:9] = 20
    seg[nd._STRIP_ROWS : nd._STRIP_ROWS + 2, 9:11] = 30

    # Objects 40 and 50 are separated by a dropped footprint (label 99):
    # they must NOT be bridged into one blend group.
    seg[10:13, 10:13] = 40
    seg[10:13, 13:16] = 99
    seg[10:13, 16:19] = 50

    # Isolated object 60 and empty-footprint object 70.
    seg[20:23, 20:23] = 60

    numbers = np.array([30, 10, 20, 40, 50, 60, 70], dtype=np.int32)
    bid, nb = nd.compute_blend_groups(seg, numbers)
    assert bid.dtype == np.int32 and nb.dtype == np.int32
    by_num = dict(zip(numbers.tolist(), zip(bid.tolist(), nb.tolist())))
    assert by_num[10] == (10, 3)
    assert by_num[20] == (10, 3)
    assert by_num[30] == (10, 3)
    assert by_num[40] == (40, 1)
    assert by_num[50] == (50, 1)
    assert by_num[60] == (60, 1)
    assert by_num[70] == (70, 1)


def test_compute_blend_groups_randomized_invariants():
    """Seeded randomized check against explicit scipy connected components."""
    from scipy import ndimage

    rng = np.random.default_rng(20261219)
    ny, nx = 96, 96
    seg = np.zeros((ny, nx), dtype=np.int32)
    all_labs = np.arange(1, 31, dtype=np.int32)
    for lab in all_labs:
        yc = int(rng.integers(2, ny - 2))
        xc = int(rng.integers(2, nx - 2))
        seg[yc - 2 : yc + 3, xc - 2 : xc + 3] = lab
    kept = np.sort(rng.choice(all_labs, size=24, replace=False))
    bid, nb = nd.compute_blend_groups(seg, kept)

    kept_set = set(kept.tolist())
    seg_kept = np.where(np.isin(seg, kept), seg, 0)
    cc, _ = ndimage.label(seg_kept > 0, structure=np.ones((3, 3), int))
    parent = {int(n): int(n) for n in kept}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for cid in range(1, int(cc.max()) + 1):
        labs = [
            int(v) for v in np.unique(seg_kept[cc == cid]) if v in kept_set
        ]
        for lab in labs[1:]:
            r0, r1 = find(labs[0]), find(lab)
            if r0 != r1:
                parent[max(r0, r1)] = min(r0, r1)

    groups = {}
    for n in kept.tolist():
        groups.setdefault(find(n), []).append(n)
    ref_bid = {n: min(g) for g in groups.values() for n in g}
    ref_nb = {n: len(g) for g in groups.values() for n in g}

    for n, b, c in zip(kept.tolist(), bid.tolist(), nb.tolist()):
        assert b == ref_bid[n]
        assert c == ref_nb[n]


def test_gaia_star_masks_radii_and_ra_wrap():
    """Verify halo/body bits across G magnitudes and the RA=0/360 seam."""
    g_ra = np.array([359.99, 10.0, 20.0])
    g_dec = np.array([0.0, 20.0, 20.0])
    g_mag = np.array([9.0, 15.0, 18.5])

    r_halo_9 = float(nd.gaia_star_halo_radius(9.0))
    r_body_9 = float(nd.gaia_star_body_radius(9.0))
    r_body_15 = float(nd.gaia_star_body_radius(15.0))
    assert 220.0 < r_halo_9 < 240.0
    assert 65.0 < r_body_9 < 80.0
    assert 13.0 < r_body_15 < 17.0
    assert float(nd.gaia_star_halo_radius(15.0)) == 0.0
    assert float(nd.gaia_star_body_radius(18.5)) == 0.0

    ra = np.array(
        [
            (359.99 + 40.0 / 3600.0) % 360.0,
            (359.99 + 150.0 / 3600.0) % 360.0,
            (359.99 + 400.0 / 3600.0) % 360.0,
            10.0,
            20.0,
        ]
    )
    dec = np.array(
        [0.0, 0.0, 0.0, 20.0 + 8.0 / 3600.0, 20.0 + 5.0 / 3600.0]
    )
    m = nd.compute_gaia_star_masks(ra, dec, g_ra, g_dec, g_mag)
    assert m[0] == (nd.MASK_STAR_HALO | nd.MASK_STAR_BODY)
    assert m[1] == nd.MASK_STAR_HALO
    assert m[2] == 0
    assert m[3] == nd.MASK_STAR_BODY
    assert m[4] == 0


def test_pixel_masks_and_star_locus():
    """Verify defect/no-r bits and stellar locus when galaxies dominate."""
    ny, nx = 64, 64
    seg = np.zeros((ny, nx), dtype=np.int32)
    weight = np.ones((ny, nx), dtype=np.float32)
    image = np.zeros((ny, nx), dtype=np.float32)

    seg[5:10, 5:10] = 1
    seg[15:20, 15:20] = 2
    weight[15, 15] = 0.0
    seg[25:30, 25:30] = 3
    image[27, 27] = 10000.0
    seg[35:40, 35:40] = 4
    weight[37, 37] = 0.0

    x = np.array([7.0, 17.0, 27.0, 37.0])
    y = np.array([7.0, 17.0, 27.0, 37.0])
    flags = np.array([3, 0, 0, 0], dtype=np.int32)
    nums = np.array([1, 2, 3, 4], dtype=np.int32)
    pm = nd.compute_pixel_masks(
        x, y, flags, seg, nums, weight, image=image, saturate=9500.0
    )
    assert pm[0] == 0
    assert pm[1] == nd.MASK_PIXEL_DEFECT
    assert pm[2] == nd.MASK_PIXEL_DEFECT
    assert (pm[3] & nd.MASK_NO_R_DATA) != 0

    # Non-finite coordinates map cleanly to MASK_NO_R_DATA without warnings.
    pm_nan = nd.compute_pixel_masks(
        np.array([np.nan]),
        np.array([5.0]),
        np.array([0], dtype=np.int32),
        seg,
        np.array([1], dtype=np.int32),
        weight,
    )
    assert (pm_nan[0] & nd.MASK_NO_R_DATA) != 0

    rng = np.random.default_rng(7)
    n_stars, n_gals = 60, 180
    mag = np.concatenate(
        [rng.uniform(18.2, 21.8, n_stars), rng.uniform(18.2, 21.8, n_gals)]
    )
    fr = np.concatenate(
        [rng.normal(2.10, 0.04, n_stars), rng.normal(3.60, 0.45, n_gals)]
    )
    flg = np.zeros(n_stars + n_gals, dtype=np.int32)
    mn = np.zeros(n_stars + n_gals, dtype=np.int32)
    mn[:30] = nd.MASK_STAR_BODY | nd.MASK_STAR_HALO
    mn[30:35] = nd.MASK_PIXEL_DEFECT
    ra = np.linspace(150.0, 150.2, n_stars + n_gals)
    dec = np.full(n_stars + n_gals, 50.0)
    sf, mode = nd.select_tile_stars(
        mag, fr, flg, mn, *rng.uniform(0, 1e4, (2, len(mag))),
        ra=ra, dec=dec, bin_ra=ra[:1], bin_dec=dec[:1]
    )
    assert abs(mode - 2.10) < 0.05
    assert not sf[0]
    assert sf[1:30].sum() >= 25
    assert not np.any(sf[30:35])
    assert sf[n_stars:].sum() <= 2


def test_stars_are_found_on_both_sides_of_a_jump_in_seeing():
    """Half a tile has stars 0.3 pixels larger, beyond the locus' width."""
    rng = np.random.default_rng(3)
    x, y = rng.uniform(0, 1e4, (2, 1600))
    star = np.arange(1600) < 400
    fr = np.where(
        star, np.where(x < 5000, 2.35, 2.65) + rng.normal(0, 0.03, 1600),
        rng.uniform(2.5, 7.0, 1600),
    )
    none = np.zeros(1600, np.int32)
    chosen, _ = nd.select_tile_stars(
        rng.uniform(18.0, 20.5, 1600), fr, none, none, x, y
    )
    for side in (x < 5000, x > 5000):
        assert chosen[star & side].mean() > 0.9
    assert chosen[~star].sum() < 0.15 * chosen.sum()


def test_add_native_detection_columns_fits_roundtrip_and_empty(tmp_path):
    """Verify FITS-LDAC contract columns, make_cat reader, and 0-row safety."""
    seg = np.zeros((64, 64), dtype=np.int32)
    seg[10:15, 10:15] = 1
    seg[10:15, 15:20] = 2
    seg[40:45, 40:45] = 3
    weight = np.ones((64, 64), dtype=np.float32)
    img = np.zeros((64, 64), dtype=np.float32)
    hdr = fits.Header({"SATURATE": 9000.0})

    seg_path = tmp_path / "seg.fits"
    wt_path = tmp_path / "wt.fits"
    im_path = tmp_path / "im.fits"
    fits.PrimaryHDU(seg).writeto(seg_path)
    fits.PrimaryHDU(weight).writeto(wt_path)
    fits.PrimaryHDU(img, header=hdr).writeto(im_path)

    gaia_path = tmp_path / "gaia.npz"
    np.savez(
        gaia_path,
        ra=np.array([210.0]),
        dec=np.array([54.0]),
        star_ra=np.array([210.1]),
        star_dec=np.array([54.1]),
        phot_g_mean_mag=np.array([9.5]),
    )

    # 7 objects: 5 clean stars + 1 Gaia binary + 1 galaxy so STAR_FLAG holds
    # both True and False rows (verifies FITS 'L' bool decoding in make_cat).
    cat_path = tmp_path / "sexcat-255-290.fits"
    ra_arr = np.array(
        [210.0, 210.001, 210.1, 210.002, 210.003, 210.004, 210.005]
    )
    dec_arr = np.array([54.0, 54.0, 54.1, 54.0, 54.0, 54.0, 54.0])
    mag_arr = np.array(
        [19.5, 20.0, 23.0, 19.2, 19.6, 19.8, 20.1], np.float32
    )
    fr_arr = np.array([2.0, 2.0, 3.8, 2.0, 2.01, 1.99, 2.02], np.float32)
    cols = [
        fits.Column(
            name="NUMBER", format="J", array=np.arange(1, 8, dtype=np.int32)
        ),
        fits.Column(
            name="XWIN_IMAGE",
            format="D",
            array=np.array([13.0, 18.0, 43.0, 25.0, 30.0, 35.0, 50.0]),
        ),
        fits.Column(
            name="YWIN_IMAGE",
            format="D",
            array=np.array([13.0, 13.0, 43.0, 25.0, 30.0, 35.0, 50.0]),
        ),
        fits.Column(name="XWIN_WORLD", format="D", array=ra_arr),
        fits.Column(name="YWIN_WORLD", format="D", array=dec_arr),
        fits.Column(name="MAG_AUTO", format="E", array=mag_arr),
        fits.Column(name="FLUX_RADIUS", format="E", array=fr_arr),
        fits.Column(name="FLAGS", format="I", array=np.zeros(7, np.int16)),
        fits.Column(
            name="PSF_DET",
            format="J",
            array=np.array([1, 2, 4, 1, 1, 1, 1], np.int32),
        ),
    ]
    imhead = fits.BinTableHDU.from_columns(
        [fits.Column(name="Field Header Card", format="80A", array=["END"])],
        name="LDAC_IMHEAD",
    )
    hdul = fits.HDUList(
        [
            fits.PrimaryHDU(),
            imhead,
            fits.BinTableHDU.from_columns(cols, name="LDAC_OBJECTS"),
        ]
    )
    hdul.writeto(cat_path)

    summ = nd.add_native_detection_columns(
        str(cat_path),
        str(seg_path),
        255290,
        str(wt_path),
        image_path=str(im_path),
        gaia_path=str(gaia_path),
    )
    assert summ["n_obj"] == 7
    assert summ["n_blended"] == 2
    assert summ["n_mask_halo"] == 1
    assert summ["n_mask_body"] == 1
    assert summ["n_stars"] == 5

    mc = make_cat.read_sextractor_data(str(cat_path))
    expected_ids = np.array(
        [10**12 + 255290 * 10**6 + n for n in range(1, 8)], np.int64
    )
    np.testing.assert_array_equal(mc["OBJECT_ID"], expected_ids)
    np.testing.assert_array_equal(mc["PSF_DET"], [1, 2, 4, 1, 1, 1, 1])
    np.testing.assert_array_equal(mc["BLEND_ID"], [1, 1, 3, 4, 5, 6, 7])
    np.testing.assert_array_equal(mc["N_BLEND"], [2, 2, 1, 1, 1, 1, 1])
    assert mc["MASK_NATIVE"][2] == (nd.MASK_STAR_HALO | nd.MASK_STAR_BODY)
    assert mc["STAR_FLAG"].dtype == bool
    np.testing.assert_array_equal(
        mc["STAR_FLAG"], [False, True, False, True, True, True, True]
    )

    empty_path = tmp_path / "sexcat-255-291.fits"
    ecols = [
        fits.Column(name=c.name, format=c.format, array=c.array[:0])
        for c in cols[:-1]
    ]
    fits.HDUList(
        [
            fits.PrimaryHDU(),
            fits.BinTableHDU.from_columns(ecols, name="LDAC_OBJECTS"),
        ]
    ).writeto(empty_path)
    esumm = nd.add_native_detection_columns(
        str(empty_path),
        str(seg_path),
        255291,
        str(wt_path),
        gaia_path=str(gaia_path),
    )
    assert esumm["n_obj"] == 0
    contract_cols = (
        "OBJECT_ID",
        "PSF_DET",
        "BLEND_ID",
        "N_BLEND",
        "MASK_NATIVE",
        "STAR_FLAG",
    )
    with fits.open(empty_path) as h:
        d = h["LDAC_OBJECTS"].data
        for col in contract_cols:
            assert col in d.names
            assert len(d[col]) == 0


def test_evaluate_psfex_supports_stack5_lanczos_and_reference_colour(tmp_path):
    """Verify evaluate_psfex handles stack-5 JPSF_LA=7 and chromatic header."""
    n_mod = 73
    samp = 0.7
    psf_img = (
        galsim.Gaussian(sigma=2.0 / samp)
        .shear(g1=0.04, g2=-0.02)
        .drawImage(nx=n_mod, ny=n_mod, scale=1.0, method="no_pixel")
        .array.astype(np.float32)
    )
    psf_img = psf_img / (psf_img.sum() * samp * samp)
    basis = np.zeros((3, n_mod, n_mod), dtype=np.float32)
    basis[0] = psf_img

    col = fits.Column(
        name="PSF_MASK",
        format=f"{basis.size}E",
        dim=f"({n_mod},{n_mod},3)",
        array=basis[None],
    )
    hdu = fits.BinTableHDU.from_columns([col], name="PSF_DATA")
    hdu.header.update(
        ACCEPTED=80,
        CHI2=1.05,
        PSF_SAMP=samp,
        POLNAXIS=2,
        POLNGRP=1,
        POLGRP1=1,
        POLGRP2=1,
        POLDEG1=2,
        POLZERO1=1000.0,
        POLSCAL1=1000.0,
        POLZERO2=2000.0,
        POLSCAL2=2000.0,
        JPSF_LA=7,
        JPSF_CM="wfc_dcr",
        JPSF_RBL=-0.02,
        JPSF_RVD=0.001,
    )
    p = tmp_path / "stack5.psf"
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(p)

    stamps = pi.evaluate_psfex(
        str(p),
        np.array([[1000.0, 2000.0], [1200.0, 2100.0]]),
        star_thresh=22,
        chi2_thresh=2.0,
        reserve_verdict=True,
    )
    assert isinstance(stamps, np.ndarray)
    assert stamps.shape == (2, 51, 51)
    assert np.all(np.isfinite(stamps))
    assert abs(stamps[0].sum() - 1.0) < 0.02


def test_counter_kernel_partial_strength():
    """Verify counter_kernel strength=1 rounds PSF*K and 0.6 leaves 40%."""
    from scipy.signal import fftconvolve

    psf = (
        galsim.Moffat(beta=3.5, fwhm=3.6)
        .shear(g1=0.05, g2=-0.03)
        .drawImage(nx=25, ny=25, scale=1.0, method="no_pixel")
        .array.astype(np.float64)
    )
    psf /= psf.sum()

    k0, info0 = cf.counter_kernel(psf, strength=0.0)
    kg1, kg2, _ = cf.measure_hsm(k0)
    assert np.hypot(kg1, kg2) < 1e-3
    rg1, rg2 = info0["residual_g1"], info0["residual_g2"]

    k1, info1 = cf.counter_kernel(psf, strength=1.0)
    assert info1["residual_g"] < 1e-3

    k06, info06 = cf.counter_kernel(psf, strength=0.6)
    g1_06, g2_06, _ = cf.measure_hsm(fftconvolve(psf, k06, mode="full"))
    assert abs(g1_06 - 0.4 * rg1) < 3e-3
    assert abs(g2_06 - 0.4 * rg2) < 3e-3
    assert np.hypot(info06["g1"], info06["g2"]) < np.hypot(
        info1["g1"], info1["g2"]
    )
    assert info06["strength"] == 0.6
