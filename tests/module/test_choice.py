"""Unit tests for shapepipe.modules.detection_package.choice."""

from pathlib import Path

import galsim
import numpy as np
from astropy.io import fits
from scipy.signal import fftconvolve

from shapepipe.modules.detection_package import choice as ch
from shapepipe.modules.detection_package.detection import detect_image, read_kernel

CONFIG = Path(__file__).parents[2] / "workflow" / "config" / "cfis"


def test_assign_islands_rules():
    seg = np.zeros((40, 60), np.int32)
    seg[5:8, 5:8] = 1  # island of its own
    seg[5:8, 20:23] = 2  # shares an island with 3
    seg[5:8, 25:28] = 3
    seg[20:23, 5:8] = 4  # no island: not detected
    seg[20:23, 30:33] = 5  # island 3 px away
    det = np.zeros(seg.shape, bool)
    det[6, 6:10] = True
    det[6, 21:27] = True
    det[21, 35:38] = True
    det[35, 50:53] = True  # new
    status, islands, new, _ = ch.assign_islands(seg, det)
    assert status == {1: ch.DET_OWN, 2: ch.DET_SHARED, 3: ch.DET_SHARED,
                      5: ch.DET_NEAR}
    assert list(new) == [islands[35, 51]]


def test_assign_islands_separation_is_isotropic():
    """The same offset along any direction gets the same answer."""
    for d, is_new in ((3, False), (6, True)):
        for dy, dx in ((0, d), (d, 0), (0, -d), (-d, 0)):
            seg = np.zeros((41, 41), np.int32)
            seg[20, 20] = 1
            det = np.zeros(seg.shape, bool)
            det[20 + dy, 20 + dx] = True
            status, _, new, _ = ch.assign_islands(seg, det)
            assert (len(new) == 1) == is_new
            assert status == ({} if is_new else {1: ch.DET_NEAR})


def test_label_in_own_and_shared_island_is_shared():
    seg = np.zeros((20, 30), np.int32)
    seg[5, 2:15] = 1
    seg[5, 20:22] = 2
    det = np.zeros(seg.shape, bool)
    det[5, 3] = True
    det[5, 13:21] = True
    status, *_ = ch.assign_islands(seg, det)
    assert status == {1: ch.DET_SHARED, 2: ch.DET_SHARED}


def test_island_peaks_subpixel():
    y, x = np.mgrid[:40, :50]
    img = np.exp(-0.5 * ((x - 20.3) ** 2 + (y - 11.8) ** 2) / 2.5**2)
    islands = (img > 0.5).astype(int)
    np.testing.assert_allclose(
        ch.island_peaks(img, islands, np.array([1])), [[20.3, 11.8]], atol=0.03
    )
    assert ch.island_peaks(img, islands, np.array([], int)).shape == (0, 2)


def test_discs_are_round_and_spare_footprints():
    seg = np.zeros((30, 30), np.int32)
    seg[:, 17:] = 9
    ch.draw_discs(seg, np.array([[15.0, 15.0]]), 10)
    assert (seg[:, 17:] == 9).all()
    assert seg[15, 15] == 10 and seg[15, 13] == 10 and seg[17, 15] == 10
    alone = np.zeros((30, 30), np.int32)
    ch.draw_discs(alone, np.array([[15.0, 15.0]]), 1)
    np.testing.assert_array_equal(alone[1:, 1:], alone[1:, 1:].T)
    assert alone.sum() == 21


def test_discs_that_overlap_have_no_order():
    peaks = np.array([[15.2, 12.1], [14.1, 14.2], [17.3, 13.9]])
    down, up = np.zeros((2, 30, 30), np.int32)
    ch.draw_discs(down, peaks, 1)
    ch.draw_discs(up, peaks[::-1], 1)
    np.testing.assert_array_equal(np.where(up > 0, 4 - up, 0), down)
    assert [down[int(y + 0.5), int(x + 0.5)] for x, y in peaks] == [1, 2, 3]


def _scene():
    """An image, itself filtered by its PSF, and the sources' positions."""
    rng = np.random.default_rng(5)
    psf = galsim.Moffat(beta=3.5, fwhm=3.8).shear(g1=0.25)
    n = 600
    img = galsim.ImageF(n, n)
    iso = [(x, y) for x in (100, 250, 400, 500) for y in (100, 250, 400)]
    pair = [(300, 500), (307, 500)]
    for x, y in iso + pair:
        stamp = psf.withFlux(400.0).drawImage(
            nx=61, ny=61, scale=1, center=galsim.PositionD(x + 1, y + 1),
            method="sb")
        b = stamp.bounds & img.bounds
        img[b] += stamp[b]
    arr = img.array + rng.normal(size=(n, n))
    ker = psf.drawImage(nx=15, ny=15, scale=1, method="sb").array
    ker = ker / ker.sum()
    sig = np.sqrt((ker**2).sum())
    # a faint source, put at a fixed PSF-filtered height whatever the noise
    faint = (500, 500)
    stamp = psf.drawImage(nx=61, ny=61, scale=1, method="sb").array
    box = np.s_[faint[1] - 30:faint[1] + 31, faint[0] - 30:faint[0] + 31]
    arr[box] = 0.1 * arr[box]
    arr[box] += 5.0 * stamp / fftconvolve(stamp, ker, mode="same").max() * sig
    return arr, fftconvolve(arr, ker[::-1, ::-1], mode="same"), iso, pair, faint


def _at(cat, pos):
    d = np.hypot(cat["X_IMAGE"] - 1 - pos[0], cat["Y_IMAGE"] - 1 - pos[1])
    return np.flatnonzero(d < 2.5)


def test_round_outlines_with_the_psf_filtered_choice():
    """An elliptical PSF, a pair along its long axis that the PSF-filtered image
    merges, isolated galaxies, and a source only the PSF-filtered image detects."""
    image, filtered, iso, pair, faint = _scene()
    header = fits.Header(dict(
        CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRVAL1=180.0, CRVAL2=40.0,
        CRPIX1=300.0, CRPIX2=300.0, CD1_1=-5.2e-5, CD2_2=5.2e-5, CD1_2=0.0,
        CD2_1=0.0, GAIN=1e6, SATURATE=1e9,
    ))
    kernel = read_kernel(CONFIG / "gauss_3.0_7x7.conv")
    pixels = 1 / np.sqrt(np.sum((kernel / kernel.sum()) ** 2))

    def detect(**choice):
        return detect_image(
            image, np.ones(image.shape), header, kernel, nsigma=1.5 * pixels,
            minarea=3, mesh=256, mesh_filter=3, stamp=51, **choice
        )[:2]

    alone, seg_alone = detect()
    cat, seg = detect(filtered=filtered, filtered_nsigma=4.0)

    # Kept rows measure the same as without the choice, but for light that is
    # another object's in one run and sky in the other.
    old = np.flatnonzero(cat["PSF_DET"] != ch.DET_NEW)
    new = np.flatnonzero(cat["PSF_DET"] == ch.DET_NEW)
    for i in old:
        j = _at(alone, (cat["X_IMAGE"][i] - 1, cat["Y_IMAGE"][i] - 1))
        assert np.isclose(alone["X_IMAGE"][j], cat["X_IMAGE"][i]).any()
    # The footprints only gain the new objects' discs.
    assert ((seg_alone == 0) == ((seg == 0) | np.isin(seg, new + 1))).all()

    for pos in iso:
        assert len(_at(cat, pos)) == 1
    # Two rows, though the PSF-filtered image holds the pair in one island.
    i, j = (_at(cat, p) for p in pair)
    assert len(i) == len(j) == 1 and i != j
    assert cat["FLAGS"][i[0]] & 2 and cat["FLAGS"][j[0]] & 2
    assert cat["PSF_DET"][i[0]] == ch.DET_SHARED

    # The faint source: absent without the choice, a row with a disc with it.
    assert len(_at(alone, faint)) == 0
    k = _at(cat, faint)
    assert len(k) == 1 and cat["PSF_DET"][k[0]] == ch.DET_NEW
    assert 15 <= (seg == cat["NUMBER"][k[0]]).sum() <= 25
    # Every row has a footprint, and an object without a row has no number.
    assert set(np.unique(seg)) - {ch.NO_ROW, 0} == set(cat["NUMBER"])


def test_the_threshold_follows_the_noise_that_each_psf_leaves():
    """White noise under a PSF that is sharp on one half of the tile and broad on
    the other: noise passes the threshold as rarely on both."""
    n = 1536
    image = np.random.default_rng(5).normal(size=(n, n))

    def through(fwhm):
        ker = galsim.Gaussian(fwhm=fwhm).drawImage(nx=15, ny=15, scale=1).array
        return fftconvolve(image, ker / ker.sum(), mode="same")

    filtered = through(2.4)
    filtered[:, n // 2:] = through(4.8)[:, n // 2:]
    header = fits.Header(dict(
        CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRVAL1=180.0, CRVAL2=40.0,
        CRPIX1=300.0, CRPIX2=300.0, CD1_1=-5.2e-5, CD2_2=5.2e-5, CD1_2=0.0,
        CD2_1=0.0, GAIN=1e6, SATURATE=1e9,
    ))
    cat = detect_image(
        image, np.ones(image.shape), header, np.ones((1, 1)), nsigma=8, minarea=3,
        mesh=256, mesh_filter=3, filtered=filtered, filtered_nsigma=3.0,
    )[0]
    sharp = (cat["X_IMAGE"] < n / 2).sum()
    broad = len(cat["X_IMAGE"]) - sharp
    assert 0.5 < (sharp + 1) / (broad + 1) < 2


def test_choose_whole_pixel_peaks_and_empty_image():
    """Without ``subpixel``, peaks centre new-object discs on the integer peak pixel."""
    y, x = np.mgrid[:40, :50]
    img = np.exp(-0.5 * ((x - 20.3) ** 2 + (y - 11.8) ** 2) / 2.5**2)
    islands = (img > 0.5).astype(int)
    np.testing.assert_array_equal(
        ch.island_peaks(img, islands, np.array([1]), subpixel=False),
        [[20.0, 12.0]],
    )
    empty = np.zeros((20, 20), np.int32)
    labels, level, status = ch.choose(
        empty, np.zeros(0), np.zeros((20, 20), bool), np.zeros((20, 20)),
        subpixel=False,
    )
    assert labels.sum() == 0 and len(level) == 0 and len(status) == 0
