"""Unit tests for sextractor_package.decouple_detection.

The last test runs the real SExtractor through sextractor_runner on a small
scene: an elliptical PSF, a pair along its long axis that the PSF-filtered
image merges, isolated galaxies, and one source only the PSF-filtered image
detects.
"""

import logging
import shutil
from pathlib import Path

import galsim
import numpy as np
import pytest
from astropy.io import fits
from scipy.signal import fftconvolve

from shapepipe.modules import sextractor_runner as runner_module
from shapepipe.modules.sextractor_package import decouple_detection as dd
from shapepipe.pipeline.config import CustomParser

CONFIG = Path(__file__).parents[2] / "workflow" / "config" / "cfis"
NUM = "-001-001"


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
    status, islands, new = dd.assign_islands(seg, det)
    assert status == {1: dd.DET_OWN, 2: dd.DET_SHARED, 3: dd.DET_SHARED,
                      5: dd.DET_NEAR}
    assert list(new) == [islands[35, 51]]


def test_assign_islands_separation_is_isotropic():
    """The same offset along any direction gets the same answer."""
    for d, is_new in ((3, False), (6, True)):
        for dy, dx in ((0, d), (d, 0), (0, -d), (-d, 0)):
            seg = np.zeros((41, 41), np.int32)
            seg[20, 20] = 1
            det = np.zeros(seg.shape, bool)
            det[20 + dy, 20 + dx] = True
            status, _, new = dd.assign_islands(seg, det)
            assert (len(new) == 1) == is_new
            assert status == ({} if is_new else {1: dd.DET_NEAR})


def test_label_in_own_and_shared_island_is_shared():
    seg = np.zeros((20, 30), np.int32)
    seg[5, 2:15] = 1
    seg[5, 20:22] = 2
    det = np.zeros(seg.shape, bool)
    det[5, 3] = True
    det[5, 13:21] = True
    status, _, _ = dd.assign_islands(seg, det)
    assert status == {1: dd.DET_SHARED, 2: dd.DET_SHARED}


def test_island_peaks_subpixel():
    y, x = np.mgrid[:40, :50]
    img = np.exp(-0.5 * ((x - 20.3) ** 2 + (y - 11.8) ** 2) / 2.5**2)
    islands = (img > 0.5).astype(int)
    np.testing.assert_allclose(
        dd.island_peaks(img, islands, np.array([1])), [[20.3, 11.8]], atol=0.03
    )
    assert dd.island_peaks(img, islands, np.array([], int)).shape == (0, 2)


def test_marker_filtered_peak_and_thresholds():
    y, x = np.mgrid[-7:8, -7:8]
    ker = np.exp(-0.5 * (x**2 + y**2) / dd.MARKER_SIGMA**2)
    ker /= ker.sum()
    out = dd.add_markers(np.zeros((41, 41)), np.array([[20.0, 20.0]]), [2.0])
    peak = fftconvolve(out, ker, mode="same").max()
    assert peak == pytest.approx(2.0 * dd.MARKER_PEAK, rel=0.01)

    data = np.array([(11.0, 11.0, 3.0)], dtype=[
        ("X_IMAGE", "f4"), ("Y_IMAGE", "f4"), ("THRESHOLD", "f4")])
    weight = np.ones((30, 30))
    weight[:, 20:] = 0.25
    thr = dd.local_thresholds(np.array([[5.0, 5.0], [25.0, 5.0]]), weight, data)
    np.testing.assert_allclose(thr, [3.0, 6.0])


def test_discs_are_round_and_spare_footprints():
    seg = np.zeros((30, 30), np.int32)
    seg[:, 17:] = 9
    dd.draw_discs(seg, np.array([[15.0, 15.0]]), [10])
    assert (seg[:, 17:] == 9).all()
    assert seg[15, 15] == 10 and seg[15, 13] == 10 and seg[17, 15] == 10
    alone = np.zeros((30, 30), np.int32)
    dd.draw_discs(alone, np.array([[15.0, 15.0]]), [1])
    np.testing.assert_array_equal(alone[1:, 1:], alone[1:, 1:].T)
    assert alone.sum() == 21


def _scene(root):
    """Image, weight and PSF-filtered image, with the sources' positions."""
    rng = np.random.default_rng(5)
    psf = galsim.Moffat(beta=3.5, fwhm=3.8).shear(g1=0.25)
    n = 600
    img = galsim.ImageF(n, n)
    iso = [(x, y) for x in (100, 250, 400, 500) for y in (100, 250, 400)]
    pair = [(300, 500), (307, 500)]
    for (x, y), flux in [(p, 400.0) for p in iso + pair]:
        stamp = psf.withFlux(flux).drawImage(
            nx=61, ny=61, scale=1, center=galsim.PositionD(x + 1, y + 1),
            method="sb")
        b = stamp.bounds & img.bounds
        img[b] += stamp[b]
    noise = rng.normal(size=(n, n))
    faint = (500, 500)
    arr = img.array + noise
    ker = psf.drawImage(nx=15, ny=15, scale=1, method="sb").array
    ker = ker / ker.sum()
    sig = np.sqrt((ker**2).sum())
    # a faint source, put at a fixed PSF-filtered height whatever the noise
    stamp = psf.drawImage(nx=61, ny=61, scale=1, method="sb").array
    box = np.s_[faint[1] - 30:faint[1] + 31, faint[0] - 30:faint[0] + 31]
    arr[box] = 0.1 * arr[box]
    arr[box] += 5.0 * stamp / fftconvolve(stamp, ker, mode="same").max() * sig
    det = fftconvolve(arr, ker[::-1, ::-1], mode="same")
    wcs = fits.Header()
    for k, v in dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRVAL1=180.0,
                     CRVAL2=40.0, CRPIX1=300.0, CRPIX2=300.0, CD1_1=-5.2e-5,
                     CD2_2=5.2e-5, CD1_2=0.0, CD2_1=0.0, GAIN=1e6,
                     SATURATE=1e9).items():
        wcs[k] = v
    paths = {}
    for name, a in (("image", arr), ("weight", np.ones((n, n))),
                    ("detect", det)):
        paths[name] = str(root / f"{name}{NUM}.fits")
        fits.PrimaryHDU(a.astype(np.float32), header=wcs).writeto(paths[name])
    return paths, iso, pair, faint


def _sextract(root, paths, psf_dot_sex=None, coupled=False):
    (root / "output").mkdir(parents=True)
    (root / "tmp").mkdir()
    section = {
        "EXEC_PATH": "source-extractor",
        "DOT_SEX_FILE": str(CONFIG / "default_tile.sex"),
        "DOT_PARAM_FILE": str(CONFIG / "default_noimaflags.param"),
        "DOT_CONV_FILE": str(CONFIG / "gauss_3.0_7x7.conv"),
        "WEIGHT_IMAGE": "True", "FLAG_IMAGE": "False", "PSF_FILE": "False",
        "DETECTION_IMAGE": "False", "DETECTION_WEIGHT": "False",
        "ZP_FROM_HEADER": "False", "BKG_FROM_HEADER": "False",
        "CHECKIMAGE": "BACKGROUND, SEGMENTATION", "SEG_VIGNET": "True",
        "MAKE_POST_PROCESS": "False",
    }
    files = [paths["image"], paths["weight"]]
    if coupled:
        section.update(DETECTION_IMAGE="True", DOT_SEX_FILE=str(psf_dot_sex))
        files.append(paths["detect"])
    elif psf_dot_sex:
        section["PSF_DETECTION_DOT_SEX"] = str(psf_dot_sex)
        files.append(paths["detect"])
    config = CustomParser()
    config["SEXTRACTOR_RUNNER"] = section
    runner_module.sextractor_runner(
        files, {"output": str(root / "output"), "tmp": str(root / "tmp")},
        NUM, config, "SEXTRACTOR_RUNNER", logging.getLogger("test"),
    )
    cat = fits.getdata(root / "output" / f"sexcat{NUM}.fits", "LDAC_OBJECTS")
    seg = fits.getdata(root / "output" / f"segmentation{NUM}.fits")
    assert sorted(p.name for p in (root / "output").iterdir()) == [
        f"background{NUM}.fits", f"segmentation{NUM}.fits",
        f"sexcat{NUM}.fits"]
    return cat, seg


def _at(cat, pos):
    d = np.hypot(cat["X_IMAGE"] - 1 - pos[0], cat["Y_IMAGE"] - 1 - pos[1])
    return np.flatnonzero(d < 2.5)


@pytest.mark.skipif(
    shutil.which("source-extractor") is None, reason="needs SExtractor"
)
def test_real_sextractor_round_segmentation_psf_choice(tmp_path):
    paths, iso, pair, faint = _scene(tmp_path)
    text = (CONFIG / "default_tile.sex").read_text()
    out = []
    for line in text.splitlines():
        if line.startswith("DETECT_THRESH "):
            line = "DETECT_THRESH    4.0"
        if line.startswith("FILTER  "):
            line = "FILTER           N"
        out.append(line)
    map_sex = tmp_path / "map.sex"
    map_sex.write_text("\n".join(out) + "\n")

    rnd, seg_rnd = _sextract(tmp_path / "round", paths)
    dec, seg_dec = _sextract(tmp_path / "dec", paths, map_sex)

    # rows of the round run are unchanged where kept
    old = dec["PSF_DET"] != dd.DET_NEW
    where = {int(n): i for i, n in enumerate(rnd["NUMBER"])}
    idx = [where[int(n)] for n in dec["NUMBER"][old]]
    for name in rnd.names:
        if name == "SEG_VIGNET":
            continue
        np.testing.assert_array_equal(dec[name][old], rnd[name][idx], name)

    # the segmentation only gains the new objects' discs
    same = seg_dec == seg_rnd
    assert (seg_rnd[~same] == 0).all()
    assert set(np.unique(seg_dec[~same])) == set(dec["NUMBER"][~old])

    for pos in iso:
        assert len(_at(dec, pos)) == 1
    # the PSF-filtered image's own segmentation merges the pair along the PSF;
    # here it stays two deblended rows
    coupled, _ = _sextract(tmp_path / "map", paths, map_sex, coupled=True)
    mid = np.mean(pair, axis=0)
    near = np.hypot(coupled["X_IMAGE"] - 1 - mid[0],
                    coupled["Y_IMAGE"] - 1 - mid[1]) < 6
    assert near.sum() == 1 and not coupled["FLAGS"][near][0] & 2
    i, j = (_at(dec, p) for p in pair)
    assert len(i) == len(j) == 1 and i != j
    assert dec["FLAGS"][i[0]] & 2 and dec["FLAGS"][j[0]] & 2
    assert dec["PSF_DET"][i[0]] == dd.DET_SHARED

    # the faint source: absent from the round run, a row with a disc here
    assert len(_at(rnd, faint)) == 0
    k = _at(dec, faint)
    assert len(k) == 1 and dec["PSF_DET"][k[0]] == dd.DET_NEW
    number = dec["NUMBER"][k[0]]
    assert number > rnd["NUMBER"].max()
    assert 15 <= (seg_dec == number).sum() <= 25
    assert dec["SEG_VIGNET"][k[0]][25, 25] == number
    assert dec["SEG_LABEL"][k[0]] == number

    # rows left out are foreign light in the stamps, not sky
    gone = set(rnd["NUMBER"]) - set(dec["NUMBER"])
    for row in dec:
        stamp = row["SEG_VIGNET"]
        assert not gone & set(np.unique(stamp))


def test_local_thresholds_empty_round_catalogue():
    peaks = np.array([[5.0, 5.0], [10.0, 10.0]])
    weight = np.full((20, 20), 4.0)
    weight[10, 10] = 0.0
    empty = np.zeros(
        0, dtype=[("X_IMAGE", "f8"), ("Y_IMAGE", "f8"), ("THRESHOLD", "f8")]
    )
    thr = dd.local_thresholds(peaks, weight, empty)
    np.testing.assert_allclose(thr, [0.5, 1.0])
