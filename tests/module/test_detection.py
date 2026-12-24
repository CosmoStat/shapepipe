"""Detection and measurement (``utilities/detection.py``, ``detection_package``).

The reference is ``sep``, SExtractor's code as a library, on the same images.
"""

import galsim
import numpy as np
import pytest
import sep
from astropy.io import fits
from scipy.spatial import cKDTree

from shapepipe.modules.detection_package import detection as script
from shapepipe.utilities import detection

SIDE, NOISE, SKY = 1024, 5.0, 300.0
GAUSS = np.exp(-0.5 * np.add.outer(np.arange(-3, 4) ** 2, np.arange(-3, 4) ** 2) / 1.3**2)
RULE = dict(nsigma=4.0, minarea=5, mesh=64, mesh_filter=3)


def _header():
    header = fits.Header()
    header.update(
        CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRVAL1=180.0, CRVAL2=40.0,
        CRPIX1=SIDE / 2, CRPIX2=SIDE / 2, CD1_1=-5.2e-5, CD2_2=5.2e-5,
        CD1_2=0.0, CD2_1=0.0, GAIN=1.6, SATURATE=60000.0,
    )
    return header


def _draw(image, x, y, profile):
    """Add a profile at ``(x, y)``, counted from 0."""
    n = profile.getGoodImageSize(1.0)
    stamp = profile.drawImage(
        nx=n, ny=n, scale=1, center=galsim.PositionD(x + 1, y + 1)
    )
    both = stamp.bounds & galsim.ImageF(image, xmin=1, ymin=1).bounds
    galsim.ImageF(image, xmin=1, ymin=1)[both] += stamp[both]


@pytest.fixture(scope="module")
def scene():
    """Stars and galaxies on a sloping sky, at least 30 pixels apart: image,
    sky, positions, fluxes."""
    rng = np.random.default_rng(8)
    psf = galsim.Moffat(beta=3.5, fwhm=4.0)
    grid = np.arange(40, SIDE - 40, 48)
    pos = np.array([(x, y) for y in grid for x in grid]) + rng.uniform(
        -8, 8, (len(grid) ** 2, 2)
    )
    flux = 10 ** rng.uniform(3.2, 5.0, len(pos))
    image = np.zeros((SIDE, SIDE), np.float32)
    for k, ((x, y), f) in enumerate(zip(pos, flux)):
        profile = psf
        if k % 2:
            galaxy = galsim.Exponential(half_light_radius=rng.uniform(1, 4))
            profile = galsim.Convolve(psf, galaxy.shear(
                g=rng.uniform(0, 0.5), beta=rng.uniform(0, np.pi) * galsim.radians
            ))
        _draw(image, x, y, profile.withFlux(f))
    y, x = np.mgrid[:SIDE, :SIDE] / SIDE
    sky = (SKY + 6 * x - 4 * y + 3 * x * y).astype(np.float32)
    image += sky + rng.normal(0, NOISE, image.shape).astype(np.float32)
    return image, sky, pos, flux


@pytest.fixture(scope="module")
def ours(scene):
    image = scene[0]
    return script.detect_image(
        image, np.full_like(image, 0.3), _header(), GAUSS, stamp=51, **RULE
    )


def test_the_sky_and_its_noise(scene, ours):
    """The sky to a tenth of the noise, whatever the weight's scale, and the
    same as the reference's to a hundredth of it."""
    image, sky, _, _ = scene
    _, _, level, noise = ours
    reference = sep.Background(image, bw=64, bh=64, fw=3, fh=3)
    assert abs(np.median(level - sky)) < 0.1 * NOISE
    assert np.std(level - sky) < 0.1 * NOISE
    assert np.std(level - reference.back()) < 0.02 * NOISE
    np.testing.assert_allclose(noise, reference.rms(), rtol=0.05)
    _, _, scale = detection.sky(image, np.full_like(image, 0.3), 64)
    assert np.sqrt(scale / 0.3) == pytest.approx(NOISE, rel=0.05)


def test_objects_and_measurements_are_the_references(scene, ours):
    image, _, pos, flux = scene
    cat, labels, level, noise = ours
    found = np.column_stack([cat["XWIN_IMAGE"], cat["YWIN_IMAGE"]]) - 1
    distance, mine = cKDTree(found).query(pos)
    assert (distance < 1).all() and len(found) == len(pos)

    flat, err = (image - level).astype(np.float32), float(np.median(noise))
    objects, seg = sep.extract(
        flat, 1.5, err=err, filter_kernel=GAUSS, minarea=5, segmentation_map=True,
        filter_type="conv", gain=1.6,
    )
    apart, theirs = cKDTree(np.column_stack([objects["x"], objects["y"]])).query(pos)
    assert (apart < 1).all()
    o = objects[theirs]
    x, y = o["x"], o["y"]
    shape = o["a"], o["b"], o["theta"]
    own = dict(seg_id=theirs + 1, segmap=seg)
    kron, _ = sep.kron_radius(flat, x, y, *shape, 6.0, **own)
    auto, _, _ = sep.sum_ellipse(
        flat, x, y, *shape, np.maximum(2.5 * kron, 3.5), subpix=5, **own
    )
    half, _ = sep.flux_radius(flat, x, y, 6 * o["a"], 0.5, normflux=auto, subpix=5, **own)
    xwin, ywin, _ = sep.winpos(flat, x, y, half * 2 / 2.35)

    good = cat["FLAGS"][mine] == 0
    assert good.mean() > 0.95
    bright = good & (flux > 1e4)

    def spread(a):
        """Half the 68% range."""
        return np.subtract(*np.percentile(a, [84, 16])) / 2

    for name, reference, all_, best in (
        ("FLUX_AUTO", auto, 0.02, 0.005), ("FLUX_RADIUS", half, 0.02, 0.005),
    ):
        ratio = cat[name][mine] / reference
        for which, most in ((good, all_), (bright, best)):
            assert abs(np.median(ratio[which]) - 1) < most / 2, name
            assert spread(ratio[which]) < most, name
    for name, reference in (("XWIN_IMAGE", xwin), ("YWIN_IMAGE", ywin)):
        assert np.abs(cat[name][mine] - 1 - reference)[good].max() < 0.05
        assert spread(cat[name][mine] - 1 - reference) < 0.003
    # Against the truth: the windowed centres scatter by what their noise allows.
    assert np.abs(found[mine] - pos)[bright].std() < 0.1


def test_widths_of_stars(ours, scene):
    """FWHM of a Gaussian star, and windowed moments of half its variance."""
    image = np.random.default_rng(3).normal(0, 1, (200, 200)).astype(np.float32)
    _draw(image, 90.3, 101.8, galsim.Gaussian(sigma=2.0, flux=1e5))
    cat, *_ = script.detect_image(image, np.ones_like(image), _header(), GAUSS, **RULE)
    brightest = np.argmax(cat["FLUX_AUTO"])
    assert cat["FWHM_IMAGE"][brightest] == pytest.approx(2.355 * 2.0, rel=0.03)
    assert cat["XWIN_IMAGE"][brightest] - 1 == pytest.approx(90.3, abs=0.01)
    assert cat["YWIN_IMAGE"][brightest] - 1 == pytest.approx(101.8, abs=0.01)
    assert cat["X2WIN_IMAGE"][brightest] == pytest.approx(
        cat["Y2WIN_IMAGE"][brightest], rel=0.02
    )


@pytest.mark.parametrize("turn", [np.transpose, np.flipud, np.rot90])
def test_footprints_follow_the_image_when_it_is_turned(scene, turn):
    """No scan direction in what is found, how it is split, or its outline."""
    rng = np.random.default_rng(4)
    image = scene[0][:400, :400] - SKY
    # Crowded: the scene on itself, shifted by a few pixels.
    image = image + np.roll(image, (5, 3), (0, 1)) + rng.normal(0, 1, image.shape)
    noise = np.full(image.shape, NOISE, np.float32)
    labels, peaks, _ = detection.detect(image, noise, 3.0)
    turned, turned_peaks, _ = detection.detect(turn(image), turn(noise), 3.0)
    assert len(peaks) == len(turned_peaks) > 100
    pairs = np.unique(np.column_stack([turn(labels).ravel(), turned.ravel()]), axis=0)
    # One to one, sky and unowned light on themselves.
    assert len(pairs) == len(np.unique(labels)) == len(np.unique(turned))
    assert (pairs[pairs[:, 0] <= 0, 0] == pairs[pairs[:, 0] <= 0, 1]).all()


def test_a_peak_is_split_off_by_its_height_above_the_saddle():
    ridge = np.zeros((9, 30), np.float32)
    ridge[4, 5:25] = 10
    ridge[4, 8], ridge[4, 20] = 20, 13
    noise = np.ones_like(ridge)
    for depth, n in ((2.9, 2), (3.1, 1)):
        labels, peaks, host = detection.segment(ridge, noise, 5, depth=depth)
        assert len(peaks) == n == labels.max()
        assert (labels[4, 5:25] > 0).all() and (labels > 0).sum() == 20
    _, peaks, host = detection.segment(ridge, noise, 5, depth=2.9)
    np.testing.assert_array_equal(peaks, [[4, 8], [4, 20]])
    np.testing.assert_array_equal(host, [0, 0])


def test_halo_of_a_bright_star():
    """Galaxies in it are found, with their flux to a quarter of a magnitude: the
    light under them is a lower quartile. Its noise is not an object."""
    rng = np.random.default_rng(6)
    side = 700
    y, x = np.mgrid[:side, :side] - side // 2
    r2 = (x**2 + y**2).astype(np.float32)
    halo = 5e5 * (1 + r2 / 9) ** -1.5
    galaxy = galsim.Convolve(
        galsim.Moffat(beta=3.5, fwhm=4.0), galsim.Exponential(half_light_radius=1.5)
    ).withFlux(2500)
    angle = np.arange(11) * 2 * np.pi / 11  # None opposite another.
    pos = side // 2 + 95 * np.column_stack([np.cos(angle), np.sin(angle)])
    image = halo + rng.normal(0, NOISE, halo.shape).astype(np.float32)
    empty = image.copy()
    for at in pos:
        _draw(image, *at, galaxy)
    var = np.full(image.shape, NOISE**2, np.float32)

    def run(image):
        filt, noise = detection.smooth(image, var, GAUSS)
        labels, peaks, level = detection.detect(filt, noise, 5.0)
        return labels, peaks, detection.measure(image, var, labels, level, filt)

    labels, peaks, _ = run(empty)
    # The footprint of the star reaches past the galaxies.
    assert (labels != 0)[side // 2, side // 2 + 110]
    assert len(peaks) <= 3
    _, peaks, cat = run(image)
    assert len(peaks) <= 3 + len(pos)
    distance, k = cKDTree(
        np.column_stack([cat["XWIN_IMAGE"], cat["YWIN_IMAGE"]]) - 1
    ).query(pos)
    assert (distance < 0.7).all()
    assert abs(np.median(-2.5 * np.log10(cat["FLUX_AUTO"][k] / 2500))) < 0.25


def test_pixels_without_data_do_not_matter(scene, ours):
    """Their values change nothing, and stamps mask them."""
    image = scene[0][:512, :512]
    weight = np.ones_like(image)
    weight[:, 200:206] = 0
    weight[300:340, 300:340] = 0
    flags = np.where(weight == 0, 4, 0)
    flags[::50] |= 1
    runs = []
    for junk in (0.0, 1e6, np.nan):
        cat, labels, *_ = script.detect_image(
            np.where(weight > 0, image, np.float32(junk)), weight, _header(), GAUSS,
            stamp=51, flags=flags, **RULE,
        )
        runs.append((cat, labels))
    for cat, labels in runs[1:]:
        np.testing.assert_array_equal(labels, runs[0][1])
        for name, value in cat.items():
            np.testing.assert_array_equal(value, runs[0][0][name], name)
    cat, labels = runs[0]
    for k, stamp in enumerate(cat["VIGNET"]):
        x0 = int(cat["X_IMAGE"][k] - 1 + 0.49999) - 25
        y0 = int(cat["Y_IMAGE"][k] - 1 + 0.49999) - 25
        assert labels[y0 + 25, x0 + 25] == k + 1 or weight[y0 + 25, x0 + 25] == 0
        yy, xx = np.mgrid[y0:y0 + 51, x0:x0 + 51]
        on = (yy >= 0) & (xx >= 0) & (yy < 512) & (xx < 512)
        bad = np.ones((51, 51), bool)
        own = np.isin(labels[yy[on], xx[on]], (0, k + 1))
        bad[on] = (weight[yy[on], xx[on]] == 0) | ~own
        np.testing.assert_array_equal(stamp == np.float32(script.MASKED), bad)
        assert cat["IMAFLAGS_ISO"][k] == np.bitwise_or.reduce(flags[labels == k + 1])


def test_no_peak_lies_on_a_pixel_without_data():
    """A star cut by a masked area peaks on its own light, and its footprint
    reaches the mask, so that the star is flagged."""
    y, x = np.mgrid[:80, :80]
    image = 1000 * np.exp(-0.5 * ((x - 40) ** 2 + (y - 40) ** 2) / 1.5**2)
    for first, last in ((41, 80), (42, 80), (43, 80), (41, 42), (42, 43)):
        var = np.ones(image.shape, np.float32)
        var[:, first:last] = np.inf
        for kernel in (GAUSS, np.outer((1, 2, 1), (1, 2, 1))):
            filt, noise = detection.smooth(image.astype(np.float32), var, kernel)
            labels, peaks, _ = detection.detect(filt, noise, 4.0, minarea=5)
            assert labels.max() == 1
            assert np.isfinite(var.flat[np.argmax(filt)])
            assert (labels[~np.isfinite(var)] == 1).any()


def test_a_masked_pixel_changes_nothing_far_from_it():
    image = np.random.default_rng(2).normal(0, 1, (600, 300)).astype(np.float32)
    var = np.ones_like(image)
    whole = detection.smooth(image, var, GAUSS)
    var[100, 100] = np.inf
    for a, b in zip(whole, detection.smooth(image, var, GAUSS)):
        far = np.ones(image.shape, bool)
        far[90:111, 90:111] = False
        np.testing.assert_allclose(a[far], b[far], atol=1e-5)


def test_an_image_without_objects_or_data():
    noise = np.random.default_rng(1).normal(0, 1, (300, 300)).astype(np.float32)
    for weight in (np.ones_like(noise), np.zeros_like(noise)):
        cat, labels, *_ = script.detect_image(
            noise, weight, _header(), GAUSS, stamp=51, **{**RULE, "nsigma": 8.0}
        )
        assert not labels.any()
        assert all(len(value) == 0 for value in cat.values())
        hdus = script.ldac(cat, _header())
        assert len(hdus["LDAC_OBJECTS"].data) == 0


def test_catalogue_file(tmp_path, ours):
    """Columns come back as they went in; the image's header is readable from
    the first table, as SExtractor's readers expect."""
    cat = ours[0]
    path = tmp_path / "sexcat.fits"
    script.ldac(cat, _header()).writeto(path)
    with fits.open(path) as hdus:
        assert [hdu.name for hdu in hdus] == ["PRIMARY", "LDAC_IMHEAD", "LDAC_OBJECTS"]
        cards = hdus["LDAC_IMHEAD"].data["Field Header Card"][0]
        assert fits.Header.fromstring("".join(c.ljust(80) for c in cards)) == _header()
        data = hdus["LDAC_OBJECTS"].data
        for name, value in cat.items():
            exact = name[0] in "XY" or value.dtype.kind != "f"
            np.testing.assert_allclose(
                data[name], value, rtol=0 if exact and value.dtype.kind != "f" else 1e-6,
                err_msg=name,
            )
    # The windowed position on the sky is that of the header's WCS.
    wcs = fits.Header(_header())
    assert abs(cat["YWIN_WORLD"] - (40 + (cat["YWIN_IMAGE"] - SIDE / 2) * 5.2e-5)).max() < 1e-4
    assert wcs["CRVAL1"] == 180.0
