"""The stars that are cut out of a Subaru visit's chips."""

import h5py
import hpgeom
import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS

from shapepipe.utilities import hsc_visit
from shapepipe.utilities.hsc_visit import _pixels_of, single_stars, visit_stars

SIGMA = 2.4
GAIN = 3.5
SKY_VARIANCE = 25.0
YEARS = 8.0  # from Gaia DR4's epoch to the visit
OWN = (300.4, 200.2)  # a star that Gaia lacks


def _gaussian(shape, x, y, sigma):
    yy, xx = np.mgrid[: shape[0], : shape[1]]
    return np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * sigma**2)) / (2 * np.pi * sigma**2)


@pytest.fixture(params=[("IMAGE", "MASK", "VARIANCE"), (None,) * 3], ids=["g", "z"])
def visit(tmp_path, request):
    """One chip with a fast star, a star with a faint neighbor, a saturated star, a
    star at the edge, and one that Gaia places five pixels from its image; and two
    sources that Gaia lacks, a star and a galaxy. The extensions of g's chips have
    names, those of z's have none."""
    names = request.param
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crpix, wcs.wcs.crval = [200.0, 250.0], [180.0, 40.0]
    wcs.wcs.cdelt = [-0.168 / 3600, 0.168 / 3600]
    shape = (500, 400)
    xy = np.array([[100.3, 120.8], [250.0, 120.0], [100.0, 320.0], [390.0, 250.0], [300.0, 400.0]])
    motion = np.array([[300.0, -200.0]] + [[20.0, 0.0]] * 4)  # mas/yr

    image = sum(3e5 * _gaussian(shape, x, y, SIGMA) for x, y in xy)
    image += 3e4 * _gaussian(shape, 250.0, 131.0, SIGMA)
    image += 2e5 * _gaussian(shape, *OWN, SIGMA) + 2e5 * _gaussian(shape, 320.0, 300.0, 1.2 * SIGMA)
    variance = SKY_VARIANCE + image / GAIN
    image += np.random.default_rng(3).normal(0.0, variance**0.5)
    mask = np.zeros(shape, np.int32)
    mask[318:322, 99:102] = 1 << 4
    head = fits.Header({"HIERARCH MP_SAT": 4, "HIERARCH MP_DETECTED": 5})

    # Subaru's model of the chip: a round Gaussian, in steps of half a pixel.
    model = _gaussian((81, 81), 40, 40, 2 * SIGMA).ravel()
    index = np.array([(7, 0, 1, 0), (7, 1, 2, 0)], dtype=[
        ("id", "i4"), ("cat.persistable", "i4"), ("cat.archive", "i4"), ("row0", "i4")])
    meta = np.array([(0.5,)], dtype=[("_pixstep", "f4")])
    basis = np.array([([81, 81, 1], 0, [200.0, 250.0], [400.0, 500.0], model)], dtype=[
        ("_size", "i4", 3), ("degree", "i4"), ("_context_first", "f8", 2),
        ("_context_second", "f8", 2), ("_comp", "f4", 81 * 81)])
    epoch = 2017.5 + YEARS
    fits.HDUList([
        fits.PrimaryHDU(header=fits.Header({"MJD": (epoch - 2000.0) * 365.25 + 51544.5,
                                            "AR_HDU": 5, "PSF_ID": 7})),
        fits.ImageHDU(image.astype(np.float32), wcs.to_header(), name=names[0]),
        fits.ImageHDU(mask, head, name=names[1]),
        fits.ImageHDU(variance.astype(np.float32), name=names[2]),
        *(fits.BinTableHDU(t) for t in (index, meta, basis)),
    ]).writeto(tmp_path / "CORR-0000042-016.fits")

    ra, dec = wcs.all_pix2world(xy + np.array([[0, 0]] * 4 + [[5, 0]]), 0).T
    ra = ra - motion[:, 0] * YEARS / 3.6e6 / np.cos(np.radians(dec))
    dec = dec - motion[:, 1] * YEARS / 3.6e6
    columns = dict(ra=ra, dec=dec, pmra=motion[:, 0], pmdec=motion[:, 1],
                   phot_g_mean_mag=np.full(5, 19.0), bp_rp=np.full(5, 1.2),
                   nss_flags=np.zeros(5, np.uint8), veto_cut_a=np.zeros(5, np.uint8),
                   sep2_arcsec=np.full(5, 30.0))
    pixel = hpgeom.angle_to_pixel(64, ra, dec, nest=True)
    order = np.argsort(pixel)
    with h5py.File(tmp_path / "gaia.h5", "w") as h:
        h.attrs["healpix_nside"] = 64
        h["footprint_pix6"] = np.unique(pixel)
        h["hpx6_offsets"] = np.searchsorted(pixel[order], np.arange(12 * 64**2 + 1))
        for name, values in columns.items():
            h[name] = values[order]
    return tmp_path, xy


def test_gaias_clean_star_is_cut_out(visit):
    """It is found where its motion took it, and measured in the chip's pixels. The one
    that Gaia misplaces is not Gaia's."""
    folder, xy = visit
    stars, header, n_chips = visit_stars(42, folder, folder / "gaia.h5", 1)
    stars = {k: v[stars["single"]] for k, v in stars.items()}
    assert n_chips == 1 and header["PSF_ID"] == "7"
    assert stars["ccd"].tolist() == [16]
    np.testing.assert_allclose(stars["pos"], xy[:1], atol=0.03)
    np.testing.assert_allclose(stars["expected"], xy[:1], atol=1e-3)
    np.testing.assert_allclose(
        stars["pos"] - stars["offset"], np.floor(xy[:1] + 0.5), atol=1e-9)
    np.testing.assert_allclose(stars["moments"][0], [0, 0, 2 * SIGMA**2], atol=0.1)
    np.testing.assert_allclose(stars["subaru_psf"][0], [0, 0, 2 * SIGMA**2], atol=1e-3)
    np.testing.assert_allclose(stars["gain"], GAIN, rtol=0.05)
    np.testing.assert_allclose(stars["sky_std"], SKY_VARIANCE**0.5, rtol=0.02)
    np.testing.assert_allclose(
        stars["axes_on_sky"][0], [[-0.168, 0], [0, 0.168]], atol=1e-4)


def test_the_visits_own_star_is_cut_out_and_its_galaxy_is_not(visit):
    folder, _ = visit
    stars, *_ = visit_stars(42, folder, folder / "gaia.h5", 1)
    assert stars["single"].tolist() == [True, False, False]
    np.testing.assert_allclose(stars["pos"][1:], [OWN, [300.0, 400.0]], atol=0.03)
    np.testing.assert_allclose(stars["moments"][1:], [[0, 0, 2 * SIGMA**2]] * 2, atol=0.15)
    np.testing.assert_allclose(stars["ra"], 180.0, atol=0.02)
    assert np.isnan(stars["mag"][1:]).all() and stars["mag"][0] == 19.0


def test_what_the_fit_is_given(monkeypatch):
    """A star of 4e6 electrons has magnitude 18 for tael. Gaia's faint stars count as the
    visit's own, whose faintest stay out, and a chip gives its best stars only."""
    given = {}
    monkeypatch.setattr("tael.data.build_camera_exposure", lambda v, **k: given.update(k))
    monkeypatch.setattr("tael.jax_nonaffine_star_fields", lambda exposure, config: config)
    vignet = np.zeros((5, 51, 51))
    vignet[:, 25, 25] = np.array([4e6, 4e4, 4e4, 4e4, 4e5]) / GAIN
    stars = {"vignet": vignet, "good": vignet >= 0, "gain": np.full(5, GAIN),
             "snr": np.array([900.0, 25.0, 25.0, 35.0, 300.0]), "ccd": np.array([7, 7, 7, 8, 8]),
             "single": np.array([True, True, False, False, True]),
             "bp_rp": np.array([1.0, 2.2, np.nan, 1.5, 2.5]),
             **{k: np.arange(5) for k in ("pos", "offset", "sky_std", "ra", "dec", "mag")}}
    config = hsc_visit.fit(42, "g", stars)
    assert (config.mag_min, config.mag_max, config.added_snr_min) == (17.5, 26.0, 20.0)
    assert config.chromatic.mode == "phys_prior"
    assert config.chromatic.phys.c_dcr_size == 0.0 and config.chromatic.phys.c_dcr_ellip == 0.0
    assert given["ra"].tolist() == [0, 1, 3, 4]
    assert given["single"].tolist() == [True, False, False, True]
    assert given["chrom_valid"].tolist() == [True, True, False, True]
    assert np.all(given["v_dcr_45"] == 0.0)
    assert given["b_ln"][0] > given["b_ln"][1] > given["b_ln"][3]
    np.testing.assert_allclose(given["mag"], [18.0, 23.0, 23.0, 20.5], atol=1e-6)

    monkeypatch.setattr(hsc_visit, "MAX_PER_CHIP", 1)
    hsc_visit.fit(42, "g", stars)
    assert given["ra"].tolist() == [0, 4]

    del stars["single"]
    monkeypatch.setattr(hsc_visit, "MAX_PER_CHIP", 9)
    hsc_visit.fit(42, "g", stars)
    assert given["ra"].tolist() == [0, 1, 2, 3, 4]


def test_gaias_doubtful_sources_are_left_out(visit):
    folder, _ = visit
    with h5py.File(folder / "gaia.h5", "r+") as h:
        h["veto_cut_a"][0] = 1
        h["nss_flags"][1] = 32
        h["sep2_arcsec"][2] = 3.0
        h["pmra"][3] = 1.0
    assert len(single_stars(folder / "gaia.h5", np.array([180.0]), np.array([40.0]), 2020.0)["ra"]) == 1


def test_pixels_of_handles_noconvergence_without_crashing():
    """A diverging or slow-converging off-chip star gets NaN instead of killing the visit."""
    from astropy.wcs import NoConvergence

    class _PartialFailWcs:
        def wcs_world2pix(self, ra, dec, origin):
            # Star 0 on chip, star 1 near edge (diverges), star 2 slow_conv, star 3 far off chip
            return np.array([100.0, 200.0, 250.0, 5000.0]), np.array([150.0, 250.0, 300.0, 5000.0])

        def all_world2pix(self, ra, dec, origin):
            best = np.array([[100.5, 150.5], [-1e6, -1e6], [250.2, 300.2]])
            raise NoConvergence(
                "failed",
                best_solution=best,
                divergent=np.array([1]),
                slow_conv=np.array([2]),
            )

    ra = np.array([180.0, 180.1, 180.2, 185.0])
    dec = np.array([40.0, 40.1, 40.2, 45.0])
    xy = _pixels_of(_PartialFailWcs(), ra, dec, (500, 400))
    assert xy.shape == (4, 2)
    np.testing.assert_allclose(xy[0], [100.5, 150.5])
    assert np.isnan(xy[1]).all()
    assert np.isnan(xy[2]).all()
    assert np.isnan(xy[3]).all()

    # Single-star near array triggering NoConvergence
    class _SingleFailWcs:
        def wcs_world2pix(self, ra, dec, origin):
            return np.array([50.0]), np.array([50.0])

        def all_world2pix(self, ra, dec, origin):
            raise NoConvergence(
                "failed",
                best_solution=np.array([[1e6, 1e6]]),
                divergent=np.array([0]),
                slow_conv=None,
            )

    xy1 = _pixels_of(_SingleFailWcs(), np.array([180.0]), np.array([40.0]), (500, 400))
    assert xy1.shape == (1, 2) and np.isnan(xy1).all()


def test_a_visit_is_fitted_again_from_its_stars(visit, monkeypatch):
    """--stars gives the fit the same stars, band and visit that the chips gave it."""
    folder, _ = visit
    fitted = []
    monkeypatch.setattr(hsc_visit, "fit", lambda v, b, s: fitted.append((v, b, s)) or {})
    monkeypatch.setattr("tael.visit_file.write_visit_psf", lambda path, v, b, chips, **about: None)
    hsc_visit.main(["--band", "g", "--visit", "42", "--chips-dir", str(folder),
                    "--gaia", str(folder / "gaia.h5"), "--out-stars", str(folder / "42_stars.npz"),
                    "--out-psf", str(folder / "42.npz")])
    hsc_visit.main(["--stars", str(folder / "42_stars.npz"), "--out-psf", str(folder / "42.npz")])
    (v1, b1, s1), (v2, b2, s2) = fitted
    assert (v2, b2) == (v1, b1) == (42, "g")
    assert sorted(s2) == sorted(s1)
    for k in s1:
        np.testing.assert_array_equal(s2[k], s1[k])


def test_empty_variance_extension_cuts_the_same_stars(visit):
    """A chip with an empty third extension reconstructs its variance from local sky noise
    and the chip gain table, keeping the star list and moments intact."""
    folder, xy = visit
    chip_path = folder / "CORR-0000042-016.fits"
    stars_full, *_ = visit_stars(42, folder, folder / "gaia.h5", 1)

    with fits.open(chip_path) as hdul:
        hdul[0].header["FILTER"] = "HSC-g"
        hdul[3] = fits.ImageHDU(data=None, name=hdul[3].name or None)
        hdul.writeto(chip_path, overwrite=True)

    stars_novar, header, n_chips = visit_stars(42, folder, folder / "gaia.h5", 1)
    assert n_chips == 1 and header["PSF_ID"] == "7"
    assert stars_novar["single"].tolist() == stars_full["single"].tolist()
    np.testing.assert_allclose(stars_novar["pos"], stars_full["pos"], atol=1e-9)
    np.testing.assert_allclose(stars_novar["moments"], stars_full["moments"], atol=1e-9)
    np.testing.assert_allclose(stars_novar["gain"], hsc_visit.CHIP_GAIN["g"][16], rtol=1e-9)
    np.testing.assert_allclose(
        stars_novar["sky_std"],
        (hsc_visit.SKY_VAR_SCALE * SKY_VARIANCE) ** 0.5,
        rtol=0.1,
    )


def test_damaged_byte_in_gzip_compressed_chip_stops_reading(tmp_path):
    """Every row of a GZIP_2 Subaru chip carries its own CRC32, so a damaged byte
    raises an error instead of returning silently corrupted pixels."""
    rng = np.random.default_rng(7)
    img = rng.normal(0.0, 5.0, (64, 128)).astype(np.float32)
    path = tmp_path / "CORR-0000042-016.fits"
    fits.HDUList([
        fits.PrimaryHDU(),
        fits.CompImageHDU(img, compression_type="GZIP_2", tile_shape=(1, 128), name="IMAGE"),
    ]).writeto(path)
    with fits.open(path) as hdul:
        fi = hdul[1].fileinfo()
        # Corrupt a byte in the compressed heap (after the 64 * 8 byte pointer table).
        target = fi["datLoc"] + 64 * 8 + (fi["datSpan"] - 64 * 8) // 2
    raw = bytearray(path.read_bytes())
    raw[target] ^= 0xFF
    path.write_bytes(raw)
    with pytest.raises(Exception):
        with fits.open(path) as hdul:
            _ = hdul[1].data


def test_fit_disables_per_ccd_golden_fallback(monkeypatch):
    """Whole-camera two-pass vetting stays on even for chips with fewer than 5 bright Gaia stars."""
    seen = {}
    monkeypatch.setattr("tael.data.build_camera_exposure", lambda *a, **kw: "EXP")
    monkeypatch.setattr(
        "tael.jax_nonaffine_star_fields",
        lambda exp, cfg: seen.update(cfg=cfg) or {},
    )
    n = 4
    stars = {
        "ccd": np.zeros(n, dtype=int),
        "vignet": np.ones((n, 51, 51), dtype=np.float32),
        "good": np.ones((n, 51, 51), dtype=bool),
        "pos": np.full((n, 2), 100.0),
        "offset": np.zeros((n, 2)),
        "sky_std": np.ones(n),
        "gain": np.full(n, 3.5),
        "snr": np.full(n, 100.0),
        "ra": np.full(n, 180.0),
        "dec": np.full(n, 40.0),
        "single": np.ones(n, dtype=bool),
    }
    hsc_visit.fit(42, "g", stars)
    assert seen["cfg"].min_golden_per_ccd == 0
