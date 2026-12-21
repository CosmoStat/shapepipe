"""UNIT TESTS FOR MODULE PACKAGE: MORPHOLOGY.

Model selection, sky angles and the catalogue join run without JAX; the fits
are tested against GalSim renderings, which share no code with the fitter.
"""

import re
from pathlib import Path

import h5py
import numpy as np
import numpy.testing as npt
import pytest
from astropy.wcs import WCS
from joblib import Parallel, delayed

from shapepipe.modules.make_cat_package import make_cat
from shapepipe.modules.morphology_package import morphology
from shapepipe.modules.morphology_package.constants import (
    FLAG_NOT_FITTED,
    MODELS,
    SCHEMA,
)

CONFIG = Path(__file__).parents[2] / "workflow" / "config"
PIX = 0.1857


def _classify(chi2, null=1e4):
    chi2 = np.atleast_2d(chi2)
    kind = morphology.classify(
        chi2, np.full(len(chi2), null), np.full(len(chi2), 1000), sys_frac=0.0
    )
    return [MODELS[k] for k in kind]


def test_classify_takes_the_simplest_sufficient_model():
    """Each step up in complexity must beat ln(npix) = 6.9 per parameter."""
    #        PSF   REX   EXP   DEV   SER
    rows = [
        [1000, 1000, 1000, 1000, 1000],
        [1000, 994, 990, 990, 985],  # 6 for 1, 10 for 3, 15 for 4
        [1100, 1000, 1000, 1000, 1000],
        [1100, 1000, 950, 960, 949],
        [1100, 1000, 960, 950, 949],
        [1100, 1000, 960, 950, 940],
        [1050, 1049, 1000, 1010, 1000],  # extended by its shape alone
    ]
    assert _classify(rows) == ["PSF", "PSF", "REX", "EXP", "DEV", "SER", "EXP"]


def test_classify_floor_scales_with_detection():
    """A fractional chi2 floor keeps a bright star with a PSF error a star."""
    chi2 = [[1400.0, 1000, 1000, 1000, 1000]]
    args = (chi2, np.array([1e5 + 1400]), np.array([1000]))
    assert MODELS[morphology.classify(*args, sys_frac=0.005)[0]] == "PSF"
    assert MODELS[morphology.classify(*args, sys_frac=0.001)[0]] == "REX"


def test_position_angle_is_east_of_north():
    """On a standard tile (RA decreasing with x), +y is North and -x East."""
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = "RA---TAN", "DEC--TAN"
    wcs.wcs.cd = np.diag([-PIX, PIX]) / 3600
    wcs.wcs.crval, wcs.wcs.crpix = (150.0, 60.0), (500.0, 500.0)
    # Elongated along y, x, and the +x+y diagonal (towards North-West).
    g1, g2 = np.array([-0.3, 0.3, 0.0]), np.array([0.0, 0.0, 0.3])
    pa = morphology.sky_position_angle(
        wcs, np.full(3, 499.0), np.full(3, 499.0), g1, g2
    )
    npt.assert_allclose((pa - [0.0, 90.0, 135.0] + 90) % 180 - 90, 0, atol=0.1)


def _columns(number):
    raw = {"fitted": np.zeros(len(number), dtype=bool)}
    zeros = np.zeros(len(number))
    return morphology.build_columns(
        raw, 10**12 + number, number, None, zeros, zeros, 1.0
    )


def test_unfitted_objects_are_flagged_rows():
    """An object without a fit keeps its row, flagged and NaN."""
    cols = _columns(np.arange(1, 4))
    assert list(cols) == list(SCHEMA)
    npt.assert_array_equal(cols["MORPH_FLAGS"], FLAG_NOT_FITTED)
    assert np.isnan(cols["SERSIC_N"]).all()


def test_make_cat_join_leaves_every_other_column_alone(tmp_path):
    """The join appends columns; existing ones stay byte-identical."""
    number = np.array([3, 5, 9])
    path = tmp_path / "morphology-100-200.hdf5"
    written = _columns(number)
    morphology.write_catalogue(path, written, {"tile": "100.200"})
    npt.assert_array_equal(
        morphology.read_catalogue(path)["NUMBER"], number
    )

    rng = np.random.default_rng(0)
    before = {"NUMBER": number, "NGMIX_G1_NOSHEAR": rng.normal(size=3),
              "FLUX_RADIUS": rng.normal(size=3)}
    cat = {k: v.copy() for k, v in before.items()}
    make_cat.save_morphology_data(cat, path)
    for name, values in before.items():
        assert cat[name].tobytes() == values.tobytes()
    assert list(cat) == list(before) + [
        n for n in SCHEMA if n not in ("OBJECT_ID", "NUMBER")
    ]
    out = tmp_path / "final_cat.hdf5"
    make_cat.write_final_cat(out, cat)
    with h5py.File(out) as f:
        assert f["MORPH_TYPE"].dtype == np.dtype("S3")


def test_make_cat_join_refuses_wrong_rows_and_clashes(tmp_path):
    """Reordered detections or an existing column name stop the join."""
    path = tmp_path / "morphology-100-200.hdf5"
    morphology.write_catalogue(path, _columns(np.array([1, 2, 3])), {})
    with pytest.raises(ValueError, match="detections"):
        make_cat.save_morphology_data({"NUMBER": np.array([1, 3, 2])}, path)
    cat = {"NUMBER": np.array([1, 2, 3]), "SERSIC_N": np.zeros(3)}
    with pytest.raises(ValueError, match="SERSIC_N"):
        make_cat.save_morphology_data(cat, path)
    npt.assert_array_equal(cat["SERSIC_N"], 0)


@pytest.mark.parametrize("survey", ["cfis", "cfis_image_sims"])
def test_merge_columns_match_the_schema(survey):
    """The merge fails every tile on a name the module does not write."""
    lines = (CONFIG / survey / "final_cat_morphology.param").read_text()
    names = [n for n in lines.splitlines() if n and not n.startswith("#")]
    assert names == [n for n in SCHEMA if n not in ("OBJECT_ID", "NUMBER")]


@pytest.fixture(scope="module")
def scene():
    """High-S/N GalSim objects, one per 96 px cell: names and fit inputs."""
    pytest.importorskip("jax")
    galsim = pytest.importorskip("galsim")
    psf = galsim.Moffat(beta=3.5, fwhm=0.65)
    cell, sigma, snr = 96, 3.0, 300.0
    disc = galsim.Exponential(half_light_radius=0.8)
    bulge = galsim.DeVaucouleurs(half_light_radius=0.8)
    objects = {
        "star": None,
        "n1": galsim.Sersic(1.0, half_light_radius=0.8),
        "n2.5": galsim.Sersic(2.5, half_light_radius=0.8),
        "n4": galsim.Sersic(4.0, half_light_radius=0.8),
        "half": 0.5 * disc + 0.5 * bulge,
    }
    shape = (cell, cell * len(objects))
    img = np.random.default_rng(1).normal(0, sigma, shape)
    flux, radius = [], []
    for i, prof in enumerate(objects.values()):
        obj = psf if prof is None else galsim.Convolve(
            prof.shear(q=0.6, beta=30 * galsim.degrees), psf)
        stamp = obj.drawImage(nx=cell, ny=cell, scale=PIX, dtype=float)
        flux.append(snr * sigma / np.sqrt((stamp.array**2).sum()))
        # Pixels sorted by radius: the radius holding half the total flux.
        yy, xx = np.mgrid[0:cell, 0:cell] - (cell - 1) / 2
        r = np.hypot(xx, yy).ravel()
        order = np.argsort(r)
        curve = np.cumsum(stamp.array.ravel()[order])
        radius.append(np.interp(0.5, curve, r[order]))
        img[:, i * cell:(i + 1) * cell] += flux[-1] * stamp.array
    n = len(objects)
    x = (np.arange(n) + 0.5) * cell - 0.5
    y = np.full(n, (cell - 1) / 2)
    stamp = psf.drawImage(nx=41, ny=41, scale=PIX, dtype=float).array
    return list(objects), (
        img.astype(np.float32),
        np.full(img.shape, sigma**-2, dtype=np.float32),
        stamp[None].astype(np.float32), np.zeros(n, dtype=int), x, y,
        30 - 2.5 * np.log10(flux), np.array(radius),
        morphology.half_light_radius(stamp),
    )


@pytest.fixture(scope="module")
def raw(scene):
    """Fits of the scene in this process."""
    return morphology.fit_arrays(*scene[1])


@pytest.fixture(scope="module")
def fitted(scene, raw):
    """Names, output columns and true half-light radii of the scene."""
    names, (*_, x, y, _, radius, _) = scene
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = "RA---TAN", "DEC--TAN"
    wcs.wcs.cd = np.diag([-PIX, PIX]) / 3600
    wcs.wcs.crval, wcs.wcs.crpix = (150.0, 40.0), (240.0, 48.0)
    number = np.arange(1, len(names) + 1)
    cols = morphology.build_columns(raw, number, number, wcs, x, y, 1.0)
    return names, cols, radius


def test_fit_workers_start_inside_a_shapepipe_job(scene, raw):
    """A joblib (loky) worker, where modules run, can start the fit's own."""
    job = delayed(morphology.fit_arrays)(*scene[1], n_workers=2)
    nested = Parallel(n_jobs=2, backend="loky")([job])[0]
    assert nested["fitted"].all()
    npt.assert_allclose(nested["chi2"], raw["chi2"], rtol=1e-3)


def test_fit_recovers_galsim_profiles(fitted):
    """Class, index, bulge fraction, size, axis ratio and angle at S/N 300."""
    names, cols, _ = fitted
    row = {n: {k: v[i] for k, v in cols.items()} for i, n in enumerate(names)}
    assert row["star"]["MORPH_TYPE"] == b"PSF"
    assert row["n1"]["MORPH_TYPE"] == b"EXP"
    assert row["n4"]["MORPH_TYPE"] in (b"DEV", b"SER")
    npt.assert_allclose(row["n1"]["SERSIC_N"], 1.0, atol=0.1)
    npt.assert_allclose(row["n2.5"]["SERSIC_N"], 2.5, atol=0.4)
    npt.assert_allclose(row["n4"]["SERSIC_N"], 4.0, atol=0.9)
    npt.assert_allclose(row["half"]["FRACDEV"], 0.5, atol=0.12)
    assert row["n1"]["FRACDEV"] < 0.1 and row["n4"]["FRACDEV"] > 0.8
    assert row["n1"]["MORPH_DELTA_CHI2_DEV_EXP"] > 0
    assert row["n4"]["MORPH_DELTA_CHI2_DEV_EXP"] < 0
    for name in ("n1", "n2.5"):
        npt.assert_allclose(row[name]["MORPH_BA"], 0.6, atol=0.05)
        # 30 degrees from +x towards +y is 120 degrees East of North.
        npt.assert_allclose(row[name]["MORPH_PA"], 120.0, atol=4.0)
        npt.assert_allclose(
            row[name]["MORPH_RE_ARCSEC"], 0.8 / np.sqrt(0.6), rtol=0.08
        )


def test_growth_curve_quantities(fitted):
    """Radii match the noiseless image; spread and concentration order."""
    names, cols, radius = fitted
    npt.assert_allclose(cols["FLUX_RADIUS_50"], radius, rtol=0.05)
    assert abs(cols["MORPH_SPREAD_MODEL"][0]) < 0.001
    assert (cols["MORPH_SPREAD_MODEL"][1:] > 0.005).all()
    i, j = names.index("n1"), names.index("n4")
    assert cols["CONC_82"][j] > cols["CONC_82"][i]


@pytest.mark.parametrize("config", ["cfis", "cfis_image_sims"])
def test_workflow_config_reads_the_detection_stage_s_catalogue(config):
    """Files match by prefix: tile_detect's suffix is the first pattern."""
    root = CONFIG / config
    suffix = re.search(r"^SUFFIX = (\w+)$",
                       (root / "config_tile_Sx.ini").read_text(), re.M)[1]
    pattern = re.search(r"^FILE_PATTERN = (\w+),",
                        (root / "config_tile_Mo.ini").read_text(), re.M)[1]
    assert pattern == suffix
