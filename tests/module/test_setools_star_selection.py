"""The committed PSF star selection, run through SETools."""

from pathlib import Path

import numpy as np
import pytest

from shapepipe.modules.setools_package.setools import SETools

CONFIG_DIR = Path(__file__).resolve().parents[2] / "workflow/config/cfis"
CONFIG = CONFIG_DIR / "star_selection.setools"
HSM_GAIA = CONFIG_DIR / "star_selection_hsm_gaia.setools"


@pytest.fixture(params=[CONFIG, HSM_GAIA], ids=lambda p: p.stem)
def selection(request):
    """Each committed PSF star selection keeps the stars on the locus."""
    return request.param


class _NullLogger:
    def info(self, *_args, **_kwargs):
        pass


def _catalogue(fwhm_arcsec, rng):
    """SExtractor-like catalogue of Gaussian sources with these FWHMs."""
    pixel_scale = rng.uniform(0.185, 0.188, fwhm_arcsec.size)
    fwhm_image = fwhm_arcsec / pixel_scale * rng.normal(1, 0.01, fwhm_arcsec.size)
    # Windowed size T = 2 sigma^2 of a Gaussian with that FWHM.
    sigma = fwhm_image / (2 * np.sqrt(2 * np.log(2)))
    size = 2 * sigma ** 2
    vsize = 31
    grid = np.arange(vsize, dtype=float) - vsize // 2
    rr2 = grid[:, None] ** 2 + grid[None, :] ** 2
    vignets = (
        1e4 * np.exp(-0.5 * rr2[None, :, :] / (sigma[:, None, None] ** 2))
        + rng.normal(0.0, 1.0, (fwhm_image.size, vsize, vsize))
    )

    catalogue = np.zeros(
        fwhm_image.size,
        dtype=[
            ("FWHM_IMAGE", "f8"),
            ("FWHM_WORLD", "f8"),
            ("X2WIN_IMAGE", "f8"),
            ("Y2WIN_IMAGE", "f8"),
            ("MAG_AUTO", "f8"),
            ("SNR_WIN", "f8"),
            ("FLAGS", "i4"),
            ("IMAFLAGS_ISO", "i4"),
            ("MASK_EXT", "i4"),
            ("X_IMAGE", "f8"),
            ("Y_IMAGE", "f8"),
            ("XWIN_WORLD", "f8"),
            ("YWIN_WORLD", "f8"),
            ("VIGNET", "f8", (vsize, vsize)),
        ],
    )
    catalogue["FWHM_IMAGE"] = fwhm_image
    catalogue["FWHM_WORLD"] = fwhm_image * pixel_scale / 3600.0
    catalogue["X2WIN_IMAGE"] = catalogue["Y2WIN_IMAGE"] = size / 2
    catalogue["MAG_AUTO"] = rng.uniform(19.0, 20.5, fwhm_image.size)
    catalogue["SNR_WIN"] = 10 ** (-0.4 * (catalogue["MAG_AUTO"] - 24.5))
    catalogue["X_IMAGE"] = rng.uniform(0, 2048, fwhm_image.size)
    catalogue["Y_IMAGE"] = rng.uniform(0, 4612, fwhm_image.size)
    catalogue["XWIN_WORLD"] = 150.0 + catalogue["X_IMAGE"] * 0.187 / 3600.0
    catalogue["YWIN_WORLD"] = 30.0 + catalogue["Y_IMAGE"] * 0.187 / 3600.0
    catalogue["VIGNET"] = vignets
    return catalogue, size


def _run(catalogue, tmp_path, monkeypatch, gaia_ra=(), gaia_dec=(), config=CONFIG):
    cat_file = tmp_path / "gaia_binaries.npz"
    np.savez(
        cat_file,
        ra=np.asarray(gaia_ra, dtype=np.float64),
        dec=np.asarray(gaia_dec, dtype=np.float64),
    )
    monkeypatch.setenv("SP_GAIA_BINARY_CAT", str(cat_file))
    tools = SETools(catalogue, str(tmp_path), "-test", str(config), cat_file=False)
    try:
        tools.process(_NullLogger())
    finally:
        tools._config_file.close()
    return tools.mask["star_selection"]


def test_star_selection_keeps_stars_beside_more_numerous_galaxies(tmp_path, monkeypatch, selection):
    """0.75" stars are selected; more numerous 2" galaxies are not.

    The locus is the lowest distinct size peak, so the galaxies' taller peak
    does not take it, and the STAT block reports the locus size used.
    """
    n_star, n_gal = 30, 40
    catalogue, size = _catalogue(
        np.r_[np.full(n_star, 0.75), np.full(n_gal, 2.0)],
        np.random.default_rng(1),
    )

    selected = _run(catalogue, tmp_path, monkeypatch, config=selection)

    np.testing.assert_array_equal(selected, np.arange(catalogue.size) < n_star)
    stats = dict(
        line.split(" = ")
        for line in (tmp_path / "stat/star_stat.txt").read_text().splitlines()
        if " = " in line
    )
    assert int(stats["Nb stars"]) == n_star
    locus = float(stats["Locus windowed size at mag 19 (pix^2)"])
    assert abs(locus / np.median(size[:n_star]) - 1) < 0.05


def _crowded_ccd(ext_fwhm, mask_ext):
    """30 stars at 0.75" and 60 compact extended sources at ``ext_fwhm``.

    The extended sources outnumber the stars, as M33's HII regions and
    clusters do on its CCDs; ``mask_ext`` is their MASK_EXT value.
    """
    n_star, n_ext = 30, 60
    catalogue, _ = _catalogue(
        np.r_[np.full(n_star, 0.75), np.full(n_ext, ext_fwhm)],
        np.random.default_rng(2),
    )
    catalogue["MASK_EXT"][n_star:] = mask_ext
    return catalogue, np.arange(catalogue.size) < n_star


def test_distinct_extended_sources_do_not_take_the_locus(tmp_path, monkeypatch, selection):
    """Extended sources forming their own larger peak stay out, unmasked."""
    catalogue, is_star = _crowded_ccd(ext_fwhm=1.05, mask_ext=0)
    np.testing.assert_array_equal(_run(catalogue, tmp_path, monkeypatch, config=selection), is_star)


def test_extended_sources_on_the_locus_pass_without_the_manual_mask(tmp_path, monkeypatch, selection):
    """Extended sources barely larger than the stars sit inside the band."""
    catalogue, is_star = _crowded_ccd(ext_fwhm=0.77, mask_ext=0)
    assert _run(catalogue, tmp_path, monkeypatch, config=selection).all()


def test_manual_mask_removes_extended_sources_from_the_sample(tmp_path, monkeypatch, selection):
    """MASK_EXT != 0 keeps them out of the PSF star sample."""
    catalogue, is_star = _crowded_ccd(ext_fwhm=0.77, mask_ext=1)
    np.testing.assert_array_equal(_run(catalogue, tmp_path, monkeypatch, config=selection), is_star)


def test_masked_sources_do_not_place_the_locus(tmp_path, monkeypatch, selection):
    """Masked sources smaller than the stars would be the lowest distinct peak;
    the veto leaves the locus on the stars."""
    catalogue, is_star = _crowded_ccd(ext_fwhm=0.62, mask_ext=1)
    np.testing.assert_array_equal(_run(catalogue, tmp_path, monkeypatch, config=selection), is_star)


@pytest.mark.parametrize("empty_file", [False, True])
def test_no_gaia_binary_vetoes_no_star(tmp_path, monkeypatch, empty_file):
    """`none`, which the workflow exports for a data run that names no catalogue,
    and a simulation's catalogue without entries."""
    from shapepipe.pipeline.str_handler import gaia_binary

    path = tmp_path / "binaries.npz"
    np.savez(path, ra=np.zeros(0), dec=np.zeros(0))
    monkeypatch.setenv("SP_GAIA_BINARY_CAT", str(path) if empty_file else "none")
    np.testing.assert_array_equal(gaia_binary(np.zeros(3), np.zeros(3)), [0, 0, 0])


def test_gaia_binary_veto_removes_locus_star(tmp_path, monkeypatch):
    """A star on the locus within 1 arcsec of a Gaia binary is rejected."""
    catalogue, _ = _catalogue(np.full(20, 0.75), np.random.default_rng(3))
    selected = _run(
        catalogue,
        tmp_path,
        monkeypatch,
        gaia_ra=[catalogue["XWIN_WORLD"][0]],
        gaia_dec=[catalogue["YWIN_WORLD"][0]],
        config=HSM_GAIA,
    )
    expected = np.ones(20, dtype=bool)
    expected[0] = False
    np.testing.assert_array_equal(selected, expected)
