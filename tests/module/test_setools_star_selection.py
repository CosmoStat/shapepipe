"""The committed PSF star selection, run through SETools."""

from pathlib import Path

import numpy as np

from shapepipe.modules.setools_package.setools import SETools

CONFIG = (
    Path(__file__).resolve().parents[2]
    / "workflow/config/cfis/star_selection.setools"
)


class _NullLogger:
    def info(self, *_args, **_kwargs):
        pass


def test_star_selection_keeps_stars_beside_more_numerous_galaxies(tmp_path):
    """0.75" stars are selected; more numerous 2" galaxies are not.

    The locus is the lowest distinct size peak, so the galaxies' taller peak
    does not take it, and the STAT block reports the locus size used.
    """
    rng = np.random.default_rng(1)
    n_star, n_gal = 30, 40
    fwhm_arcsec = np.r_[np.full(n_star, 0.75), np.full(n_gal, 2.0)]
    pixel_scale = rng.uniform(0.185, 0.188, fwhm_arcsec.size)
    fwhm_image = fwhm_arcsec / pixel_scale * rng.normal(1, 0.01, fwhm_arcsec.size)
    # Windowed size T = 2 sigma^2 of a Gaussian with that FWHM.
    size = 2 * (fwhm_image / (2 * np.sqrt(2 * np.log(2)))) ** 2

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
            ("X_IMAGE", "f8"),
            ("Y_IMAGE", "f8"),
        ],
    )
    catalogue["FWHM_IMAGE"] = fwhm_image
    catalogue["FWHM_WORLD"] = fwhm_image * pixel_scale / 3600.0
    catalogue["X2WIN_IMAGE"] = catalogue["Y2WIN_IMAGE"] = size / 2
    catalogue["MAG_AUTO"] = rng.uniform(19.0, 20.5, fwhm_image.size)
    catalogue["SNR_WIN"] = 10 ** (-0.4 * (catalogue["MAG_AUTO"] - 24.5))
    catalogue["X_IMAGE"] = rng.uniform(0, 2048, fwhm_image.size)
    catalogue["Y_IMAGE"] = rng.uniform(0, 4612, fwhm_image.size)

    tools = SETools(catalogue, str(tmp_path), "-test", str(CONFIG), cat_file=False)
    try:
        tools.process(_NullLogger())
    finally:
        tools._config_file.close()

    np.testing.assert_array_equal(
        tools.mask["star_selection"], np.arange(fwhm_image.size) < n_star
    )
    stats = dict(
        line.split(" = ")
        for line in (tmp_path / "stat/star_stat.txt").read_text().splitlines()
        if " = " in line
    )
    assert int(stats["Nb stars"]) == n_star
    locus = float(stats["Locus windowed size at mag 19 (pix^2)"])
    assert abs(locus / np.median(size[:n_star]) - 1) < 0.05
