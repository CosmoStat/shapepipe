"""The MCCD model is evaluated at the galaxies' SExtractor positions."""

from types import SimpleNamespace

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS

script = pytest.importorskip(
    "shapepipe.modules.mccd_package.mccd_interpolation_script"
)


def test_multi_epoch_positions_are_one_indexed(tmp_path, monkeypatch):
    """MCCD is fitted at XWIN_IMAGE, whose first pixel is centred on 1; a
    galaxy's sky position reaches it in the same convention."""
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crval = [200.0, 50.0]
    wcs.wcs.crpix = [1000.0, 2000.0]
    wcs.wcs.cdelt = [-5e-5, 5e-5]
    xwin = np.array([[1.0, 1.0], [2048.0, 4612.0], [700.3, 3100.8]])
    ra, dec = wcs.all_pix2world(*xwin.T, 1)
    n = len(xwin)

    cat = tmp_path / "sexcat.fits"
    fits.HDUList([
        fits.PrimaryHDU(),
        fits.BinTableHDU(name="LDAC_IMHEAD"),
        fits.BinTableHDU.from_columns([
            fits.Column("NUMBER", "J", array=np.arange(1, n + 1)),
            fits.Column("XWIN_WORLD", "D", array=ra),
            fits.Column("YWIN_WORLD", "D", array=dec),
            fits.Column("N_EPOCH", "J", array=np.ones(n)),
        ], name="LDAC_OBJECTS"),
        fits.BinTableHDU.from_columns([
            fits.Column("EXP_NAME", "7A", array=["2086769"] * n),
            fits.Column("CCD_N", "J", array=np.full(n, 22)),
        ], name="EPOCH_0"),
    ]).writeto(cat)
    (tmp_path / "fitted_model-2086769.npy").touch()

    seen = []

    def interp_mccd(path, positions, ccd):
        seen.append(positions)
        return np.ones((len(positions), 5, 5))

    monkeypatch.setattr(script, "interp_MCCD", interp_mccd)
    interp = script.MCCDinterpolator(
        None, str(cat), str(tmp_path), "-254-289",
        SimpleNamespace(info=lambda message: None),
        ["XWIN_WORLD", "YWIN_WORLD"], get_shapes=False)
    interp._get_galaxy_positions()
    interp._dot_psf_dir = [str(tmp_path)]
    interp._dot_psf_pattern = "fitted_model"
    interp._f_wcs_file = type("Headers", (dict,), {"close": lambda self: None})(
        {"2086769": {22: {"WCS": wcs}}})
    interp._interpolate_me()

    np.testing.assert_allclose(seen[0], xwin, atol=1e-6)
