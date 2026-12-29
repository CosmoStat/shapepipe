"""Shared CCD WCS and exposure-header test fixtures."""

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

N_CCD = 3
CCD_NPIX = 100


def _make_ccd_wcs(ccd):
    """TAN WCS per CCD, each covering a disjoint sky patch."""
    header = fits.Header()
    header["NAXIS"] = 2
    header["NAXIS1"] = CCD_NPIX
    header["NAXIS2"] = CCD_NPIX
    header["CTYPE1"] = "RA---TAN"
    header["CTYPE2"] = "DEC--TAN"
    header["CRPIX1"] = 50.0
    header["CRPIX2"] = 50.0
    header["CRVAL1"] = 180.0 + 0.5 * ccd
    header["CRVAL2"] = 30.0
    header["CD1_1"] = -1.0e-3
    header["CD1_2"] = 0.0
    header["CD2_1"] = 0.0
    header["CD2_2"] = 1.0e-3
    return WCS(header), header


def _write_exposure_headers(path):
    """Mimic split_exp: object array of {WCS, header} dicts, one per CCD."""
    entries = np.zeros(N_CCD, dtype="O")
    for ccd in range(N_CCD):
        wcs, header = _make_ccd_wcs(ccd)
        entries[ccd] = {"WCS": wcs, "header": header.tostring()}
    np.save(path, entries)
