"""PSF models of whole Subaru visits in the coadd's PSF."""

import numpy as np

from shapepipe.utilities.hsc import HscCoaddPsf, _CcdPsfEntry
from tael.camera import HSC
from tael.visit_file import write_visit_psf


def test_visit_psf_from_a_file_on_chips_of_every_rotation(tmp_path):
    """One PSF on the sky, from the visit's file, whichever way the chip is turned."""
    from astropy.wcs import WCS

    coadd_wcs = WCS(naxis=2)
    coadd_wcs.wcs.crpix = [500.0, 500.0]
    coadd_wcs.wcs.cdelt = [-0.168 / 3600.0, 0.168 / 3600.0]
    coadd_wcs.wcs.crval = [180.0, 30.0]
    coadd_wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]

    class _SimpleWcs:
        def __init__(self, rot_k):
            self.rot_k = rot_k

        def sky_to_pixel(self, ra, dec):
            cx, cy = coadd_wcs.all_world2pix(ra, dec, 0)
            dx, dy = np.asarray(cx) - 500.0, np.asarray(cy) - 500.0
            # Map FP (dx, dy) to local CCD coords rotated by -k
            if self.rot_k == 0:
                lx, ly = dx, dy
            elif self.rot_k == 1:
                lx, ly = dy, -dx
            elif self.rot_k == 2:
                lx, ly = -dx, -dy
            else:
                lx, ly = -dy, dx
            return HSC.xc + lx, HSC.yc + ly

    # Build an asymmetric Gaussian stamp in FP frame on a 0.7-px grid
    n_mod = 51
    half = n_mod // 2
    yy, xx = np.mgrid[:n_mod, :n_mod]
    dx = (xx - half) * 0.7
    dy = (yy - half) * 0.7
    base_fp = np.exp(-((dx - 0.3) ** 2 / (2.0 * 2.2**2) + (dy + 0.1) ** 2 / (2.0 * 1.8**2)))
    base_fp /= base_fp.sum()
    deriv_fp = np.zeros((3, n_mod, n_mod), dtype=np.float64)
    deriv_fp[0] = (dx**2 - dy**2) * base_fp * 0.05

    coadd_stamps = {}
    for k, cid in ((0, 16), (1, 102), (2, 0), (3, 100)):
        psf = object.__new__(HscCoaddPsf)
        psf.wcs = coadd_wcs
        psf.warp_order = 3
        psf.ap12_normalize = True
        psf.band = "g"
        psf.entries = [
            _CcdPsfEntry(
                ccd_id=cid,
                weight=1.0,
                bbox=(0.0, 0.0, 2047.0, 4175.0),
                polygon=None,
                wcs=_SimpleWcs(k),
                basis=np.zeros((6, 5, 5)),
                pixstep=0.5,
                degree=2,
                ctx_offset=np.array([1023.5, 2087.5]),
                ctx_scale=np.array([1024.0, 2088.0]),
                coadd_bbox=(0.0, 1000.0, 0.0, 1000.0),
                visit=7,
            )
        ]
        B_loc = np.zeros((6, n_mod, n_mod), dtype=np.float64)
        B_loc[0] = HSC.rotate_stamp_to_local(base_fp, cid)
        grid = np.zeros((4, 3, 19, 9), dtype=np.float64)
        grid[0, 0] = 0.02
        stamps_loc = HSC.rotate_stamp_to_local(deriv_fp, cid)
        write_visit_psf(tmp_path / "7.npz", 7, "g", {cid: dict(
            B_loc=B_loc, grid=grid, stamps=stamps_loc, n_train=50, chi2=1.0,
            sampling=0.7, lanczos_a=5, fwhm_pix=4.0, camera="hsc",
            polzero1=HSC.xc, polscal1=HSC.lx, polzero2=HSC.yc, polscal2=HSC.ly,
        )})
        psf._take_visit_psfs(tmp_path)
        st = psf.evaluate(500.0, 500.0, stamp_size=35, offset=(0.2, -0.15))
        assert st is not None
        assert st.shape == (35, 35)
        assert np.isclose(st.sum(), 1.0, atol=1e-12)
        coadd_stamps[k] = st

    # All 4 CCD orientations must render the identical coadd PSF stamp
    for k in (1, 2, 3):
        np.testing.assert_allclose(coadd_stamps[k], coadd_stamps[0], atol=1e-6)


def test_visit_without_a_file_keeps_its_chips_models(tmp_path):
    psf = object.__new__(HscCoaddPsf)
    entry = _CcdPsfEntry(
        ccd_id=4, weight=1.0, bbox=(0, 0, 1, 1), polygon=None, wcs=None,
        basis=np.ones((6, 5, 5)), pixstep=0.5, degree=2, ctx_offset=np.zeros(2),
        ctx_scale=np.ones(2), coadd_bbox=(0, 1, 0, 1), visit=8,
    )
    psf.entries = [entry]
    psf._take_visit_psfs(tmp_path)
    assert entry.field is None and entry.pixstep == 0.5
