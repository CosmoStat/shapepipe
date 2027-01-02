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


def test_visit_psf_outer_chip_is_not_clamped_by_held_monomials():
    """A whole-visit tael model (field is not None) evaluates its Stage-1 basis
    unclamped even where outer-chip optical variation exceeds PSFEx's runoff limit,
    while a raw PSFEx entry (field is None) still clamps."""
    from shapepipe.utilities.hsc import _psfex_monomials

    n = 35
    yy, xx = np.mgrid[:n, :n] - n // 2
    base = np.exp(-(xx**2 + yy**2) / (2.0 * 2.5**2))
    base /= base.sum()
    wide = np.exp(-(xx**2 + yy**2) / (2.0 * 3.8**2))
    wide /= wide.sum()

    # Large linear + quadratic optical variation across [-1, 1] exceeding PSF_CHANGE=0.25
    B_loc = np.zeros((6, n, n), dtype=np.float64)
    B_loc[0] = base
    B_loc[1] = 0.7 * (wide - base)  # u term: ||delta||/||base|| > 0.25 at u=1
    B_loc[2] = 0.4 * (wide - base)  # u^2 term

    # Stage-2 residual map cancelling half of Stage-1's outer-chip change
    maps = np.zeros((1, 19, 9), dtype=np.float64)
    maps[0, :, -1] = -0.5
    stamps = np.array([wide - base], dtype=np.float64)

    common = dict(
        ccd_id=95, weight=1.0, bbox=(0.0, 0.0, 2047.0, 4175.0), polygon=None, wcs=None,
        basis=B_loc, pixstep=0.7, degree=2,
        ctx_offset=np.array([1023.5, 2087.5]), ctx_scale=np.array([1024.0, 2088.0]),
        coadd_bbox=(0.0, 2047.0, 0.0, 4175.0), visit=365326,
    )
    tael_entry = _CcdPsfEntry(**common, field=(maps, stamps))
    psfex_entry = _CcdPsfEntry(**common, field=None)

    # Outer corner (u = 1.0, v = 1.0)
    x_corner = common["ctx_offset"][0] + common["ctx_scale"][0]
    y_corner = common["ctx_offset"][1] + common["ctx_scale"][1]

    expected = np.tensordot(_psfex_monomials(1.0, 1.0, 2), B_loc, axes=(0, 0)) + (-0.5) * (wide - base)
    np.testing.assert_allclose(tael_entry.model(x_corner, y_corner), expected, atol=1e-12)

    # Raw PSFEx entry without field must still be clamped relative to unclamped Stage-1
    unclamped_stage1 = np.tensordot(_psfex_monomials(1.0, 1.0, 2), B_loc, axes=(0, 0))
    assert not np.allclose(psfex_entry.model(x_corner, y_corner), unclamped_stage1, atol=1e-3)


def test_visit_psf_exclusions_and_missing_chip_fall_back_to_psfex(tmp_path):
    """Excluded visits, excluded (visit, chip) pairs, and missing chips keep PSFEx."""
    n = 11
    B_loc = np.zeros((6, n, n), dtype=np.float64)
    B_loc[0, n // 2, n // 2] = 1.0
    chip_data = dict(
        B_loc=B_loc, grid=np.zeros((4, 3, 19, 9)), stamps=np.zeros((3, n, n)),
        n_train=40, chi2=1.0, sampling=0.7, lanczos_a=5, fwhm_pix=4.0, camera="hsc",
        polzero1=1023.5, polscal1=1024.0, polzero2=2087.5, polscal2=2088.0,
    )
    write_visit_psf(tmp_path / "10.npz", 10, "g", {1: chip_data, 2: chip_data})
    write_visit_psf(tmp_path / "20.npz", 20, "g", {1: chip_data})
    (tmp_path / "exclude_visits.txt").write_text("# bad visit\n20\n")
    (tmp_path / "exclude_chips.txt").write_text("# bad chip\n10 2\n")

    def _entry(visit, cid):
        return _CcdPsfEntry(
            ccd_id=cid, weight=1.0, bbox=(0, 0, 1, 1), polygon=None, wcs=None,
            basis=np.ones((6, 5, 5)), pixstep=0.5, degree=2, ctx_offset=np.zeros(2),
            ctx_scale=np.ones(2), coadd_bbox=(0, 1, 0, 1), visit=visit,
        )

    psf = object.__new__(HscCoaddPsf)
    e_ok = _entry(10, 1)
    e_skip_chip = _entry(10, 2)
    e_missing_chip = _entry(10, 99)
    e_skip_visit = _entry(20, 1)
    psf.entries = [e_ok, e_skip_chip, e_missing_chip, e_skip_visit]
    psf._take_visit_psfs(tmp_path)

    assert e_ok.field is not None and e_ok.pixstep == 0.7
    assert e_skip_chip.field is None and e_skip_chip.pixstep == 0.5
    assert e_missing_chip.field is None and e_missing_chip.pixstep == 0.5
    assert e_skip_visit.field is None and e_skip_visit.pixstep == 0.5
