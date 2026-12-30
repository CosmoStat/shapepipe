"""UNIT TESTS FOR PSFEX_INTERP."""

from types import SimpleNamespace

import galsim
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import numpy.testing as npt
import pytest
from hypothesis import assume, given, settings
from hypothesis import strategies as st

from shapepipe.pipeline import file_io
from shapepipe.modules.psfex_interp_package.psfex_interp import (
    BAD_RESERVE,
    PSFExInterpolator,
    _eval_ccd_task,
    evaluate_psfex,
    native_psf_stamps,
    reserve_gate_passes,
    sextractor_vignet_offsets,
)


def _write_galaxy_catalogue(path, **columns):

    fits.HDUList(
        [
            fits.PrimaryHDU(),
            fits.BinTableHDU(),
            fits.BinTableHDU.from_columns(
                [
                    fits.Column(
                        name=name,
                        format="D",
                        array=np.asarray(values),
                    )
                    for name, values in columns.items()
                ]
            ),
        ]
    ).writeto(path)


def _elliptical_psf_stamps(shears, sigma=3.0, stamp=51, scale=1.0):
    """Draw elliptical Gaussian PSF stamps with given e-type distortions.

    Each ``(e1, e2)`` is applied as a galsim *distortion* (``shear(e1=, e2=)``)
    so the stamp is genuinely non-round; round stamps make ``e == g == 0`` and
    the e/g grammar fix becomes invisible.
    """
    return np.array(
        [
            galsim.Gaussian(sigma=sigma)
            .shear(e1=e1, e2=e2)
            .drawImage(nx=stamp, ny=stamp, scale=scale, method="no_pixel")
            .array
            for e1, e2 in shears
        ]
    )


@pytest.fixture(scope="module")
def psfex_interpolator(tmp_path_factory):
    """A shape-computing interpolator backed by a minimal galaxy catalogue.

    Module-scoped so it can be driven by the hypothesis property test without
    tripping the function-scoped-fixture health check; ``_get_psfshapes`` only
    reads ``interp_PSFs`` and overwrites ``psf_shapes``, so reuse is safe.
    """
    cat_path = tmp_path_factory.mktemp("psfex") / "galaxies.fits"
    _write_galaxy_catalogue(cat_path, X_IMAGE=[1.5, 2.5], Y_IMAGE=[3.5, 4.5])
    return PSFExInterpolator(
        dotpsf_path=None,
        galcat_path=str(cat_path),
        output_path=str(cat_path.parent),
        img_number="001",
        w_log=SimpleNamespace(info=lambda message: None),
        pos_params=["X_IMAGE", "Y_IMAGE"],
        get_shapes=True,
    )


def test_get_galaxy_positions_reads_requested_columns(tmp_path):

    cat_path = tmp_path / "galaxies.fits"
    _write_galaxy_catalogue(cat_path, X_IMAGE=[1.5, 2.5], Y_IMAGE=[3.5, 4.5])
    interp = PSFExInterpolator(
        dotpsf_path=None,
        galcat_path=str(cat_path),
        output_path=str(tmp_path),
        img_number="001",
        w_log=SimpleNamespace(info=lambda message: None),
        pos_params=["X_IMAGE", "Y_IMAGE"],
    )

    interp._get_galaxy_positions()

    assert interp.gal_pos.shape == (2, 2)
    npt.assert_allclose(interp.gal_pos, [[1.5, 3.5], [2.5, 4.5]])


def test_get_galaxy_positions_raises_for_missing_column(tmp_path):

    cat_path = tmp_path / "galaxies.fits"
    _write_galaxy_catalogue(cat_path, X_IMAGE=[1.5, 2.5])
    interp = PSFExInterpolator(
        dotpsf_path=None,
        galcat_path=str(cat_path),
        output_path=str(tmp_path),
        img_number="001",
        w_log=SimpleNamespace(info=lambda message: None),
        pos_params=["X_IMAGE", "Y_IMAGE"],
    )

    with pytest.raises(KeyError, match="Y_IMAGE"):
        interp._get_galaxy_positions()


# Distortion magnitude well inside |e| < 1, large enough that the e-type and
# g-type representations of the same shape differ by far more than fit noise
# (so the property has teeth), any orientation.
_e_complex = st.complex_numbers(
    min_magnitude=0.05, max_magnitude=0.6, allow_nan=False, allow_infinity=False
)


@settings(deadline=None, max_examples=25)
@given(e=_e_complex)
def test_get_psfshapes_stores_g_type_shear(psfex_interpolator, e):
    """The stored HSM PSF shapes are g-type reduced shear, not e-type distortion.

    ``_get_psfshapes`` reads ``moms.observed_shape.g1/.g2``; this pins it to the
    galsim *reduced-shear* accessor and away from the distortion ``.e1/.e2``.
    The check is exact against the same image's ``observed_shape`` (independent
    of how well HSM recovers the input), and the magnitude inequality is the
    tooth: for any non-round shape ``|e| > |g|`` strictly, so storing ``.e``
    instead would fail it.
    """
    psfex_interpolator.interp_PSFs = _elliptical_psf_stamps([(e.real, e.imag)])
    psfex_interpolator._get_psfshapes()

    moms = galsim.hsm.FindAdaptiveMom(
        galsim.Image(psfex_interpolator.interp_PSFs[0]), strict=False
    )
    e1, e2 = moms.observed_shape.e1, moms.observed_shape.e2
    g1, g2 = moms.observed_shape.g1, moms.observed_shape.g2

    mag_e = np.hypot(e1, e2)
    mag_g = np.hypot(g1, g2)
    assume(mag_e - mag_g > 1e-3)  # ensure a non-degenerate e-vs-g distinction

    # Stored values are exactly the g-type reduced-shear components ...
    npt.assert_array_equal(psfex_interpolator.psf_shapes[0, 0], g1)
    npt.assert_array_equal(psfex_interpolator.psf_shapes[0, 1], g2)

    # ... whose magnitude strictly subceeds the e-type distortion.
    mag_stored = np.hypot(
        psfex_interpolator.psf_shapes[0, 0], psfex_interpolator.psf_shapes[0, 1]
    )
    npt.assert_allclose(mag_stored, mag_g)
    assert mag_e > mag_stored + 1e-4


def test_write_output_uses_hsm_grammar_and_routes_size_to_T(
    tmp_path, monkeypatch
):
    """``_write_output`` writes the HSM grammar names and stores T, not sigma.

    Captures the dict handed to ``save_as_fits`` and asserts the frozen
    grammar (``HSM_G1_PSF`` / ``HSM_G2_PSF`` / ``HSM_T_PSF`` / ``HSM_FLAG_PSF``,
    no legacy ``*_PSF_HSM``) and that the size column is routed through
    ``cs_util.size.sigma_to_T`` (``T = 2 sigma^2``) at the producer.
    """
    cat_path = tmp_path / "galaxies.fits"
    _write_galaxy_catalogue(cat_path, X_IMAGE=[1.5, 2.5], Y_IMAGE=[3.5, 4.5])
    interp = PSFExInterpolator(
        dotpsf_path=None,
        galcat_path=str(cat_path),
        output_path=str(tmp_path),
        img_number="001",
        w_log=SimpleNamespace(info=lambda message: None),
        pos_params=["X_IMAGE", "Y_IMAGE"],
        get_shapes=True,
    )
    interp.interp_PSFs = _elliptical_psf_stamps([(0.3, 0.1), (-0.2, 0.25)])
    interp._get_psfshapes()

    captured = {}

    def _capture(self, data=None, **kwargs):
        captured["data"] = data

    monkeypatch.setattr(file_io.FITSCatalogue, "save_as_fits", _capture)

    interp._write_output()
    data = captured["data"]

    assert {
        "VIGNET",
        "HSM_G1_PSF",
        "HSM_G2_PSF",
        "HSM_T_PSF",
        "HSM_FLAG_PSF",
    } <= set(data)
    for legacy in ("E1_PSF_HSM", "E2_PSF_HSM", "SIGMA_PSF_HSM", "FLAG_PSF_HSM"):
        assert legacy not in data

    # g-type distortion stored straight through from _get_psfshapes ...
    npt.assert_array_equal(data["HSM_G1_PSF"], interp.psf_shapes[:, 0])
    npt.assert_array_equal(data["HSM_G2_PSF"], interp.psf_shapes[:, 1])
    # ... and the size column is T = 2 sigma^2 (sigma_to_T), not raw sigma.
    npt.assert_allclose(data["HSM_T_PSF"], 2.0 * interp.psf_shapes[:, 2] ** 2)
    assert not np.allclose(data["HSM_T_PSF"], interp.psf_shapes[:, 2])


# --- Native-pixel rendering of PSFEx models (shapepipe#989) ----------------

# An undersampled effective PSF: a sheared Gaussian of sigma 1.1 px (FWHM
# 2.6 px, about 0.48 arcsec on MegaCam) convolved with the native pixel.
_EPSF = galsim.Convolve(
    galsim.Gaussian(sigma=1.1).shear(g1=0.06, g2=-0.03), galsim.Pixel(1.0)
)


def _native_epsf(offset=(0.0, 0.0), n=51):
    """The effective PSF sampled at native pixel centres: the analytic stamp."""
    return _EPSF.drawImage(
        nx=n, ny=n, scale=1.0, method="no_pixel", offset=offset
    ).array


def _model_grid(sampling, n_model):
    """A PSFEx-style model grid: point samples of the effective PSF.

    Samples are ``sampling`` native pixels apart, centred on index
    ``n_model // 2``, in native-pixel units (a unit-flux star's value per
    native pixel), so the grid sums to about ``1 / sampling**2``.
    """
    return (
        _EPSF.drawImage(
            nx=n_model, ny=n_model, scale=sampling, method="no_pixel"
        ).array
        / sampling**2
    )


def _write_dotpsf(path, basis, sampling):
    """Write a minimal degree-2 PSFEx ``.psf`` file with the given basis."""
    nbasis, ny, nx = basis.shape
    table = fits.BinTableHDU.from_columns(
        [
            fits.Column(
                name="PSF_MASK",
                format=f"{basis.size}E",
                dim=f"({nx}, {ny}, {nbasis})",
                array=basis[None].astype(np.float32),
            )
        ]
    )
    header = table.header
    header["POLNAME1"] = "XWIN_IMAGE"
    header["POLNAME2"] = "YWIN_IMAGE"
    header["POLZERO1"], header["POLSCAL1"] = 1000.0, 2000.0
    header["POLZERO2"], header["POLSCAL2"] = 2000.0, 4000.0
    header["POLDEG1"] = 2
    header["PSF_SAMP"] = sampling
    header["ACCEPTED"] = 100
    header["CHI2"] = 1.0
    fits.HDUList([fits.PrimaryHDU(), table]).writeto(path)


def _interpolator(tmp_path, img_number="-1234567-0", **kwargs):
    cat_path = tmp_path / "galaxies.fits"
    _write_galaxy_catalogue(cat_path, XWIN_IMAGE=[1.0], YWIN_IMAGE=[1.0])
    return PSFExInterpolator(
        dotpsf_path=None,
        galcat_path=str(cat_path),
        output_path=str(tmp_path),
        img_number=img_number,
        w_log=SimpleNamespace(info=lambda message: None),
        pos_params=["XWIN_IMAGE", "YWIN_IMAGE"],
        **kwargs,
    )


def _hsm(stamp):
    return galsim.hsm.FindAdaptiveMom(galsim.Image(stamp, scale=1.0))


@pytest.mark.decision("star_selection_psf.psf_rendering")
def test_unit_sampling_centred_returns_raw_grid(tmp_path):
    """At PSF_SAMP = 1 with centred stamps, interpsfex returns the raw grid.

    Bit for bit: the basis combination is the native stamp, untouched.
    """
    rng = np.random.default_rng(1)
    basis = rng.normal(size=(6, 51, 51)).astype(np.float32)
    dotpsf = tmp_path / "unit.psf"
    _write_dotpsf(dotpsf, basis, 1.0)
    pos = np.array([[100.0, 200.0], [1500.5, 3000.25]])

    psfs = _interpolator(tmp_path).interpsfex(str(dotpsf), pos)

    xs = (pos[:, 0] - 1000.0) / 2000.0
    ys = (pos[:, 1] - 2000.0) / 4000.0
    coeffs = np.column_stack(
        [np.ones_like(xs), xs, xs**2, ys, xs * ys, ys**2]
    )
    raw = np.array(
        [np.sum([c * b for c, b in zip(row, basis)], axis=0) for row in coeffs]
    )
    assert psfs.shape == (2, 51, 51)
    assert np.array_equal(psfs, raw)
    assert native_psf_stamps(raw, 1.0) is raw


@pytest.mark.decision("star_selection_psf.psf_rendering")
@pytest.mark.parametrize("sampling, n_model", [(0.5, 101), (0.7, 73), (1.0, 51)])
@pytest.mark.parametrize("offset", [(0.0, 0.0), (0.3, -0.45)])
def test_native_stamp_matches_analytic_rendering(
    tmp_path, sampling, n_model, offset
):
    """The native stamp of a model matches the effective PSF drawn natively.

    The model grid goes through a ``.psf`` file and ``interpsfex``; its
    native stamp keeps the native-pixel normalisation and matches the
    analytic native rendering at the same offset in HSM size, shape and
    centroid. Centred, the match is exact to 3e-5. Off-centre, Lanczos-3
    interpolation of point samples errs by up to 4e-3 in size and 2e-3 in
    shape (0.6e-2 px in centroid); a PSFEx model carries no such error,
    since PSFEx fits its grid through this same resampling.
    """
    basis = np.zeros((6, n_model, n_model))
    basis[0] = _model_grid(sampling, n_model)
    dotpsf = tmp_path / "model.psf"
    _write_dotpsf(dotpsf, basis, sampling)

    stamp = _interpolator(tmp_path).interpsfex(
        str(dotpsf), np.array([[1000.0, 2000.0]]), np.array([offset])
    )[0]
    truth = _native_epsf(offset)

    assert stamp.shape == (51, 51)
    npt.assert_allclose(stamp.sum(), truth.sum(), rtol=1e-3)
    tol = 5e-5 if (offset == (0.0, 0.0) and sampling in (0.5, 1.0)) else 5e-3
    got, want = _hsm(stamp), _hsm(truth)
    npt.assert_allclose(
        got.moments_sigma, want.moments_sigma, rtol=tol
    )
    npt.assert_allclose(
        [got.observed_shape.g1, got.observed_shape.g2],
        [want.observed_shape.g1, want.observed_shape.g2],
        atol=tol / 2,
    )
    npt.assert_allclose(
        [got.moments_centroid.x, got.moments_centroid.y],
        [want.moments_centroid.x, want.moments_centroid.y],
        atol=2 * tol,
    )


@pytest.mark.decision("star_selection_psf.psf_rendering")
@pytest.mark.parametrize("sampling, n_model", [(0.5, 101), (0.7, 73), (1.0, 51)])
def test_phase_moves_centroid_by_offset(sampling, n_model):
    """A phase offset moves the stamp centroid by that offset.

    To the Lanczos-3 interpolation error (under 1e-2 px); a sign or
    convention error would be off by up to a pixel.
    """
    model = _model_grid(sampling, n_model)[None]
    offsets = np.array([[0.0, 0.0], [0.4, -0.25], [-0.5, 0.5]])
    stamps = native_psf_stamps(
        np.repeat(model, len(offsets), axis=0), sampling, offsets
    )
    centre = _hsm(stamps[0]).moments_centroid
    for stamp, (dx, dy) in zip(stamps[1:], offsets[1:]):
        shift = _hsm(stamp).moments_centroid - centre
        npt.assert_allclose([shift.x, shift.y], [dx, dy], atol=1e-2)


def test_sextractor_vignet_offsets_round_the_barycentre():
    """The VIGNET centre pixel comes from X_IMAGE, not XWIN_IMAGE.

    X_IMAGE = 10.49 rounds (0-indexed, ``int(mx + 0.49999)``) to pixel 9;
    XWIN_IMAGE = 10.52 would round to 10. The offset of XWIN from the
    VIGNET centre is therefore 10.52 - 1 - 9 = 0.52 px.
    """
    pos = np.array([[10.52, 20.0]])
    barycentre = np.array([[10.49, 20.2]])
    npt.assert_allclose(
        sextractor_vignet_offsets(pos, barycentre), [[0.52, 0.0]]
    )


def test_galaxies_held_out_switch(monkeypatch):
    """Galaxies get the fit to every star unless SP_PSF_GALAXIES_HELD_OUT is set."""
    from pathlib import Path
    from shapepipe.pipeline.config import CustomParser

    ini = Path(__file__).resolve().parents[2] / "workflow/config/cfis/config_tile_PiViVi_fitted.ini"
    monkeypatch.delenv("SP_PSF_GALAXIES_HELD_OUT", raising=False)
    parser = CustomParser()
    parser.read(ini)
    assert parser.getexpandedboolean("PSFEX_INTERP_RUNNER", "GALAXIES_HELD_OUT") is False
    monkeypatch.setenv("SP_PSF_GALAXIES_HELD_OUT", "True")
    assert parser.getexpandedboolean("PSFEX_INTERP_RUNNER", "GALAXIES_HELD_OUT") is True


@pytest.mark.parametrize("poldeg", [None, 0], ids=["no_poldeg1", "poldeg1_0"])
@pytest.mark.parametrize("basis_ndim", [2, 3], ids=["2d_basis", "3d_basis"])
def test_interpsfex_constant_model_returns_per_position_stamps(
    tmp_path, poldeg, basis_ndim
):
    """Constant PSFEx models (no POLDEG1 or POLDEG1=0, 2D or 3D basis) return
    one native stamp per requested position."""
    rng = np.random.default_rng(7)
    stamp = rng.normal(size=(51, 51)).astype(np.float32)
    if basis_ndim == 2:
        data = stamp[None]
        dim = "(51, 51)"
    else:
        data = stamp[None, None]
        dim = "(51, 51, 1)"
    table = fits.BinTableHDU.from_columns(
        [
            fits.Column(
                name="PSF_MASK",
                format=f"{stamp.size}E",
                dim=dim,
                array=data,
            )
        ]
    )
    if poldeg is not None:
        table.header["POLDEG1"] = poldeg
    table.header["PSF_SAMP"] = 1.0
    table.header["ACCEPTED"] = 100
    table.header["CHI2"] = 1.0
    dotpsf = tmp_path / "const.psf"
    fits.HDUList([fits.PrimaryHDU(), table]).writeto(dotpsf)

    pos = np.array([[100.0, 200.0], [500.0, 600.0], [900.0, 1200.0]])
    psfs = _interpolator(tmp_path).interpsfex(str(dotpsf), pos)

    assert psfs.shape == (3, 51, 51)
    for got in psfs:
        npt.assert_array_equal(got, stamp)
    # Per-position copies must not alias each other.
    psfs[0, 0, 0] += 1.0
    npt.assert_array_equal(psfs[1], stamp)


def test_interpsfex_constant_model_oversampled_with_offsets(tmp_path):
    """Constant PSFEx models apply oversampled native rendering and per-position
    phase offsets."""
    model = _model_grid(0.7, 73).astype(np.float32)
    table = fits.BinTableHDU.from_columns(
        [
            fits.Column(
                name="PSF_MASK",
                format=f"{model.size}E",
                dim="(73, 73)",
                array=model[None],
            )
        ]
    )
    table.header["POLDEG1"] = 0
    table.header["PSF_SAMP"] = 0.7
    table.header["ACCEPTED"] = 100
    table.header["CHI2"] = 1.0
    dotpsf = tmp_path / "const_0p7.psf"
    fits.HDUList([fits.PrimaryHDU(), table]).writeto(dotpsf)

    pos = np.array([[100.0, 200.0], [500.0, 600.0]])
    offsets = np.array([[0.0, 0.0], [0.3, -0.4]])
    psfs = _interpolator(tmp_path).interpsfex(str(dotpsf), pos, offsets=offsets)

    assert psfs.shape == (2, 51, 51)
    shift = _hsm(psfs[1]).moments_centroid - _hsm(psfs[0]).moments_centroid
    npt.assert_allclose([shift.x, shift.y], [0.3, -0.4], atol=1e-2)


def test_write_output_validation_omits_accepted_column(tmp_path):
    """Validation output writes HSM + star columns without the meaningless ACCEPTED column."""
    interp = _interpolator(tmp_path)
    n_stars = 3
    interp.psf_shapes = np.zeros((n_stars, 7), dtype=float)
    interp.galaxy_psf_shapes = np.zeros((n_stars, 7), dtype=float)
    interp.galaxy_zeroflux_psf_shapes = np.zeros((n_stars, 7), dtype=float)
    interp.star_shapes = np.zeros((n_stars, 7), dtype=float)
    star_dict = {
        "NUMBER": np.arange(1, n_stars + 1, dtype=np.int32),
        "X": np.array([10.0, 20.0, 30.0]),
        "Y": np.array([15.0, 25.0, 35.0]),
        "RA": np.array([150.0, 150.1, 150.2]),
        "DEC": np.array([2.0, 2.1, 2.2]),
        "MAG": np.array([18.0, 19.0, 20.0]),
        "SNR": np.array([100.0, 80.0, 60.0]),
    }

    interp._write_output_validation(star_dict)

    out_path = tmp_path / "validation_psf-1234567-0.fits"
    with fits.open(out_path) as hdul:
        col_names = hdul[2].columns.names
    assert "ACCEPTED" not in col_names
    assert "HSM_G1_PSF" in col_names
    assert "HSM_G1_STAR" in col_names
    assert "MAG" in col_names
    assert "SNR" in col_names


@pytest.mark.decision("star_selection_psf.psf_reserve_gate")
def test_reserve_gate_verdict_reaches_multi_epoch(tmp_path):
    """The validation pass's reserve-star verdict decides the science path.

    Seeded random CCDs, each a model with reserve stars whose residuals
    against it range from star-like noise to a model fitted to galaxies, and
    some failed HSM measurements. For every CCD: the header statistics are the
    medians over the valid stars, the verdict follows the thresholds, the
    multi-epoch interpolation declines exactly the rejected models while
    validation-mode interpolation still renders them, and every CCD with
    galaxy-like residuals is rejected.
    """
    rng = np.random.default_rng(1031)
    gate = {"max_dg": 0.04, "max_dT": 0.08}
    basis = _model_grid(1.0, 51)[None].astype(np.float32)
    pos = np.array([[100.0, 200.0]])
    interp = _interpolator(tmp_path, reserve_gate=gate)
    n_broken = 0
    for idx in range(60):
        n_star = int(rng.integers(0, 25))
        scale = 10 ** rng.uniform(-2.5, -0.5)
        psf = np.zeros((n_star, 7))
        psf[:, :2] = rng.normal(0, 0.05, (n_star, 2))
        psf[:, 2] = rng.uniform(1.5, 3.0, n_star)
        star = psf.copy()
        star[:, :2] += rng.normal(0, scale, (n_star, 2))
        star[:, 2] *= np.exp(rng.normal(0, scale, n_star))
        star[:, 3] = rng.random(n_star) < 0.1
        psf[:, 3] = rng.random(n_star) < 0.05

        dotpsf = tmp_path / f"ccd{idx}.psf"
        _write_dotpsf(dotpsf, basis, 1.0)
        interp._dotpsf_path = str(dotpsf)
        interp.star_shapes, interp.psf_shapes = star, psf
        passed = interp._judge_reserve()

        ok = (star[:, 3] == 0) & (psf[:, 3] == 0)
        dg = np.hypot(*(star[ok, :2] - psf[ok, :2]).T)
        dT = np.abs(1 - (psf[ok, 2] / star[ok, 2]) ** 2)
        header = fits.getheader(dotpsf, 1)
        assert header["RSV_N"] == ok.sum()
        if ok.any():
            npt.assert_allclose(header["RSV_DG"], np.median(dg))
            npt.assert_allclose(header["RSV_DT"], np.median(dT))
        expect = bool(
            ok.any()
            and np.median(dg) <= 0.04
            and np.median(dT) <= 0.08
        )
        assert header["RSV_OK"] is passed is expect

        science = interp.interpsfex(str(dotpsf), pos, reserve_verdict=True)
        assert (isinstance(science, str) and science == BAD_RESERVE) is (
            not expect
        )
        assert interp.interpsfex(str(dotpsf), pos).shape == (1, 51, 51)

        if ok.sum() >= 3 and scale > 0.1:
            n_broken += 1
            assert not passed
    assert n_broken > 5


def test_galaxies_get_the_psf_of_a_star_at_their_position(tmp_path):
    """The PSF of a galaxy at a star's sky position is the one validation
    evaluates at the star's XWIN_IMAGE, for a model that changes by a tenth of
    its light from one pixel to the next."""
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crval, wcs.wcs.crpix = [200.0, 50.0], [1000.0, 2000.0]
    wcs.wcs.cdelt = [-5e-5, 5e-5]
    xwin = np.array([[1.0, 1.0], [1000.25, 2000.5], [2048.0, 4612.0]])
    basis = np.zeros((6, 51, 51))
    basis[0] = _model_grid(1.0, 51)
    basis[1], basis[3] = 200.0 * basis[0], 400.0 * basis[0]
    dotpsf = tmp_path / "model.psf"
    _write_dotpsf(dotpsf, basis, 1.0)

    ctx = (np.arange(3), np.column_stack(wcs.all_pix2world(*xwin.T, 1)), None,
           False, 22, 2, False, False)
    galaxies = _eval_ccd_task(("2086769", 22, str(dotpsf), np.arange(3), wcs), ctx)[4]
    stars = evaluate_psfex(str(dotpsf), xwin, star_thresh=22, chi2_thresh=2)
    npt.assert_allclose(galaxies, stars, rtol=1e-6, atol=1e-12)
    one_off = evaluate_psfex(str(dotpsf), xwin - 1, star_thresh=22, chi2_thresh=2)
    assert np.abs(one_off - stars).max() > 0.1 * np.abs(basis[0]).max()


@pytest.mark.decision("star_selection_psf.psf_reserve_gate")
def test_reserve_gate_count_scaling():
    """Count-aware gate widens as sqrt(ref_n / max(n, 3)) below ref_n only.

    With ref_n=0 (default), fixed thresholds apply unchanged. With ref_n=12,
    CCDs with n >= 12 are unchanged, sparse CCDs (3 <= n < 12) widen by
    sqrt(12 / n), n in (1, 2) clamps at n=3 (2x max), n=0 always fails, and
    galaxy-trained CCDs (|dg| >= 0.09) still fail at every n.
    """
    # Default ref_n=0 reproduces fixed (0.04, 0.08) gate exactly
    assert reserve_gate_passes(6, 0.039, 0.05, 0.04, 0.08, ref_n=0)
    assert not reserve_gate_passes(6, 0.045, 0.05, 0.04, 0.08, ref_n=0)

    # n == 0 always fails even with ref_n > 0
    assert not reserve_gate_passes(0, 0.0, 0.0, 0.04, 0.08, ref_n=12)

    # n >= ref_n uses unscaled thresholds
    assert reserve_gate_passes(12, 0.040, 0.080, 0.04, 0.08, ref_n=12)
    assert not reserve_gate_passes(12, 0.041, 0.020, 0.04, 0.08, ref_n=12)
    assert not reserve_gate_passes(20, 0.020, 0.081, 0.04, 0.08, ref_n=12)

    # n = 6 -> scale = sqrt(2) ~= 1.414 -> max_dg ~= 0.0566, max_dT ~= 0.1131
    assert reserve_gate_passes(6, 0.048, 0.030, 0.04, 0.08, ref_n=12)
    assert not reserve_gate_passes(6, 0.058, 0.030, 0.04, 0.08, ref_n=12)
    assert not reserve_gate_passes(6, 0.020, 0.115, 0.04, 0.08, ref_n=12)

    # n = 1, 2 clamp at n = 3 -> scale = 2.0 -> max_dg = 0.08, max_dT = 0.16
    assert reserve_gate_passes(1, 0.079, 0.159, 0.04, 0.08, ref_n=12)
    assert not reserve_gate_passes(1, 0.081, 0.050, 0.04, 0.08, ref_n=12)
    assert not reserve_gate_passes(2, 0.050, 0.161, 0.04, 0.08, ref_n=12)


def test_config_expanded_reserve(monkeypatch):
    """RESERVE_REF_N expands ${VAR:-default} via getexpanded."""
    from shapepipe.pipeline.config import CustomParser

    cfg = CustomParser()
    cfg.read_string(
        "[PSFEX_INTERP_RUNNER]\n"
        "RESERVE_REF_N = ${SP_PSF_RESERVE_REF_N:-0}\n"
    )
    monkeypatch.delenv("SP_PSF_RESERVE_REF_N", raising=False)
    assert float(cfg.getexpanded("PSFEX_INTERP_RUNNER", "RESERVE_REF_N")) == 0.0

    monkeypatch.setenv("SP_PSF_RESERVE_REF_N", "12")
    assert float(cfg.getexpanded("PSFEX_INTERP_RUNNER", "RESERVE_REF_N")) == 12.0


def test_judge_reserve_excludes_gaia_binaries(tmp_path):
    """Vetoed Gaia binaries kept in the reserve catalogue do not trip the reserve gate."""
    dotpsf = tmp_path / "model.psf"
    _write_dotpsf(dotpsf, np.zeros((6, 11, 11)), 1.0)
    cat_path = tmp_path / "stars.fits"
    _write_galaxy_catalogue(cat_path, X_IMAGE=[1.5], Y_IMAGE=[3.5])
    interp = PSFExInterpolator(
        dotpsf_path=str(dotpsf),
        galcat_path=str(cat_path),
        output_path=str(tmp_path),
        img_number="-2086537-0",
        w_log=SimpleNamespace(info=lambda message: None),
        reserve_gate={"max_dg": 0.04, "max_dT": 0.08},
    )
    # 3 clean reserve stars matching PSF + 4 severely elongated Gaia binaries
    n_clean, n_bin = 3, 4
    psf = np.zeros((n_clean + n_bin, 7), dtype=float)
    psf[:, 2] = 2.0  # sigma
    star = psf.copy()
    star[n_clean:, 0] = 0.25  # huge |dg| on vetoed binaries
    star[n_clean:, 2] = 2.6   # huge |dT/T| on vetoed binaries
    interp.psf_shapes = psf
    interp.star_shapes = star

    # Without excluding binaries, the median would be dominated by the 4 binaries and fail
    assert not interp._judge_reserve(None)
    # Only GAIA_BINARY == 0 stars judge the reserve gate; binaries (1) and
    # stars not certainly single (2, fitted for shape) are excluded.
    assert interp._judge_reserve(np.array([0] * n_clean + [1] * n_bin, dtype=np.int16))
    header = fits.getheader(dotpsf, 1)
    assert header["RSV_N"] == n_clean
    assert header["RSV_OK"] is True

    assert not interp._judge_reserve(np.array([2] * n_clean + [1] * n_bin, dtype=np.int16))
    header = fits.getheader(dotpsf, 1)
    assert header["RSV_N"] == 0
    assert header["RSV_OK"] is False


def test_judge_reserve_uses_only_certain_single_stars(tmp_path):
    """_judge_reserve judges strictly on GAIA_BINARY == 0 stars at every count
    so fitted GAIA_BINARY == 2 stars neither mask failures nor falsely reject sparse CCDs."""
    dotpsf = tmp_path / "model.psf"
    _write_dotpsf(dotpsf, np.zeros((6, 11, 11)), 1.0)
    cat_path = tmp_path / "stars.fits"
    _write_galaxy_catalogue(cat_path, X_IMAGE=[1.5], Y_IMAGE=[3.5])
    interp = PSFExInterpolator(
        dotpsf_path=str(dotpsf),
        galcat_path=str(cat_path),
        output_path=str(tmp_path),
        img_number="-2086537-0",
        w_log=SimpleNamespace(info=lambda message: None),
        reserve_gate={"max_dg": 0.04, "max_dT": 0.08},
    )

    # Even with < 5 certain single stars, noisy GAIA_BINARY == 2 stars cannot fail the CCD.
    for n0 in (3, 6):
        n2 = 8
        psf = np.zeros((n0 + n2, 7), dtype=float)
        psf[:, 2] = 2.0
        star = psf.copy()
        star[n0:, 0] = 0.25
        star[n0:, 2] = 2.6
        interp.psf_shapes = psf
        interp.star_shapes = star
        gb = np.array([0] * n0 + [2] * n2, dtype=np.int16)
        assert interp._judge_reserve(gb)
        header = fits.getheader(dotpsf, 1)
        assert header["RSV_N"] == n0
        assert header["RSV_OK"] is True

    # Conversely, clean in-sample GAIA_BINARY == 2 stars cannot rescue broken GAIA_BINARY == 0 stars.
    psf_bad = np.zeros((9, 7), dtype=float)
    psf_bad[:, 2] = 2.0
    star_bad = psf_bad.copy()
    star_bad[:4, 0] = 0.25
    interp.psf_shapes = psf_bad
    interp.star_shapes = star_bad
    gb_bad = np.array([0] * 4 + [2] * 5, dtype=np.int16)
    assert not interp._judge_reserve(gb_bad)
    header = fits.getheader(dotpsf, 1)
    assert header["RSV_N"] == 4
    assert header["RSV_OK"] is False


def test_eval_ccd_task_save_stamps_false_keeps_exact_shapes_without_stamps(
    tmp_path,
):
    """SAVE_STAMPS=False omits VIGNET/OFFSET while keeping identical HSM shapes."""
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crval, wcs.wcs.crpix = [200.0, 50.0], [1000.0, 2000.0]
    wcs.wcs.cdelt = [-5e-5, 5e-5]
    xwin = np.array([[500.25, 1000.5], [1000.75, 2000.25]])
    basis = np.zeros((6, 51, 51))
    basis[0] = _model_grid(1.0, 51)
    dotpsf = tmp_path / "model.psf"
    _write_dotpsf(dotpsf, basis, 1.0)

    world = np.column_stack(wcs.all_pix2world(*xwin.T, 1))
    task = ("2086769", 22, str(dotpsf), np.arange(2), wcs)
    base_ctx = (np.arange(2), world, None, True, 22, 2, True, False)

    full = _eval_ccd_task(task, base_ctx + (True,))
    slim = _eval_ccd_task(task, base_ctx + (False,))

    assert full[4] is not None and full[6] is not None
    assert slim[4] is None and slim[6] is None
    npt.assert_array_equal(slim[5], full[5])

