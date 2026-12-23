"""UNIT TESTS FOR MODULE PACKAGE: NGMIX."""

from collections import Counter

from astropy.io import fits
from astropy.wcs import WCS
import galsim
from hypothesis import HealthCheck, given, settings
from hypothesis import strategies as st
from hypothesis.extra import numpy as hnp
import numpy as np
import numpy.testing as npt
import pytest
from sqlitedict import SqliteDict

from shapepipe.modules.ngmix_package.ngmix import Ngmix

rotated_ccds = st.integers(max_value=17) | st.sampled_from([36, 37])
unrotated_ccds = st.integers(min_value=18, max_value=40).filter(
    lambda ccd_nb: ccd_nb not in [36, 37]
)


class _NullLogger:
    def info(self, *_args, **_kwargs):
        pass


def _empty_sqlite(path):
    db = SqliteDict(path)
    db.close()


def test_ngmix_accepts_optional_background_rms_vignet(tmp_path):
    """The optional seventh ngmix input is the BACKGROUND_RMS vignet sqlite."""
    names = ("gal", "bkg", "psf", "weight", "flag", "headers", "bkg_rms")
    sqlite_paths = [
        tmp_path / f"{name}.sqlite" for name in names
    ]
    for sqlite_path in sqlite_paths:
        _empty_sqlite(str(sqlite_path))
    input_paths = (
        ["tile_cat.fits"]
        + [str(path) for path in sqlite_paths[:5]]
        + [str(sqlite_paths[6])]
    )

    ngmix = Ngmix(
        input_paths,
        str(tmp_path),
        "-001-001",
        30.0,
        str(sqlite_paths[5]),
        _NullLogger(),
    )

    assert ngmix._vignet_cat.bkg_rms_vign_cat is not None
    ngmix._vignet_cat.close()


# Rectangular stamps up to 8 x 8 of finite values.
STAMPS = hnp.arrays(
    float,
    hnp.array_shapes(min_dims=2, max_dims=2, max_side=8),
    elements=st.floats(allow_nan=False, allow_infinity=False),
)


@settings(suppress_health_check=[HealthCheck.too_slow])
@given(
    STAMPS,
    rotated_ccds,
)
def test_megacam_flip_preserves_shape_and_is_involution(vign, ccd_nb):
    flipped = Ngmix.MegaCamFlip(vign, ccd_nb)

    assert flipped.shape == vign.shape
    npt.assert_allclose(Ngmix.MegaCamFlip(flipped, ccd_nb), vign)


@settings(suppress_health_check=[HealthCheck.too_slow])
@given(
    STAMPS,
    unrotated_ccds,
)
def test_megacam_flip_leaves_unrotated_ccds_unchanged(vign, ccd_nb):

    npt.assert_allclose(Ngmix.MegaCamFlip(vign, ccd_nb), vign)


def _metacal_noshear_g(seed):
    """Run do_ngmix_metacal on a fixed simulated stamp with RandomState(seed).

    The simulated data is drawn from a separate, fixed seed so the only
    seed-dependent randomness in play is the noise/metacal RNG inside the
    fitter — exactly the channel that must be reproducible.
    """
    from shapepipe.modules.ngmix_package.ngmix import (
        Postage_stamp,
        do_ngmix_metacal,
        get_prior,
    )
    from shapepipe.testing.simulate import make_data

    rng = np.random.RandomState(seed)
    prior = get_prior(0.1857, rng)
    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=np.random.RandomState(123),
        shear=(0.02, 0.0),
        noise=1e-4,
        n_epochs=2,
        img_size=51,
    )
    stamp = Postage_stamp(bkg_sub=False)
    stamp.gals, stamp.psfs, stamp.weights, stamp.flags, stamp.jacobs = (
        gals,
        psfs,
        weights,
        flags,
        jacobs,
    )
    res, _, _ = do_ngmix_metacal(stamp, prior, rng, centroid_source="hsm")
    return np.asarray(res["noshear"]["g"])


def test_metacal_is_reproducible_with_fixed_seed():
    """Same seed -> identical metacal shear.

    Production seeds a fresh RandomState per object from its position
    (position_seed), so a rerun reproduces. This guards the noise-image and
    masked-pixel draws in ``prepare_ngmix_weights`` against silently falling
    back to the unseeded global ``numpy.random`` state, which would make
    shear estimates irreproducible from one run to the next.
    """
    npt.assert_array_equal(_metacal_noshear_g(42), _metacal_noshear_g(42))


# --- position_seed: the Pujol noise-cancellation seed (ngmix#796) ---
# The seed is a pure function of (ra, dec, ccd) that must be (a) invariant to
# sub-box centroid jitter, (b) distinct for neighbouring boxes, (c) in the
# valid RandomState range, and (d) free of the anti-diagonal collision of
# Fabian's original ``box_x + box_y`` sum. These properties are what make the
# per-object noise/guess draws cancel across image-simulation shear branches.

# In-survey positions: RA in [0, 360), Dec in [-40, 40], MegaCam CCDs 0..39.
_ra = st.floats(min_value=0.0, max_value=359.999, allow_nan=False)
_dec = st.floats(min_value=-40.0, max_value=40.0, allow_nan=False)
_ccd = st.integers(min_value=0, max_value=39)


@given(_ra, _dec, _ccd)
def test_position_seed_in_valid_randomstate_range(ra, dec, ccd):
    """Seed always lands in [0, 2**32), the RandomState-acceptable range."""
    from shapepipe.modules.ngmix_package.ngmix import position_seed

    seed = position_seed(ra, dec, ccd)
    assert 0 <= seed < 2 ** 32


@given(_ra, _dec, _ccd, st.floats(min_value=-1.4, max_value=1.4))
def test_position_seed_invariant_to_sub_box_jitter(ra, dec, ccd, jitter_arcsec):
    """Centroid jitter < half the 3-arcsec box leaves the seed unchanged.

    An object re-detected with a slightly different centroid across branches
    stays in the same box and so must get the same seed — the robustness that
    lets the added noise cancel in the branch difference. We nudge the position
    to a box centre first so a bounded jitter cannot cross a boundary.
    """
    from shapepipe.modules.ngmix_package.ngmix import position_seed

    # Snap ra/dec to their box centres (1.5 arcsec into the 3-arcsec box), so a
    # |jitter| < 1.5 arcsec cannot leave the box.
    ra_c = (np.floor(ra * 3600 / 3) * 3 + 1.5) / 3600
    dec_c = (np.floor(dec * 3600 / 3) * 3 + 1.5) / 3600
    base = position_seed(ra_c, dec_c, ccd)
    jittered = position_seed(
        ra_c + jitter_arcsec / 3600, dec_c + jitter_arcsec / 3600, ccd
    )
    assert base == jittered


@given(_ra, _dec, _ccd)
def test_position_seed_distinguishes_adjacent_boxes(ra, dec, ccd):
    """Neighbouring 3-arcsec boxes get different seeds (in RA and in Dec).

    Both positions are snapped to box centres and the neighbour is one full box
    (3 arcsec) away, so the shift genuinely lands in the next box rather than
    grazing a boundary where ``3 / 3600``'s float error could leave ``floor``
    in the same box.
    """
    from shapepipe.modules.ngmix_package.ngmix import position_seed

    ra_c = (np.floor(ra * 3600 / 3) * 3 + 1.5) / 3600
    dec_c = (np.floor(dec * 3600 / 3) * 3 + 1.5) / 3600
    base = position_seed(ra_c, dec_c, ccd)
    assert position_seed(ra_c + 3 / 3600, dec_c, ccd) != base
    assert position_seed(ra_c, dec_c + 3 / 3600, ccd) != base


def test_position_seed_resolves_fabian_anti_diagonal_collision():
    """The Cantor pairing avoids the ``box_x + box_y`` anti-diagonal collision.

    Fabian's #796 formula sums the box indices, so boxes ``(10, 20)`` and
    ``(11, 19)`` collide (both -> 30) and two distinct objects would share a
    noise stream. The box centres below realise exactly that pair; our pairing
    must separate them.
    """
    from shapepipe.modules.ngmix_package.ngmix import position_seed

    # Box centres for boxes (box_x, box_y) at ccd=0: box_x = floor(ra*1200)+1.
    ra_a, dec_a = (10 - 1 + 0.5) / 1200, (20 - 2 + 0.5) / 1200
    ra_b, dec_b = (11 - 1 + 0.5) / 1200, (19 - 2 + 0.5) / 1200
    assert position_seed(ra_a, dec_a, 0) != position_seed(ra_b, dec_b, 0)


def _metacal_noshear_g_with_psf(seed, **kwargs):
    """``_metacal_noshear_g`` forwarding extra kwargs to ``do_ngmix_metacal``.

    Used to exercise the ``metacal_psf`` reconvolution-kernel knob while holding
    the simulated data and seed fixed.
    """
    from shapepipe.modules.ngmix_package.ngmix import (
        Postage_stamp,
        do_ngmix_metacal,
        get_prior,
    )
    from shapepipe.testing.simulate import make_data

    rng = np.random.RandomState(seed)
    prior = get_prior(0.1857, rng)
    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=np.random.RandomState(123),
        shear=(0.02, 0.0),
        noise=1e-4,
        n_epochs=2,
        img_size=51,
    )
    stamp = Postage_stamp(bkg_sub=False)
    stamp.gals, stamp.psfs, stamp.weights, stamp.flags, stamp.jacobs = (
        gals,
        psfs,
        weights,
        flags,
        jacobs,
    )
    kwargs.setdefault("centroid_source", "hsm")
    res, _, _ = do_ngmix_metacal(stamp, prior, rng, **kwargs)
    return np.asarray(res["noshear"]["g"])


def test_metacal_psf_default_is_fitgauss_byte_for_byte():
    """The ``metacal_psf`` knob defaults to the historical hardcode.

    ``do_ngmix_metacal`` set ``metacal_pars['psf'] = 'fitgauss'`` unconditionally
    before the knob existed; passing it explicitly must reproduce the no-kwarg
    result bit-for-bit, so the parameterization is purely additive.
    """
    npt.assert_array_equal(
        _metacal_noshear_g_with_psf(42),
        _metacal_noshear_g_with_psf(42, metacal_psf="fitgauss"),
    )


def test_metacal_psf_gauss_is_a_live_alternative():
    """``gauss`` (fixed round Gaussian) is a valid alternative kernel.

    It must run to a finite shear and differ from ``fitgauss`` — the knob is
    genuinely wired through to ngmix's metacal, not a no-op.
    """
    g_fit = _metacal_noshear_g_with_psf(42, metacal_psf="fitgauss")
    g_gauss = _metacal_noshear_g_with_psf(42, metacal_psf="gauss")
    assert np.all(np.isfinite(g_gauss))
    assert not np.array_equal(g_fit, g_gauss)


def test_metacal_psf_azgauss_is_a_live_alternative():
    """``azgauss`` (ngmix >= 2.4.1) is the noise-robust ``gauss`` variant.

    It must run to a finite shear and differ from ``fitgauss`` — this both wires
    the knob through and asserts the bumped ngmix actually provides the kernel.
    """
    g_fit = _metacal_noshear_g_with_psf(42, metacal_psf="fitgauss")
    g_az = _metacal_noshear_g_with_psf(42, metacal_psf="azgauss")
    assert np.all(np.isfinite(g_az))
    assert not np.array_equal(g_fit, g_az)


# The two PSF families carry distinct ellipticity AND size (shapepipe#749):
# the original image PSF (-> *_psf_orig) and the metacal reconvolution kernel
# (-> *_psf_reconv) are independent fits, so a regression to the old aliasing
# (both from one source) would surface here. The original PSF is elliptical
# and smaller than the round, enlarged reconvolution kernel.
RECONV_PSF_G = [0.001, 0.002]
RECONV_PSF_G_ERR = [1e-5, 1e-5]
ORIG_PSF_G = [0.004, -0.003]
ORIG_PSF_G_ERR = [2e-5, 3e-5]
# original-PSF size, deliberately != the reconvolution T_psf the builder is
# handed, so the size un-aliasing is exercised end to end.
ORIG_PSF_T = 0.07
ORIG_PSF_T_ERR = 0.0008


def _fake_metacal_result(T, T_err, T_psf, T_psf_err):
    """Build one minimal metacal result as produced by the process loop.

    Both PSF families are filled with self-named scalar keys, as the process
    loop back-fills them: ``*_psf_orig`` (original image PSF) and
    ``*_psf_reconv`` (metacal reconvolution kernel). The reconvolution-kernel
    size is the builder's ``T_psf`` argument; the original-PSF size is the
    fixed ``ORIG_PSF_T``, deliberately different so the un-aliasing is tested.
    """
    per_type = {
        "nfev": 1,
        "g": [0.01, -0.02],
        "g_cov": np.diag([1e-4, 1e-4]),
        "T": T,
        "T_err": T_err,
        "flux": 100.0,
        "flux_err": 1.0,
        "s2n": 50.0,
        "flags": 0,
    }
    res = {
        "obj_id": 1,
        "n_epoch_model": 1,
        "n_epoch_failed": 0,
        "mcal_types_fail": 0,
        "neighbour_flag": 0,
        "n_epoch_interp": 0,
        "imaflags_iso": 0, "n_epoch_interp_iso": 0,
        "min_dist_interp": -1.0,
        "min_dist_noisefill": -1.0,
        # original image PSF (psfex/mccd) family
        "g1_psf_orig": ORIG_PSF_G[0],
        "g2_psf_orig": ORIG_PSF_G[1],
        "g1_err_psf_orig": ORIG_PSF_G_ERR[0],
        "g2_err_psf_orig": ORIG_PSF_G_ERR[1],
        "T_psf_orig": ORIG_PSF_T,
        "T_err_psf_orig": ORIG_PSF_T_ERR,
        # metacal reconvolution-kernel family
        "g1_psf_reconv": RECONV_PSF_G[0],
        "g2_psf_reconv": RECONV_PSF_G[1],
        "g1_err_psf_reconv": RECONV_PSF_G_ERR[0],
        "g2_err_psf_reconv": RECONV_PSF_G_ERR[1],
        "T_psf_reconv": T_psf,
        "T_err_psf_reconv": T_psf_err,
        "mcal_flags": 0,
    }
    res.update(
        {name: dict(per_type) for name in ("1m", "1p", "2m", "2p", "noshear")}
    )
    return res


def test_compile_results_size_columns_are_unaliased():
    """Each PSF family carries its OWN fitted area ``T``, un-aliased (#749).

    The galaxy area ``T`` is the fitted ``pars[4]``; the reconvolution kernel
    (``*_psf_reconv``) and the original image PSF (``*_psf_orig``) are
    independent fits with their own, different sizes. Half-light radius is no
    longer carried in the catalogue — it is derivable from ``T`` downstream
    via :func:`cs_util.size.T_to_r50` — so only the ``T`` columns are checked.
    """
    from shapepipe.modules.ngmix_package.ngmix import Ngmix

    T, T_err = 0.18, 0.02
    T_psf, T_psf_err = 0.09, 0.001

    inst = object.__new__(Ngmix)
    inst._zero_point = 30.0
    out = inst.compile_results([_fake_metacal_result(T, T_err, T_psf, T_psf_err)])

    noshear = out["noshear"]

    # galaxy area is the fitted T
    npt.assert_allclose(noshear["T"], [T])
    npt.assert_allclose(noshear["T_err"], [T_err])

    # reconvolution kernel
    npt.assert_allclose(noshear["T_psf_reconv"], [T_psf])
    npt.assert_allclose(noshear["T_err_psf_reconv"], [T_psf_err])

    # original image PSF carries its OWN size, un-aliased from the kernel
    npt.assert_allclose(noshear["T_psf_orig"], [ORIG_PSF_T])
    npt.assert_allclose(noshear["T_err_psf_orig"], [ORIG_PSF_T_ERR])
    assert noshear["T_psf_orig"] != noshear["T_psf_reconv"]


def test_compile_results_psf_families_are_unaliased():
    """The two PSF-ellipticity families document *different* PSFs (#749).

    ``*_psf_reconv`` carries the metacal RECONVOLUTION kernel; ``*_psf_orig``
    carries the ORIGINAL image PSF, fit independently. Before the fix both
    came from one ``average_multiepoch_psf`` result and so were byte-
    identical; here they must differ, each tracing its own source. The
    companion size un-aliasing is checked in
    ``test_compile_results_size_columns_are_unaliased``.
    """
    from shapepipe.modules.ngmix_package.ngmix import Ngmix

    inst = object.__new__(Ngmix)
    inst._zero_point = 30.0
    noshear = inst.compile_results(
        [_fake_metacal_result(0.18, 0.02, 0.09, 0.001)]
    )["noshear"]

    # reconvolution kernel
    npt.assert_allclose(noshear["g1_psf_reconv"], [RECONV_PSF_G[0]])
    npt.assert_allclose(noshear["g2_psf_reconv"], [RECONV_PSF_G[1]])
    npt.assert_allclose(noshear["g1_err_psf_reconv"], [RECONV_PSF_G_ERR[0]])
    npt.assert_allclose(noshear["g2_err_psf_reconv"], [RECONV_PSF_G_ERR[1]])
    # original image PSF
    npt.assert_allclose(noshear["g1_psf_orig"], [ORIG_PSF_G[0]])
    npt.assert_allclose(noshear["g2_psf_orig"], [ORIG_PSF_G[1]])
    npt.assert_allclose(noshear["g1_err_psf_orig"], [ORIG_PSF_G_ERR[0]])
    npt.assert_allclose(noshear["g2_err_psf_orig"], [ORIG_PSF_G_ERR[1]])
    # the un-aliasing: the two families are no longer the same value
    assert noshear["g1_psf_orig"] != noshear["g1_psf_reconv"]
    assert noshear["g2_psf_orig"] != noshear["g2_psf_reconv"]


def test_log_mean_ellipticity_reads_compiled_reconvolution_psf(tmp_path):
    """The run-log cut uses the reconvolution PSF, without changing the FITS.

    A stale Tpsf column prevents any summary; using the original PSF instead
    would incorrectly admit the second object to this diagnostic selection.
    """
    from pathlib import Path
    from types import SimpleNamespace

    from shapepipe.modules.ngmix_package.ngmix import Ngmix

    inst = object.__new__(Ngmix)
    inst._zero_point = 30.0
    inst._output_dir = str(tmp_path)
    inst._file_number_string = "-000-000"
    messages, warnings = [], []
    inst._w_log = SimpleNamespace(info=messages.append, warning=warnings.append)
    kept = _fake_metacal_result(0.18, 0.02, 0.09, 0.001)
    rejected = _fake_metacal_result(0.05, 0.01, 0.2, 0.001)
    rejected["obj_id"] = 2
    rejected["noshear"]["g"] = [-0.3, 0.4]
    compiled = inst.compile_results([kept, rejected])
    assert "Tpsf" not in compiled["noshear"]
    inst.save_results(compiled)
    path = Path(inst.get_output_path(str(tmp_path)))
    before = path.read_bytes()

    inst.log_mean_ellipticity()

    assert not warnings
    assert any("no cuts (N=2)" in line for line in messages)
    selected = [line for line in messages if "T/T_psf_reconv" in line]
    assert len(selected) == 1
    assert "(N=1)" in selected[0]
    assert "<e1> = +1.0000e-02" in selected[0]
    assert "<e2> = -2.0000e-02" in selected[0]
    assert path.read_bytes() == before


def test_compile_results_nan_fills_failed_fit_types():
    """A failed fit type must be recorded with NaNs, not crash the tile.

    ngmix 2.x ``run_fitter`` does not raise on failure: after ``ntry`` it
    returns a result with ``flags != 0`` that carries none of the
    measurement keys (g, g_cov, T, T_err, flux, flux_err, s2n).
    ``compile_results`` previously indexed those keys directly, so a single
    failed object KeyError-crashed the whole tile at save time, hours in.

    The failed object must also carry nonzero ``mcal_flags`` (the OR of
    the per-type fit flags, computed as the process loop does) so the
    downstream NGMIX_MCAL_FLAGS quality cut can see it.
    """
    from shapepipe.modules.ngmix_package.ngmix import Ngmix, get_mcal_flags

    res = _fake_metacal_result(0.18, 0.02, 0.09, 0.001)
    res["1p"] = {"flags": 0x8, "nfev": 5}  # failed fit: only flags/nfev
    res["mcal_types_fail"] = 1
    res["mcal_flags"] = get_mcal_flags(res)

    inst = object.__new__(Ngmix)
    inst._zero_point = 30.0
    out = inst.compile_results([res])

    failed = out["1p"]
    for col in (
        "g1", "g2", "g1_err", "g2_err", "T", "T_err", "flux", "flux_err",
        "s2n", "mag", "mag_err",
    ):
        assert np.isnan(failed[col]).all(), col
    assert failed["flags"] == [0x8]
    assert failed["mcal_flags"] == [0x8] and failed["mcal_flags"][0] != 0

    # The object-level PSF columns survive on a failed fit type: they are copied
    # outside the flags==0 guard, so the failed type keeps a full-length PSF row
    # (gating that copy on the galaxy flags would shorten it -> save crash).
    npt.assert_allclose(failed["T_psf_orig"], [ORIG_PSF_T])
    npt.assert_allclose(failed["T_psf_reconv"], [0.09])
    npt.assert_allclose(failed["g1_psf_orig"], [ORIG_PSF_G[0]])
    npt.assert_allclose(failed["g1_psf_reconv"], [RECONV_PSF_G[0]])

    # successful types are untouched, but share the object's mcal_flags
    npt.assert_allclose(out["noshear"]["flux"], [100.0])
    assert out["noshear"]["flags"] == [0]
    assert out["noshear"]["mcal_flags"] == [0x8]


def test_save_results_batches_survive_a_later_failed_fit(tmp_path):
    """A batch-1-all-success / batch-2-has-a-failure sequence must not crash.

    With ``SAVE_BATCH`` enabled, ``save_results`` writes batch 1 fresh via
    ``save_as_fits`` (which locks column dtypes from that data) and appends
    every later batch into a structured array typed to those locked dtypes
    (shapepipe#795). ``nfev_fit`` was the only int-like column with a NaN
    fallback: if batch 1 has zero failed fits, ``nfev_fit`` locks to int64,
    and the first later batch containing a failed fit fed a NaN into that
    int64 column, raising ``ValueError: cannot convert float NaN to integer``
    at append time. The fix uses the -1 sentinel (ngmix's own
    failed/absent-nfev convention) instead of NaN, so the column stays
    int64 across every batch.
    """
    from shapepipe.modules.ngmix_package.ngmix import Ngmix

    inst = object.__new__(Ngmix)
    inst._zero_point = 30.0
    inst._output_dir = str(tmp_path)
    inst._file_number_string = "-000-000"

    # Batch 1: every fit type succeeds -> nfev_fit locks to int64 on write.
    batch1 = [_fake_metacal_result(0.18, 0.02, 0.09, 0.001)]
    inst.save_results(inst.compile_results(batch1))

    # Batch 2: one fit type fails (no "nfev" key -> hits the fallback path).
    batch2_res = _fake_metacal_result(0.18, 0.02, 0.09, 0.001)
    batch2_res["1p"] = {"flags": 0x8}  # failed fit: no nfev at all
    batch2_res["mcal_types_fail"] = 1
    batch2_res["mcal_flags"] = 0x8

    # Must not raise (pre-fix: ValueError: cannot convert float NaN to integer).
    inst.save_results(inst.compile_results([batch2_res]))

    with fits.open(inst.get_output_path(str(tmp_path))) as hdul:
        nfev = hdul["1P"].data["nfev_fit"]
        assert nfev.dtype.kind == "i"
        npt.assert_array_equal(nfev, [1, -1])


def test_get_mcal_flags_ors_per_type_fit_flags():
    """mcal_flags is the bitwise OR of all per-type fit flags (v1 contract).

    The rewrite hard-coded ``res['mcal_flags'] = 0``, making the
    NGMIX_MCAL_FLAGS column constant-zero so any mcal_flags == 0 quality
    cut passed everything.
    """
    from shapepipe.modules.ngmix_package.ngmix import get_mcal_flags

    res = {
        name: {"flags": 0, "g": [0.01, -0.02]}
        for name in ("noshear", "1p", "1m", "2p", "2m")
    }
    assert get_mcal_flags(res) == 0

    res["1p"]["flags"] = 0x8
    res["2m"]["flags"] = 0x2
    assert get_mcal_flags(res) == 0xA


class _RecordingLogger:
    """Records ``error`` calls; drops ``info`` and ``warning``."""

    def __init__(self):
        self.errors = []

    def error(self, msg):
        self.errors.append(msg)

    def info(self, *_args, **_kwargs):
        pass

    def warning(self, *_args, **_kwargs):
        pass


@pytest.mark.parametrize(
    "count, n_fitted, n_flagged, n_errors",
    [
        (10, 0, 0, 1),  # nothing fitted: an error line, not an exception
        (10, 10, 10, 1),  # every fit flagged: an error line
        (10, 9, 1, 0),  # healthy run: no false alarm
    ],
)
def test_log_run_health_logs_wholesale_failure_without_raising(
    count, n_fitted, n_flagged, n_errors
):
    """Contract run-health-logs-not-raises.

    Failure modes: raising (one empty tile aborts a campaign job), staying
    silent on a wholesale failure, and alarming on a healthy run.
    """
    from shapepipe.modules.ngmix_package.ngmix import log_run_health

    w_log = _RecordingLogger()
    log_run_health(w_log, count=count, n_fitted=n_fitted, n_flagged=n_flagged)

    assert len(w_log.errors) == n_errors


def test_process_survives_a_tile_with_nothing_to_fit(tmp_path):
    """Contract run-health-logs-not-raises, through ``Ngmix.process``.

    A tile whose every object has no stamps (an empty edge tile) fits
    nothing. ``process`` must log the 0-fitted error and still write its
    (empty) catalogue, not abort the campaign job.
    """
    n_obj = 3
    tile_cat = tmp_path / "tile_cat.fits"
    objects = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="NUMBER", format="J", array=np.arange(1, n_obj + 1)),
            fits.Column(name="XWIN_WORLD", format="D", array=np.zeros(n_obj)),
            fits.Column(name="YWIN_WORLD", format="D", array=np.zeros(n_obj)),
        ],
        name="LDAC_OBJECTS",
    )
    imhead = fits.BinTableHDU.from_columns(
        [fits.Column(name="Field Header Card", format="1A", array=["x"])],
        name="LDAC_IMHEAD",
    )
    fits.HDUList([fits.PrimaryHDU(), imhead, objects]).writeto(tile_cat)

    sqlite_paths = []
    for name in ("gal", "bkg", "psf", "weight", "flag", "headers"):
        path = str(tmp_path / f"{name}.sqlite")
        db = SqliteDict(path)
        if name in ("gal", "psf"):
            for obj_id in range(1, n_obj + 1):
                db[str(obj_id)] = "empty"
            db.commit()
        db.close()
        sqlite_paths.append(path)

    w_log = _RecordingLogger()
    ngmix = Ngmix(
        [str(tile_cat)] + sqlite_paths[:5],
        str(tmp_path),
        "-001-001",
        30.0,
        sqlite_paths[5],
        w_log,
    )
    ngmix.process()

    assert any("0 fitted" in msg for msg in w_log.errors)
    with fits.open(ngmix.get_output_path(str(tmp_path))) as hdul:
        assert len(hdul["NOSHEAR"].data) == 0


@pytest.mark.parametrize("flags", [(8, 8), (8, 0), (0, 8)])
def test_process_counts_flagged_fits_across_batches(tmp_path, monkeypatch, flags):
    """Contract run-health-logs-not-raises includes every fitted batch.

    Known fitter outcomes feed the real process loop and FITS writer. Only
    an all-flagged run should log an error, even when each fit is saved in
    its own batch and no results remain in memory at the end.
    """
    from types import SimpleNamespace
    from shapepipe.modules.ngmix_package import ngmix as module

    tile = SimpleNamespace(obj_id=[1, 2], flux=None, seg=None)
    galaxies = {str(i): {"exp-1": {"OFFSET": [0., 0.]}} for i in tile.obj_id}
    stamp = SimpleNamespace(
        gals=[np.ones((5, 5))], ra=[42.], dec=[30.], ccd=20, box_rank=0,
        epoch_cuts=Counter(considered=1), epoch_failures=[],
        jacobs=[galsim.JacobianWCS(.186, 0., 0., .186)],
        defect_diagnostics=lambda: dict(
            imaflags_iso=0, n_epoch_interp_iso=0,
            n_epoch_interp=0, min_dist_interp=-1.0, min_dist_noisefill=-1.0,
        ),
    )
    psf = dict(
        n_epoch=1, g_psf=[.01, -.01], g_psf_err=[.001, .001],
        T_psf=.1, T_psf_err=.01,
    )
    results = []
    for flag in flags:
        result = _fake_metacal_result(.18, .02, .09, .001)
        result["1p"]["flags"] = flag
        results.append((result, psf, psf))
    fits_to_return = iter(results)
    monkeypatch.setattr(module, "Tile_cat", lambda *args, **kwargs: tile)
    monkeypatch.setattr(
        module, "prepare_postage_stamps", lambda *args, **kwargs: stamp,
    )
    monkeypatch.setattr(
        module, "do_ngmix_metacal", lambda *args, **kwargs: next(fits_to_return),
    )
    inst = object.__new__(Ngmix)
    inst._tile_cat_path = "in-memory-tile"
    inst._vignet_cat = SimpleNamespace(
        gal_vign_cat=galaxies, psf_vign_cat=galaxies, close=lambda: None,
    )
    inst._centroid_source = "wcs"
    inst._id_obj_min = inst._id_obj_max = -1
    inst._bkg_sub = True
    inst._blend_handling = "noisefill"
    inst._dilate_neighbour = 1
    inst._metacal_psf = "fitgauss"
    inst._metacal_noise = module.METACAL_NOISE
    inst._backend = module.NGMIX_BACKEND
    inst._defect_weighting = module.DEFECT_WEIGHTING
    inst._defect_fill = module.DEFECT_FILL
    inst._save_batch = 1
    inst._zero_point = 30.
    inst._output_dir = str(tmp_path)
    inst._file_number_string = "-001-001"
    inst._w_log = _RecordingLogger()

    inst.process()

    with fits.open(inst.get_output_path(str(tmp_path))) as hdul:
        npt.assert_array_equal(hdul["NOSHEAR"].data["mcal_flags"], flags)
    if all(flags):
        assert len(inst._w_log.errors) == 1
        assert "100% of 2 fitted objects carry nonzero mcal_flags" in inst._w_log.errors[0]
    else:
        assert inst._w_log.errors == []


def _rotation_jacobian(scale, angle_deg, flip=False):
    """Jacobian of a ``scale`` arcsec/px CCD rotated by ``angle_deg``."""
    c, s = np.cos(np.radians(angle_deg)), np.sin(np.radians(angle_deg))
    sign = -1. if flip else 1.
    return galsim.JacobianWCS(sign * scale * c, -scale * s,
                              sign * scale * s, scale * c)


def test_stamp_pixel_scale_reads_a_rotated_flipped_wcs():
    """A rotated, flipped TAN WCS gives its linear scale back, in arcsec."""
    from shapepipe.modules.ngmix_package.ngmix import (
        get_galsim_jacobian,
        stamp_pixel_scale,
    )

    scale, angle = 0.187, np.radians(30.)
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crval = [180., 30.]
    wcs.wcs.crpix = [100., 100.]
    wcs.wcs.cd = scale / 3600 * np.array([
        [-np.cos(angle), np.sin(angle)],
        [np.sin(angle), np.cos(angle)],
    ])
    jac = get_galsim_jacobian(wcs, 180., 30.)
    assert stamp_pixel_scale([jac]) == pytest.approx(scale, rel=1e-6)


def test_process_centroid_prior_is_each_objects_own_pixel_scale(monkeypatch):
    """Each object's centroid prior is one pixel of its own epochs wide.

    The width is the mean over the object's epochs of sqrt|det J|, so a
    rotated or flipped epoch counts at its true scale. The prior still draws
    from the object's position-seeded RNG, untouched before the fit.
    """
    from types import SimpleNamespace
    from shapepipe.modules.ngmix_package import ngmix as module

    epochs = {
        1: [_rotation_jacobian(.1845, 0., flip=True),
            _rotation_jacobian(.1875, 90.)],
        2: [_rotation_jacobian(.1842, 37.)],
    }
    expected = {1: .1860, 2: .1842}
    tile = SimpleNamespace(obj_id=list(epochs), flux=None, seg=None)
    galaxies = {str(i): {"exp-1": {"OFFSET": [0., 0.]}} for i in epochs}
    stamps = {
        obj_id: SimpleNamespace(
            gals=[np.ones((5, 5))] * len(jacobs), jacobs=jacobs,
            ra=[10. * obj_id], dec=[30.], ccd=obj_id, box_rank=0, z=None,
            epoch_cuts=Counter(considered=len(jacobs)), epoch_failures=[],
        )
        for obj_id, jacobs in epochs.items()
    }
    seen = {}

    def capture(stamp, prior, rng, **kwargs):
        seen[kwargs["object_number"]] = (stamp, prior, rng)
        raise RuntimeError("captured")

    monkeypatch.setattr(module, "Tile_cat", lambda *args, **kwargs: tile)
    monkeypatch.setattr(
        module, "prepare_postage_stamps",
        lambda vignet, obj_id, *args, **kwargs: stamps[obj_id],
    )
    monkeypatch.setattr(module, "do_ngmix_metacal", capture)
    monkeypatch.setattr(Ngmix, "save_results", lambda self, res: None)
    monkeypatch.setattr(Ngmix, "log_mean_ellipticity", lambda self: None)
    inst = object.__new__(Ngmix)
    inst._tile_cat_path = "in-memory-tile"
    inst._vignet_cat = SimpleNamespace(
        gal_vign_cat=galaxies, psf_vign_cat=galaxies, close=lambda: None,
    )
    inst._centroid_source = "wcs"
    inst._id_obj_min = inst._id_obj_max = -1
    inst._bkg_sub = True
    inst._blend_handling = "noisefill"
    inst._dilate_neighbour = 1
    inst._metacal_psf = "fitgauss"
    inst._metacal_noise = module.METACAL_NOISE
    inst._backend = module.NGMIX_BACKEND
    inst._defect_weighting = module.DEFECT_WEIGHTING
    inst._defect_fill = module.DEFECT_FILL
    inst._save_batch = -1
    inst._w_log = _RecordingLogger()

    inst.process()

    assert sorted(seen) == sorted(epochs)
    for obj_id, (stamp, prior, rng) in seen.items():
        cen = prior.cen_prior
        assert cen.sigma1 == cen.sigma2 == pytest.approx(
            expected[obj_id], rel=1e-9,
        )
        assert cen.rng is rng
        fresh = np.random.RandomState(
            module.position_seed(stamp.ra[0], stamp.dec[0], stamp.ccd)
        )
        npt.assert_array_equal(rng.get_state()[1], fresh.get_state()[1])
        assert rng.get_state()[2] == fresh.get_state()[2]


def _write_tile_cat_with_one_object(tmp_path):
    """A tile catalogue with a single object, for the OFFSET-check tests."""
    tile_cat = tmp_path / "tile_cat.fits"
    objects = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="NUMBER", format="J", array=np.array([1])),
            fits.Column(name="XWIN_WORLD", format="D", array=np.zeros(1)),
            fits.Column(name="YWIN_WORLD", format="D", array=np.zeros(1)),
        ],
        name="LDAC_OBJECTS",
    )
    imhead = fits.BinTableHDU.from_columns(
        [fits.Column(name="Field Header Card", format="1A", array=["x"])],
        name="LDAC_IMHEAD",
    )
    fits.HDUList([fits.PrimaryHDU(), imhead, objects]).writeto(tile_cat)
    return tile_cat


def _ngmix_with_offsetless_vignette(tmp_path, centroid_source):
    """One object whose galaxy vignette has an epoch entry with no OFFSET.
    Its PSF is marked 'empty', so a run that reaches the per-object loop
    skips the object cleanly instead of failing for some other reason.
    """
    tile_cat = _write_tile_cat_with_one_object(tmp_path)

    sqlite_paths = []
    for name in ("gal", "bkg", "psf", "weight", "flag", "headers"):
        path = str(tmp_path / f"{name}.sqlite")
        db = SqliteDict(path)
        if name == "gal":
            db["1"] = {"expA-1": {"VIGNET": np.ones((5, 5))}}
        if name == "psf":
            db["1"] = "empty"
        db.commit()
        db.close()
        sqlite_paths.append(path)

    return Ngmix(
        [str(tile_cat)] + sqlite_paths[:5],
        str(tmp_path),
        "-001-001",
        30.0,
        sqlite_paths[5],
        _RecordingLogger(),
        centroid_source=centroid_source,
    )


def test_process_raises_before_any_fit_when_wcs_offset_is_missing(tmp_path):
    """Contract wcs-centroid-needs-offset, through ``Ngmix.process``.

    Vignettes cut before the OFFSET-writing stamp extractor carry no
    OFFSET. Under the default ``centroid_source="wcs"`` this must raise
    once, up front -- not disappear into the per-object try/except that
    would otherwise turn a wholesale failure into a silently empty
    catalogue. The fixture's PSF store marks the object 'empty', so if the
    check did not run first, ``process`` would simply skip the object and
    return cleanly rather than raising at all.
    """
    ngmix = _ngmix_with_offsetless_vignette(tmp_path, centroid_source="wcs")

    with pytest.raises(ValueError, match="OFFSET"):
        ngmix.process()


def test_process_ignores_missing_offset_under_hsm(tmp_path):
    """Contract wcs-centroid-needs-offset: a no-op under ``centroid_source=
    "hsm"``, which never reads OFFSET.

    The same offset-less vignette that raises under "wcs" must not trip the
    check under "hsm": the object is simply skipped (its PSF is marked
    'empty') and the run completes.
    """
    ngmix = _ngmix_with_offsetless_vignette(tmp_path, centroid_source="hsm")

    ngmix.process()

    with fits.open(ngmix.get_output_path(str(tmp_path))) as hdul:
        assert len(hdul["NOSHEAR"].data) == 0


def test_average_multiepoch_psf_skips_failed_psf_epochs():
    """A failed-PSF epoch must be skipped, not KeyError the whole object.

    With ``ignore_failed_psf=True`` the bootstrapper drops failed-PSF
    epochs from the galaxy fit but leaves them in the returned obsdict,
    where their ``psf.meta['result']`` carries only flags/pars (no T/g).
    Averages must come from the surviving epochs only, and ``n_epoch``
    must count those survivors (v1 counted PSF-fit-successful epochs).
    """
    from types import SimpleNamespace
    from shapepipe.modules.ngmix_package.ngmix import average_multiepoch_psf

    def epoch(result, weight_value):
        return SimpleNamespace(
            psf=SimpleNamespace(meta={"result": result}),
            weight=np.full((2, 2), weight_value),
        )

    good = {
        "flags": 0,
        "T": 0.2,
        "T_err": 0.01,
        "g": np.array([0.01, 0.02]),
        "g_err": np.array([1e-3, 2e-3]),
    }
    failed = {"flags": 3, "nfev": 5, "pars": np.zeros(6)}  # no T/g keys

    psf_res = average_multiepoch_psf(
        {"noshear": [epoch(good, 1.0), epoch(failed, 4.0)]}
    )

    npt.assert_allclose(psf_res["T_psf"], 0.2)
    npt.assert_allclose(psf_res["T_psf_err"], 0.01)
    npt.assert_allclose(psf_res["g_psf"], [0.01, 0.02])
    npt.assert_allclose(psf_res["g_psf_err"], [1e-3, 2e-3])
    assert psf_res["n_epoch"] == 1


def test_average_original_psf_fits_each_gal_psf_with_galaxy_weight():
    """The original-PSF average fits ``gal_obs.psf`` and weights by gal S/N.

    Restores the independent original-image-PSF fit (shapepipe#749): each
    epoch's psfex/mccd PSF stamp (``gal_obs.psf``) is fit by the shared
    ``psf_runner``, then weight-averaged by the *galaxy* inverse-variance
    weight (matching :func:`average_multiepoch_psf`). A pre-set
    ``psf.meta['result']`` per epoch stands in for the runner's fit so the
    averaging math is checked in isolation.
    """
    from types import SimpleNamespace
    from shapepipe.modules.ngmix_package.ngmix import average_original_psf

    def gal_epoch(psf_result, weight_value):
        # gal_obs carries a .psf whose meta['result'] is what the runner
        # would set; .weight is the galaxy inverse-variance map. The PSF
        # observation must expose .copy() (average_original_psf fits a copy
        # so gal_obs.psf is never mutated); the copy carries the same
        # pre-populated meta so the averaging math is unchanged.
        psf_obs = SimpleNamespace(meta={"result": psf_result})
        psf_obs.copy = lambda _self=psf_obs: SimpleNamespace(
            meta=dict(_self.meta)
        )
        return SimpleNamespace(
            psf=psf_obs,
            weight=np.full((2, 2), weight_value),
        )

    # runner stub: a no-op .go, since meta['result'] is pre-populated. It
    # must be *called* (the fit happens), so record that it was.
    calls = []
    runner = SimpleNamespace(go=lambda obs: calls.append(obs))

    good_a = {
        "flags": 0, "T": 0.30, "T_err": 0.02,
        "g": np.array([0.04, -0.03]), "g_err": np.array([1e-3, 1e-3]),
    }
    good_b = {
        "flags": 0, "T": 0.20, "T_err": 0.01,
        "g": np.array([0.06, -0.01]), "g_err": np.array([2e-3, 2e-3]),
    }
    failed = {"flags": 3, "nfev": 5, "pars": np.zeros(6)}  # no T/g keys

    gal_obs_list = [
        gal_epoch(good_a, 1.0),       # galaxy weight-sum = 4
        gal_epoch(good_b, 2.0),       # galaxy weight-sum = 8
        gal_epoch(failed, 4.0),       # dropped on flags != 0
    ]
    psf_orig_res = average_original_psf(gal_obs_list, runner)

    # the runner fit every epoch's PSF
    assert len(calls) == 3
    # weighted over the two surviving epochs (weights 4 and 8)
    w = np.array([4.0, 8.0])
    npt.assert_allclose(
        psf_orig_res["g_psf"],
        (good_a["g"] * w[0] + good_b["g"] * w[1]) / w.sum(),
    )
    npt.assert_allclose(
        psf_orig_res["T_psf"],
        (good_a["T"] * w[0] + good_b["T"] * w[1]) / w.sum(),
    )
    assert psf_orig_res["n_epoch"] == 2
    # original PSF is elliptical — not the round reconvolution kernel
    assert abs(psf_orig_res["g_psf"][0]) > 1e-3


def _do_ngmix_metacal_on_psf(psf_shear, seed=7, n_epochs=2):
    """Run do_ngmix_metacal on a simulated stamp with a given PSF shape.

    Returns ``(resdict, psf_reconv, psf_orig, gal_obs_list)``, where the last
    is the list metacal consumed — so a caller can assert that the original-PSF
    pre-fit left it pristine.
    """
    from shapepipe.modules.ngmix_package.ngmix import (
        Postage_stamp,
        do_ngmix_metacal,
        get_prior,
    )
    from shapepipe.testing.simulate import make_data

    rng = np.random.RandomState(seed)
    prior = get_prior(0.1857, rng)
    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=np.random.RandomState(123),
        shear=(0.0, 0.0),
        noise=1e-5,
        n_epochs=n_epochs,
        img_size=51,
        psf_shear=psf_shear,
    )
    stamp = Postage_stamp(bkg_sub=False)
    stamp.gals, stamp.psfs, stamp.weights, stamp.flags, stamp.jacobs = (
        gals,
        psfs,
        weights,
        flags,
        jacobs,
    )
    resdict, psf_reconv, psf_orig = do_ngmix_metacal(
        stamp, prior, rng, centroid_source="hsm",
    )
    return resdict, psf_reconv, psf_orig


def test_original_psf_prefit_leaves_gal_obs_psf_pristine():
    """The original-PSF pre-fit must not mutate the PSF metacal consumes (#749).

    ``average_original_psf`` fits each epoch's psfex/mccd PSF with the shared
    ``psf_runner``. ``PSFRunner.go`` sets ``.gmix`` (and ``.meta['result']``)
    on the observation it fits; if that were ``gal_obs.psf`` itself, the gmix
    would survive metacal's deep copy and be reused as the
    ``MetacalFitGaussPSF`` fallback when admom+ML both fail — silently
    rescuing objects the base branch dropped (``BootPSFFailure``). The fix
    fits a *copy*, so ``gal_obs.psf`` carries NO gmix afterward, matching the
    base-branch state that makes this add-column refactor bit-identical on the
    galaxy results.
    """
    from ngmix.observation import ObsList
    from shapepipe.modules.ngmix_package.ngmix import (
        average_original_psf,
        get_prior,
        make_ngmix_observation,
        make_runners,
    )
    from shapepipe.testing.simulate import make_data

    rng = np.random.RandomState(7)
    prior = get_prior(0.1857, rng)
    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=np.random.RandomState(123),
        shear=(0.0, 0.0),
        noise=1e-5,
        n_epochs=2,
        img_size=51,
        psf_shear=(0.05, -0.04),
    )
    gal_obs_list = ObsList()
    for n_e in range(2):
        gal_obs_list.append(
            make_ngmix_observation(
                gals[n_e], weights[n_e], flags[n_e], psfs[n_e], jacobs[n_e],
                rng, centroid_source="hsm",
            )
        )

    # Pre-state: a freshly built PSF observation carries no gmix.
    assert not any(obs.psf.has_gmix() for obs in gal_obs_list)

    runner, psf_runner = make_runners(prior, rng)
    average_original_psf(gal_obs_list, psf_runner)

    # The pre-fit fit a copy, so the originals are untouched: no gmix and no
    # leaked fit result in meta.
    assert not any(obs.psf.has_gmix() for obs in gal_obs_list), (
        "original-PSF pre-fit leaked a gmix into gal_obs.psf"
    )
    assert not any("result" in obs.psf.meta for obs in gal_obs_list), (
        "original-PSF pre-fit leaked a fit result into gal_obs.psf.meta"
    )


def test_reconv_psf_is_rounder_and_larger_than_orig_on_elliptical_psf():
    """Reconvolution kernel is round + dilated relative to the original PSF.

    On an ELLIPTICAL PSF stamp the metacal reconvolution kernel is round and
    enlarged by construction, so ``T_psf_reconv > T_psf_orig`` and
    ``|g_psf_reconv| < |g_psf_orig|``. This end-to-end guard catches a
    ``psf_res`` / ``psf_orig_res`` transposition in :func:`do_ngmix_metacal`
    (the two families share keys, so a swap is otherwise silent).
    """
    _, psf_reconv, psf_orig = _do_ngmix_metacal_on_psf((0.05, -0.04))

    assert psf_reconv["T_psf"] > psf_orig["T_psf"]
    assert np.hypot(*psf_reconv["g_psf"]) < np.hypot(*psf_orig["g_psf"])


def test_weight_map_recovers_injected_inverse_variance():
    """A supplied inverse-variance map must not be renormalized twice."""
    from shapepipe.modules.ngmix_package.ngmix import prepare_ngmix_weights
    from shapepipe.testing.simulate import make_data

    noise = 1e-3
    gals, _, _, weights, flags, _ = make_data(
        rng=np.random.RandomState(123),
        shear=(0.0, 0.0),
        noise=noise,
        n_epochs=1,
        img_size=201,
    )
    _, weight_map, _ = prepare_ngmix_weights(
        gals[0], weights[0], flags[0], np.random.RandomState(0)
    )

    recovered = np.median(weight_map[weight_map > 0])
    npt.assert_allclose(recovered, 1.0 / noise**2, rtol=0.15)


def test_background_rms_builds_per_pixel_inverse_variance():
    """BACKGROUND_RMS supplies the variance, while weight and flag supply masks."""
    from shapepipe.modules.ngmix_package.ngmix import prepare_ngmix_weights

    gal = np.ones((3, 3))
    weight = np.ones((3, 3))
    flag = np.zeros((3, 3))
    bkg_rms = np.array(
        [
            [1.0, 2.0, 4.0],
            [0.5, 0.0, np.nan],
            [3.0, 2.0, 1.0],
        ]
    )
    weight[2, 0] = 0
    flag[2, 1] = 1

    _, weight_map, noise_img = prepare_ngmix_weights(
        gal, weight, flag, np.random.RandomState(0), bkg_rms=bkg_rms
    )

    # The bad-RMS pixel (1, 2) is interpolated from (0, 2) and (2, 2), so
    # its quarter turns (0, 1) and (1, 0) lose their weight too.
    expected = np.array(
        [
            [1.0, 0.0, 0.0625],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
        ]
    )
    npt.assert_allclose(weight_map, expected)
    assert noise_img.shape == gal.shape


def test_rescale_epoch_fluxes_scales_background_rms_like_image_counts():
    from astropy.io import fits
    from shapepipe.modules.ngmix_package.ngmix import rescale_epoch_fluxes

    header = fits.Header()
    header["FSCALE"] = 2.0

    gal_scaled, weight_scaled, bkg_rms_scaled = rescale_epoch_fluxes(
        np.ones((2, 2)),
        np.ones((2, 2)) * 8.0,
        header,
        np.ones((2, 2)) * 3.0,
    )

    npt.assert_allclose(gal_scaled, 2.0)
    npt.assert_allclose(weight_scaled, 2.0)
    npt.assert_allclose(bkg_rms_scaled, 6.0)


def test_spatially_varying_rms_survives_rescale_to_observation(monkeypatch):
    """A spatially-varying RMS map reaches the Observation as exact per-pixel
    inverse variance through the full rescale -> prepare -> Observation chain.

    This is the #604 integration guard: the injected heteroscedastic truth
    ``1 / (Fscale * rms)**2`` must come back exactly (the RMS branch is
    deterministic and never looks at galaxy flux), with Megapipe-masked and
    flagged pixels zeroed.
    """
    from astropy.io import fits
    from shapepipe.modules.ngmix_package.ngmix import (
        make_ngmix_observation,
        rescale_epoch_fluxes,
    )
    from shapepipe.testing.simulate import make_data

    # Zero weight beside missing light has its own test.
    monkeypatch.setattr(
        "shapepipe.modules.ngmix_package.ngmix.MISSING_LIGHT_REACH", 0
    )
    img_size = 51
    yy, xx = np.mgrid[:img_size, :img_size]
    rms = 1e-3 * (1.0 + 1.5 * xx / (img_size - 1) + 0.5 * yy / (img_size - 1))

    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=np.random.RandomState(123),
        shear=(0.0, 0.0),
        noise=rms,
        n_epochs=1,
        img_size=img_size,
    )
    weights[0][:3, :3] = 0.0  # Megapipe-masked corner
    flags[0][-3:, -3:] = 8  # flagged corner

    header = fits.Header()
    header["FSCALE"] = 2.0
    gal_scaled, weight_scaled, rms_scaled = rescale_epoch_fluxes(
        gals[0], weights[0], header, bkg_rms=rms
    )

    obs = make_ngmix_observation(
        gal_scaled,
        weight_scaled,
        flags[0],
        psfs[0],
        jacobs[0],
        np.random.RandomState(0),
        bkg_rms=rms_scaled,
        centroid_source="hsm",
    )

    good = (weights[0] != 0) & (flags[0] == 0)
    expected = np.zeros_like(rms)
    expected[good] = 1.0 / (header["FSCALE"] * rms[good]) ** 2
    npt.assert_allclose(obs.weight, expected)


def test_constant_stamp_fallback_yields_finite_zero_weights():
    """A degenerate constant stamp (sigma_mad == 0) must not emit NaN weights."""
    from shapepipe.modules.ngmix_package.ngmix import prepare_ngmix_weights

    gal = np.ones((4, 4))
    weight = np.zeros((4, 4))  # fully masked
    flag = np.zeros((4, 4))

    with np.errstate(divide="raise", invalid="raise"):
        _, weight_map, _ = prepare_ngmix_weights(
            gal, weight, flag, np.random.RandomState(0)
        )

    npt.assert_array_equal(weight_map, 0.0)


def _one_epoch_stamp():
    """One-epoch (gal, weight, flag, psf, galsim-jacobian) for centroid tests."""
    from shapepipe.testing.simulate import make_data

    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=np.random.RandomState(1),
        shear=(0.0, 0.0),
        noise=1e-5,
        n_epochs=1,
        img_size=51,
        psf_shear=(0.0, 0.0),
    )
    return gals[0], weights[0], flags[0], psfs[0], jacobs[0]


def test_wcs_centroid_uses_stored_offset():
    """``centroid_source='wcs'`` places the galaxy Jacobian origin at the stamp
    center plus the propagated coadd-centroid offset — it does not re-derive
    the centroid by re-projecting through the WCS (the #767 fix)."""
    from shapepipe.modules.ngmix_package.ngmix import make_ngmix_observation

    gal, weight, flag, psf, jacob = _one_epoch_stamp()
    offset = np.array([0.3, -0.2])  # [row, col]

    obs = make_ngmix_observation(
        gal, weight, flag, psf, jacob, np.random.RandomState(7),
        centroid_source="wcs", offset=offset,
    )

    row0, col0 = obs.jacobian.get_cen()
    center = (gal.shape[0] - 1) / 2
    npt.assert_allclose(
        [row0, col0], [center + offset[0], center + offset[1]]
    )


def test_wcs_centroid_requires_offset():
    """``centroid_source='wcs'`` with no propagated offset fails fast."""
    from shapepipe.modules.ngmix_package.ngmix import make_ngmix_observation

    gal, weight, flag, psf, jacob = _one_epoch_stamp()

    with pytest.raises(ValueError, match="requires the coadd-centroid offset"):
        make_ngmix_observation(
            gal, weight, flag, psf, jacob, np.random.RandomState(7),
            centroid_source="wcs", offset=None,
        )


def test_failed_epoch_is_dropped_not_the_object():
    """Contract failed-epoch-dropped: one epoch whose observation raises is
    dropped, and the object is fitted on its other epochs.

    The poisoned epoch has one flagged pixel, so it is interpolated, beside
    NaN pixels that support the interpolant: the non-finite-interpolant guard
    in prepare_ngmix_weights raises a RuntimeError for that epoch alone.
    """
    from shapepipe.modules.ngmix_package.ngmix import (
        Postage_stamp,
        do_ngmix_metacal,
        get_prior,
    )
    from shapepipe.testing.simulate import make_data

    rng = np.random.RandomState(5)
    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=np.random.RandomState(123), shear=(0.02, 0.0), noise=1e-4,
        n_epochs=3, img_size=51,
    )
    gals = [np.array(g, dtype=float) for g in gals]
    flags = [np.array(f) for f in flags]
    flags[1][5, 5] = 1
    gals[1][4:7, 4:7] = np.nan
    gals[1][5, 5] = 0.0
    stamp = Postage_stamp(bkg_sub=False)
    stamp.gals, stamp.psfs, stamp.weights, stamp.flags, stamp.jacobs = (
        gals, psfs, weights, flags, jacobs,
    )
    stamp.bkg_rms = [np.full(g.shape, 1e-4) for g in gals]
    stamp.epoch_names = ["2000001-1", "2000002-1", "2000003-1"]

    res, psf_res, _ = do_ngmix_metacal(
        stamp, get_prior(0.1857, rng), rng, centroid_source="hsm",
    )

    assert [name for name, _ in stamp.epoch_failures] == ["2000002-1"]
    assert isinstance(stamp.epoch_failures[0][1], RuntimeError)
    assert psf_res["n_epoch"] == 2
    assert res["noshear"]["flags"] == 0
    assert np.all(np.isfinite(res["noshear"]["g"]))


def test_process_logs_and_counts_failed_epochs(tmp_path, monkeypatch):
    """process logs each dropped epoch with tile, object and epoch, and
    writes the count as n_epoch_failed (contract failed-epoch-dropped)."""
    from types import SimpleNamespace
    from shapepipe.modules.ngmix_package import ngmix as module

    tile = SimpleNamespace(obj_id=[7], flux=None, seg=None)
    galaxies = {"7": {"exp-1": {"OFFSET": [0., 0.]}}}
    stamp = SimpleNamespace(
        gals=[np.ones((5, 5))] * 2, ra=[42.], dec=[30.], ccd=20, box_rank=0,
        epoch_cuts=Counter(considered=3),
        epoch_failures=[],
        jacobs=[galsim.JacobianWCS(.186, 0., 0., .186)] * 2,
        defect_diagnostics=lambda: dict(
            imaflags_iso=0, n_epoch_interp_iso=0,
            n_epoch_interp=0, min_dist_interp=-1.0, min_dist_noisefill=-1.0,
        ),
    )
    psf = dict(
        n_epoch=2, g_psf=[.01, -.01], g_psf_err=[.001, .001],
        T_psf=.1, T_psf_err=.01,
    )

    def fit(stamp, *args, **kwargs):
        stamp.epoch_failures.append(("2000002-1", RuntimeError("poisoned")))
        return _fake_metacal_result(.18, .02, .09, .001), psf, psf

    monkeypatch.setattr(module, "Tile_cat", lambda *args, **kwargs: tile)
    monkeypatch.setattr(
        module, "prepare_postage_stamps", lambda *args, **kwargs: stamp,
    )
    monkeypatch.setattr(module, "do_ngmix_metacal", fit)
    warnings = []
    log = _RecordingLogger()
    log.warning = lambda msg, *a, **k: warnings.append(msg)
    inst = object.__new__(Ngmix)
    inst._tile_cat_path = "in-memory-tile"
    inst._seg_cat_path = None
    inst._vignet_cat = SimpleNamespace(
        gal_vign_cat=galaxies, psf_vign_cat=galaxies, close=lambda: None,
    )
    inst._centroid_source = "wcs"
    inst._id_obj_min = inst._id_obj_max = -1
    inst._bkg_sub = True
    inst._blend_handling = "noisefill"
    inst._dilate_neighbour = 1
    inst._metacal_psf = "fitgauss"
    inst._metacal_noise = module.METACAL_NOISE
    inst._backend = module.NGMIX_BACKEND
    inst._defect_weighting = module.DEFECT_WEIGHTING
    inst._defect_fill = module.DEFECT_FILL
    inst._save_batch = -1
    inst._zero_point = 30.
    inst._output_dir = str(tmp_path)
    inst._file_number_string = "-001-001"
    inst._w_log = log

    inst.process()

    dropped = [msg for msg in warnings if "dropped" in msg]
    assert len(dropped) == 1
    for part in ("-001-001", "object 7", "epoch 2000002-1", "poisoned"):
        assert part in dropped[0]
    with fits.open(inst.get_output_path(str(tmp_path))) as hdul:
        npt.assert_array_equal(hdul["NOSHEAR"].data["n_epoch_failed"], [1])
        npt.assert_array_equal(hdul["NOSHEAR"].data["n_epoch_model"], [2])


def test_psf_offset_moves_both_jacobian_origins():
    """A phase-rendered PSF stamp (psfex_interp STAMP_PHASE) sits ``psf_offset``
    from its stamp centre: the PSF origin follows it, and the galaxy origin
    moves the other way, to where metacal leaves the deconvolved galaxy."""
    from shapepipe.modules.ngmix_package.ngmix import make_ngmix_observation

    gal, weight, flag, psf, jacob = _one_epoch_stamp()
    offset = np.array([0.3, -0.2])  # [row, col]
    psf_offset = np.array([0.3, -0.2])

    obs = make_ngmix_observation(
        gal, weight, flag, psf, jacob, np.random.RandomState(7),
        centroid_source="wcs", offset=offset, psf_offset=psf_offset,
    )

    center = (gal.shape[0] - 1) / 2
    npt.assert_allclose(obs.jacobian.get_cen(), [center, center], atol=1e-12)
    npt.assert_allclose(
        obs.psf.jacobian.get_cen(),
        [(psf.shape[0] - 1) / 2 + 0.3, (psf.shape[1] - 1) / 2 - 0.2],
    )


def _phased_metacal(mode, shear, seed=3, n_epochs=4):
    """Noise-free multi-epoch metacal of one sheared galaxy at random sub-pixel
    phases. ``mode``: ``"centred"`` PSF stamps; ``"phased"`` PSF stamps at the
    galaxy's phase with ``psf_offsets``; ``"phased_unregistered"`` the same
    stamps without them."""
    from shapepipe.modules.ngmix_package.ngmix import (
        Postage_stamp,
        do_ngmix_metacal,
        get_prior,
    )

    scale, n, sig = 0.187, 51, 1e-3
    rs = np.random.RandomState(seed)
    psf = galsim.Moffat(beta=2.5, fwhm=0.5).shear(g1=0.02, g2=-0.01)
    gal = galsim.Exponential(half_light_radius=0.3, flux=1e4).shear(g1=shear)
    obj = galsim.Convolve(gal, psf)
    stamp = Postage_stamp()
    for dy, dx in rs.uniform(-0.5, 0.5, (n_epochs, 2)):
        psf_shift = (0.0, 0.0) if mode == "centred" else (dx, dy)
        psf_im = psf.drawImage(nx=n, ny=n, scale=scale, offset=psf_shift).array
        stamp.gals.append(
            obj.drawImage(nx=n, ny=n, scale=scale, offset=(dx, dy)).array
            + rs.normal(0, sig, (n, n))
        )
        stamp.psfs.append(psf_im / psf_im.sum())
        stamp.weights.append(np.full((n, n), 1 / sig**2))
        stamp.flags.append(np.zeros((n, n), dtype=np.int32))
        stamp.jacobs.append(galsim.PixelScale(scale).jacobian())
        stamp.offsets.append(np.array([dy, dx]))
        stamp.psf_offsets.append(
            np.array([dy, dx]) if mode == "phased" else None
        )
    rng = np.random.RandomState(seed + 7)
    res = do_ngmix_metacal(stamp, get_prior(scale, rng), rng).resdict
    return res["noshear"]["g"][0], res["noshear"]["T"]


def test_phased_psf_stamps_register_like_centred_ones():
    """With the true PSF, phase-rendered stamps and their ``psf_offsets``
    measure the same shape and size as centred stamps; the same stamps without
    the offsets misregister the epochs and inflate the size (the bias seen in
    the shapepipe#989 simulations)."""
    d = {
        mode: [_phased_metacal(mode, s) for s in (+0.02, -0.02)]
        for mode in ("centred", "phased", "phased_unregistered")
    }
    for (g_c, T_c), (g_p, T_p) in zip(d["centred"], d["phased"]):
        assert abs(g_p - g_c) < 2e-4
        assert abs(T_p / T_c - 1) < 2e-3
    T_c, T_u = d["centred"][0][1], d["phased_unregistered"][0][1]
    assert T_u / T_c > 1.03
