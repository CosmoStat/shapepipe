"""Defect fill and the epoch cuts (ngmix module).

A defect is a stamp pixel with a nonzero flag, zero exposure weight
(off-tile pixels included) or an invalid background RMS. Before metacal,
:func:`prepare_ngmix_weights` gives every defect weight 0 and fills it the
same way whatever ``BLEND_HANDLING`` is: short defect runs take an
interpolant of the kept pixels around them, and the rest take noise at the
background RMS. Under ``DEFECT_FILL = "noise"`` every defect takes
noise. Under uberseg, pixels on the neighbour side only lose their
weight, and their image values stay raw. The per-epoch cuts in
:func:`prepare_postage_stamps` act on the same defect set: the
masked-fraction cut counts it, and the footprint cut rejects any overlap
with the object's own ISO footprint, independent of fill. The tile VIGNET's -1e30 neighbour markers are not defects: noisefill
zero-weights and noise-fills them, uberseg ignores them, and the epoch cuts
never count them.

Pixels beside missing light also lose their weight
(``MISSING_LIGHT_REACH``); one test covers that, and the others switch it off
to see the defect set alone.
"""

import re
from pathlib import Path
from types import SimpleNamespace

import galsim
import numpy as np
import numpy.testing as npt
import pytest
from astropy.io import fits
from astropy.wcs import WCS
from hypothesis import given, settings
from hypothesis import strategies as st
from sqlitedict import SqliteDict
from shapepipe.modules.ngmix_package import ngmix as ngmix_module

from shapepipe.modules.ngmix_package.defect_interpolation import (
    fourfold,
    interpolable_defects,
    interpolate_defects,
)
from shapepipe.modules.ngmix_package.ngmix import (
    COSMIC_RAY,
    DEFECT_WEIGHTINGS,
    EPOCH_MASKED_FRACTION_CUT,
    Ngmix,
    defect_mask,
    make_ngmix_observation,
    prepare_ngmix_weights,
    prepare_postage_stamps,
    uberseg_mask,
)


@pytest.fixture(autouse=True, scope="module")
def no_reach():
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(ngmix_module, "MISSING_LIGHT_REACH", 0)
        yield


# --- prepare_ngmix_weights: no weight beside missing light ------------------

def test_pixels_beside_missing_light_have_no_weight(monkeypatch):
    """The weight is zero within the reach of the stamp's border, of the CCD's
    edge and of a noise-filled hole, whose pixels keep their light. A column
    that is interpolated loses its own weight only."""
    reach, n = 6, 51
    monkeypatch.setattr(ngmix_module, "MISSING_LIGHT_REACH", reach)
    gal = np.random.default_rng(3).normal(size=(n, n))
    weight, flag = np.ones((n, n)), np.zeros((n, n), dtype=np.int32)
    weight[:, 44:] = 0.0
    flag[12:19, 12:19] = 1
    flag[:, 30] = 1
    gal_out, w_out, _ = prepare_ngmix_weights(
        gal, weight, flag, np.random.RandomState(0), bkg_rms=np.ones((n, n)),
        blend_handling="none", defect_weighting="hole",
    )
    rows, cols = np.indices((n, n))
    border = np.minimum.reduce([rows, cols, n - 1 - rows, n - 1 - cols]) + 1
    hole = np.hypot(
        np.maximum(np.maximum(12 - rows, rows - 18), 0),
        np.maximum(np.maximum(12 - cols, cols - 18), 0),
    )
    zero = np.minimum.reduce([border, 44 - cols, hole]) <= reach
    npt.assert_array_equal(w_out == 0.0, zero | (cols == 30))
    beside = zero & (weight > 0) & (flag == 0)
    npt.assert_array_equal(gal_out[beside], gal[beside])


# --- prepare_ngmix_weights: the filled set is the defect set ---------------

@st.composite
def defect_stamps(draw):
    """Square stamp with random flagged, zero-weight and bad-RMS pixels."""
    n = draw(st.integers(min_value=5, max_value=21))
    pixels = st.lists(
        st.tuples(st.integers(0, n - 1), st.integers(0, n - 1)), max_size=n
    )
    weight = np.ones((n, n))
    flag = np.zeros((n, n), dtype=np.int32)
    bkg_rms = np.ones((n, n))
    for i, j in draw(pixels):
        weight[i, j] = 0.0
    for i, j in draw(pixels):
        flag[i, j] = draw(st.sampled_from([1, 2, 2**10]))
    for i, j in draw(pixels):
        bkg_rms[i, j] = draw(st.sampled_from([0.0, -1.0, np.nan, np.inf]))
    # Unit-noise sky with raw defect values far above it, so a filled pixel
    # is unambiguous and a leaked raw value is obvious.
    seed = draw(st.integers(0, 2**31 - 1))
    gal = np.random.RandomState(seed).normal(size=(n, n))
    valid_rms = np.isfinite(bkg_rms) & (bkg_rms > 0)
    defect = (weight == 0) | (flag != 0) | ~valid_rms
    gal[defect] = 1.0e6
    return gal, weight, flag, bkg_rms


def _uberseg_seg(n):
    """Central object on the centre pixel, neighbour footprint in a corner."""
    seg = np.zeros((n, n), dtype=np.int32)
    seg[n // 2, n // 2] = 1
    seg[:2, :2] = 2
    return seg


@given(
    stamp=defect_stamps(),
    blend_handling=st.sampled_from(["noisefill", "uberseg"]),
    seed=st.integers(0, 2**31 - 1),
)
@settings(deadline=None)
def test_filled_set_is_the_defect_set(stamp, blend_handling, seed):
    """Filled pixels are exactly the defects (flag, zero weight, bad RMS),
    and no raw defect value survives. Every other pixel keeps its raw value,
    under either BLEND_HANDLING. The weight is zero on the defects, on the
    quarter-turn copies of the interpolated ones, and under uberseg on the
    neighbour side; those copies and the neighbour side keep their light.

    Failure modes:
    * a defect source (flag, zero weight, bad RMS) is left out of the fill;
    * the filled set grows beyond the defects (for example symmetrized);
    * the zero-weight set is not the defects plus the interpolated pixels'
      quarter turns (and the uberseg neighbour side);
    * the fill is skipped under uberseg;
    * neighbour-side pixels are filled.
    """
    gal, weight, flag, bkg_rms = stamp
    n = gal.shape[0]
    kwargs = (
        dict(seg=_uberseg_seg(n), object_number=1, dilate_neighbour=1)
        if blend_handling == "uberseg"
        else {}
    )

    gal_out, w_out, _ = prepare_ngmix_weights(
        gal, weight, flag, np.random.RandomState(seed), bkg_rms=bkg_rms,
        blend_handling=blend_handling, **kwargs,
    )

    defect = (
        (weight == 0) | (flag != 0) | ~(np.isfinite(bkg_rms) & (bkg_rms > 0))
    )
    if defect.all():
        return  # fully masked: no clean pixel left to set the noise level
    filled = gal_out != gal
    npt.assert_array_equal(filled, defect, "filled set is not the defect set")
    assert np.all(np.abs(gal_out[filled]) < 100.0), "a raw defect value leaks"
    neighbour = (
        uberseg_mask(kwargs["seg"], 1, dilate_neighbour=1)
        if blend_handling == "uberseg"
        else np.zeros((n, n), dtype=bool)
    )
    # Neighbour pixels that are not defects keep their raw values
    # (filled-set equality above).
    zero = defect | neighbour | fourfold(interpolable_defects(defect))
    npt.assert_array_equal(w_out == 0.0, zero)
    npt.assert_array_equal(w_out[~zero], 1.0)


def test_uberseg_defect_in_neighbour_region_is_filled():
    """A defect pixel that also lies on the neighbour side is filled.

    Failure mode: the fill is restricted to pixels uberseg keeps, so a raw bad
    pixel on the neighbour side still reaches metacal.
    """
    n = 21
    gal = 1.0e3 + np.arange(n * n, dtype=float).reshape(n, n)
    weight = np.ones((n, n))
    flag = np.zeros((n, n), dtype=np.int32)
    flag[1, 1] = 1  # inside the neighbour footprint
    gal[1, 1] = 1.0e6
    gal_out, w_out, _ = prepare_ngmix_weights(
        gal, weight, flag, np.random.RandomState(0), bkg_rms=np.ones((n, n)),
        blend_handling="uberseg", seg=_uberseg_seg(n), object_number=1,
    )
    assert w_out[1, 1] == 0.0 and gal_out[1, 1] != gal[1, 1]
    # A neighbour-side pixel that is not a defect: zero weight, raw value.
    assert w_out[0, 3] == 0.0 and gal_out[0, 3] == gal[0, 3]


def test_committed_blend_handling_fills_defects():
    """The committed universe's blend_handling is the workflow's default,
    and under it every defect is zero-weighted and filled exactly as under
    noisefill: the fill does not depend on the blend handling.

    Failure mode: the committed blend handling skips or changes the defect
    fill, so the record claims a fill the default campaign does not run
    (raw defects, which astra excludes, reaching metacal).
    """
    from tests.helpers.decisions import _resolve_universe, load_yaml

    repo = Path(__file__).resolve().parents[2]
    record = load_yaml(repo / "astra.yaml")
    decisions = _resolve_universe(record["universes"], "committed")
    blend_handling = decisions["shape_measurement.blend_handling"]
    assert blend_handling in ngmix_module.BLEND_HANDLINGS
    workflow = load_yaml(repo / "workflow" / "config.yaml")
    assert workflow["blend_handling"] == blend_handling

    n = 21
    gal = 1.0e3 + np.random.default_rng(1).normal(0.0, 1.0, (n, n))
    weight = np.ones((n, n))
    flag = np.zeros((n, n), dtype=np.int32)
    flag[3, 15] = 1
    flag[10, 2:9] = 2**10
    weight[17, 9] = 0.0
    defect = (weight == 0) | (flag != 0)
    kwargs = (
        dict(seg=_uberseg_seg(n), object_number=1)
        if blend_handling == "uberseg"
        else {}
    )
    gal_out, w_out, _ = prepare_ngmix_weights(
        gal, weight, flag, np.random.RandomState(0), bkg_rms=np.ones((n, n)),
        blend_handling=blend_handling, **kwargs,
    )
    ref_out, ref_w, _ = prepare_ngmix_weights(
        gal, weight, flag, np.random.RandomState(0), bkg_rms=np.ones((n, n)),
    )
    assert np.all(w_out[defect] == 0.0)
    assert np.all(gal_out[defect] != gal[defect]), "defects are left raw"
    npt.assert_array_equal(gal_out[defect], ref_out[defect])


# --- prepare_postage_stamps: the fraction cut counts the defect set --------

N_STAMP = 51
RA, DEC = 150.0, 2.0
# The object's own registered footprint (label 1) on every epoch: a disk of
# radius 6 px, so D0 rejects defects on it and keeps those beside it.
_FOOTPRINT = (
    ngmix_module.centre_distance((N_STAMP, N_STAMP)) <= 6
).astype(np.int32)


def _fake_inputs(epochs):
    """Minimal vignet / tile-catalogue stand-ins for prepare_postage_stamps.

    ``epochs`` maps ``"<exp>-<ccd>"`` to ``(flag, weight)`` or
    ``(flag, weight, bkg_rms)``. Returns ``(vignet, tile_cat, psf_obj,
    gal_obj)``.
    """
    rng = np.random.default_rng(1)
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crval = [RA, DEC]
    wcs.wcs.crpix = [N_STAMP / 2, N_STAMP / 2]
    wcs.wcs.cdelt = [-0.187 / 3600, 0.187 / 3600]
    header = fits.Header({"FSCALE": 1.0}).tostring()

    def per_epoch(make):
        return {k: {"VIGNET": make(k)} for k in epochs}

    with_rms = any(len(v) == 3 for v in epochs.values())
    psf_obj = per_epoch(lambda k: np.ones((N_STAMP, N_STAMP)))
    gal_obj = per_epoch(lambda k: rng.normal(0.0, 1.0, (N_STAMP, N_STAMP)))
    for epoch in gal_obj.values():
        epoch["OFFSET"] = np.zeros(2)
        epoch["SEG_VIGNET"] = _FOOTPRINT.copy()
        epoch["NEIGHBOUR"] = np.zeros((N_STAMP, N_STAMP), dtype=bool)
        epoch["OFF_TILE"] = np.zeros((N_STAMP, N_STAMP), dtype=bool)
    vignet = SimpleNamespace(
        gal_vign_cat={"1": gal_obj},
        bkg_vign_cat=None,
        bkg_rms_vign_cat=(
            {"1": per_epoch(
                lambda k: epochs[k][2] if len(epochs[k]) == 3
                else np.ones((N_STAMP, N_STAMP))
            )}
            if with_rms
            else None
        ),
        flag_vign_cat={"1": per_epoch(lambda k: epochs[k][0])},
        weight_vign_cat={"1": per_epoch(lambda k: epochs[k][1])},
        f_wcs_file={
            k.split("-")[0]: {
                int(k.split("-")[1]): {"WCS": wcs, "header": header}
            }
            for k in epochs
        },
    )
    tile_cat = SimpleNamespace(
        seg=_FOOTPRINT[None], ra=np.array([RA]), dec=np.array([DEC]),
        box_rank=np.zeros(1, dtype=int),
    )
    return vignet, tile_cat, psf_obj, gal_obj


def _two_sided_band(width):
    """Mask of ``width`` columns on each side of the stamp, far from the
    centre (at least 23 px for width 3)."""
    band = np.zeros((N_STAMP, N_STAMP), dtype=bool)
    band[:, :width] = True
    band[:, -width:] = True
    return band


def _epochs():
    """A clean epoch and four masked ones, all defects far from the centre.

    * band5: 5 flagged columns on one side, 9.8% (35% with its quarter turns);
    * flag6: 2 x 3 flagged columns, 11.8%;
    * dead6: the same columns at zero weight, no flags;
    * rms6: the same columns with an invalid background RMS.
    """
    clean = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    ones = np.ones((N_STAMP, N_STAMP))
    band5 = clean.copy()
    band5[:, -5:] = 1
    two = _two_sided_band(3)
    dead = ones.copy()
    dead[two] = 0.0
    rms = ones.copy()
    rms[two] = np.nan
    return {
        "2100001-10": (clean, ones),
        "2100002-11": (band5, ones),
        "2100003-12": (two.astype(np.int32), ones),
        "2100004-13": (clean.copy(), dead),
        "2100005-14": (clean.copy(), ones, rms),
    }


def _surviving(epochs, **kwargs):
    vignet, tile_cat, psf_obj, gal_obj = _fake_inputs(epochs)
    stamp = prepare_postage_stamps(
        vignet, 1, 0, tile_cat, bkg_sub=False,
        psf_obj=psf_obj, gal_obj=gal_obj, **kwargs,
    )
    names = {id(v[0]): name for name, v in epochs.items()}
    return sorted(names[id(flag)] for flag in stamp.flags)


def test_epoch_cut_counts_the_defect_set():
    """At the 10% cut, the three 11.8% epochs are dropped, whichever defect
    source masks them, and the 9.8% band survives.

    Failure modes: the cut counts flags only (keeps dead6 and rms6), omits
    one defect source, or counts a symmetrized set (drops band5); in each
    case the cut disagrees with the set that is zero-weighted and filled
    (epoch-cut-on-defect-mask).
    """
    epochs = _epochs()
    fractions = [
        defect_mask(weight, flag, *rms).mean()
        for flag, weight, *rms in epochs.values()
    ]
    assert fractions[1] <= EPOCH_MASKED_FRACTION_CUT < min(fractions[2:])
    assert _surviving(epochs) == ["2100001-10", "2100002-11"]


# --- prepare_postage_stamps: the footprint-touch cut -----------------------

def _veto_epochs():
    """Defects beside and on a 6-px footprint, below the fraction cut.

    The columns and pixel interpolate; the 5-px bleeds take noise.
    """
    centre = N_STAMP // 2
    ri, rn = 7, 13
    clean = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    ones = np.ones((N_STAMP, N_STAMP))
    column_at, column_inside, pixel, wide_at, wide_far = (
        clean.copy() for _ in range(5)
    )
    column_at[:, centre + ri] = 1
    column_inside[:, centre + ri - 1] = 1
    pixel[centre, centre + 9] = 1
    wide_at[:, centre + ri - 1:centre + ri + 4] = 1
    wide_far[:, centre + rn:centre + rn + 5] = 1
    return {
        "2100001-10": (clean, ones),
        "2100002-11": (column_at, ones),
        "2100003-12": (column_inside, ones),
        "2100004-13": (pixel, ones),
        "2100005-14": (wide_at, ones),
        "2100006-15": (wide_far, ones),
    }


def test_footprint_touch_rejects_both_fills():
    """Both fills reject overlap; adjacent defects and distant ones survive."""
    assert _surviving(_veto_epochs()) == [
        "2100001-10", "2100002-11", "2100004-13", "2100006-15"
    ]


def test_footprint_cut_is_independent_of_fill():
    """Noise-only filling selects the same epochs as interpolation."""
    assert _surviving(_veto_epochs(), defect_fill="noise") == [
        "2100001-10", "2100002-11", "2100004-13", "2100006-15"
    ]


# --- prepare_postage_stamps: per-epoch OFFSET ------------------------------

def test_each_surviving_epoch_carries_its_own_offset():
    """``stamp.offsets`` holds each surviving epoch's vignette OFFSET, in the
    order of ``stamp.flags``.

    Failure mode: the offset is dropped or read from another epoch, so the
    default "wcs" centroid raises or puts the Jacobian origin off the object.
    """
    clean = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    ones = np.ones((N_STAMP, N_STAMP))
    epochs = {f"210000{i}-1{i}": (clean.copy(), ones) for i in range(3)}
    vignet, tile_cat, psf_obj, gal_obj = _fake_inputs(epochs)
    del vignet.gal_vign_cat  # OFFSET must come from the supplied gal_obj.
    for i, name in enumerate(epochs):
        gal_obj[name]["OFFSET"] = np.array([0.1 * i, -0.1 * i])
    stamp = prepare_postage_stamps(
        vignet, 1, 0, tile_cat, bkg_sub=False,
        psf_obj=psf_obj, gal_obj=gal_obj,
    )
    names = {id(flag): name for name, (flag, _) in epochs.items()}
    assert len(stamp.offsets) == len(stamp.flags) == 3
    for flag, offset in zip(stamp.flags, stamp.offsets):
        npt.assert_array_equal(offset, gal_obj[names[id(flag)]]["OFFSET"])


# --- Ngmix.process: the per-tile epoch-cut tally ---------------------------

class _RecordingLogger:
    def __init__(self):
        self.messages = []

    def info(self, msg, *_args, **_kwargs):
        self.messages.append(msg)

    warning = error = info


def test_process_logs_the_epoch_cut_tally(tmp_path, monkeypatch):
    """One tile, four objects; the end-of-tile line counts each cut's drops.

    * object 1: clean, 18-column edge band, defect 3 px from the centre -> one
      epoch each for considered, masked_fraction, footprint_defect; survives.
    * object 2: edge band and central defect -> both epochs dropped; emptied.
    * object 3: one all-zero stamp, skipped before the cuts -> not considered,
      and not emptied by the cuts.
    * object 4: no PSF ('empty') -> never reaches the cuts.

    Failure modes: a cut's drops are not counted or land in the wrong
    counter; epochs skipped before the cuts are counted as considered; an
    object with no epoch at all is reported as emptied by the cuts; counts
    from one object overwrite another's.
    """
    centre = N_STAMP // 2
    clean = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    ones = np.ones((N_STAMP, N_STAMP))
    wide18, near = clean.copy(), clean.copy()
    wide18[:, -18:] = 1
    near[centre, centre + 3] = 1
    objects = {
        1: {"2100001-10": (clean, ones), "2100002-11": (wide18, ones),
            "2100003-12": (near, ones)},
        2: {"2100004-13": (wide18.copy(), ones),
            "2100005-14": (near.copy(), ones)},
        3: {"2100006-15": (clean.copy(), ones)},
    }
    stores = {}
    for obj_id, epochs in objects.items():
        vignet, _, psf_obj, gal_obj = _fake_inputs(epochs)
        if obj_id == 3:
            gal_obj["2100006-15"]["VIGNET"] = np.zeros((N_STAMP, N_STAMP))
        stores[obj_id] = (vignet, psf_obj, gal_obj)
    vignet = SimpleNamespace(
        bkg_vign_cat=None,
        bkg_rms_vign_cat=None,
        psf_vign_cat={
            "4": "empty", **{str(i): s[1] for i, s in stores.items()}
        },
        gal_vign_cat={
            "4": "empty", **{str(i): s[2] for i, s in stores.items()}
        },
        flag_vign_cat={
            str(i): s[0].flag_vign_cat["1"] for i, s in stores.items()
        },
        weight_vign_cat={
            str(i): s[0].weight_vign_cat["1"] for i, s in stores.items()
        },
        f_wcs_file={
            k: v for s in stores.values() for k, v in s[0].f_wcs_file.items()
        },
        close=lambda: None,
    )
    tile_cat = SimpleNamespace(
        obj_id=np.array([1, 2, 3, 4]), ra=np.full(4, RA), dec=np.full(4, DEC),
        box_rank=np.arange(4),
        vign=None, seg=np.stack([
            (ngmix_module.centre_distance((N_STAMP, N_STAMP)) <= 6) * i
            for i in (1, 2, 3, 4)
        ]), flux=None,
    )

    paths = [tmp_path / f"{name}.sqlite" for name in
             ("gal", "psf", "weight", "flag", "headers")]
    for path in paths:
        SqliteDict(str(path)).close()
    log = _RecordingLogger()
    ngmix = Ngmix(
        ["tile_cat.fits"] + [str(p) for p in paths[:4]],
        str(tmp_path), "-001-001", 30.0, str(paths[4]), log,
        bkg_sub=False,
    )
    ngmix._vignet_cat.close()
    ngmix._vignet_cat = vignet
    monkeypatch.setattr(ngmix_module, "Tile_cat", lambda *a, **k: tile_cat)

    def no_fit(*_args, **_kwargs):
        raise RuntimeError("metacal is not under test")

    monkeypatch.setattr(ngmix_module, "do_ngmix_metacal", no_fit)
    for method in ("compile_results", "save_results", "log_mean_ellipticity"):
        monkeypatch.setattr(Ngmix, method, lambda *_a, **_k: None)

    ngmix.process()

    lines = [m for m in log.messages if m.startswith("epoch cuts:")]
    assert len(lines) == 1, log.messages
    tally = dict(
        (k, int(v)) for k, v in re.findall(r"(\w+)=(\d+)", lines[0])
    )
    assert tally == dict(
        considered=5, masked_fraction=2, footprint_defect=2, failed=0,
        objects_emptied=1,
    ), lines[0]


# --- make_ngmix_observation: the HSM centroid reads the filled image -------

def test_hsm_centroid_ignores_raw_defect_values():
    """With ``centroid_source="hsm"``, the Jacobian origin lands on the
    object even when a flagged column a few pixels away holds a raw value
    ten times the object's peak.

    Failure mode: HSM measures the raw stamp, so the defect drags the centroid
    off the object (or HSM fails and falls back to the stamp centre).
    """
    import galsim

    n = 51
    centre = (n - 1) / 2
    d_row, d_col = 1.3, -0.7
    rows, cols = np.mgrid[:n, :n]
    gal = np.exp(
        -((rows - centre - d_row) ** 2 + (cols - centre - d_col) ** 2)
        / (2 * 2.0 ** 2)
    )
    flag = np.zeros((n, n), dtype=np.int32)
    flag[:, n // 2 + 6] = 1
    gal[flag != 0] = 10.0
    psf = np.exp(-((rows - centre) ** 2 + (cols - centre) ** 2) / 2.0)
    obs = make_ngmix_observation(
        gal, np.ones((n, n)), flag, psf / psf.sum(),
        galsim.PixelScale(0.1857).jacobian(), np.random.RandomState(0),
        bkg_rms=np.full((n, n), 1e-3), centroid_source="hsm",
    )
    row, col = obs.jacobian.get_cen()
    npt.assert_allclose(
        [row - centre, col - centre], [d_row, d_col], atol=0.05
    )


# --- Interpolated defects ---------------------------------------------------

def _hot_stamp():
    """A bright object with hot defects: a column and a finite 3-px bleed
    (interpolated), an edge band and a 5x5 blob (noise-filled)."""
    centre = N_STAMP // 2
    rows, cols = np.mgrid[:N_STAMP, :N_STAMP]
    gal = 1e3 * np.exp(
        -((rows - centre) ** 2 + (cols - centre) ** 2) / (2 * 3.0 ** 2)
    )
    flag = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    flag[:, centre + 8] = 1
    flag[centre - 5:centre + 6, centre - 11:centre - 8] = 1
    flag[:, :4] = 1
    flag[centre + 9:centre + 14, centre + 12:centre + 17] = 1
    gal[flag != 0] = 5e4
    return gal, np.ones((N_STAMP, N_STAMP)), flag


def _expected_masks(target, defect, defect_weighting):
    """The fill and the zero-weight set each DEFECT_WEIGHTING promises,
    written out independently of ``defect_weighting_masks``."""
    noisefilled = defect & ~target
    if defect_weighting == "des_y6":
        copy = interpolable_defects(np.rot90(target) & ~defect, defect)
        return target | copy, noisefilled
    zero = {
        "fourfold_zero": defect | fourfold(target),
        "hole": defect,
        "full": noisefilled,
    }[defect_weighting]
    return target, zero


@pytest.mark.parametrize("defect_weighting", DEFECT_WEIGHTINGS)
@pytest.mark.parametrize("blend_handling", ["noisefill", "uberseg"])
def test_interpolated_fill_and_its_weights(blend_handling, defect_weighting):
    """Short defect runs take the interpolant of the clean image; other
    defects take noise. Under fourfold_zero the weight is zero on the
    defects and on the quarter-turn orbit of the interpolated pixels, whose
    light stays; under hole on the defects; under full and des_y6 only on
    the noise-filled ones. des_y6 also interpolates the clean quarter-turn
    (k=1) copies of the interpolated pixels, at full weight. The uberseg
    neighbour side stays at weight 0 under every option. The metacal noise
    image is interpolated by the same operator in fixnoise's quarter-turned
    frame.

    Failure modes: the orbit is not zero-weighted under fourfold_zero (a
    one-sided hole in the likelihood biases c), or its light is replaced;
    the copies are not interpolated under des_y6, or a noise-filled pixel
    is; an interpolated pixel on the neighbour side gets weight; wide
    defects or edge bands are extrapolated; raw defect values leak; the
    noise image is interpolated in the detector frame
    (noise-image-in-the-fixnoise-frame).
    """
    gal, weight, flag = _hot_stamp()
    defect = flag != 0
    target = interpolable_defects(defect)
    assert target.any() and (defect & ~target).any()
    kwargs = (
        dict(seg=_uberseg_seg(N_STAMP), object_number=1, dilate_neighbour=1)
        if blend_handling == "uberseg"
        else {}
    )
    gal_out, w_out, noise_out = prepare_ngmix_weights(
        gal, weight, flag, np.random.RandomState(4),
        bkg_rms=np.ones((N_STAMP, N_STAMP)), blend_handling=blend_handling,
        defect_weighting=defect_weighting, **kwargs,
    )

    neighbour = (
        uberseg_mask(kwargs["seg"], 1, dilate_neighbour=1)
        if kwargs else np.zeros_like(defect)
    )
    fill, zero = _expected_masks(target, defect, defect_weighting)
    if defect_weighting == "des_y6":
        assert (fill & ~defect).any()
    npt.assert_array_equal(w_out == 0.0, zero | neighbour)
    npt.assert_array_equal(w_out[~(zero | neighbour)], 1.0)
    kept = ~defect & ~fill
    npt.assert_array_equal(gal_out[kept], gal[kept])
    expected = interpolate_defects(gal[None], defect | fill, fill)[0]
    npt.assert_allclose(gal_out[fill], expected[fill], rtol=1e-5)
    assert np.all(np.abs(gal_out[defect & ~target]) < 10.0)
    turned = np.rot90(noise_out)
    refilled = interpolate_defects(turned[None], defect | fill, fill)[0]
    npt.assert_allclose(turned[fill], refilled[fill], atol=1e-5)


@pytest.mark.parametrize("defect_weighting", DEFECT_WEIGHTINGS)
def test_noise_fill_interpolates_nothing(defect_weighting):
    """Under ``defect_fill="noise"`` every defect pixel takes the fill noise
    and only the defects lose weight, whatever ``defect_weighting`` is: no
    pixel is interpolated, so the image's clean pixels and the metacal noise
    image are the raw realisations. ``"interpolate"`` is the default.

    Failure modes: a short run is still interpolated, or its quarter turns
    lose weight; a raw defect value leaks; an unknown fill is accepted
    (fill-option).
    """
    gal, weight, flag = _hot_stamp()
    defect = flag != 0

    def run(**kwargs):
        return prepare_ngmix_weights(
            gal, weight, flag, np.random.RandomState(4),
            bkg_rms=np.ones((N_STAMP, N_STAMP)),
            defect_weighting=defect_weighting, **kwargs,
        )

    gal_out, w_out, noise_out = run(defect_fill="noise")
    rng = np.random.RandomState(4)
    noise_img, fill_noise = (rng.standard_normal(gal.shape) for _ in "ab")
    npt.assert_array_equal(w_out == 0.0, defect)
    npt.assert_array_equal(gal_out[~defect], gal[~defect])
    npt.assert_array_equal(gal_out[defect], fill_noise[defect])
    npt.assert_array_equal(noise_out, noise_img)

    default = run()
    for got, want in zip(run(defect_fill="interpolate"), default):
        npt.assert_array_equal(got, want)
    assert not np.array_equal(default[0][defect], fill_noise[defect])
    with pytest.raises(ValueError, match="DEFECT_FILL"):
        run(defect_fill="zero")


@pytest.mark.parametrize("band", [1, 2, 4])
def test_des_y6_copy_in_a_corner_of_the_clean_region_keeps_its_light(band):
    """An isolated defect whose quarter-turn copy lands where the top edge
    band meets the stamp's right edge: under des_y6 the copy has no clean
    pixel beyond the band or the stamp edge, so the interpolant cannot
    reach it and it keeps its light; the defect itself is interpolated.

    Failure mode: the copy is interpolated anyway, the interpolant is NaN
    there and prepare_ngmix_weights raises, dropping every epoch of the
    object.
    """
    n = N_STAMP
    flag = np.zeros((n, n), dtype=np.int32)
    flag[:band] = 1
    flag[n - 1, n - 1 - band] = 1
    gal = np.random.RandomState(1).normal(size=(n, n))
    gal_out, w_out, _ = prepare_ngmix_weights(
        gal, np.ones((n, n)), flag, np.random.RandomState(4),
        bkg_rms=np.ones((n, n)), defect_weighting="des_y6",
    )
    corner = (band, n - 1)
    assert np.rot90(flag != 0)[corner] and flag[corner] == 0
    assert gal_out[corner] == gal[corner]
    assert w_out[corner] == 1.0
    assert np.all(np.isfinite(gal_out))
    assert gal_out[n - 1, n - 1 - band] != gal[n - 1, n - 1 - band]


def test_fixnoise_turns_the_noise_image_k1_then_k3():
    """ngmix's fixnoise adds np.rot90(sheared(np.rot90(noise, 1)), 3) to
    each sheared image: with an asymmetric noise image, the fixnoise output
    minus the plain metacal output is exactly that.

    Failure mode: an ngmix release changes the turn (k=3 first, or none),
    and the noise image prepare_ngmix_weights interpolates in the k=1 frame
    no longer lines up with the science image's interpolated pixels
    (noise-image-in-the-fixnoise-frame).
    """
    from ngmix import DiagonalJacobian, Observation
    from ngmix.metacal import get_all_metacal

    n = 33
    rows, cols = np.indices((n, n)) - (n - 1) / 2
    psf_image = np.exp(-(rows ** 2 + cols ** 2) / (2 * 2.0 ** 2))
    psf_image /= psf_image.sum()
    galaxy = 100 * np.exp(-(rows ** 2 + cols ** 2) / (2 * 3.0 ** 2))
    jacobian = DiagonalJacobian(row=(n - 1) / 2, col=(n - 1) / 2, scale=0.2)
    noise = np.random.RandomState(3).normal(size=(n, n))
    noise[:, 20] += 5.0

    def metacal(image, noise_image=None):
        obs = Observation(
            image, weight=np.ones((n, n)), jacobian=jacobian,
            psf=Observation(psf_image, jacobian=jacobian), noise=noise_image,
        )
        return get_all_metacal(
            obs, psf="gauss", types=["noshear", "1p"],
            fixnoise=noise_image is not None, use_noise_image=True,
            rng=np.random.RandomState(0),
        )

    fixed = metacal(galaxy, noise)
    plain = metacal(galaxy)
    turned = metacal(np.rot90(noise, 1).copy())
    for t in ("noshear", "1p"):
        added = fixed[t].image - plain[t].image
        npt.assert_allclose(added, np.rot90(turned[t].image, 3), atol=1e-9)
        assert not np.allclose(added, np.rot90(turned[t].image, 1))


def test_defect_diagnostics_summarise_the_kept_epochs():
    """Over the epochs the veto keeps, ``n_epoch_interp`` counts those with
    an interpolated pixel and the two distances are the nearest
    interpolated and noise-filled defect pixels to the stamp centre; an
    object without either has -1.

    Failure modes: a vetoed epoch is counted; noise-filled and interpolated
    pixels are swapped; the sentinel is 0, a valid distance
    (defect-diagnostic-columns).
    """
    vignet, tile_cat, psf_obj, gal_obj = _fake_inputs(_veto_epochs())
    stamp = prepare_postage_stamps(
        vignet, 1, 0, tile_cat, bkg_sub=False,
        psf_obj=psf_obj, gal_obj=gal_obj,
    )
    assert stamp.defect_diagnostics() == {
        "n_epoch_interp": 2,
        "imaflags_iso": 0, "n_epoch_interp_iso": 0,
        "min_dist_interp": 7.0,
        "min_dist_noisefill": 13.0,
    }
    clean = {"2100001-10": _veto_epochs()["2100001-10"]}
    vignet, tile_cat, psf_obj, gal_obj = _fake_inputs(clean)
    stamp = prepare_postage_stamps(
        vignet, 1, 0, tile_cat, bkg_sub=False,
        psf_obj=psf_obj, gal_obj=gal_obj,
    )
    assert stamp.defect_diagnostics() == {
        "imaflags_iso": 0, "n_epoch_interp_iso": 0,
        "n_epoch_interp": 0, "min_dist_interp": -1.0,
        "min_dist_noisefill": -1.0,
    }


# --- The tile VIGNET's -1e30 neighbour markers are not defects -------------
#
# The tile VIGNET carries -1e30 on the footprints of other detections. Every
# epoch shares that tile stamp, so a marker counted as a defect would drop
# every epoch of an object whose stamp contains that neighbour. The
# markers are their own per-epoch mask (``stamp.neighbours``): noisefill
# zero-weights and noise-fills them, uberseg ignores them, and the epoch cuts
# never read them.

_MARKER = -1.0e30
_CENTRE = N_STAMP // 2
# Flipped (ccd < 18) and unflipped (ccd >= 18) MegaCam CCDs.
_MARKER_EPOCH_NAMES = ["2100001-10", "2100002-20", "2100003-11"]


def _tile_with_neighbour(columns_from=_CENTRE + 3, rows=(_CENTRE - 2,
                                                         _CENTRE + 3)):
    """Tile VIGNET with a -1e30 neighbour footprint whose nearest pixel is
    3 px from the stamp centre. The footprint is off-centre, so the MegaCam
    flip moves it."""
    tile = np.random.default_rng(5).normal(0.0, 1.0, (N_STAMP, N_STAMP))
    tile[rows[0]:rows[1], columns_from:columns_from + 6] = _MARKER
    return tile


def _marker_stamp(tile, epochs=None, **kwargs):
    """Run prepare_postage_stamps on defect-free epochs under ``tile``."""
    clean = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    ones = np.ones((N_STAMP, N_STAMP))
    if epochs is None:
        epochs = {name: (clean.copy(), ones) for name in _MARKER_EPOCH_NAMES}
    vignet, tile_cat, psf_obj, gal_obj = _fake_inputs(epochs)
    _put_categories(gal_obj, tile)
    stamp = prepare_postage_stamps(
        vignet, 1, 0, tile_cat, bkg_sub=False,
        psf_obj=psf_obj, gal_obj=gal_obj, **kwargs,
    )
    return stamp, epochs, gal_obj


def split_tile_markers(tile, seg=None, object_number=1):
    """Neighbour and off-tile maps described by a -1e30-marked stamp.

    Fixture shorthand: whole marked rows and columns running in from the
    stamp border are off-tile; the other markers are neighbours, restricted
    to foreign labels when ``seg`` is given.
    """
    marker = tile == _MARKER

    def border_runs(full):
        return (np.logical_and.accumulate(full)
                | np.logical_and.accumulate(full[::-1])[::-1])

    off_tile = (border_runs(marker.all(axis=1))[:, None]
                | border_runs(marker.all(axis=0))[None, :])
    neighbour = marker & ~off_tile
    if seg is not None:
        neighbour &= (seg != 0) & (seg != object_number)
    return neighbour, off_tile


def _put_categories(gal_obj, tile, seg=None):
    """Write the marker geometry into each epoch's registered categories,
    rotated for the flipped CCDs so epochs differ, as registration makes
    them differ."""
    neighbour, off_tile = split_tile_markers(tile, seg)
    if seg is None:
        seg = np.where(neighbour, 2, _FOOTPRINT)
    for name, epoch in gal_obj.items():
        ccd = int(name.split("-")[1])
        epoch["NEIGHBOUR"] = Ngmix.MegaCamFlip(neighbour, ccd)
        epoch["OFF_TILE"] = Ngmix.MegaCamFlip(off_tile, ccd)
        epoch["SEG_VIGNET"] = Ngmix.MegaCamFlip(seg, ccd)


def _expected_neighbours(tile, name):
    return Ngmix.MegaCamFlip(tile, int(name.split("-")[1])) == _MARKER


def test_neighbour_markers_near_the_centre_keep_every_epoch():
    """A neighbour footprint 3 px from the centre, and one covering 41% of
    the stamp, drop no epoch: the masked-fraction and footprint cuts
    count no marker.

    Failure mode: the markers are written into the flag stamp and counted as
    defects, so every epoch (they all share the tile VIGNET) is dropped by
    the veto or the fraction cut and the object loses its shape
    (neighbour-footprints-are-not-defects).
    """
    small = _tile_with_neighbour()
    # Large, but short of the stamp border: no row or column is entirely
    # marked, so it is a neighbour, not off-tile.
    large = _tile_with_neighbour()
    large[1:-1, _CENTRE + 3:-1] = _MARKER
    assert (large == _MARKER).mean() > EPOCH_MASKED_FRACTION_CUT
    for tile in (small, large):
        stamp, _, _ = _marker_stamp(tile)
        assert len(stamp.gals) == len(_MARKER_EPOCH_NAMES)
        assert stamp.epoch_cuts["considered"] == len(_MARKER_EPOCH_NAMES)
        assert stamp.epoch_cuts["masked_fraction"] == 0
        assert stamp.epoch_cuts["footprint_defect"] == 0


def test_neighbour_markers_are_their_own_per_epoch_mask():
    """``stamp.neighbours`` holds the MegaCam-flipped marker mask of each
    surviving epoch, and the flag stamps stay the exposure's own.

    Failure mode: the markers are merged into the flags, or the neighbour
    mask is not flipped with its epoch and lands on the wrong pixels.
    """
    tile = _tile_with_neighbour()
    stamp, epochs, _ = _marker_stamp(tile)
    names = {id(v[0]): name for name, v in epochs.items()}
    assert len(stamp.neighbours) == len(stamp.flags)
    for flag, neighbour in zip(stamp.flags, stamp.neighbours):
        name = names[id(flag)]
        npt.assert_array_equal(flag, 0)
        npt.assert_array_equal(neighbour, _expected_neighbours(tile, name))
    assert not np.array_equal(stamp.neighbours[0], stamp.neighbours[1])


def test_a_flagged_column_near_the_centre_is_still_vetoed():
    """With a neighbour footprint present, an epoch with a genuinely flagged
    column 3 px from the centre is still dropped, and only that epoch.

    Failure mode: handling the markers apart also exempts real defects from
    the footprint cut.
    """
    clean = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    ones = np.ones((N_STAMP, N_STAMP))
    column = clean.copy()
    column[:, _CENTRE - 3] = 1
    epochs = {
        "2100001-10": (clean, ones),
        "2100002-20": (column, ones),
        "2100003-11": (clean.copy(), ones),
    }
    stamp, _, _ = _marker_stamp(_tile_with_neighbour(), epochs)
    names = {id(v[0]): name for name, v in epochs.items()}
    assert sorted(names[id(f)] for f in stamp.flags) == [
        "2100001-10", "2100003-11"
    ]
    assert stamp.epoch_cuts["footprint_defect"] == 1
    assert stamp.epoch_cuts["masked_fraction"] == 0


def _stamp_epoch_weights(stamp, i, seed, **kwargs):
    return prepare_ngmix_weights(
        1.0e3 + stamp.gals[i], stamp.weights[i], stamp.flags[i],
        np.random.RandomState(seed), bkg_rms=stamp.bkg_rms[i],
        neighbour=stamp.neighbours[i], **kwargs,
    )


def test_noisefill_fills_exactly_the_marked_pixels():
    """Under noisefill, a defect-free epoch has zero weight and noise
    exactly on the marked neighbour pixels; every other pixel keeps its raw
    value and its weight.

    Failure mode: the neighbour markers are dropped with the flags, so
    noisefill retains neighbour light (noisefill-fills-footprints).
    """
    tile = _tile_with_neighbour()
    stamp, epochs, _ = _marker_stamp(tile)
    assert len(stamp.gals) == len(_MARKER_EPOCH_NAMES)
    for i in range(len(stamp.gals)):
        gal = 1.0e3 + stamp.gals[i]
        gal_out, w_out, _ = _stamp_epoch_weights(
            stamp, i, seed=i, blend_handling="noisefill",
        )
        neighbour = stamp.neighbours[i]
        assert neighbour.any()
        npt.assert_array_equal(gal_out != gal, neighbour)
        npt.assert_array_equal(w_out == 0.0, neighbour)
        assert np.all(np.abs(gal_out[neighbour]) < 10.0)


def test_uberseg_leaves_the_marked_pixels_raw():
    """Under uberseg, the markers mask nothing: with a seg map holding only
    the central object, a defect-free epoch keeps every pixel raw and
    weighted, marked or not.

    Failure mode: the markers reach the defect set or the fill, so uberseg
    noise-fills the neighbour's light instead of leaving it to the seg-based
    weight (uberseg-weights-footprints).
    """
    tile = _tile_with_neighbour()
    stamp, _, _ = _marker_stamp(tile)
    seg = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    seg[_CENTRE - 1:_CENTRE + 2, _CENTRE - 1:_CENTRE + 2] = 1
    assert len(stamp.gals) == len(_MARKER_EPOCH_NAMES)
    for i in range(len(stamp.gals)):
        gal = 1.0e3 + stamp.gals[i]
        gal_out, w_out, _ = _stamp_epoch_weights(
            stamp, i, seed=i, blend_handling="uberseg", seg=seg,
            object_number=1,
        )
        npt.assert_array_equal(gal_out, gal)
        assert np.all(w_out > 0.0)


def test_do_ngmix_metacal_threads_each_epochs_neighbour_mask(monkeypatch):
    """Each epoch's neighbour mask reaches make_ngmix_observation.

    Failure mode: the mask is built but never used, so noisefill silently
    stops filling neighbours.
    """
    tile = _tile_with_neighbour()
    stamp, _, _ = _marker_stamp(tile)
    assert len(stamp.gals) == len(_MARKER_EPOCH_NAMES)
    seen = []

    class _Stop(Exception):
        pass

    def fake_observation(*args, **kwargs):
        seen.append(kwargs["neighbour"])
        return object()

    def stop(*args, **kwargs):
        raise _Stop

    monkeypatch.setattr(
        ngmix_module, "make_ngmix_observation", fake_observation,
    )
    monkeypatch.setattr(ngmix_module, "make_runners", stop)
    monkeypatch.setattr(ngmix_module, "ObsList", list)
    with pytest.raises(_Stop):
        ngmix_module.do_ngmix_metacal(
            stamp, None, np.random.RandomState(0),
        )
    assert len(seen) == len(stamp.gals)
    for got, want in zip(seen, stamp.neighbours):
        assert got is want


# --- Neighbours are markers on another object's segmentation footprint -----
#
# Under MASK_TYPE CORRECT SExtractor also writes -1e30 over sub-MINAREA sky
# blobs and over fragments CLEAN merged into the object itself. The seg map
# labels those 0 and the object's own NUMBER, so they are not neighbours, and
# the epoch stamps hold real light there: they keep weight and image.

_OBJ = 1  # the object's NUMBER in _fake_inputs's stores


def _seg_marked_tile():
    """Tile VIGNET and SEG_VIGNET with four kinds of interior -1e30 marker.

    Returns ``(tile, seg, kinds)``: a neighbour footprint (label 7), a
    detection that left the catalogue (label -1), a fragment of the object
    itself (label ``_OBJ``) and a sky blob (label 0); ``kinds`` maps each
    name to its marker mask. All of them are off-centre, so the MegaCam flip
    moves them.
    """
    c = _CENTRE
    tile = _tile_with_neighbour()
    seg = np.zeros_like(tile, dtype=np.int32)
    yy, xx = np.mgrid[:N_STAMP, :N_STAMP]
    seg[(yy - c) ** 2 + (xx - c) ** 2 <= 9] = _OBJ
    kinds = {name: np.zeros_like(tile, dtype=bool) for name in
             ("neighbour", "departed", "own_fragment", "sky")}
    kinds["neighbour"][c - 2:c + 3, c + 3:c + 9] = True
    kinds["departed"][c - 12:c - 9, c - 12:c - 9] = True
    kinds["own_fragment"][c + 6:c + 9, c - 8:c - 5] = True
    kinds["sky"][c - 10:c - 8, c + 10] = True
    seg[kinds["neighbour"]] = 7
    seg[kinds["departed"]] = -1
    seg[kinds["own_fragment"]] = _OBJ
    for mask in kinds.values():
        tile[mask] = _MARKER
    return tile, seg, kinds


def _seg_marker_stamp(tile, seg, blend_handling="noisefill"):
    clean = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    ones = np.ones((N_STAMP, N_STAMP))
    epochs = {name: (clean.copy(), ones) for name in _MARKER_EPOCH_NAMES}
    vignet, tile_cat, psf_obj, gal_obj = _fake_inputs(epochs)
    tile_cat.seg = seg[np.newaxis]
    _put_categories(gal_obj, tile, seg)
    return prepare_postage_stamps(
        vignet, _OBJ, 0, tile_cat, bkg_sub=False,
        psf_obj=psf_obj, gal_obj=gal_obj, blend_handling=blend_handling,
    )


def test_noisefill_keeps_light_under_non_neighbour_markers():
    """Through prepare_postage_stamps, each epoch's neighbour mask is its
    flipped other-footprint markers; noisefill zero-weights and noise-fills
    those and keeps the weight and image of the object's own fragment and
    the sky blob.
    """
    tile, seg, kinds = _seg_marked_tile()
    stamp = _seg_marker_stamp(tile, seg)
    assert len(stamp.gals) == len(_MARKER_EPOCH_NAMES)
    for i, name in enumerate(stamp.epoch_names):
        ccd = int(name.split("-")[1])
        flip = lambda m: Ngmix.MegaCamFlip(m, ccd)
        npt.assert_array_equal(
            stamp.neighbours[i],
            flip(kinds["neighbour"] | kinds["departed"]),
        )
        gal, weight, _ = _stamp_epoch_weights(stamp, i, seed=3)
        kept = flip(kinds["own_fragment"] | kinds["sky"])
        assert np.all(weight[kept] > 0)
        npt.assert_array_equal(gal[kept], 1.0e3 + stamp.gals[i][kept])
        assert np.all(weight[stamp.neighbours[i]] == 0)


def test_uberseg_is_unchanged_by_seg_defined_neighbours():
    """Uberseg reads no marker, so defining neighbours by the seg map leaves
    every epoch's observation bit-identical: the same epochs survive, with
    the same image, weight and noise image. Noisefill does change.
    """
    tile, seg, _ = _seg_marked_tile()
    def observations(blend_handling, bare_markers=False):
        stamp = _seg_marker_stamp(tile, seg, blend_handling)
        if bare_markers:
            stamp.neighbours = [_expected_neighbours(tile, name)
                                for name in stamp.epoch_names]
        out = []
        for i in range(len(stamp.gals)):
            obs = make_ngmix_observation(
                1.0e3 + stamp.gals[i], stamp.weights[i], stamp.flags[i],
                stamp.psfs[i], stamp.jacobs[i], np.random.RandomState(i),
                bkg_rms=stamp.bkg_rms[i], offset=stamp.offsets[i],
                blend_handling=blend_handling, seg=stamp.segs[i],
                object_number=_OBJ, neighbour=stamp.neighbours[i],
            )
            out.append((obs.image, obs.weight, obs.noise))
        return stamp.epoch_names, out

    new = {b: observations(b) for b in ("uberseg", "noisefill")}
    old = {b: observations(b, bare_markers=True)
           for b in ("uberseg", "noisefill")}

    assert new["uberseg"][0] == old["uberseg"][0]
    for got, want in zip(new["uberseg"][1], old["uberseg"][1]):
        for a, b in zip(got, want):
            npt.assert_array_equal(a, b)
    assert any(
        not np.array_equal(got[1], want[1])
        for got, want in zip(new["noisefill"][1], old["noisefill"][1])
    )


# --- Off-tile pixels are defects -------------------------------------------
#
# The tile VIGNET also holds -1e30 beyond the tile's edge, where the epoch
# holds the object's own light, cut off. Those pixels are the runs of
# entirely -1e30 stamp rows and columns that start at a stamp border (the
# off-image part of a rectangle clip); they join the epoch's defect set with
# zero exposure weight. The other markers are the neighbour mask.


def _off_tile_expected(tile, name):
    flipped = Ngmix.MegaCamFlip(tile, int(name.split("-")[1])) == _MARKER
    return flipped.all(axis=1)[:, None] | flipped.all(axis=0)[None, :]


def test_object_three_px_from_the_tile_edge_is_dropped():
    """With the tile edge 3 px from the object, every epoch is dropped: the
    off-tile band counts toward the epoch cuts.

    Failure mode: off-tile pixels are treated as neighbour markers, so an
    edge object is measured with a noise-filled band through its own light
    (off-tile-pixels-are-defects).
    """
    tile = np.random.default_rng(5).normal(0.0, 1.0, (N_STAMP, N_STAMP))
    tile[:, :_CENTRE - 2] = _MARKER
    stamp, _, _ = _marker_stamp(tile)
    assert len(stamp.gals) == 0
    assert stamp.epoch_cuts["considered"] == len(_MARKER_EPOCH_NAMES)
    assert (
        stamp.epoch_cuts["masked_fraction"] + stamp.epoch_cuts["footprint_defect"]
        == len(_MARKER_EPOCH_NAMES)
    )


def test_footprint_cut_sees_off_tile_pixels(monkeypatch):
    """An off-tile band rejects exactly when it overlaps the footprint.

    Lift the fraction cut to isolate footprint rejection.
    """
    monkeypatch.setattr(ngmix_module, "EPOCH_MASKED_FRACTION_CUT", 1.0)
    sky = np.random.default_rng(5).normal(0.0, 1.0, (N_STAMP, N_STAMP))
    far, near = sky.copy(), sky.copy()
    far[:, :_CENTRE - 6] = _MARKER
    near[:, :_CENTRE - 5] = _MARKER
    assert (near == _MARKER).mean() > EPOCH_MASKED_FRACTION_CUT
    kept, _, _ = _marker_stamp(far)
    assert len(kept.gals) == len(_MARKER_EPOCH_NAMES)
    vetoed, _, _ = _marker_stamp(near)
    assert len(vetoed.gals) == 0
    assert vetoed.epoch_cuts["footprint_defect"] == len(_MARKER_EPOCH_NAMES)


def test_corner_off_tile_region_and_border_neighbour_are_classified():
    """At a tile corner, exactly the L-shaped off-tile region gets zero
    weight, and a neighbour footprint touching the stamp border without
    filling a row or column stays in the neighbour mask.

    Failure modes: off-tile pixels are classified by something other than
    whole marked rows and columns (the L is missed or a border-touching
    neighbour is swallowed); the classification ignores the MegaCam flip.
    """
    tile = np.random.default_rng(5).normal(0.0, 1.0, (N_STAMP, N_STAMP))
    tile[:2, :] = _MARKER
    tile[:, -2:] = _MARKER
    tile[40:, :6] = _MARKER  # neighbour on the bottom-left border
    stamp, epochs, _ = _marker_stamp(tile)
    names = {id(v[0]): name for name, v in epochs.items()}
    assert len(stamp.gals) == len(_MARKER_EPOCH_NAMES)
    for flag, weight, neighbour in zip(
        stamp.flags, stamp.weights, stamp.neighbours
    ):
        name = names[id(flag)]
        off_tile = _off_tile_expected(tile, name)
        assert off_tile.sum() == 2 * N_STAMP * 2 - 4
        npt.assert_array_equal(weight == 0, off_tile)
        npt.assert_array_equal(flag, 0)
        npt.assert_array_equal(
            neighbour, _expected_neighbours(tile, name) & ~off_tile
        )
        assert neighbour.sum() == 11 * 6


@pytest.mark.parametrize("blend_handling", ["noisefill", "uberseg"])
def test_off_tile_pixels_are_zero_weighted_and_filled(blend_handling):
    """Off-tile pixels are zero-weighted and noise-filled under either
    BLEND_HANDLING; under uberseg the neighbour markers stay raw.

    Failure mode: under uberseg the off-tile band keeps its weight, or the
    fill differs between blend handlings.
    """
    tile = np.random.default_rng(5).normal(0.0, 1.0, (N_STAMP, N_STAMP))
    tile[:5, :] = _MARKER
    tile[20:24, 35:40] = _MARKER
    stamp, _, _ = _marker_stamp(tile)
    seg = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    seg[_CENTRE - 1:_CENTRE + 2, _CENTRE - 1:_CENTRE + 2] = 1
    kwargs = (
        dict(seg=seg, object_number=1) if blend_handling == "uberseg" else {}
    )
    for i in range(len(stamp.gals)):
        gal = 1.0e3 + stamp.gals[i]
        gal_out, w_out, _ = _stamp_epoch_weights(
            stamp, i, seed=i, blend_handling=blend_handling, **kwargs,
        )
        off_tile = stamp.weights[i] == 0
        assert off_tile.sum() == 5 * N_STAMP
        removed = off_tile | (
            stamp.neighbours[i] if blend_handling == "noisefill" else False
        )
        npt.assert_array_equal(gal_out != gal, removed)
        npt.assert_array_equal(w_out == 0.0, removed)


# --- Interpolation beside a removed neighbour -------------------------------

def _defect_beside_neighbour():
    """A single flagged pixel 6 px right of the centre, with a bright marked
    neighbour footprint starting on the next column."""
    n = 31
    c = n // 2
    gal = np.random.default_rng(3).normal(0.0, 1.0, (n, n))
    flag = np.zeros((n, n), dtype=np.int32)
    flag[c, c + 6] = 1
    neighbour = np.zeros((n, n), dtype=bool)
    neighbour[c - 2:c + 3, c + 7:c + 10] = True
    gal[neighbour] += 1.0e4
    seg = np.zeros((n, n), dtype=np.int32)
    seg[c - 1:c + 2, c - 1:c + 2] = 1
    return gal, flag, neighbour, seg, (c, c + 6)


def test_noisefill_interpolation_does_not_read_removed_neighbour_light():
    """Under noisefill, the interpolant of a defect beside a marked neighbour
    is built from the pixels the image keeps: the neighbour's light, which
    noisefill removes, is not in its support. Under uberseg the neighbour
    light is raw in the image and supports the interpolant.

    Failure mode: the support includes the removed neighbour pixels, so the
    defect is filled with light the image no longer contains
    (interpolation-support-is-the-kept-image).
    """
    gal, flag, neighbour, seg, pix = _defect_beside_neighbour()
    weight = np.ones_like(gal)
    target = np.zeros_like(neighbour)
    target[pix] = True

    out, _, _ = prepare_ngmix_weights(
        gal, weight, flag, np.random.RandomState(0),
        blend_handling="noisefill", neighbour=neighbour,
    )
    expected = interpolate_defects(gal[None], (flag != 0) | neighbour, target)
    assert out[pix] == pytest.approx(expected[0][pix])
    assert abs(out[pix]) < 100.0

    out, _, _ = prepare_ngmix_weights(
        gal, weight, flag, np.random.RandomState(0),
        blend_handling="uberseg", seg=seg, object_number=1,
        neighbour=neighbour,
    )
    expected = interpolate_defects(gal[None], flag != 0, target)
    assert out[pix] == pytest.approx(expected[0][pix])
    assert out[pix] > 1000.0


def test_column_outside_footprint_is_kept_beside_noisefill_neighbour():
    """A column outside the footprint survives both neighbour handlings.

    Rows ending on a noisefill neighbour take noise; under uberseg they
    interpolate. Neither fill changes the footprint overlap.
    """
    column = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    column[:, _CENTRE + 8] = 1
    # CCD 20 is not flipped, so tile and epoch share their orientation.
    epochs = {"2100001-20": (column, np.ones((N_STAMP, N_STAMP)))}
    sky = np.random.default_rng(5).normal(0.0, 1.0, (N_STAMP, N_STAMP))
    tile = sky.copy()
    tile[_CENTRE - 3:_CENTRE + 4, _CENTRE + 9:_CENTRE + 14] = _MARKER
    for tile_vign, blend_handling, kept in (
        (sky, "noisefill", 1),
        (tile, "noisefill", 1),
        (tile, "uberseg", 1),
    ):
        stamp, _, _ = _marker_stamp(
            tile_vign, epochs, blend_handling=blend_handling,
        )
        assert len(stamp.gals) == kept
        assert stamp.epoch_cuts["footprint_defect"] == 1 - kept

    # The fill agrees: under noisefill only the rows clear of the neighbour
    # are interpolated (their quarter turns lose weight too); the rows
    # against it are noise-filled.
    neighbour = tile == _MARKER
    defect = column != 0
    interpolated = defect & ~(neighbour[:, _CENTRE + 9][:, None])
    _, weights, _ = prepare_ngmix_weights(
        sky, np.ones_like(sky), column, np.random.RandomState(0),
        bkg_rms=np.ones_like(sky), neighbour=neighbour,
    )
    npt.assert_array_equal(
        weights == 0.0, defect | neighbour | fourfold(interpolated)
    )


# --- make_ngmix_observation: the edge the flags miss ------------------------

@pytest.mark.parametrize("blend_handling", ["none", "noisefill", "uberseg"])
def test_light_beside_a_flagged_cosmic_ray_does_not_reach_the_stamp(blend_handling):
    """A cosmic ray whose core is flagged and whose edge is not leaves no
    light in the image and no weight on its edge, wherever detection is
    decided.

    Failure mode: one blend handling fills the core from the unflagged edge,
    so the tile's detection and per-image detection measure different stamps.
    """
    centre = N_STAMP // 2
    gal = np.random.RandomState(1).normal(size=(N_STAMP, N_STAMP))
    core = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    core[centre + 8, centre + 8] = COSMIC_RAY
    edge = slice(centre + 7, centre + 10)
    gal[edge, edge] = 300.0
    rows, cols = np.mgrid[:N_STAMP, :N_STAMP] - centre
    psf = np.exp(-(rows ** 2 + cols ** 2) / 8.0)
    kwargs = (
        dict(seg=_uberseg_seg(N_STAMP), object_number=1)
        if blend_handling == "uberseg" else {}
    )
    obs = make_ngmix_observation(
        gal, np.ones((N_STAMP, N_STAMP)), core, psf / psf.sum(),
        galsim.PixelScale(0.187).jacobian(),
        np.random.RandomState(2), bkg_rms=np.ones((N_STAMP, N_STAMP)),
        offset=np.zeros(2), blend_handling=blend_handling, **kwargs,
    )
    assert np.abs(obs.image[edge, edge]).max() < 10.0
    assert np.all(obs.weight[edge, edge] == 0.0)


def test_only_cosmic_rays_are_grown():
    """A 3-px bleed keeps the clean pixels beside it.

    Failure mode: every flag is grown, the bleed becomes too wide to
    interpolate, and the noise-filled hole biases the shear.
    """
    flag = np.zeros((N_STAMP, N_STAMP), dtype=np.int32)
    flag[:, 5:8] = 1
    flag[20, 20] = COSMIC_RAY
    grown = ngmix_module.grown_cosmic_rays(flag) != 0
    expected = flag != 0
    expected[19:22, 19:22] = True
    npt.assert_array_equal(grown, expected)
