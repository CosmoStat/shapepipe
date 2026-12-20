"""Joining the tile SExtractor catalogue to the UNIONS catalogue."""

import numpy as np
import pytest
from astropy.io import fits

from shapepipe.modules.sextractor_package import match_catalogue as mc
from shapepipe.pipeline.config import CustomParser

HEADER = """\
#   1 NUMBER                 Running object number
#   2 X_IMAGE                Object position along x                                    [pixel]
#   3 Y_IMAGE                Object position along y                                    [pixel]
#   4 MAG_AUTO               Kron-like elliptical aperture magnitude                    [mag]
"""


def _external(path, number, x, y):
    rows = "".join(f"{n:10d} {xi:11.4f} {yi:11.4f}  24.0000\n"
                   for n, xi, yi in zip(number, x, y))
    path.write_text(HEADER + rows)
    return str(path)


def _sexcat(path, x, y, seg_vignets=None):
    """A FITS-LDAC sexcat: NUMBER 1..n at (x, y), 3x3 stamps."""
    n = len(x)
    number = np.arange(1, n + 1, dtype=np.int32)
    cols = [
        fits.Column(name="NUMBER", format="J", array=number),
        fits.Column(name="X_IMAGE", format="E", array=np.asarray(x)),
        fits.Column(name="Y_IMAGE", format="E", array=np.asarray(y)),
        fits.Column(name="XWIN_IMAGE", format="D",
                    array=np.asarray(x) + 0.01),
        fits.Column(name="VIGNET", format="9E", dim="(3,3)",
                    array=np.arange(n * 9, dtype=np.float32).reshape(n, 9)),
    ]
    if seg_vignets is not None:
        cols.append(fits.Column(name="SEG_VIGNET", format="9J", dim="(3,3)",
                                array=seg_vignets.reshape(n, 9)))
    imhead = fits.BinTableHDU.from_columns(
        [fits.Column(name="Field Header Card", format="80A",
                     array=np.array(["SIMPLE  =                    T"]))],
        name="LDAC_IMHEAD")
    objects = fits.BinTableHDU.from_columns(cols, name="LDAC_OBJECTS")
    fits.HDUList([fits.PrimaryHDU(), imhead, objects]).writeto(path)
    return str(path)


def _objects(path):
    with fits.open(path) as hdul:
        assert [h.name for h in hdul] == ["PRIMARY", "LDAC_IMHEAD",
                                          "LDAC_OBJECTS"]
        return hdul["LDAC_OBJECTS"].data.copy()


X = np.array([10.0, 50.0, 90.0, 130.0, 170.0])
Y = np.array([20.0, 60.0, 100.0, 140.0, 180.0])


def test_rows_take_the_external_number_one_to_one(tmp_path):
    """Every row pairs with its object, whatever the external order."""
    cat = _sexcat(tmp_path / "sexcat.fits", X, Y)
    order = [3, 0, 4, 1, 2]
    numbers = [1001, 1002, 1003, 1004, 1005]
    # Shuffled, offset by 1e-4 px, plus one object SExtractor did not detect.
    ext = _external(tmp_path / "ext.cat", numbers + [1006],
                    list(X[order] + 1e-4) + [300.0],
                    list(Y[order] - 1e-4) + [300.0])
    counts = mc.match_catalogue(cat, ext, min_fraction=0.8)
    data = _objects(cat)
    expected = np.empty(5, int)
    expected[order] = numbers
    assert list(data["NUMBER"]) == list(expected)
    assert counts == dict(n_sextractor=5, n_external=6, n_paired=5,
                          n_dropped=0, n_external_only=1,
                          external_paired_fraction=5 / 6,
                          external_warning_budget=50.12)
    assert mc.read_match_record(cat) == counts
    # Every measurement is SExtractor's, row for row.
    np.testing.assert_array_equal(data["XWIN_IMAGE"], X + 0.01)
    np.testing.assert_array_equal(data["VIGNET"][2].ravel(),
                                  np.arange(18, 27))


def test_unpaired_rows_leave_the_catalogue(tmp_path):
    """A detection with no object within the radius is dropped."""
    cat = _sexcat(tmp_path / "sexcat.fits", X, Y)
    ext = _external(tmp_path / "ext.cat", [7, 8, 9, 10],
                    X[[0, 1, 2, 4]], Y[[0, 1, 2, 4]] + 0.9)
    counts = mc.match_catalogue(cat, ext, radius=1.0, min_fraction=0.5)
    data = _objects(cat)
    assert list(data["NUMBER"]) == [7, 8, 9, 10]
    np.testing.assert_allclose(data["X_IMAGE"], X[[0, 1, 2, 4]])
    assert counts["n_dropped"] == 1 and counts["n_external_only"] == 0


def test_pairs_are_mutual_nearest_neighbours(tmp_path):
    """Two detections near one object: only the nearer one takes it."""
    x = np.array([10.0, 10.6, 90.0])
    y = np.array([10.0, 10.0, 90.0])
    cat = _sexcat(tmp_path / "sexcat.fits", x, y)
    ext = _external(tmp_path / "ext.cat", [5, 6], [10.1, 90.0], [10.0, 90.0])
    mc.match_catalogue(cat, ext, min_fraction=0.5)
    data = _objects(cat)
    assert list(data["NUMBER"]) == [5, 6]
    np.testing.assert_allclose(data["X_IMAGE"], [10.0, 90.0])


def test_pairs_lie_within_the_radius(tmp_path):
    """Mutual nearest neighbours 2 px apart, beyond the radius, do not pair."""
    x = np.append(X, 300.0)
    y = np.append(Y, 300.0)
    cat = _sexcat(tmp_path / "sexcat.fits", x, y)
    ext = _external(tmp_path / "ext.cat", [1, 2, 3, 4, 5, 6],
                    np.append(X, 302.0), np.append(Y, 300.0))
    counts = mc.match_catalogue(cat, ext, radius=1.0, min_fraction=0.8)
    assert list(_objects(cat)["NUMBER"]) == [1, 2, 3, 4, 5]
    assert counts["n_dropped"] == 1 and counts["n_external_only"] == 1


def test_external_record_is_independent_of_sextractor_guard(tmp_path):
    cat = _sexcat(tmp_path / "sexcat.fits", X[:4], Y[:4])
    ext = _external(tmp_path / "ext.cat", [1, 2, 3, 4, 5], X, Y)
    counts = mc.match_catalogue(cat, ext, min_fraction=0.99,
                                tolerated_unpaired=0)
    assert counts["n_paired"] == 4 and counts["n_external_only"] == 1
    assert counts["external_warning_budget"] == 50.1
    assert mc.read_match_record(cat) == counts


def test_too_few_pairs_stop_the_run(tmp_path):
    """Below MATCH_MIN_FRACTION (other pixels: the DR5 image) the run fails."""
    cat = _sexcat(tmp_path / "sexcat.fits", X, Y)
    ext = _external(tmp_path / "ext.cat", [1, 2, 3, 4], X[:4], Y[:4])
    with pytest.raises(ValueError, match="DR6"):
        mc.match_catalogue(cat, ext, min_fraction=0.99, tolerated_unpaired=0)
    # Nothing was written.
    assert list(_objects(cat)["NUMBER"]) == [1, 2, 3, 4, 5]
    mc.match_catalogue(cat, ext, min_fraction=0.8)
    assert list(_objects(cat)["NUMBER"]) == [1, 2, 3, 4]


def _grid(n):
    """n well-separated positions, 10 px apart."""
    i = np.arange(n)
    return 5.0 + 10.0 * (i % 50), 5.0 + 10.0 * (i // 50)


def test_small_tile_with_few_unpaired_children_passes(tmp_path):
    """An edge tile: 5 of 100 catalogue objects unpaired (5%) is within the
    20 tolerated, so the run goes on with the default guard."""
    x, y = _grid(105)
    cat = _sexcat(tmp_path / "sexcat.fits", x[:100], y[:100])
    ext = _external(tmp_path / "ext.cat", np.arange(1, 106), x, y)
    counts = mc.match_catalogue(cat, ext)
    assert counts["n_paired"] == 100 and counts["n_external_only"] == 5


@pytest.mark.parametrize("n_ext,n_sex,n_paired", [
    (1968, 1922, 1919),  # 576.248
    (2490, 2431, 2431),  # 577.246
    (1680, 1625, 1625),  # 603.227
    (2861, 2760, 2760),  # 618.220
    (845, 774, 774),     # 058.220, real b619 counts; warns
    (2400, 2296, 2296),  # 207.238-like: 0.9567; synthetic counts
])
@pytest.mark.decision("detection.tile_detection")
def test_production_sparse_tiles_keep_only_the_pairs(
        tmp_path, n_ext, n_sex, n_paired):
    """Small DR6 footprints contain local halo/deblending losses, not bad WCS.

    Counts are production fixtures, not reads of the real catalogues.
    Acceptance must not manufacture shapes for the external-only objects.
    """
    x, y = _grid(n_ext + n_sex - n_paired)
    sex_indices = np.r_[np.arange(n_paired),
                        np.arange(n_ext, n_ext + n_sex - n_paired)]
    cat = _sexcat(tmp_path / "sexcat.fits", x[sex_indices], y[sex_indices])
    ext = _external(tmp_path / "ext.cat", np.arange(10001, 10001 + n_ext),
                    x[:n_ext], y[:n_ext])
    counts = mc.match_catalogue(cat, ext)
    assert counts == dict(n_external=n_ext, n_sextractor=n_sex,
                          n_paired=n_paired, n_dropped=n_sex - n_paired,
                          n_external_only=n_ext - n_paired,
                          external_paired_fraction=n_paired / n_ext,
                          external_warning_budget=0.02 * n_ext + 50)
    assert mc.read_match_record(cat) == counts
    data = _objects(cat)
    np.testing.assert_array_equal(data["NUMBER"],
                                  np.arange(10001, 10001 + n_paired))
    np.testing.assert_array_equal(data["XWIN_IMAGE"],
                                  x[:n_paired] + 0.01)


@pytest.mark.parametrize("n", [1680, 2861, 40000])
@pytest.mark.decision("detection.tile_detection")
def test_shifted_catalogue_stops_before_writing(tmp_path, n):
    """A wrong grid still fails even on a sparse tile; no partial rewrite."""
    x, y = _grid(n)
    cat = _sexcat(tmp_path / "sexcat.fits", x, y)
    ext = _external(tmp_path / "ext.cat", np.arange(1, n + 1), x + 2, y)
    before = (tmp_path / "sexcat.fits").read_bytes()
    with pytest.raises(ValueError, match="DR6"):
        mc.match_catalogue(cat, ext)
    assert (tmp_path / "sexcat.fits").read_bytes() == before


def test_large_tile_with_unpaired_children_passes(tmp_path):
    """A cluster tile: 30 of 2000 catalogue objects unpaired (1.5%) is more
    than 20 but under 2%, so the run goes on with the default guard."""
    x, y = _grid(2000)
    cat = _sexcat(tmp_path / "sexcat.fits", x[:1970], y[:1970])
    ext = _external(tmp_path / "ext.cat", np.arange(1, 2001), x, y)
    counts = mc.match_catalogue(cat, ext)
    assert counts["n_external_only"] == 30


def test_other_pixels_stop_the_run(tmp_path):
    """5% of our detections unpaired still stops the run."""
    x, y = _grid(2000)
    n_sex, n_ext = 2000, 1900
    cat = _sexcat(tmp_path / "sexcat.fits", x[:n_sex], y[:n_sex])
    ext = _external(tmp_path / "ext.cat", np.arange(1, n_ext + 1),
                    x[:n_ext], y[:n_ext])
    with pytest.raises(ValueError, match="DR6"):
        mc.match_catalogue(cat, ext)


@pytest.mark.parametrize("n_ext,missing,warns", [
    (2000, 89, False), (2000, 91, True),
    (40000, 849, False), (40000, 851, True),
    (845, 71, True), (2400, 104, True),
])
@pytest.mark.decision("detection.tile_detection")
def test_external_loss_budget_boundary(tmp_path, caplog, n_ext, missing, warns):
    """The external-loss budget controls a warning, never rows."""
    x, y = _grid(n_ext)
    cat = _sexcat(tmp_path / "sexcat.fits", x[:-missing], y[:-missing])
    ext = _external(tmp_path / "ext.cat", np.arange(1, n_ext + 1), x, y)
    counts = mc.match_catalogue(cat, ext)
    assert counts["n_external_only"] == missing
    assert mc.read_match_record(cat) == counts
    assert ("downstream catalogue cut" in caplog.text) == warns
    if warns:
        assert f"n_external_only={missing}" in caplog.text
    assert len(_objects(cat)) == n_ext - missing


def test_empty_detection_warns_and_records(tmp_path, caplog):
    """Even no pairs is a downstream decision, not an external-side veto."""
    x, y = _grid(30)
    cat = _sexcat(tmp_path / "sexcat.fits", [], [])
    ext = _external(tmp_path / "ext.cat", np.arange(1, 31), x, y)
    counts = mc.match_catalogue(cat, ext)
    assert counts["n_external_only"] == 30
    assert counts["external_paired_fraction"] == 0
    assert counts["external_warning_budget"] == 20
    assert mc.read_match_record(cat) == counts
    assert "downstream catalogue cut" in caplog.text
    assert len(_objects(cat)) == 0


@pytest.mark.decision("detection.tile_detection")
def test_matching_reproduces_catalogue_bytes(tmp_path):
    """Matching reproduces IDs, stamp labels and measurements byte for byte."""
    x, y = _grid(2000)
    seg = np.zeros((1997, 3, 3), dtype=np.int32)
    seg[:, 1, 1] = np.arange(1, 1998)
    ext = _external(tmp_path / "ext.cat", np.arange(10001, 12001), x, y)
    old = _sexcat(tmp_path / "old.fits", x[:1997], y[:1997], seg)
    new = _sexcat(tmp_path / "new.fits", x[:1997], y[:1997], seg)
    old_counts = mc.match_catalogue(old, ext)
    assert mc.match_catalogue(new, ext) == old_counts
    assert (tmp_path / "old.fits").read_bytes() == (tmp_path / "new.fits").read_bytes()


def test_seg_vignet_is_relabelled(tmp_path):
    """SEG_VIGNET labels follow NUMBER; a dropped row's footprint is -1."""
    x, y = X[:3], Y[:3]
    seg = np.array([
        [[0, 1, 1], [0, 1, 2], [0, 0, 3]],
        [[2, 2, 0], [1, 2, 0], [0, 0, 0]],
        [[3, 3, 3], [0, 3, 3], [2, 0, 0]],
    ], dtype=np.int32)
    cat = _sexcat(tmp_path / "sexcat.fits", x, y, seg)
    # Row 2 (NUMBER 2) has no partner; rows 1 and 3 become 40 and 70.
    ext = _external(tmp_path / "ext.cat", [70, 40], [x[2], x[0]],
                    [y[2], y[0]])
    mc.match_catalogue(cat, ext, min_fraction=0.5)
    data = _objects(cat)
    assert list(data["NUMBER"]) == [40, 70]
    lut = {0: 0, 1: 40, 2: mc.UNMATCHED_LABEL, 3: 70}
    expected = np.vectorize(lut.get)(seg[[0, 2]])
    np.testing.assert_array_equal(
        np.asarray(data["SEG_VIGNET"]).reshape(2, 3, 3), expected)
    # Each object's own centre label is its new NUMBER, as UberSeg needs.
    centre = np.asarray(data["SEG_VIGNET"]).reshape(2, 3, 3)[:, 1, 1]
    assert list(centre) == [40, 70]


def test_relabel_rejects_unknown_negative_labels():
    with pytest.raises(ValueError):
        mc.relabel(np.array([[-1, 1]]), [1], [5])
    # preserve_unmatched keeps prior UNMATCHED_LABEL (-1) but still rejects other negatives
    got = mc.relabel(np.array([[-1, 0, 1]]), [1], [5], preserve_unmatched=True)
    np.testing.assert_array_equal(got, np.array([[-1, 0, 5]], dtype=np.int32))
    with pytest.raises(ValueError):
        mc.relabel(np.array([[-2, 1]]), [1], [5], preserve_unmatched=True)


def test_match_catalogue_key_expands_to_empty_when_unset(monkeypatch):
    """config_tile_Sx.ini's ${SP_MATCH_CATALOGUE:-} means "no join" unset."""
    parser = CustomParser()
    parser.read_string("[S]\nMATCH = ${SP_MATCH_CATALOGUE:-}\n"
                       "BARE = $SP_MATCH_CATALOGUE\n")
    monkeypatch.delenv("SP_MATCH_CATALOGUE", raising=False)
    assert parser.getexpanded("S", "MATCH") == ""
    with pytest.raises(ValueError):
        parser.getexpanded("S", "BARE")
    monkeypatch.setenv("SP_MATCH_CATALOGUE", "/a/CFIS_cat-186-307.cat")
    assert parser.getexpanded("S", "MATCH") == "/a/CFIS_cat-186-307.cat"
