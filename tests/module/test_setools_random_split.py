"""Unit tests for SETools' file-number-seeded star split."""

import numpy as np
import pytest

from shapepipe.modules.setools_package.setools import SETools


def _split_for_global_seed(selected_catalogue, file_number, global_seed):
    """Build the star split after setting NumPy's unrelated global state."""
    np.random.seed(global_seed)
    splitter = object.__new__(SETools)
    splitter._cat_size = len(selected_catalogue)
    splitter._file_number_string = file_number
    splitter._rand_split = {
        "star_split": ["RATIO=20", "MASK=selected"],
    }
    splitter.mask = {"selected": selected_catalogue["selected"]}
    splitter._make_rand_split()
    return splitter.rand_split["star_split"]


@pytest.mark.decision("star_selection_psf.psf_train_validation_split")
def test_star_split_is_seeded_disjoint_and_exhaustive():
    """The file number alone determines the 20/80 selected-star split."""
    n_selected = 37
    selected_catalogue = np.zeros(n_selected, dtype=[("selected", bool)])
    selected_catalogue["selected"] = True
    file_number = "-123456-07"

    global_state = np.random.get_state()
    try:
        first = _split_for_global_seed(selected_catalogue, file_number, 19)
        second = _split_for_global_seed(selected_catalogue, file_number, 9876)
    finally:
        np.random.set_state(global_state)

    ratio_20 = first["ratio_20"]
    ratio_80 = first["ratio_80"]
    np.testing.assert_array_equal(ratio_20, second["ratio_20"])
    np.testing.assert_array_equal(ratio_80, second["ratio_80"])
    assert len(ratio_20) == int(np.ceil(0.2 * n_selected))
    assert set(ratio_20).isdisjoint(ratio_80)
    np.testing.assert_array_equal(
        np.sort(np.concatenate((ratio_20, ratio_80))),
        np.arange(n_selected),
    )


def test_max_train_caps_dense_chip_and_keeps_sparse_identical():
    """MAX_TRAIN caps training stars by fixed-seed random draw and moves excess to test."""
    n_sparse = 150
    cat_sparse = np.zeros(n_sparse, dtype=[("selected", bool)])
    cat_sparse["selected"] = True
    file_number = "-2285340-12"

    def _run(cat, entries):
        sp = object.__new__(SETools)
        sp._cat_size = len(cat)
        sp._file_number_string = file_number
        sp._rand_split = {"star_split": entries}
        sp.mask = {"selected": cat["selected"]}
        sp._make_rand_split()
        return sp.rand_split["star_split"]

    # Below the cap: bit-for-bit identical to no MAX_TRAIN, no dropped split
    no_cap = _run(cat_sparse, ["RATIO=10", "MASK=selected"])
    with_cap = _run(cat_sparse, ["RATIO=10", "MAX_TRAIN=200", "MASK=selected"])
    np.testing.assert_array_equal(no_cap["ratio_90"], with_cap["ratio_90"])
    np.testing.assert_array_equal(no_cap["ratio_10"], with_cap["ratio_10"])
    assert "dropped" not in with_cap

    # Dense chip (440 stars, 90/10): 200 random train, exact 44 regular test, 196 marked dropped
    n_dense = 440
    cat_dense = np.zeros(n_dense, dtype=[("selected", bool)])
    cat_dense["selected"] = True
    dense = _run(cat_dense, ["RATIO=10", "MAX_TRAIN=200", "MASK=selected"])
    assert len(dense["ratio_90"]) == 200
    assert len(dense["ratio_10"]) == 44
    assert len(dense["dropped"]) == 196
    assert set(dense["ratio_90"]).isdisjoint(dense["ratio_10"])
    assert set(dense["ratio_90"]).isdisjoint(dense["dropped"])
    assert set(dense["ratio_10"]).isdisjoint(dense["dropped"])
    np.testing.assert_array_equal(
        np.sort(np.concatenate((dense["ratio_90"], dense["ratio_10"], dense["dropped"]))),
        np.arange(n_dense),
    )
    # Random draw spans the full catalogue, not just the first 200 rows
    assert dense["ratio_90"].max() > 350

    # Dense chip under RATIO=0 (no-reserve mode): 200 train, 0 ratio_0, 240 dropped
    dense_all = _run(cat_dense, ["RATIO=0", "MAX_TRAIN=200", "MASK=selected"])
    assert len(dense_all["ratio_100"]) == 200
    assert len(dense_all["ratio_0"]) == 0
    assert len(dense_all["dropped"]) == 240
    assert set(dense_all["ratio_100"]).isdisjoint(dense_all["dropped"])
    np.testing.assert_array_equal(
        np.sort(np.concatenate((dense_all["ratio_100"], dense_all["dropped"]))),
        np.arange(n_dense),
    )
