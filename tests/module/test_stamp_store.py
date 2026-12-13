"""UNIT TESTS FOR PIPELINE: STAMP STORE.

An HDF5 stamp store must read back exactly what the SqliteDict store of the
same dict reads back, and ngmix's postage stamps must not depend on which of
the two it reads.
"""

import numpy as np
import pytest
from sqlitedict import SqliteDict

from shapepipe.modules.ngmix_package.ngmix import Vignet, prepare_postage_stamps
from shapepipe.pipeline.stamp_store import (
    HDF5StampStore,
    main,
    open_stamp_store,
    same_value,
    save_stamp_store,
    write_hdf5_stamp_store,
)
from tests.module.test_ngmix_defect_fill import _epochs, _fake_inputs


def _synthetic_store(rng):
    """A store with every shape the writers produce, and some they might.

    Objects: an "empty" one first and last; epochs in non-sorted order;
    float32/float64/int16/int64/int32/bool arrays; OFFSET absent from some
    epochs; a nested SHAPES dict of Python floats, ints and bools.
    """
    def epoch(i, offset=True):
        fields = {
            "VIGNET": rng.normal(size=(51, 51)).astype(np.float32),
            "INT_POS": rng.integers(0, 4000, 2),
        }
        if offset:
            fields["OFFSET"] = rng.uniform(-0.5, 0.5, 2)
        fields["SEG_VIGNET"] = rng.integers(-1, 9, (51, 51)).astype(np.int32)
        fields["NEIGHBOUR"] = rng.random((51, 51)) < 0.1
        fields["FLAG"] = rng.integers(0, 4, (51, 51)).astype(np.int16)
        fields["SHAPES"] = {
            "HSM_G1_PSF": float(rng.normal()),
            "HSM_T_PSF": float("nan") if i == 3 else float(rng.random()),
            "HSM_FLAG_PSF": int(i % 2),
            "OK": bool(i % 3),
        }
        return fields

    return {
        "7": "empty",
        "3": {"2100009-31": epoch(0), "2100001-4": epoch(1, offset=False)},
        "12": {"2100001-4": epoch(2)},
        "5": {
            "2100005-1": epoch(3),
            "2100002-40": epoch(4, offset=False),
            "2100003-17": epoch(5),
        },
        "9": "empty",
    }


@pytest.fixture
def stores(tmp_path):
    data = _synthetic_store(np.random.default_rng(4))
    sqlite = save_stamp_store(str(tmp_path / "s"), data, "sqlite")
    h5 = save_stamp_store(str(tmp_path / "s"), data, "hdf5")
    return data, sqlite, h5


def test_hdf5_reads_back_what_sqlite_does(stores):
    data, sqlite, h5 = stores
    assert sqlite.endswith(".sqlite") and h5.endswith(".h5")
    with open_stamp_store(sqlite) as ref, open_stamp_store(h5) as got:
        assert isinstance(got, HDF5StampStore)
        assert list(got) == list(ref) == list(data)
        assert len(got) == len(data)
        for key in data:
            assert same_value(got[key], ref[key]), key
            assert same_value(got[int(key)], ref[key]), key
        assert got["7"] == "empty"
        assert list(got["5"]) == ["2100005-1", "2100002-40", "2100003-17"]
        assert "OFFSET" not in got["5"]["2100002-40"]
        assert list(got["3"]["2100009-31"]) == list(data["3"]["2100009-31"])
        assert np.isnan(got["5"]["2100005-1"]["SHAPES"]["HSM_T_PSF"])
        assert type(got["5"]["2100005-1"]["SHAPES"]["OK"]) is bool
        assert "8" not in got and "x" not in got
        with pytest.raises(KeyError):
            got["8"]


def test_same_value_tells_dtype_order_and_type_apart():
    a = {"x": np.zeros(2, np.float32), "y": 1.0}
    assert same_value(a, {"x": np.zeros(2, np.float32), "y": 1.0})
    assert not same_value(a, {"x": np.zeros(2, np.float64), "y": 1.0})
    assert not same_value(a, {"y": 1.0, "x": np.zeros(2, np.float32)})
    assert not same_value(a, {"x": np.zeros(2, np.float32), "y": 1})


def test_read_rows_is_the_store_in_bulk(stores):
    data, _, h5 = stores
    with HDF5StampStore(h5) as store:
        rows = store.read_rows()
        assert list(store.count) == [0, 2, 1, 3, 0]
        assert rows["VIGNET"].shape == (6, 51, 51)
        assert rows["VIGNET"].dtype == np.float32
        i = list(store).index("5")
        start, count = store.start[i], store.count[i]
        assert list(rows["epoch"][start:start + count]) == list(data["5"])
        assert list(rows["present/OFFSET"]) == [1, 0, 1, 1, 0, 1]
        assert not rows["OFFSET"][~rows["present/OFFSET"]].any()
        for j, (name, fields) in enumerate(data["5"].items()):
            np.testing.assert_array_equal(
                rows["SEG_VIGNET"][start + j], fields["SEG_VIGNET"]
            )
            assert rows["SHAPES/HSM_G1_PSF"][start + j] == (
                fields["SHAPES"]["HSM_G1_PSF"]
            )
        assert "present/VIGNET" not in rows


def test_all_empty_store(tmp_path):
    path = save_stamp_store(
        str(tmp_path / "e"), {1: "empty", 2: "empty"}, "hdf5"
    )
    with open_stamp_store(path) as store:
        assert dict(store) == {"1": "empty", "2": "empty"}
        assert store.read_rows()["epoch"].shape == (0,)


def test_writer_batches_across_the_buffer(tmp_path):
    data = _synthetic_store(np.random.default_rng(5))
    write_hdf5_stamp_store(tmp_path / "b.h5", data, batch=2)
    with HDF5StampStore(tmp_path / "b.h5") as store:
        for key, value in data.items():
            assert same_value(store[key], value)


def test_inconsistent_field_dtype_is_refused(tmp_path):
    data = {
        "1": {"a-1": {"VIGNET": np.zeros((2, 2), np.float32)}},
        "2": {"a-1": {"VIGNET": np.zeros((2, 2), np.float64)}},
    }
    with pytest.raises(ValueError, match="VIGNET"):
        write_hdf5_stamp_store(tmp_path / "x.h5", data)


def test_convert_and_verify_cli(stores, tmp_path, capsys):
    data, sqlite, _ = stores
    out = str(tmp_path / "c.h5")
    main(["convert", sqlite, out])
    main(["verify", sqlite, out])
    assert "5 objects identical" in capsys.readouterr().out
    with HDF5StampStore(out) as store:
        assert all(same_value(store[k], v) for k, v in data.items())


def _stamp_stores(tmp_path, stamp_format):
    """prepare_postage_stamps inputs on disk in one format, as a Vignet."""
    vignet, tile_cat, psf_obj, gal_obj = _fake_inputs(_epochs())
    stores = {
        "gal": vignet.gal_vign_cat,
        "bkg": {"1": {k: {"VIGNET": 0.1 * v["VIGNET"]}
                      for k, v in gal_obj.items()}},
        "psf": {"1": psf_obj},
        "weight": vignet.weight_vign_cat,
        "flag": vignet.flag_vign_cat,
        "bkg_rms": vignet.bkg_rms_vign_cat,
    }
    paths = {
        name: save_stamp_store(str(tmp_path / name), store, stamp_format)
        for name, store in stores.items()
    }
    wcs = tmp_path / "wcs.sqlite"
    if not wcs.exists():
        with SqliteDict(str(wcs)) as db:
            for exp, ccds in vignet.f_wcs_file.items():
                db[exp] = ccds
            db.commit()
    return Vignet(
        paths["gal"], paths["bkg"], paths["psf"], paths["weight"],
        paths["flag"], str(wcs), paths["bkg_rms"],
    ), tile_cat


@pytest.mark.parametrize("pass_objects", [False, True])
def test_ngmix_stamps_do_not_depend_on_the_store_format(
    tmp_path, pass_objects
):
    stamps = {}
    for stamp_format in ("sqlite", "hdf5"):
        vignet, tile_cat = _stamp_stores(tmp_path, stamp_format)
        objects = (
            {"psf_obj": vignet.psf_vign_cat["1"],
             "gal_obj": vignet.gal_vign_cat["1"]}
            if pass_objects else {}
        )
        stamps[stamp_format] = prepare_postage_stamps(
            vignet, 1, 0, tile_cat, bkg_sub=True,
            weight_source="bkg_rms", **objects,
        )
        vignet.close()
    ref, got = stamps["sqlite"], stamps["hdf5"]
    assert got.epoch_names == ref.epoch_names and len(ref.epoch_names) >= 2
    for attr in ("gals", "psfs", "weights", "flags", "neighbours",
                 "bkg_rms", "segs", "offsets", "psf_offsets", "xy"):
        assert all(
            same_value(a, b) for a, b in zip(getattr(got, attr),
                                             getattr(ref, attr))
        ), attr
    assert got.epoch_cuts == ref.epoch_cuts
    assert got.ccd == ref.ccd
