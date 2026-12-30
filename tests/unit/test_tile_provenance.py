"""Per-tile outputs record commit provenance from SP_SNAPSHOT_JSON."""

import json
import h5py
import numpy as np
import pyarrow.parquet as pq

from shapepipe.modules.make_cat_package.make_cat import code_provenance, write_final_cat
from shapepipe.modules.tractor_package.calibration import (
    expected_columns,
    write_tractor_parquet,
)


def test_tile_outputs_record_code_head(tmp_path, monkeypatch):
    snap = tmp_path / "snapshot.json"
    snap.write_text(json.dumps({
        "head": "deadbeef1234",
        "branch": "edge",
        "dirty": False,
        "taken_at": "2026-12-30T14:00:00Z",
    }))
    monkeypatch.setenv("SP_SNAPSHOT_JSON", str(snap))

    h5_path = tmp_path / "final_cat.hdf5"
    write_final_cat(str(h5_path), {"NUMBER": np.array([1, 2], dtype=np.int64)})
    with h5py.File(h5_path, "r") as f:
        assert f.attrs["code_head"] == "deadbeef1234"
        assert f.attrs["code_branch"] == "edge"
        assert bool(f.attrs["code_dirty"]) is False
        assert f.attrs["code_snapshot_at"] == "2026-12-30T14:00:00Z"

    pq_path = tmp_path / "tractor_phot.parquet"
    cols = {c: np.zeros(2, dtype=np.float32) for c in expected_columns()}
    cols["OBJECT_ID"] = np.array([1, 2], dtype=np.int64)
    write_tractor_parquet(
        pq_path,
        cols,
        metadata={"tile": "123.456", **code_provenance()},
    )
    meta = pq.read_schema(pq_path).metadata
    decoded = json.loads(meta[b"shapepipe_tractor"].decode("utf-8"))
    assert decoded["code_head"] == "deadbeef1234"
