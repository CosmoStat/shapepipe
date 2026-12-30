"""The counts of epochs that ngmix left out travel from each chunk's log to the verdict
published beside the tile's catalogue."""

import importlib.util
import json
import sys
from pathlib import Path

import h5py
import pytest

SCRIPTS = Path(__file__).resolve().parents[2] / "workflow" / "scripts"
TILE = "259.283"
COUNTS = dict(
    considered=100, masked_fraction=7, footprint_defect=3, failed=2,
    objects_emptied=1, patches_not_searched=1, detections_dropped=12,
    ccds_without_psf=2,
)


def load(name):
    """Import a workflow script with its sibling imports available."""
    sys.path.insert(0, str(SCRIPTS))
    try:
        spec = importlib.util.spec_from_file_location(
            name, SCRIPTS / f"{name}.py"
        )
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    finally:
        sys.path.remove(str(SCRIPTS))


epoch = load("epoch_cuts")
completeness = load("completeness")


def summary(counts=COUNTS):
    """Render the production end-of-loop summary."""
    return (
        "10/10/2026 07:47:51 epoch cuts: "
        + " ".join(f"{k}={v}" for k, v in counts.items())
        + "\n"
    )


def write(path, text):
    """Create one fixture file and its parent directories."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def test_the_summary_is_read_as_ngmix_logs_it():
    assert epoch.parse_epoch_cuts("another line\n" + summary()) == COUNTS


@pytest.mark.parametrize("text", [
    "", summary() * 2, summary({**COUNTS, "considered": "many"}),
    summary({k: v for k, v in COUNTS.items() if k != "failed"})])
def test_a_missing_or_ambiguous_count_is_refused(text):
    with pytest.raises(ValueError, match="epoch cuts"):
        epoch.parse_epoch_cuts(text)


def test_make_cat_sums_its_chunks(tmp_path, monkeypatch):
    root = tmp_path / TILE
    cat = write(root / "output/run_sp_tile_Mc/make_cat_runner/output/final_cat.hdf5", "")
    with h5py.File(cat, "w") as f:
        f["NGMIX_MCAL_FLAGS"] = [0]
    for k in (1, 2):
        write(root / f"manifests/tile_ngmix_{k}.json", json.dumps({"epoch_cuts": COUNTS}))
    monkeypatch.setenv("NGMIX_N_CHUNKS", "2")
    record, ok = completeness.build_manifest("tile_make_cat", root, TILE)
    assert ok
    assert record["epoch_cuts"]["totals"] == {
        k: (v if k in epoch.TILE_WIDE_FIELDS else 2 * v)
        for k, v in COUNTS.items()
    }
    (root / "manifests/tile_ngmix_2.json").unlink()
    record, ok = completeness.build_manifest("tile_make_cat", root, TILE)
    assert not ok and "epoch_cuts" not in record
