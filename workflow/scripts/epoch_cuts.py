#!/usr/bin/env python3
"""How many epochs ngmix left out of its fits, and why: each chunk logs one summary, its
verdict takes it from there (completeness.py), and the tile's verdict, published beside
its catalogue as tile_make_cat.json, sums them."""

import json
import re
from pathlib import Path

FIELDS = (
    "considered",
    "masked_fraction",
    "footprint_defect",
    "failed",
    "objects_emptied",
    "patches_not_searched",
    "detections_dropped",
    "ccds_without_psf",
)
# Per-tile rather than per-chunk counts: every chunk opens the same Exposures.
TILE_WIDE_FIELDS = frozenset({"ccds_without_psf"})


def parse_epoch_cuts(text):
    """The counts of the one summary in ``text``."""
    lines = re.findall(r"epoch cuts:(.*)", text)
    if len(lines) != 1:
        raise ValueError(f"expected one epoch cuts summary, found {len(lines)}")
    counts = {k: int(v) for k, v in re.findall(r"([a-z_]+)=(\d+)", lines[0])}
    if set(counts) != set(FIELDS):
        raise ValueError(f"epoch cuts are not {FIELDS}: {lines[0]}")
    return counts


def read_chunk_logs(run_root, runner="ngmix_runner"):
    """The counts in the log of a chunk's one worker."""
    (path,) = (Path(run_root) / runner / "logs").glob("process-*.log")
    return parse_epoch_cuts(path.read_text())


def gather_manifests(tile_dir, n_chunks):
    """The counts of a tile's chunks, from their verdicts, and their sums."""
    chunks = {
        str(k): json.loads((Path(tile_dir) / "manifests" / f"tile_ngmix_{k}.json")
                           .read_text())["epoch_cuts"]
        for k in range(1, n_chunks + 1)}
    return {
        "schema_version": 2,
        "n_chunks": n_chunks,
        "chunks": chunks,
        "totals": {
            f: (
                max((c[f] for c in chunks.values()), default=0)
                if f in TILE_WIDE_FIELDS
                else sum(c[f] for c in chunks.values())
            )
            for f in FIELDS
        },
    }
