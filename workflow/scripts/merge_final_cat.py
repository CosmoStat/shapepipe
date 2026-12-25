#!/usr/bin/env python3
"""The run's catalogue: the tiles' final catalogues in one HDF5 file.

``final_cat_<run>.hdf5`` holds one table per tile, ``patches/<run>/<tile>``, with the
columns that ``--param-file`` names, final_cat.param and the lists of the stages the run
adds, and the attribute ``n_tiles``. sp_validation opens it as its ``galaxy_cat_path``.

@sc [label:coupling] final-merge-campaign-membership
The tiles are those of the run's index. One without a catalogue stops the merge.

@sc [decision:catalogue_assembly.failure_sentinels,label:selection] never-fit-rows-pass-through
Every row of every tile catalogue reaches the merged file, unchanged,
including objects ngmix never fit. Those carry `NGMIX_N_EPOCH == 0` with
sentinel values (ellipticities `-10`, `T == 0`), `NGMIX_MCAL_FLAGS` nonzero
(`LM_FUNC_NOTFINITE`) and `NGMIX_MCAL_TYPES_FAIL == 5`, so the consumer's
`NGMIX_MCAL_FLAGS == 0` cut rejects them. Enforced by
tests/unit/test_final_cat_merge_invariants.py.
"""

import argparse
from pathlib import Path

# Same directory; the rule invokes this file by path, so it is sys.path[0].
import build_index
import merged_hdf5
from shapepipe.utilities.final_cat import read_final_cat


def spval_group(campaign: str) -> str:
    """The hdf5 group the campaign's per-tile datasets live under.

    @sc [label:schema] final-merge-spval-group-path
    Keep ``patches/<campaign>`` as the group path required by sp_validation's
    reader. CosmoStat/sp_validation#340 tracks the reader migration; ``patches``
    is a file-schema key, not a workflow unit.
    """
    return f"patches/{campaign}"


def read_param_file(path: Path) -> list[str]:
    """Return unique column names in file order, skipping blank and comment lines."""
    lines = (line.rstrip() for line in path.read_text().splitlines()
             if not line.startswith("#"))
    return list(dict.fromkeys(line for line in lines if line))


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--products-dir", required=True, type=Path,
                   help="where the tiles' catalogues are")
    p.add_argument("--index-db", required=True, type=Path,
                   help="the run's index (build_index.py)")
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--campaign", required=True, help="the run's name")
    p.add_argument("--param-file", required=True, type=Path,
                   help="the columns, one a line")
    p.add_argument("--snapshot-json", required=True, type=Path,
                   help="the commit of the code (allocation.py)")
    args = p.parse_args()

    # A process substitution, as the rule gives, can be read once.
    param_list = read_param_file(args.param_file)
    tiles = [(t, args.products_dir / "tiles" / t[:2] / t / f"final_cat-{t}.hdf5")
             for t in build_index.campaign_tiles(args.index_db)]

    def read_tile(tile, path):
        return read_final_cat(str(path), param_list), {}

    group = spval_group(args.campaign)
    merged_hdf5.write(args.output, [(group, "n_tiles", tiles, read_tile)],
                      args.snapshot_json)
    print(f"[merge_final_cat] {len(tiles)} tiles, "
          f"{len(param_list)} columns -> {args.output}, {group}")


if __name__ == "__main__":
    main()
