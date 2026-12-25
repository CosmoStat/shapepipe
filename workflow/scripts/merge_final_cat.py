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

Under ``--aperture-param``, each tile's rows also carry the columns that file
names from ``aperture_phot-<ID>.parquet`` beside its catalogue, which holds the
same rows in the same order.
"""

import argparse
import importlib.util
import sys
from pathlib import Path

# Same directory; the rule invokes this file by path, so it is sys.path[0].
import build_index
import merged_hdf5
import numpy as np

# <repo>/scripts/python/create_final_cat.py, from <repo>/workflow/scripts/this.
CFC_PATH = (Path(__file__).resolve().parents[2]
            / "scripts" / "python" / "create_final_cat.py")


def spval_group(campaign: str) -> str:
    """The hdf5 group the campaign's per-tile datasets live under.

    @sc [label:schema] final-merge-spval-group-path
    Keep ``patches/<campaign>`` as the group path required by sp_validation's
    reader. CosmoStat/sp_validation#340 tracks the reader migration; ``patches``
    is a file-schema key, not a workflow unit.
    """
    return f"patches/{campaign}"


def load_create_final_cat():
    """scripts/python/create_final_cat.py, which reads the list of columns and the
    tiles' catalogues. It is a script of the repository and not in a package."""
    spec = importlib.util.spec_from_file_location("create_final_cat", CFC_PATH)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def with_apertures(rows, path, columns):
    """``rows`` of a tile's catalogue with ``columns`` of its table ``path``."""
    import pyarrow.parquet as pq

    keys = ["OBJECT_ID", "NGMIX_SLOT"]
    table = pq.read_table(path, columns=[*keys, *columns])
    for key in keys:
        if not np.array_equal(table[key].to_numpy(), rows[key]):
            sys.exit(f"merge_final_cat: {path} is not of the catalogue's rows")
    out = np.empty(len(rows), rows.dtype.descr + [
        (name, table[name].to_numpy().dtype) for name in columns])
    for name in rows.dtype.names:
        out[name] = rows[name]
    for name in columns:
        out[name] = table[name].to_numpy()
    return out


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
    p.add_argument("--aperture-param", type=Path, default=None,
                   help="the columns to take from each tile's aperture_phot table")
    p.add_argument("--snapshot-json", required=True, type=Path,
                   help="the commit of the code (allocation.py)")
    args = p.parse_args()

    cfc = load_create_final_cat()
    # A process substitution, as the rule gives, can be read once.
    params = {"param_list": list(dict.fromkeys(cfc.read_param_file(str(args.param_file), verbose=False))),
              "verbose": False}
    apertures = (cfc.read_param_file(str(args.aperture_param), verbose=False)
                 if args.aperture_param else [])
    tiles = [(t, args.products_dir / "tiles" / t[:2] / t / f"final_cat-{t}.hdf5")
             for t in build_index.campaign_tiles(args.index_db)]

    def read_tile(tile, path):
        extracted, dtype = cfc.read_data(str(path), params)
        rows = cfc.copy_data(params["param_list"], extracted, dtype)
        if apertures:
            rows = with_apertures(
                rows, path.with_name(f"aperture_phot-{tile}.parquet"), apertures)
        return rows, {}

    group = spval_group(args.campaign)
    merged_hdf5.write(args.output, [(group, "n_tiles", tiles, read_tile)],
                      args.snapshot_json)
    print(f"[merge_final_cat] {len(tiles)} tiles, "
          f"{len(params['param_list'] + apertures)} columns -> {args.output}, {group}")


if __name__ == "__main__":
    main()
