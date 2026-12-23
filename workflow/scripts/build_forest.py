#!/usr/bin/env python3
"""Build a tile's exposure symlink forest (the SP_EXP view).

A plain script rather than a ``run:`` block keeps the tile chain group-compatible.
It reads the tile's exposures from run_index.sqlite and creates links by exact
name, without globs, relative to the forest, so a run directory can be moved whole
(allocation.py's kept work). Links for current exposures are replaced; entries absent
from the current index query are not pruned.
It also writes ``exposures_without_psf.json`` in the forest: the exposures whose
CCDs the PSF stage all rejected, with its reasons. The tile's galaxies lose those
epochs, CCD by CCD, in the multi-epoch PSF interpolation; completeness.py copies
the record into tile_make_cat.json beside the catalogue. A tile none of whose
exposures has a PSF fails here.
The exposure dependencies belong to the rule's input in
``workflow/rules/tile.smk``, not to this convenience view.

@sc [label:coupling] exposure-forest-sharded-layout
Link ``exp/<prefix>/<base>/output`` at ``<forest>/<prefix>/<base>/output``, with
the first two base-ID characters as the shard. ``exp_utils.get_exp_output_files``
expects this layout in its ``$SP_EXP`` glob; a flat forest makes gather stages
fail to find exposure outputs.
"""

import argparse
import json
import os
import shutil
import sqlite3
import sys
from pathlib import Path

from persist_exp import no_usable_psf

WITHOUT_PSF = "exposures_without_psf.json"


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tile", required=True)
    p.add_argument("--run-dir", required=True, type=Path)
    p.add_argument("--index", required=True, type=Path)
    p.add_argument("--forest", required=True, type=Path)
    args = p.parse_args()

    con = sqlite3.connect(args.index, timeout=60)
    exps = [r[0] for r in con.execute(
        "SELECT exp_id FROM tile_exposures WHERE tile_id=?", (args.tile,))]
    con.close()

    args.forest.mkdir(parents=True, exist_ok=True)
    for e in exps:
        src = args.run_dir / "exp" / e[:2] / e / "output"
        dst = args.forest / e[:2] / e / "output"   # sharded: the module glob's shape
        dst.parent.mkdir(parents=True, exist_ok=True)
        # Unlink existing links; remove real directories as trees because
        # unlink() cannot delete them.
        if dst.is_symlink() or dst.exists():
            if dst.is_dir() and not dst.is_symlink():
                shutil.rmtree(dst)
            else:
                dst.unlink()
        dst.symlink_to(os.path.relpath(src, dst.parent))

    without = {e: why for e in exps
               if (why := no_usable_psf(args.run_dir / "exp" / e[:2] / e)) is not None}
    if exps and len(without) == len(exps):
        sys.exit(f"build_forest: {args.tile}: no exposure has a usable PSF: {without}")
    (args.forest / WITHOUT_PSF).write_text(
        json.dumps(without, indent=2, sort_keys=True) + "\n")
    print(f"[build_forest] {args.tile}: {len(exps)} exposures -> {args.forest}"
          + (f" (no usable PSF: {sorted(without)})" if without else ""))


if __name__ == "__main__":
    main()
