#!/usr/bin/env python3
"""A tile's exposures as a directory of links, which ShapePipe reads as $SP_EXP.

It also writes ``exposures_without_psf.json`` there: the exposures whose
CCDs the PSF stage all rejected, with its reasons. The tile's galaxies lose those
epochs, CCD by CCD, in the multi-epoch PSF interpolation; completeness.py copies
the record into tile_make_cat.json beside the catalogue. A tile none of whose
exposures has a PSF fails here.

@sc [label:coupling] exposure-forest-sharded-layout
Link ``exp/<prefix>/<base>/output`` at ``<forest>/<prefix>/<base>/output``, with
the first two base-ID characters as the shard. ``exp_utils.get_exp_output_files``
expects this layout in its ``$SP_EXP`` glob.
"""

import argparse
import json
import os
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

    con = sqlite3.connect(args.index)
    exps = [r[0] for r in con.execute(
        "SELECT exp_id FROM tile_exposures WHERE tile_id=?", (args.tile,))]
    con.close()

    for e in exps:
        link = args.forest / e[:2] / e / "output"
        link.parent.mkdir(parents=True)
        # Relative, so that a run directory can be moved whole.
        link.symlink_to(os.path.relpath(
            args.run_dir / "exp" / e[:2] / e / "output", link.parent))

    without = {e: why for e in exps
               if (why := no_usable_psf(args.run_dir / "exp" / e[:2] / e)) is not None}
    if len(without) == len(exps):
        sys.exit(f"build_forest: {args.tile}: no exposure has a usable PSF: {without}")
    (args.forest / WITHOUT_PSF).write_text(
        json.dumps(without, indent=2, sort_keys=True) + "\n")
    print(f"[build_forest] {args.tile}: {len(exps)} exposures -> {args.forest}"
          + (f" (no usable PSF: {sorted(without)})" if without else ""))


if __name__ == "__main__":
    main()
