#!/usr/bin/env python3
"""Pack a tile's step logs and completeness manifests into one gzipped tar.

``--save-from DIR [DIR ...] --into DEST`` copies ``*.log`` files out of stage
work directories that are removed early (such as ``run_sp_tile_Git`` and
``run_sp_tile_Uz``) into ``$SP_RUN/logs/`` before deletion.

``--tile-dir DIR --output TAR_GZ`` archives every log file under ``output/``
and ``logs/`` together with ``manifests/*.json`` into one compact
``tile_logs-<tile>.tar.gz`` in the tile's products directory.
"""

import argparse
import os
import shutil
import tarfile
from pathlib import Path


def save_stage_logs(stage_dirs, into_dir):
    """Copy log files from ``stage_dirs`` into ``into_dir/<stage>/...``."""
    into = Path(into_dir)
    saved = 0
    for sdir in stage_dirs:
        root = Path(sdir)
        if not root.is_dir():
            continue
        for path in sorted(root.rglob("*.log")):
            if not path.is_file():
                continue
            rel = Path(root.name) / path.relative_to(root)
            dest = into / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(path, dest)
            saved += 1
    return saved


def collect_tile_logs(tile_dir):
    """Return sorted ``(arcname, path)`` pairs of all logs and manifests for a tile."""
    root = Path(tile_dir)
    seen = {}

    logs_dir = root / "logs"
    if logs_dir.is_dir():
        for path in sorted(logs_dir.rglob("*")):
            if path.is_file():
                arc = path.relative_to(root).as_posix()
                seen[arc] = path

    manifests_dir = root / "manifests"
    if manifests_dir.is_dir():
        for path in sorted(manifests_dir.glob("*.json")):
            if path.is_file():
                arc = path.relative_to(root).as_posix()
                seen[arc] = path

    output_dir = root / "output"
    if output_dir.is_dir():
        for path in sorted(output_dir.rglob("*.log")):
            if path.is_file():
                arc = ("logs/" + path.relative_to(output_dir).as_posix())
                seen[arc] = path

    return sorted(seen.items())


def pack_tile_logs(tile_dir, output_path):
    """Write ``tile_logs-<tile>.tar.gz`` atomically from ``tile_dir``."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".tmp")
    entries = collect_tile_logs(tile_dir)
    with tarfile.open(tmp, "w:gz") as tf:
        for arcname, path in entries:
            tf.add(path, arcname=arcname)
    os.replace(tmp, out)
    return len(entries)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--save-from", nargs="+", type=Path, help="Stage dirs to save logs from before deletion.")
    p.add_argument("--into", type=Path, help="Destination logs directory for --save-from.")
    p.add_argument("--tile-dir", type=Path, help="Tile work directory ($SP_RUN).")
    p.add_argument("--output", type=Path, help="Output tar.gz archive path.")
    args = p.parse_args()

    if args.save_from:
        if not args.into:
            p.error("--into is required with --save-from")
        save_stage_logs(args.save_from, args.into)
    if args.tile_dir:
        if not args.output:
            p.error("--output is required with --tile-dir")
        pack_tile_logs(args.tile_dir, args.output)


if __name__ == "__main__":
    main()
