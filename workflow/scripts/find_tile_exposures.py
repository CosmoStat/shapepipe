#!/usr/bin/env python3
"""Write a tile's contributing exposure list for Pass 1 (`tile_find_exposures`).

Reads the exposure list from one of, in order:
1. ``<tiles_dir>/CFIS.<xxx>.<yyy>.r.exposures.txt`` (written by ``sp stage`` /
   ``sp stream`` from the archive's 57 KB FITS header range request, without
   downloading the delivered r coadd),
2. ``HISTORY`` cards of ``<tiles_dir>/CFIS.<xxx>.<yyy>.r.fits`` (data fallback
   for directories that already hold delivered r coadds), or
3. ``HISTORY`` cards of ``<tiles_dir>/CFIS_simu_image-<xxx>-<yyy>.fits``
   (image simulations).
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

from astropy.io import fits


def _exposures_from_history(
    fits_path: Path, *, colnum: int, prefix: str
) -> list[str]:
    with fits.open(fits_path) as hdul:
        hdu = next(
            (h for h in hdul if h.header.get("NAXIS", 0) > 0 and "HISTORY" in h.header),
            None,
        )
        if hdu is None:
            hdu = next((h for h in hdul if "HISTORY" in h.header), None)
        if hdu is None:
            raise KeyError(f"No HISTORY cards in {fits_path}")
        hist = hdu.header["HISTORY"]
    names = set()
    for line in hist:
        parts = str(line).split(" ")
        if len(parts) <= colnum:
            continue
        match = re.search(r"(.*?)\..*", parts[colnum])
        if not match:
            raise ValueError(
                f"Could not parse exposure name from HISTORY token {parts[colnum]!r} "
                f"in {fits_path}"
            )
        names.add(match.group(1).removeprefix(prefix))
    if not names:
        raise ValueError(f"No exposure names parsed from HISTORY in {fits_path}")
    return sorted(names)


def find_tile_exposures(
    tile: str, tiles_dir: Path, input_type: str
) -> list[str]:
    """Return sorted exposure names (e.g. ``['2615698p', ...]``) for ``tile``."""
    x, y = map(int, tile.split("."))
    list_file = tiles_dir / f"CFIS.{x:03d}.{y:03d}.r.exposures.txt"
    if list_file.is_file():
        exps = sorted({
            line.strip()
            for line in list_file.read_text().splitlines()
            if line.strip()
        })
        if not exps:
            raise ValueError(f"Empty exposure list: {list_file}")
        return exps

    if input_type == "image_sims":
        simu_list = tiles_dir / f"CFIS_simu_exposures-{x:03d}-{y:03d}.txt"
        if simu_list.is_file():
            exps = sorted({
                line.strip()
                for line in simu_list.read_text().splitlines()
                if line.strip()
            })
            if not exps:
                raise ValueError(f"Empty exposure list: {simu_list}")
            return exps
        simu_fits = tiles_dir / f"CFIS_simu_image-{x:03d}-{y:03d}.fits"
        if simu_fits.is_file():
            return _exposures_from_history(
                simu_fits, colnum=2, prefix="simu_image-"
            )
        raise FileNotFoundError(
            f"No exposure list ({simu_list.name}) or tile header ({simu_fits.name}) "
            f"found for {tile} in {tiles_dir}"
        )

    tile_fits = tiles_dir / f"CFIS.{x:03d}.{y:03d}.r.fits"
    if tile_fits.is_file():
        return _exposures_from_history(tile_fits, colnum=3, prefix="")
    raise FileNotFoundError(
        f"No exposure list ({list_file.name}) or tile header ({tile_fits.name}) "
        f"found for {tile} in {tiles_dir}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tile", required=True)
    parser.add_argument("--tiles-dir", required=True, type=Path)
    parser.add_argument("--input-type", default="data")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    exps = find_tile_exposures(args.tile, args.tiles_dir, args.input_type)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text("".join(f"{e}\n" for e in exps))
    print(f"[find_tile_exposures] {args.tile}: {len(exps)} exposures -> {args.output}")


if __name__ == "__main__":
    main()
