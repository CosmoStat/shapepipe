"""Generate and validate the rule-defined run-2 tile universe."""

import argparse
import math
from pathlib import Path

# @sc [decision:survey_publication.tile_universe]
CAP_Y_MIN = 345

# @sc [decision:survey_publication.primary_overlap_flag]
TILE_HALF_DEC_DEG = 0.25


def included(tile):
    """Return whether a CFIS tile belongs to the run-2 catalogue.

    @sc [decision:survey_publication.tile_universe,label:invariant] tile-universe-by-rule
    The catalogue excludes polar-cap and dateline-redundant tiles by their
    unwrapped tile ID before planning, rather than by cluster-specific skips.
    """
    x, y = map(int, tile.split('.'))
    return y < CAP_Y_MIN and x < 720 * math.cos(math.radians(y / 2 - 90))


def primary_mask(tile, ra, dec):
    """Return whether each object lies in this tile's fixed primary cell.

    Tile ``x.y`` owns the half-open declination band
    ``[dec0 - TILE_HALF_DEC_DEG, dec0 + TILE_HALF_DEC_DEG)`` with
    ``dec0 = y / 2 - 90``, and the circularly wrapped RA interval between its
    grid neighbours ``x - 1`` and ``x + 1`` (pairing ``x = 0`` across RA 0/360
    with the row's last included tile ``x_max = ceil(720 * cos(dec0)) - 1``).

    @sc [decision:survey_publication.primary_overlap_flag,label:invariant] primary-partitions-sky
    Every sky position below CAP_Y_MIN belongs to exactly one run-2 tile's
    primary cell, including across RA 0/360, regardless of which tiles have
    been processed.
    """
    import numpy as np  # only here: the Snakefile imports this file outside the image

    x, y = map(int, tile.split('.'))
    if x < 0 or y < 0 or not included(tile):
        raise ValueError(f'tile {tile} is outside the run-2 tile universe')
    dec0 = y / 2 - 90
    cos_dec = math.cos(math.radians(dec0))
    x_max = math.ceil(720 * cos_dec) - 1
    ra_mod = np.asarray(ra, dtype=np.float64) % 360.0
    dec = np.asarray(dec, dtype=np.float64)
    in_dec = (dec >= dec0 - TILE_HALF_DEC_DEG) & (dec < dec0 + TILE_HALF_DEC_DEG)
    if x_max == 0:
        return in_dec & np.isfinite(ra_mod)
    ra_seam = (x_max / (2 * cos_dec) + 360.0) / 2
    ra_hi = ra_seam if x == x_max else (x + 0.5) / (2 * cos_dec)
    if x == 0:
        in_ra = (ra_mod >= ra_seam) | (ra_mod < ra_hi)
    else:
        ra_lo = (x - 0.5) / (2 * cos_dec)
        in_ra = (ra_mod >= ra_lo) & (ra_mod < ra_hi)
    return in_dec & in_ra


def read_tiles(path):
    """Read tile IDs, ignoring blank and comment lines."""
    return list(dict.fromkeys(line.strip() for line in Path(path).read_text().splitlines()
                              if line.strip() and not line.lstrip().startswith('#')))


def validate_tiles(tiles):
    """Refuse a plan containing any excluded tile."""
    excluded = [tile for tile in tiles if not included(tile)]
    if excluded:
        raise ValueError(f"tile universe excludes {len(excluded)} tile(s): "
                         + ', '.join(excluded[:20]))
    return tiles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='DR6 tile list')
    parser.add_argument('output', type=Path, help='sorted run-2 tile list')
    args = parser.parse_args()
    tiles = read_tiles(args.input)
    selected = sorted(tile for tile in tiles if included(tile))
    args.output.write_text(''.join(f'{tile}\n' for tile in selected))
    print(f'Excluded {len(tiles) - len(selected)} of {len(tiles)} tiles; wrote {args.output}')


if __name__ == '__main__':
    main()
