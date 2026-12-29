#!/usr/bin/env python3
"""Build and publish one pixel's catalogues and maps to VOSpace."""

import argparse
from pathlib import Path
import tempfile

from build_hats_pixel import build_exposure_metadata, build_pixel, write_catalogue_metadata
from build_map_pixel import build_maps
from index_vos import reindex
from publish_vos import exists, upload_once


def publish(client, args):
    """Build, upload and index the catalogues, per-pixel exposure metadata, and maps.

    @sc [decision:survey_publication.seam_realization]
    """
    output = Path(args.output)
    root = args.root.rstrip('/')
    for kind, name, source, schema in [
        ('tiles', 'galaxies', args.tile_list, args.galaxy_schema_from),
        ('stars', 'stars', args.exposure_list, args.star_schema_from),
    ]:
        catalogue = output / name
        sample = build_pixel(args.pixel, kind, source, args.products_dir, args.run_dir,
                             catalogue, args.sha, args.mask, schema_from=schema,
                             tile_source_list=args.tile_list)
        remote = root + '/' + name
        upload_once(client, sample, remote + '/' + sample.relative_to(catalogue).as_posix())
        with tempfile.TemporaryDirectory() as tmp:
            write_catalogue_metadata(tmp, sample, kind, name)
            for relative in ('hats.properties', 'dataset/_common_metadata'):
                uri = remote + '/' + relative
                if not exists(client, uri):
                    upload_once(client, Path(tmp) / relative, uri)
        reindex(client, remote)
    exp_slice = build_exposure_metadata(
        args.pixel, args.exposure_list, args.products_dir, args.run_dir,
        output, args.sha, args.mask,
    )
    upload_once(client, exp_slice, root + '/exposures/by_pixel/' + exp_slice.name)
    maps = build_maps(args.pixel, args.exposure_list, args.products_dir, args.run_dir,
                      output / 'maps', args.sha, args.mask)
    for name, path in maps.items():
        upload_once(client, path, root + '/maps/' + name + '/' + path.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pixel', type=int, required=True)
    for name in ('tile-list', 'exposure-list', 'products-dir', 'run-dir', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--root', required=True, help='VOSpace publication root')
    parser.add_argument('--sha', required=True)
    parser.add_argument('--mask', type=Path, action='append', required=True)
    parser.add_argument('--galaxy-schema-from', type=Path)
    parser.add_argument('--star-schema-from', type=Path)
    args = parser.parse_args()
    from vos import Client
    publish(Client(), args)


if __name__ == '__main__':
    main()
