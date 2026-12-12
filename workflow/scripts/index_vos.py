#!/usr/bin/env python3
"""Rebuild VOSpace HATS partition lists and flat exposure metadata from published leaves."""

import argparse
import csv
import re
import tempfile
from pathlib import Path

from publish_vos import exists


def partitions(client, root):
    """List complete order-5 HATS leaves, ignoring temporary names.

    @sc [label:publication] partition-list-from-listing
    The partition list is derived solely from remote final leaf names, never
    local builds or partial uploads. tests/unit/test_publish_vos.py exercises
    a listing with temporary and locally present but unuploaded files.
    """
    dataset = root.rstrip('/') + '/dataset/Norder=5'
    if not exists(client, dataset):
        return []
    pixels = set()
    for directory in client.listdir(dataset, force=True):
        directory = directory.rstrip('/').rsplit('/', 1)[-1]
        match = re.fullmatch(r'Dir=(\d+)', directory)
        if not match:
            continue
        for name in client.listdir(dataset + '/' + directory, force=True):
            name = name.rsplit('/', 1)[-1]
            leaf = re.fullmatch(r'Npix=(\d+)\.parquet', name)
            if leaf:
                pixel = int(leaf.group(1))
                if 0 <= pixel < 12 * 4 ** 5 and pixel // 10000 * 10000 == int(match.group(1)):
                    pixels.add(pixel)
    return sorted(pixels)


def exposure_slices(client, root):
    """List complete per-pixel exposure metadata leaves, ignoring temporary names."""
    directory = root.rstrip('/') + '/exposures/by_pixel'
    if not exists(client, directory):
        return []
    pixels = set()
    for name in client.listdir(directory, force=True):
        name = name.rsplit('/', 1)[-1]
        leaf = re.fullmatch(r'Npix=(\d+)\.parquet', name)
        if leaf:
            pixel = int(leaf.group(1))
            if 0 <= pixel < 12 * 4 ** 5:
                pixels.add(pixel)
    return sorted(pixels)


def reindex(client, root):
    """Overwrite only partition_info.csv with the remote listing."""
    pixels = partitions(client, root)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / 'partition_info.csv'
        with path.open('w', newline='') as stream:
            writer = csv.writer(stream, lineterminator='\n')
            writer.writerow(['Norder', 'Npix'])
            writer.writerows((5, pixel) for pixel in pixels)
        client.copy(str(path), root.rstrip('/') + '/partition_info.csv', send_md5=True)
    return pixels


def rebuild_exposure_metadata(client, root):
    """Concatenate and deduplicate per-pixel exposure slices into exposure_metadata.parquet."""
    pixels = exposure_slices(client, root)
    if not pixels:
        return []

    import pyarrow as pa
    import pyarrow.parquet as pq

    base = root.rstrip('/')
    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        tables = []
        for pixel in pixels:
            local = tmp_dir / f'Npix={pixel}.parquet'
            client.copy(f'{base}/exposures/by_pixel/Npix={pixel}.parquet', str(local))
            tables.append(pq.read_table(local).replace_schema_metadata(None))
        combined = pa.concat_tables(tables)
        seen = set()
        keep = []
        for idx, exp_id in enumerate(combined['EXP_ID'].to_pylist()):
            if exp_id not in seen:
                seen.add(exp_id)
                keep.append(idx)
        deduped = combined.take(keep).sort_by([('EXP_ID', 'ascending')])
        out = tmp_dir / 'exposure_metadata.parquet'
        pq.write_table(deduped, out, compression='zstd')
        client.copy(str(out), f'{base}/exposure_metadata.parquet', send_md5=True)
    return deduped['EXP_ID'].to_pylist()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', help='VOSpace catalogue or release root')
    parser.add_argument('--exposures', action='store_true',
                        help='Rebuild <root>/exposure_metadata.parquet from exposures/by_pixel leaves')
    args = parser.parse_args()
    from vos import Client
    if args.exposures:
        rebuild_exposure_metadata(Client(), args.root)
    else:
        reindex(Client(), args.root)


if __name__ == '__main__':
    main()
