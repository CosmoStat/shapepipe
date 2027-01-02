#!/usr/bin/env python3
"""Build a local uncut HATS catalogue (galaxies, stars, exposures, maps) from a run.

Works on both flat products directories and sharded survey runs (``shard_*/COMPLETE.json``)
without uploading to VOSpace. Three subcommands split planning, parallel pixel builds
(with optional ``--part K/M`` sharding across Slurm jobs), and final indexing:

    python workflow/scripts/build_catalog.py plan --run-dir RUN --tiles TILES --output OUT
    python workflow/scripts/build_catalog.py build --plan OUT/plan --output OUT --sha SHA --mask MASK... --workers 16
    python workflow/scripts/build_catalog.py finalize --plan OUT/plan --output OUT --sha SHA --mask MASK...
"""

import argparse
import csv
import hashlib
import json
import multiprocessing
import re
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pyarrow.parquet as pq

from build_hats_pixel import (
    HATS_ORDER,
    _exposure_metadata_row,
    build_pixel,
    exposure_metadata_table,
    metadata,
    pixel_path,
    write_catalogue_metadata,
    write_once,
)
from build_map_pixel import build_maps
from pixel_lists import exposure_pairs, tile_pairs, write_pairs
from publication_sources import ProductStore, build_product_index, read_abandoned
from tile_universe import read_tiles


def _part_slice(items, part):
    """Return the 1-indexed K/M slice of ``items`` (round-robin for balanced load)."""
    if not part:
        return list(items)
    k_str, m_str = part.split('/', 1)
    k, m = int(k_str), int(m_str)
    if not (1 <= k <= m):
        raise ValueError(f'Invalid --part {part!r}: need 1 <= K <= M')
    return [item for idx, item in enumerate(items) if idx % m == k - 1]


def plan_catalog(run_dir, output, *, tiles_file=None, pixels_file=None):
    """Scan completed shards once and write pixel/source plans under ``output/plan``."""
    run_path = Path(run_dir)
    out = Path(output)
    plan_dir = out / 'plan'
    plan_dir.mkdir(parents=True, exist_ok=True)

    index_data = build_product_index(run_path)
    index_path = plan_dir / 'product_index.json'
    index_path.write_text(json.dumps(index_data, indent=1) + '\n')

    if tiles_file is not None:
        tiles = read_tiles(tiles_file)
    else:
        tiles = sorted(index_data['tiles'])

    tp = sorted(set(tile_pairs(tiles)))
    ep = sorted(set(exposure_pairs(tp, run_path)))

    tile_list_path = plan_dir / 'pixel_tiles.csv'
    exp_list_path = plan_dir / 'pixel_exposures.csv'
    write_pairs(tile_list_path, 'tile_id', tp)
    write_pairs(exp_list_path, 'exp_id', ep)

    gal_pixels = sorted({p for p, _ in tp})
    star_pixels = sorted({p for p, _ in ep})
    if pixels_file is not None:
        wanted = {int(x) for x in Path(pixels_file).read_text().split() if x.strip()}
        gal_pixels = [p for p in gal_pixels if p in wanted]
        star_pixels = [p for p in star_pixels if p in wanted]

    (plan_dir / 'tiles.txt').write_text(''.join(f'{t}\n' for t in sorted(tiles)))
    (plan_dir / 'galaxy_pixels.txt').write_text(''.join(f'{p}\n' for p in gal_pixels))
    (plan_dir / 'star_pixels.txt').write_text(''.join(f'{p}\n' for p in star_pixels))
    unique_exps = sorted({e for _, e in ep})
    (plan_dir / 'exposures.txt').write_text(''.join(f'{e}\n' for e in unique_exps))

    summary = {
        'run_dir': str(run_path),
        'n_tiles': len(tiles),
        'n_exposures': len(unique_exps),
        'n_galaxy_pixels': len(gal_pixels),
        'n_star_pixels': len(star_pixels),
    }
    (plan_dir / 'plan_summary.json').write_text(json.dumps(summary, indent=1) + '\n')
    print(f'[plan] {summary}', flush=True)
    return summary


_WORKER = {}


def _init_worker(index_path, run_dir, tile_list, exp_list, output, sha, meta,
                 polygon_masks=None):
    _WORKER.update(
        store=ProductStore.open(index_path),
        run_dir=Path(run_dir),
        tile_list=Path(tile_list),
        exp_list=Path(exp_list),
        output=Path(output),
        sha=sha,
        masks=meta,
        polygon_masks=polygon_masks or {},
    )


def _build_galaxy_pixel(pixel):
    out_dir = _WORKER['output'] / 'galaxies'
    target = pixel_path(out_dir, pixel)
    if target.is_file():
        return pixel, pq.read_metadata(target).num_rows, 'cached'
    try:
        path = build_pixel(
            pixel, 'tiles', _WORKER['tile_list'], _WORKER['store'],
            _WORKER['run_dir'], out_dir, _WORKER['sha'], _WORKER['masks'],
            polygon_masks=_WORKER['polygon_masks'] or None,
        )
    except ValueError as exc:
        if '--schema-from is required for an empty pixel' in str(exc):
            return pixel, 0, 'empty'
        raise
    nrows = pq.read_metadata(path).num_rows
    if nrows == 0:
        path.unlink()
        return pixel, 0, 'empty'
    return pixel, nrows, 'built'


def _build_star_pixel(pixel):
    out_dir = _WORKER['output'] / 'stars'
    target = pixel_path(out_dir, pixel)
    if target.is_file():
        return pixel, pq.read_metadata(target).num_rows, 'cached'
    try:
        path = build_pixel(
            pixel, 'stars', _WORKER['exp_list'], _WORKER['store'],
            _WORKER['run_dir'], out_dir, _WORKER['sha'], _WORKER['masks'],
            tile_source_list=_WORKER['tile_list'],
        )
    except ValueError as exc:
        if '--schema-from is required for an empty pixel' in str(exc):
            return pixel, 0, 'empty'
        raise
    nrows = pq.read_metadata(path).num_rows
    if nrows == 0:
        path.unlink()
        return pixel, 0, 'empty'
    return pixel, nrows, 'built'


def _build_map_pixel(pixel):
    out_dir = _WORKER['output'] / 'maps'
    expected = [out_dir / name / f'Npix={pixel}.hsp'
                for name in ('npoint', 'ntaken', 'nexp', 'nflagged')]
    if all(p.is_file() for p in expected):
        return pixel, 'cached'
    build_maps(
        pixel, _WORKER['exp_list'], _WORKER['store'],
        _WORKER['run_dir'], out_dir, _WORKER['sha'], _WORKER['masks'],
    )
    return pixel, 'built'


def _build_exposure_row(exp):
    return _exposure_metadata_row(_WORKER['store'], exp)


def build_products(plan_dir, output, sha, masks, *, workers=1, part=None, only=None,
                   polygon_masks=None):
    """Build galaxies, stars, maps, and exposure metadata for the planned pixels."""
    plan = Path(plan_dir)
    out = Path(output)
    index_path = plan / 'product_index.json'
    index_data = json.loads(index_path.read_text())
    run_dir = Path(index_data['run_dir'])
    tile_list = plan / 'pixel_tiles.csv'
    exp_list = plan / 'pixel_exposures.csv'

    gal_pixels = [int(x) for x in (plan / 'galaxy_pixels.txt').read_text().split() if x.strip()]
    star_pixels = [int(x) for x in (plan / 'star_pixels.txt').read_text().split() if x.strip()]
    exposures = [x.strip() for x in (plan / 'exposures.txt').read_text().splitlines() if x.strip()]

    stages = set(only) if only else {'galaxies', 'stars', 'maps', 'exposures'}
    meta = metadata(sha, masks)
    init_args = (str(index_path), str(run_dir), str(tile_list), str(exp_list),
                 str(out), sha, meta, polygon_masks or {})
    timings = {}

    with ProcessPoolExecutor(
        max_workers=workers,
        mp_context=multiprocessing.get_context('spawn'),
        initializer=_init_worker,
        initargs=init_args,
    ) as pool:
        if 'galaxies' in stages:
            t0 = time.monotonic()
            todo = _part_slice(gal_pixels, part)
            res = list(pool.map(_build_galaxy_pixel, todo))
            dt = time.monotonic() - t0
            n_rows = sum(r[1] for r in res)
            n_nonempty = sum(1 for r in res if r[1] > 0)
            timings['galaxies'] = {'seconds': round(dt, 2), 'pixels': len(todo),
                                   'nonempty_pixels': n_nonempty, 'rows': n_rows}
            print(f'[galaxies] {n_nonempty}/{len(todo)} pixels, {n_rows:,} rows in {dt:.1f}s', flush=True)

        if 'stars' in stages:
            t0 = time.monotonic()
            todo = _part_slice(star_pixels, part)
            res = list(pool.map(_build_star_pixel, todo))
            dt = time.monotonic() - t0
            n_rows = sum(r[1] for r in res)
            n_nonempty = sum(1 for r in res if r[1] > 0)
            timings['stars'] = {'seconds': round(dt, 2), 'pixels': len(todo),
                                'nonempty_pixels': n_nonempty, 'rows': n_rows}
            print(f'[stars] {n_nonempty}/{len(todo)} pixels, {n_rows:,} rows in {dt:.1f}s', flush=True)

        if 'maps' in stages:
            t0 = time.monotonic()
            todo = _part_slice(star_pixels, part)
            res = list(pool.map(_build_map_pixel, todo))
            dt = time.monotonic() - t0
            timings['maps'] = {'seconds': round(dt, 2), 'pixels': len(todo)}
            print(f'[maps] {len(todo)} pixels in {dt:.1f}s', flush=True)

        if 'exposures' in stages:
            # Build once when unsharded or in part 1/M.
            is_first_part = not part or int(part.split('/', 1)[0]) == 1
            if is_first_part:
                t0 = time.monotonic()
                exp_out = out / 'exposure_metadata.parquet'
                abandoned = read_abandoned(run_dir)
                store = ProductStore.open(index_path)
                active_exps = [e for e in exposures if e not in abandoned]
                blocked = [
                    e for e in active_exps
                    if not (
                        store.has_exp(e)
                        and (store.exp_dir(e) / 'manifests' / 'exp_persist.json').is_file()
                    )
                ]
                if blocked:
                    raise RuntimeError(
                        f'Exposure metadata blocked by unfinished exposures: {", ".join(blocked[:10])}'
                    )
                if not exp_out.is_file():
                    rows = list(pool.map(_build_exposure_row, active_exps))
                    rows.sort(key=lambda r: r['EXP_ID'])
                    table = exposure_metadata_table(rows)
                    table = table.replace_schema_metadata(
                        {k.encode(): v.encode() for k, v in meta.items()}
                    )
                    write_once(exp_out, lambda tmp: pq.write_table(table, tmp, compression='zstd'))
                dt = time.monotonic() - t0
                timings['exposures'] = {'seconds': round(dt, 2), 'n_exposures': len(active_exps)}
                print(f'[exposures] {len(active_exps)} exposures in {dt:.1f}s', flush=True)

    return timings


def _local_pixels(catalogue_root):
    """Return sorted (pixel, path) for completed order-5 Parquet partitions."""
    dataset = Path(catalogue_root) / 'dataset' / f'Norder={HATS_ORDER}'
    if not dataset.is_dir():
        return []
    found = []
    for path in sorted(dataset.glob('Dir=*/Npix=*.parquet')):
        m = re.fullmatch(r'Npix=(\d+)\.parquet', path.name)
        if m:
            found.append((int(m.group(1)), path))
    found.sort(key=lambda x: x[0])
    return found


def _write_combined_metadata(catalogue_root, pixel_paths):
    """Write ``dataset/_metadata`` combining all partition footers with relative paths."""
    dataset = Path(catalogue_root) / 'dataset'
    combined = None
    for _, path in pixel_paths:
        rel = path.relative_to(dataset).as_posix()
        meta = pq.read_metadata(path)
        meta.set_file_path(rel)
        if combined is None:
            combined = meta
        else:
            combined.append_row_groups(meta)
    if combined is not None:
        combined.write_metadata_file(str(dataset / '_metadata'))


def _finalize_hats(catalogue_root, kind, name, extra_properties=None):
    """Write partition_info.csv, hats.properties, _common_metadata, and _metadata."""
    root = Path(catalogue_root)
    pixel_paths = _local_pixels(root)
    if not pixel_paths:
        raise RuntimeError(f'No Parquet partitions found under {root}/dataset')

    part_csv = root / 'partition_info.csv'
    with part_csv.open('w', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(['Norder', 'Npix'])
        writer.writerows((HATS_ORDER, pix) for pix, _ in pixel_paths)

    props_path = root / 'hats.properties'
    common_path = root / 'dataset' / '_common_metadata'
    if props_path.exists():
        props_path.unlink()
    if common_path.exists():
        common_path.unlink()
    write_catalogue_metadata(root, pixel_paths[0][1], kind, name)
    if extra_properties:
        text = props_path.read_text()
        for k, v in extra_properties.items():
            text += f'{k}={v}\n'
        props_path.write_text(text)

    _write_combined_metadata(root, pixel_paths)
    total_rows = sum(pq.read_metadata(p).num_rows for _, p in pixel_paths)
    return len(pixel_paths), total_rows


def _count_tile_objects(galaxies_root):
    """Return {tile_id_str: row_count} across all galaxy partitions."""
    counts = {}
    for _, path in _local_pixels(galaxies_root):
        table = pq.read_table(path, columns=['TILE_ID'])
        tids = table['TILE_ID'].to_numpy()
        vals, cnts = _unique_counts(tids)
        for v, c in zip(vals, cnts):
            key = f'{float(v):07.3f}'
            counts[key] = counts.get(key, 0) + int(c)
    return dict(sorted(counts.items()))


def _unique_counts(arr):
    import numpy as np
    return np.unique(arr, return_counts=True)


def finalize_catalog(plan_dir, output, *, sha=None, masks=None):
    """Index local galaxies and stars HATS catalogues and write MANIFEST.json."""
    plan = Path(plan_dir)
    out = Path(output)
    gal_root = out / 'galaxies'
    star_root = out / 'stars'

    # Verify every planned non-abandoned tile is represented in the built partitions
    # before writing MANIFEST.json with status == 'complete'.
    tile_counts = _count_tile_objects(gal_root)
    planned_tiles_file = plan / 'tiles.txt'
    index_path = plan / 'product_index.json'
    if planned_tiles_file.is_file():
        planned = set(read_tiles(planned_tiles_file))
        abandoned = set()
        if index_path.is_file():
            run_dir = Path(json.loads(index_path.read_text())['run_dir'])
            abandoned = read_abandoned(run_dir)
        expected = planned - abandoned
        missing_tiles = sorted(expected - set(tile_counts))
        if missing_tiles:
            raise RuntimeError(
                f'Incomplete build: {len(missing_tiles)} planned tile(s) missing '
                f'from galaxies partitions (first 10: {", ".join(missing_tiles[:10])})'
            )

    exp_path = out / 'exposure_metadata.parquet'
    n_exposures = pq.read_metadata(exp_path).num_rows if exp_path.is_file() else 0

    manifest = {
        'status': 'complete',
        'tiles': {t: {'objects': n} for t, n in tile_counts.items()},
        'n_tiles': len(tile_counts),
        'n_exposures': n_exposures,
    }
    if sha:
        manifest['code_sha'] = sha
    if masks:
        manifest['masks'] = json.loads(metadata(sha or 'unknown', masks)['MASKS'])
    manifest_bytes = (json.dumps(manifest, indent=1) + '\n').encode()
    manifest_path = out / 'MANIFEST.json'
    manifest_path.write_bytes(manifest_bytes)
    manifest_sha = hashlib.sha256(manifest_bytes).hexdigest()

    n_gal_pix, n_gal_rows = _finalize_hats(
        gal_root, 'tiles', 'galaxies',
        extra_properties={'source_manifest_sha256': manifest_sha},
    )
    if (star_root / 'dataset').is_dir() and _local_pixels(star_root):
        n_star_pix, n_star_rows = _finalize_hats(star_root, 'stars', 'stars')
    else:
        n_star_pix, n_star_rows = 0, 0

    summary = {
        'galaxies_pixels': n_gal_pix,
        'galaxies_rows': n_gal_rows,
        'stars_pixels': n_star_pix,
        'stars_rows': n_star_rows,
        'n_tiles': len(tile_counts),
        'n_exposures': n_exposures,
        'manifest_sha256': manifest_sha,
    }
    print(f'[finalize] {summary}', flush=True)
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='cmd', required=True)

    p_plan = sub.add_parser('plan', help='Scan completed shards and write pixel plans')
    p_plan.add_argument('--run-dir', type=Path, required=True)
    p_plan.add_argument('--output', type=Path, required=True)
    p_plan.add_argument('--tiles', type=Path, default=None)
    p_plan.add_argument('--pixels', type=Path, default=None)

    p_build = sub.add_parser('build', help='Build planned pixels locally in parallel')
    p_build.add_argument('--plan', type=Path, required=True)
    p_build.add_argument('--output', type=Path, required=True)
    p_build.add_argument('--sha', required=True)
    p_build.add_argument('--mask', type=Path, action='append', required=True)
    p_build.add_argument('--workers', type=int, default=1)
    p_build.add_argument('--part', default=None, help='1-indexed K/M slice for job arrays')
    p_build.add_argument(
        '--polygon-mask',
        action='append',
        default=[],
        metavar='COL=PATH',
        help='Append boolean sky-polygon mask column COL from CSV PATH to galaxies',
    )
    p_build.add_argument(
        '--only',
        action='append',
        choices=('galaxies', 'stars', 'maps', 'exposures'),
        default=None,
    )

    p_fin = sub.add_parser('finalize', help='Write HATS metadata, partition lists, and MANIFEST.json')
    p_fin.add_argument('--plan', type=Path, required=True)
    p_fin.add_argument('--output', type=Path, required=True)
    p_fin.add_argument('--sha', default=None)
    p_fin.add_argument('--mask', type=Path, action='append', default=None)

    args = parser.parse_args(argv)
    if args.cmd == 'plan':
        plan_catalog(args.run_dir, args.output, tiles_file=args.tiles, pixels_file=args.pixels)
    elif args.cmd == 'build':
        poly_masks = {}
        for spec in args.polygon_mask:
            col, path = spec.split('=', 1)
            poly_masks[col] = Path(path)
        build_products(
            args.plan, args.output, args.sha, args.mask,
            workers=args.workers, part=args.part, only=args.only,
            polygon_masks=poly_masks or None,
        )
    elif args.cmd == 'finalize':
        finalize_catalog(args.plan, args.output, sha=args.sha, masks=args.mask)


if __name__ == '__main__':
    main()
