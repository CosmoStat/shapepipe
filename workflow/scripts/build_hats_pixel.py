#!/usr/bin/env python3
"""Build one fixed-order HATS pixel from a run's durable products.

The source list is the planning output, not a directory scan. Pass every
configured external mask file; each is read only to compute its SHA-256.
"""

import argparse
from fnmatch import fnmatch
from functools import lru_cache
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile

import h5py
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from hats.io.file_io import get_parquet_write_table_kwargs
from hats.pixel_math import compute_spatial_index
from scipy.spatial import cKDTree
from shapepipe.utilities.final_cat import read_final_cat

import merge_star_cat
from publication_sources import ProductStore, check_exposure_pixels, finished_sources
from tile_universe import primary_mask

# @sc [decision:survey_publication.row_partitioning]
HATS_ORDER = 5

# Gaussian FWHM / sigma conversion: 2 * sqrt(2 * ln 2).
SIGMA_TO_FWHM = math.sqrt(8.0 * math.log(2.0))

# Maximum angular separation for matching per-exposure validation stars to
# PRIMARY == True DR6 tile detections (Run-1 benchmark: 99.47% matched,
# median separation 10.6 mas, p99 45.8 mas, flat plateau across 0.3"-1.0").
STAR_MATCH_RADIUS_ARCSEC = 0.5

# Sky-coordinate HSM moments: FWHM_* in arcsec, T_* in arcsec^2, G1/G2 reduced shear.
EXPOSURE_METADATA_SCHEMA = pa.schema([
    pa.field('EXP_ID', pa.string(), nullable=False),
    pa.field('RA_DEG', pa.float64()),
    pa.field('DEC_DEG', pa.float64()),
    pa.field('MJD_OBS', pa.float64()),
    pa.field('EXPTIME', pa.float32()),
    pa.field('AIRMASS', pa.float32()),
    pa.field('QRUNID', pa.string()),
    pa.field('CRUNID', pa.string()),
    pa.field('RUNID', pa.string()),
    pa.field('PHOTZP', pa.float32()),
    pa.field('SPOZPMED', pa.float32()),
    pa.field('TEMPERAT', pa.float32()),
    pa.field('RELHUMID', pa.float32()),
    pa.field('WDSEEMED', pa.float32()),
    pa.field('FWHM_STAR_MEDIAN', pa.float32()),
    pa.field('FWHM_STAR_P16', pa.float32()),
    pa.field('FWHM_STAR_P84', pa.float32()),
    pa.field('FWHM_STAR_IQR', pa.float32()),
    pa.field('FWHM_PSF_MEDIAN', pa.float32()),
    pa.field('T_STAR_MEDIAN', pa.float32()),
    pa.field('T_PSF_MEDIAN', pa.float32()),
    pa.field('DT_FRAC', pa.float32()),
    pa.field('G1_STAR_MEDIAN', pa.float32()),
    pa.field('G2_STAR_MEDIAN', pa.float32()),
    pa.field('DG1_MEAN', pa.float32()),
    pa.field('DG2_MEAN', pa.float32()),
    pa.field('N_STARS_CLEAN', pa.int32(), nullable=False),
    pa.field('N_CCDS_VALID', pa.int16(), nullable=False),
])


@lru_cache(maxsize=64)
def _hash_masks(key):
    records = []
    for path_str, _size, _mtime_ns in key:
        digest = hashlib.sha256()
        with Path(path_str).open('rb') as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b''):
                digest.update(block)
        records.append({'path': path_str, 'sha256': digest.hexdigest()})
    return json.dumps(records, separators=(',', ':'))


def metadata(sha, mask):
    """Return provenance, hashing each external mask without copying it.

    @sc [label:provenance] code-sha-in-file
    Every output carries the ShapePipe code SHA and the paths and SHA-256s of
    the external masks. tests/unit/test_publication_pixel.py reads them back.
    """
    if isinstance(mask, dict) and 'SPSHA' in mask and 'MASKS' in mask:
        return dict(mask)
    if not sha:
        raise ValueError("ShapePipe code SHA is required")
    masks = [mask] if isinstance(mask, (str, Path)) else list(mask)
    if not masks:
        raise ValueError('At least one configured mask is required')
    key = tuple(
        (str(p), st.st_size, st.st_mtime_ns)
        for p in masks
        for st in (Path(p).stat(),)
    )
    return {'SPSHA': sha, 'MASKS': _hash_masks(key)}


def write_once(path, writer):
    """Publish complete files without overwriting an existing destination."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix='.publication-', dir=path.parent, suffix=path.suffix)
    os.close(fd)
    try:
        writer(Path(tmp))
        os.link(tmp, path)
    finally:
        Path(tmp).unlink(missing_ok=True)


def pixel_path(root, pixel):
    """Return the HATS order-5 path for a pixel."""
    return Path(root) / 'dataset' / 'Norder=5' / f'Dir={pixel // 10000 * 10000}' / f'Npix={pixel}.parquet'


def exposure_slice_path(root, pixel):
    """Return the write-once per-pixel exposure metadata slice path."""
    return Path(root) / 'exposures' / 'by_pixel' / f'Npix={pixel}.parquet'


def object_id_column(path):
    """The column of a tile catalogue that is published as ``OBJECT_ID``.

    @sc [label:schema] hats-object-id
    Published galaxies and stars carry one key, ``OBJECT_ID``: the tile
    catalogue's own ``OBJECT_ID`` (10^12 + TILE_ID * 10^6 + NUMBER) where it
    has one, which its photometry and photo-z tables share, else its
    ``TILE_UNIQUE_ID``, shared with PhotoPipe's. Galaxies take it as their key
    (:func:`publish_object_id`) and stars from the galaxy they match
    (:func:`_load_primary_tile_references`), so a join of the two is by it.
    """
    with h5py.File(path, 'r') as cat:
        return 'OBJECT_ID' if 'OBJECT_ID' in cat else 'TILE_UNIQUE_ID'


def publish_object_id(table, key):
    """Publish column ``key`` as ``OBJECT_ID``, and no second object key."""
    if key == 'OBJECT_ID':
        return table.select([n for n in table.schema.names if n != 'TILE_UNIQUE_ID'])
    return table.rename_columns(['OBJECT_ID' if n == key else n for n in table.schema.names])


def position_columns(kind, names):
    """The columns holding a row's position: ``RA``, ``DEC`` of a star and of a
    row of per-image detection, else the tile object's ``XWIN_WORLD``,
    ``YWIN_WORLD``."""
    return ('RA', 'DEC') if kind == 'stars' or 'RA' in names else ('XWIN_WORLD', 'YWIN_WORLD')


def _sky_to_unit_xyz(ra_deg, dec_deg):
    """Convert right ascension and declination in degrees to 3D unit vectors."""
    ra = np.deg2rad(np.asarray(ra_deg, dtype=np.float64))
    dec = np.deg2rad(np.asarray(dec_deg, dtype=np.float64))
    cos_dec = np.cos(dec)
    return np.column_stack((cos_dec * np.cos(ra), cos_dec * np.sin(ra), np.sin(dec)))


def match_star_object_ids(star_ra, star_dec, ref_ra, ref_dec, ref_ids,
                          max_sep_arcsec=STAR_MATCH_RADIUS_ARCSEC):
    """Assign nullable ``OBJECT_ID`` to stars from nearest primary tile detections.

    @sc [label:schema] star-object-id-from-primary-tiles
    Validation stars match within ``STAR_MATCH_RADIUS_ARCSEC`` on the unit
    sphere to ``PRIMARY == True`` tile detections loaded before pixel slicing,
    yielding one canonical ``OBJECT_ID`` across exposures and tile overlaps,
    and Parquet ``NULL`` for unmatched or non-finite-coordinate rows.
    """
    star_ra = np.asarray(star_ra, dtype=np.float64)
    star_dec = np.asarray(star_dec, dtype=np.float64)
    n_stars = len(star_ra)
    if n_stars == 0:
        return pa.array([], type=pa.int64())

    ref_ra = np.asarray(ref_ra, dtype=np.float64)
    ref_dec = np.asarray(ref_dec, dtype=np.float64)
    ref_ids = np.asarray(ref_ids, dtype=np.int64)
    ref_ok = np.isfinite(ref_ra) & np.isfinite(ref_dec)
    ref_ra, ref_dec, ref_ids = ref_ra[ref_ok], ref_dec[ref_ok], ref_ids[ref_ok]
    if len(ref_ids) == 0:
        return pa.nulls(n_stars, type=pa.int64())

    values = np.zeros(n_stars, dtype=np.int64)
    matched = np.zeros(n_stars, dtype=bool)
    star_ok = np.isfinite(star_ra) & np.isfinite(star_dec)
    if not np.any(star_ok):
        return pa.nulls(n_stars, type=pa.int64())

    tree = cKDTree(_sky_to_unit_xyz(ref_ra, ref_dec))
    max_chord = 2.0 * math.sin(math.radians(max_sep_arcsec / 3600.0) / 2.0)
    dist, idx = tree.query(
        _sky_to_unit_xyz(star_ra[star_ok], star_dec[star_ok]),
        distance_upper_bound=max_chord,
    )
    ok_indices = np.flatnonzero(star_ok)
    hit = np.isfinite(dist)
    matched[ok_indices[hit]] = True
    values[ok_indices[hit]] = ref_ids[idx[hit]]
    return pa.array(values, mask=~matched, type=pa.int64())


def _load_primary_tile_references(pixel, tile_source_list, products, run_dir):
    """Load pre-slice PRIMARY tile coordinates and ``OBJECT_ID`` for one pixel."""
    store = ProductStore.open(products)
    tiles = finished_sources(pixel, 'tiles', tile_source_list, store, run_dir)
    ra_parts, dec_parts, id_parts = [], [], []
    for unit in tiles:
        path = store.tile_dir(unit) / f'final_cat-{unit}.hdf5'
        key = object_id_column(path)
        with h5py.File(path, 'r') as cat:
            has_slot = 'NGMIX_SLOT' in cat
        cols = ['XWIN_WORLD', 'YWIN_WORLD', key] + (['NGMIX_SLOT'] if has_slot else [])
        data = read_final_cat(path, cols)
        if len(data) == 0:
            continue
        ra = np.asarray(data['XWIN_WORLD'], dtype=np.float64)
        dec = np.asarray(data['YWIN_WORLD'], dtype=np.float64)
        keep = primary_mask(unit, ra, dec) & np.isfinite(ra) & np.isfinite(dec)
        if has_slot:
            keep &= np.asarray(data['NGMIX_SLOT']) == 0
        if not np.any(keep):
            continue
        ra_parts.append(ra[keep])
        dec_parts.append(dec[keep])
        id_parts.append(np.asarray(data[key], dtype=np.int64)[keep])
    if not ra_parts:
        return (np.empty(0, dtype=np.float64),
                np.empty(0, dtype=np.float64),
                np.empty(0, dtype=np.int64))
    return (np.concatenate(ra_parts),
            np.concatenate(dec_parts),
            np.concatenate(id_parts))


def _array_table(data):
    columns = {}
    for name in data.dtype.names:
        values = data[name]
        values = values.astype(values.dtype.newbyteorder('='), copy=False)
        if values.ndim == 1:
            columns[name] = pa.array(values, from_pandas=False)
        else:
            element_type = pa.from_numpy_dtype(values.dtype)
            for _ in values.shape[1:]:
                element_type = pa.list_(element_type)
            columns[name] = pa.array(values.tolist(), type=element_type, from_pandas=False)
    return pa.table(columns)


def _star_rows(products, exp):
    store = ProductStore.open(products)
    exp_base = store.exp_dir(exp)
    manifest = exp_base / 'manifests' / 'exp_persist.json'
    if json.loads(manifest.read_text()).get('no_usable_psf') is not None:
        return None
    data = merge_star_cat.read_exposure(exp, exp_base / 'psf' / f'{exp}.tar')
    table = _array_table(data)
    # read_exposure supplies EXP_ID as fixed-width bytes; publish it as UTF-8
    # text so leading zeros survive and readers get strings.
    index = table.schema.get_field_index('EXP_ID')
    table = table.set_column(index, 'EXP_ID', table['EXP_ID'].cast(pa.string()))
    return table


def build_pixel(pixel, kind, source_list, products_dir, run_dir, output, sha, mask,
                columns=None, schema_from=None, tile_source_list=None,
                polygon_masks=None):
    """Build a pixel after all sources have succeeded or been abandoned.

    @sc [decision:survey_publication.row_partitioning,decision:survey_publication.pixel_completeness,decision:survey_publication.primary_overlap_flag,label:selection] pixel-rows-exact
    Each listed successful source contributes every row whose own position is
    in this pixel exactly once, and galaxy pixels carry boolean PRIMARY from
    each tile's fixed primary cell. tests/unit/test_publication_pixel.py
    compares the reassembled pixels with the input rows, including overlaps.
    """
    if pixel < 0 or pixel >= 12 * 4 ** HATS_ORDER:
        raise ValueError(f'Invalid order-5 pixel {pixel}')
    if kind not in ('tiles', 'stars'):
        raise ValueError(f'Unknown catalogue kind {kind}')
    if kind == 'stars' and tile_source_list is None:
        raise ValueError('tile_source_list is required when building stars')
    store = ProductStore.open(products_dir)
    units = finished_sources(pixel, kind, source_list, store, run_dir)
    pieces = []
    for unit in units:
        if kind == 'tiles':
            path = store.tile_dir(unit) / f'final_cat-{unit}.hdf5'
            key = object_id_column(path)
            # A column list may name either key; the published one is read.
            wanted = columns and list(dict.fromkeys(
                key if c in ('OBJECT_ID', 'TILE_UNIQUE_ID') else c for c in columns))
            rows = read_final_cat(path, wanted)
            table = publish_object_id(_array_table(rows), key)
        else:
            table = _star_rows(store, unit)
            if table is None:  # none of its CCDs has a PSF
                continue
        ra, dec = position_columns(kind, table.schema.names)
        spatial = compute_spatial_index(table[ra].to_numpy(), table[dec].to_numpy())
        if kind == 'stars':
            check_exposure_pixels(source_list, unit, np.unique(spatial >> 48))
        table = table.append_column('_healpix_29', pa.array(spatial, type=pa.int64()))
        if kind == 'tiles':
            primary = primary_mask(unit, table[ra].to_numpy(), table[dec].to_numpy())
            table = table.append_column('PRIMARY', pa.array(primary, type=pa.bool_()))
            if polygon_masks:
                from shapepipe.utilities.hsc_misplaced import points_in_sky_polygons

                ra_arr = table[ra].to_numpy(zero_copy_only=False)
                dec_arr = table[dec].to_numpy(zero_copy_only=False)
                for col_name, csv_path in polygon_masks.items():
                    flagged = points_in_sky_polygons(ra_arr, dec_arr, csv_path)
                    table = table.append_column(col_name, pa.array(flagged, type=pa.bool_()))
        pieces.append(table.filter(pa.array((spatial >> 48) == pixel)))
    if pieces:
        result = pa.concat_tables(pieces).sort_by([('_healpix_29', 'ascending')])
        if kind == 'stars':
            ref_ra, ref_dec, ref_ids = _load_primary_tile_references(
                pixel, tile_source_list, store, run_dir
            )
            obj_ids = match_star_object_ids(
                result['RA'].to_numpy(zero_copy_only=False),
                result['DEC'].to_numpy(zero_copy_only=False),
                ref_ra, ref_dec, ref_ids,
            )
            result = result.append_column('OBJECT_ID', obj_ids)
    elif schema_from:
        schema = pq.read_schema(schema_from)
        result = pa.Table.from_batches([], schema=schema)
    else:
        raise ValueError('No successful sources; --schema-from is required for an empty pixel')
    result = result.replace_schema_metadata({k.encode(): v.encode() for k, v in metadata(sha, mask).items()})
    path = pixel_path(output, pixel)
    write_once(path, lambda tmp: pq.write_table(result, tmp, **get_parquet_write_table_kwargs(
        result.schema, write_table_kwargs={
            'row_group_size': 32768, 'compression': 'zstd', 'compression_level': 3,
        })))
    return path


def summarize_exposure_stars(data, n_ccds_valid=None):
    """Compute per-exposure validation-star HSM seeing statistics from one exposure's rows.

    @sc [label:schema] exposure-seeing-from-validation-stars
    Per-exposure seeing is median flag-clean validation-star HSM FWHM in arcsec
    (``SIGMA_TO_FWHM * sqrt(HSM_T_STAR / 2)``) aggregated across every validated
    CCD in ``<exp>.tar``. ``DT_FRAC`` is the ratio of sums
    ``sum(HSM_T_PSF - HSM_T_STAR) / sum(HSM_T_STAR)``, and ``DG1_MEAN`` /
    ``DG2_MEAN`` use the same PSF-minus-star sign convention on reduced shear.
    """
    t_star = np.asarray(data['HSM_T_STAR'], dtype=np.float64)
    t_psf = np.asarray(data['HSM_T_PSF'], dtype=np.float64)
    g1_star = np.asarray(data['HSM_G1_STAR'], dtype=np.float64)
    g2_star = np.asarray(data['HSM_G2_STAR'], dtype=np.float64)
    g1_psf = np.asarray(data['HSM_G1_PSF'], dtype=np.float64)
    g2_psf = np.asarray(data['HSM_G2_PSF'], dtype=np.float64)
    flag_star = np.asarray(data['HSM_FLAG_STAR'])
    flag_psf = np.asarray(data['HSM_FLAG_PSF'])

    ok = (
        (flag_star == 0)
        & (flag_psf == 0)
        & np.isfinite(t_star) & (t_star > 0)
        & np.isfinite(t_psf) & (t_psf > 0)
        & np.isfinite(g1_star) & np.isfinite(g2_star)
        & np.isfinite(g1_psf) & np.isfinite(g2_psf)
        & (np.asarray(data['GAIA_BINARY']) == 0)  # single stars, held out of the fit
    )
    n_clean = int(ok.sum())
    if n_ccds_valid is None:
        n_ccds_valid = int(len(np.unique(data['CCD_NB']))) if len(data) else 0
    summary = {
        'FWHM_STAR_MEDIAN': None,
        'FWHM_STAR_P16': None,
        'FWHM_STAR_P84': None,
        'FWHM_STAR_IQR': None,
        'FWHM_PSF_MEDIAN': None,
        'T_STAR_MEDIAN': None,
        'T_PSF_MEDIAN': None,
        'DT_FRAC': None,
        'G1_STAR_MEDIAN': None,
        'G2_STAR_MEDIAN': None,
        'DG1_MEAN': None,
        'DG2_MEAN': None,
        'N_STARS_CLEAN': n_clean,
        'N_CCDS_VALID': int(n_ccds_valid),
    }
    if n_clean > 0:
        fwhm_star = SIGMA_TO_FWHM * np.sqrt(t_star[ok] / 2.0)
        fwhm_psf = SIGMA_TO_FWHM * np.sqrt(t_psf[ok] / 2.0)
        q16, q25, q50, q75, q84 = np.percentile(fwhm_star, [16, 25, 50, 75, 84])
        summary.update({
            'FWHM_STAR_MEDIAN': float(q50),
            'FWHM_STAR_P16': float(q16),
            'FWHM_STAR_P84': float(q84),
            'FWHM_STAR_IQR': float(q75 - q25),
            'FWHM_PSF_MEDIAN': float(np.median(fwhm_psf)),
            'T_STAR_MEDIAN': float(np.median(t_star[ok])),
            'T_PSF_MEDIAN': float(np.median(t_psf[ok])),
            'DT_FRAC': float(np.sum(t_psf[ok] - t_star[ok]) / np.sum(t_star[ok])),
            'G1_STAR_MEDIAN': float(np.median(g1_star[ok])),
            'G2_STAR_MEDIAN': float(np.median(g2_star[ok])),
            'DG1_MEAN': float(np.mean(g1_psf[ok] - g1_star[ok])),
            'DG2_MEAN': float(np.mean(g2_psf[ok] - g2_star[ok])),
        })
    return summary


def _exposure_metadata_row(products, exp):
    """Build one exposure's metadata row from ``exp_persist.json`` and its tar."""
    store = ProductStore.open(products)
    exp_base = store.exp_dir(exp)
    manifest = exp_base / 'manifests' / 'exp_persist.json'
    record = json.loads(manifest.read_text())
    files = record.get('files', [])
    n_ccds = sum(1 for f in files if fnmatch(f['name'], merge_star_cat.MEMBER_PATTERN))
    if record.get('no_usable_psf') is not None:
        stars = {'N_STARS_CLEAN': 0, 'N_CCDS_VALID': 0}
    else:
        data = merge_star_cat.read_exposure(exp, exp_base / 'psf' / f'{exp}.tar')
        stars = summarize_exposure_stars(data, n_ccds_valid=n_ccds if files else None)
    header = record.get('exposure_header') or {}
    row = {field.name: None for field in EXPOSURE_METADATA_SCHEMA}
    row.update({k: v for k, v in header.items() if k in row})
    row.update(stars)
    row['EXP_ID'] = str(exp)
    return row


def exposure_metadata_table(rows):
    """Build a schema-pinned Arrow table from exposure metadata dicts."""
    columns = {}
    for field in EXPOSURE_METADATA_SCHEMA:
        values = [row.get(field.name) for row in rows]
        columns[field.name] = pa.array(values, type=field.type)
    return pa.table(columns, schema=EXPOSURE_METADATA_SCHEMA)


def build_exposure_metadata(pixel, source_list, products_dir, run_dir, output, sha, mask):
    """Build the write-once per-pixel exposure metadata Parquet slice."""
    if pixel < 0 or pixel >= 12 * 4 ** HATS_ORDER:
        raise ValueError(f'Invalid order-5 pixel {pixel}')
    store = ProductStore.open(products_dir)
    units = sorted(finished_sources(pixel, 'stars', source_list, store, run_dir))
    rows = [_exposure_metadata_row(store, exp) for exp in units]
    table = exposure_metadata_table(rows)
    table = table.replace_schema_metadata(
        {k.encode(): v.encode() for k, v in metadata(sha, mask).items()}
    )
    path = exposure_slice_path(output, pixel)
    write_once(path, lambda tmp: pq.write_table(table, tmp, compression='zstd'))
    return path


def write_catalogue_metadata(root, sample, kind, name):
    """Write HATS properties and common schema once, without row counts."""
    if kind not in ('tiles', 'stars'):
        raise ValueError(kind)
    schema = pq.read_schema(sample).remove_metadata()
    ra, dec = position_columns(kind, schema.names)
    props = (f'#HATS catalog\nobs_collection={name}\ndataproduct_type=object\n'
             f'hats_col_ra={ra}\nhats_col_dec={dec}\nhats_col_healpix=_healpix_29\n'
             'hats_col_healpix_order=29\nhats_npix_suffix=.parquet\nhats_order=5\n')
    root = Path(root)
    write_once(root / 'hats.properties', lambda p: p.write_text(props))
    write_once(root / 'dataset' / '_common_metadata', lambda p: pq.write_metadata(schema, p))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    build = sub.add_parser('build')
    build.add_argument('--pixel', type=int, required=True)
    build.add_argument('--kind', choices=['tiles', 'stars'], required=True)
    for arg in ('source-list', 'products-dir', 'run-dir', 'output'):
        build.add_argument('--' + arg, type=Path, required=True)
    build.add_argument('--mask', type=Path, action='append', required=True,
                       help='Configured mask file; repeat for every mask')
    build.add_argument('--sha', required=True)
    build.add_argument('--param-file', type=Path)
    build.add_argument('--schema-from', type=Path)
    build.add_argument('--tile-source-list', type=Path,
                       help='Pixel tile list used to match star OBJECT_IDs against PRIMARY detections')
    exp_cmd = sub.add_parser('exposures')
    exp_cmd.add_argument('--pixel', type=int, required=True)
    for arg in ('source-list', 'products-dir', 'run-dir', 'output'):
        exp_cmd.add_argument('--' + arg, type=Path, required=True)
    exp_cmd.add_argument('--mask', type=Path, action='append', required=True,
                         help='Configured mask file; repeat for every mask')
    exp_cmd.add_argument('--sha', required=True)
    info = sub.add_parser('metadata')
    info.add_argument('--root', type=Path, required=True)
    info.add_argument('--sample', type=Path, required=True)
    info.add_argument('--kind', choices=['tiles', 'stars'], required=True)
    info.add_argument('--name', required=True)
    args = parser.parse_args()
    if args.command == 'metadata':
        write_catalogue_metadata(args.root, args.sample, args.kind, args.name)
    elif args.command == 'exposures':
        build_exposure_metadata(args.pixel, args.source_list, args.products_dir,
                                args.run_dir, args.output, args.sha, args.mask)
    else:
        columns = None
        if args.param_file:
            columns = [line.split('#', 1)[0].strip() for line in args.param_file.read_text().splitlines()]
            columns = [line for line in columns if line]
        build_pixel(args.pixel, args.kind, args.source_list, args.products_dir, args.run_dir,
                    args.output, args.sha, args.mask, columns, args.schema_from,
                    tile_source_list=args.tile_source_list)


if __name__ == '__main__':
    main()
