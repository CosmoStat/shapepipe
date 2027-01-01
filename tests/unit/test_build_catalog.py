"""End-to-end local HATS catalogue build from a sharded run."""

import io
import json
import sqlite3
import sys
import tarfile
from pathlib import Path

import h5py
import hats
import healsparse as hsp
import numpy as np
import pyarrow.parquet as pq
import pytest
from astropy.io import fits
from hats.pixel_math import compute_spatial_index

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'workflow/scripts'))
import build_catalog as bc  # noqa: E402
import merge_star_cat  # noqa: E402
from shapepipe.utilities.cfis import get_native_object_id, get_tile_id  # noqa: E402


def _write_exp(prod_dir, exp, ra, dec, pixels_17):
    base = prod_dir / 'exp' / exp[:2] / exp
    (base / 'psf').mkdir(parents=True, exist_ok=True)
    (base / 'maps').mkdir(parents=True, exist_ok=True)
    (base / 'manifests').mkdir(parents=True, exist_ok=True)
    tar_path = base / 'psf' / f'{exp}.tar'
    with tarfile.open(tar_path, 'w') as tar:
        cols = []
        for name in merge_star_cat.COLUMNS:
            if name == 'RA':
                arr = ra
            elif name == 'DEC':
                arr = dec
            elif name in ('HSM_T_STAR', 'HSM_T_PSF'):
                arr = np.full(len(ra), 0.20, dtype=np.float64)
            elif 'FLAG' in name:
                arr = np.zeros(len(ra), dtype=np.int16)
            else:
                arr = np.zeros(len(ra), dtype=np.float64)
            cols.append(fits.Column(name=name, format='I' if 'FLAG' in name else 'D', array=arr))
        buf = io.BytesIO()
        fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(), fits.BinTableHDU.from_columns(cols)]).writeto(buf)
        raw = buf.getvalue()
        info = tarfile.TarInfo(f'validation_psf-{exp}-0.fits')
        info.size = len(raw)
        tar.addfile(info, io.BytesIO(raw))
    (base / 'manifests' / 'exp_persist.json').write_text(json.dumps({
        'status': 'complete',
        'files': [{'name': f'validation_psf-{exp}-0.fits'}],
        'exposure_header': {'MJD_OBS': 59000.5, 'AIRMASS': 1.15},
    }))
    (base / 'manifests' / 'exp_maps.json').write_text(json.dumps({'status': 'complete'}))
    frag = hsp.HealSparseMap.make_empty(128, 131072, np.uint16)
    frag[np.asarray(pixels_17, dtype=np.int64)] = np.full(len(pixels_17), 7, dtype=np.uint16)
    frag.write(str(base / 'maps' / f'maps-{exp}.hsp'), clobber=True)


def _write_shard(run_dir, shard_name, tile, exp, ra, dec, pixels_17):
    sdir = run_dir / shard_name
    prod = sdir / 'products'
    tdir = prod / 'tiles' / tile[:2] / tile
    tdir.mkdir(parents=True)
    (tdir / 'tile_make_cat.json').write_text('{}')
    nums = np.arange(1, len(ra) + 1, dtype=np.int64)
    oids = get_native_object_id(get_tile_id(tile), nums)
    with h5py.File(tdir / f'final_cat-{tile}.hdf5', 'w') as f:
        f['RA'] = ra
        f['DEC'] = dec
        f['XWIN_WORLD'] = ra
        f['YWIN_WORLD'] = dec
        f['TILE_ID'] = np.full(len(ra), float(tile), dtype=np.float64)
        f['NUMBER'] = nums.astype(np.int32)
        f['NGMIX_SLOT'] = np.zeros(len(ra), dtype=np.int16)
        f['OBJECT_ID'] = oids
        f['TILE_UNIQUE_ID'] = oids - 10**12
    _write_exp(prod, exp, ra[:2], dec[:2], pixels_17)
    idx_dir = prod / 'index'
    idx_dir.mkdir(parents=True)
    with sqlite3.connect(idx_dir / 'run_index.sqlite') as conn:
        conn.execute('CREATE TABLE tiles(tile_id TEXT PRIMARY KEY, ra_dir TEXT, n_exp INTEGER)')
        conn.execute('CREATE TABLE exposures(exp_id TEXT PRIMARY KEY, name TEXT NOT NULL)')
        conn.execute('CREATE TABLE tile_exposures(tile_id TEXT, exp_id TEXT, PRIMARY KEY (tile_id, exp_id))')
        conn.execute('INSERT INTO tiles VALUES (?, ?, ?)', (tile, tile[:2], 1))
        conn.execute('INSERT INTO exposures VALUES (?, ?)', (exp, exp))
        conn.execute('INSERT INTO tile_exposures VALUES (?, ?)', (tile, exp))
    (sdir / 'COMPLETE.json').write_text(json.dumps({'exit_code': 0}))


def test_local_sharded_catalog_build_and_finalize(tmp_path):
    run_dir = tmp_path / 'survey'
    mask = tmp_path / 'mask.hsp'
    mask.write_bytes(b'mask-data')

    # Two neighboring tiles in separate shards sharing one exposure.
    t1, t2 = '100.240', '101.240'
    # Centres near dec = 30 deg: ra1 = 57.735, ra2 = 58.312
    ra1 = np.array([57.65, 57.73, 57.80, 57.95], dtype=np.float64)
    dec1 = np.full(4, 30.0)
    ra2 = np.array([58.15, 58.31, 58.40], dtype=np.float64)
    dec2 = np.full(3, 30.0)
    pix5_1 = int(compute_spatial_index(ra1[:1], dec1[:1])[0] >> 48)
    pix17 = [(pix5_1 << 24) + 10, (pix5_1 << 24) + 11]

    _write_shard(run_dir, 'shard_00001', t1, '2079614', ra1, dec1, pix17)
    _write_shard(run_dir, 'shard_00002', t2, '2079614', ra2, dec2, pix17)

    out = tmp_path / 'catalog'
    plan = bc.plan_catalog(run_dir, out)
    assert plan['n_tiles'] == 2
    assert plan['n_exposures'] == 1

    bc.build_products(out / 'plan', out, 'deadbeef', [mask], workers=1)
    summary = bc.finalize_catalog(out / 'plan', out, sha='deadbeef', masks=[mask])

    assert summary['galaxies_rows'] == 7
    assert summary['stars_rows'] == 2
    assert summary['n_exposures'] == 1

    gal_cat = hats.read_hats(out / 'galaxies')
    assert 'PRIMARY' in gal_cat.schema.names
    assert 'OBJECT_ID' in gal_cat.schema.names
    assert 'TILE_UNIQUE_ID' not in gal_cat.schema.names
    assert (out / 'galaxies' / 'dataset' / '_metadata').is_file()

    star_cat = hats.read_hats(out / 'stars')
    assert 'OBJECT_ID' in star_cat.schema.names

    exp_tab = pq.read_table(out / 'exposure_metadata.parquet')
    assert exp_tab['EXP_ID'].to_pylist() == ['2079614']
    assert exp_tab['N_STARS_CLEAN'].to_pylist() == [2]

    manifest = json.loads((out / 'MANIFEST.json').read_text())
    assert manifest['status'] == 'complete'
    assert manifest['tiles'] == {t1: {'objects': 4}, t2: {'objects': 3}}
    assert f"source_manifest_sha256={summary['manifest_sha256']}" in (
        out / 'galaxies' / 'hats.properties'
    ).read_text()


def test_flat_run_part_sharding_and_shared_exp_preference(tmp_path):
    """Flat products/ runs work, shared exposures prefer shards with exp_maps.json,
    --part K/M splits work cleanly, and finalize rejects incomplete builds."""
    import publication_sources as ps

    # 1. Shared exposure prefers shard with both exp_persist.json and exp_maps.json
    sharded = tmp_path / 'sharded'
    for sname, with_maps in (('shard_00001', False), ('shard_00002', True)):
        sdir = sharded / sname
        m_dir = sdir / 'products' / 'exp' / '20' / '2079614' / 'manifests'
        m_dir.mkdir(parents=True)
        (m_dir / 'exp_persist.json').write_text('{}')
        if with_maps:
            (m_dir / 'exp_maps.json').write_text('{}')
        (sdir / 'COMPLETE.json').write_text('{}')
    idx = ps.build_product_index(sharded)
    assert idx['exposures']['2079614'] == str(sharded / 'shard_00002' / 'products')

    # 2. Flat run build with --part 1/2 and 2/2 + incomplete finalize check
    flat_run = tmp_path / 'flat'
    t1 = '100.240'
    ra1 = np.array([57.65, 57.73, 57.80], dtype=np.float64)
    dec1 = np.full(3, 30.0)
    pix5_1 = int(compute_spatial_index(ra1[:1], dec1[:1])[0] >> 48)
    pix17 = [(pix5_1 << 24) + 10]
    _write_shard(tmp_path, 'flat_tmp', t1, '2079614', ra1, dec1, pix17)
    (tmp_path / 'flat_tmp' / 'products').rename(flat_run)

    mask = tmp_path / 'mask.hsp'
    mask.write_bytes(b'mask-data')
    out = tmp_path / 'flat_out'
    plan = bc.plan_catalog(flat_run, out)
    assert plan['n_tiles'] == 1

    # Add a fake planned tile to verify finalize rejects missing tiles
    (out / 'plan' / 'tiles.txt').write_text(f'{t1}\n101.240\n')
    bc.build_products(out / 'plan', out, 'deadbeef', [mask], workers=1, part='1/2')
    bc.build_products(out / 'plan', out, 'deadbeef', [mask], workers=1, part='2/2')
    with pytest.raises(RuntimeError, match='Incomplete build'):
        bc.finalize_catalog(out / 'plan', out, sha='deadbeef', masks=[mask])

    # Abandon the missing tile -> finalize succeeds
    (flat_run / 'abandoned.txt').write_text('101.240\n')
    summary = bc.finalize_catalog(out / 'plan', out, sha='deadbeef', masks=[mask])
    assert summary['galaxies_rows'] == 3
    assert summary['n_tiles'] == 1
