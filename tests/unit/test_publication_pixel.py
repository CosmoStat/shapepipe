"""Synthetic publication patch, including boundaries and source gating."""

import hashlib
import json
import sys
from pathlib import Path

import h5py
import hats
import healsparse as hsp
import numpy as np
import pyarrow.parquet as pq
import pytest
from hats.pixel_math import compute_spatial_index

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'workflow/scripts'))
import build_hats_pixel as builder
import build_map_pixel as maps


@pytest.fixture
def patch(tmp_path):
    products = tmp_path / 'products'
    mask = tmp_path / 'external.hsp'
    mask.write_bytes(b'external mask')
    # Points are spread over several order-5 pixels; each tile has overlapping
    # sky with its neighbours and distinct values, which must not be deduped.
    coords = [(10., 10.), (11., 10.), (12., 10.), (13., 10.)]
    pixels = [int(x >> 48) for x in compute_spatial_index(
        np.array([x for x, y in coords]), np.array([y for x, y in coords]))]
    tiles = ['100.200', '101.200', '102.200', '103.200']
    expected = []
    for n, tile in enumerate(tiles):
        d = products / 'tiles' / tile[:2] / tile
        d.mkdir(parents=True)
        (d / 'tile_make_cat.json').write_text('{}')
        with h5py.File(d / f'final_cat-{tile}.hdf5', 'w') as f:
            f['XWIN_WORLD'] = [coords[n][0], coords[(n + 1) % 4][0]]
            f['YWIN_WORLD'] = [10., 10.]
            f['VALUE'] = [n * 2, n * 2 + 1]
            f['TILE_UNIQUE_ID'] = np.array([(100 + n) * 10**9 + 1, (100 + n) * 10**9 + 2], dtype='i8')
        expected.extend([(n * 2, coords[n][0], 10.),
                         (n * 2 + 1, coords[(n + 1) % 4][0], 10.)])
    listing = tmp_path / 'pixel_tiles.csv'
    listing.write_text('pixel,tile_id\n' + ''.join(
        f'{p},{tile}\n' for p in sorted(set(pixels)) for tile in tiles))
    return tmp_path, products, mask, listing, sorted(set(pixels)), expected


def test_pixel_rows_exact(patch):
    root, products, mask, listing, pixels, expected = patch
    seen = []
    for pixel in pixels:
        path = builder.build_pixel(pixel, 'tiles', listing, products, root,
                                   root / 'hats', 'abc123', mask)
        tab = pq.ParquetFile(path).read()
        hp = tab['_healpix_29'].to_numpy()
        assert np.all(hp >> 48 == pixel)
        assert np.all(hp[:-1] <= hp[1:])
        assert 'PRIMARY' in tab.schema.names
        assert str(tab.schema.field('PRIMARY').type) == 'bool'
        seen.extend(zip(tab['VALUE'].to_pylist(), tab['XWIN_WORLD'].to_pylist(),
                        tab['YWIN_WORLD'].to_pylist()))
    assert sorted(seen) == sorted(expected)
    builder.write_catalogue_metadata(root / 'hats', path, 'tiles', 'test')
    assert 'hats_nrows' not in (root / 'hats/hats.properties').read_text()
    (root / 'hats/partition_info.csv').write_text(f'Norder,Npix\n5,{pixel}\n')
    catalogue = hats.read_hats(root / 'hats')
    assert [(p.order, p.pixel) for p in catalogue.get_healpix_pixels()] == [(5, pixel)]
    assert catalogue.schema.names == tab.schema.names
    assert pq.read_schema(root / 'hats/dataset/_common_metadata').names == tab.schema.names
    with pytest.raises(FileExistsError):
        builder.write_catalogue_metadata(root / 'hats', path, 'tiles', 'test')


def test_a_row_of_per_image_detection_is_placed_at_its_own_position(patch):
    """``RA``, ``DEC`` decide its pixel, its overlap and the catalogue's
    position columns, wherever its tile object is."""
    root, products, mask, listing, pixels, _ = patch
    for path in products.glob('tiles/*/*/final_cat-*.hdf5'):
        with h5py.File(path, 'a') as f:
            f['RA'], f['DEC'] = f['XWIN_WORLD'][()][::-1], f['YWIN_WORLD'][()]
    for pixel in pixels:
        path = builder.build_pixel(pixel, 'tiles', listing, products, root,
                                   root / 'own', 'abc123', mask)
        tab = pq.ParquetFile(path).read()
        own = compute_spatial_index(tab['RA'].to_numpy(), tab['DEC'].to_numpy())
        assert len(tab) and np.array_equal(own, tab['_healpix_29'].to_numpy())
        assert np.all(own >> 48 == pixel)
    builder.write_catalogue_metadata(root / 'own', path, 'tiles', 'test')
    assert 'hats_col_ra=RA\n' in (root / 'own/hats.properties').read_text()


def test_primary_column_in_overlap_and_abandonment(tmp_path):
    """Overlap rows stay in the pixel, exact one copy is PRIMARY, and
    abandoning the owning tile never flips PRIMARY on the neighbour."""
    products = tmp_path / 'products'
    mask = tmp_path / 'external.hsp'
    mask.write_bytes(b'external mask')
    # Dateline seam pair at dec = 30 deg (y = 240): x_max = 623 (ra0 = 359.689),
    # x = 0 (ra0 = 0.0). Midpoint is 359.8446 deg.
    ra_west = 359.75   # owned by 623.240
    ra_east = 359.92   # owned by 000.240 (wraps across 360)
    dec = 30.0
    pix = int(compute_spatial_index(np.array([ra_west]), np.array([dec]))[0] >> 48)
    assert int(compute_spatial_index(np.array([ra_east]), np.array([dec]))[0] >> 48) == pix
    tiles = ['623.240', '000.240']
    for i, tile in enumerate(tiles):
        d = products / 'tiles' / tile[:2] / tile
        d.mkdir(parents=True)
        (d / 'tile_make_cat.json').write_text('{}')
        with h5py.File(d / f'final_cat-{tile}.hdf5', 'w') as f:
            f['XWIN_WORLD'] = [ra_west, ra_east]
            f['YWIN_WORLD'] = [dec, dec]
            f['TILE_TAG'] = [i, i]
    listing = tmp_path / 'pixel_tiles.csv'
    listing.write_text('pixel,tile_id\n' + ''.join(f'{pix},{t}\n' for t in tiles))

    path = builder.build_pixel(pix, 'tiles', listing, products, tmp_path,
                               tmp_path / 'full', 'abc123', mask)
    tab = pq.ParquetFile(path).read()
    # All 4 overlap rows survive; each sky position has exact one PRIMARY copy.
    rows = sorted(zip(tab['TILE_TAG'].to_pylist(), tab['XWIN_WORLD'].to_pylist(),
                      tab['PRIMARY'].to_pylist()))
    assert rows == [
        (0, ra_west, True),
        (0, ra_east, False),
        (1, ra_west, False),
        (1, ra_east, True),
    ]

    # Abandoning 000.240 leaves 623.240's copy at ra_east as PRIMARY=False.
    (tmp_path / 'abandoned.txt').write_text('000.240\n')
    path_ab = builder.build_pixel(pix, 'tiles', listing, products, tmp_path,
                                  tmp_path / 'abandoned', 'abc123', mask)
    tab_ab = pq.ParquetFile(path_ab).read()
    rows_ab = sorted(zip(tab_ab['TILE_TAG'].to_pylist(), tab_ab['XWIN_WORLD'].to_pylist(),
                         tab_ab['PRIMARY'].to_pylist()))
    assert rows_ab == [(0, ra_west, True), (0, ra_east, False)]


def test_missing_source_then_abandoned(patch):
    root, products, mask, listing, pixels, _ = patch
    missing = '100.200'
    (products / 'tiles/10' / missing / 'tile_make_cat.json').unlink()
    with pytest.raises(RuntimeError, match=missing):
        builder.build_pixel(pixels[0], 'tiles', listing, products, root, root / 'hats', 'abc', mask)
    (root / 'abandoned.txt').write_text(missing + ' # no retry\n')
    p = builder.build_pixel(pixels[0], 'tiles', listing, products, root, root / 'hats', 'abc', mask)
    assert not set(pq.ParquetFile(p).read()['VALUE'].to_pylist()) & {0, 1}
    (products / 'tiles/10' / missing / 'tile_make_cat.json').write_text('{}')
    p = builder.build_pixel(pixels[0], 'tiles', listing, products, root,
                            root / 'conflict', 'abc', mask)
    assert not set(pq.ParquetFile(p).read()['VALUE'].to_pylist()) & {0, 1}


def test_code_sha_in_file(patch):
    root, products, mask, listing, pixels, _ = patch
    p = builder.build_pixel(pixels[0], 'tiles', listing, products, root, root / 'hats', 'abc123', mask)
    meta = pq.read_metadata(p).metadata
    assert meta[b'SPSHA'] == b'abc123'
    assert json.loads(meta[b'MASKS']) == [
        {'path': str(mask), 'sha256': hashlib.sha256(mask.read_bytes()).hexdigest()}]


def test_vector_columns_empty_and_nonempty(patch):
    import pyarrow as pa

    root, products, mask, listing, pixels, _ = patch
    for i, tile in enumerate(['100.200', '101.200', '102.200', '103.200']):
        path = products / 'tiles' / tile[:2] / tile / f'final_cat-{tile}.hdf5'
        with h5py.File(path, 'a') as f:
            if i == 0:
                for name in list(f):
                    del f[name]
                f['XWIN_WORLD'] = np.array([], dtype='f8')
                f['YWIN_WORLD'] = np.array([], dtype='f8')
                f['VALUE'] = np.array([], dtype='i8')
                f['TILE_UNIQUE_ID'] = np.array([], dtype='i8')
            f['FLUX_APER'] = np.ones((0 if i == 0 else 2, 1), dtype='f4')
    mixed = builder.build_pixel(pixels[0], 'tiles', listing, products, root,
                                root / 'mixed', 'abc', mask)
    empty_list = root / 'empty.csv'
    empty_list.write_text(f'pixel,tile_id\n{pixels[0]},100.200\n')
    empty = builder.build_pixel(pixels[0], 'tiles', empty_list, products, root,
                                root / 'empty', 'abc', mask)
    mixed_schema = pq.read_schema(mixed).remove_metadata()
    assert mixed_schema == pq.read_schema(empty).remove_metadata()
    assert mixed_schema.field('FLUX_APER').type == pa.list_(pa.float32())
    assert pq.ParquetFile(empty).read().num_rows == 0


def test_multiple_mask_provenance(patch):
    root, products, mask, listing, pixels, _ = patch
    other = root / 'second.hsp'
    other.write_bytes(b'second mask')
    masks = [mask, other]
    first = builder.build_pixel(pixels[0], 'tiles', listing, products, root,
                                root / 'first', 'abc', masks)
    records = json.loads(pq.read_metadata(first).metadata[b'MASKS'])
    assert records == [{'path': str(p), 'sha256': hashlib.sha256(p.read_bytes()).hexdigest()}
                       for p in masks]
    other.write_bytes(b'changed')
    second = builder.build_pixel(pixels[0], 'tiles', listing, products, root,
                                 root / 'second', 'abc', masks)
    changed = json.loads(pq.read_metadata(second).metadata[b'MASKS'])
    assert changed[0] == records[0]
    assert changed[1]['sha256'] != records[1]['sha256']


def test_star_partition_and_unlisted_pixel(patch, monkeypatch):
    root, products, mask, tile_listing, pixels, _ = patch
    coords = np.array([10., 11., 12., 13.])
    sp = compute_spatial_index(coords, np.full(4, 10.)) >> 48
    import pyarrow as pa
    monkeypatch.setattr(builder, '_star_rows', lambda products, exp: pa.table(
        {'RA': coords, 'DEC': np.full(4, 10.), 'EXP_ID': [exp] * 4,
         'CCD_NB': [1] * 4, 'SOURCE_ORDINAL': np.arange(4)}))
    manifest = products / 'exp/12/123456/manifests/exp_persist.json'
    manifest.parent.mkdir(parents=True)
    manifest.write_text('{}')
    listing = root / 'exposures.csv'
    listing.write_text('pixel,exp_id\n' + ''.join(f'{p},123456\n' for p in pixels))
    collected = []
    for p in pixels:
        path = builder.build_pixel(p, 'stars', listing, products, root, root / 'stars', 'abc', mask,
                                   tile_source_list=tile_listing)
        star_tab = pq.ParquetFile(path).read()
        assert 'PRIMARY' not in star_tab.schema.names
        assert 'OBJECT_ID' in star_tab.schema.names
        collected.extend(star_tab['SOURCE_ORDINAL'].to_pylist())
    assert sorted(collected) == list(range(4))
    listing.write_text('pixel,exp_id\n' + ''.join(f'{p},123456\n' for p in pixels[:-1]))
    with pytest.raises(ValueError, match=f'123456.*{pixels[-1]}'):
        builder.build_pixel(pixels[0], 'stars', listing, products, root, root / 'other', 'abc', mask,
                            tile_source_list=tile_listing)


@pytest.mark.parametrize('dtype', ['S6', 'U6'])
def test_star_exp_id_utf8_preserves_leading_zero(tmp_path, monkeypatch, dtype):
    import pyarrow as pa
    import merge_star_cat

    exp = '012345'
    manifest = tmp_path / 'exp' / exp[:2] / exp / 'manifests' / 'exp_persist.json'
    manifest.parent.mkdir(parents=True)
    manifest.write_text('{}')
    data = np.array([(exp, 2, 0), (exp, 2, 1)],
                    dtype=[('EXP_ID', dtype), ('CCD_NB', 'i4'),
                           ('SOURCE_ORDINAL', 'i8')])
    monkeypatch.setattr(merge_star_cat, 'read_exposure', lambda *args: data)
    rows = builder._star_rows(tmp_path, exp)
    path = tmp_path / 'stars.parquet'
    pq.write_table(rows, path)
    result = pq.read_table(path)
    assert result.schema.field('EXP_ID').type == pa.string()
    assert result['EXP_ID'].to_pylist() == [exp, exp]
    assert len(set(zip(*(result[name].to_pylist() for name in
                         ('EXP_ID', 'CCD_NB', 'SOURCE_ORDINAL'))))) == 2


def test_stars_read_persisted_tar(tmp_path):
    import io
    import json
    import tarfile
    from astropy.io import fits
    import merge_star_cat

    products = tmp_path / 'products'
    base = products / 'exp/12/123456'
    (base / 'psf').mkdir(parents=True)
    (base / 'manifests').mkdir()
    tar_path = base / 'psf/123456.tar'
    with tarfile.open(tar_path, 'w') as tar:
        for ccd in (2, 5):
            columns = [fits.Column(name=name, format='D', array=[10., 11.])
                       for name in merge_star_cat.COLUMNS]
            data = fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(),
                                 fits.BinTableHDU.from_columns(columns)])
            buf = io.BytesIO()
            data.writeto(buf)
            raw = buf.getvalue()
            info = tarfile.TarInfo(f'validation_psf-123456-{ccd}.fits')
            info.size = len(raw)
            tar.addfile(info, io.BytesIO(raw))
    (base / 'manifests/exp_persist.json').write_text('{}')
    rows = builder._star_rows(products, '123456')
    assert rows['EXP_ID'].to_pylist() == ['123456'] * 4
    assert rows['CCD_NB'].to_pylist() == [2, 2, 5, 5]
    assert rows['SOURCE_ORDINAL'].to_pylist() == [0, 1, 0, 1]


def test_maps_match_sum_and_provenance(tmp_path, monkeypatch):
    products = tmp_path / 'products'
    mask = tmp_path / 'mask.hsp'
    mask.write_bytes(b'mask')
    other = tmp_path / 'mask2.hsp'
    other.write_bytes(b'second mask')
    masks = [mask, other]
    pixel1, pixel2 = 100, 101
    shift = 24
    children = np.array([(pixel1 << shift) + 4, (pixel2 << shift) + 9], dtype=np.int64)
    listing = tmp_path / 'exposures.csv'
    listing.write_text('pixel,exp_id\n100,123\n101,123\n100,124\n101,124\n')
    for exp, values in [('123', [7 | (2 << 3), 3 | (1 << 3)]),
                        ('124', [5 | (3 << 3), 7 | (4 << 3)])]:
        d = products / 'exp' / exp[:2] / exp
        (d / 'manifests').mkdir(parents=True)
        (d / 'maps').mkdir()
        (d / 'manifests/exp_maps.json').write_text('{}')
        frag = hsp.HealSparseMap.make_empty(128, 131072, np.uint16)
        frag[children] = np.array(values, dtype=np.uint16)
        frag.write(str(d / 'maps' / f'maps-{exp}.hsp'))
    import merge_exposure_maps as merge
    monkeypatch.setattr(merge.build_index, 'campaign_exposures', lambda *args: ['123', '124'])
    merged = {name: tmp_path / f'{name}.hsp' for name in ('npoint', 'ntaken', 'nexp', 'nflagged')}
    monkeypatch.setattr(sys, 'argv', ['merge_exposure_maps.py', '--products-dir', str(products),
                                     '--index-db', 'unused',
                                     *sum(([f'--{name}', str(path)] for name, path in merged.items()), [])])
    merge.main()
    for i, p in enumerate([pixel1, pixel2]):
        result = maps.build_maps(p, listing, products, tmp_path, tmp_path / 'out', 'abc123', masks)
        for name, path in result.items():
            m = hsp.HealSparseMap.read(str(path))
            whole = hsp.HealSparseMap.read(str(merged[name]))
            assert m.get_values_pix(children[i]) == whole.get_values_pix(children[i])
            assert set(m.valid_pixels) <= {int(children[i])}
            assert m.metadata['SPSHA'] == 'abc123'
            assert json.loads(m.metadata['MASKS']) == [
                {'path': str(path), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}
                for path in masks]
    before = json.loads(hsp.HealSparseMap.read(str(result['npoint'])).metadata['MASKS'])
    other.write_bytes(b'changed second mask')
    changed = maps.build_maps(pixel2, listing, products, tmp_path, tmp_path / 'changed',
                              'abc123', masks)
    after = json.loads(hsp.HealSparseMap.read(str(changed['npoint'])).metadata['MASKS'])
    assert after[0] == before[0]
    assert after[1]['sha256'] != before[1]['sha256']
    listing.write_text('pixel,exp_id\n100,123\n100,124\n101,124\n')
    with pytest.raises(ValueError, match='123.*101'):
        maps.build_maps(100, listing, products, tmp_path, tmp_path / 'other', 'abc', mask)


def test_polygon_mask_flags_rows_in_uncut_pixel(patch):
    """Uncut galaxy pixels keep every row and flag those inside listed polygons."""
    root, products, mask, listing, pixels, expected = patch
    ra0, dec0 = expected[0][1], expected[0][2]
    d = 0.002
    csv_path = root / 'misplaced.csv'
    csv_path.write_text(
        'band,visit,ccd,offset_mas,mean_east_mas,mean_north_mas,'
        'ra0,dec0,ra1,dec1,ra2,dec2,ra3,dec3,coadds\n'
        f'g,322230,28,500.0,100.0,490.0,{ra0 - d},{dec0 - d},{ra0 + d},{dec0 - d},'
        f'{ra0 + d},{dec0 + d},{ra0 - d},{dec0 + d},189_282\n'
    )
    flagged_total = 0
    rows_total = 0
    for pixel in pixels:
        path = builder.build_pixel(
            pixel, 'tiles', listing, products, root, root / 'poly_hats',
            'abc123', mask, polygon_masks={'MASK_MISPLACED_SUBARU': csv_path},
        )
        tab = pq.ParquetFile(path).read()
        assert 'MASK_MISPLACED_SUBARU' in tab.schema.names
        assert str(tab.schema.field('MASK_MISPLACED_SUBARU').type) == 'bool'
        rows_total += len(tab)
        flagged_total += int(np.sum(tab['MASK_MISPLACED_SUBARU'].to_numpy()))
    assert rows_total == len(expected)
    assert flagged_total >= 1

