"""Publication contracts using an in-memory VOSpace client."""

import csv
import hashlib
import io
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'workflow/scripts'))
from index_vos import rebuild_exposure_metadata, reindex  # noqa: E402
from publish_vos import upload_once  # noqa: E402


@pytest.fixture(autouse=True)
def no_verification_wait(monkeypatch):
    """Keep bounded retry tests fast without weakening their assertions."""
    monkeypatch.setattr('publish_vos.time.sleep', lambda seconds: None)


class NotFound(Exception):
    pass


class FakeClient:
    def __init__(self):
        self.files = {}
        self.dirs = {'vos:root'}
        self.bad_md5 = False

    def get_node(self, uri, force=False):
        if uri in self.dirs:
            return SimpleNamespace(props={})
        if uri not in self.files:
            raise NotFound(uri)
        data = self.files[uri]
        return SimpleNamespace(props={'length': len(data), 'MD5': 'bad' if self.bad_md5 else hashlib.md5(data).hexdigest()})

    def mkdir(self, uri):
        self.dirs.add(uri)

    def copy(self, src, dst, send_md5=False):
        if str(src).startswith('vos:'):
            Path(dst).write_bytes(self.files[src])
        else:
            self.files[dst] = Path(src).read_bytes()

    def move(self, src, dst):
        self.files[dst] = self.files.pop(src)

    def listdir(self, uri, force=False):
        prefix = uri + '/'
        return sorted({path[len(prefix):].split('/')[0] for path in self.dirs | self.files.keys()
                       if path.startswith(prefix)})


def test_write_once_rejects_second_upload(tmp_path):
    client = FakeClient()
    local = tmp_path / 'pixel'
    local.write_bytes(b'first')
    uri = 'vos:root/catalogue/dataset/Norder=5/Dir=0/Npix=1.parquet'
    upload_once(client, local, uri)
    local.write_bytes(b'second')
    with pytest.raises(FileExistsError):
        upload_once(client, local, uri)
    assert client.files[uri] == b'first'


def test_md5_mismatch_never_exposes_final(tmp_path):
    client = FakeClient()
    client.bad_md5 = True
    local = tmp_path / 'pixel'
    local.write_bytes(b'contents')
    with pytest.raises(ValueError, match='MD5'):
        upload_once(client, local, 'vos:root/Npix=1.parquet')
    assert 'vos:root/Npix=1.parquet' not in client.files


def test_property_lag_before_and_after_move(tmp_path, monkeypatch):
    class DelayedClient(FakeClient):
        def __init__(self):
            super().__init__()
            self.reads = {}

        def get_node(self, uri, force=False):
            node = super().get_node(uri, force=force)
            if uri in self.files:
                self.reads[uri] = self.reads.get(uri, 0) + 1
                if self.reads[uri] <= 2:
                    return SimpleNamespace(props={'length': 0, 'MD5': ''})
            return node

    sleeps = []
    monkeypatch.setattr('publish_vos.time.sleep', sleeps.append)
    client = DelayedClient()
    local = tmp_path / 'pixel'
    local.write_bytes(b'contents')
    upload_once(client, local, 'vos:root/Npix=1.parquet')
    assert client.files == {'vos:root/Npix=1.parquet': b'contents'}
    assert sleeps == [5, 5, 5, 5]
    assert sorted(client.reads.values()) == [3, 3]


def test_property_lag_is_bounded(tmp_path, monkeypatch):
    sleeps = []
    monkeypatch.setattr('publish_vos.time.sleep', sleeps.append)
    client = FakeClient()
    client.bad_md5 = True
    local = tmp_path / 'pixel'
    local.write_bytes(b'contents')
    with pytest.raises(ValueError, match='MD5'):
        upload_once(client, local, 'vos:root/Npix=1.parquet')
    assert sleeps == [5] * 12
    assert 'vos:root/Npix=1.parquet' not in client.files


def test_partition_list_from_listing_excludes_partial_and_local(tmp_path):
    client = FakeClient()
    root = 'vos:root/catalogue'
    directory = root + '/dataset/Norder=5/Dir=0'
    client.dirs.update({root, root + '/dataset', root + '/dataset/Norder=5', directory})
    client.files[directory + '/Npix=1.parquet'] = b'complete'
    client.files[directory + '/Npix=2.parquet.abc.part'] = b'partial'
    (tmp_path / 'Npix=3.parquet').write_bytes(b'not uploaded')
    assert reindex(client, root) == [1]
    rows = list(csv.DictReader(io.StringIO(client.files[root + '/partition_info.csv'].decode())))
    assert rows == [{'Norder': '5', 'Npix': '1'}]


def test_publish_chains_build_upload_index_and_maps(tmp_path, monkeypatch):
    import pyarrow.parquet as pq
    import build_hats_pixel as builder
    import publish_pixel

    client = FakeClient()
    claims = tmp_path / 'claims.yaml'
    claims.write_text('order: 2\ncells:\n  0: nibi\n')
    args = SimpleNamespace(pixel=1, cluster='nibi', claims=claims,
                           output=tmp_path / 'out', root='vos:root',
                           tile_list='tiles', exposure_list='exposures',
                           products_dir='products', run_dir='run', sha='abc', mask=['mask'],
                           galaxy_schema_from=None, star_schema_from=None)
    seen_star_tile_list = []

    def build(pixel, kind, source, products, run, output, sha, mask,
              schema_from=None, tile_source_list=None):
        if kind == 'stars':
            seen_star_tile_list.append(tile_source_list)
        path = output / 'dataset/Norder=5/Dir=0/Npix=1.parquet'
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(kind.encode())
        return path

    def exp_meta(pixel, source, products, run, output, sha, mask):
        path = builder.exposure_slice_path(output, pixel)
        path.parent.mkdir(parents=True, exist_ok=True)
        table = builder.exposure_metadata_table([{
            'EXP_ID': '2079614', 'FWHM_STAR_MEDIAN': 0.68,
            'N_STARS_CLEAN': 42, 'N_CCDS_VALID': 40,
        }])
        pq.write_table(table, path, compression='zstd')
        return path

    def metadata(root, sample, kind, name):
        root = Path(root)
        (root / 'dataset').mkdir()
        (root / 'properties').write_text(kind)
        (root / 'dataset/_common_metadata').write_text(kind)

    def maps(pixel, source, products, run, output, sha, mask):
        paths = {}
        for name in ('npoint', 'ntaken', 'nexp', 'nflagged'):
            path = output / name / 'Npix=1.hsp'
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(name)
            paths[name] = path
        return paths

    monkeypatch.setattr(publish_pixel, 'build_pixel', build)
    monkeypatch.setattr(publish_pixel, 'build_exposure_metadata', exp_meta)
    monkeypatch.setattr(publish_pixel, 'write_catalogue_metadata', metadata)
    monkeypatch.setattr(publish_pixel, 'build_maps', maps)
    publish_pixel.publish(client, args)
    assert seen_star_tile_list == ['tiles']
    for name in ('galaxies', 'stars'):
        assert b'5,1' in client.files[f'vos:root/{name}/partition_info.csv']
    assert 'vos:root/exposures/by_pixel/Npix=1.parquet' in client.files
    # Per-pixel publish uploads only the write-once slice; flat rebuild runs via index_vos --exposures.
    assert 'vos:root/exposure_metadata.parquet' not in client.files
    assert client.files['vos:root/maps/nexp/Npix=1.hsp'] == b'nexp'


def test_rebuild_exposure_metadata_deduplicates_and_ignores_partial(tmp_path):
    import pyarrow.parquet as pq
    import build_hats_pixel as builder

    client = FakeClient()
    root = 'vos:root'
    by_pixel = root + '/exposures/by_pixel'
    client.dirs.update({root, root + '/exposures', by_pixel})

    def _parquet_bytes(rows, sha):
        buf = io.BytesIO()
        table = builder.exposure_metadata_table(rows).replace_schema_metadata(
            {b'SPSHA': sha.encode()}
        )
        pq.write_table(table, buf, compression='zstd')
        return buf.getvalue()

    assert rebuild_exposure_metadata(client, root) == []
    assert root + '/exposure_metadata.parquet' not in client.files

    client.files[by_pixel + '/Npix=10.parquet'] = _parquet_bytes([
        {'EXP_ID': '2000002', 'FWHM_STAR_MEDIAN': 0.71, 'N_STARS_CLEAN': 80, 'N_CCDS_VALID': 40},
        {'EXP_ID': '2000001', 'FWHM_STAR_MEDIAN': 0.52, 'N_STARS_CLEAN': 95, 'N_CCDS_VALID': 39},
    ], sha='sha-a')
    client.files[by_pixel + '/Npix=11.parquet'] = _parquet_bytes([
        {'EXP_ID': '2000002', 'FWHM_STAR_MEDIAN': 0.71, 'N_STARS_CLEAN': 80, 'N_CCDS_VALID': 40},
        {'EXP_ID': '2000003', 'FWHM_STAR_MEDIAN': 0.64, 'N_STARS_CLEAN': 70, 'N_CCDS_VALID': 38},
    ], sha='sha-b')
    client.files[by_pixel + '/Npix=12.parquet.tmp.part'] = _parquet_bytes([
        {'EXP_ID': '9999999', 'FWHM_STAR_MEDIAN': 0.99, 'N_STARS_CLEAN': 1, 'N_CCDS_VALID': 1},
    ], sha='sha-part')

    ids = rebuild_exposure_metadata(client, root)
    assert ids == ['2000001', '2000002', '2000003']
    table = pq.read_table(io.BytesIO(client.files[root + '/exposure_metadata.parquet']))
    assert table.schema == builder.EXPOSURE_METADATA_SCHEMA
    assert table.schema.metadata is None
    assert table['EXP_ID'].to_pylist() == ['2000001', '2000002', '2000003']
    assert table['N_STARS_CLEAN'].to_pylist() == [95, 80, 70]
    # Idempotent on repeated rebuilds.
    assert rebuild_exposure_metadata(client, root) == ids


def test_owner_rejects_other_and_duplicate_claims(tmp_path):
    from publish_pixel import require_owner
    claims = tmp_path / 'claims.yaml'
    claims.write_text('order: 2\ncells:\n  1: nibi\n')
    require_owner(64, 'nibi', claims)
    with pytest.raises(ValueError):
        require_owner(64, 'fir', claims)
    claims.write_text('order: 2\ncells:\n  1: nibi\n  1: fir\n')
    with pytest.raises(ValueError, match='Duplicate'):
        require_owner(64, 'nibi', claims)
