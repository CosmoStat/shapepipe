"""Check conservative candidate lists and real tile-row enclosure."""

import csv
import sqlite3
import sys
from pathlib import Path

import healpy as hp
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'workflow/scripts'))
import pixel_lists as p


@pytest.mark.decision('survey_publication.pixel_completeness')
def test_real_tile_rows_within_cap():
    path = Path(__file__).resolve().parents[1] / 'fixtures/run2/real_rows.csv'
    with path.open() as f:
        rows = list(csv.DictReader(f))
    separations = []
    for row in rows:
        centre = hp.ang2vec(*p.tile_centre(row['tile_id']), lonlat=True)
        point = hp.ang2vec(float(row['ra']), float(row['dec']), lonlat=True)
        separations.append(np.rad2deg(hp.rotator.angdist(centre, point))[0])
    assert len({r['tile_id'] for r in rows}) == 4
    assert max(separations) < p.TILE_CAP_DEG


def make_index(db, rows):
    with sqlite3.connect(db) as conn:
        conn.execute('CREATE TABLE tiles (tile_id TEXT, ra_dir TEXT, n_exp INTEGER)')
        conn.execute('CREATE TABLE tile_exposures (tile_id TEXT, exp_id TEXT)')
        conn.executemany('INSERT INTO tiles VALUES (?, ?, ?)',
                         [(tile, tile[:3], 1) for tile, _ in rows])
        conn.executemany('INSERT INTO tile_exposures VALUES (?, ?)', rows)


@pytest.mark.decision('survey_publication.pixel_completeness')
def test_exposure_list_covers_star_rows(tmp_path):
    path = Path(__file__).resolve().parents[1] / 'fixtures/run2/real_rows.csv'
    with path.open() as f:
        rows = list(csv.DictReader(f))
    tiles = sorted({r['tile_id'] for r in rows})
    db = tmp_path / 'index.sqlite'
    make_index(db, [(t, 'e' + t) for t in tiles])
    pairs = p.exposure_pairs(list(p.tile_pairs(tiles)), db)
    for row in rows:
        pixel = int(hp.ang2pix(32, float(row['ra']), float(row['dec']), nest=True, lonlat=True))
        assert (pixel, 'e' + row['tile_id']) in pairs


def test_exposure_list_reaches_the_far_corner_of_megacam(tmp_path):
    """Exposure 2575846 has stars 1.67 deg from the center of 066.331, its only tile in the
    run of 995 tiles."""
    db = tmp_path / 'index.sqlite'
    make_index(db, [('066.331', '2575846')])
    ra, dec = p.tile_centre('066.331')
    pixels = {pixel for pixel, _ in p.exposure_pairs(list(p.tile_pairs(['066.331'])), db)}
    for angle in np.arange(0, 360, 5.0):
        point = hp.Rotator(rot=[ra, dec], inv=True)(
            *(1.67 * f(np.deg2rad(angle)) for f in (np.cos, np.sin)), lonlat=True)
        assert int(hp.ang2pix(32, *point, nest=True, lonlat=True)) in pixels


def test_missing_or_stale_associations_rejected(tmp_path):
    db = tmp_path / 'index.sqlite'
    make_index(db, [('001.200', 'e1')])
    with sqlite3.connect(db) as conn:
        conn.execute("INSERT INTO tile_exposures VALUES ('002.200', 'stale')")
    with pytest.raises(ValueError, match='002.200'):
        p.exposure_pairs(list(p.tile_pairs(['001.200', '002.200'])), db)


def test_cli_missing_tile_writes_neither_list(tmp_path, monkeypatch):
    db = tmp_path / 'index.sqlite'
    make_index(db, [('001.200', 'e1')])
    tiles = tmp_path / 'tiles.txt'
    tiles.write_text('001.200\n002.200\n')
    tp, ep = tmp_path / 'tp.csv', tmp_path / 'ep.csv'
    monkeypatch.setattr(sys, 'argv', ['pixel_lists', '--tiles', str(tiles),
                        '--index', str(db), '--pixel-tiles', str(tp),
                        '--pixel-exposures', str(ep)])
    with pytest.raises(ValueError, match='002.200'):
        p.main()
    assert not tp.exists() and not ep.exists()


def test_exposure_pairs_covers_perimeter_exposure_beyond_tile_cap(tmp_path):
    """A 1-degree MegaCam exposure on a perimeter tile reaches ~0.9 deg from the
    tile centre and must list adjacent order-5 pixels outside the 0.4 deg tile cap."""
    tile = '452.246'
    ra0, dec0 = p.tile_centre(tile)
    db = tmp_path / 'index.sqlite'
    make_index(db, [(tile, '2284960')])
    tp = list(p.tile_pairs([tile]))
    ep = p.exposure_pairs(tp, db)
    # Star 0.85 deg east of the tile centre (inside MegaCam 1 deg footprint, outside 0.4 deg tile cap)
    ra_star = (ra0 + 0.85 / np.cos(np.deg2rad(dec0))) % 360.0
    pix_star = int(hp.ang2pix(32, ra_star, dec0, nest=True, lonlat=True))
    assert (pix_star, tile) not in set(tp)
    assert (pix_star, '2284960') in ep
