"""Run-2 tile selection against the reconstructed original DR6 list."""

import math
import sys
from pathlib import Path

import healpy as hp
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'workflow/scripts'))
from tile_universe import (
    included, pixel_of, primary_mask, read_tile_bands, read_tiles, validate_tiles)

FIXTURES = Path(__file__).resolve().parents[1] / 'fixtures/run2'
# Sixteen centre-wrap tiles that #969's whole-footprint skip list retained.
EXTRA = set('579.253 590.250 597.248 604.246 611.244 614.243 624.240 '
            '627.239 630.238 633.237 636.236 639.235 642.234 650.231 '
            '653.230 658.228'.split())


@pytest.mark.decision('survey_publication.tile_universe')
def test_rule_reproduces_dr6_reference():
    old_included = set(read_tiles(FIXTURES / 'included_reference.txt'))
    old_excluded = set(read_tiles(FIXTURES / 'excluded_reference.txt'))
    all_tiles = old_included | old_excluded
    assert len(all_tiles) == 23114
    assert {t for t in all_tiles if not included(t)} == old_excluded | EXTRA
    assert len({t for t in all_tiles if included(t)}) == 22885


def test_batch_refuses_excluded_tile():
    validate_tiles(['001.200'])
    with pytest.raises(ValueError, match='579.253'):
        validate_tiles(['001.200', '579.253'])


def test_dateline_caps_lose_no_order5_pixels():
    tiles = set(read_tiles(FIXTURES / 'included_reference.txt')) | set(read_tiles(FIXTURES / 'excluded_reference.txt'))
    def cap(tile):
        x, y = map(int, tile.split('.'))
        dec = y / 2 - 90
        ra = x / (2 * np.cos(np.deg2rad(dec)))
        return set(hp.query_disc(32, hp.ang2vec(ra % 360, dec, lonlat=True),
                                 np.deg2rad(.4), inclusive=True, fact=16, nest=True))
    kept = set().union(*(cap(t) for t in tiles if included(t)))
    dateline = set().union(*(cap(t) for t in tiles if not included(t) and int(t.split('.')[1]) < 345))
    assert dateline <= kept, sorted(dateline - kept)


@pytest.mark.decision('survey_publication.primary_overlap_flag')
def test_primary_partitions_interior_and_dateline():
    # Every point across interior boundaries and across RA 0/360 belongs to
    # exactly one run-2 tile's primary cell.
    for y in (228, 240, 248, 344):
        dec0 = y / 2 - 90
        cos_dec = math.cos(math.radians(dec0))
        x_max = math.ceil(720 * cos_dec) - 1
        ra_xm = x_max / (2 * cos_dec)
        ra_mid_seam = (ra_xm + 360.0) / 2
        # Sample points around RA = 0/360 seam (spanning x_max - 1, x_max, 0, 1)
        ras = np.array([
            ra_xm - 0.1,
            ra_mid_seam - 1e-4,
            ra_mid_seam,
            ra_mid_seam + 1e-4,
            359.99,
            0.0,
            0.01,
            0.25 / cos_dec - 1e-4,
            0.25 / cos_dec,
            0.25 / cos_dec + 1e-4,
        ]) % 360.0
        decs = np.full_like(ras, dec0)
        row_tiles = [f'{x:03d}.{y:03d}' for x in (x_max - 1, x_max, 0, 1)]
        owners = np.sum([primary_mask(t, ras, decs) for t in row_tiles], axis=0)
        assert np.all(owners == 1), (y, owners)
        # Verify seam split: west of midpoint belongs to x_max, east (and midpoint) to 0
        m_xm = primary_mask(f'{x_max:03d}.{y:03d}', ras, decs)
        m_0 = primary_mask(f'000.{y:03d}', ras, decs)
        assert m_xm[1] and not m_0[1]
        assert not m_xm[2] and m_0[2]
        assert not m_xm[4] and m_0[4]
        assert not m_xm[5] and m_0[5]

    # Half-open Dec boundary: dec = dec0 + 0.25 belongs to y + 1, not y
    dec_edge = np.array([29.75, 30.0, 30.25])
    ra_pt = np.zeros(3)
    assert primary_mask('000.240', ra_pt, dec_edge).tolist() == [True, True, False]
    assert primary_mask('000.241', np.array([0.0]), np.array([30.25])).tolist() == [True]

    # Full-sky partition check: random points across [0, 360) x [0, 82.25)
    rng = np.random.default_rng(42)
    rand_ra = rng.uniform(0.0, 360.0, 500)
    rand_dec = rng.uniform(0.0, 82.25, 500)
    for ra_v, dec_v in zip(rand_ra, rand_dec):
        y_est = int(math.floor((dec_v + 90.0) * 2.0 + 0.5))
        cos_dec = math.cos(math.radians(y_est / 2 - 90))
        x_max = math.ceil(720 * cos_dec) - 1
        x_est = int(round(ra_v * 2 * cos_dec)) % (x_max + 1)
        candidates = {
            f'{(x_est + dx) % (x_max + 1):03d}.{y_est:03d}'
            for dx in (-2, -1, 0, 1, 2)
        }
        hits = sum(
            bool(primary_mask(t, np.array([ra_v]), np.array([dec_v]))[0])
            for t in candidates
        )
        assert hits == 1, (ra_v, dec_v, y_est, hits)


def test_primary_rejects_excluded_tile():
    for bad in ('579.253', '000.345'):
        with pytest.raises(ValueError, match=bad):
            primary_mask(bad, np.array([0.0]), np.array([30.0]))


def test_read_tile_bands_parses_bare_and_annotated_lines(tmp_path):
    path = tmp_path / 'tiles.txt'
    path.write_text(
        '# header\n'
        '186.307 u,g,r,i,z  # five bands\n'
        '187.307 u,r\n'
        '188.307\n'
        '186.307 u,g,r,i,z\n'
    )
    assert read_tile_bands(path) == {
        '186.307': 'u,g,r,i,z',
        '187.307': 'u,r',
        '188.307': None,
    }
    assert read_tiles(path) == ['186.307', '187.307', '188.307']

    conflict = tmp_path / 'conflict.txt'
    conflict.write_text('186.307 u,r\n186.307 r\n')
    with pytest.raises(ValueError, match='conflicting bands'):
        read_tile_bands(conflict)

    extra = tmp_path / 'extra.txt'
    extra.write_text('186.307 u,r extra\n')
    with pytest.raises(ValueError, match="expected '<tile>' or '<tile> <bands>'"):
        read_tile_bands(extra)


def test_pixel_of_a_tile_is_healpys():
    """Of every third tile of the whole sky, those on the edge of two pixels included."""
    tiles = [f"{x:03d}.{y:03d}" for y in range(1, 360)
             for x in range(0, math.ceil(720 * math.cos(math.radians(y / 2 - 90))), 3)]
    dec = np.array([int(t[4:]) / 2 - 90 for t in tiles])
    ra = np.array([int(t[:3]) for t in tiles]) / 2 / np.cos(np.radians(dec))
    assert [pixel_of(t) for t in tiles] == list(
        hp.ang2pix(32, ra, dec, nest=True, lonlat=True))
