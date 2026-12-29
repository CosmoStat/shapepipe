"""Seeded property and invariant tests for Run-2 exposure seeing and star OBJECT_ID."""

import json
import math
import sys
from pathlib import Path

import h5py
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from astropy.io import fits
from hats.pixel_math import compute_spatial_index

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'workflow/scripts'))
import build_hats_pixel as builder  # noqa: E402
import merge_star_cat  # noqa: E402
import persist_exp  # noqa: E402
from shapepipe.utilities.cfis import (  # noqa: E402
    NATIVE_OBJECT_ID_OFFSET,
    get_native_object_id,
    get_tile_id,
    get_tile_unique_id,
)
from tile_universe import primary_mask  # noqa: E402


def _write_validation_fits(path, columns_dict):
    """Write a psfex_interp-shaped validation FITS file (table in HDU 2)."""
    n_rows = len(next(iter(columns_dict.values())))
    cols = []
    for name in merge_star_cat.COLUMNS:
        arr = columns_dict.get(name)
        if arr is None:
            arr = np.zeros(n_rows, dtype=np.int16 if 'FLAG' in name else np.float64)
        fmt = 'I' if 'FLAG' in name else 'D'
        cols.append(fits.Column(name=name, format=fmt, array=arr))
    path.parent.mkdir(parents=True, exist_ok=True)
    fits.HDUList([
        fits.PrimaryHDU(),
        fits.ImageHDU(),
        fits.BinTableHDU.from_columns(cols),
    ]).writeto(path, overwrite=True)


def _run_persist(exp_dir, exp, dest, manifest):
    argv = [
        'persist_exp.py',
        '--exp-dir', str(exp_dir),
        '--exp', exp,
        '--dest', str(dest),
        '--manifest', str(manifest),
    ]
    old = sys.argv
    sys.argv = argv
    try:
        persist_exp.main()
    finally:
        sys.argv = old
    return json.loads(manifest.read_text())


def _write_mef_headers(exp_dir, exp, primary_cards, ccd_photzp):
    """Write a minimal multi-extension FITS header fixture for exp_persist."""
    mef = exp_dir / persist_exp.RAW_EXPOSURE_DIR / f'image-{exp}.fitsfz'
    mef.parent.mkdir(parents=True, exist_ok=True)
    primary = fits.PrimaryHDU()
    for key, val in primary_cards.items():
        primary.header[key] = val
    exts = []
    for zp in ccd_photzp:
        hdu = fits.ImageHDU()
        if zp is not None:
            hdu.header['PHOTZP'] = zp
        exts.append(hdu)
    fits.HDUList([primary, *exts]).writeto(mef, overwrite=True)


def _write_split_headers(exp_dir, exp, ccd_cards):
    """Write split CCD image headers without a raw MEF."""
    split_dir = exp_dir / persist_exp.SPLIT_DIR
    split_dir.mkdir(parents=True, exist_ok=True)
    for ccd, cards in ccd_cards.items():
        hdu = fits.PrimaryHDU()
        for key, val in cards.items():
            hdu.header[key] = val
        hdu.writeto(split_dir / f'image-{exp}-{ccd}.fits', overwrite=True)


@pytest.mark.parametrize('seed', [11, 29, 73])
def test_exposure_seeing_invariants_across_top_bottom_and_ear_ccds(tmp_path, seed):
    """Per-exposure seeing stats satisfy exact HSM, scaling, and bad-star invariants
    across MegaCam top (0-17), bottom (18-35), and ear (36-39) CCDs."""
    rng = np.random.default_rng(seed)
    exp = f'2079{seed:03d}'
    exp_dir = tmp_path / 'scratch' / exp
    val_dir = exp_dir / 'output' / persist_exp.RUN_NAME / 'psfex_interp_runner' / 'output'

    # Mix top CCDs (0..17), bottom CCDs (18..35), ear CCDs (36..39), plus empty/all-bad CCDs.
    ccds = [0, 7, 17, 18, 26, 35, 36, 39]
    all_clean_t_star, all_clean_t_psf = [], []
    all_clean_g1_star, all_clean_g2_star = [], []
    all_clean_g1_psf, all_clean_g2_psf = [], []

    for idx, ccd in enumerate(ccds):
        n = 0 if idx == 1 else int(rng.integers(8, 25))
        t_star = rng.uniform(0.06, 0.35, size=n)
        t_psf = t_star * rng.uniform(0.96, 1.04, size=n)
        g1_star = rng.normal(0.01, 0.03, size=n)
        g2_star = rng.normal(-0.02, 0.03, size=n)
        g1_psf = g1_star + rng.normal(0.002, 0.005, size=n)
        g2_psf = g2_star + rng.normal(-0.003, 0.005, size=n)
        flag_star = np.zeros(n, dtype=np.int16)
        flag_psf = np.zeros(n, dtype=np.int16)

        if idx == 3 and n >= 5:
            # Inject every bad-star class: NaN, Inf, non-positive T, and HSM flags.
            t_star[0] = np.nan
            t_psf[1] = np.inf
            t_star[2] = 0.0
            t_star[3] = -0.05
            flag_star[4] = 1
            if n >= 6:
                flag_psf[5] = 2
        if idx == 6 and n > 0:
            # Whole ear CCD flagged out.
            flag_star[:] = 1

        _write_validation_fits(
            val_dir / f'validation_psf-{exp}-{ccd}.fits',
            {
                'HSM_T_STAR': t_star,
                'HSM_T_PSF': t_psf,
                'HSM_G1_STAR': g1_star,
                'HSM_G2_STAR': g2_star,
                'HSM_G1_PSF': g1_psf,
                'HSM_G2_PSF': g2_psf,
                'HSM_FLAG_STAR': flag_star,
                'HSM_FLAG_PSF': flag_psf,
            },
        )
        ok = (
            (flag_star == 0)
            & (flag_psf == 0)
            & np.isfinite(t_star) & (t_star > 0)
            & np.isfinite(t_psf) & (t_psf > 0)
            & np.isfinite(g1_star) & np.isfinite(g2_star)
            & np.isfinite(g1_psf) & np.isfinite(g2_psf)
        )
        all_clean_t_star.append(t_star[ok])
        all_clean_t_psf.append(t_psf[ok])
        all_clean_g1_star.append(g1_star[ok])
        all_clean_g2_star.append(g2_star[ok])
        all_clean_g1_psf.append(g1_psf[ok])
        all_clean_g2_psf.append(g2_psf[ok])

    _write_mef_headers(
        exp_dir,
        exp,
        primary_cards={
            'RA_DEG': 210.25,
            'DEC_DEG': 28.5,
            'MJD-OBS': 59012.34567,
            'EXPTIME': 300.0,
            'AIRMASS': 1.12,
            'QRUNID': '20AQ05',
            'CRUNID': '20Am02',
            'RUNID': '20AC10',
            'SPOZPMED': 0.015,
            'TEMPERAT': 3.4,
            'RELHUMID': 22.0,
            'WDSEEMED': -999.0 if seed % 2 else 0.74,
        },
        ccd_photzp=[30.10, 30.20, 30.26, None],
    )

    products = tmp_path / 'products'
    dest = products / 'exp' / exp[:2] / exp / 'psf'
    manifest = dest.parent / 'manifests' / 'exp_persist.json'
    body = _run_persist(exp_dir, exp, dest, manifest)

    # persist_exp captures only scratch-only FITS header telemetry (no tar-reader duplication).
    hdr = body['exposure_header']
    assert hdr['MJD_OBS'] == pytest.approx(59012.34567)
    assert hdr['AIRMASS'] == pytest.approx(1.12)
    assert hdr['QRUNID'] == '20AQ05'
    assert hdr['PHOTZP'] == pytest.approx(30.20)
    assert hdr['WDSEEMED'] is None if seed % 2 else hdr['WDSEEMED'] == pytest.approx(0.74)

    # build_exposure_metadata combines headers + validation-star HSM stats via read_exposure.
    mask = tmp_path / 'mask.hsp'
    mask.write_bytes(b'mask')
    exp_list = tmp_path / 'pixel_exposures.csv'
    exp_list.write_text(f'pixel,exp_id\n42,{exp}\n')
    slice_path = builder.build_exposure_metadata(
        42, exp_list, products, tmp_path, tmp_path / 'out', 'sha123', mask
    )
    table = pq.read_table(slice_path)
    assert table.schema.remove_metadata() == builder.EXPOSURE_METADATA_SCHEMA
    row = table.to_pylist()[0]

    t_s = np.concatenate(all_clean_t_star)
    t_p = np.concatenate(all_clean_t_psf)
    g1_s = np.concatenate(all_clean_g1_star)
    g2_s = np.concatenate(all_clean_g2_star)
    g1_p = np.concatenate(all_clean_g1_psf)
    g2_p = np.concatenate(all_clean_g2_psf)
    fwhm_s = math.sqrt(8.0 * math.log(2.0)) * np.sqrt(t_s / 2.0)
    fwhm_p = math.sqrt(8.0 * math.log(2.0)) * np.sqrt(t_p / 2.0)

    assert row['EXP_ID'] == exp
    assert row['N_CCDS_VALID'] == len(ccds)
    assert row['N_STARS_CLEAN'] == len(t_s)
    assert row['FWHM_STAR_MEDIAN'] == pytest.approx(float(np.median(fwhm_s)), rel=1e-6)
    assert row['FWHM_STAR_P16'] <= row['FWHM_STAR_MEDIAN'] <= row['FWHM_STAR_P84']
    assert row['FWHM_STAR_IQR'] == pytest.approx(
        float(np.percentile(fwhm_s, 75) - np.percentile(fwhm_s, 25)), rel=1e-6
    )
    assert row['FWHM_PSF_MEDIAN'] == pytest.approx(float(np.median(fwhm_p)), rel=1e-6)
    assert row['T_STAR_MEDIAN'] == pytest.approx(float(np.median(t_s)), rel=1e-6)
    assert row['T_PSF_MEDIAN'] == pytest.approx(float(np.median(t_p)), rel=1e-6)
    # Ratio-of-sums DT_FRAC (PSF - STAR) / STAR, distinct from mean of ratios.
    assert row['DT_FRAC'] == pytest.approx(float(np.sum(t_p - t_s) / np.sum(t_s)), rel=1e-5)
    assert row['G1_STAR_MEDIAN'] == pytest.approx(float(np.median(g1_s)), rel=1e-5)
    assert row['G2_STAR_MEDIAN'] == pytest.approx(float(np.median(g2_s)), rel=1e-5)
    assert row['DG1_MEAN'] == pytest.approx(float(np.mean(g1_p - g1_s)), abs=1e-6)
    assert row['DG2_MEAN'] == pytest.approx(float(np.mean(g2_p - g2_s)), abs=1e-6)
    assert row['MJD_OBS'] == pytest.approx(59012.34567)
    assert row['AIRMASS'] == pytest.approx(1.12, rel=1e-6)
    assert row['QRUNID'] == '20AQ05'
    assert row['PHOTZP'] == pytest.approx(30.20, rel=1e-6)
    assert row['WDSEEMED'] is None if seed % 2 else row['WDSEEMED'] == pytest.approx(0.74, rel=1e-6)

    # Scale invariance: scaling T by alpha scales FWHM by sqrt(alpha), preserves DT_FRAC & G1/G2.
    alpha = 2.25
    scaled = builder.summarize_exposure_stars({
        'HSM_T_STAR': t_s * alpha,
        'HSM_T_PSF': t_p * alpha,
        'HSM_G1_STAR': g1_s,
        'HSM_G2_STAR': g2_s,
        'HSM_G1_PSF': g1_p,
        'HSM_G2_PSF': g2_p,
        'HSM_FLAG_STAR': np.zeros(len(t_s), dtype=np.int16),
        'HSM_FLAG_PSF': np.zeros(len(t_s), dtype=np.int16),
        'CCD_NB': np.zeros(len(t_s), dtype=np.int32),
        'GAIA_BINARY': np.zeros(len(t_s), dtype=np.int16),
    })
    assert scaled['FWHM_STAR_MEDIAN'] == pytest.approx(row['FWHM_STAR_MEDIAN'] * math.sqrt(alpha), rel=1e-5)
    assert scaled['FWHM_STAR_IQR'] == pytest.approx(row['FWHM_STAR_IQR'] * math.sqrt(alpha), rel=1e-5)
    assert scaled['DT_FRAC'] == pytest.approx(row['DT_FRAC'], abs=1e-6)
    assert scaled['G1_STAR_MEDIAN'] == pytest.approx(row['G1_STAR_MEDIAN'], abs=1e-6)


def test_exposure_seeing_all_nan_or_flagged_and_split_header_fallback(tmp_path):
    """Zero clean stars emit Parquet nulls while preserving FITS headers and split PHOTZP median."""
    exp = '2099001'
    exp_dir = tmp_path / 'scratch' / exp
    val_dir = exp_dir / 'output' / persist_exp.RUN_NAME / 'psfex_interp_runner' / 'output'
    _write_validation_fits(
        val_dir / f'validation_psf-{exp}-4.fits',
        {
            'HSM_T_STAR': np.array([np.nan, -0.1, 0.2]),
            'HSM_T_PSF': np.array([0.2, 0.2, 0.2]),
            'HSM_FLAG_STAR': np.array([0, 0, 1], dtype=np.int16),
            'HSM_FLAG_PSF': np.array([0, 0, 0], dtype=np.int16),
        },
    )
    _write_split_headers(
        exp_dir,
        exp,
        {
            0: {'MJD-OBS': 58100.5, 'AIRMASS': 1.30, 'PHOTZP': 29.8, 'WDSEEMED': -1.0},
            18: {'PHOTZP': 30.0},
            35: {'PHOTZP': 30.6},
        },
    )
    products = tmp_path / 'products'
    dest = products / 'exp' / exp[:2] / exp / 'psf'
    manifest = dest.parent / 'manifests' / 'exp_persist.json'
    _run_persist(exp_dir, exp, dest, manifest)

    mask = tmp_path / 'mask.hsp'
    mask.write_bytes(b'mask')
    exp_list = tmp_path / 'pixel_exposures.csv'
    exp_list.write_text(f'pixel,exp_id\n42,{exp}\n')
    slice_path = builder.build_exposure_metadata(
        42, exp_list, products, tmp_path, tmp_path / 'out', 'sha123', mask
    )
    table = pq.read_table(slice_path)
    assert table.schema.remove_metadata() == builder.EXPOSURE_METADATA_SCHEMA
    row = table.to_pylist()[0]
    assert row['EXP_ID'] == exp
    assert row['N_STARS_CLEAN'] == 0
    assert row['N_CCDS_VALID'] == 1
    assert row['FWHM_STAR_MEDIAN'] is None
    assert row['FWHM_STAR_IQR'] is None
    assert row['DT_FRAC'] is None
    assert row['G1_STAR_MEDIAN'] is None
    assert row['MJD_OBS'] == pytest.approx(58100.5)
    assert row['AIRMASS'] == pytest.approx(1.30, rel=1e-6)
    assert row['PHOTZP'] == pytest.approx(30.0, rel=1e-6)
    assert row['WDSEEMED'] is None

    # Pre-existing manifest without exposure_header still yields star seeing with null header fields.
    legacy = json.loads(manifest.read_text())
    legacy.pop('exposure_header')
    manifest.write_text(json.dumps(legacy))
    slice_legacy = builder.build_exposure_metadata(
        42, exp_list, products, tmp_path, tmp_path / 'out_legacy', 'sha123', mask
    )
    legacy_table = pq.read_table(slice_legacy)
    assert legacy_table.schema.remove_metadata() == builder.EXPOSURE_METADATA_SCHEMA
    assert legacy_table['N_CCDS_VALID'].to_pylist() == [1]
    assert legacy_table['MJD_OBS'].to_pylist() == [None]


@pytest.mark.parametrize('seed', [5, 42])
def test_tile_unique_id_is_published_as_object_id(tmp_path, seed):
    """A catalogue without its own OBJECT_ID publishes TILE_UNIQUE_ID as it."""
    rng = np.random.default_rng(seed)
    tile = '100.240'
    tile_int = get_tile_id(tile)
    numbers = np.arange(1, 15, dtype=np.int64)
    expected_ids = get_tile_unique_id(tile_int, numbers)

    t_tu = pa.table({'XWIN_WORLD': rng.uniform(57.5, 57.9, len(numbers)),
                     'YWIN_WORLD': np.full(len(numbers), 30.0),
                     'TILE_UNIQUE_ID': expected_ids})
    aliased = builder.publish_object_id(t_tu, 'TILE_UNIQUE_ID')
    assert 'OBJECT_ID' in aliased.schema.names
    assert 'TILE_UNIQUE_ID' not in aliased.schema.names
    assert aliased.schema.field('OBJECT_ID').type == pa.int64()
    assert aliased['OBJECT_ID'].to_pylist() == expected_ids.tolist()

    # End-to-end galaxy pixel build emits OBJECT_ID and matches empty-pixel schema.
    products = tmp_path / 'products'
    mask = tmp_path / 'mask.hsp'
    mask.write_bytes(b'mask')
    ra = np.full(4, 57.74)
    dec = np.full(4, 30.0)
    pix = int(compute_spatial_index(ra[:1], dec[:1])[0] >> 48)
    for t_id, n_rows in [(tile, 4), ('101.240', 0)]:
        d = products / 'tiles' / t_id[:2] / t_id
        d.mkdir(parents=True)
        (d / 'tile_make_cat.json').write_text('{}')
        with h5py.File(d / f'final_cat-{t_id}.hdf5', 'w') as f:
            f['XWIN_WORLD'] = ra[:n_rows]
            f['YWIN_WORLD'] = dec[:n_rows]
            f['TILE_UNIQUE_ID'] = get_tile_unique_id(get_tile_id(t_id), np.arange(1, n_rows + 1))
    listing = tmp_path / 'pixel_tiles.csv'
    listing.write_text(f'pixel,tile_id\n{pix},{tile}\n')
    empty_listing = tmp_path / 'pixel_tiles_empty.csv'
    empty_listing.write_text(f'pixel,tile_id\n{pix},101.240\n')

    full_path = builder.build_pixel(pix, 'tiles', listing, products, tmp_path,
                                    tmp_path / 'gal_full', 'sha1', mask)
    empty_path = builder.build_pixel(pix, 'tiles', empty_listing, products, tmp_path,
                                     tmp_path / 'gal_empty', 'sha1', mask)
    full_tab = pq.read_table(full_path)
    empty_tab = pq.read_table(empty_path)
    assert 'OBJECT_ID' in full_tab.schema.names
    assert 'TILE_UNIQUE_ID' not in full_tab.schema.names
    assert full_tab.schema.remove_metadata() == empty_tab.schema.remove_metadata()
    builder.write_catalogue_metadata(tmp_path / 'gal_full', full_path, 'tiles', 'galaxies')
    assert pq.read_schema(tmp_path / 'gal_full/dataset/_common_metadata') == full_tab.schema.remove_metadata()


@pytest.mark.parametrize('columns', [
    None, ['XWIN_WORLD', 'YWIN_WORLD', 'TILE_UNIQUE_ID']])
@pytest.mark.parametrize('native', [True, False])
def test_published_stars_join_galaxies_on_object_id(
        tmp_path, monkeypatch, native, columns):
    """Every star that matches a galaxy finds it by OBJECT_ID, for catalogues
    with their own OBJECT_ID, per-image detection's repeated rows included, and
    for catalogue-joined ones without."""
    products, tile = tmp_path / 'products', '100.240'
    mask = tmp_path / 'mask.hsp'
    mask.write_bytes(b'mask')
    # The third detection has two rows, one per slot.
    number = np.array([1, 2, 3, 3])
    ra = np.array([57.70, 57.74, 57.78, 57.78])
    dec = np.full(4, 30.0)
    unique = get_tile_unique_id(get_tile_id(tile), number)
    d = products / 'tiles' / tile[:2] / tile
    d.mkdir(parents=True)
    (d / 'tile_make_cat.json').write_text('{}')
    with h5py.File(d / f'final_cat-{tile}.hdf5', 'w') as f:
        f['XWIN_WORLD'], f['YWIN_WORLD'], f['TILE_UNIQUE_ID'] = ra, dec, unique
        if native:
            f['OBJECT_ID'] = get_native_object_id(get_tile_id(tile), number)
    pix = int(compute_spatial_index(ra[:1], dec[:1])[0] >> 48)
    tiles = tmp_path / 'pixel_tiles.csv'
    tiles.write_text(f'pixel,tile_id\n{pix},{tile}\n')
    man = products / 'exp/20/2079614/manifests/exp_persist.json'
    man.parent.mkdir(parents=True)
    man.write_text('{}')
    exposures = tmp_path / 'pixel_exposures.csv'
    exposures.write_text(f'pixel,exp_id\n{pix},2079614\n')
    monkeypatch.setattr(builder, '_star_rows', lambda _products, exp: pa.table(
        {'RA': ra[:3], 'DEC': dec[:3], 'EXP_ID': [exp] * 3}))

    galaxies = pq.read_table(builder.build_pixel(
        pix, 'tiles', tiles, products, tmp_path, tmp_path / 'gal', 'sha1', mask,
        columns=columns))
    stars = pq.read_table(builder.build_pixel(
        pix, 'stars', exposures, products, tmp_path, tmp_path / 'stars', 'sha1',
        mask, tile_source_list=tiles))
    assert 'TILE_UNIQUE_ID' not in galaxies.schema.names
    joined = stars.join(galaxies, 'OBJECT_ID', join_type='inner',
                        right_suffix='_gal')
    assert set(joined['RA'].to_pylist()) == set(ra)
    assert joined['RA'].to_pylist() == joined['XWIN_WORLD'].to_pylist()
    offset = NATIVE_OBJECT_ID_OFFSET if native else 0
    assert set(stars['OBJECT_ID'].to_pylist()) == set((unique + offset).tolist())


@pytest.mark.parametrize('seed', [7, 31])
def test_star_object_id_cross_exposure_overlap_dateline_and_unmatched(tmp_path, monkeypatch, seed):
    """Multi-exposure stars share one PRIMARY tile OBJECT_ID across overlaps and RA 0/360;
    transients and NaN positions become Parquet NULL, and omitting tile_source_list raises."""
    rng = np.random.default_rng(seed)
    products = tmp_path / 'products'
    mask = tmp_path / 'mask.hsp'
    mask.write_bytes(b'mask')

    # Dateline seam pair at Dec = 30 deg (y = 240): 623.240 (west of 359.8446) & 000.240 (east / wraps 360).
    tiles = ['623.240', '000.240']
    dec = 30.0
    phys_ra = np.array([359.75, 359.92, 359.99997])
    phys_dec = np.array([dec, dec, dec])
    pix = int(compute_spatial_index(phys_ra[:1], phys_dec[:1])[0] >> 48)
    assert all(int(x >> 48) == pix for x in compute_spatial_index(phys_ra, phys_dec))

    expected_primary_ids = []
    for idx_tile, tile in enumerate(tiles):
        d = products / 'tiles' / tile[:2] / tile
        d.mkdir(parents=True)
        (d / 'tile_make_cat.json').write_text('{}')
        nums = np.array([101, 102, 103], dtype=np.int64) + idx_tile * 1000
        t_ids = get_tile_unique_id(get_tile_id(tile), nums)
        with h5py.File(d / f'final_cat-{tile}.hdf5', 'w') as f:
            tile_ra = phys_ra.copy()
            if tile == '000.240':
                tile_ra[2] = 0.00003
            f['XWIN_WORLD'] = tile_ra
            f['YWIN_WORLD'] = phys_dec
            f['TILE_UNIQUE_ID'] = t_ids
        pm = primary_mask(tile, tile_ra, phys_dec)
        for j in range(3):
            if pm[j]:
                expected_primary_ids.append((j, int(t_ids[j])))

    expected_by_star = dict(expected_primary_ids)
    assert expected_by_star == {
        0: int(get_tile_unique_id(get_tile_id('623.240'), 101)),
        1: int(get_tile_unique_id(get_tile_id('000.240'), 1102)),
        2: int(get_tile_unique_id(get_tile_id('000.240'), 1103)),
    }

    tile_list = tmp_path / 'pixel_tiles.csv'
    tile_list.write_text('pixel,tile_id\n' + ''.join(f'{pix},{t}\n' for t in tiles))

    # Keep star 2 on the west side of RA=0/360 (pixel 5093) while tile 000.240's PRIMARY
    # detection sits at RA=0.00003 (pixel 5104), testing dateline wrap + pre-slice overhang rescue.
    exp_ids = ['2079614', '2079615']
    star_tables = {}
    for exp in exp_ids:
        jitter_ra = rng.uniform(-0.08, 0.08, size=3) / (3600.0 * math.cos(math.radians(dec)))
        jitter_ra[2] = -abs(jitter_ra[2])
        jitter_dec = rng.uniform(-0.08, 0.08, size=3) / 3600.0
        s_ra = (phys_ra + jitter_ra) % 360.0
        s_dec = phys_dec + jitter_dec
        # 4th star: unmatched transient 5" away inside the same pixel.
        s_ra = np.append(s_ra, 359.75 + 5.0 / (3600.0 * math.cos(math.radians(dec))))
        s_dec = np.append(s_dec, dec)
        assert all(int(x >> 48) == pix for x in compute_spatial_index(s_ra, s_dec))
        star_tables[exp] = pa.table({
            'RA': s_ra,
            'DEC': s_dec,
            'EXP_ID': [exp] * 4,
            'CCD_NB': np.array([2, 18, 36, 5], dtype=np.int32),
            'SOURCE_ORDINAL': np.arange(4, dtype=np.int64),
        })
        man = products / 'exp' / exp[:2] / exp / 'manifests' / 'exp_persist.json'
        man.parent.mkdir(parents=True)
        man.write_text('{}')

    exp_list = tmp_path / 'pixel_exposures.csv'
    exp_list.write_text('pixel,exp_id\n' + ''.join(f'{pix},{e}\n' for e in exp_ids))
    monkeypatch.setattr(builder, '_star_rows', lambda _products, exp: star_tables[exp])

    # Omitting tile_source_list for stars fails loudly rather than silently writing all NULLs.
    with pytest.raises(ValueError, match='tile_source_list'):
        builder.build_pixel(pix, 'stars', exp_list, products, tmp_path, tmp_path / 'missing_tiles', 'sha1', mask)

    star_path = builder.build_pixel(
        pix, 'stars', exp_list, products, tmp_path, tmp_path / 'stars', 'sha1', mask,
        tile_source_list=tile_list,
    )
    tab = pq.read_table(star_path)
    assert tab.schema.field('OBJECT_ID').type == pa.int64()
    assert tab.schema.field('OBJECT_ID').nullable is True

    by_key = {
        (e, int(o)): oid
        for e, o, oid in zip(
            tab['EXP_ID'].to_pylist(),
            tab['SOURCE_ORDINAL'].to_pylist(),
            tab['OBJECT_ID'].to_pylist(),
        )
    }
    for exp in exp_ids:
        for ordinal in (0, 1, 2):
            assert by_key[(exp, ordinal)] == expected_by_star[ordinal]
        assert by_key[(exp, 3)] is None
    for ordinal in (0, 1, 2):
        assert by_key[(exp_ids[0], ordinal)] == by_key[(exp_ids[1], ordinal)]

    # Abandoning 000.240 never borrows 623.240's PRIMARY=False copy for stars 1 & 2.
    (tmp_path / 'abandoned.txt').write_text('000.240\n')
    ab_path = builder.build_pixel(
        pix, 'stars', exp_list, products, tmp_path, tmp_path / 'stars_ab', 'sha1', mask,
        tile_source_list=tile_list,
    )
    ab_tab = pq.read_table(ab_path)
    ab_by_key = {
        (e, int(o)): oid
        for e, o, oid in zip(
            ab_tab['EXP_ID'].to_pylist(),
            ab_tab['SOURCE_ORDINAL'].to_pylist(),
            ab_tab['OBJECT_ID'].to_pylist(),
        )
    }
    for exp in exp_ids:
        assert ab_by_key[(exp, 0)] == expected_by_star[0]
        assert ab_by_key[(exp, 1)] is None
        assert ab_by_key[(exp, 2)] is None
        assert ab_by_key[(exp, 3)] is None

    # Direct match_star_object_ids check on NaN / Inf star coordinates and empty reference.
    nan_ids = builder.match_star_object_ids(
        np.array([phys_ra[0], np.nan, np.inf]),
        np.array([phys_dec[0], 30.0, 30.0]),
        phys_ra, phys_dec, np.array([10, 20, 30], dtype=np.int64),
    )
    assert nan_ids.to_pylist() == [10, None, None]
    empty_ref_ids = builder.match_star_object_ids(
        phys_ra, phys_dec, np.array([]), np.array([]), np.array([], dtype=np.int64),
    )
    assert empty_ref_ids.to_pylist() == [None, None, None]


def test_summarize_exposure_stars_filters_gaia_binary_zero_and_resolves_moved_tar(tmp_path):
    """summarize_exposure_stars restricts PSF statistics to GAIA_BINARY == 0,
    and _star_rows / _exposure_metadata_row read <exp>.tar under products_dir,
    also after a block's products left its node's disk."""
    dt = np.dtype([
        ('HSM_T_STAR', 'f8'), ('HSM_T_PSF', 'f8'),
        ('HSM_G1_STAR', 'f8'), ('HSM_G2_STAR', 'f8'),
        ('HSM_G1_PSF', 'f8'), ('HSM_G2_PSF', 'f8'),
        ('HSM_FLAG_STAR', 'i2'), ('HSM_FLAG_PSF', 'i2'),
        ('CCD_NB', 'i4'), ('GAIA_BINARY', 'i2'),
    ])
    rows = np.zeros(12, dtype=dt)
    rows['HSM_T_STAR'][:2] = 0.20
    rows['HSM_T_PSF'][:2] = 0.20
    rows['GAIA_BINARY'][:2] = 0
    # 10 binaries / non-single stars with huge T_STAR biasing DT_FRAC if unfiltered
    rows['HSM_T_STAR'][2:] = 0.60
    rows['HSM_T_PSF'][2:] = 0.20
    rows['GAIA_BINARY'][2:] = [1, 1, 2, 2, 2, 2, 2, 2, 2, 2]
    summary = builder.summarize_exposure_stars(rows)
    assert summary['N_STARS_CLEAN'] == 2
    assert summary['DT_FRAC'] == pytest.approx(0.0, abs=1e-12)

    # A block's products, packed on its node and copied away
    exp = '2605805'
    exp_dir = tmp_path / 'scratch' / exp
    val_dir = exp_dir / 'output' / persist_exp.RUN_NAME / 'psfex_interp_runner' / 'output'
    _write_validation_fits(
        val_dir / f'validation_psf-{exp}-0.fits',
        {
            'HSM_T_STAR': np.array([0.20, 0.20]),
            'HSM_T_PSF': np.array([0.20, 0.20]),
            'HSM_G1_STAR': np.zeros(2), 'HSM_G2_STAR': np.zeros(2),
            'HSM_G1_PSF': np.zeros(2), 'HSM_G2_PSF': np.zeros(2),
            'HSM_FLAG_STAR': np.zeros(2, dtype=np.int16),
            'HSM_FLAG_PSF': np.zeros(2, dtype=np.int16),
        },
    )
    local_prod = tmp_path / 'slurm_tmpdir' / 'products'
    dest_psf = local_prod / 'exp' / exp[:2] / exp / 'psf'
    dest_man = local_prod / 'exp' / exp[:2] / exp / 'manifests' / 'exp_persist.json'
    _run_persist(exp_dir, exp, dest_psf, dest_man)

    import shutil
    pub_prod = tmp_path / 'published' / 'products'
    shutil.copytree(local_prod, pub_prod)
    shutil.rmtree(local_prod)

    tab = builder._star_rows(pub_prod, exp)
    assert len(tab) == 2
    meta_row = builder._exposure_metadata_row(pub_prod, exp)
    assert meta_row['N_STARS_CLEAN'] == 2


def test_an_exposure_without_a_psf_has_a_metadata_row_and_no_stars(tmp_path):
    exp = '2605805'
    manifest = tmp_path / 'exp' / exp[:2] / exp / 'manifests' / 'exp_persist.json'
    manifest.parent.mkdir(parents=True)
    manifest.write_text(json.dumps({'status': 'complete', 'files': [],
                                    'no_usable_psf': []}))
    assert builder._star_rows(tmp_path, exp) is None
    row = builder._exposure_metadata_row(tmp_path, exp)
    assert (row['EXP_ID'], row['N_STARS_CLEAN'], row['N_CCDS_VALID']) == (exp, 0, 0)
    assert builder.exposure_metadata_table([row]).num_rows == 1
