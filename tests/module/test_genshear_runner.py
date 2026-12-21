"""End-to-end module tests for optional ``genshear_runner`` and ``uberseg_noisefill``."""

from __future__ import annotations

import configparser
import logging
from pathlib import Path
import pickle
import sqlite3

from astropy.io import fits
from astropy.wcs import WCS
import galsim
import numpy as np
import pytest

from shapepipe.modules.genshear_package.genshear_measure import (
    DEFAULT_SIZE_CUTS,
    GenshearShapePipe,
    GenshearShapePipeConfig,
    apply_smooth_iv_from_stein_pieces,
    ensure_galsim_odd_stamp_compat,
    genshear_column_defaults,
)
from shapepipe.modules.genshear_runner import genshear_runner
from shapepipe.modules.make_cat_package import make_cat
from shapepipe.modules.merge_sep_cats_package.merge_sep_cats import MergeSep
from shapepipe.modules.ngmix_package.ngmix import BLEND_HANDLINGS, prepare_ngmix_weights


def _write_sqlite_dict(path: Path, mapping: dict) -> None:
    conn = sqlite3.connect(str(path))
    conn.execute("CREATE TABLE unnamed (key TEXT PRIMARY KEY, value BLOB)")
    for k, v in mapping.items():
        conn.execute(
            "INSERT INTO unnamed (key, value) VALUES (?, ?)",
            (str(k), sqlite3.Binary(pickle.dumps(v, protocol=4))),
        )
    conn.commit()
    conn.close()


def _make_tan_header(crval_ra: float, crval_dec: float, fscale: float = 0.25) -> dict:
    hdr = fits.Header()
    hdr["NAXIS"] = 2
    hdr["NAXIS1"] = 2048
    hdr["NAXIS2"] = 4612
    hdr["CTYPE1"] = "RA---TAN"
    hdr["CTYPE2"] = "DEC--TAN"
    hdr["CRPIX1"] = 1024.0
    hdr["CRPIX2"] = 2306.0
    hdr["CRVAL1"] = crval_ra
    hdr["CRVAL2"] = crval_dec
    # Real MegaCam-like positive parity on one axis (+0.187"/px):
    scale_deg = 0.187 / 3600.0
    hdr["CD1_1"] = -scale_deg
    hdr["CD1_2"] = 0.0
    hdr["CD2_1"] = 0.0
    hdr["CD2_2"] = scale_deg
    hdr["FSCALE"] = fscale
    w = WCS(hdr)
    return {"WCS": w, "header": hdr.tostring()}


def _build_synthetic_tile_stores(tmp_path: Path, stamp_size: int = 31, n_obj: int = 4):
    rng = np.random.default_rng(1234)
    crval_ra, crval_dec = 215.0, 54.5
    ccd_entry_0 = _make_tan_header(crval_ra, crval_dec, fscale=0.25)
    ccd_entry_1 = _make_tan_header(crval_ra + 0.002, crval_dec - 0.001, fscale=0.30)

    # Store log_exp_headers in real ShapePipe merge_headers object-array layout:
    arr0 = np.empty(40, dtype=object)
    arr0[3] = ccd_entry_0
    arr1 = np.empty(40, dtype=object)
    arr1[7] = ccd_entry_1
    headers_map = {"2500001p": arr0, "2500002p": arr1}

    psf_prof = galsim.Gaussian(fwhm=0.68).shear(g1=0.03, g2=-0.02)
    psf_arr = psf_prof.drawImage(nx=25, ny=25, scale=0.187).array.astype(np.float32)

    numbers = np.arange(1, n_obj + 1, dtype=np.int64)
    ras = crval_ra + (np.arange(n_obj) - 1.5) * 0.003
    decs = crval_dec + (np.arange(n_obj) - 1.5) * 0.002

    img_map, bkg_map, rms_map, psf_map, wgt_map, flg_map = {}, {}, {}, {}, {}, {}
    for idx, oid in enumerate(numbers):
        k = str(int(oid))
        img_map[k], bkg_map[k], rms_map[k], psf_map[k], wgt_map[k], flg_map[k] = (
            {},
            {},
            {},
            {},
            {},
            {},
        )
        gal_prof = galsim.Convolve(
            galsim.Gaussian(half_light_radius=0.45, flux=8000.0).shear(
                g1=0.15 - 0.05 * idx, g2=-0.10 + 0.04 * idx
            ),
            psf_prof,
        )
        for ep_name, ccd_entry, fsc in (
            ("2500001p-3", ccd_entry_0, 0.25),
            ("2500002p-7", ccd_entry_1, 0.30),
        ):
            xy = ccd_entry["WCS"].all_world2pix([[ras[idx], decs[idx]]], 0)[0]
            pos_rc = np.array([xy[1], xy[0]], dtype=np.float64)
            int_pos = np.round(pos_rc).astype(int)
            off_rc = pos_rc - int_pos
            gal_im = (
                gal_prof.shift(dx=off_rc[1] * 0.187, dy=off_rc[0] * 0.187)
                .drawImage(nx=stamp_size, ny=stamp_size, scale=0.187)
                .array
                / fsc
            )
            sky_bkg = np.full((stamp_size, stamp_size), 120.0, dtype=np.float32)
            sky_sig = 12.0
            noisy = (
                gal_im + sky_bkg + rng.normal(0.0, sky_sig, size=gal_im.shape)
            ).astype(np.float32)

            seg = np.zeros((stamp_size, stamp_size), dtype=np.int32)
            c = stamp_size // 2
            seg[c - 2 : c + 3, c - 2 : c + 3] = int(oid)
            # Inject a bright synthetic neighbour in the corner to exercise uberseg_noisefill:
            seg[1:5, 1:5] = int(oid) + 100
            noisy[1:5, 1:5] += 5000.0

            psf_shifted = (
                psf_prof.shift(dx=off_rc[1] * 0.187, dy=off_rc[0] * 0.187)
                .drawImage(nx=25, ny=25, scale=0.187)
                .array.astype(np.float32)
            )
            img_map[k][ep_name] = {
                "VIGNET": noisy,
                "OFFSET": off_rc,
                "INT_POS": int_pos,
                "SEG_VIGNET": seg,
                "NEIGHBOUR": (seg != 0) & (seg != int(oid)),
                "OFF_TILE": np.zeros_like(seg, dtype=bool),
            }
            bkg_map[k][ep_name] = {"VIGNET": sky_bkg}
            rms_map[k][ep_name] = {
                "VIGNET": np.full((stamp_size, stamp_size), sky_sig, dtype=np.float32)
            }
            psf_map[k][ep_name] = {"VIGNET": psf_shifted, "OFFSET": off_rc}
            # Real CFIS 0/1 weight map (tests bug #2 fix: must not interpret 1 as sigma=1 ADU!):
            wgt_map[k][ep_name] = {
                "VIGNET": np.ones((stamp_size, stamp_size), dtype=np.int16)
            }
            flg_map[k][ep_name] = {
                "VIGNET": np.zeros((stamp_size, stamp_size), dtype=np.int16)
            }

    fns = "-255-287"
    sexcat_path = tmp_path / f"sexcat{fns}.fits"
    cols = [
        fits.Column(name="NUMBER", format="K", array=numbers),
        fits.Column(name="XWIN_WORLD", format="D", array=ras),
        fits.Column(name="YWIN_WORLD", format="D", array=decs),
    ]
    # SExtractor LDAC convention: HDU 1 = LDAC_IMHEAD, HDU 2 = LDAC_OBJECTS
    fits.HDUList(
        [
            fits.PrimaryHDU(),
            fits.BinTableHDU.from_columns(
                [fits.Column(name="Field Header Card", format="80A", array=np.array(["END"]))]
            ),
            fits.BinTableHDU.from_columns(cols, name="LDAC_OBJECTS"),
        ]
    ).writeto(sexcat_path, overwrite=True)

    paths = {
        "sexcat": sexcat_path,
        "image": tmp_path / f"image_vignet{fns}.sqlite",
        "bkg": tmp_path / f"background_vignet{fns}.sqlite",
        "rms": tmp_path / f"background_rms_vignet{fns}.sqlite",
        "psf": tmp_path / f"galaxy_psf{fns}.sqlite",
        "wgt": tmp_path / f"weight_vignet{fns}.sqlite",
        "flg": tmp_path / f"flag_vignet{fns}.sqlite",
        "wcs": tmp_path / f"log_exp_headers{fns}.sqlite",
        "fns": fns,
        "ras": ras,
        "decs": decs,
        "numbers": numbers,
    }
    _write_sqlite_dict(paths["image"], img_map)
    _write_sqlite_dict(paths["bkg"], bkg_map)
    _write_sqlite_dict(paths["rms"], rms_map)
    _write_sqlite_dict(paths["psf"], psf_map)
    _write_sqlite_dict(paths["wgt"], wgt_map)
    _write_sqlite_dict(paths["flg"], flg_map)
    _write_sqlite_dict(paths["wcs"], headers_map)
    return paths


def test_uberseg_noisefill_in_ngmix_prepare_weights():
    assert "uberseg_noisefill" in BLEND_HANDLINGS
    rng = np.random.RandomState(7)
    gal = np.zeros((21, 21), dtype=np.float64)
    gal[2:6, 2:6] = 1e4  # bright neighbour
    seg = np.zeros((21, 21), dtype=np.int32)
    seg[9:12, 9:12] = 1
    seg[2:6, 2:6] = 2
    wgt = np.ones_like(gal)
    flg = np.zeros_like(gal, dtype=np.int16)
    rms = np.full_like(gal, 5.0)

    gal_ub, w_ub, _ = prepare_ngmix_weights(
        gal, wgt, flg, np.random.RandomState(7), bkg_rms=rms,
        blend_handling="uberseg", seg=seg, object_number=1,
    )
    gal_ubnf, w_ubnf, _ = prepare_ngmix_weights(
        gal, wgt, flg, rng, bkg_rms=rms,
        blend_handling="uberseg_noisefill", seg=seg, object_number=1,
    )
    # Identical Voronoi weight mask, but neighbour light is replaced by sky noise:
    np.testing.assert_array_equal(w_ub, w_ubnf)
    assert np.all(gal_ub[2:6, 2:6] == 1e4)
    assert np.max(np.abs(gal_ubnf[2:6, 2:6])) < 50.0


def test_genshear_shapepipe_wcs_vs_external_centroid_and_make_cat(tmp_path: Path):
    pytest.importorskip("genshear")
    stores = _build_synthetic_tile_stores(tmp_path, stamp_size=31, n_obj=4)
    out_wcs = tmp_path / "out_wcs"
    out_wcs.mkdir()

    cfg_wcs = GenshearShapePipeConfig(
        estimator="moments",
        size_cuts=DEFAULT_SIZE_CUTS,
        iv_snr_knee=18.0,
        centroid_source="wcs",
        blend_handling="uberseg_noisefill",
        seed_offset=100,
    )
    runner_wcs = GenshearShapePipe(
        tile_cat_path=stores["sexcat"],
        image_vignet_path=stores["image"],
        psf_vignet_path=stores["psf"],
        weight_vignet_path=stores["wgt"],
        flag_vignet_path=stores["flg"],
        wcs_headers_path=stores["wcs"],
        output_dir=out_wcs,
        file_number_string=stores["fns"],
        config=cfg_wcs,
        bkg_vignet_path=stores["bkg"],
        bkg_rms_vignet_path=stores["rms"],
    )
    res_wcs, fits_wcs = runner_wcs.process()
    assert fits_wcs.is_file()
    assert res_wcs["n_measured"] == 4
    assert np.all(res_wcs["flags"] == 0)
    assert np.all(np.isfinite(res_wcs["e"]))
    assert np.all(np.isfinite(res_wcs["Rw"]))
    assert np.all(np.isfinite(res_wcs["Rw_iv"]))
    assert np.all(res_wcs["w_iv"][0] > 0)
    assert np.all(np.diagonal(res_wcs["Rw_iv"][0], axis1=1, axis2=2) > 0)

    # Identical external coordinates must reproduce WCS centroid measurements to machine precision:
    ext_npz = tmp_path / "ext_same.npz"
    np.savez(
        ext_npz,
        NUMBER=stores["numbers"],
        RA_EXT=stores["ras"],
        DEC_EXT=stores["decs"],
    )
    out_ext = tmp_path / "out_ext"
    out_ext.mkdir()
    cfg_ext = GenshearShapePipeConfig(
        estimator="moments",
        size_cuts=DEFAULT_SIZE_CUTS,
        iv_snr_knee=18.0,
        centroid_source="external",
        blend_handling="uberseg_noisefill",
        seed_offset=100,
    )
    runner_ext = GenshearShapePipe(
        tile_cat_path=stores["sexcat"],
        image_vignet_path=stores["image"],
        psf_vignet_path=stores["psf"],
        weight_vignet_path=stores["wgt"],
        flag_vignet_path=stores["flg"],
        wcs_headers_path=stores["wcs"],
        output_dir=out_ext,
        file_number_string=stores["fns"],
        config=cfg_ext,
        bkg_vignet_path=stores["bkg"],
        bkg_rms_vignet_path=stores["rms"],
        external_centroid_path=ext_npz,
    )
    res_ext, _ = runner_ext.process()
    assert np.all(res_ext["cen_src"] == 1)
    np.testing.assert_allclose(res_ext["e"], res_wcs["e"], atol=1e-6)
    np.testing.assert_allclose(res_ext["Rw_iv"], res_wcs["Rw_iv"], atol=1e-6)

    # Displaced external centroids must change the measured sub-pixel moments cleanly:
    ext_shift = tmp_path / "ext_shift.npz"
    np.savez(
        ext_shift,
        NUMBER=stores["numbers"],
        RA_EXT=stores["ras"] + (0.35 * 0.187 / 3600.0),
        DEC_EXT=stores["decs"] - (0.25 * 0.187 / 3600.0),
    )
    res_shift, _ = GenshearShapePipe(
        tile_cat_path=stores["sexcat"],
        image_vignet_path=stores["image"],
        psf_vignet_path=stores["psf"],
        weight_vignet_path=stores["wgt"],
        flag_vignet_path=stores["flg"],
        wcs_headers_path=stores["wcs"],
        output_dir=out_ext,
        file_number_string=stores["fns"],
        config=cfg_ext,
        bkg_vignet_path=stores["bkg"],
        bkg_rms_vignet_path=stores["rms"],
        external_centroid_path=ext_shift,
    ).process()
    assert np.max(np.abs(res_shift["e"] - res_wcs["e"])) > 1e-3

    # Test chunked genshear_runner (2 chunks) -> MergeSep -> SaveCatalogue(mode='genshear')
    # and verify 100% match with workflow/config/cfis/final_cat_genshear.param!
    for ck, (rmin, rmax) in enumerate(((1, 2), (3, 4)), start=1):
        cdir = tmp_path / f"run_sp_tile_genshear_Gs{ck}u" / "genshear_runner" / "output"
        cdir.mkdir(parents=True)
        cp = configparser.ConfigParser()
        cp.read_dict(
            {
                "GENSHEAR_RUNNER": {
                    "ESTIMATOR": "moments",
                    "BKG_SUB": "True",
                    "BKG_RMS_VIGNET_PATH": str(stores["rms"]),
                    "ID_OBJ_MIN": str(rmin),
                    "ID_OBJ_MAX": str(rmax),
                    "SEED_OFFSET": "100",
                }
            }
        )
        # Attach getexpanded helper matching ShapePipe's CustomConfigParser
        cp.getexpanded = cp.get  # type: ignore[attr-defined]
        genshear_runner(
            [
                str(stores["sexcat"]),
                str(stores["image"]),
                str(stores["bkg"]),
                str(stores["psf"]),
                str(stores["wgt"]),
                str(stores["flg"]),
                str(stores["wcs"]),
            ],
            {"output": str(cdir)},
            stores["fns"],
            cp,
            "GENSHEAR_RUNNER",
            logging.getLogger("test_gs"),
        )

    ms_out = tmp_path / "merged"
    ms_out.mkdir()
    c1_file = (
        tmp_path
        / "run_sp_tile_genshear_Gs1u"
        / "genshear_runner"
        / "output"
        / f"genshear{stores['fns']}.fits"
    )
    MergeSep(
        [str(c1_file)],
        stores["fns"],
        ["genshear"],
        [".fits"],
        str(ms_out),
        2,
        "always",
        logging.getLogger("test_ms"),
    ).process()
    merged_gs = ms_out / f"genshear{stores['fns']}.fits"
    assert merged_gs.is_file()

    final_cols = {"NUMBER": stores["numbers"].copy()}
    sc = make_cat.SaveCatalogue(final_cols, len(stores["numbers"]), logging.getLogger("test_mc"))
    assert sc.process("genshear", str(merged_gs)) is None

    repo_root = Path(__file__).resolve().parents[2]
    param_lines = [
        ln.strip()
        for ln in (repo_root / "workflow" / "config" / "cfis" / "final_cat_genshear.param")
        .read_text()
        .splitlines()
        if ln.strip() and not ln.strip().startswith("#")
    ]
    for col in param_lines:
        assert col in final_cols, f"Missing allow-listed column {col} in make_cat output"
    np.testing.assert_allclose(final_cols["GS_E1"], res_wcs["e"][:, 0], atol=1e-6)
    np.testing.assert_allclose(final_cols["GS_W_IV_S400"], res_wcs["w_iv"][0], atol=1e-6)


def test_galsim_compat_and_defaults():
    ensure_galsim_odd_stamp_compat()
    defs = genshear_column_defaults(5)
    assert defs["GS_FLAGS"].shape == (5,)
    assert np.all(defs["GS_FLAGS"] == -1)


def test_genshear_completeness_and_epoch_cuts_lifecycle(tmp_path, monkeypatch):
    """Verify tile_genshear -> tile_make_cat completeness & PR #922 epoch_cuts lifecycle."""
    pytest.importorskip("genshear")
    import json
    import logging
    import sys

    repo = Path(__file__).resolve().parents[2]
    scripts_dir = str(repo / "workflow" / "scripts")
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    import completeness
    import epoch_cuts

    stores = _build_synthetic_tile_stores(tmp_path, stamp_size=31, n_obj=4)
    tile_dir = tmp_path / "work" / "tiles" / "25" / "255.287"
    chunk_stage_dir = tile_dir / "output" / "run_sp_tile_genshear_Gs1u"
    gs_out = chunk_stage_dir / "genshear_runner" / "output"
    gs_logs = chunk_stage_dir / "genshear_runner" / "logs"
    gs_out.mkdir(parents=True)
    gs_logs.mkdir(parents=True)

    log_file = gs_logs / "process-255-287.log"
    logger = logging.getLogger("test_gs_epoch_cuts")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fh = logging.FileHandler(log_file)
    logger.addHandler(fh)

    cfg = GenshearShapePipeConfig(estimator="moments", size_cuts=(0.4, 0.707))
    runner = GenshearShapePipe(
        stores["sexcat"],
        stores["image"],
        stores["psf"],
        stores["wgt"],
        stores["flg"],
        stores["wcs"],
        gs_out,
        "-255-287",
        cfg,
        bkg_vignet_path=stores["bkg"],
        bkg_rms_vignet_path=stores["rms"],
        w_log=logger,
    )
    runner.process()
    fh.flush()
    fh.close()
    logger.handlers.clear()

    monkeypatch.setenv("SP_GENSHEAR_CHUNK", "1")
    monkeypatch.setenv("NGMIX_N_CHUNKS", "1")

    m_gs, ok_gs = completeness.build_manifest("tile_genshear", tile_dir, "255.287")
    assert ok_gs is True, m_gs
    assert m_gs["status"] == "complete"
    assert m_gs["epoch_cuts"]["considered"] >= 4
    (tile_dir / "manifests").mkdir(parents=True, exist_ok=True)
    (tile_dir / "manifests" / "tile_genshear_1.json").write_text(json.dumps(m_gs))

    mc_out = tile_dir / "output" / "run_sp_tile_Mc" / "make_cat_runner" / "output"
    mc_out.mkdir(parents=True)
    fc_path = mc_out / "final_cat-255.287.hdf5"
    fc_path.write_bytes(b"placeholder_hdf5")

    m_mc, ok_mc = completeness.build_manifest("tile_make_cat", tile_dir, "255.287")
    assert ok_mc is True, m_mc
    assert m_mc["status"] == "complete"
    assert m_mc["epoch_cuts"]["totals"]["considered"] == m_gs["epoch_cuts"]["considered"]

    prod_dir = tmp_path / "products" / "tiles" / "25" / "255.287"
    prod_dir.mkdir(parents=True)
    prod_fc = prod_dir / "final_cat-255.287.hdf5"
    prod_fc.write_bytes(b"placeholder_hdf5")
    (prod_dir / "tile_make_cat.json").write_text(json.dumps(m_mc))

    validated = epoch_cuts.require_durable_manifest(prod_fc, "255.287", n_chunks=1)
    assert validated["status"] == "complete"
