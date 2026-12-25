"""A zero-detection tile traverses the real tile modules without fake rows."""

import importlib
import json
from pathlib import Path
import pickle
import shutil
import sqlite3
import subprocess
import sys

from astropy.io import fits
import h5py
import numpy as np
import pytest
from sqlitedict import SqliteDict

from shapepipe.modules.merge_headers_package.merge_headers import merge_headers
from shapepipe.modules.psfex_interp_package.psfex_interp import PSFExInterpolator
from shapepipe.modules.ngmix_runner import ngmix_runner
from shapepipe.modules.merge_sep_cats_package.merge_sep_cats import MergeSep
from shapepipe.modules.make_cat_runner import make_cat_runner
from shapepipe.modules.tile_photometry_runner import tile_photometry_runner
from shapepipe.pipeline.config import CustomParser
from tests.module.test_sextractor_post_process import (
    _make_ccd_wcs, _write_exposure_headers,
)


class _RecordingLogger:
    """Minimal logger recording messages emitted during module calls."""

    def __init__(self):
        self.messages = []

    def info(self, msg, *_args, **_kwargs):
        self.messages.append(msg)

    warning = error = debug = info


@pytest.mark.parametrize("epoch_slots", [None, 12])
def test_zero_object_tile_modules_and_publication(
        tmp_path, monkeypatch, epoch_slots):
    tile, n_chunks, exp = "177.257", 2, "2360341"
    scripts = Path(__file__).resolve().parents[2] / "workflow/scripts"
    monkeypatch.syspath_prepend(str(scripts))
    complete = importlib.import_module("completeness")
    number = "-" + tile.replace(".", "-")
    products_dir = tmp_path / "products"
    run = tmp_path / tile
    log = _RecordingLogger()

    def output(stage, runner):
        path = run / "output" / stage / runner / "output"
        path.mkdir(parents=True, exist_ok=True)
        return path

    mdir = run / "manifests"
    mdir.mkdir(parents=True, exist_ok=True)

    def manifest(stage, suffix=""):
        record, ok = complete.build_manifest(stage, run, tile)
        assert ok, record["failures"]
        (mdir / f"{stage}{suffix}.json").write_text(json.dumps(record))
        return record

    # Fir 177.257's one exposure, on an image without objects.
    npy = tmp_path / f"headers-{exp}.npy"
    _write_exposure_headers(npy)
    merge_headers([[str(npy)]], str(tmp_path), tile_number=number)
    headers = str(tmp_path / f"log_exp_headers{number}.sqlite")
    detected = output("run_sp_tile_Ph", "tile_photometry_runner")
    _, header = _make_ccd_wcs(0)
    header["HISTORY"] = f"input image {exp}p.fits"
    image, weight = str(tmp_path / "image.fits"), str(tmp_path / "weight.fits")
    fits.writeto(image, np.zeros((100, 100), np.float32), header)
    fits.writeto(weight, np.ones((100, 100), np.float32), header)
    config = CustomParser()
    config.read(scripts.parent / "config/cfis/config_tile_Ph.ini")
    for name, value in dict(
            SP_PSF="fake", SP_CONFIG=str(scripts.parent / "config/cfis"),
            SP_RUN=str(run), SP_CCD_SIZE="0,100,0,100").items():
        monkeypatch.setenv(name, value)
    tile_photometry_runner(
        [image, weight, headers, ""], {"output": str(detected)}, number, config,
        "TILE_PHOTOMETRY_RUNNER", log,
    )
    cat = detected / f"sexcat{number}.fits"
    manifest("tile_photometry")
    with fits.open(cat) as hdus:
        assert len(hdus["EPOCH_0"].data) == 0
        assert len(hdus["LDAC_OBJECTS"].data) == 0

    # Real PSF interpolation.
    psfout = output("run_sp_tile_PiViVi", "psfex_interp_runner")
    psf = PSFExInterpolator(None, str(cat), str(psfout), number, log,
                            pos_params=["XWIN_WORLD", "YWIN_WORLD"])
    psf.process_me([str(tmp_path)], "psf", headers)
    psfpath = psfout / f"galaxy_psf{number}.sqlite"
    with SqliteDict(str(psfpath)) as db:
        assert len(db) == 0
    monkeypatch.setenv("SP_PSF", "fitted")
    manifest("tile_vignets")

    # Run both chunks as the workflow does, on an exposure without a PSF; merge their
    # five empty shear HDUs, assemble HDF5.
    exposures, psf_dict = tmp_path / "exp", tmp_path / "psf.pickle"
    psf_dict.write_bytes(pickle.dumps({}))
    for runner in ("split_exp_runner", "detection_runner"):
        (exposures / exp[:2] / exp / "output/run_sp_x" / runner / "output").mkdir(parents=True)
    exp_numbers = tmp_path / "exp_numbers.txt"
    exp_numbers.write_text(f"{exp}\n")
    for name, value in dict(
            SP_PSF="fake", PSF_DICT=str(psf_dict), SP_EXP=str(exposures),
            NGMIX_N_CHUNKS=str(n_chunks), SP_NGMIX_WEIGHT_SOURCE="exposure_weight").items():
        monkeypatch.setenv(name, value)
    for k in range(1, n_chunks + 1):
        monkeypatch.setenv("SP_NGMIX_CHUNK", str(k))
        ngout = output(f"run_sp_tile_ngmix_Ng{k}u", "ngmix_runner")
        log.messages.clear()
        config = CustomParser()
        config.read(scripts.parent / "config/cfis/config_tile_Ng.ini")
        assert ngmix_runner(
            [str(cat), headers, str(exp_numbers)], {"output": str(ngout)}, number, config,
            "NGMIX_RUNNER", log,
        ) == (None, None)
        logs = ngout.parent / "logs"
        logs.mkdir()
        (logs / f"process{number}.log").write_text("\n".join(log.messages))
        manifest("tile_ngmix", f"_{k}")
        with fits.open(ngout / f"ngmix{number}.fits") as hdus:
            assert len(hdus) == 6
            assert all(len(h.data) == 0 for h in hdus[1:])
    merged = output("run_sp_tile_Ms", "merge_sep_cats_runner")
    first = run / "output/run_sp_tile_ngmix_Ng1u/ngmix_runner/output" / f"ngmix{number}.fits"
    MergeSep([str(first)], number, ["ngmix"], [".fits"], str(merged),
             n_chunks, "error", log).process()
    manifest("tile_merge_cats")
    finalout = output("run_sp_tile_Mc", "make_cat_runner")
    config = CustomParser()
    options = {"SHAPE_MEASUREMENT_TYPE": "ngmix", "SAVE_PSF_DATA": "True"}
    if epoch_slots is not None:
        options["N_EPOCH_SLOTS"] = str(epoch_slots)
    config.read_dict({"MAKE_CAT_RUNNER": options})
    assert make_cat_runner(
        [str(cat), str(psfpath), str(merged / f"ngmix{number}.fits")],
        {"output": str(finalout)}, number, config, "MAKE_CAT_RUNNER", log,
    ) == (None, None)
    final = finalout / f"final_cat{number}.hdf5"
    with h5py.File(final) as h5:
        assert "TILE_ID" in h5 and "NGMIX_MCAL_FLAGS" in h5
        assert len(h5) > 50
        assert all(d.shape[0] == 0 for d in h5.values())
    made = manifest("tile_make_cat")
    assert made["epoch_cuts"]["totals"] == dict(
        considered=0, masked_fraction=0, footprint_defect=0, failed=0, objects_emptied=0)
    # Same persistent products as the publication rule.
    published = products_dir / "tiles" / tile[:2] / tile
    published.mkdir(parents=True)
    shutil.copyfile(final, published / f"final_cat-{tile}.hdf5")
    shutil.copyfile(mdir / "tile_make_cat.json", published / "tile_make_cat.json")

    # In the merged catalogue the tile remains present as a zero-length structured dataset.
    index = tmp_path / "index.sqlite"
    with sqlite3.connect(index) as db:
        db.execute("CREATE TABLE tiles(tile_id TEXT PRIMARY KEY, ra_dir TEXT, n_exp INTEGER)")
        db.execute("INSERT INTO tiles VALUES (?, ?, 1)", (tile, tile.split(".")[0]))
    with h5py.File(final) as h5:
        columns = list(h5)
    snapshot = tmp_path / "snapshot.json"
    snapshot.write_text('{"head": "abc", "branch": null, "dirty": false, "taken_at": "now"}')
    params = tmp_path / "final_cat.param"
    params.write_text("\n".join(columns) + "\n")
    campaign_cat = products_dir / "final_cat_empty.hdf5"
    argv = [sys.executable, str(scripts / "merge_final_cat.py"),
            "--products-dir", str(products_dir),
            "--index-db", str(index), "--output", str(campaign_cat),
            "--campaign", "empty", "--param-file", str(params),
            "--snapshot-json", str(snapshot)]
    merged = subprocess.run(argv, capture_output=True, text=True)
    assert merged.returncode == 0, merged.stdout + merged.stderr
    with h5py.File(campaign_cat) as h5:
        data = h5[f"patches/empty/{tile}"]
        assert data.shape == (0,)
        assert set(data.dtype.names) == set(columns)
        assert h5.attrs["n_tiles"] == 1
