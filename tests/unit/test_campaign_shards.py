"""Sharded campaigns: `sp submit`'s split and shard configs, and what
`sp run --in-allocation` publishes (workflow/scripts/shards.py, allocation.py).
"""

import importlib.util
import io
import json
import sys
import tarfile
from pathlib import Path

import numpy as np
import yaml
from astropy.io import fits

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = REPO_ROOT / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS))


def _load(name):
    spec = importlib.util.spec_from_file_location(f"_{name}", SCRIPTS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


shards = _load("shards")
allocation = _load("allocation")


def test_split_is_contiguous_in_dec_then_ra():
    tiles = ["205.272", "202.273", "204.273", "206.272", "203.273", "204.272", "100.300"]
    out = shards.split(tiles, 3)
    assert out == {"shard_000": ["204.272", "205.272", "206.272"],
                   "shard_001": ["202.273", "203.273", "204.273"],
                   "shard_002": ["100.300"]}


def test_shard_config_narrows_the_campaign(tmp_path, monkeypatch):
    tiles = tmp_path / "tiles.txt"
    tiles.write_text("# a patch\n202.273\n203.273\n204.272\n")
    run = tmp_path / "patch.yaml"
    run.write_text(yaml.safe_dump({
        "run": "patch", "machine": "fir", "tile_list": str(tiles),
        "outputs": {"products_dir": str(tmp_path / "out")},
        "shards": {"tiles": 2}}))
    monkeypatch.setenv("SP_PROFILE", "fir")
    c = shards.Campaign(run)
    assert list(c.shards) == ["shard_000", "shard_001"]
    assert c.spec["accounts"] and c.spec["tiles"] == 2
    cfg = yaml.safe_load(c.write_shard("shard_001").read_text())
    assert cfg["run"] == "patch_shard_001"
    assert cfg["outputs"]["products_dir"] == str(tmp_path / "out" / "shard_001")
    assert Path(cfg["tile_list"]).read_text() == "203.273\n"
    script = c.job_script(["shard_000", "shard_001"])
    assert script.count("run --in-allocation") == 2 and "SP_ALLOC_SHARE=2" in script


def _psf_tar(path, exp, ccd, header):
    """A persisted PSF tar holding one PSFEx-like .psf (primary + table HDU)."""
    hdu = fits.BinTableHDU.from_columns([fits.Column("PSF_MASK", "D", array=np.zeros(1))])
    for k, v in header.items():
        hdu.header[k] = v
    buf = io.BytesIO()
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(buf)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(path, "w") as t:
        info = tarfile.TarInfo(f"psfex-{exp}-{ccd}.psf")
        info.size = len(buf.getvalue())
        t.addfile(info, io.BytesIO(buf.getvalue()))


def test_publish_reads_psf_headers_and_marks_complete(tmp_path):
    local, dest = tmp_path / "local", tmp_path / "dest"
    header = {"POLDEG1": 2, "ACCEPTED": 41, "CHI2": 1.25, "REG_MODE": "fp_global",
              "RSV_OK": True, "OTHER": 3}
    _psf_tar(local / "products/exp/21/2104569/psf/2104569.tar", "2104569", "12", header)
    cat = local / "products/tiles/20/202.273/final_cat-202-273.hdf5"
    cat.parent.mkdir(parents=True)
    cat.write_bytes(b"x")
    (local / "products/single_epoch").mkdir(parents=True)
    (local / "products/single_epoch/ngmix_1ep-202-273_1.fits").write_bytes(b"y")
    (local / "sp.log").write_text("log\n")
    dest.mkdir()
    status = {"exit_code": 0, "partial": False, "n_tiles": 1}
    assert allocation.publish(local, dest, status)
    assert not (dest / "products/exp").exists()
    assert (dest / "single_epoch/ngmix_1ep-202-273_1.fits").exists()
    headers = json.loads((dest / "psf_headers.json").read_text())
    assert headers == {"2104569-12": {k: v for k, v in header.items() if k != "OTHER"}}
    manifest = (dest / "MANIFEST.sha256").read_text()
    assert "products/tiles/20/202.273/final_cat-202-273.hdf5" in manifest
    assert json.loads((dest / "COMPLETE.json").read_text())["n_final_tiles"] == 1

    (dest / "COMPLETE.json").unlink()
    assert not allocation.publish(local, dest, dict(status, partial=True, exit_code=143))
    assert not (dest / "COMPLETE.json").exists()


def test_stage_fetches_shard_by_shard(tmp_path, monkeypatch):
    """The second shard's tiles are requested only after the first's exposures."""
    stage_cadc = _load("stage_cadc")
    order = []

    def fake_fetch(url, dest, cert, ranges=1):
        order.append(dest.name)
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(b"x")
        return 1

    monkeypatch.setattr(stage_cadc, "fetch", fake_fetch)
    monkeypatch.setattr(stage_cadc, "exposure_ids", lambda p: [p.name[5:8] + "0000"])
    monkeypatch.setattr(stage_cadc.subprocess, "run", lambda *a, **k: None)
    inputs = {k: str(tmp_path / k) for k in ("tiles", "catalogues", "exposures")}
    stage_cadc.stage(["202.273", "204.272", "203.273"], inputs, "cert", streams=1, group=1)
    assert order.index("2040000p.fits.fz") < order.index("CFIS.202.273.r.fits")
    assert order.index("2020000p.fits.fz") < order.index("CFIS.203.273.r.fits")
