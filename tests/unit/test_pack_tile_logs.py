"""Tests for workflow/scripts/pack_tile_logs.py."""

import sys
import tarfile
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[2] / "workflow" / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import pack_tile_logs  # noqa: E402


def test_save_and_pack_tile_logs(tmp_path):
    tile_dir = tmp_path / "work" / "tiles" / "20" / "207.257"
    # Simulate early-cleaned stage logs
    git_log = tile_dir / "output" / "run_sp_tile_Git" / "logs" / "log_sp.log"
    git_log.parent.mkdir(parents=True)
    git_log.write_text("git stage log\n")

    saved = pack_tile_logs.save_stage_logs(
        [tile_dir / "output" / "run_sp_tile_Git", tile_dir / "output" / "run_sp_tile_Uz"],
        tile_dir / "logs",
    )
    assert saved == 1
    # Remove early stage dir as tile_photometry does
    git_log.unlink()

    # Simulate remaining stage logs and manifests
    ng_log = tile_dir / "output" / "run_sp_tile_ngmix_Ng1u" / "ngmix_runner" / "logs" / "process-1.log"
    ng_log.parent.mkdir(parents=True)
    ng_log.write_text("ngmix chunk 1\n")

    mc_log = tile_dir / "output" / "run_sp_tile_Mc" / "make_cat_runner" / "logs" / "process-1.log"
    mc_log.parent.mkdir(parents=True)
    mc_log.write_text("make_cat + aperture_photometry ZPs\n")

    man = tile_dir / "manifests" / "tile_make_cat.json"
    man.parent.mkdir(parents=True)
    man.write_text('{"status": "complete"}\n')

    # Unrelated pixel data should not be archived
    big = tile_dir / "output" / "run_sp_tile_Mc" / "make_cat_runner" / "output" / "final_cat.hdf5"
    big.parent.mkdir(parents=True)
    big.write_bytes(b"0" * 1024)

    out_tar = tmp_path / "products" / "tiles" / "20" / "207.257" / "tile_logs-207.257.tar.gz"
    count = pack_tile_logs.pack_tile_logs(tile_dir, out_tar)
    assert count == 4
    assert out_tar.is_file()

    with tarfile.open(out_tar, "r:gz") as tf:
        names = set(tf.getnames())
    assert names == {
        "logs/run_sp_tile_Git/logs/log_sp.log",
        "logs/run_sp_tile_ngmix_Ng1u/ngmix_runner/logs/process-1.log",
        "logs/run_sp_tile_Mc/make_cat_runner/logs/process-1.log",
        "manifests/tile_make_cat.json",
    }
