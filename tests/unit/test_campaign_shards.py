"""`sp stream`: how it cuts a campaign into shards, their configs, jobs and images; and
what `sp run` publishes (workflow/scripts/shards.py, allocation.py)."""

import importlib.util
import io
import json
import os
import signal
import subprocess
import sys
import tarfile
from argparse import Namespace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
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


def test_blocks_are_two_rows_high_and_share_their_bands():
    """On the equator, where columns of tiles line up; the walk turns back at the
    end of a strip, and a tile in other bands joins a block of its own kind."""
    tiles = [f"{x}.{y}" for y in (180, 181, 182, 183) for x in range(200, 204)]
    blocks = shards.split(tiles, 4)
    assert [b for _, b in blocks] == [None] * 4
    assert [set(t) for t, _ in blocks] == [
        {f"{x}.{y}" for x in xs for y in ys} for ys, xs in (
            ((180, 181), (200, 201)), ((180, 181), (202, 203)),
            ((182, 183), (202, 203)), ((182, 183), (200, 201)))]
    bands = dict.fromkeys(tiles, "z") | {"203.180": "z2", "203.182": "z2"}
    blocks = shards.split(tiles, 4, bands)
    assert sorted(t for block, _ in blocks for t in block) == sorted(tiles)
    assert all(bands[t] == b for block, b in blocks for t in block)
    assert [len(t) for t, b in blocks if b == "z2"] == [2]
    far = shards.split(["200.180", "201.180", "206.180", "207.180"], 4)
    assert [t for t, _ in far] == [["200.180", "201.180"], ["206.180", "207.180"]]


def test_a_campaign_keeps_its_blocks(tmp_path, monkeypatch):
    """Those of its first submission, whatever the tile list becomes."""
    c = _campaign(tmp_path, monkeypatch, shards={"tiles": 1})
    assert list(c.shards.values()) == [["202.273"], ["203.273"]]
    c.write_shard("shard_000")
    (tmp_path / "tiles.txt").write_text("202.272\n202.273\n203.273\n")
    assert list(shards.Campaign(c.run_cfg).shards.values()) == [
        ["202.273"], ["203.273"], ["202.272"]]


def test_shard_config_narrows_the_campaign(tmp_path, monkeypatch):
    tiles = tmp_path / "tiles.txt"
    tiles.write_text("# a patch\n202.273\n203.273\n204.272\n")
    run = tmp_path / "patch.yaml"
    run.write_text(yaml.safe_dump({
        "run": "patch", "machine": "fir", "tile_list": str(tiles),
        "outputs": {"products_dir": str(tmp_path / "out")},
        "tractor": {"bands": None}, "shards": {"tiles": 2}}))
    c = shards.Campaign(run)
    assert list(c.shards) == ["shard_000", "shard_001"]
    assert c.spec["accounts"] and c.spec["tiles"] == 2
    cfg = yaml.safe_load(c.write_shard("shard_001").read_text())
    assert cfg["run"] == "patch_shard_001"
    assert cfg["outputs"]["products_dir"] == str(tmp_path / "out" / "shard_001")
    assert Path(cfg["tile_list"]).read_text() == "203.273\n"
    assert f"run -c {c.root}/shard_001/run.yaml" in c.job_script("shard_001")


@pytest.mark.parametrize("spec, asks", [({}, False), ({"min_free_gb": 460}, True)])
def test_a_job_is_submitted_without_the_shells_own_allocation(
        tmp_path, monkeypatch, spec, asks):
    """And may requeue where the campaign sets a floor for the node's free disk."""
    c = _campaign(tmp_path, monkeypatch, shards={"tiles": 1, **spec})
    monkeypatch.setenv("SLURM_TMPDIR", "/scratch/someone/stale")
    calls = []
    monkeypatch.setattr(shards.subprocess, "check_output",
                        lambda cmd, env, **_: calls.append((cmd, env)) or "12\n")
    shards.submit(c, "shard_000")
    (cmd, env), = calls
    assert "SLURM_TMPDIR" not in env
    assert ("--requeue" in cmd) is asks
    assert [(j["jobid"], j["shards"]) for j in c.submitted()] == [("12", ["shard_000"])]


def test_job_scripts_name_disks_by_their_link(monkeypatch):
    """Candide resolves /<disk> to /automnt/<disk>, which other nodes may lack."""
    monkeypatch.setattr(Path, "resolve", lambda self: Path("/automnt") / self.relative_to("/"))
    assert shards.resolved("/n17data/run.yaml") == Path("/n17data/run.yaml")


@pytest.mark.parametrize("inputs", [
    {"tiles": "/sims/$run/images/SP_tiles", "exposures": "$sky/$run/images/SP_exp"}])
def test_a_shard_reads_the_campaigns_inputs(tmp_path, monkeypatch, inputs):
    """Simulation inputs named by `$run` are the branch's in every shard, and a
    shorthand of the run config (`sky`) is written out."""
    c = _campaign(tmp_path, monkeypatch, machine="candide", run="1z2z_grid_1",
                  input_type="image_sims", shards={"tiles": 1}, inputs=inputs,
                  sky="/sims", tractor={"band_dirs": ["$sky/$run/images/bands"]})
    assert "/1z2z_grid_1/images/SP_tiles" in c.cfg["inputs"]["tiles"]
    for shard in c.shards:
        cfg = shards.run_config.load(
            REPO_ROOT / "workflow" / "config.yaml", c.write_shard(shard))
        assert cfg["run"] == f"1z2z_grid_1_{shard}"
        assert cfg["inputs"] == c.cfg["inputs"]
        assert cfg["tractor"]["band_dirs"] == ["/sims/1z2z_grid_1/images/bands"]


def _campaign(tmp_path, monkeypatch, **config):
    """A two-tile Fir campaign, one tile per shard, with nothing queued."""
    tiles = tmp_path / "tiles.txt"
    tiles.write_text("202.273\n203.273\n")
    run = tmp_path / "patch.yaml"
    run.write_text(yaml.safe_dump({
        "run": "patch", "machine": "fir", "tile_list": str(tiles),
        "outputs": {"products_dir": str(tmp_path / "out")},
        "tractor": {"bands": None}, **config}))
    c = shards.Campaign(run)
    monkeypatch.setattr(c, "queued", dict)
    return c


def test_side_by_side_shards_start_servers_on_sockets_of_their_own(tmp_path):
    """Two campaigns in one job each start a JAX server on the job's GPU: a
    shared path would be unlinked by the second as it starts, and by the first
    to finish."""
    stub = tmp_path / "bin" / "apptainer"
    stub.parent.mkdir()
    stub.write_text('#!/bin/bash\n'
                    'for a in "$@"; do [[ $a == *.sock ]] && : > "$a"; done\n')
    stub.chmod(0o755)
    code = ("import sys; sys.path.insert(0, sys.argv[1]); import gpu_servers, run_config;"
            "cfg = run_config.load(sys.argv[3], {'machine': 'fir', 'container': '/image'});"
            "print(gpu_servers.start(cfg, sys.argv[2])[1])")
    env = dict(os.environ, PATH=f"{stub.parent}:{os.environ['PATH']}",
               SLURM_JOB_ID="77", CUDA_VISIBLE_DEVICES="0,1")
    socks = []
    for shard in ("a", "b"):
        out = subprocess.run(
            [sys.executable, "-c", code, str(SCRIPTS), str(tmp_path / shard),
             str(REPO_ROOT / "workflow" / "config.yaml")],
            env=env, capture_output=True, text=True, check=True).stdout
        socks += out.strip().split(":")
    for s in socks:
        Path(s).unlink()
    assert len(set(socks)) == 4


@pytest.mark.parametrize("psf_model, bands, starts", [
    ("fake", None, False), ("fitted", None, True), ("fake", "u,r", True)])
def test_a_jax_server_starts_only_for_the_stages_that_call_it(psf_model, bands, starts):
    """The pixel PSF fit and Tractor go to the server."""
    cfg = {"psf_model": psf_model, "tractor": {"bands": bands}}
    assert allocation.uses_jax_server(cfg) is starts


def test_a_run_measures_the_first_bands_its_tiles_all_have(tmp_path):
    """`sp run` on a config that leaves the choice open, over images on disk."""
    cfg = {"tractor": {"bands": "r,z/z2", "band_dirs": [str(tmp_path)]},
           "inputs": {"tiles": str(tmp_path)}}
    tiles = ["202.273", "203.273"]
    for tile, bands in zip(tiles, (("r", "z", "z2"), ("r", "z2"))):
        for path in allocation.stage_cadc.tile_files(tile, cfg["inputs"], bands):
            path.touch()
    assert allocation.choose_bands(cfg, tiles[:1])["tractor"]["bands"] == "r,z,z2"
    assert allocation.choose_bands(cfg, tiles)["tractor"]["bands"] == "r,z2"
    with pytest.raises(SystemExit, match="in none of these bands"):
        allocation.choose_bands(cfg, ["204.273"])


def test_choose_bands_and_compress_images_handle_per_tile_bands(tmp_path, monkeypatch):
    """Mixed-band tile dicts keep per-tile bands without collapsing tractor.bands."""
    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures", "compressed")}
    cfg = {
        "container": "box",
        "tractor": {"bands": "u,g,r,i,z/z2", "band_dirs": [inputs["tiles"]]},
        "inputs": inputs,
    }
    mixed = {"202.273": "u,r", "203.273": "r"}
    assert allocation.choose_bands(cfg, mixed) is cfg
    with pytest.raises(ValueError, match="unknown y"):
        allocation.choose_bands(cfg, {"202.273": "u,y"})

    calls = []
    monkeypatch.setattr(allocation.subprocess, "Popen", lambda cmd, **k: calls.append(cmd))
    monkeypatch.setattr(allocation.stage_cadc, "exposure_ids", lambda p: ["2113873"])
    (tmp_path / "tiles").mkdir()
    for t, b in mixed.items():
        for p in allocation.stage_cadc.tile_files(t, inputs, b):
            p.touch()
    allocation.compress_images(cfg, mixed, {}, tmp_path / "logs" / "compress.log")
    (cmd,) = calls
    compressed_names = {Path(a).name for a in cmd[cmd.index(inputs["compressed"]) + 1:]}
    assert "CFIS.202.273.u.fits" in compressed_names
    assert "CFIS.203.273.u.fits" not in compressed_names
    assert "CFIS.203.273.r.fits" in compressed_names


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
    header = {"POLDEG1": 2, "ACCEPTED": 41, "CHI2": 1.25, "PSFREG_P": "stack5",
              "RSV_OK": True, "OTHER": 3}
    _psf_tar(local / "products/exp/21/2104569/psf/2104569.tar", "2104569", "12", header)
    cat = local / "products/tiles/20/202.273/final_cat-202-273.hdf5"
    cat.parent.mkdir(parents=True)
    cat.write_bytes(b"x")
    (local / "sp.log").write_text("log\n")
    dest.mkdir()
    status = {"exit_code": 0, "partial": False, "n_tiles": 1, "job": "42"}
    assert allocation.publish(local, dest, status)
    assert not (dest / "logs/sp-42.log").exists()
    assert not (dest / "products/exp").exists()
    headers = json.loads((dest / "psf_headers.json").read_text())
    assert headers == {"2104569-12": {k: v for k, v in header.items() if k != "OTHER"}}
    manifest = (dest / "MANIFEST.sha256").read_text()
    assert "products/tiles/20/202.273/final_cat-202-273.hdf5" in manifest
    assert json.loads((dest / "COMPLETE.json").read_text())["n_final_tiles"] == 1

    (dest / "COMPLETE.json").unlink()
    assert not allocation.publish(local, dest, dict(status, partial=True, exit_code=143))
    assert not (dest / "COMPLETE.json").exists()
    assert (dest / "logs/sp-42.log").read_text() == "log\n"


def test_a_job_on_a_full_node_requeues_without_it(monkeypatch):
    """With too little free local disk the job requeues, then adds its node to
    the nodes it excludes; with enough it calls nothing."""
    calls = []
    monkeypatch.setenv("SLURM_TMPDIR", "/scratch")
    monkeypatch.setenv("SLURM_JOB_ID", "42")
    monkeypatch.setenv("SLURMD_NODENAME", "n30")
    monkeypatch.setattr(allocation.shutil, "disk_usage",
                        lambda path: SimpleNamespace(free=400e9))
    monkeypatch.setattr(allocation.signal, "signal", lambda *a: None)
    monkeypatch.setattr(allocation.subprocess, "check_output",
                        lambda cmd, **k: "   ReqNodeList=(null) ExcNodeList=n[17,36]\n")
    monkeypatch.setattr(allocation.subprocess, "run", lambda cmd, **k: calls.append(cmd))

    allocation.decline_full_node(300)
    assert calls == []
    with pytest.raises(SystemExit):
        allocation.decline_full_node(460)
    assert calls == [["scontrol", "requeue", "42"],
                     ["scontrol", "update", "JobId=42", "ExcNodeList=n[17,36],n30"]]


@pytest.fixture
def stream(tmp_path, monkeypatch):
    """`sp stream` on four one-tile shards of 3 GB, each with one exposure of 1.5 GB
    that it shares with the next or the last, over a queue and an archive that are
    dictionaries. `held` tiles' images are elsewhere on disk."""
    tiles = ["200.180", "202.180", "204.180", "206.180"]
    exposure = dict(zip(tiles, ("2000000", "2000000", "2000001", "2000001")))
    queue, fetched, submitted = {}, [], []
    stage = shards.stage_cadc
    monkeypatch.setattr(stage, "check_certificate", lambda cert: None)
    monkeypatch.setattr(stage, "absent_from_archive", lambda files, cert: [])
    monkeypatch.setattr(stage, "exposure_ids", lambda p: [exposure[p.name[5:12]]])
    monkeypatch.setattr(shards.Campaign, "queued", lambda self: dict(queue))
    (tmp_path / "tiles.txt").write_text("\n".join(tiles))
    run = tmp_path / "run.yaml"
    run.write_text(yaml.safe_dump({
        "run": "s", "machine": "candide", "tile_list": str(tmp_path / "tiles.txt"),
        "inputs": {k: str(tmp_path / "held" / k) for k in ("tiles", "exposures")},
        "outputs": {"products_dir": str(tmp_path / "out"), "run_dir": str(tmp_path / "work")},
        "tractor": {"bands": None},
        "shards": {"tiles": 1, "jobs": 1, "ahead": 1, "images_gb": 13}}))

    def submit(c, shard):
        submitted.append(shard)
        queue[shard] = ("1", "RUNNING")
        log = c.submitted() + [{"jobid": "1", "shards": [shard]}]
        shards.write_json(c.root / "SUBMITTED.json", log)

    def fetch(self, shard):
        cfg = yaml.safe_load(self.c.write_shard(shard).read_text())
        (tile,) = self.c.shards[shard]
        (self.c.root / shard / "exposures.txt").write_text(exposure[tile])
        coadds = stage.tile_files(tile, cfg["inputs"], ("r",))
        for paths, size in ((coadds, 3), (stage.exp_paths(exposure[tile], cfg["inputs"]), 1.5)):
            for n, path in enumerate(paths):
                if not path.exists():
                    fetched.append(path.name)
                    path.touch()
                    os.truncate(path, 0 if n else int(size * 1e9))
        self.fetching[shard] = SimpleNamespace(poll=lambda: 0, returncode=0)

    monkeypatch.setattr(shards, "submit", submit)
    monkeypatch.setattr(shards.Stream, "fetch", fetch)

    def start():
        c = shards.Campaign(run, streaming=True)
        for d in (c.images / "tiles", c.images / "exposures", c.root / "logs"):
            d.mkdir(parents=True, exist_ok=True)
        return shards.Stream(c)

    def end(shard, complete=True):
        del queue[shard]
        if complete:
            (tmp_path / "out" / shard / "COMPLETE.json").touch()

    return SimpleNamespace(start=start, end=end, queue=queue, fetched=fetched,
                           submitted=submitted, images=tmp_path / "work" / "images")


def _on_disk(images):
    return sorted(p.name for p in images.glob("*/*") if p.stat().st_size)


def test_stream_deletes_what_is_done_and_keeps_shared_exposures(stream):
    s = stream.start()
    for _ in range(2):
        assert not s.step()
    assert stream.submitted == ["shard_000"]
    assert _on_disk(stream.images) == [
        "2000000p.fits.fz", "CFIS.200.180.r.fits", "CFIS.202.180.r.fits"]
    s.step()
    stream.end("shard_000")
    s.step()
    assert "CFIS.200.180.r.fits" not in _on_disk(stream.images)
    assert stream.submitted == ["shard_000", "shard_001"]
    s.step()
    stream.end("shard_001")
    for _ in range(3):
        s.step()
    # Room for the last shard is made of the exposure that no shard needs.
    assert _on_disk(stream.images) == [
        "2000001p.fits.fz", "CFIS.204.180.r.fits", "CFIS.206.180.r.fits"]
    stream.end("shard_002")
    s.step()
    stream.end("shard_003")
    assert s.step()
    assert len(stream.fetched) == len(set(stream.fetched))


def test_stream_goes_on_after_a_kill(stream, monkeypatch):
    """Neither a job in the queue, nor a finished shard, nor an image on disk is
    repeated. A shard waits for its Gaia stars."""
    s = stream.start()
    for _ in range(3):
        s.step()
    fetched = list(stream.fetched)
    stream.end("shard_000")
    s = stream.start()
    s.step()
    assert stream.submitted == ["shard_000", "shard_001"]
    s = stream.start()
    s.step()
    assert stream.submitted == ["shard_000", "shard_001"]
    s.step()
    assert "shard_002" in stream.start().ready
    s = stream.start()
    # Nor are its images deleted for the room it needs itself.
    s.images_gb = 13
    assert s.make_room("shard_002")
    assert "CFIS.204.180.r.fits" in _on_disk(stream.images)
    assert stream.fetched[:len(fetched)] == fetched
    assert len(stream.fetched) == len(set(stream.fetched))


def test_stream_sets_a_shard_aside_after_two_failures(stream, capsys):
    s = stream.start()
    for _ in range(2):
        s.step()
    for _ in range(2):
        stream.end("shard_000", complete=False)
        s.step()
        assert not s.set_aside() and stream.submitted[-1] == "shard_000"
        s.step()
    assert s.set_aside() == {"shard_000"}
    assert stream.submitted == ["shard_000", "shard_000", "shard_001"]
    assert "job 1 ended without its catalogues, 2 of 2" in capsys.readouterr().out


def test_a_stream_reads_its_own_images_and_binds_those_it_links(tmp_path, stream):
    (tmp_path / "held" / "tiles").mkdir(parents=True)
    c = stream.start().c
    cfg = yaml.safe_load(c.write_shard("shard_002").read_text())
    assert cfg["inputs"]["tiles"] == str(stream.images / "tiles")
    assert cfg["inputs"]["held"] == [str(tmp_path / "held" / "tiles")]
    assert f"export APPTAINER_BIND={tmp_path}/held/tiles\n" in c.job_script("shard_002")


def test_a_job_compresses_what_was_fetched_and_not_what_is_linked(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(allocation.subprocess, "Popen", lambda cmd, **k: calls.append(cmd))
    monkeypatch.setattr(allocation.stage_cadc, "exposure_ids", lambda p: ["2113873"])
    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures", "compressed")}
    cfg = {"container": "box", "tractor": {"bands": None}, "inputs": inputs}
    image, weight = allocation.stage_cadc.tile_files("254.289", inputs, ("r",))
    image.parent.mkdir()
    image.symlink_to(tmp_path / "compressed" / image.name)
    allocation.compress_images(cfg, ["254.289"], {}, tmp_path / "logs" / "log")
    (cmd,) = calls
    exposures = [str(p) for p in allocation.stage_cadc.exp_paths("2113873", inputs)]
    assert cmd[-5:] == [inputs["compressed"], str(weight), *exposures]
    del inputs["compressed"]
    assert allocation.compress_images(cfg, ["254.289"], {}, tmp_path / "log") is None


def test_each_tile_is_measured_in_every_z_image_the_archive_has(
        tmp_path, monkeypatch):
    """A block's config names its bands, and a tile without z is left out."""
    def absent(files, cert):
        return [p for p in files if p.name in (
            "WISHES.202.273.z.fits", "WISHES.203.273.z.fits",
            "PSS.DR4gold.203.273.z.fits", "PSS.DR4gold.204.273.z.fits")]
    monkeypatch.setattr(shards.stage_cadc, "check_certificate", lambda cert: None)
    monkeypatch.setattr(shards.stage_cadc, "absent_from_archive", absent)
    (tmp_path / "tiles.txt").write_text("201.273\n202.273\n203.273\n204.273\n")
    run = tmp_path / "run.yaml"
    run.write_text(yaml.safe_dump({
        "run": "s", "machine": "fir", "tile_list": str(tmp_path / "tiles.txt"),
        "tractor": {"bands": "u,r,z/z2"},
        "outputs": {"products_dir": str(tmp_path / "out")}}))
    c = shards.Campaign(run, streaming=True)
    assert c.left_out == ["203.273"]
    for shard, tile, bands in (("shard_000", "201.273", "u,r,z,z2"),
                               ("shard_001", "202.273", "u,r,z2"),
                               ("shard_002", "204.273", "u,r,z")):
        assert c.shards[shard] == [tile]
        cfg = yaml.safe_load(c.write_shard(shard).read_text())
        assert cfg["tractor"]["bands"] == bands
        assert cfg["tractor"]["band_dirs"] == [cfg["inputs"]["tiles"]]
    monkeypatch.setattr(shards.stage_cadc, "absent_from_archive", None)
    again = shards.Campaign(run, streaming=True)
    assert (again.shards, again.bands, again.left_out) == (c.shards, c.bands, c.left_out)


def test_psf_gate_reads_the_tile_config():
    """A shard's list of declined CCDs takes the thresholds its tiles took."""
    tile_ini = SCRIPTS.parent / "config" / "cfis" / "config_tile_PiViVi_fitted.ini"
    gate = allocation.psf_gate({
        "1000-0": {"ACCEPTED": 15, "CHI2": 1.1, "RSV_OK": True},
        "1000-1": {"ACCEPTED": 9, "CHI2": 1.1, "RSV_OK": True},
        "1000-2": {"ACCEPTED": 15, "CHI2": 1.1, "RSV_OK": False},
    }, tile_ini)
    assert gate["thresholds"] == {"STAR_THRESH": 10.0, "CHI2_THRESH": 2.0}
    assert gate["declined"] == {"1000-1": "not_enough_stars", "1000-2": "bad_reserve"}


@pytest.mark.parametrize("removed", [
    {"persist_exp": ["psf_model"]},
    {"hsc_z_fit": False},
    {"ccd_size": "0,2047,0,4611"},
    {"shards": {"attempts": 3}},
])
def test_stream_refuses_older_config_with_removed_keys(tmp_path, removed):
    """A run config carrying a key dropped from config.yaml stops clearly."""
    tiles = tmp_path / "tiles.txt"
    tiles.write_text("202.273\n")
    run = tmp_path / "old.yaml"
    run.write_text(yaml.safe_dump({
        "run": "old", "machine": "candide", "tile_list": str(tiles), **removed}))
    with pytest.raises(SystemExit, match="workflow/config.yaml does not have"):
        shards.Campaign(run, streaming=True)


@pytest.mark.parametrize("machine", ["nibi", "narval", "rorqual"])
def test_stream_refuses_removed_machine_without_base_dir(tmp_path, machine):
    """A run config naming a removed machine without its own base_dir stops clearly."""
    tiles = tmp_path / "tiles.txt"
    tiles.write_text("202.273\n")
    run = tmp_path / "old.yaml"
    run.write_text(yaml.safe_dump({
        "run": "old", "machine": machine, "tile_list": str(tiles)}))
    with pytest.raises(SystemExit, match=f"machine='{machine}'"):
        shards.Campaign(run, streaming=True)


def test_stream_survives_missing_exposure_on_done_and_keeps_stopped_fetch_files(
        stream, tmp_path):
    """Out-of-band completion with evicted exposures does not crash step(), and
    a transiently stopped fetch's partial files are kept for its immediate retry."""
    s = stream.start()
    (s.c.root / "shard_000").mkdir(parents=True, exist_ok=True)
    (s.c.root / "shard_000" / "exposures.txt").write_text("2000000\n")
    (s.c.root / "shard_000" / "COMPLETE.json").write_text("{}\n")
    s.step()
    assert "shard_000" in s.done

    # Transiently stopped fetch for shard_001 when disk is above images_gb - GB_PER_TILE
    # (15 GB > 22 - 8 = 14 GB) so bare make_room() would unlink p_stop, while
    # make_room("shard_001") keeps p_stop because used (5 GB) <= 22 - 16 = 6 GB.
    s.ahead = 2
    s.images_gb = 22
    s.running = {"shard_002"}
    s.ready = set()
    s.done = {"shard_000"}
    p_run = stream.images / "tiles" / "CFIS.204.180.r.fits"
    p_stop = stream.images / "tiles" / "CFIS.202.180.r.fits"
    p_run.touch(); os.truncate(p_run, int(5e9))
    p_stop.touch(); os.truncate(p_stop, int(10e9))
    s.fetching = {
        "shard_001": SimpleNamespace(poll=lambda: 1, returncode=1),
        "shard_003": SimpleNamespace(poll=lambda: None, returncode=None),
    }
    (s.c.root / "shard_003").mkdir(parents=True, exist_ok=True)
    (s.c.root / "shard_003" / "exposures.txt").write_text("2000001\n")
    stream.queue["shard_002"] = ("2", "RUNNING")
    kept = {}

    def record_fetch(shard):
        kept[shard] = p_stop.exists()
        s.fetching[shard] = SimpleNamespace(poll=lambda: None, returncode=None)

    s.fetch = record_fetch
    s.step()
    assert kept == {"shard_001": True}


def test_a_second_term_after_snakemake_has_ended_does_not_stop_publishing(tmp_path):
    """The handler marks the job partial and forgives that its child is gone."""
    prev = signal.getsignal(signal.SIGTERM), signal.getsignal(signal.SIGINT)
    status = {"partial": False}
    try:
        assert allocation.run_snakemake(
            tmp_path, os.environ, [sys.executable, "-c", "pass"], status) == 0
        os.kill(os.getpid(), signal.SIGTERM)
        assert status["partial"]
    finally:
        signal.signal(signal.SIGTERM, prev[0])
        signal.signal(signal.SIGINT, prev[1])
