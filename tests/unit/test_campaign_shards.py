"""Sharded campaigns: `sp submit`'s split and shard configs, and what
`sp run --in-allocation` publishes (workflow/scripts/shards.py, allocation.py).
"""

import importlib.util
import io
import json
import os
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


def test_a_job_runs_on_the_campaigns_machine(tmp_path, monkeypatch):
    """The job script names the machine of the run config, whatever the
    submitting shell's SP_PROFILE."""
    c = _campaign(tmp_path, monkeypatch, machine="candide", shards={"tiles": 1})
    monkeypatch.delenv("SP_PROFILE")
    script = c.job_script(["shard_000"])
    assert "export SP_PROFILE=candide " in script
    assert "unset SLURM_TMPDIR" in script


def test_submit_strips_stale_slurm_tmpdir(tmp_path, monkeypatch):
    """`sp submit` never hands the submitting shell's SLURM_TMPDIR to sbatch."""
    c = _campaign(tmp_path, monkeypatch, machine="fir", shards={"tiles": 1})
    assert "unset SLURM_TMPDIR" not in c.job_script(["shard_000"])
    monkeypatch.setenv("SLURM_TMPDIR", "/scratch/someone/stale")
    seen_env = {}

    def fake_sbatch(cmd, *, text=True, env=None, **kwargs):
        seen_env.update(env or {})
        return "12345\n"

    (c.root / "jobs").mkdir(parents=True, exist_ok=True)
    monkeypatch.setattr(shards.subprocess, "check_output", fake_sbatch)
    shards.submit(c, Namespace(dry_run=False), [], ["shard_000"], c.spec, "")
    assert seen_env and "SLURM_TMPDIR" not in seen_env


def test_job_scripts_name_disks_by_their_link(monkeypatch):
    """Candide resolves /<disk> to /automnt/<disk>, which other nodes may lack."""
    monkeypatch.setattr(Path, "resolve", lambda self: Path("/automnt") / self.relative_to("/"))
    assert shards.resolved("/n17data/run.yaml") == Path("/n17data/run.yaml")


@pytest.mark.parametrize("inputs", [
    {}, {"tiles": "/sims/$run/images/SP_tiles", "exposures": "/sims/$run/images/SP_exp"}])
def test_a_shard_reads_the_campaigns_inputs(tmp_path, monkeypatch, inputs):
    """Simulation inputs named by `$run`, in the machine's entry or the run
    config, are the branch's in every shard."""
    c = _campaign(tmp_path, monkeypatch, machine="candide", run="1z2z_grid_1",
                  input_type="image_sims", shards={"tiles": 1}, inputs=inputs,
                  tractor={"band_dirs": ["/sims/$run/images/bands"]})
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
        "retrieve": "vos", "outputs": {"products_dir": str(tmp_path / "out")},
        **config}))
    monkeypatch.setenv("SP_PROFILE", "fir")
    c = shards.Campaign(run)
    monkeypatch.setattr(c, "queued", dict)
    return c


@pytest.mark.parametrize("backend, asks", [
    ("jax", True), ("gpu", True), ("numba", False), ("cpu", False),
    ("auto", False), (None, False)])
def test_submit_asks_for_a_gpu_when_the_engine_needs_one(
        tmp_path, monkeypatch, capsys, backend, asks):
    """Either name of the GPU engine gets a GPU job; the default does not."""
    c = _campaign(tmp_path, monkeypatch, shards={"tiles": 1},
                  **({"ngmix_backend": backend} if backend else {}))
    shards.cmd_submit(c, Namespace(shards="", dry_run=True))
    jobs = capsys.readouterr().out.splitlines()
    assert len(jobs) == 2
    assert all(("--gpus-per-node" in job) is asks for job in jobs)


@pytest.mark.parametrize("backend, split, serves", [
    ("gpu", "", True), ("auto", "", False), ("auto", "finish", True),
    ("jax", "prep", False), ("numba", "finish", False)])
def test_side_by_side_shards_share_their_ngmix_servers(
        tmp_path, monkeypatch, backend, split, serves):
    c = _campaign(tmp_path, monkeypatch, ngmix_backend=backend)
    script = c.job_script(["shard_000", "shard_001"], split)
    assert (" serve -c " in script) is serves


def test_side_by_side_shards_start_servers_on_sockets_of_their_own(tmp_path):
    """Two campaigns in one job each start a JAX server on the job's GPU: a
    shared path would be unlinked by the second as it starts, and by the first
    to finish."""
    stub = tmp_path / "bin" / "apptainer"
    stub.parent.mkdir()
    stub.write_text('#!/bin/bash\n'
                    'for a in "$@"; do [[ $a == *.sock ]] && : > "$a"; done\n')
    stub.chmod(0o755)
    code = ("import sys; sys.path.insert(0, sys.argv[1]); import gpu_servers;"
            "print(gpu_servers.start_psf({'machine': 'fir'}, sys.argv[2])[1])")
    env = dict(os.environ, PATH=f"{stub.parent}:{os.environ['PATH']}",
               SLURM_JOB_ID="77", CUDA_VISIBLE_DEVICES="0,1",
               SP_SANDBOX=str(tmp_path))
    socks = []
    for shard in ("a", "b"):
        out = subprocess.run(
            [sys.executable, "-c", code, str(SCRIPTS), str(tmp_path / shard)],
            env=env, capture_output=True, text=True, check=True).stdout
        socks += out.strip().split(":")
    for s in socks:
        Path(s).unlink()
    assert len(set(socks)) == 4


BANDS = {"tractor_photometry": True, "tractor": {"bands": "u,r"}}


@pytest.mark.parametrize("config, starts", [
    ({}, False),
    ({"detect_kernel": "coadd_psf_map"}, False),
    ({"detect_kernel": "coadd_psf_map", "detect_backend": "auto"}, False),
    ({"psfex_reg_prior": "joint_stars"}, False),
    ({"psfex_reg_prior": "stack5"}, True),
    ({"psfex_reg_prior": "stack5", "psf_backend": "cpu"}, False),
    ({"psfex_reg_prior": "stack5", "psf_model": "fake"}, False),
    ({"star_split_passes": [{"name": "A"},
                            {"name": "B", "psfex_reg_prior": "stack5"}]}, True),
    (BANDS, True),
    ({**BANDS, "tractor": {"bands": "u,r", "backend": "cpu"}}, False),
])
def test_a_jax_server_starts_only_for_the_stages_that_call_it(config, starts):
    """Detection runs on the CPU unless told otherwise, and never through the
    server; the pixel PSF fit and Tractor go to it."""
    cfg = {"tractor_photometry": False, "psfex_reg_prior": "fp_global", **config}
    assert (allocation.psf_uses_server(cfg)
            or allocation.tractor_uses_server(cfg)) is starts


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
    monkeypatch.setattr(stage_cadc, "check_certificate", lambda cert: None)
    monkeypatch.setattr(stage_cadc, "absent_from_archive", lambda files, cert: [])
    inputs = {k: str(tmp_path / k) for k in ("tiles", "catalogues", "exposures")}
    stage_cadc.stage(["202.273", "204.272", "203.273"], inputs, "cert", streams=1, group=1)
    assert order.index("2040000p.fits.fz") < order.index("CFIS.202.273.r.fits")
    assert order.index("2020000p.fits.fz") < order.index("CFIS.203.273.r.fits")


@pytest.fixture
def gaia_service(monkeypatch):
    """Stand in for the Gaia archive: the (fields, padding) asked for; `down`
    holds the names of files it fails to give."""
    asked, down = [], set()

    def patch(builder):
        def build(centers, path, pad_deg, include_stars):
            assert include_stars
            if any(name in str(path) for name in down):
                raise RuntimeError("Gaia DR3 TAP query failed")
            asked.append((centers, pad_deg))
            Path(path).write_text(repr(centers))
        monkeypatch.setattr(builder, "build_catalogue", build)
        monkeypatch.setattr(builder, "pointing", lambda p: (Path(p).name, "pointing"))
        return Namespace(asked=asked, down=down)
    return patch


def test_stage_fetches_the_gaia_stars_of_tiles_and_exposures(
        tmp_path, monkeypatch, gaia_service):
    """They land beside the other inputs, a second pass fetches only what is
    missing, and a failing Gaia archive leaves the images staged."""
    stage_cadc = _load("stage_cadc")
    gaia = gaia_service(stage_cadc.build_gaia_binaries)

    def fake_fetch(url, dest, cert, ranges=1):
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(b"x")
        return 1

    monkeypatch.setattr(stage_cadc, "fetch", fake_fetch)
    monkeypatch.setattr(stage_cadc, "exposure_ids", lambda p: ["2040000"])
    monkeypatch.setattr(stage_cadc, "check_certificate", lambda cert: None)
    monkeypatch.setattr(stage_cadc, "absent_from_archive", lambda files, cert: [])
    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures", "gaia")}

    def stage():
        stage_cadc.stage(["202.273", "203.273"], inputs, "cert", streams=2,
                         include_catalogues=False, gaia=True, exposure_gaia=True)

    gaia.down.add("gaia-2040000")
    with pytest.raises(SystemExit, match="did not come: gaia-2040000.npz"):
        stage()
    assert (tmp_path / "exposures/2040000p.weight.fits.fz").is_file()
    assert sorted(p.name for p in (tmp_path / "gaia").iterdir()) == [
        "gaia-202.273.npz", "gaia-203.273.npz"]
    gaia.down.clear()
    gaia.asked.clear()
    for _ in range(2):
        stage()
    assert gaia.asked == [([("2040000p.fits.fz", "pointing")], 0.4)]
    assert stage_cadc.gaia_path("2040000", inputs).is_file()


@pytest.mark.parametrize("retrieve", ["vos", "symlink"])
def test_submit_fetches_the_gaia_stars_its_shards_lack(
        tmp_path, monkeypatch, gaia_service, retrieve):
    """The stars are on disk before the job that reads them is queued, for the
    shards it submits only, and for their exposures where the PSF fit needs
    them and the images are on disk; candide's machine entry names the
    directory."""
    monkeypatch.setenv("USER", "someone")
    monkeypatch.setenv("LOGNAME", "someone")
    candide = _campaign(tmp_path, monkeypatch, machine="candide")
    assert candide.cfg["inputs"]["gaia"] == "/n23data1/someone/unions-pipeline/inputs/gaia"

    gaia = tmp_path / "gaia"
    c = _campaign(tmp_path, monkeypatch, shards={"tiles": 1}, retrieve=retrieve,
                  psf_star_selection="star_selection_hsm_gaia",
                  inputs={"gaia": str(gaia)})
    c.cfg["inputs"].pop("catalogues")
    done = c.root / "shard_000" / "COMPLETE.json"
    done.parent.mkdir(parents=True)
    done.touch()
    names = ["gaia-203.273.npz"] + ["gaia-2040000.npz"] * (retrieve == "symlink")

    def sbatch(cmd, **kwargs):
        assert sorted(p.name for p in gaia.iterdir()) == names
        return "7\n"

    gaia_service(shards.stage_cadc.build_gaia_binaries)
    monkeypatch.setattr(shards.stage_cadc, "missing_inputs", lambda cfg: [])
    monkeypatch.setattr(shards.stage_cadc, "staged", lambda *a, **k: True)
    monkeypatch.setattr(shards.stage_cadc, "exposure_ids", lambda p: ["2040000"])
    monkeypatch.setattr(shards.subprocess, "check_output", sbatch)
    shards.cmd_submit(c, Namespace(shards="", dry_run=True))
    assert not gaia.exists()
    shards.cmd_submit(c, Namespace(shards="", dry_run=False))
    assert [j["shards"] for j in c.submitted()] == [["shard_001"]]


def test_tile_store_goes_where_the_run_config_then_the_machine_says(tmp_path):
    """An allocation run's tile stores go to the resolved tile_store_root, else
    with the work on the node; a split run's always stay with its work."""
    local = tmp_path / "sp-run"

    def root(machine, run, split=""):
        cfg = allocation.run_config.apply_defaults(
            {"run": "r1", "machine": "m", "machines": {"m": {"data": machine}}, **run})
        return allocation.tile_store_root(cfg, local, split)

    machine, run = {"tile_store_root": "/big/$run"}, {"tile_store_root": "/mine/$run"}
    assert root({}, {}) == local / "tile-store"
    assert root(machine, {}) == Path("/big/r1")
    assert root(machine, run) == Path("/mine/r1")
    assert root(machine, run, "prep") == local / "tile-store"


def test_a_pass_resets_only_its_own_stores_on_a_shared_root(tmp_path):
    """On a tile_store_root several campaigns share, a star-split pass clears the
    PSF stamps of its own stores and leaves the others'."""
    local, shared = tmp_path / "local", tmp_path / "shared"
    local.mkdir()
    own = shared / f"sp-{allocation.local_tag(local)}-202.273"
    other = shared / "sp-01234567-202.273"
    psf = Path("output/run_sp_tile_PiViVi/psfex_interp_runner")
    for store in (own, other):
        (store / psf).mkdir(parents=True)
    assert allocation.own_stores(shared, local) == [own]
    allocation._reset_local_for_psf_pass(local, shared)
    assert not (own / psf).exists() and (other / psf).exists()


def test_a_shard_with_a_disk_floor_may_requeue(tmp_path, monkeypatch, capsys):
    """Only a campaign that sets shards.min_free_gb is submitted requeueable."""
    for spec, asks in (({"tiles": 1}, False), ({"tiles": 1, "min_free_gb": 460}, True)):
        c = _campaign(tmp_path, monkeypatch, shards=spec)
        shards.cmd_submit(c, Namespace(shards="", dry_run=True))
        assert ("--requeue --open-mode=append" in capsys.readouterr().out) is asks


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
