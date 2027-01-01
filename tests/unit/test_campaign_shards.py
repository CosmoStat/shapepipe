"""`sp stream`: how it cuts a campaign into shards, their configs, jobs, claims and images;
and what `sp run` publishes (workflow/scripts/shards.py, claims.py, allocation.py)."""

import importlib.util
import io
import json
import os
import signal
import subprocess
import sys
import tarfile
from concurrent.futures import ThreadPoolExecutor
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


FIRST, SECOND, THIRD, FOURTH = "shard_01459", "shard_02466", "shard_02467", "shard_02468"


def test_a_shard_is_the_tiles_of_a_healpix_pixel():
    assert shards.cut(["364.255", "202.273", "362.256"]) == {
        SECOND: ["364.255", "362.256"], FIRST: ["202.273"]}


def test_shard_config_narrows_the_campaign(tmp_path, monkeypatch):
    c = _campaign(tmp_path, monkeypatch, shards={"cpus": 4})
    assert c.spec["accounts"] and c.spec["cpus"] == 4
    cfg = yaml.safe_load(c.write_shard(FIRST).read_text())
    assert cfg["run"] == f"patch_{FIRST}"
    assert cfg["outputs"]["products_dir"] == str(tmp_path / "out" / FIRST)
    assert Path(cfg["tile_list"]).read_text() == "202.273\n"


def test_each_kind_of_node_has_a_config_and_a_job(tmp_path, monkeypatch):
    """Its keys go over the campaign's; a kind without any is left out."""
    c = _campaign(tmp_path, monkeypatch, shards={"cpus": 24, "jobs": 3}, nodes={
        "cpu": {}, "old": None,
        "gpu": {"shards": {"cpus": 16}, "ngmix_backend": "jax", "apptainer_args": "--nv"}})
    c.write_jobs()
    jobs = {f.stem: shards.run_config.load(REPO_ROOT / "workflow" / "config.yaml", f)
            for f in (c.root / "jobs").glob("*.yaml")}
    assert {k: (j["shards"]["cpus"], j["shards"]["jobs"], j["ngmix_backend"])
            for k, j in jobs.items()} == {"cpu": (24, 3, "numba"), "gpu": (16, 3, "jax")}
    assert f"exec {shards.SP} take -c {c.root}/jobs/gpu.yaml" in (c.root / "jobs/gpu.sh").read_text()
    with pytest.raises(SystemExit, match="nodes.gpu.shards.cpu,"):
        _campaign(tmp_path, monkeypatch, nodes={"gpu": {"shards": {"cpu": 1}}})


def test_a_shards_config_keeps_what_the_campaign_says(tmp_path, monkeypatch):
    """A shorthand that only a kind of node or the inputs use, and a joint fit with z that
    is turned off."""
    monkeypatch.setattr(shards.stage_cadc, "check_certificate", lambda cert: None)
    c = _campaign(tmp_path, monkeypatch, hsc_z_dir="", plug="/x", sky="/y",
                  inputs={"exposures": "$sky/exp"}, photometry={"bands": "u,g,r,i,z"},
                  nodes={"gpu": {"pythonpath": "$plug/jax"}})
    c = shards.Campaign(c.run_cfg, streaming=True)
    assert c.kinds["gpu"]["pythonpath"] == "/x/jax"
    c.write_jobs()
    raw = shards.run_config.read(c.root / "jobs" / "gpu.yaml")
    cfg = shards.run_config.load(REPO_ROOT / "workflow" / "config.yaml",
                                 shards.write_shard(raw, FIRST, _made(c.root / FIRST).parent))
    assert cfg["hsc_z_dir"] == "" and cfg["pythonpath"] == "/x/jax"
    assert cfg["photometry"]["band_dirs"] == [str(c.images / "tiles")]


def _made(directory):
    directory.mkdir(parents=True, exist_ok=True)
    return directory


def test_a_kind_left_out_keeps_its_running_jobs_and_loses_those_that_wait(
        tmp_path, monkeypatch):
    _campaign(tmp_path, monkeypatch, nodes={"cpu": {}, "gpu": {}}).write_jobs()
    c = _campaign(tmp_path, monkeypatch, nodes={"cpu": {}, "gpu": None})
    calls = []
    monkeypatch.setattr(shards.subprocess, "run", lambda cmd, **_: calls.append(cmd) or
                        SimpleNamespace(stdout="1|RUNNING|a|sp-patch-gpu\n2|PENDING|a|sp-patch-gpu\n"
                                               "3|PENDING|a|sp-patch-cpu\n4|RUNNING|a|sp-patch-b-gpu\n"))
    monkeypatch.setattr(c, "queued", lambda: shards.Campaign.queued(c))
    c.write_jobs()
    assert c.queued().keys() == {"1", "2", "3"}
    c.cancel_left_out()
    assert calls[-1] == ["scancel", "2"]


@pytest.mark.parametrize("spec, asks", [({}, False), ({"min_free_gb": 460}, True)])
def test_a_job_is_submitted_without_the_shells_own_allocation(
        tmp_path, monkeypatch, spec, asks):
    """And may requeue where the campaign sets a floor for the node's free disk."""
    c = _campaign(tmp_path, monkeypatch, shards=spec)
    monkeypatch.setenv("SLURM_TMPDIR", "/scratch/someone/stale")
    calls = []
    monkeypatch.setattr(shards.subprocess, "check_output",
                        lambda cmd, env, **_: calls.append((cmd, env)) or "12\n")
    first, second = c.spec["accounts"][:2]
    assert shards.submit(c, "cpu", {"11": ("cpu", "RUNNING", first)}) == ("12", second)
    (cmd, env), = calls
    assert "SLURM_TMPDIR" not in env
    assert ("--requeue" in cmd) is asks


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
                  input_type="image_sims", inputs=inputs,
                  sky="/sims", photometry={"band_dirs": ["$sky/$run/images/bands"]})
    assert "/1z2z_grid_1/images/SP_tiles" in c.cfg["inputs"]["tiles"]
    for shard in c.shards:
        cfg = shards.run_config.load(
            REPO_ROOT / "workflow" / "config.yaml", c.write_shard(shard))
        assert cfg["run"] == f"1z2z_grid_1_{shard}"
        assert cfg["inputs"] == c.cfg["inputs"]
        assert cfg["photometry"]["band_dirs"] == ["/sims/1z2z_grid_1/images/bands"]


def _campaign(tmp_path, monkeypatch, **config):
    """A Fir campaign of two shards of one tile, with nothing queued."""
    tiles = tmp_path / "tiles.txt"
    tiles.write_text("202.273\n364.255\n")
    run = tmp_path / "patch.yaml"
    run.write_text(yaml.safe_dump({
        "run": "patch", "machine": "fir", "tile_list": str(tiles),
        "outputs": {"products_dir": str(tmp_path / "out")},
        "photometry": {"bands": None}, **config}))
    c = shards.Campaign(run)
    monkeypatch.setattr(c, "queued", dict)
    return c


def test_one_job_takes_a_shard_that_many_want(tmp_path):
    """And a job that Slurm starts again has the shards it had."""
    (tmp_path / "queue").mkdir()
    names = [f"shard_{i:05d}" for i in range(20)]
    for name in names:
        (tmp_path / "queue" / name).touch()
    with ThreadPoolExecutor(16) as pool:
        got = list(pool.map(lambda job: shards.take(tmp_path, job, 2), range(16)))
    assert sorted(s for of in got for s in of) == names
    assert max(map(len, got)) == 2
    assert sorted(f.stem for f in (tmp_path / "queue").glob("*.*")) == names
    for job, had in enumerate(got):
        assert sorted(shards.take(tmp_path, job, 2)) == sorted(had)


@pytest.mark.parametrize("walltime, fails, runs", [
    (100, None, [(FIRST, "0,1,2"), (SECOND, "3,4,5"), (THIRD, "0,1,2")]),
    (15, None, [(FIRST, "0,1,2"), (SECOND, "3,4,5")]),
    (100, FIRST, [(FIRST, "0,1,2"), (SECOND, "3,4,5")])])
def test_a_job_shares_its_node_between_shards_and_goes_on_while_it_can(
        tmp_path, monkeypatch, walltime, fails, runs):
    """The first takes 10 s and the second 30: the third follows the first, on its cores,
    unless the job has no time for it or the first failed."""
    c = _campaign(tmp_path, monkeypatch, shards={"each_job": 2}, inputs={"held": ["/held"]})
    c.write_jobs()
    for s in (FIRST, SECOND, THIRD):
        c.write_shard(s) if s in c.shards else (c.root / s).mkdir()
        (c.root / "queue" / s).touch()
    clock, ran = [0], []
    monkeypatch.setenv("SLURM_JOB_ID", "7")
    monkeypatch.setenv("SLURM_JOB_END_TIME", str(walltime))
    monkeypatch.setattr(shards.time, "time", lambda: clock[0])
    monkeypatch.setattr(shards.time, "sleep", lambda s: clock.__setitem__(0, clock[0] + s))
    monkeypatch.setattr(shards.allocation, "allocation_mem_mb", lambda: 1000)
    monkeypatch.setattr(shards.os, "sched_getaffinity", lambda pid: {0, 1, 2, 3, 4, 5})
    monkeypatch.setattr(shards.signal, "signal", lambda *a: None)

    class Run:
        def __init__(self, cmd, env):
            shard = Path(cmd[-1]).parent
            assert (env["SLURM_MEM_PER_NODE"], env["APPTAINER_BIND"]) == ("500", "/held")
            ran.append((shard.name, cmd[2]))
            self.shard, self.end = shard, clock[0] + (30 if shard.name == SECOND else 10)

        def poll(self):
            if clock[0] < self.end:
                return None
            self.returncode = int(self.shard.name == fails)
            if not self.returncode:
                (self.shard / "COMPLETE.json").touch()
            return self.returncode

    monkeypatch.setattr(shards.subprocess, "Popen", Run)
    assert shards.cmd_take(c.root / "jobs" / "cpu.yaml") == int(fails is not None)
    assert ran == runs
    ready, taken = c.handed()
    assert taken == {s: "7" for s, _ in runs} and ready == {THIRD} - taken.keys()


def test_two_shards_ending_together_take_one_next_shard_each(tmp_path, monkeypatch):
    """When both shares finish in the same poll, each takes one ready shard on its own cores."""
    c = _campaign(tmp_path, monkeypatch, shards={"each_job": 2}, inputs={"held": ["/held"]})
    c.write_jobs()
    for s in (FIRST, SECOND, THIRD, FOURTH):
        c.write_shard(s) if s in c.shards else (c.root / s).mkdir()
        (c.root / "queue" / s).touch()
    clock, ran = [0], []
    monkeypatch.setenv("SLURM_JOB_ID", "7")
    monkeypatch.setenv("SLURM_JOB_END_TIME", "100")
    monkeypatch.setattr(shards.time, "time", lambda: clock[0])
    monkeypatch.setattr(shards.time, "sleep", lambda s: clock.__setitem__(0, clock[0] + s))
    monkeypatch.setattr(shards.allocation, "allocation_mem_mb", lambda: 1000)
    monkeypatch.setattr(shards.os, "sched_getaffinity", lambda pid: {0, 1, 2, 3, 4, 5})
    monkeypatch.setattr(shards.signal, "signal", lambda *a: None)

    class Run:
        def __init__(self, cmd, env):
            shard = Path(cmd[-1]).parent
            ran.append((shard.name, cmd[2]))
            self.shard, self.end = shard, clock[0] + 10

        def poll(self):
            if clock[0] < self.end:
                return None
            self.returncode = 0
            (self.shard / "COMPLETE.json").touch()
            return 0

    monkeypatch.setattr(shards.subprocess, "Popen", Run)
    assert shards.cmd_take(c.root / "jobs" / "cpu.yaml") == 0
    assert ran == [(FIRST, "0,1,2"), (SECOND, "3,4,5"), (THIRD, "0,1,2"), (FOURTH, "3,4,5")]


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


def test_gpu_servers_share_campaign_jax_cache(tmp_path):
    """Shards of one campaign share <campaign>/.jax-gpu-cache across GPU servers."""
    seen = tmp_path / "args.txt"
    stub = tmp_path / "bin" / "apptainer"
    stub.parent.mkdir()
    stub.write_text(
        f'#!/bin/bash\nprintf "%s\\n" "$@" >> "{seen}"\n'
        'for a in "$@"; do [[ $a == *.sock ]] && : > "$a"; done\n'
    )
    stub.chmod(0o755)
    shard_logs = tmp_path / "campaign" / "shard_000" / "logs"
    code = (
        "import sys; sys.path.insert(0, sys.argv[1]); import gpu_servers, run_config;"
        "cfg = run_config.load(sys.argv[3], {'machine': 'fir', 'container': '/image'});"
        "print(gpu_servers.start(cfg, sys.argv[2])[1])"
    )
    env = dict(os.environ, PATH=f"{stub.parent}:{os.environ['PATH']}",
               SLURM_JOB_ID="78", CUDA_VISIBLE_DEVICES="0")
    out = subprocess.run(
        [sys.executable, "-c", code, str(SCRIPTS), str(shard_logs),
         str(REPO_ROOT / "workflow" / "config.yaml")],
        env=env, capture_output=True, text=True, check=True,
    ).stdout.strip()
    Path(out).unlink()
    expected = tmp_path / "campaign" / ".jax-gpu-cache"
    assert expected.is_dir()
    args = seen.read_text().splitlines()
    assert f"JAX_COMPILATION_CACHE_DIR={expected}" in args
    assert f"SP_JAX_CACHE_DIR={expected}" in args
    assert any("os.replace" in a for a in args)


@pytest.mark.parametrize("psf_model, bands, starts", [
    ("fake", None, False), ("fitted", None, True), ("fake", "u,r", True)])
def test_a_jax_server_starts_only_for_the_stages_that_call_it(psf_model, bands, starts):
    """The pixel PSF fit and Tractor go to the server."""
    cfg = {"psf_model": psf_model, "photometry": {"bands": bands}}
    assert allocation.uses_jax_server(cfg) is starts


def test_a_run_measures_the_first_bands_its_tiles_all_have(tmp_path):
    """`sp run` on a config that leaves the choice open, over images on disk."""
    cfg = {"photometry": {"bands": "r,z/z2", "band_dirs": [str(tmp_path)]},
           "inputs": {"tiles": str(tmp_path)}}
    tiles = ["202.273", "203.273"]
    for tile, bands in zip(tiles, (("r", "z", "z2"), ("r", "z2"))):
        for path in allocation.stage_cadc.tile_files(tile, cfg["inputs"], bands):
            path.touch()
    assert allocation.choose_bands(cfg, tiles[:1])["photometry"]["bands"] == "r,z,z2"
    assert allocation.choose_bands(cfg, tiles)["photometry"]["bands"] == "r,z2"
    with pytest.raises(SystemExit, match="in none of these bands"):
        allocation.choose_bands(cfg, ["204.273"])


def test_choose_bands_and_compress_images_handle_per_tile_bands(tmp_path, monkeypatch):
    """Mixed-band tile dicts keep per-tile bands without collapsing photometry.bands."""
    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures", "compressed")}
    cfg = {
        "container": "box",
        "photometry": {"bands": "u,g,r,i,z/z2", "band_dirs": [inputs["tiles"]]},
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
    assert "CFIS.203.273.r.fits" not in compressed_names
    assert "2113873p.fits.fz" in compressed_names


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
              "JPSF_NTR": 87, "JPSF_NGL": 24, "JPSF_2P": True,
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


def test_a_job_on_a_full_node_requeues_without_it(tmp_path, monkeypatch):
    """With too little free local disk the job requeues, then adds its node to
    the nodes it excludes; with enough it calls nothing."""
    calls = []
    monkeypatch.setenv("SLURM_TMPDIR", str(tmp_path))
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


A, B, C, D = (f"shard_{p:05d}" for p in (5482, 5525, 5529, 5541))
TILES = dict(zip((A, B, C, D), ("230.180", "220.180", "210.180", "200.180")))


@pytest.fixture
def stream(tmp_path, monkeypatch):
    """`sp stream` on four one-tile shards of 3 GB, each with one exposure of 1.5 GB
    that it shares with the next or the last, over a queue and an archive that are
    dictionaries. `held` tiles' images are elsewhere on disk."""
    exposure = dict(zip(TILES.values(), ("2000000", "2000000", "2000001", "2000001")))
    queue, fetched, submitted = {}, [], []
    stage = shards.stage_cadc
    monkeypatch.setattr(stage, "exposure_ids", lambda p: [exposure[p.name[5:12]]])
    monkeypatch.setattr(shards.Campaign, "queued", lambda self: dict(queue))
    (tmp_path / "tiles.txt").write_text("\n".join(TILES.values()))

    def submit(c, kind, queued):
        job = str(len(submitted) + 1)
        submitted.append(kind)
        queue[job] = (kind, "PENDING", "a")
        return job, "a"

    def fetch(self, shard):
        cfg = yaml.safe_load(self.c.write_shard(shard).read_text())
        (tile,) = self.c.shards[shard]
        (self.c.root / shard / "exposures.txt").write_text(exposure[tile])
        coadds = stage.tile_files(tile, cfg["inputs"], ("u",))
        for paths, size in ((coadds, 3), (stage.exp_paths(exposure[tile], cfg["inputs"]), 1.5)):
            for n, path in enumerate(paths):
                if not path.exists():
                    fetched.append(path.name)
                    path.touch()
                    os.truncate(path, 0 if n else int(size * 1e9))
        self.fetching[shard] = SimpleNamespace(poll=lambda: 0, returncode=0)

    monkeypatch.setattr(shards, "submit", submit)
    monkeypatch.setattr(shards.Stream, "fetch", fetch)

    def start(name="s", **config):
        run = tmp_path / f"{name}.yaml"
        run.write_text(yaml.safe_dump({
            "run": name, "machine": "candide", "tile_list": str(tmp_path / "tiles.txt"),
            "inputs": {k: str(tmp_path / "held" / k) for k in ("tiles", "exposures")},
            "outputs": {"products_dir": str(tmp_path / name / "out"),
                        "run_dir": str(tmp_path / name / "work")},
            "photometry": {"bands": None}, **config,
            "shards": {"jobs": 1, "ahead": 1, "images_gb": 13, **config.get("shards", {})}}))
        c = shards.Campaign(run, streaming=True)
        for d in (c.images / "tiles", c.images / "exposures"):
            d.mkdir(parents=True, exist_ok=True)
        c.write_jobs()
        return shards.Stream(c)

    def run(kind="cpu", name="s"):
        """Slurm starts the first waiting job of this kind. The shard it takes."""
        job = next(i for i, (k, state, _) in queue.items() if (k, state) == (kind, "PENDING"))
        queue[job] = (kind, "RUNNING", "a")
        return next(iter(shards.take(tmp_path / name / "out", job, 1)), None)

    def end(shard, complete=True, name="s"):
        root = tmp_path / name / "out"
        (job,) = (f.name.split(".")[1] for f in (root / "queue").glob(f"{shard}.*"))
        del queue[job]
        if complete:
            (root / shard / "COMPLETE.json").touch()

    return SimpleNamespace(start=start, run=run, end=end, queue=queue, fetched=fetched,
                           submitted=submitted, images=tmp_path / "s" / "work" / "images")


def _on_disk(images):
    return sorted(p.name for p in images.glob("*/*") if p.stat().st_size)


def test_stream_deletes_what_is_done_and_keeps_shared_exposures(stream):
    s = stream.start()
    assert list(s.c.shards) == [A, B, C, D]
    for _ in range(2):
        assert not s.step()
    assert stream.submitted == ["cpu"]
    assert stream.run() == A
    s.step()
    s.step()
    assert _on_disk(stream.images) == [
        "2000000p.fits.fz", "CFIS.220.180.u.fits", "CFIS.230.180.u.fits"]
    stream.end(A)
    s.step()
    assert "CFIS.230.180.u.fits" not in _on_disk(stream.images)
    assert stream.run() == B
    s.step()
    stream.end(B)
    for _ in range(3):
        s.step()
    # Room for the last shard is made of the exposure that no shard needs.
    assert stream.run() == C
    for _ in range(2):
        s.step()
    assert _on_disk(stream.images) == [
        "2000001p.fits.fz", "CFIS.200.180.u.fits", "CFIS.210.180.u.fits"]
    stream.end(C)
    s.step()
    assert stream.run() == D
    s.step()
    stream.end(D)
    assert s.step()
    assert len(stream.fetched) == len(set(stream.fetched))


def test_a_shard_goes_to_the_kind_of_node_that_comes_free(stream):
    """Jobs of both kinds wait for it. The job that finds none ends, and its kind waits
    again as soon as there is another."""
    s = stream.start(nodes={"cpu": {}, "gpu": {"shards": {"cpus": 16}}})
    for _ in range(2):
        s.step()
    assert stream.submitted == ["cpu", "gpu"]
    assert stream.run("gpu") == A
    assert stream.run("cpu") is None
    del stream.queue["1"]
    for _ in range(3):
        s.step()
    assert stream.submitted == ["cpu", "gpu", "cpu"]
    assert stream.run("cpu") == B


def test_a_shard_taken_during_a_pass_is_not_given_out_again(stream, monkeypatch):
    s = stream.start()
    for _ in range(2):
        s.step()
    queued = shards.Campaign.queued
    monkeypatch.setattr(shards.Campaign, "queued", lambda self: (
        s.c.handed()[0] and stream.run(), queued(self))[1])
    s.step()
    s.step()
    assert s.c.handed()[1] == {A: "1"} and A not in s.ready | s.fetching.keys()


def test_jobs_go_on_without_the_stream_and_it_goes_on_after_a_kill(stream):
    """Neither a job in the queue, nor a finished shard, nor an image on disk is
    repeated."""
    s = stream.start(shards={"jobs": 2, "ahead": 2, "images_gb": 100})
    for _ in range(3):
        s.step()
    fetched = list(stream.fetched)
    assert stream.submitted == ["cpu", "cpu"]
    assert (stream.run(), stream.run()) == (A, B)
    stream.end(A)
    s = stream.start(shards={"jobs": 2, "ahead": 1, "images_gb": 13})
    s.step()
    assert s.done == {A} and s.taken == {B: "2"}
    s.step()
    s = stream.start()
    # Nor are the images of a shard deleted for the room it needs itself.
    assert s.make_room(C)
    s.step()
    assert "CFIS.210.180.u.fits" in _on_disk(stream.images) and s.ready == {C}
    assert stream.fetched[:len(fetched)] == fetched
    assert len(stream.fetched) == len(set(stream.fetched))


def test_stream_sets_a_shard_aside_after_two_failures(stream, capsys):
    s = stream.start()
    for _ in range(2):
        s.step()
    for _ in range(2):
        assert stream.run() == A
        s.step()
        assert not s.set_aside()
        stream.end(A, complete=False)
        s.step()
    assert s.set_aside() == {A}
    assert stream.run() == B
    assert "job 2 ended without its catalogues, 2 of 2" in capsys.readouterr().out


@pytest.fixture
def vault(monkeypatch):
    """The nodes of a vault, {path: description}, as it answers `Claims`."""
    nodes = {}

    def curl(self, *args, body=None):
        path = args[-1].partition("/nodes/")[2].partition("?")[0]
        if "-X" not in args:
            listing = "".join(
                f'<v:node uri="vos://x/{p}"><v:properties><v:property uri="i#description">'
                f"{n}</v:property></v:properties></v:node>"
                for p, n in nodes.items() if p == path or p.rpartition("/")[0] == path)
            return 200, f'<l xmlns:v="http://www.ivoa.net/xml/VOSpace/v2.0">{listing}</l>'
        note = body.partition('#description">')[2].partition("<")[0]
        method = args[args.index("-X") + 1]
        if (method == "PUT") == (path in nodes):
            return (409 if method == "PUT" else 404), ""
        nodes[path] = note
        return (201 if method == "PUT" else 200), ""

    monkeypatch.setattr(shards.claims.Claims, "curl", curl)
    monkeypatch.setattr(shards.claims.Claims, "deliver", lambda self, name, products:
                        self.write(name, f"{self.me} done"))

    def start(self, verb, shard, run_cfg, *args):
        assert verb == "deliver"
        self.claims.deliver(args[-1], self.c.root / shard)
        return SimpleNamespace(poll=lambda: 0, returncode=0)

    monkeypatch.setattr(shards.Stream, "start", start)
    return nodes


def test_two_machines_share_the_shards_of_one_list(stream, vault):
    """Each is claimed and run once; the machine that is done waits for the other."""
    share = {"shards": {"claims": "cfis/c", "images_gb": 100}}
    one, two = stream.start("one", **share), stream.start("two", **share)
    names, finished = {"one": one, "two": two}, set()
    for _ in range(12):
        for name, s in names.items():
            if s.step():
                finished.add(name)
            for job, (_, state, _) in list(stream.queue.items()):
                # A job belongs to the stream that has something for it.
                if state == "PENDING" and s.c.handed()[0]:
                    assert stream.run(name=name)
            for shard in s.c.handed()[1]:
                stream.end(shard, name=name)
            s.claims_read = 0
    assert finished == {"one", "two"}
    assert one.done | two.done == {A, B, C, D} and not one.done & two.done
    assert one.done and two.done
    assert {k: v for k, v in vault.items() if "shard" in k} == {
        f"cfis/c/{x}": f"{s.claims.me} done" for name, s in names.items() for x in s.done}


def test_a_machine_begins_where_its_config_says_and_goes_round(stream, vault):
    """Without a word it begins with the first shard, as the test of the first tiles of a
    survey needs it."""
    share = {"claims": "cfis/c", "ahead": 2, "images_gb": 100}
    one = stream.start("one", shards=share)
    two = stream.start("two", shards={**share, "begin": 5541, "ahead": 1})
    one.step()
    two.step()
    assert list(one.fetching) == [A, B] and list(two.fetching) == [D]
    three = stream.start("three", shards={**share, "begin": 5541})
    three.step()
    assert list(three.fetching) == [C]


def test_a_shard_that_fails_on_one_machine_goes_to_the_other(stream, vault):
    """Each has one that fails there. Neither waits for the other forever."""
    share = {"shards": {"claims": "cfis/c", "images_gb": 100}}
    names = {n: stream.start(n, **share) for n in ("one", "two")}
    bad, finished = {}, set()
    for _ in range(40):
        for name, s in names.items():
            if s.step():
                finished.add(name)
            for _, state, _ in list(stream.queue.values()):
                if state == "PENDING" and s.c.handed()[0]:
                    stream.run(name=name)
            for shard, job in s.c.handed()[1].items():
                if job in stream.queue:
                    bad.setdefault(name, shard)
                    stream.end(shard, complete=bad[name] != shard, name=name)
            s.claims_read = 0
    assert finished == {"one", "two"}
    assert {n: s.set_aside() for n, s in names.items()} == {n: {b} for n, b in bad.items()}
    assert names["one"].done | names["two"].done == {A, B, C, D}


@pytest.mark.parametrize("jobs", [{}, {"1": ("cpu", "RUNNING", "a")}])
def test_a_machine_that_leaves_gives_back_its_shards_and_its_disk(
        stream, vault, monkeypatch, jobs):
    s = stream.start(shards={"claims": "cfis/c"})
    for _ in range(2):
        s.step()
    calls = []
    monkeypatch.setattr(shards.subprocess, "run", lambda cmd, **k: calls.append(cmd))
    monkeypatch.setattr(shards.Campaign, "queued", lambda self: jobs)
    shards.cmd_stream(s.c, SimpleNamespace(leave=True))
    assert calls == ([["scancel", "1"]] if jobs else [])
    assert vault[f"cfis/c/machine.{s.claims.me}"] == "left"
    assert s.c.handed() == (set(), {}) and not s.c.images_on_disk()


def test_a_file_that_the_vault_refuses_whole_goes_in_parts(tmp_path, monkeypatch):
    """The vault takes 5 GiB in one request; of a longer file it joins the parts of a
    transaction."""
    parts, requests = [], []

    class Vault:
        def __init__(self, host, **_):
            assert host == "minoc.org"

        def request(self, method, path, body, headers):
            requests.append((method, path, headers))
            if body:
                parts.append(b"".join(body))
                assert len(parts[-1]) == int(headers["Content-Length"])

        def getresponse(self):
            commits = requests[-1][2].get("x-put-txn-op") == "commit"
            return SimpleNamespace(status=201 if commits else 202, headers={
                "x-put-txn-id": "7", "x-put-segment-maxbytes": "5"})

    monkeypatch.setattr(shards.claims.http.client, "HTTPSConnection", Vault)
    monkeypatch.setattr(shards.claims.ssl, "create_default_context",
                        lambda: SimpleNamespace(load_cert_chain=lambda cert: None))
    file = tmp_path / "a.tar"
    file.write_bytes(b"twelve bytes")
    claims = shards.claims.Claims("cfis/c", "1", "cert")
    assert claims.put_in_parts(file, "https://minoc.org/files/token/a.tar") == 201
    assert parts == [b"twelv", b"e byt", b"es"]
    assert requests[0][2]["x-total-length"] == "12"
    assert all(h["x-put-txn-id"] == "7" for _, _, h in requests[1:])


def test_a_machine_that_came_back_keeps_its_shards(vault):
    one, two = (shards.claims.Claims("cfis/c", m, "cert") for m in "12")
    one.seen()
    assert one.take(A)
    one.leave()
    two.seen()
    one.seen()
    assert two.free(A) and not two.take(A)


def test_shards_of_a_machine_that_is_gone_are_taken_once(vault, monkeypatch):
    """After a day without a sign of it, or at once when it left. When it comes back it
    has them no more."""
    one, two, three = (shards.claims.Claims("cfis/c", m, "cert") for m in ("1", "2", "3"))
    one.seen()
    assert one.take(A) and one.take(B)
    two.seen()
    assert not two.free(A) and two.free(C)
    one.write(B, "1 done")
    long_ago = shards.claims.now() - shards.claims.AWAY * 1.1
    vault["cfis/c/machine.1"] = long_ago.isoformat(timespec="seconds")
    two.seen()
    three.seen()
    assert two.free(A) and three.free(A) and not two.free(B)
    assert two.take(A) and not three.take(A) and not three.free(A)
    one.seen()
    assert not one.mine(A) and one.mine(B) and one.last(A) == (2, "2", False)
    two.leave()
    one.seen()
    assert one.free(A) and one.take(A) and one.name(A) == f"{A}-3"


def test_a_claim_whose_answer_was_lost_is_still_ones_own(vault):
    one, two = (shards.claims.Claims("cfis/c", m, "cert") for m in "12")
    vault[f"cfis/c/{A}"] = "1"
    assert one.take(A) and not two.take(A)


def test_a_stream_cancels_the_job_of_a_shard_it_lost(stream, vault, monkeypatch):
    calls = []
    monkeypatch.setattr(shards.subprocess, "run", lambda cmd, **k: calls.append(cmd))
    s = stream.start(shards={"claims": "cfis/c"})
    for _ in range(2):
        s.step()
    shard = stream.run()
    vault[f"cfis/c/{shard}-2"] = "candide.other"
    s.claims_read = 0
    s.step()
    assert calls == [["scancel", "1"]]
    stream.end(shard, complete=False)
    s.step()
    s.step()
    assert shard not in s.ready | s.taken.keys() | s.c.handed()[0]


def test_a_stream_that_starts_again_knows_whose_a_shard_is(stream, vault):
    """A ready shard that another machine took meanwhile gets no job, and one whose job
    failed meanwhile keeps its images and its place."""
    share = {"shards": {"claims": "cfis/c", "ahead": 2}}
    s = stream.start(**share)
    for _ in range(3):
        s.step()
    failed = stream.run()
    s.step()
    (lost,) = s.ready
    stream.end(failed, complete=False)
    vault[f"cfis/c/{lost}-2"] = "candide.other"
    again = stream.start(**share)
    again.look()
    assert again.ready == again.c.handed()[0] == {failed}


def test_a_machine_leaves_a_campaign_that_it_does_not_share(stream):
    s = stream.start()
    s.step()
    shards.cmd_stream(s.c, SimpleNamespace(leave=True))
    assert not s.c.images_on_disk()


def test_a_stream_reads_its_own_images_and_those_it_links(tmp_path, stream):
    (tmp_path / "held" / "tiles").mkdir(parents=True)
    cfg = yaml.safe_load(stream.start().c.write_shard(C).read_text())
    assert cfg["inputs"]["tiles"] == str(stream.images / "tiles")
    assert cfg["inputs"]["held"] == [str(tmp_path / "held" / "tiles")]


def test_a_job_compresses_what_was_fetched_and_not_what_is_linked(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(allocation.subprocess, "Popen", lambda cmd, **k: calls.append(cmd))
    monkeypatch.setattr(allocation.stage_cadc, "exposure_ids", lambda p: ["2113873"])
    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures", "compressed")}
    cfg = {
        "container": "box",
        "photometry": {"bands": "u,r", "band_dirs": [inputs["tiles"]]},
        "inputs": inputs,
    }
    image, weight = allocation.stage_cadc.tile_files("254.289", inputs, ("u",))
    image.parent.mkdir()
    image.symlink_to(tmp_path / "compressed" / image.name)
    allocation.compress_images(cfg, ["254.289"], {}, tmp_path / "logs" / "log")
    (cmd,) = calls
    exposures = [str(p) for p in allocation.stage_cadc.exp_paths("2113873", inputs)]
    assert cmd[-5:] == [inputs["compressed"], str(weight), *exposures]
    del inputs["compressed"]
    assert allocation.compress_images(cfg, ["254.289"], {}, tmp_path / "log") is None


def test_the_fetch_of_a_shard_names_the_bands_of_each_tile(tmp_path, monkeypatch, capsys):
    """Those the archive has, or of them those that the campaign's list names. A tile
    without r is left out."""
    def absent(files, cert):
        return [p for p in files if p.name in (
            "WISHES.202.273.z.fits", "WISHES.203.273.z.fits",
            "PSS.DR4gold.203.273.z.fits", "CFIS.204.273.r.fits")]
    stage, asked = shards.stage_cadc, {}
    monkeypatch.setattr(stage, "check_certificate", lambda cert: None)
    monkeypatch.setattr(stage, "absent_from_archive", absent)
    monkeypatch.setattr(stage, "stage", lambda bands, inputs, **k: asked.update(bands))
    c = _campaign(tmp_path, monkeypatch, photometry={"bands": "u,r,z/z2"})
    (tmp_path / "tiles.txt").write_text("201.273 r,z2\n202.273\n203.273\n204.273\n")
    c = shards.Campaign(c.run_cfg)
    (shard,) = c.shards
    one = shards.Campaign(c.write_shard(shard))
    shards.cmd_stage(one, SimpleNamespace(one_shard=True, connections=1))
    assert shards.tile_universe.read_tile_bands(c.root / shard / "tiles.txt") == {
        "201.273": "r,z2", "202.273": "u,r,z2", "203.273": "u,r"}
    assert asked == {"201.273": ["r", "z2"], "202.273": ["u", "r", "z2"], "203.273": ["u", "r"]}
    assert "no r image of: 204.273" in capsys.readouterr().out


@pytest.mark.parametrize("line, lost", [("201.273 u,r", "CFIS.201.273.u.fits"),
                                        ("201.273 u,r", "CFIS.201.273.r.fits")])
def test_a_band_that_the_list_names_is_not_left_out(tmp_path, monkeypatch, capsys, line, lost):
    """The shard is refused, and its tile list stays as it was."""
    stage = shards.stage_cadc
    monkeypatch.setattr(stage, "check_certificate", lambda cert: None)
    monkeypatch.setattr(stage, "absent_from_archive",
                        lambda files, cert: [p for p in files if p.name == lost])
    monkeypatch.setattr(stage, "stage", lambda *a, **k: pytest.fail("it fetches"))
    c = _campaign(tmp_path, monkeypatch, photometry={"bands": "u,r,z/z2"})
    (tmp_path / "tiles.txt").write_text(f"{line}\n202.273 r\n")
    c = shards.Campaign(c.run_cfg)
    shard = next(s for s, tiles in c.shards.items() if "201.273" in tiles)
    one = shards.Campaign(c.write_shard(shard))
    with pytest.raises(SystemExit) as stop:
        shards.cmd_stage(one, SimpleNamespace(one_shard=True, connections=1))
    assert stop.value.code == stage.REFUSED
    assert shards.tile_universe.read_tile_bands(c.root / shard / "tiles.txt")["201.273"] == "u,r"
    assert "201.273 u,r" in capsys.readouterr().out


def test_stage_names_the_tiles_that_lack_a_band(tmp_path, monkeypatch):
    """Before it fetches; those whose line names their bands are as the list says."""
    c = _campaign(tmp_path, monkeypatch, photometry={"bands": "u,r,z/z2"})
    (tmp_path / "tiles.txt").write_text("201.273 r\n202.273\n203.273\n")
    c = shards.Campaign(c.run_cfg)
    monkeypatch.setattr(shards, "fetch_shared", lambda c: None)
    monkeypatch.setattr(shards.stage_cadc, "bands_of", lambda tiles, cfg: {
        "201.273": "r", "202.273": "u,r,z2", "203.273": "r,z2"})
    with pytest.raises(SystemExit, match=r"tile list:\n  203.273 r,z2$"):
        shards.cmd_stage(c, SimpleNamespace(one_shard=False, connections=1))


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


def test_stream_survives_missing_exposure_on_done_and_keeps_stopped_fetch_files(stream):
    """A shard that is complete though its exposure is gone does not stop step(), and
    the files of a fetch that stopped are kept for its next try."""
    s = stream.start()
    root = s.c.root
    for shard, exposure in ((A, "2000000"), (D, "2000001")):
        (root / shard).mkdir()
        (root / shard / "exposures.txt").write_text(exposure + "\n")
    (root / A / "COMPLETE.json").write_text("{}\n")
    s.step()
    assert A in s.done

    # 15 GB on disk: over the 22 - 8 = 14 that one fetch on its way leaves, but 5 without
    # the stopped shard's own, under the 6 that two leave.
    s.ahead, s.images_gb = 2, 22
    for f in (root / "queue").iterdir():
        f.unlink()
    (root / "queue" / f"{C}.2").touch()
    stream.queue["2"] = ("cpu", "RUNNING", "a")
    running, stopped = (stream.images / "tiles" / f"CFIS.{TILES[t]}.u.fits" for t in (C, B))
    for path, gb in ((running, 5), (stopped, 10)):
        path.touch()
        os.truncate(path, int(gb * 1e9))
    s.fetching = {B: SimpleNamespace(poll=lambda: 1, returncode=1),
                  D: SimpleNamespace(poll=lambda: None, returncode=None)}
    kept = {}
    s.fetch = lambda shard: kept.update({shard: stopped.exists()})
    s.step()
    assert kept == {B: True}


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


def test_two_phase_watermark_holds_tile_jobs_until_enough_shards_are_prepared(stream):
    """A GPU `tile` kind waits until `min_ready` prepared shards sit in `queue_ready/`,
    then relaxes to 1 once no unprepped shards remain so the tail finishes cleanly."""
    s = stream.start(
        shards={"ahead": 4, "images_gb": 100},
        nodes={
            "cpu": {"shards": {"phase": "prep", "jobs": 2, "max_ready": 3}},
            "gpu": {"shards": {"phase": "tile", "jobs": 2, "min_ready": 2, "each_job": 2}},
        },
    )
    # Fetch and make 2 shards ready in queue/.
    for _ in range(3):
        s.step()
    assert "gpu" not in stream.submitted
    assert "cpu" in stream.submitted

    # Prep first shard into queue_ready/: still below min_ready=2 -> no GPU job submitted.
    root = s.c.root
    s1 = stream.run("cpu")
    (root / "queue_ready").mkdir(exist_ok=True)
    (root / "queue_ready" / s1).touch()
    for f in (root / "queue").glob(f"{s1}.*"):
        f.unlink()
    s.step()
    assert "gpu" not in stream.submitted

    # Prep second shard into queue_ready/: hits min_ready=2 -> 1 GPU job submitted.
    s2 = stream.run("cpu")
    (root / "queue_ready" / s2).touch()
    for f in (root / "queue").glob(f"{s2}.*"):
        f.unlink()
    s.step()
    assert stream.submitted.count("gpu") == 1


def test_two_phase_tail_relaxes_watermark_to_one(stream):
    """When only 1 prepared shard remains and nothing unprepped is left, min_ready=3
    relaxes to 1 so the final shard runs."""
    s = stream.start(
        shards={"ahead": 4, "images_gb": 100},
        nodes={
            "cpu": {"shards": {"phase": "prep", "jobs": 1}},
            "gpu": {"shards": {"phase": "tile", "jobs": 1, "min_ready": 3}},
        },
    )
    root = s.c.root
    for done_s in (A, B, C):
        (root / done_s).mkdir(exist_ok=True)
        (root / done_s / "COMPLETE.json").write_text("{}\n")
    (root / "queue_ready").mkdir(exist_ok=True)
    (root / "queue_ready" / D).touch()
    s.step()
    assert stream.submitted == ["gpu"]


def test_cmd_take_auto_preps_until_max_ready_then_runs_full_and_drains(
        tmp_path, monkeypatch):
    """An opportunistic `auto` CPU job preps shards into `queue_ready/` until
    `max_ready` is reached, then runs full `all` shards, then finishes prepared shards."""
    c = _campaign(
        tmp_path, monkeypatch,
        shards={"phase": "auto", "max_ready": 1, "each_job": 1},
    )
    c.write_jobs()
    for s in (FIRST, SECOND, THIRD):
        c.write_shard(s) if s in c.shards else (c.root / s).mkdir()
        (c.root / "queue" / s).touch()
    clock, seen = [0], []
    monkeypatch.setenv("SLURM_JOB_ID", "9")
    monkeypatch.setenv("SLURM_JOB_END_TIME", "200")
    monkeypatch.delenv("SLURM_TMPDIR", raising=False)
    monkeypatch.setattr(shards.time, "time", lambda: clock[0])
    monkeypatch.setattr(shards.time, "sleep", lambda sec: clock.__setitem__(0, clock[0] + sec))
    monkeypatch.setattr(shards.allocation, "allocation_mem_mb", lambda: 1000)
    monkeypatch.setattr(shards.os, "sched_getaffinity", lambda pid: {0, 1})
    monkeypatch.setattr(shards.signal, "signal", lambda *a: None)
    monkeypatch.setattr(shards.gpu_servers, "gpus", lambda: [])

    class Run:
        def __init__(self, cmd, env):
            phase = cmd[cmd.index("--phase") + 1] if "--phase" in cmd else "all"
            shard = Path(cmd[-1]).parent
            seen.append((shard.name, phase))
            self.shard, self.phase, self.end = shard, phase, clock[0] + 10

        def poll(self):
            if clock[0] < self.end:
                return None
            self.returncode = 0
            if self.phase != "prep":
                (self.shard / "COMPLETE.json").touch()
            return 0

    monkeypatch.setattr(shards.subprocess, "Popen", Run)
    assert shards.cmd_take(c.root / "jobs" / "cpu.yaml") == 0
    # FIRST is prepped (queue_ready: 0->1 == max_ready), SECOND and THIRD run full `all`,
    # then queue/ is empty so FIRST is drained as `tile`.
    assert seen == [(FIRST, "prep"), (SECOND, "all"), (THIRD, "all"), (FIRST, "tile")]


def test_prep_store_saves_restores_and_prunes_exposures(tmp_path):
    """Prepared exposures archive once, restore both metadata-only and full,
    enforce causal manifest mtimes, and prune once inactive."""
    prep_store = _load("prep_store")
    store = tmp_path / "store"
    src = tmp_path / "prep_local"
    exp = "2104569"
    sh = exp[:2]
    for rel in (
        f"work/exp/{sh}/{exp}/manifests/exp_split.json",
        f"work/exp/{sh}/{exp}/manifests/exp_psf.json",
        f"work/exp/{sh}/{exp}/logs/exp_psf.json",
        f"work/exp/{sh}/{exp}/output/run_sp_exp_Sp/split_exp_runner/output/headers-{exp}.npy",
        f"work/exp/{sh}/{exp}/output/run_sp_exp_Wm/weightmask_runner/output/weight-{exp}-0.fits",
        f"products/exp/{sh}/{exp}/psf/{exp}.tar",
        f"products/exp/{sh}/{exp}/manifests/exp_persist.json",
        f"products/exp/{sh}/{exp}/manifests/exp_maps.json",
        f"products/exp/{sh}/{exp}/maps/maps-{exp}.hsp",
    ):
        p = src / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(rel)
    (src / "products/index").mkdir(parents=True, exist_ok=True)
    (src / "products/index/run_index.sqlite").write_text("db")
    (src / "products/full_starcat_r.hdf5").write_text("stars")

    assert prep_store.save_exposures(store, src, [exp], max_workers=1) == 1
    assert prep_store.save_exposures(store, src, [exp], max_workers=1) == 0
    prep_store.save_shard_meta(store, src, FIRST)

    # Metadata-only restore skips heavy pixel outputs while keeping manifests + products/exp.
    meta_only = tmp_path / "meta_only"
    meta_only.mkdir()
    assert prep_store.restore_exposures(store, meta_only, [exp], full=False, max_workers=1) == [exp]
    assert (meta_only / f"work/exp/{sh}/{exp}/manifests/exp_psf.json").is_file()
    assert (meta_only / f"products/exp/{sh}/{exp}/psf/{exp}.tar").is_file()
    assert not (meta_only / f"work/exp/{sh}/{exp}/output/run_sp_exp_Wm/weightmask_runner/output/weight-{exp}-0.fits").exists()

    # Full restore recovers every pixel file and preserves causal manifest mtimes.
    full = tmp_path / "tile_local"
    full.mkdir()
    assert prep_store.restore_shard_meta(store, full, FIRST)
    assert prep_store.restore_exposures(store, full, [exp], full=True, max_workers=1) == [exp]
    assert (full / f"work/exp/{sh}/{exp}/output/run_sp_exp_Wm/weightmask_runner/output/weight-{exp}-0.fits").is_file()
    assert (full / f"work/exp/{sh}/{exp}/manifests/exp_split.json").stat().st_mtime <= (
        full / f"work/exp/{sh}/{exp}/manifests/exp_psf.json"
    ).stat().st_mtime

    # Orphaned .part.* archives/dirs from killed prep jobs are pruned when inactive,
    # while active .part.* files are left untouched.
    active_part = store / "exp" / sh / f".part.{exp}.9999.tar.zst"
    orphan_part = store / "exp" / sh / ".part.9999999.9999.tar.zst"
    orphan_shard_part = store / "shards" / ".part.shard_99999.9999"
    active_part.write_text("in-flight")
    orphan_part.write_text("orphan")
    orphan_shard_part.mkdir(parents=True)
    prep_store.prune_unused(store, needed_exps={exp}, active_shards={FIRST})
    assert active_part.exists()
    assert not orphan_part.exists()
    assert not orphan_shard_part.exists()

    prep_store.prune_unused(store, needed_exps=set(), active_shards=set())
    assert prep_store.find_exp_archive(store, exp) is None
    assert not active_part.exists()
    assert not (store / "shards" / FIRST).exists()


def test_two_phase_tail_relaxes_with_other_machine_claims(stream):
    """When the only remaining unprepped shard is claimed by another machine,
    min_ready relaxes to 1 so our last prepared shard does not deadlock."""
    class OtherClaims:
        def __init__(self, mine_set, other_set, done_set):
            self._mine, self._other, self._done = mine_set, other_set, done_set

        def seen(self):
            pass

        def mine(self, s):
            return s in self._mine

        def free(self, s):
            return s not in self._mine and s not in self._other and s not in self._done

        def done(self, s):
            return s in self._done

        def give_up(self, s):
            pass

    s = stream.start(
        shards={"ahead": 4, "images_gb": 100},
        nodes={
            "cpu": {"shards": {"phase": "prep", "jobs": 1}},
            "gpu": {"shards": {"phase": "tile", "jobs": 1, "min_ready": 2}},
        },
    )
    root = s.c.root
    for done_s in (A, B):
        (root / done_s).mkdir(exist_ok=True)
        (root / done_s / "COMPLETE.json").write_text("{}\n")
    (root / "queue_ready").mkdir(exist_ok=True)
    (root / "queue_ready" / C).touch()
    # C is ours (prepared); D is claimed by another machine (neither mine nor free).
    s.claims = OtherClaims(mine_set={C}, other_set={D}, done_set={A, B})
    s.claims_read = shards.time.time()
    s.step()
    assert stream.submitted == ["gpu"]


def test_cmd_take_auto_preserves_gpu_buffer_when_tile_kind_exists(tmp_path, monkeypatch):
    """When a `tile` (GPU) kind exists, CPU `auto` jobs leave `queue_ready/`
    alone up to `max_ready` and drain only overflow above `max_ready`."""
    c = _campaign(
        tmp_path, monkeypatch,
        nodes={
            "cpu": {"shards": {"phase": "auto", "max_ready": 2, "each_job": 1}},
            "gpu": {"shards": {"phase": "tile", "min_ready": 2, "each_job": 1}},
        },
    )
    c.write_jobs()
    for s in (FIRST, SECOND, THIRD):
        c.write_shard(s) if s in c.shards else (c.root / s).mkdir()
    # 2 prepared shards (<= max_ready=2) and empty queue/: CPU auto takes nothing.
    (c.root / "queue_ready" / FIRST).touch()
    (c.root / "queue_ready" / SECOND).touch()
    monkeypatch.setenv("SLURM_JOB_ID", "11")
    monkeypatch.setenv("SLURM_JOB_END_TIME", "200")
    monkeypatch.delenv("SLURM_TMPDIR", raising=False)
    monkeypatch.setattr(shards.allocation, "allocation_mem_mb", lambda: 1000)
    monkeypatch.setattr(shards.os, "sched_getaffinity", lambda pid: {0, 1})
    monkeypatch.setattr(shards.signal, "signal", lambda *a: None)
    monkeypatch.setattr(shards.gpu_servers, "gpus", lambda: [])

    seen = []

    class Run:
        def __init__(self, cmd, env):
            phase = cmd[cmd.index("--phase") + 1] if "--phase" in cmd else "all"
            shard = Path(cmd[-1]).parent
            seen.append((shard.name, phase))
            self.shard = shard

        def poll(self):
            self.returncode = 0
            (self.shard / "COMPLETE.json").touch()
            return 0

    monkeypatch.setattr(shards.subprocess, "Popen", Run)
    assert shards.cmd_take(c.root / "jobs" / "cpu.yaml") == 0
    assert seen == []

    # Add a 3rd prepared shard (> max_ready=2): CPU auto drains exactly 1 shard
    # and leaves 2 prepared shards for the GPU.
    (c.root / "queue_ready" / THIRD).touch()
    assert shards.cmd_take(c.root / "jobs" / "cpu.yaml") == 0
    assert len(seen) == 1 and seen[0][1] == "tile"
    assert shards._count_unclaimed(c.root, "queue_ready") == 2


def test_look_refreshes_queue_ready_before_failing_prep(stream, monkeypatch):
    """If the first directory listing missed a finished prep job's queue_ready/
    entry due to shared-filesystem caching, look() refreshes queue dirs via
    `.look` and does not falsely count the shard as failed."""
    s = stream.start(
        shards={"ahead": 4, "images_gb": 100},
        nodes={
            "cpu": {"shards": {"phase": "prep", "jobs": 1}},
            "gpu": {"shards": {"phase": "tile", "jobs": 1, "min_ready": 1}},
        },
    )
    root = s.c.root
    (root / A).mkdir(exist_ok=True)
    (root / "queue" / f"{A}.999").touch()
    (root / "queue_ready").mkdir(exist_ok=True)

    calls = {"ready": 0}
    orig_handed_ready = s.c.handed_ready

    def stale_then_fresh():
        calls["ready"] += 1
        if calls["ready"] == 1:
            return set(), {}  # stale NFS cache before `.look` touch
        (root / "queue_ready" / A).touch()
        return orig_handed_ready()

    monkeypatch.setattr(s.c, "handed_ready", stale_then_fresh)
    s.look()
    assert s.failed[A] == 0
    assert A in s.prep_ready
    assert not (root / "queue" / f"{A}.999").exists()
