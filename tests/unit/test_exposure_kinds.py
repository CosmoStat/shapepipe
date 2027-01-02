"""Tests for unified ExposureKind streaming (`workflow/scripts/exposure_kinds.py`
and its integration into `shards.py`, `run_config.py`, and `stage_cadc.py`)."""

import asyncio
import base64
import hashlib
import http.server
import importlib.util
import json
import os
import sys
import threading
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = REPO_ROOT / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS))


def _load(name):
    spec = importlib.util.spec_from_file_location(f"_{name}", SCRIPTS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


shards = _load("shards")
exposure_kinds = shards.exposure_kinds
run_config = shards.run_config
stage_cadc = shards.stage_cadc


@pytest.fixture
def mock_vault(monkeypatch):
    """Local HTTP server mimicking CADC vault byte ranges, MD5 digests, 404s, and listings."""
    files, errors = {}, {}

    class Handler(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            if self.path.startswith("/nodes/"):
                folder = self.path.removeprefix("/nodes/").removesuffix("?detail=min")
                root = "vos://cadc.nrc.ca~vault/cfis"
                names = [p for p in files if p.rsplit("/", 1)[0] == f"/{folder}"]
                self.send_response(200)
                self.end_headers()
                body = "\n".join([
                    f'<vos:node xmlns:vos="v" uri="{root}/{folder}">',
                    *(f'<vos:node uri="{root}{p}" xsi:type="vos:DataNode">' for p in names),
                ])
                self.wfile.write(body.encode())
                return
            data = files.get(self.path)
            if data is None or self.path in errors:
                self.send_error(errors.get(self.path, 404))
                return
            a, b = self.headers["Range"].removeprefix("bytes=").split("-")
            chunk = data[int(a):int(b) + 1]
            md5 = base64.b64encode(hashlib.md5(data).digest()).decode()
            self.send_response(206)
            self.send_header("digest", f"md5={md5}")
            self.send_header("Content-Range", f"bytes {a}-{int(a) + len(chunk) - 1}/{len(data)}")
            self.send_header("Content-Length", str(len(chunk)))
            self.end_headers()
            self.wfile.write(chunk)

        def log_message(self, *args):
            pass

    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{server.server_port}"
    monkeypatch.setattr(stage_cadc, "VAULT", base)
    monkeypatch.setattr(stage_cadc, "LISTINGS", f"{base}/nodes")
    monkeypatch.setattr(stage_cadc, "check_certificate", lambda cert: None)
    monkeypatch.setattr(stage_cadc, "PIECE", 4096)
    monkeypatch.setattr(stage_cadc, "BLOCK", 1024)
    monkeypatch.setattr(stage_cadc.time, "sleep", lambda s: None)
    async def _fast_sleep(_):
        await asyncio.sleep(0)
    monkeypatch.setattr(stage_cadc.asyncio, "sleep", _fast_sleep)
    monkeypatch.setattr(exposure_kinds.asyncio, "sleep", _fast_sleep)
    stage_cadc.archive_names.cache_clear()
    yield SimpleNamespace(files=files, errors=errors)
    server.shutdown()
    server.server_close()


def _visit_cfg(tmp_path, visits=("261150", "261152", "261154"), band="g", **over):
    vlist = tmp_path / "visits.txt"
    vlist.write_text("\n".join(visits) + "\n")
    gaia = tmp_path / "gaia_dr4_unions.h5"
    gaia.write_bytes(b"gaia")
    cfg_path = tmp_path / "subaru.yaml"
    doc = {
        "run": "subaru_test",
        "machine": "trillium",
        "gaia_binary_cat": str(gaia),
        "stream": {"kind": "subaru_visit", "band": band, "visit_list": str(vlist),
                   **over.pop("stream", {})},
        "outputs": {"run_dir": str(tmp_path / "work"), "products_dir": str(tmp_path / "out")},
        "shards": {"jobs": 1, "ahead": 3, "images_gb": 50, "each_job": 2,
                   "min_ready": 1, **over.pop("shards", {})},
        **over,
    }
    cfg_path.write_text(yaml.safe_dump(doc, sort_keys=False))
    return cfg_path


def test_subaru_visit_config_requires_no_tile_list(tmp_path):
    cfg_path = _visit_cfg(tmp_path)
    cfg = run_config.load(REPO_ROOT / "workflow" / "config.yaml", cfg_path)
    assert run_config.unresolved(cfg) == []
    kind = exposure_kinds.get(cfg)
    assert kind.name == "subaru_visit"
    assert kind.hold_raw_for_tiles is False
    assert kind.shared_files(cfg) == []
    assert kind.missing_by_hand(cfg) == []
    units = kind.units(cfg)
    assert list(units) == ["visit_0261150", "visit_0261152", "visit_0261154"]
    assert units["visit_0261150"] == {
        "visit": 261150, "band": "g", "folder": "whigs/indiv_images",
    }


def test_discover_subaru_visits_picks_folder_with_most_science_chips(mock_vault, monkeypatch):
    # Put visit 300462 in both NEP (2 chips) and Others (3 chips), plus guide chip 104 ignored.
    for c in (0, 1):
        mock_vault.files[f"/wishes_1/SEF/NEP/CORR-0300462-{c:03d}.fits"] = b"x"
    for c in (0, 1, 2, 104):
        mock_vault.files[f"/wishes_1/SEF/Others/CORR-0300462-{c:03d}.fits"] = b"x"
    mock_vault.files["/wishes_1/SEF_202309/CORR-0310000-050.fits"] = b"y"
    rows = exposure_kinds.discover_subaru_visits(
        "z", folders=("wishes_1/SEF/NEP", "wishes_1/SEF/Others", "wishes_1/SEF_202309"),
    )
    assert rows == [
        (300462, "wishes_1/SEF/Others", 3),
        (310000, "wishes_1/SEF_202309", 1),
    ]


def test_list_visits_and_units_filter_to_unions_footprint(tmp_path, mock_vault, capsys):
    """UNIONS footprint allowlists (.txt or coadd chipmap .npz) drop non-UNIONS archive visits."""
    import numpy as np

    for v in (1000, 300462, 310000):
        mock_vault.files[f"/wishes_1/SEF/Others/CORR-{v:07d}-050.fits"] = b"z"

    # 1. Text allowlist via CLI list-visits --footprint
    txt_fp = tmp_path / "unions_z.txt"
    txt_fp.write_text("# comment\n0300462\nvisit_0999999\n")
    out_txt = tmp_path / "visits_z.txt"
    rc = exposure_kinds.main([
        "list-visits", "--band", "z", "--folders", "wishes_1/SEF/Others",
        "--footprint", str(txt_fp), "--out", str(out_txt),
    ])
    assert rc == 0
    assert out_txt.read_text().splitlines() == [
        "# visit folder n_chips",
        "0300462 wishes_1/SEF/Others 1",
    ]
    stdout = capsys.readouterr().out
    assert "dropped 2 outside footprint" in stdout
    assert "1 footprint visits absent" in stdout

    # 2. Chipmap .npz allowlist via stdlib reader + stream.footprint with visit_list: archive
    npz_fp = tmp_path / "all_z_chipmaps.npz"
    np.savez(npz_fp, visit=np.array([300462, 310000, 300462], dtype=np.int32))
    assert exposure_kinds.load_visit_allowlist(npz_fp) == {300462, 310000}

    cfg_path = _visit_cfg(
        tmp_path, band="z",
        stream={
            "visit_list": "archive",
            "footprint": str(npz_fp),
            "folders": ["wishes_1/SEF/Others"],
        },
    )
    cfg = run_config.load(REPO_ROOT / "workflow" / "config.yaml", cfg_path)
    assert run_config.unresolved(cfg) == []
    units = exposure_kinds.get(cfg).units(cfg)
    assert list(units) == ["visit_0300462", "visit_0310000"]


def _mini_subaru_chip(chip_id, named=True):
    """Minimal valid 5-HDU FITS chip (Primary + IMAGE + MASK + VARIANCE + BINTABLE)."""
    import io
    import numpy as np
    from astropy.io import fits

    buf = io.BytesIO()
    fits.HDUList([
        fits.PrimaryHDU(header=fits.Header({"AR_HDU": 5, "CHIP": chip_id})),
        fits.ImageHDU(np.full((4, 4), chip_id, dtype=np.float32), name="IMAGE" if named else None),
        fits.ImageHDU(np.zeros((4, 4), dtype=np.int32), name="MASK" if named else None),
        fits.ImageHDU(np.full((64, 64), 9.0, dtype=np.float32), name="VARIANCE" if named else None),
        fits.BinTableHDU(np.array([(chip_id,)], dtype=[("id", "i4")])),
    ]).writeto(buf)
    return buf.getvalue()


def test_stage_unit_tolerates_absent_chips_and_refuses_corrupt_or_missing_visit(
        tmp_path, mock_vault, monkeypatch):
    from astropy.io import fits

    monkeypatch.setattr(exposure_kinds, "SUBARU_N_CHIPS", 5)
    # Visit 261150 has chips 0, 1, 2, 4; chip 3 is absent (404, like chip 9 in archive).
    for c in (0, 1, 2, 4):
        mock_vault.files[f"/whigs/indiv_images/CORR-0261150-{c:03d}.fits"] = _mini_subaru_chip(c)
    cfg_path = _visit_cfg(tmp_path, visits=("261150", "999999"))
    c = shards.Campaign(cfg_path, streaming=True)
    c.kind.stage_unit("visit_0261150", c.shards["visit_0261150"], c.images, c.cfg, connections=4)
    chips_dir = c.kind.chips_dir(c.images, "visit_0261150")
    assert sorted(p.name for p in chips_dir.glob("*.fits")) == [
        "CORR-0261150-000.fits", "CORR-0261150-001.fits",
        "CORR-0261150-002.fits", "CORR-0261150-004.fits",
    ]
    with fits.open(chips_dir / "CORR-0261150-002.fits") as hdul:
        assert len(hdul) == 5
        assert hdul[3].data is None and hdul[3].header["NAXIS"] == 0
        assert int(hdul[4].data["id"][0]) == 2
    # Completely absent visit fails with REFUSED.
    with pytest.raises(SystemExit) as exc:
        c.kind.stage_unit("visit_0999999", c.shards["visit_0999999"], c.images, c.cfg, connections=4)
    assert exc.value.code == stage_cadc.REFUSED


def test_stage_unit_probes_z_folders(tmp_path, mock_vault, monkeypatch):
    from astropy.io import fits

    monkeypatch.setattr(exposure_kinds, "SUBARU_N_CHIPS", 3)
    monkeypatch.setattr(exposure_kinds, "SUBARU_PROBE_CHIPS", (1,))
    for c in (0, 1, 2):
        mock_vault.files[f"/wishes_1/SEF_202505/CORR-0330000-{c:03d}.fits"] = _mini_subaru_chip(c, named=False)
    cfg_path = _visit_cfg(
        tmp_path, visits=("330000",), band="z",
        stream={"folders": ["wishes_1/SEF/NEP", "wishes_1/SEF_202505"]},
    )
    c = shards.Campaign(cfg_path, streaming=True)
    assert c.shards["visit_0330000"]["folder"] is None
    c.kind.stage_unit("visit_0330000", c.shards["visit_0330000"], c.images, c.cfg, connections=2)
    staged = sorted(c.kind.chips_dir(c.images, "visit_0330000").glob("*.fits"))
    assert len(staged) == 3
    with fits.open(staged[0]) as hdul:
        assert len(hdul) == 5 and hdul[3].data is None and int(hdul[4].data["id"][0]) == 0


def test_subaru_stream_watermark_immediate_chip_cleanup_and_fetch_hosts(tmp_path, monkeypatch):
    """Stream holds whole-node job submission until min_ready visits are staged,
    relaxes to 1 on the tail, deletes raw chips as soon as COMPLETE.json lands,
    and round-robins fetches across configured fetch_hosts."""
    cfg_path = _visit_cfg(
        tmp_path,
        visits=("261150", "261152", "261154"),
        stream={"fetches": 2, "fetch_hosts": ["tri-dm2", "tri-dm3"]},
        shards={"jobs": 1, "ahead": 3, "images_gb": 100, "each_job": 2, "min_ready": 2},
    )
    c = shards.Campaign(cfg_path, streaming=True)
    (c.images / "visits").mkdir(parents=True)
    c.write_jobs()

    queue, submitted, hosts_used = {}, [], []
    monkeypatch.setattr(shards.Campaign, "queued", lambda self: dict(queue))

    def fake_submit(camp, kind, queued):
        jid = str(len(submitted) + 1)
        submitted.append(kind)
        queue[jid] = (kind, "PENDING", "a")
        return jid, "a"

    def fake_start(self, verb, unit, *args, host=None):
        hosts_used.append(host)
        d = self.c.images / "visits" / unit
        d.mkdir(parents=True, exist_ok=True)
        (d / f"CORR-{unit.split('_')[1]}-000.fits").write_bytes(b"0" * 1000)
        return SimpleNamespace(poll=lambda: 0, returncode=0)

    monkeypatch.setattr(shards, "submit", fake_submit)
    monkeypatch.setattr(shards.Stream, "start", fake_start)

    s = shards.Stream(c)
    assert s.order == ["visit_0261150", "visit_0261152", "visit_0261154"]
    # Step 1: starts fetching first 2 visits across both transfer hosts; nothing ready yet.
    assert not s.step()
    assert hosts_used == ["tri-dm2", "tri-dm3"]
    assert submitted == []

    # Step 2: 2 visits finish fetching -> meets min_ready=2 -> 1 job submitted; 3rd starts fetching.
    assert not s.step()
    assert len(submitted) == 1
    assert s.ready == {"visit_0261150", "visit_0261152"}

    # Job takes visit_0261150 and visit_0261152; visit_0261150 finishes immediately -> chips deleted!
    queue["1"] = ("cpu", "RUNNING", "a")
    claimed = shards.take(c.root, "1", 2, prefix="visit_")
    assert claimed == ["visit_0261150", "visit_0261152"]
    (c.root / "visit_0261150" / "COMPLETE.json").write_text("{}\n")
    assert not s.step()
    assert not (c.images / "visits" / "visit_0261150").exists()  # deleted immediately!
    assert (c.images / "visits" / "visit_0261152").exists()      # still running!

    # Finish visit_0261152 and end job 1; 3rd visit alone relaxes min_ready=2 -> 1!
    (c.root / "visit_0261152" / "COMPLETE.json").write_text("{}\n")
    del queue["1"]
    assert not s.step()
    assert len(submitted) == 2
    assert not (c.images / "visits" / "visit_0261152").exists()

    # Run and finish the 3rd visit -> stream finishes cleanly with zero chips left on disk.
    queue["2"] = ("cpu", "RUNNING", "a")
    assert shards.take(c.root, "2", 2, prefix="visit_") == ["visit_0261154"]
    (c.root / "visit_0261154" / "COMPLETE.json").write_text("{}\n")
    del queue["2"]
    assert s.step()
    assert not c.images_on_disk()


def test_subaru_run_unit_writes_products_links_and_complete(tmp_path, monkeypatch):
    cfg_path = _visit_cfg(tmp_path, visits=("261150",), container=str(tmp_path / "box.sif"))
    (tmp_path / "box.sif").write_text("sif")
    c = shards.Campaign(cfg_path, streaming=True)
    chips = c.kind.chips_dir(c.images, "visit_0261150")
    chips.mkdir(parents=True)
    unit_cfg = c.write_shard("visit_0261150")
    seen_cmd, seen_kwargs = [], {}

    def fake_run(cmd, **kwargs):
        if cmd[0] == "git":
            return SimpleNamespace(returncode=0, stdout="deadbeef\n")
        seen_cmd.extend(cmd)
        seen_kwargs.update(kwargs)
        out_psf = Path(cmd[cmd.index("--out-psf") + 1])
        out_stars = Path(cmd[cmd.index("--out-stars") + 1])
        out_stars.write_bytes(b"stars-npz")
        out_psf.write_bytes(b"psf-npz")
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(exposure_kinds.subprocess, "run", fake_run)
    monkeypatch.setenv("SLURM_JOB_ID", "42")
    monkeypatch.setenv("SLURM_TMPDIR", str(tmp_path / "tmp"))
    (tmp_path / "tmp").mkdir()

    assert c.kind.run_unit(unit_cfg, threads=4) == 0
    assert "--band" in seen_cmd and "g" in seen_cmd
    assert "--threads" in seen_cmd and "4" in seen_cmd
    assert Path(seen_kwargs["cwd"]).parent == tmp_path / "tmp"
    assert seen_kwargs["env"]["APPTAINER_CACHEDIR"] == seen_kwargs["cwd"]
    assert seen_kwargs["env"]["XDG_CACHE_HOME"] == seen_kwargs["cwd"]
    assert (c.root / "visit_0261150" / "261150.npz").read_bytes() == b"psf-npz"
    assert (c.root / "visit_0261150" / "261150_stars.npz").read_bytes() == b"stars-npz"
    assert (c.root / "psf" / "261150.npz").read_bytes() == b"psf-npz"
    assert (c.root / "stars" / "261150_stars.npz").read_bytes() == b"stars-npz"
    comp = json.loads((c.root / "visit_0261150" / "COMPLETE.json").read_text())
    assert comp["visit"] == 261150 and comp["band"] == "g" and comp["exit_code"] == 0


def test_cmd_take_sandbox_unpack_redirects_cache_off_home(tmp_path, monkeypatch):
    """Job-level sandbox unpack redirects Apptainer cache/tmp and cwd into SLURM_TMPDIR
    (required on compute nodes with read-only $HOME such as Trillium)."""
    sif = tmp_path / "box.sif"
    sif.write_bytes(b"sif")
    cfg_path = _visit_cfg(tmp_path, visits=("261150",), container=str(sif), shards={"each_job": 1})
    c = shards.Campaign(cfg_path, streaming=True)
    c.write_jobs()
    c.write_shard("visit_0261150")
    (c.root / "queue" / "visit_0261150").touch()

    tmpdir = tmp_path / "slurm_tmp"
    tmpdir.mkdir()
    build_calls = []

    def fake_run(cmd, **kwargs):
        build_calls.append((cmd, kwargs))
        Path(cmd[cmd.index("--sandbox") + 1]).mkdir(parents=True, exist_ok=True)
        return SimpleNamespace(returncode=0, stdout="", stderr="", check_returncode=lambda: None)

    class DoneProc:
        def __init__(self, cmd, env):
            assert env["SP_JOB_IMAGE"] == str(tmpdir / "sp-job-77-image")
            assert "APPTAINER_BIND" not in env
            self.returncode = 0

        def poll(self):
            return 0

    monkeypatch.setenv("SLURM_JOB_ID", "77")
    monkeypatch.setenv("SLURM_JOB_END_TIME", "100")
    monkeypatch.setenv("SLURM_TMPDIR", str(tmpdir))
    monkeypatch.delenv("APPTAINER_BIND", raising=False)
    monkeypatch.setattr(shards.subprocess, "run", fake_run)
    monkeypatch.setattr(shards.subprocess, "Popen", DoneProc)
    monkeypatch.setattr(shards.allocation, "allocation_mem_mb", lambda: 100000)
    monkeypatch.setattr(shards.os, "sched_getaffinity", lambda pid: set(range(8)))
    monkeypatch.setattr(shards.signal, "signal", lambda *a: None)
    monkeypatch.setattr(shards.time, "sleep", lambda _: None)
    monkeypatch.setattr(shards.gpu_servers, "gpus", lambda: [])

    assert shards.cmd_take(c.root / "jobs" / "cpu.yaml") == 0
    assert len(build_calls) == 1
    cmd, kwargs = build_calls[0]
    assert "--disable-cache" in cmd
    assert Path(kwargs["cwd"]).parent == tmpdir
    assert Path(kwargs["env"]["APPTAINER_CACHEDIR"]).parent == tmpdir
    assert Path(kwargs["env"]["XDG_CACHE_HOME"]).parent == tmpdir
    assert Path(kwargs["env"]["APPTAINER_TMPDIR"]).parent == tmpdir


def test_cmd_take_subaru_isolates_single_visit_failure(tmp_path, monkeypatch):
    """One failing visit inside a multi-slot job does not abort remaining queued visits."""
    cfg_path = _visit_cfg(
        tmp_path, visits=("261150", "261152", "261154"),
        stream={"threads": 4}, shards={"each_job": 2},
    )
    c = shards.Campaign(cfg_path, streaming=True)
    c.write_jobs()
    for uid in c.shards:
        c.write_shard(uid)
        (c.root / "queue" / uid).touch()

    clock, ran = [0], []
    monkeypatch.setenv("SLURM_JOB_ID", "88")
    monkeypatch.setenv("SLURM_JOB_END_TIME", "100")
    monkeypatch.delenv("SLURM_TMPDIR", raising=False)
    monkeypatch.setattr(shards.time, "time", lambda: clock[0])
    monkeypatch.setattr(shards.time, "sleep", lambda sec: clock.__setitem__(0, clock[0] + sec))
    monkeypatch.setattr(shards.allocation, "allocation_mem_mb", lambda: 100000)
    monkeypatch.setattr(shards.os, "sched_getaffinity", lambda pid: set(range(16)))
    monkeypatch.setattr(shards.signal, "signal", lambda *a: None)
    monkeypatch.setattr(shards.gpu_servers, "gpus", lambda: [])

    class FakeProc:
        def __init__(self, cmd, env):
            unit = Path(cmd[cmd.index("run-unit") + 1]).parent
            assert cmd[cmd.index("--threads") + 1] == "4"
            ran.append(unit.name)
            self.unit = unit
            self.end = clock[0] + 10

        def poll(self):
            if clock[0] < self.end:
                return None
            self.returncode = 1 if self.unit.name == "visit_0261150" else 0
            if self.returncode == 0:
                (self.unit / "COMPLETE.json").write_text("{}\n")
            return self.returncode

    monkeypatch.setattr(shards.subprocess, "Popen", FakeProc)
    assert shards.cmd_take(c.root / "jobs" / "cpu.yaml") == 0
    assert ran == ["visit_0261150", "visit_0261152", "visit_0261154"]
    assert (c.root / "visit_0261152" / "COMPLETE.json").exists()
    assert (c.root / "visit_0261154" / "COMPLETE.json").exists()
    assert not (c.root / "visit_0261150" / "COMPLETE.json").exists()
