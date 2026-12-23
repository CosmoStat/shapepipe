"""Unit tests for the ShapePipe pull-worker scheduler (`workflow/scripts/worker.py`)."""

from __future__ import annotations

import json
import sqlite3
import sys
import threading
import time
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

import worker as wk  # noqa: E402


def _make_index(index_db: Path, tile_to_exps: dict[str, list[str]]) -> None:
    index_db.parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(index_db)
    con.execute("CREATE TABLE exposures (exp_id TEXT PRIMARY KEY, name TEXT)")
    con.execute(
        "CREATE TABLE tile_exposures (tile_id TEXT, exp_id TEXT, PRIMARY KEY (tile_id, exp_id))"
    )
    seen = set()
    for t, exps in tile_to_exps.items():
        for e in exps:
            if e not in seen:
                con.execute("INSERT INTO exposures VALUES (?, ?)", (e, f"{e}p"))
                seen.add(e)
            con.execute("INSERT INTO tile_exposures VALUES (?, ?)", (t, e))
    con.commit()
    con.close()


def test_wavefront_order_minimizes_cutwidth():
    """Wavefront ordering visits a tile's neighbours before jumping across sky."""
    t2e = {
        "250.289": ["e1", "e2", "e3", "e4"],
        "251.289": ["e3", "e4", "e5", "e6"],
        "252.289": ["e5", "e6", "e7", "e8"],
        "900.100": ["x1", "x2", "x3", "x4", "x5", "x6"],
    }
    order = wk.wavefront_tile_order(list(t2e), t2e)
    assert order[:3] == ["250.289", "251.289", "252.289"]
    assert order[3] == "900.100"


def test_admitted_window_is_deadlock_free_even_with_tiny_cap():
    """Already-started tiles never starve even when soft_exp_cap is 1."""
    t2e = {
        "254.289": [f"e{i}" for i in range(1, 11)],
        "255.289": ["e1", "e2", "e3", "e4", "e5", "e6", "e11"],
    }
    graph = wk.CampaignGraph(
        tiles=list(t2e),
        tile_to_exps=t2e,
        exp_names={e: f"{e}p" for exps in t2e.values() for e in exps},
        ngmix_chunks=4,
    )
    # 255.289 has fewer exposures (7 vs 10) so wavefront picks it first.
    assert graph.tiles[0] == "255.289"

    # Even with soft_exp_cap=1, at least one tile and ALL of its exposures are admitted.
    admitted, exps = graph.admitted_window(
        done_tiles=set(),
        started_tiles=set(),
        done_exps=set(),
        claimed_exps=set(),
        soft_exp_cap=1,
        max_active_tiles=4,
    )
    assert admitted == ["255.289"]
    assert exps == set(t2e["255.289"])

    # If both tiles somehow started, BOTH remain admitted with all 11 exposures.
    admitted2, exps2 = graph.admitted_window(
        done_tiles=set(),
        started_tiles={"254.289", "255.289"},
        done_exps={"e1"},
        claimed_exps=set(),
        soft_exp_cap=1,
        max_active_tiles=1,
    )
    assert set(admitted2) == {"254.289", "255.289"}
    assert len(exps2) == 11


def test_queue_atomic_claim_contention_and_race_free_reap(tmp_path):
    """8 concurrent threads racing on one task yield exactly 1 winner; dead claims reap."""
    q = wk.QueueStore(tmp_path / "queue", stale_seconds=0.1)
    winners: list[str] = []
    lock = threading.Lock()
    barrier = threading.Barrier(8)

    def racer(idx: int) -> None:
        barrier.wait()
        if q.try_claim("exp_prep:2086268", f"worker-{idx}"):
            with lock:
                winners.append(f"worker-{idx}")

    threads = [threading.Thread(target=racer, args=(i,)) for i in range(8)]
    for th in threads:
        th.start()
    for th in threads:
        th.join()

    assert len(winners) == 1
    claim_file = q.claims_dir / wk.task_filename("exp_prep:2086268")
    assert claim_file.is_file()
    data = json.loads(claim_file.read_text())
    assert data["worker_id"] == winners[0]

    # Simulate a dead remote worker with an expired heartbeat.
    wk.atomic_write_json(
        q.workers_dir / "dead-worker.json",
        {"worker_id": "dead-worker", "host": "other-node", "pid": 999999, "ts": time.time() - 500},
    )
    wk.atomic_write_json(
        q.claims_dir / wk.task_filename("tile_detect:254.289"),
        {
            "task_id": "tile_detect:254.289",
            "worker_id": "dead-worker",
            "host": "other-node",
            "pid": 999999,
            "ts": time.time() - 500,
        },
    )
    reaped = q.reap_stale("reaper-1")
    assert "tile_detect:254.289" in reaped
    assert q.try_claim("tile_detect:254.289", "survivor-1")


def test_dynamic_gpu_routing_and_cpu_spillover():
    """GPU workers take tractor/ngmix on GPU; CPU workers run them when no GPU is live."""
    t2e = {"254.289": ["e1", "e2"]}
    graph = wk.CampaignGraph(
        tiles=["254.289"],
        tile_to_exps=t2e,
        exp_names={"e1": "e1p", "e2": "e2p"},
        ngmix_chunks=2,
    )
    done = {"exp_prep:e1", "exp_prep:e2", "tile_detect:254.289"}

    # CPU-only worker when no GPU worker is alive: tractor is scheduled on CPU.
    cpu_tasks = wk.plan_ready_tasks(
        graph,
        done,
        set(),
        {},
        has_tractor=True,
        has_frostz_separate=False,
        worker_cpus=16,
        worker_gpus=0,
        gpu_stages=set(),
        active_gpu_stages=set(),
        local_exps={"e1", "e2"},
        local_tiles_vignets=set(),
    )
    assert [t.task_id for t in cpu_tasks] == ["tile_tractor:254.289"]
    assert not cpu_tasks[0].wants_gpu
    assert cpu_tasks[0].cpus == 8

    # GPU worker: claims tile_tractor with wants_gpu=True and 2 CPU feeder cores.
    gpu_tasks = wk.plan_ready_tasks(
        graph,
        done,
        set(),
        {},
        has_tractor=True,
        has_frostz_separate=False,
        worker_cpus=8,
        worker_gpus=1,
        gpu_stages={"tile_tractor", "tile_ngmix"},
        active_gpu_stages={"tile_tractor", "tile_ngmix"},
        local_exps={"e1", "e2"},
        local_tiles_vignets=set(),
    )
    assert [t.task_id for t in gpu_tasks] == ["tile_tractor:254.289"]
    assert gpu_tasks[0].wants_gpu
    assert gpu_tasks[0].cpus == 2


def test_soft_tile_ownership_prevents_sibling_vignet_rebuild_and_reaps_on_death(tmp_path):
    """While Worker 1 holds soft tile ownership, Worker 2 leaves its ngmix chunks alone;
    when Worker 1 dies, reap_stale clears ownership so Worker 2 takes over cleanly."""
    q = wk.QueueStore(tmp_path / "queue", stale_seconds=0.1)
    t2e = {"254.289": ["e1"]}
    graph = wk.CampaignGraph(tiles=["254.289"], tile_to_exps=t2e, exp_names={"e1": "e1p"}, ngmix_chunks=2)
    done = {"exp_prep:e1", "tile_detect:254.289", "tile_vignets:254.289"}

    q.set_tile_owner("254.289", "worker-1")
    owners = q.scan_owners()
    assert owners == {"254.289": "worker-1"}

    # Worker 1 sees its own ngmix chunks; Worker 2 does not steal them.
    w1_tasks = wk.plan_ready_tasks(
        graph, done, set(), {}, has_tractor=False, has_frostz_separate=False,
        worker_cpus=8, worker_gpus=0, gpu_stages=set(), active_gpu_stages=set(),
        local_exps={"e1"}, local_tiles_vignets={"254.289"},
        worker_id="worker-1", tile_owners=owners,
    )
    w2_tasks = wk.plan_ready_tasks(
        graph, done, set(), {}, has_tractor=False, has_frostz_separate=False,
        worker_cpus=8, worker_gpus=0, gpu_stages=set(), active_gpu_stages=set(),
        local_exps={"e1"}, local_tiles_vignets=set(),
        worker_id="worker-2", tile_owners=owners,
    )
    assert len(w1_tasks) == 2
    assert w2_tasks == []

    # Simulate dead worker-1 on a remote host with expired heartbeat.
    wk.atomic_write_json(
        q.owners_dir / wk.task_filename("254.289"),
        {"tile": "254.289", "worker_id": "worker-1", "host": "dead-node", "pid": 999999, "ts": time.time() - 500},
    )
    q.reap_stale("worker-2")
    assert q.scan_owners() == {}
    w2_after = wk.plan_ready_tasks(
        graph, done, set(), {}, has_tractor=False, has_frostz_separate=False,
        worker_cpus=8, worker_gpus=0, gpu_stages=set(), active_gpu_stages=set(),
        local_exps={"e1"}, local_tiles_vignets=set(),
        worker_id="worker-2", tile_owners=q.scan_owners(),
    )
    assert [t.task_id for t in w2_after] == ["tile_ngmix:254.289:1", "tile_ngmix:254.289:2"]


class FakeSnakemakeRunner:
    """In-process stand-in for SnakemakeUnitRunner exercising PullWorker end-to-end."""

    def __init__(self, worker_ref: list[wk.PullWorker], *, kill_after_chunk: int | None = None):
        self.worker_ref = worker_ref
        self.kill_after_chunk = kill_after_chunk
        self.calls: list[tuple[str, tuple[str, ...] | None]] = []

    def run_targets(
        self,
        unit_id: str,
        targets: list[str],
        *,
        phase: str = "passthrough",
        allowed_rules: tuple[str, ...] | None = None,
        cores: int = 1,
        mem_gb: float = 8.0,
        set_threads: dict[str, int] | None = None,
        use_gpu: bool = False,
        config_override: Path | None = None,
        cpu_ids: tuple[int, ...] | None = None,
        stop_event: threading.Event | None = None,
    ):
        del phase, cores, mem_gb, set_threads, use_gpu, config_override, cpu_ids, stop_event
        w = self.worker_ref[0]
        self.calls.append((unit_id, allowed_rules))
        log_path = w.local_root / "logs" / f"{wk.task_filename(unit_id)}.log"
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(f"ok {unit_id}\n")

        kind = unit_id.split(":")[0]
        if kind == "exp_prep":
            exp = unit_id.split(":")[1]
            elocal = w._exp_local(exp)
            (elocal / "output" / "run_sp_exp_Sp" / "split_exp_runner" / "output").mkdir(parents=True, exist_ok=True)
            (elocal / "output" / "run_sp_exp_Sp" / "split_exp_runner" / "output" / f"image-{exp}-0.fits").write_text("img")
            (elocal / "output" / "run_sp_exp_Sp" / "split_exp_runner" / "output" / f"weight-{exp}-0.fits").write_text("raw_w")
            (elocal / "output" / "run_sp_exp_Wm" / "weightmask_runner" / "output").mkdir(parents=True, exist_ok=True)
            (elocal / "output" / "run_sp_exp_Wm" / "weightmask_runner" / "output" / f"weight-{exp}-0.fits").write_text("wm_w")
            for m in ("exp_get_images.json", "exp_split.json", "exp_weightmask.json", "exp_psf.json"):
                wk.atomic_write_json(elocal / "manifests" / m, {"status": "ok"})
            eprod = w._exp_prod_local(exp)
            (eprod / "psf").mkdir(parents=True, exist_ok=True)
            (eprod / "maps").mkdir(parents=True, exist_ok=True)
            (eprod / "maps" / f"maps-{exp}.hsp").write_text("map")
            wk.atomic_write_json(eprod / "manifests" / "exp_persist.json", {"status": "ok"})
            wk.atomic_write_json(eprod / "manifests" / "exp_maps.json", {"status": "ok"})
        elif kind == "tile_detect":
            tile = unit_id.split(":")[1]
            tl = w._tile_local(tile)
            for sub in ("run_sp_tile_Fe", "run_sp_tile_Mh_exp", "run_sp_tile_Sx"):
                (tl / "output" / sub).mkdir(parents=True, exist_ok=True)
                (tl / "output" / sub / "out.dat").write_text(tile)
            for m in ("tile_find_exposures.json", "tile_merge_headers.json", "tile_detect.json"):
                wk.atomic_write_json(tl / "manifests" / m, {"status": "ok"})
            wk.atomic_write_json(tl / "exp_forest" / "exposures_without_psf.json", {})
        elif kind == "tile_tractor":
            tile = unit_id.split(":")[1]
            tl = w._tile_local(tile)
            (tl / "output" / "run_sp_tile_Tr" / "tractor_runner" / "output").mkdir(parents=True, exist_ok=True)
            (tl / "output" / "run_sp_tile_Tr" / "tractor_runner" / "output" / f"tractor_phot-{tile.replace('.', '-')}.parquet").write_text("tr")
            (tl / "output" / "run_sp_tile_Tr" / "tractor_runner" / "output" / f"frostz_sed-{tile.replace('.', '-')}.parquet").write_text("fz")
            wk.atomic_write_json(tl / "manifests" / "tile_tractor.json", {"status": "ok"})
            tp = w._tile_prod_local(tile)
            tp.mkdir(parents=True, exist_ok=True)
            (tp / f"tractor_phot-{tile}.parquet").write_text("tr")
            (tp / f"frostz_sed-{tile}.parquet").write_text("fz")
        elif kind in ("tile_vignets", "rebuild_vignets"):
            tile = unit_id.split(":")[1]
            tl = w._tile_local(tile)
            wk.atomic_write_json(tl / "manifests" / "tile_vignets.json", {"status": "ok"})
            store = w._tile_stamps_local(tile)
            (store / "output" / "run_sp_tile_PiViVi" / "vignetmaker_runner" / "output").mkdir(parents=True, exist_ok=True)
            wk.atomic_write_json(store / "ngmix_ranges.json", {"chunks": 2})
        elif kind == "tile_ngmix":
            _, tile, chunk_s = unit_id.split(":")
            k = int(chunk_s)
            tl = w._tile_local(tile)
            cdir = tl / "output" / f"run_sp_tile_ngmix_Ng{k}u"
            cdir.mkdir(parents=True, exist_ok=True)
            (cdir / f"chunk_{k}.fits").write_text(f"{tile}:{k}")
            wk.atomic_write_json(tl / "manifests" / f"tile_ngmix_{k}.json", {"status": "ok"})
            if self.kill_after_chunk is not None and k == self.kill_after_chunk:
                # Simulate hard kill right after chunk k publishes: stop scheduling.
                w._stop.set()
        elif kind == "tile_finalize":
            tile = unit_id.split(":")[1]
            tl = w._tile_local(tile)
            # Verify all chunks and local vignette store are present before finalize!
            assert w._tile_stamps_local(tile).is_dir()
            for k in range(1, w.graph.ngmix_chunks + 1):
                assert (tl / "output" / f"run_sp_tile_ngmix_Ng{k}u" / f"chunk_{k}.fits").is_file()
            tp = w._tile_prod_local(tile)
            tp.mkdir(parents=True, exist_ok=True)
            (tp / f"final_cat-{tile}.hdf5").write_text(f"final:{tile}")
            wk.atomic_write_json(tp / "tile_make_cat.json", {"status": "ok"})
        return 0, 0.05, 0.05, 0.1, log_path


def test_pull_worker_end_to_end_kill_resume_and_reclaim(tmp_path):
    """End-to-end 2-tile run with mid-ngmix kill, fresh $SLURM_TMPDIR resume, and reclaim."""
    tile_list = tmp_path / "tiles.txt"
    tile_list.write_text("254.289\n255.289\n")
    t2e = {
        "254.289": ["2086268", "2086585", "2086769"],
        "255.289": ["2086268", "2086585"],
    }
    run_dir = tmp_path / "run"
    prod_dir = tmp_path / "products"
    index_db = prod_dir / "index" / "run_index.sqlite"
    _make_index(index_db, t2e)

    cfg_path = tmp_path / "run.yaml"
    cfg_path.write_text(
        yaml.safe_dump(
            {
                "run": "test_two_tiles",
                "machine": "candide",
                "tile_list": str(tile_list),
                "ngmix_chunks": 2,
                "ngmix_backend": "numba",
                "exposure_masking": "weightmask",
                "tractor_photometry": True,
                "tractor": {"band_dirs": [str(tmp_path)], "bands": "r", "n_workers": 2},
                "frostz_photoz": True,
                "frostz": {"bundle": str(tmp_path / "b.npz"), "fused_with_tractor": True},
                "inputs": {
                    "tiles": str(tmp_path),
                    "exposures": str(tmp_path),
                    "masks": str(tmp_path),
                },
                "outputs": {
                    "run_dir": str(run_dir),
                    "products_dir": str(prod_dir),
                    "index_db": str(index_db),
                },
            }
        )
    )

    # Worker 1 stops mid-ngmix on chunk 1 of tile 255.289 and wipes its local_root.
    ref1: list[wk.PullWorker] = []
    runner1 = FakeSnakemakeRunner(ref1, kill_after_chunk=1)
    w1 = wk.PullWorker(
        cfg_path,
        cpus=4,
        mem_gb=32.0,
        gpus=0,
        local_root=tmp_path / "local1",
        poll_seconds=0.02,
        runner=runner1,
        worker_id="w1",
    )
    ref1.append(w1)
    rc1 = w1.run()
    assert rc1 == 143
    assert not (tmp_path / "local1").exists()

    # Check exp_cache excluded raw split weights under weightmask.
    cached_sp = run_dir / "exp_cache" / "20" / "2086268" / "output" / "run_sp_exp_Sp" / "split_exp_runner" / "output"
    assert (cached_sp / "image-2086268-0.fits").is_file()
    assert not (cached_sp / "weight-2086268-0.fits").exists()

    # Worker 2 resumes on a completely fresh local_root!
    ref2: list[wk.PullWorker] = []
    runner2 = FakeSnakemakeRunner(ref2)
    w2 = wk.PullWorker(
        cfg_path,
        cpus=4,
        mem_gb=32.0,
        gpus=0,
        local_root=tmp_path / "local2",
        poll_seconds=0.02,
        runner=runner2,
        worker_id="w2",
    )
    ref2.append(w2)
    rc2 = w2.run()
    assert rc2 == 0

    # Zero exposures rerun by Worker 2 that Worker 1 already finished!
    w1_exps = {u for u, _ in runner1.calls if u.startswith("exp_prep:")}
    w2_exps = {u for u, _ in runner2.calls if u.startswith("exp_prep:")}
    assert w1_exps.isdisjoint(w2_exps)
    assert (w1_exps | w2_exps) == {"exp_prep:2086268", "exp_prep:2086585", "exp_prep:2086769"}

    # Chunk 1 of 255.289 (finished before kill) was NOT rerun by Worker 2!
    w2_units = {u for u, _ in runner2.calls}
    assert "tile_ngmix:255.289:1" not in w2_units
    assert "rebuild_vignets:255.289" in w2_units

    # Both durable final catalogues + Parquets exist, and all intermediates reclaimed!
    for t in ("254.289", "255.289"):
        tprod = prod_dir / "tiles" / t[:2] / t
        assert (tprod / f"final_cat-{t}.hdf5").is_file()
        assert (tprod / f"tractor_phot-{t}.parquet").is_file()
        assert (tprod / f"frostz_sed-{t}.parquet").is_file()
        assert not (run_dir / "tiles" / t[:2] / t).exists()
    for e in ("2086268", "2086585", "2086769"):
        assert not (run_dir / "exp_cache" / e[:2] / e).exists()
