"""Unit tests for the ShapePipe pull-worker scheduler (`workflow/scripts/worker.py`)."""

from __future__ import annotations

import json
import sqlite3
import sys
import threading
import time
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

import worker as wk  # noqa: E402


def _make_index(index_db: Path, tile_to_exps: dict[str, list[str]]) -> None:
    index_db.parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(index_db)
    con.execute("CREATE TABLE tiles (tile_id TEXT PRIMARY KEY, ra_dir TEXT, n_exp INTEGER)")
    con.execute("CREATE TABLE exposures (exp_id TEXT PRIMARY KEY, name TEXT)")
    con.execute(
        "CREATE TABLE tile_exposures (tile_id TEXT, exp_id TEXT, PRIMARY KEY (tile_id, exp_id))"
    )
    seen = set()
    for t, exps in tile_to_exps.items():
        con.execute("INSERT INTO tiles VALUES (?, ?, ?)", (t, t.split(".")[0], len(exps)))
        for e in exps:
            if e not in seen:
                con.execute("INSERT INTO exposures VALUES (?, ?)", (e, f"{e}p"))
                seen.add(e)
            con.execute("INSERT INTO tile_exposures VALUES (?, ?)", (t, e))
    con.commit()
    con.close()


def _base_cfg(tmp_path: Path, tile_list: Path, run_dir: Path, prod_dir: Path, index_db: Path, **extra) -> Path:
    cfg = {
        "run": "test_campaign",
        "machine": "candide",
        "tile_list": str(tile_list),
        "ngmix_backend": "numba",
        "exposure_masking": "weightmask",
        "tractor_photometry": True,
        "tractor": {"band_dirs": [str(tmp_path)], "bands": "r", "n_workers": 2},
        "frostz_photoz": True,
        "frostz": {"bundle": str(tmp_path / "b.npz")},  # fused_with_tractor unset -> True!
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
        **extra,
    }
    p = tmp_path / "run.yaml"
    p.write_text(yaml.safe_dump(cfg))
    return p


def test_wavefront_order_minimizes_cutwidth():
    t2e = {
        "250.289": ["e1", "e2", "e3", "e4"],
        "251.289": ["e3", "e4", "e5", "e6"],
        "252.289": ["e5", "e6", "e7", "e8"],
        "900.100": ["x1", "x2", "x3", "x4", "x5", "x6"],
    }
    order = wk.wavefront_tile_order(list(t2e), t2e)
    assert order[:3] == ["250.289", "251.289", "252.289"]
    assert order[3] == "900.100"


def test_admitted_window_deadlock_free_and_drops_failed_tiles():
    """Already-started tiles never starve; permanently failed tiles free window & cap."""
    t2e = {f"{200+i}.289": [f"e{i}_{j}" for j in range(8)] for i in range(10)}
    graph = wk.CampaignGraph(
        tiles=list(t2e),
        tile_to_exps=t2e,
        exp_names={e: f"{e}p" for exps in t2e.values() for e in exps},
        ngmix_chunks=2,
    )
    # Fail 4 tiles permanently; the remaining 6 must still be admitted!
    failures = {
        f"tile_detect:{t}": {"task_id": f"tile_detect:{t}", "attempts": wk.MAX_TASK_RETRIES}
        for t in graph.tiles[:4]
    }
    tasks = wk.plan_ready_tasks(
        graph,
        done=set(),
        claimed=set(),
        failures=failures,
        has_tractor=False,
        has_frostz_separate=False,
        worker_cpus=16,
        worker_gpus=0,
        gpu_stages=set(),
        active_gpu_stages=set(),
        local_exps=set(),
        local_tiles_vignets=set(),
        soft_exp_cap=16,
        max_active_tiles=2,
    )
    assert tasks, "Failed tiles must not deadlock remaining tiles"
    scheduled_exps = {t.key for t in tasks if t.kind == "exp_prep"}
    assert scheduled_exps.isdisjoint(set(t2e[graph.tiles[0]]))


def test_atomic_claims_permanent_done_guard_and_reap(tmp_path):
    """8-thread contention yields 1 winner; done tasks stay unclaimable; dead owners reset vignets."""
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
    q.mark_done("exp_prep:2086268", winners[0])
    # Claim file stays as a permanent guard against duplicate claims.
    assert not q.try_claim("exp_prep:2086268", "late-worker")
    assert "exp_prep:2086268" not in q.scan_active_claims()

    # Simulate a dead CPU tile owner with completed tile_vignets and no staged stamps.
    shared_tiles = tmp_path / "tiles"
    vig_man = shared_tiles / "25" / "254.289" / "manifests" / "tile_vignets.json"
    wk.atomic_write_json(vig_man, {"status": "ok"})
    q.mark_done("tile_vignets:254.289", "dead-w")
    q.mark_done("tile_ngmix:254.289:1", "dead-w")
    wk.atomic_write_json(
        q.owners_dir / wk.task_filename("254.289"),
        {"tile": "254.289", "worker_id": "dead-w", "host": "dead-host", "pid": 999999, "ts": time.time() - 500},
    )
    _, reset_vig = q.reap_stale("survivor", shared_tiles_dir=shared_tiles, shared_stamps_dir=tmp_path / "stamps")
    assert reset_vig == ["254.289"]
    assert "tile_vignets:254.289" not in q.scan_done()
    assert not vig_man.exists()
    # Finished ngmix chunk 1 stays done!
    assert "tile_ngmix:254.289:1" in q.scan_done()


def test_frostz_default_fused_and_jax_cpu_exclusion(tmp_path):
    """Unset frostz.fused_with_tractor defaults to True (matching Snakefile); CPU skips jax-only."""
    tl = tmp_path / "tiles.txt"
    tl.write_text("254.289\n")
    cfg_p = _base_cfg(tmp_path, tl, tmp_path / "run", tmp_path / "prod", tmp_path / "idx.sqlite", ngmix_backend="jax")
    w = wk.PullWorker(cfg_p, cpus=8, mem_gb=32.0, gpus=0, local_root=tmp_path / "loc")
    assert w.frostz_fused is True
    assert w.has_frostz_separate is False

    graph = wk.CampaignGraph(tiles=["254.289"], tile_to_exps={"254.289": ["e1"]}, exp_names={"e1": "e1p"}, ngmix_chunks=2)
    done = {"exp_prep:e1", "tile_detect:254.289", "tile_tractor:254.289", "tile_vignets:254.289"}
    tasks = wk.plan_ready_tasks(
        graph, done, set(), {}, has_tractor=True, has_frostz_separate=False,
        worker_cpus=8, worker_gpus=0, gpu_stages=set(), active_gpu_stages=set(),
        local_exps={"e1"}, local_tiles_vignets={"254.289"}, ngmix_backend="jax",
    )
    assert tasks == [], "CPU-only worker must not claim ngmix_backend: jax chunks"


def test_copy_tree_into_ignores_hidden_tmp_files(tmp_path):
    src = tmp_path / "src"
    dst = tmp_path / "dst"
    src.mkdir()
    (src / "good.json").write_text("{}")
    (src / ".good.json.123.tmp").write_text("partial")
    (src / ".hidden_dir").mkdir()
    (src / ".hidden_dir" / "x").write_text("nope")
    wk.copy_tree_into(src, dst)
    assert (dst / "good.json").is_file()
    assert not (dst / ".good.json.123.tmp").exists()
    assert not (dst / ".hidden_dir").exists()


class FakeSnakemakeRunner:
    """In-process stand-in exercising PullWorker across multi-worker runs, kills, and preemption."""

    def __init__(
        self,
        worker_ref: list[wk.PullWorker],
        *,
        kill_after_chunk: int | None = None,
        preempt_on_first_exp: bool = False,
        fail_units: set[str] | None = None,
        exp_delay_s: float = 0.0,
    ):
        self.worker_ref = worker_ref
        self.kill_after_chunk = kill_after_chunk
        self.preempt_on_first_exp = preempt_on_first_exp
        self.fail_units = set(fail_units or ())
        self.exp_delay_s = exp_delay_s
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
        if unit_id in self.fail_units:
            log_path.write_text(f"simulated failure in {unit_id}\n")
            return 1, 0.01, 0.01, 0.1, log_path

        kind = unit_id.split(":")[0]
        if kind == "exp_prep":
            if self.exp_delay_s > 0:
                time.sleep(self.exp_delay_s)
            if self.preempt_on_first_exp:
                w._stop.set()
                return 143, 0.02, 0.02, 0.1, log_path
            exp = unit_id.split(":")[1]
            elocal = w._exp_local(exp)
            (elocal / "output" / "run_sp_exp_Sp" / "split_exp_runner" / "output").mkdir(parents=True, exist_ok=True)
            (elocal / "output" / "run_sp_exp_Sp" / "split_exp_runner" / "output" / f"image-{exp}-0.fits").write_text("img")
            (elocal / "output" / "run_sp_exp_Sp" / "split_exp_runner" / "output" / f"weight-{exp}-0.fits").write_text("raw_w")
            (elocal / "output" / "run_sp_exp_Wm" / "weightmask_runner" / "output").mkdir(parents=True, exist_ok=True)
            (elocal / "output" / "run_sp_exp_Wm" / "weightmask_runner" / "output" / f"weight-{exp}-0.fits").write_text("wm_w")
            (elocal / "output" / "run_sp_exp_SxSePsf" / "psfex_runner" / "output").mkdir(parents=True, exist_ok=True)
            (elocal / "output" / "run_sp_exp_SxSePsf" / "psfex_runner" / "output" / "m.psf").write_text("psf")
            (elocal / "output" / "run_sp_exp_SxSePsf" / "setools_runner" / "output").mkdir(parents=True, exist_ok=True)
            (elocal / "output" / "run_sp_exp_SxSePsf" / "setools_runner" / "output" / "unused.fits").write_text("skip")
            for m in ("exp_get_images.json", "exp_split.json", "exp_weightmask.json", "exp_psf.json"):
                wk.atomic_write_json(elocal / "manifests" / m, {"status": "ok"})
            eprod = w._exp_prod_local(exp)
            (eprod / "psf").mkdir(parents=True, exist_ok=True)
            (eprod / "maps").mkdir(parents=True, exist_ok=True)
            (eprod / "maps" / f"maps-{exp}.hsp").write_text("map")
            wk.atomic_write_json(eprod / "manifests" / "exp_persist.json", {"status": "ok"})
            wk.atomic_write_json(eprod / "manifests" / "exp_maps.json", {"status": "ok"})
        elif kind == "tile_uz":
            tile = unit_id.split(":")[1]
            tl = w._tile_local(tile)
            wk.atomic_write_json(tl / "manifests" / "tile_uncompress.json", {"status": "ok"})
        elif kind == "tile_detect":
            tile = unit_id.split(":")[1]
            tl = w._tile_local(tile)
            for sub in ("run_sp_tile_Fe", "run_sp_tile_Mh_exp", "run_sp_tile_Sx"):
                (tl / "output" / sub).mkdir(parents=True, exist_ok=True)
                (tl / "output" / sub / "out.dat").write_text(tile)
            for m in ("tile_uncompress.json", "tile_find_exposures.json", "tile_merge_headers.json", "tile_detect.json"):
                wk.atomic_write_json(tl / "manifests" / m, {"status": "ok"})
            wk.atomic_write_json(tl / "exp_forest" / "exposures_without_psf.json", {})
        elif kind == "tile_tractor":
            tile = unit_id.split(":")[1]
            tl = w._tile_local(tile)
            # Tractor must always have local tile_uncompress available!
            assert (tl / "manifests" / "tile_uncompress.json").is_file()
            (tl / "output" / "run_sp_tile_Tr" / "tractor_runner" / "output").mkdir(parents=True, exist_ok=True)
            (tl / "output" / "run_sp_tile_Tr" / "tractor_runner" / "output" / f"tractor_phot-{tile.replace('.', '-')}.parquet").write_text("tr")
            (tl / "output" / "run_sp_tile_Tr" / "tractor_runner" / "output" / f"frostz_sed-{tile.replace('.', '-')}.parquet").write_text("fz")
            wk.atomic_write_json(tl / "manifests" / "tile_tractor.json", {"status": "ok"})
            tp = w._tile_prod_local(tile)
            tp.mkdir(parents=True, exist_ok=True)
            (tp / f"tractor_phot-{tile}.parquet").write_text("tr")
            (tp / f"frostz_sed-{tile}.parquet").write_text("fz")
        elif kind == "tile_vignets":
            tile = unit_id.split(":")[1]
            tl = w._tile_local(tile)
            # exp_forest must have been cleared so Snakemake rebuilds it locally!
            assert not (tl / "exp_forest").exists()
            wk.atomic_write_json(tl / "exp_forest" / "exposures_without_psf.json", {})
            wk.atomic_write_json(tl / "manifests" / "tile_vignets.json", {"status": "ok"})
            store = w._tile_stamps_local(tile)
            (store / "output" / "run_sp_tile_PiViVi" / "vignetmaker_runner" / "output").mkdir(parents=True, exist_ok=True)
            wk.atomic_write_json(store / "ngmix_ranges.json", {"chunks": w.graph.ngmix_chunks})
        elif kind == "tile_ngmix":
            _, tile, chunk_s = unit_id.split(":")
            k = int(chunk_s)
            tl = w._tile_local(tile)
            # Stale manifest must have been cleared before run!
            assert not (tl / "manifests" / f"tile_ngmix_{k}.json").exists()
            cdir = tl / "output" / f"run_sp_tile_ngmix_Ng{k}u"
            cdir.mkdir(parents=True, exist_ok=True)
            (cdir / f"chunk_{k}.fits").write_text(f"{tile}:{k}")
            wk.atomic_write_json(tl / "manifests" / f"tile_ngmix_{k}.json", {"status": "ok"})
            if self.kill_after_chunk is not None and k == self.kill_after_chunk:
                w._stop.set()
        elif kind == "tile_finalize":
            tile = unit_id.split(":")[1]
            tl = w._tile_local(tile)
            assert w._tile_stamps_local(tile).is_dir()
            for k in range(1, w.graph.ngmix_chunks + 1):
                assert (tl / "output" / f"run_sp_tile_ngmix_Ng{k}u" / f"chunk_{k}.fits").is_file()
            tp = w._tile_prod_local(tile)
            tp.mkdir(parents=True, exist_ok=True)
            (tp / f"final_cat-{tile}.hdf5").write_text(f"final:{tile}")
            wk.atomic_write_json(tp / "tile_make_cat.json", {"status": "ok"})
        return 0, 0.02, 0.02, 0.1, log_path


def test_mixed_width_workers_preemption_kill_and_rescheduled_vignets(tmp_path):
    """Covers mixed-width chunk consistency, SIGTERM preemption without failure,
    mid-ngmix kill + dead owner rescheduling tile_vignets cleanly, and tile_list lock."""
    tile_list = tmp_path / "tiles.txt"
    tile_list.write_text("254.289\n255.289\n")
    t2e = {"254.289": ["2086268", "2086585", "2086769"], "255.289": ["2086268", "2086585"]}
    run_dir = tmp_path / "run"
    prod_dir = tmp_path / "products"
    index_db = prod_dir / "index" / "run_index.sqlite"
    _make_index(index_db, t2e)
    cfg_path = _base_cfg(tmp_path, tile_list, run_dir, prod_dir, index_db)

    # 1. Preempted worker (width 16) sets campaign ngmix_chunks=16, gets SIGTERM on first exp:
    #    must record ZERO failures!
    ref_p: list[wk.PullWorker] = []
    rp = FakeSnakemakeRunner(ref_p, preempt_on_first_exp=True)
    wp = wk.PullWorker(cfg_path, cpus=16, mem_gb=64.0, gpus=0, local_root=tmp_path / "lp", poll_seconds=0.02, runner=rp, worker_id="w-preempt")
    ref_p.append(wp)
    assert wp.run() == 143
    assert wp.queue.scan_failures() == {}
    assert wp.graph is not None and wp.graph.ngmix_chunks == 16

    # 2. Worker 1 (width 24!) adopts campaign's 16 chunks, runs until chunk 1 of 255.289, then dies
    #    leaving a dead owner record (simulating SIGKILL).
    ref1: list[wk.PullWorker] = []
    r1 = FakeSnakemakeRunner(ref1, kill_after_chunk=1)
    w1 = wk.PullWorker(cfg_path, cpus=24, mem_gb=96.0, gpus=0, local_root=tmp_path / "l1", poll_seconds=0.02, runner=r1, worker_id="w1")
    ref1.append(w1)
    assert w1.run() == 143
    assert w1.graph is not None and w1.graph.ngmix_chunks == 16
    # Verify exp_cache skipped unused setools_runner and split weights.
    cdir = run_dir / "exp_cache" / "20" / "2086268" / "output"
    assert (cdir / "run_sp_exp_SxSePsf" / "psfex_runner" / "output" / "m.psf").is_file()
    assert not (cdir / "run_sp_exp_SxSePsf" / "setools_runner").exists()

    # Re-create dead owner + tile_vignets done on 255.289 to simulate hard SIGKILL
    # (while 254.289 tests graceful SIGTERM cleanup resetting tile_vignets).
    w1.queue.mark_done("tile_vignets:255.289", "dead-w1")
    wk.atomic_write_json(
        w1.queue.owners_dir / wk.task_filename("255.289"),
        {"tile": "255.289", "worker_id": "dead-w1", "host": "dead-host", "pid": 999999, "ts": time.time() - 500},
    )

    # 3. Worker 2 (width 8!) reaps dead owner -> reschedules tile_vignets:255.289 cleanly -> finishes both tiles!
    ref2: list[wk.PullWorker] = []
    r2 = FakeSnakemakeRunner(ref2)
    w2 = wk.PullWorker(cfg_path, cpus=8, mem_gb=64.0, gpus=0, local_root=tmp_path / "l2", poll_seconds=0.02, stale_seconds=0.1, runner=r2, worker_id="w2")
    ref2.append(w2)
    assert w2.run() == 0
    assert w2.graph is not None and w2.graph.ngmix_chunks == 16

    w1_exps = {u for u, _ in r1.calls if u.startswith("exp_prep:")}
    w2_exps = {u for u, _ in r2.calls if u.startswith("exp_prep:")}
    assert w1_exps.isdisjoint(w2_exps)
    w2_units = {u for u, _ in r2.calls}
    assert "tile_vignets:255.289" in w2_units
    assert "tile_ngmix:255.289:1" not in w2_units

    for t in ("254.289", "255.289"):
        assert (prod_dir / "tiles" / t[:2] / t / f"final_cat-{t}.hdf5").is_file()
        assert not (run_dir / "tiles" / t[:2] / t).exists()
    for e in ("2086268", "2086585", "2086769"):
        assert not (run_dir / "exp_cache" / e[:2] / e).exists()

    # 4. Changing tile_list on an existing campaign is refused loudly.
    tile_list.write_text("254.289\n255.289\n256.289\n")
    w3 = wk.PullWorker(cfg_path, cpus=4, mem_gb=32.0, gpus=0, local_root=tmp_path / "l3", runner=r2)
    with pytest.raises(ValueError, match="tile_list changed"):
        w3.prepare_campaign()


def test_two_concurrent_different_width_workers_share_one_queue(tmp_path):
    """Two live workers (8c and 16c) run concurrently against one shared queue:
    same chunk count, zero duplicate exposures, zero sibling stamp rebuilds, both exit 0."""
    tile_list = tmp_path / "tiles.txt"
    tiles = ["254.289", "255.289", "256.289", "257.289"]
    tile_list.write_text("\n".join(tiles) + "\n")
    t2e = {
        "254.289": ["e1", "e2", "e3"],
        "255.289": ["e2", "e3", "e4"],
        "256.289": ["e3", "e4", "e5"],
        "257.289": ["e4", "e5", "e6"],
    }
    run_dir = tmp_path / "run_multi"
    prod_dir = tmp_path / "prod_multi"
    index_db = prod_dir / "index" / "run_index.sqlite"
    _make_index(index_db, t2e)
    cfg_path = _base_cfg(tmp_path, tile_list, run_dir, prod_dir, index_db)

    ref_a: list[wk.PullWorker] = []
    ref_b: list[wk.PullWorker] = []
    ra = FakeSnakemakeRunner(ref_a)
    rb = FakeSnakemakeRunner(ref_b)
    wa = wk.PullWorker(cfg_path, cpus=8, mem_gb=64.0, gpus=0, local_root=tmp_path / "la", poll_seconds=0.02, runner=ra, worker_id="wa-8c")
    wb = wk.PullWorker(cfg_path, cpus=16, mem_gb=64.0, gpus=0, local_root=tmp_path / "lb", poll_seconds=0.02, runner=rb, worker_id="wb-16c")
    ref_a.append(wa)
    ref_b.append(wb)

    rcs: dict[str, int] = {}

    def _run(name: str, worker: wk.PullWorker) -> None:
        rcs[name] = worker.run()

    ta = threading.Thread(target=_run, args=("a", wa))
    tb = threading.Thread(target=_run, args=("b", wb))
    ta.start()
    tb.start()
    ta.join()
    tb.join()

    assert rcs == {"a": 0, "b": 0}
    assert wa.graph is not None and wb.graph is not None
    assert wa.graph.ngmix_chunks == wb.graph.ngmix_chunks

    # Every exposure ran exactly once across the two workers.
    exps_a = [u for u, _ in ra.calls if u.startswith("exp_prep:")]
    exps_b = [u for u, _ in rb.calls if u.startswith("exp_prep:")]
    assert len(exps_a) + len(exps_b) == 6
    assert set(exps_a).isdisjoint(set(exps_b))

    # Every tile_vignets ran exactly once (zero sibling stamp rebuilds!).
    vigs_a = [u for u, _ in ra.calls if u.startswith("tile_vignets:")]
    vigs_b = [u for u, _ in rb.calls if u.startswith("tile_vignets:")]
    assert len(vigs_a) + len(vigs_b) == 4
    assert set(vigs_a).isdisjoint(set(vigs_b))

    for t in tiles:
        assert (prod_dir / "tiles" / t[:2] / t / f"final_cat-{t}.hdf5").is_file()


def test_trillium_machine_tmp_reserve_and_auto_ngmix_mem(tmp_path):
    """Machine-entry shards.tmp_reserve_gb (e.g. Trillium 260 GB) and ngmix_backend=auto CPU budget."""
    cfg = {
        "machine": "trillium",
        "machines": {
            "trillium": {
                "shards": {"tmp_reserve_gb": 260},
                "gpu": {"tmp_reserve_gb": 80},
            }
        },
        "shards": {},
    }
    # 750 * 0.88 - 260 = 400.0 GB on CPU (even for ngmix_backend=jax); 580.0 GB on GPU.
    assert wk.allocation_mem_gb(cfg, 750.0, gpus=0) == 400.0
    assert wk.allocation_mem_gb({**cfg, "ngmix_backend": "jax"}, 750.0, gpus=0) == 400.0
    assert wk.allocation_mem_gb(cfg, 750.0, gpus=1) == 580.0

    tile_list = tmp_path / "tiles.txt"
    tile_list.write_text("254.289\n")
    cfg_path = _base_cfg(
        tmp_path,
        tile_list,
        tmp_path / "r",
        tmp_path / "p",
        tmp_path / "p/index/i.sqlite",
        ngmix_backend="auto",
    )
    w_cpu = wk.PullWorker(cfg_path, cpus=8, mem_gb=64.0, gpus=0, local_root=tmp_path / "lc")
    w_gpu = wk.PullWorker(cfg_path, cpus=8, mem_gb=64.0, gpus=1, local_root=tmp_path / "lg")
    assert w_cpu.ngmix_mem_gb < 2.5
    assert w_gpu.ngmix_mem_gb > 3.5


def test_jax_cpu_vignets_stage_stamps_and_no_owner_hang(tmp_path):
    """Under ngmix_backend=jax, a CPU worker cutting tile_vignets stages stamps with no CPU owner."""
    tile_list = tmp_path / "tiles.txt"
    tile_list.write_text("254.289\n")
    run_dir = tmp_path / "run_jax"
    prod_dir = tmp_path / "prod_jax"
    index_db = prod_dir / "index" / "run_index.sqlite"
    _make_index(index_db, {"254.289": ["e1"]})
    cfg_path = _base_cfg(
        tmp_path, tile_list, run_dir, prod_dir, index_db, ngmix_backend="jax", ngmix_chunks=2
    )
    # Step 1: CPU worker runs prep, detect, tractor, vignets (cannot run ngmix).
    ref_cpu: list[wk.PullWorker] = []
    r_cpu = FakeSnakemakeRunner(ref_cpu)
    w_cpu = wk.PullWorker(
        cfg_path, cpus=8, mem_gb=64.0, gpus=0, local_root=tmp_path / "lcpu",
        poll_seconds=0.02, runner=r_cpu, worker_id="w-cpu",
    )
    ref_cpu.append(w_cpu)

    def _stop_after_vignets():
        for _ in range(200):
            if "tile_vignets:254.289" in w_cpu.queue.scan_done():
                w_cpu._stop.set()
                return
            time.sleep(0.02)

    t = threading.Thread(target=_stop_after_vignets)
    t.start()
    rc_cpu = w_cpu.run()
    t.join()
    assert rc_cpu == 143
    assert "254.289" not in w_cpu.queue.scan_owners()
    assert w_cpu._tile_stamps_shared("254.289").is_dir()

    # Step 2: GPU worker arrives later and finishes ngmix + finalize cleanly.
    ref_gpu: list[wk.PullWorker] = []
    r_gpu = FakeSnakemakeRunner(ref_gpu)
    w_gpu = wk.PullWorker(
        cfg_path, cpus=8, mem_gb=64.0, gpus=1, local_root=tmp_path / "lgpu",
        poll_seconds=0.02, runner=r_gpu, worker_id="w-gpu",
    )
    ref_gpu.append(w_gpu)
    assert w_gpu.run() == 0
    assert (prod_dir / "tiles" / "25" / "254.289" / "final_cat-254.289.hdf5").is_file()


def test_retry_failed_rebuilds_reclaimed_exposure_and_empty_tile_list_stable(tmp_path):
    """--retry-failed re-runs reclaimed exposures; zero-exposure tiles do not trip tile_list check."""
    tile_list = tmp_path / "tiles.txt"
    tile_list.write_text("254.289\n999.999\n")  # 999.999 has no exposures in index_db
    run_dir = tmp_path / "run_rf"
    prod_dir = tmp_path / "prod_rf"
    index_db = prod_dir / "index" / "run_index.sqlite"
    _make_index(index_db, {"254.289": ["e1"], "999.999": []})
    cfg_path = _base_cfg(tmp_path, tile_list, run_dir, prod_dir, index_db, ngmix_chunks=2)

    # First run: tile_detect fails permanently, reclaiming e1 and clearing done/exp_prep:e1.
    ref1: list[wk.PullWorker] = []
    r1 = FakeSnakemakeRunner(ref1, fail_units={"tile_detect:254.289"})
    w1 = wk.PullWorker(
        cfg_path, cpus=8, mem_gb=64.0, gpus=0, local_root=tmp_path / "l1",
        poll_seconds=0.02, runner=r1, worker_id="w1",
    )
    ref1.append(w1)
    assert w1.run() == 1
    assert "exp_prep:e1" not in w1.queue.scan_done()

    # Second run with --retry-failed: requested_tiles matches (despite 999.999 dropped),
    # exp_prep:e1 re-runs cleanly, and the tile completes.
    ref2: list[wk.PullWorker] = []
    r2 = FakeSnakemakeRunner(ref2)
    w2 = wk.PullWorker(
        cfg_path, cpus=8, mem_gb=64.0, gpus=0, local_root=tmp_path / "l2",
        poll_seconds=0.02, retry_failed=True, runner=r2, worker_id="w2",
    )
    ref2.append(w2)
    assert w2.run() == 0
    assert any(u == "exp_prep:e1" for u, _ in r2.calls)
    assert (prod_dir / "tiles" / "25" / "254.289" / "final_cat-254.289.hdf5").is_file()


def test_preempted_campaign_finalize_returns_143(tmp_path):
    """A SIGTERM during campaign_finalize exits 143 rather than 0."""
    tile_list = tmp_path / "tiles.txt"
    tile_list.write_text("254.289\n")
    run_dir = tmp_path / "run_pf"
    prod_dir = tmp_path / "prod_pf"
    index_db = prod_dir / "index" / "run_index.sqlite"
    _make_index(index_db, {"254.289": ["e1"]})
    cfg_path = _base_cfg(tmp_path, tile_list, run_dir, prod_dir, index_db, ngmix_chunks=1)

    ref: list[wk.PullWorker] = []
    r = FakeSnakemakeRunner(ref)
    w = wk.PullWorker(
        cfg_path, cpus=4, mem_gb=64.0, gpus=0, local_root=tmp_path / "lpf",
        poll_seconds=0.02, runner=r, worker_id="w-pf",
    )
    ref.append(w)

    orig_fin = w._run_campaign_finalize

    def _preempted_fin() -> bool:
        w._stop.set()
        return False

    w._run_campaign_finalize = _preempted_fin  # type: ignore[method-assign]
    assert w.run() == 143
    assert orig_fin is not None


def test_retry_failed_after_ngmix_waits_for_reclaimed_exposure(tmp_path):
    """--retry-failed after a post-detect failure waits for reclaimed exp_prep before tile_vignets."""
    tile_list = tmp_path / "tiles.txt"
    tile_list.write_text("254.289\n")
    run_dir = tmp_path / "run_rf_ng"
    prod_dir = tmp_path / "prod_rf_ng"
    index_db = prod_dir / "index" / "run_index.sqlite"
    _make_index(index_db, {"254.289": ["e1"]})
    cfg_path = _base_cfg(tmp_path, tile_list, run_dir, prod_dir, index_db, ngmix_chunks=2)

    ref1: list[wk.PullWorker] = []
    r1 = FakeSnakemakeRunner(ref1, fail_units={"tile_ngmix:254.289:1"})
    w1 = wk.PullWorker(
        cfg_path, cpus=8, mem_gb=64.0, gpus=0, local_root=tmp_path / "l1",
        poll_seconds=0.02, runner=r1, worker_id="w1",
    )
    ref1.append(w1)
    assert w1.run() == 1
    assert "exp_prep:e1" not in w1.queue.scan_done()

    # Retry with a slow exp_prep: tile_vignets must wait until exp_prep:e1 finishes rebuilding.
    ref2: list[wk.PullWorker] = []
    r2 = FakeSnakemakeRunner(ref2, exp_delay_s=0.15)
    w2 = wk.PullWorker(
        cfg_path, cpus=8, mem_gb=64.0, gpus=0, local_root=tmp_path / "l2",
        poll_seconds=0.02, retry_failed=True, runner=r2, worker_id="w2",
    )
    ref2.append(w2)
    assert w2.run() == 0
    call_ids = [u for u, _ in r2.calls]
    assert "exp_prep:e1" in call_ids and "tile_vignets:254.289" in call_ids
    assert call_ids.index("exp_prep:e1") < call_ids.index("tile_vignets:254.289")
    assert (prod_dir / "tiles" / "25" / "254.289" / "final_cat-254.289.hdf5").is_file()


def test_exp_persist_manifest_relocates_local_tar_path_to_shared_products(tmp_path):
    """Published exp_persist.json and exp_maps.json point to shared products_dir, not worker local_root."""
    tile_list = tmp_path / "tiles.txt"
    tile_list.write_text("254.289\n")
    run_dir = tmp_path / "run_reloc"
    prod_dir = tmp_path / "prod_reloc"
    index_db = prod_dir / "index" / "run_index.sqlite"
    _make_index(index_db, {"254.289": ["2086585"]})
    cfg_path = _base_cfg(tmp_path, tile_list, run_dir, prod_dir, index_db, ngmix_chunks=1)

    w = wk.PullWorker(
        cfg_path, cpus=4, mem_gb=32.0, gpus=0, local_root=tmp_path / "w1_scratch", worker_id="w1"
    )
    eprod = w._exp_prod_local("2086585")
    (eprod / "manifests").mkdir(parents=True, exist_ok=True)
    (eprod / "psf").mkdir(parents=True, exist_ok=True)
    (eprod / "maps").mkdir(parents=True, exist_ok=True)
    (eprod / "psf" / "2086585.tar").write_bytes(b"tar")
    (eprod / "maps" / "maps-2086585.hsp").write_bytes(b"hsp")
    wk.atomic_write_json(
        eprod / "manifests" / "exp_persist.json",
        {"stage": "exp_persist", "tar": str(eprod / "psf" / "2086585.tar")},
    )
    wk.atomic_write_json(
        eprod / "manifests" / "exp_maps.json",
        {"stage": "exp_maps", "fragment": str(eprod / "maps" / "maps-2086585.hsp")},
    )

    w._relocate_exp_product_manifests(eprod)
    wk.publish_dir_atomic(eprod, w._exp_prod_shared("2086585"), replace_existing=True)

    pers = json.loads((w._exp_prod_shared("2086585") / "manifests" / "exp_persist.json").read_text())
    maps = json.loads((w._exp_prod_shared("2086585") / "manifests" / "exp_maps.json").read_text())
    assert pers["tar"] == str(prod_dir / "exp" / "20" / "2086585" / "psf" / "2086585.tar")
    assert maps["fragment"] == str(prod_dir / "exp" / "20" / "2086585" / "maps" / "maps-2086585.hsp")
    assert Path(pers["tar"]).is_file() and Path(maps["fragment"]).is_file()


@pytest.mark.parametrize("selection", ["star_selection", "star_selection_hsm_gaia_all"])
def test_an_exposure_unit_may_fetch_the_gaia_stars_its_psf_fit_reads(tmp_path, selection):
    tile_list = tmp_path / "tiles.txt"
    tile_list.write_text("254.289\n")
    index_db = tmp_path / "prod" / "index" / "run_index.sqlite"
    _make_index(index_db, {"254.289": ["2086268"]})
    cfg_path = _base_cfg(tmp_path, tile_list, tmp_path / "run", tmp_path / "prod", index_db,
                         psf_star_selection=selection, gaia_binary_cat="")
    ref: list[wk.PullWorker] = []
    runner = FakeSnakemakeRunner(ref)
    ref.append(wk.PullWorker(cfg_path, cpus=8, mem_gb=64.0, gpus=0, local_root=tmp_path / "l",
                             poll_seconds=0.02, runner=runner, worker_id="w"))
    assert ref[0].run() == 0
    rules = dict(runner.calls)["exp_prep:2086268"]
    assert ("exp_gaia_stars" in rules) is (selection != "star_selection")


@pytest.mark.parametrize("prior, mem_gb, checks", [("stack5", 12.0, 1), ("fp_global", 6.0, 0)])
def test_pixel_psf_exposures_claim_12_gb_and_need_jax(tmp_path, monkeypatch, prior, mem_gb, checks):
    """An exposure whose PSF is fitted without PSFEx claims the memory that fit
    takes, and the worker checks that the unpacked image imports JAX."""
    tiles = tmp_path / "tiles.txt"
    tiles.write_text("254.289\n")
    index_db = tmp_path / "products" / "run_index.sqlite"
    _make_index(index_db, {"254.289": ["2086268"]})
    cfg = _base_cfg(tmp_path, tiles, tmp_path / "run", tmp_path / "products", index_db,
                    psf_model="psfex", psfex_reg_prior=prior)
    claimed = []

    class Runner(FakeSnakemakeRunner):
        def run_targets(self, unit_id, targets, **kw):
            claimed.append((unit_id, kw["mem_gb"]))
            return super().run_targets(unit_id, targets, **kw)

    ref: list[wk.PullWorker] = []
    worker = wk.PullWorker(cfg, cpus=8, mem_gb=64.0, gpus=0, local_root=tmp_path / "local",
                           poll_seconds=0.02, runner=Runner(ref, preempt_on_first_exp=True))
    ref.append(worker)
    assert worker.run() == 143
    assert claimed == [("exp_prep:2086268", mem_gb)]

    image, checked = tmp_path / "image", []
    monkeypatch.setattr(wk._container, "resolve_image", lambda *_: ("shapepipe.sif", "sif"))
    monkeypatch.setattr(wk, "unpack_image_sandbox", lambda *_: image)
    monkeypatch.setattr(wk, "prepare_code_snapshot", lambda dest, *_, **__: dest)
    monkeypatch.setattr(wk.shutil, "which", lambda name: f"/bin/{name}")
    monkeypatch.setattr(wk._alloc, "check_jax", lambda cfg, sandbox, env: checked.append(sandbox))
    monkeypatch.setenv("SP_SANDBOX", "")
    worker._ensure_base_env()
    assert checked == [str(image)] * checks
