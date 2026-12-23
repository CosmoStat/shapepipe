"""Regression tests for the three workflow defects tracked in #958."""

import json
import os
import stat
import subprocess
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = REPO_ROOT / "workflow" / "scripts"
SP_BIN = REPO_ROOT / "workflow" / "bin" / "sp"


def _make_stub(path: Path, body: str) -> None:
    path.write_text(f"#!/usr/bin/env bash\n{body}\n")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)


def _sp_env(tmp_path: Path):
    """Minimal fake toolchain + run config so workflow/bin/sp executes offline."""
    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    _make_stub(fake_bin / "apptainer", "exit 0")
    log = tmp_path / "snakemake_calls.log"
    _make_stub(
        fake_bin / "snakemake",
        f'printf "CFG=%s ARGS=%s\\n" "${{SP_RUN_CONFIG:-}}" "$*" >> "{log}"\nexit 0',
    )

    run_dir = tmp_path / "run"
    state_dir = tmp_path / "state"
    cfg = tmp_path / "run_config.yaml"
    cfg.write_text(
        f"run: test958\n"
        f"outputs:\n"
        f"  run_dir: {run_dir}\n"
        f"  index_db: {tmp_path / 'index.sqlite'}\n"
    )
    env = os.environ.copy()
    env["PATH"] = f"{fake_bin}:{Path(sys.executable).parent}:{env['PATH']}"
    env["SP_PROFILE"] = "nibi"
    env["SP_SNAKEMAKE_ENV"] = str(tmp_path / "nonexistent-venv")
    env["SP_STATE_DIR"] = str(state_dir)
    return env, cfg, state_dir, log


def test_sp_run_refuses_snapshot_refresh_when_locked(tmp_path):
    """A second ``sp run`` against a locked campaign exits non-zero without touching the snapshot."""
    env, cfg, state_dir, log = _sp_env(tmp_path)
    snapshot = state_dir / "code"
    sentinel = snapshot / "sentinel.txt"
    snapshot.mkdir(parents=True)
    sentinel.write_text("live-campaign-code\n")
    locks = state_dir / ".snakemake" / "locks"
    locks.mkdir(parents=True)
    (locks / "0.input.lock").write_text("locked\n")

    proc = subprocess.run(
        [str(SP_BIN), "run", "-c", str(cfg)],
        env=env, capture_output=True, text=True,
    )
    assert proc.returncode != 0
    assert "locked" in proc.stderr.lower()
    assert sentinel.read_text() == "live-campaign-code\n"
    assert not log.exists()


def test_sp_run_dry_run_previews_live_checkout_without_refreshing_snapshot(tmp_path):
    """``sp run -n`` leaves an existing snapshot untouched and previews checkout + external config."""
    env, cfg, state_dir, log = _sp_env(tmp_path)
    snapshot = state_dir / "code"
    (snapshot / "workflow").mkdir(parents=True)
    (snapshot / "workflow" / "Snakefile").write_text("# stale snapshot\n")
    (snapshot / "run_config.yaml").write_text("run: stale\n")
    sentinel = snapshot / "sentinel.txt"
    sentinel.write_text("untouched\n")

    for flag in ("-n", "--dry-run", "-np"):
        log.unlink(missing_ok=True)
        proc = subprocess.run(
            [str(SP_BIN), "run", "-c", str(cfg), flag],
            env=env, capture_output=True, text=True,
        )
        assert proc.returncode == 0, proc.stderr
        assert sentinel.read_text() == "untouched\n"
        calls = log.read_text().splitlines()
        assert len(calls) == 2
        for line in calls:
            assert f"CFG={cfg.resolve()}" in line
            assert f"--snakefile {REPO_ROOT / 'workflow' / 'Snakefile'}" in line
            assert str(snapshot) not in line


def test_sp_run_in_allocation_binds_input_directories(tmp_path):
    """Input images on the node's own disk are visible in the container."""
    env, cfg, state_dir, _ = _sp_env(tmp_path)
    images, alloc = tmp_path / "images", tmp_path / "alloc"
    images.mkdir(), alloc.mkdir()
    cfg.write_text(cfg.read_text() + f"inputs:\n  tiles: {images}\n  exposures: {tmp_path / 'absent'}\n")
    env["SP_ALLOCATION_ROOT"] = str(alloc)
    proc = subprocess.run([str(SP_BIN), "run", "-c", str(cfg)], env=env, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    profile = (state_dir / "code/profiles/nibi/config.yaml").read_text()
    args = next(line for line in profile.splitlines() if line.startswith("apptainer-args:"))
    assert f"--bind {alloc} --bind {images}" in args
    assert "absent" not in args


def test_clean_exposure_preserves_prior_tombstone_manifests(tmp_path):
    """Re-cleaning an already reclaimed exposure merges into its prior tombstone."""
    exp_dir = tmp_path / "exp" / "2605805"
    mdir = exp_dir / "manifests"
    mdir.mkdir(parents=True)
    (mdir / "exp_psf.json").write_text(json.dumps({"stage": "exp_psf", "status": "complete"}))
    tombstone = exp_dir / "cleaned.json"

    cmd = [
        sys.executable, str(SCRIPTS / "clean_exposure.py"),
        "--exp-dir", str(exp_dir), "--exp", "2605805",
        "--tombstone", str(tombstone), "--consumers", "210.282",
    ]
    first = subprocess.run(cmd, capture_output=True, text=True)
    assert first.returncode == 0, first.stderr
    assert not mdir.exists()

    # Re-clean with no live manifests on disk (e.g. consumer set expanded).
    second = subprocess.run(
        [*cmd[:-1], "210.282,211.282"], capture_output=True, text=True,
    )
    assert second.returncode == 0, second.stderr
    record = json.loads(tombstone.read_text())
    assert record["consumers"] == ["210.282", "211.282"]
    assert record["manifests"] == {
        "exp_psf": {"stage": "exp_psf", "status": "complete"}
    }


def test_completeness_rejects_missing_run_dir_and_unset_sp_run(tmp_path):
    """completeness.py exits 2 when neither --run-dir nor SP_RUN is provided."""
    env = os.environ.copy()
    env.pop("SP_RUN", None)
    for extra in ([], ["--run-dir", ""]):
        proc = subprocess.run(
            [
                sys.executable, str(SCRIPTS / "completeness.py"),
                "check", "exp_psf", str(tmp_path / "m.json"),
                "--log", str(tmp_path / "m.log"),
                *extra,
            ],
            env=env, capture_output=True, text=True,
        )
        assert proc.returncode == 2
        assert "FATAL" in proc.stderr
