"""Regression tests for the three workflow defects tracked in #958."""

import json
import os
import resource
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import yaml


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
    exposures = tmp_path / "run/tiles/25/254.289/output/exp_numbers-254-289.txt"
    exposures.parent.mkdir(parents=True)
    exposures.touch()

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


def test_a_dry_run_of_a_new_campaign_plans_what_can_be_known(tmp_path):
    """Before any exposure list is written it plans the prepare phase, says why it
    stops there, and succeeds; a real run goes on to the compute phase."""
    env, cfg, _, log = _sp_env(tmp_path)

    def run(*flags):
        log.unlink(missing_ok=True)
        proc = subprocess.run([str(SP_BIN), "run", "-c", str(cfg), *flags],
                              env=env, capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr
        return proc.stderr, log.read_text().splitlines()

    said, calls = run("-n")
    assert "--until tile_find_exposures" in said
    assert len(calls) == 1 and "prepare_all_tiles" in calls[0]
    said, calls = run()
    assert len(calls) == 2 and "planned up to" not in said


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


def test_the_cores_of_an_allocation_limit_what_runs_in_it(tmp_path):
    """Snakemake ignores --cores where the profile sets `jobs:`, which caps the
    submissions of a run of one Slurm job per rule."""
    env, cfg, state_dir, _ = _sp_env(tmp_path)
    alloc = tmp_path / "alloc"
    alloc.mkdir()
    cfg.write_text(cfg.read_text() + f"tile_store_root: {tmp_path / 'store'}\n")
    for root, limited in (("", False), (str(alloc), True)):
        env["SP_ALLOCATION_ROOT"] = root
        for profile in (REPO_ROOT / "profiles").iterdir():
            env["SP_PROFILE"] = profile.name
            proc = subprocess.run([str(SP_BIN), "run", "-c", str(cfg)], env=env,
                                  capture_output=True, text=True)
            assert proc.returncode == 0, proc.stderr
            ran = yaml.safe_load(
                (state_dir / "code/profiles" / profile.name / "config.yaml").read_text())
            assert ("jobs" not in ran) is limited
            assert ran["keep-going"] is True


def test_sp_on_candide_works_in_the_jobs_scratch(tmp_path):
    """In a candide job, SLURM_TMPDIR and TMPDIR are the job's own directory, or
    the one the caller names."""
    env, cfg, _, _ = _sp_env(tmp_path)
    _make_stub(tmp_path / "bin" / "python", 'echo "$SLURM_TMPDIR $TMPDIR $APPTAINERENV_TMPDIR"')
    env.update(SP_PROFILE="candide", USER="someone", SLURM_JOB_ID="12")
    for name in ("SLURM_TMPDIR", "SP_ALLOCATION_ROOT"):
        env.pop(name, None)
    for given, want in (({}, "/scratch/someone/12"), ({"SLURM_TMPDIR": "/mine"}, "/mine")):
        proc = subprocess.run(
            [str(SP_BIN), "run", "--in-allocation", "-c", str(cfg)],
            env={**env, **given}, capture_output=True, text=True)
        assert proc.stdout.split() == [want] * 3, proc.stderr


def test_sp_picks_profile_from_run_config_machine(tmp_path):
    """Without SP_PROFILE, `workflow/bin/sp` takes its profile from `machine:`
    in the run config and exports SP_PROFILE for child processes."""
    env, cfg, _, log = _sp_env(tmp_path)
    env.pop("SP_PROFILE", None)
    env.pop("SLURM_JOB_ID", None)
    cfg.write_text(cfg.read_text() + f"machine: candide\ntile_store_root: {tmp_path / 'store'}\n")
    _make_stub(
        tmp_path / "bin" / "snakemake",
        f'printf "PROF=%s ARGS=%s\\n" "${{SP_PROFILE:-}}" "$*" >> "{log}"\nexit 0',
    )
    proc = subprocess.run(
        [str(SP_BIN), "run", "-c", str(cfg)], env=env, capture_output=True, text=True
    )
    assert proc.returncode == 0, proc.stderr
    calls = log.read_text().splitlines()
    assert len(calls) == 2
    for line in calls:
        assert "PROF=candide" in line
        assert "/profiles/candide" in line


def test_sp_drops_stale_slurm_tmpdir_outside_a_job(tmp_path):
    """A submitting shell outside Slurm never hands a stale SLURM_TMPDIR to a job."""
    env, cfg, _, log = _sp_env(tmp_path)
    env.pop("SLURM_JOB_ID", None)
    env["SLURM_TMPDIR"] = "/scratch/someone/stale_old_job"
    _make_stub(
        tmp_path / "bin" / "snakemake",
        f'printf "STMP=%s\\n" "${{SLURM_TMPDIR:-}}" >> "{log}"\nexit 0',
    )
    proc = subprocess.run(
        [str(SP_BIN), "run", "-c", str(cfg)], env=env, capture_output=True, text=True
    )
    assert proc.returncode == 0, proc.stderr
    assert log.read_text().splitlines() == ["STMP=", "STMP="]


def test_sp_runs_where_the_user_is_over_the_soft_process_limit(tmp_path):
    """sp raises the limit before it forks, so other jobs' threads on the node
    do not stop it."""
    env, cfg, _, _ = _sp_env(tmp_path)
    _make_stub(tmp_path / "bin" / "python", "ulimit -Su; ulimit -Hu")
    hard = resource.getrlimit(resource.RLIMIT_NPROC)[1]
    proc = subprocess.run(
        [str(SP_BIN), "status", "-c", str(cfg)], env=env, capture_output=True, text=True,
        preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_NPROC, (1, hard)))
    assert proc.returncode == 0, proc.stderr
    soft, limit = proc.stdout.split()
    assert soft == limit


def test_sp_run_creates_and_binds_the_profiles_tile_store(tmp_path):
    """Unset, tile_store_root is the profile's own store for whoever runs: `sp run`
    creates it and spells its path out, and a run config's root replaces it."""
    env, cfg, state_dir, _ = _sp_env(tmp_path)
    repo = tmp_path / "repo"
    for name in ("workflow", "profiles"):
        shutil.copytree(REPO_ROOT / name, repo / name, symlinks=True)
    for name in ("src", "scripts", "example"):
        (repo / name).symlink_to(REPO_ROOT / name)
    profile = repo / "profiles" / "candide" / "config.yaml"
    profile.write_text(profile.read_text().replace(
        "--bind /n23data1/$USER/", f"--bind {tmp_path}/$USER/"))
    env.update(SP_PROFILE="candide", USER="someone")
    own = tmp_path / "someone" / "unions-pipeline" / "tilestore"

    def bound():
        proc = subprocess.run([str(repo / "workflow/bin/sp"), "run", "-c", str(cfg)],
                              env=env, capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr
        args = yaml.safe_load(
            (state_dir / "code/profiles/candide/config.yaml").read_text())["apptainer-args"]
        return [a for a in args.split() if a.endswith(":/local/scratch")]

    assert bound() == [f"{own}:/local/scratch"]
    assert own.is_dir()
    cfg.write_text(cfg.read_text() + f"tile_store_root: {tmp_path / 'mine'}\n")
    assert bound() == [f"{tmp_path / 'mine'}:/local/scratch"]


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
