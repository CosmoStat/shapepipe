"""The launcher, workflow/bin/sp, on stand-in programs."""

import os
import resource
import subprocess
from pathlib import Path

import pytest

SP = Path(__file__).resolve().parents[2] / "workflow" / "bin" / "sp"


@pytest.fixture
def sp(tmp_path):
    """Run sp with a python that prints what it is given."""
    programs = tmp_path / "bin"
    programs.mkdir()
    for name, body in (("apptainer", ""), ("python", """
echo "$(basename "$1") ${*:2}"; echo "${SLURM_TMPDIR:-}"; ulimit -Su; ulimit -Hu""")):
        (programs / name).write_text(f"#!/bin/bash\n{body}\n")
        (programs / name).chmod(0o755)
    (tmp_path / "run.yaml").write_text("run: r\n")

    def run(*args, limit=None, **env):
        kept = {k: v for k, v in os.environ.items() if not k.startswith(("SLURM", "SP_"))}
        return subprocess.run(
            [SP, *args], cwd=tmp_path, capture_output=True, text=True,
            env={**kept, "PATH": f"{programs}:{os.environ['PATH']}", **env},
            preexec_fn=limit)
    return run


def test_each_verb_reaches_its_script(sp, tmp_path):
    config = f"{tmp_path.resolve()}/run.yaml"
    for args, called in (
            (("run", "-c", "run.yaml", "--in-allocation", "-n"), f"allocation.py {config} -n"),
            (("stream", "-c", "run.yaml", "--jobs", "4"), f"shards.py stream {config} --jobs 4"),
            (("container", "exec", "python", "-c", "1"), "container.py exec python -c 1")):
        res = sp(*args)
        assert res.stdout.splitlines()[0] == called, res.stderr
    assert sp("stream").returncode == 2
    assert sp("submit", "-c", "run.yaml").returncode == 2


def test_a_job_works_in_its_own_directory_on_the_node(sp):
    """Where Slurm does not name one, and nowhere outside a job."""
    for env, where in (({}, ""), ({"SLURM_JOB_ID": "12"}, "/scratch/someone/12"),
                       ({"SLURM_JOB_ID": "12", "SLURM_TMPDIR": "/mine"}, "/mine")):
        assert sp("run", "-c", "run.yaml", USER="someone", **env).stdout.splitlines()[1] == where


def test_sp_runs_where_the_user_is_over_the_soft_process_limit(sp):
    """sp raises the limit before it forks, so other jobs' threads on the node
    do not stop it."""
    hard = resource.getrlimit(resource.RLIMIT_NPROC)[1]
    res = sp("status", "-c", "run.yaml",
             limit=lambda: resource.setrlimit(resource.RLIMIT_NPROC, (1, hard)))
    soft, limit = res.stdout.splitlines()[2:]
    assert soft == limit, res.stderr
