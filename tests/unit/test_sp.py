"""The launcher, workflow/bin/sp, on stand-in programs."""

import os
import re
import resource
import subprocess
import sys
from pathlib import Path

import pytest

SP = Path(__file__).resolve().parents[2] / "workflow" / "bin" / "sp"


@pytest.fixture
def sp(tmp_path):
    """Run sp with a python that prints what it is given, in an environment it finds."""
    snakemake = SP.read_text().split("\nSNAKEMAKE=")[1].split()[0].replace("==", "-")
    programs = tmp_path / ".cache" / "shapepipe" / snakemake / "bin"
    programs.mkdir(parents=True)
    (programs / "activate").touch()
    for name, body in (("apptainer", ""), ("snakemake", ""), ("python", """
echo "$(basename "$1") ${*:2}"; echo "${SLURM_TMPDIR:-}"; ulimit -Su; ulimit -Hu""")):
        (programs / name).write_text(f"#!/bin/bash\n{body}\n")
        (programs / name).chmod(0o755)
    (tmp_path / "run.yaml").write_text("run: r\n")

    def run(*args, limit=None, **env):
        kept = {k: v for k, v in os.environ.items() if not k.startswith(("SLURM", "SP_"))}
        return subprocess.run(
            [SP, *args], cwd=tmp_path, capture_output=True, text=True,
            env={**kept, "PATH": f"{programs}:{os.environ['PATH']}",
                 "HOME": str(tmp_path), **env},
            preexec_fn=limit)
    return run


def test_each_verb_reaches_its_script(sp, tmp_path):
    config = f"{tmp_path.resolve()}/run.yaml"
    for args, called in (
            (("run", "-c", "run.yaml", "-n"), f"allocation.py {config} -n"),
            (("status", "-c", "run.yaml", "-v"), f"shards.py status {config} -v"),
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


@pytest.mark.skipif(not (SP.parents[2] / ".github").exists(), reason="the image holds no .github")
def test_the_image_is_that_of_the_checkouts_environment(tmp_path):
    """CI tags it by the same sum (.github/workflows/deploy-image.yml)."""
    sys.path.insert(0, str(SP.parents[1] / "scripts"))
    import container
    repo = SP.parents[2]
    line = next(l for l in (repo / ".github/workflows/deploy-image.yml").read_text().splitlines()
                if "tag=env-" in l)
    out = tmp_path / "out"
    subprocess.run(["bash", "-c", line.split("run: ")[1]], cwd=repo, check=True,
                   env={**os.environ, "GITHUB_OUTPUT": str(out)})
    assert out.read_text() == f"tag={container.tag()}\n"


def test_the_snakefile_imports_nothing_snakemakes_environment_lacks():
    """It is read outside the image, where there is no numpy."""
    scripts = SP.parents[1] / "scripts"
    here = re.findall(r"^(?:import|from) (\w+)", (SP.parents[1] / "Snakefile").read_text(), re.M)
    code = "import sys; sys.modules['numpy'] = None; import " + ", ".join(
        name for name in here if (scripts / f"{name}.py").exists())
    subprocess.run([sys.executable, "-c", code], cwd=scripts, check=True)
