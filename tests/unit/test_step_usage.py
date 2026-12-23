"""What a campaign records of the CPU, memory and threads of its steps."""

import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "scripts"))
import allocation  # noqa: E402
import step_usage  # noqa: E402

RUN = "/scratch/j/work"


@pytest.mark.parametrize("command, step", [
    (f"export SP_RUN='{RUN}/exp/22/2243881'\nshapepipe_run\npython /c/workflow/scripts/"
     f"completeness.py check exp_split {RUN}/exp/22/2243881/manifests/exp_split.json --log x",
     ("exp_split", "2243881")),
    (f"python /c/workflow/scripts/ngmix_range.py --read x\npython /c/workflow/scripts/"
     f"completeness.py check tile_ngmix {RUN}/tiles/12/123.220/manifests/tile_ngmix_7.json --log x",
     ("tile_ngmix", "123.220/7")),
    (f"export SP_RUN='{RUN}/tiles/12/123.220'\n" 'printf \'{"stage":"tile_tractor"}\'',
     ("tile_tractor", "123.220")),
    ("python /c/workflow/scripts/merge_star_cat.py --output x", ("merge_star_cat", "")),
    ("sleep 1", None),
])
def test_a_step_is_named_by_its_shell(command, step):
    assert step_usage.step_of(["/usr/bin/bash", "-c", command, ""]) == step
    assert step_usage.step_of(["python", "-c", command, ""]) is None


BURN = """
import sys, time
block = bytearray(int(sys.argv[1]) << 20)
end = time.process_time() + float(sys.argv[2])
while time.process_time() < end: pass
time.sleep(float(sys.argv[3]))
"""


def test_a_step_is_charged_its_whole_process_tree(tmp_path):
    """Children that have exited count, and so do live ones; two steps that run
    at once are told apart."""
    burn = tmp_path / "burn.py"
    burn.write_text(BURN)

    def shell(rule, unit, *burns):
        return ["bash", "-c", "; ".join(
            f"{sys.executable} {burn} {b}" for b in burns)
            + f"; : completeness.py check {rule} {RUN}/exp/22/{unit}/manifests/{rule}.json"]

    steps = [shell("exp_split", "2243881", "1 0.5 0", "120 0.1 1"),
             shell("exp_psf", "2243882", "1 0.1 0.8")]
    root = subprocess.Popen([sys.executable, "-c", (
        "import subprocess\n"
        f"for p in [subprocess.Popen(s) for s in {steps!r}]: p.wait()")])
    usage = step_usage.StepUsage(root.pid)
    while root.poll() is None:
        usage.sample()
        time.sleep(0.1)
    rows = {row["rule"]: row for row in usage.steps.values()}
    assert {r: row["unit"] for r, row in rows.items()} == {
        "exp_split": "2243881", "exp_psf": "2243882"}
    assert rows["exp_split"]["cpu_s"] >= 0.55
    assert 0.08 <= rows["exp_psf"]["cpu_s"] < 0.5
    assert rows["exp_split"]["peak_mem_mb"] > 115 > 60 > rows["exp_psf"]["peak_mem_mb"]
    assert usage.peak_mem_mb >= rows["exp_split"]["peak_mem_mb"]

    out = tmp_path / "steps.tsv"
    usage.write(out)
    usage.write(out)   # the second job of a split shard
    header, *lines = out.read_text().splitlines()
    assert tuple(header.split("\t")) == step_usage.COLUMNS
    assert len(lines) == 4


def test_a_run_reports_how_busy_its_cores_were(tmp_path):
    """STATUS.json gets the CPU time Slurm would bill, over what was held."""
    command = [sys.executable, "-c", (
        "import subprocess, sys\n"
        "burn = 'import time\\nwhile time.process_time() < 2.5: pass'\n"
        "subprocess.run(['bash', '-c', f'{sys.executable} -c \"{burn}\"; '\n"
        f"    ': completeness.py check exp_split {RUN}/exp/22/2243881/m.json'])")]
    status = {"partial": False, "cores": 2}
    assert allocation._run_snakemake_pass(tmp_path, dict(os.environ), command, status) == 0
    assert status["cpu_s"] in (2, 3)
    assert 0.2 < status["busy"] < 0.55
    assert 0.3 < status["accounted"] <= 1
    assert (tmp_path / "steps.tsv").read_text().count("exp_split\t2243881") == 1
