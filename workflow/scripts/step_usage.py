"""CPU time, peak memory and threads of every step of a running campaign.

`sp run --in-allocation` samples the processes below Snakemake while it waits for
them, and publishes one row per step in logs/steps.tsv:

    rule, unit     the step, read from its shell's command line; the shape fit's unit
                   is <tile>/<piece>. A rule without a completeness check goes by the
                   name of the workflow script it runs
    start_s        unix time at which its shell started
    wall_s         from there to the last sample that saw it
    cpu_s          user and system time of its processes, those that have exited included
    peak_mem_mb    the largest sum of their proportional set sizes, which counts a page
                   shared by several workers once
    peak_threads   the largest number of threads they had at once

Work done after a step's last sample is missed: a second or so per step.
"""

import os
import re
import time

TICK = os.sysconf("SC_CLK_TCK")
COLUMNS = ("rule", "unit", "start_s", "wall_s", "cpu_s", "peak_mem_mb", "peak_threads")
RULE = (re.compile(r"completeness\.py check (\w+) "), re.compile(r'"stage":"(\w+)"'),
        re.compile(r"/workflow/scripts/(\w+)\.py"))
UNIT = re.compile(r"/(?:tiles|exp)/[^/\s'\"]+/([0-9][0-9.]*)(?=[/'\"\s]|$)")
PIECE = re.compile(r"/tile_(?:ngmix|genshear)_(\d+)\.json")


def step_of(argv):
    """The (rule, unit) whose shell command `argv` is, or None."""
    if len(argv) < 3 or argv[1] != "-c" or not argv[0].endswith("bash"):
        return None
    rule = next((m[1] for r in RULE if (m := r.search(argv[2]))), None)
    if rule is None:
        return None
    unit, piece = UNIT.search(argv[2]), PIECE.search(argv[2])
    return rule, (unit[1] if unit else "") + (f"/{piece[1]}" if piece else "")


def read(pid, name):
    with open(f"/proc/{pid}/{name}", "rb") as f:
        return f.read().decode(errors="replace")


def processes():
    """{pid: (parent, start, cpu seconds, threads)} of every process of the node."""
    out = {}
    for pid in filter(str.isdigit, os.listdir("/proc")):
        try:
            stat = read(pid, "stat")
        except OSError:
            continue
        f = stat[stat.rindex(")") + 2:].split()
        out[int(pid)] = (int(f[1]), int(f[19]) / TICK, sum(map(int, f[11:15])) / TICK,
                         int(f[17]))
    return out


class StepUsage:
    """The steps run by the process `root` and its descendants."""

    def __init__(self, root):
        self.root = root
        self.steps = {}          # (pid, start) of a step's shell -> its row
        self.peak_mem_mb = 0.0   # of all steps together
        self.boot = time.time() - time.clock_gettime(time.CLOCK_BOOTTIME)

    def sample(self):
        now, procs = time.time(), processes()
        children = {}
        for pid, (parent, *_) in procs.items():
            children.setdefault(parent, []).append(pid)
        usage = {}
        todo = [(self.root, None)] if self.root in procs else []
        while todo:
            pid, step = todo.pop()
            _, start, cpu, threads = procs[pid]
            mem = 0.0
            try:
                step = step or self.shell(pid, start)
                if step:
                    mem = int(re.search(r"^Pss:\s+(\d+)", read(pid, "smaps_rollup"), re.M)[1]) / 1024
            except (OSError, TypeError):   # it has exited, or is about to
                pass
            if step:
                usage[step] = [a + b for a, b in zip(usage.get(step, (0, 0, 0)), (cpu, mem, threads))]
            todo += [(child, step) for child in children.get(pid, ())]
        for step, new in usage.items():
            row = self.steps[step]
            row["wall_s"] = now - row["start_s"]
            for key, value in zip(COLUMNS[4:], new):
                row[key] = max(row[key], value)
        self.peak_mem_mb = max(self.peak_mem_mb, sum(mem for _, mem, _ in usage.values()))

    def shell(self, pid, start):
        """The key of the step whose shell process `pid` is or was, or None."""
        key = (pid, start)
        if key not in self.steps:
            name = step_of(read(pid, "cmdline").split("\0"))
            if name is None:
                return None
            self.steps[key] = dict(zip(COLUMNS, (*name, self.boot + start, 0, 0, 0, 0)))
        return key

    def cpu_s(self):
        return sum(row["cpu_s"] for row in self.steps.values())

    def write(self, path):
        """Append the steps to `path`: the second job of a split shard finds there
        the steps of the first."""
        new = not path.exists()
        with open(path, "a") as f:
            if new:
                f.write("\t".join(COLUMNS) + "\n")
            for row in sorted(self.steps.values(), key=lambda r: r["start_s"]):
                f.write("\t".join(v if isinstance(v, str) else f"{v:.1f}" if k != "peak_threads"
                                  else str(v) for k, v in row.items()) + "\n")
