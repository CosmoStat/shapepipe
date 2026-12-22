"""Property-based state machine over ``workflow/scripts/hdf5_reconcile.py``.

The module's contract is that an hdf5 catalogue reconciled against a campaign
is a FUNCTION OF ITS INPUT SET — the same units with the same sources give the
same datasets, the same dtypes and the same count attribute, however they got
there. That is a claim about every reachable sequence of appends, refreshes and
removals, not about the three the unit tests happen to walk, so it is tested
here against a model: a random sequence of campaign edits, each followed by a
real plan/apply against a real file on disk, with the model asserted after
every step.

The operations are the four things a campaign can do between invocations —
add a unit, change a unit's source, drop a unit, change the column set — plus
a no-op, which is the one that must leave the file's mtime alone.

Source mtimes are set EXPLICITLY with ``os.utime`` rather than left to the
clock. ``stamp()`` is (size, mtime_ns), so a test that rewrote a file with the
same length inside one filesystem tick would silently exercise "nothing
changed" while believing it exercised a refresh.
"""

import importlib.util
import os
import sys
from pathlib import Path

import numpy as np
import pytest
from hypothesis import HealthCheck, settings
from hypothesis import strategies as st
from hypothesis.stateful import (
    RuleBasedStateMachine,
    initialize,
    invariant,
    precondition,
    rule,
)

h5py = pytest.importorskip("h5py")

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = REPO_ROOT / "workflow" / "scripts"


def _load(name):
    path = SCRIPTS / f"{name}.py"
    assert path.exists(), f"{path} not found; the rules call it by path"
    sys.path.insert(0, str(SCRIPTS))
    try:
        spec = importlib.util.spec_from_file_location(f"_{name}", path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(str(SCRIPTS))
    return module


reconcile = _load("hdf5_reconcile")

GROUP = "cat/campaign_a"
COUNT_ATTR = "n_units"
UNITS = ["u0", "u1", "u2", "u3"]
# Two column sets, so a schema change is a real change of dtype and width.
COLUMN_SETS = [("RA", "DEC", "E1"), ("RA", "DEC", "E1", "FWHM")]
# What a rebuild may cost over a from-scratch build of the same campaign: the
# metadata h5py's group copy writes for a moved dataset. Measured at ~1.4 kB
# and constant in the number of rebuilds; the allowance is generous because the
# property being defended is "does not grow with history", not an exact size.
COPY_SLACK = 8192


def _array(columns, rows, seed):
    rng = np.random.default_rng(seed)
    dtype = [(c, "<f8") for c in columns]
    out = np.zeros(rows, dtype=dtype)
    for c in columns:
        out[c] = rng.random(rows)
    return out


def _write_source(path: Path, array, mtime_ns: int) -> None:
    np.save(path, array, allow_pickle=False)
    os.utime(path, ns=(mtime_ns, mtime_ns))


def _read(unit, source):
    return np.load(source, allow_pickle=False)


def _build(output: Path, sources: dict, columns):
    """Plan and apply once, exactly as the two merge rules do; return the plan."""
    units = sorted(sources.items())
    digest = reconcile.schema_digest(columns)
    todo = reconcile.plan(output, GROUP, units, digest)
    if todo.empty():
        return todo
    reconcile.apply(output, GROUP, todo, units, _read, digest, COUNT_ATTR)
    return todo


class ReconcileMachine(RuleBasedStateMachine):
    """A campaign that changes under a catalogue that must keep up with it."""

    @initialize()
    def setup(self):
        self.dir = Path(
            __import__("tempfile").mkdtemp(prefix="reconcile-props-")
        )
        self.output = self.dir / "cat.h5"
        self.columns = COLUMN_SETS[0]
        self.sources = {}          # unit -> source path
        self.expected = {}         # unit -> array as last written
        self.clock = 1_000_000_000_000_000_000
        # Compaction is only claimed of the rebuild path (a plan that removes
        # or refreshes). An add-only plan copies the file and appends, so its
        # layout carries whatever the previous writes left behind.
        self.rebuilt = False

    def teardown(self):
        __import__("shutil").rmtree(self.dir, ignore_errors=True)

    # --- the campaign's moves -------------------------------------------
    def _tick(self):
        self.clock += 1_000_000_000
        return self.clock

    def _step(self, changed):
        before = (self.output.stat().st_mtime_ns
                  if self.output.exists() else None)
        todo = _build(self.output, self.sources, self.columns)
        self.rebuilt = bool(todo.remove or todo.refresh)
        if not changed and before is not None:
            assert self.output.stat().st_mtime_ns == before, (
                "a no-op reconcile rewrote the file; mtime is a rerun trigger"
            )

    @rule(pick=st.integers(0, 2**16), rows=st.integers(1, 5),
          seed=st.integers(0, 2**16))
    @precondition(lambda self: len(self.sources) < len(UNITS))
    def add_unit(self, pick, rows, seed):
        free = sorted(set(UNITS) - set(self.sources))
        unit = free[pick % len(free)]
        path = self.dir / f"{unit}.npy"
        array = _array(self.columns, rows, seed)
        _write_source(path, array, self._tick())
        self.sources[unit] = path
        self.expected[unit] = array
        self._step(changed=True)

    @rule(pick=st.integers(0, 2**16), rows=st.integers(1, 5),
          seed=st.integers(0, 2**16), resize=st.booleans())
    @precondition(lambda self: bool(self.sources))
    def modify_source(self, pick, rows, seed, resize):
        unit = sorted(self.sources)[pick % len(self.sources)]
        old = self.expected[unit]
        rows = rows if resize else len(old)
        array = _array(self.columns, rows, seed)
        _write_source(self.sources[unit], array, self._tick())
        self.expected[unit] = array
        self._step(changed=True)

    @rule(pick=st.integers(0, 2**16))
    @precondition(lambda self: bool(self.sources))
    def remove_unit(self, pick):
        unit = sorted(self.sources)[pick % len(self.sources)]
        self.sources.pop(unit).unlink()
        self.expected.pop(unit)
        self._step(changed=True)

    @rule()
    def change_columns(self):
        """Flip to the other column set — a digest change, so every unit
        refreshes."""
        columns = next(c for c in COLUMN_SETS if c != self.columns)
        self.columns = columns
        # A schema change is a change to how the SOURCES are read, so the
        # sources are rewritten under the new column set as the campaign would.
        for i, (unit, path) in enumerate(sorted(self.sources.items())):
            array = _array(columns, len(self.expected[unit]), 4242 + i)
            _write_source(path, array, self._tick())
            self.expected[unit] = array
        self._step(changed=True)

    @rule()
    def no_op(self):
        self._step(changed=False)

    # --- what must be true after every step ------------------------------
    @invariant()
    def file_matches_campaign(self):
        if not self.expected:
            return
        assert self.output.exists()
        with h5py.File(self.output, "r") as f:
            assert set(f[GROUP]) == set(self.expected), (
                "datasets and campaign units disagree")
            assert f.attrs[COUNT_ATTR] == len(self.expected)
            assert (f.attrs["param_digest"]
                    == reconcile.schema_digest(self.columns))
            dtypes = set()
            for unit, want in self.expected.items():
                got = f[GROUP][unit][...]
                assert got.dtype.names == want.dtype.names
                np.testing.assert_array_equal(got, want)
                dtypes.add(got.dtype)
                stamp = reconcile.stamp(self.sources[unit])
                assert (int(f[GROUP][unit].attrs["src_bytes"]),
                        int(f[GROUP][unit].attrs["src_mtime_ns"])) == stamp
            assert len(dtypes) == 1, (
                "sources share a column list; datasets must share a dtype")

    @invariant()
    def compact(self):
        """A rebuild does not carry the old file's dead space forward.

        HDF5 never reclaims a deleted dataset's space, which is why ``apply``
        builds the tmp FRESH whenever a plan removes or refreshes anything
        instead of copying and editing in place. If that path stopped firing,
        a long-lived campaign would grow by one unit per refresh forever.

        The bound is a from-scratch build of the same campaign plus a fixed
        allowance: moving a dataset across with h5py's group copy costs a
        little more metadata than creating it from an array does, measured at
        ~1.4 kB here and — see the cycle test below — independent of how many
        times the file has been rebuilt. What must never hold is growth that
        tracks the history.
        """
        if not self.rebuilt or not self.output.exists():
            return
        fresh = self.dir / "fresh.h5"
        fresh.unlink(missing_ok=True)
        try:
            _build(fresh, self.sources, self.columns)
            if not fresh.exists():
                return
            assert (self.output.stat().st_size
                    <= fresh.stat().st_size + COPY_SLACK), (
                "a rebuilt file is carrying dead space: "
                f"{self.output.stat().st_size} bytes against "
                f"{fresh.stat().st_size} from scratch")
        finally:
            fresh.unlink(missing_ok=True)


ReconcileMachine.TestCase.settings = settings(
    max_examples=150,
    stateful_step_count=14,
    deadline=None,
    suppress_health_check=[HealthCheck.too_slow, HealthCheck.data_too_large],
)
TestReconcileMachine = ReconcileMachine.TestCase


def test_crash_between_tmp_and_replace_leaves_the_file_untouched():
    """A failed rename must leave the previous catalogue byte-identical.

    Not a hypothesis case: the interesting axis is the crash point, and there
    is one. ``os.replace`` is made to raise where the tmp is moved into place.
    """
    import shutil
    import tempfile

    work = Path(tempfile.mkdtemp(prefix="reconcile-crash-"))
    try:
        output = work / "cat.h5"
        columns = COLUMN_SETS[0]
        sources = {}
        for i, unit in enumerate(UNITS[:2]):
            path = work / f"{unit}.npy"
            _write_source(path, _array(columns, 3, i),
                          1_000_000_000_000_000_000 + i)
            sources[unit] = path
        _build(output, sources, columns)
        before = output.read_bytes()
        before_mtime = output.stat().st_mtime_ns

        # A third unit arrives, and the rename fails.
        path = work / "u2.npy"
        _write_source(path, _array(columns, 3, 99), 1_000_000_000_000_000_099)
        sources["u2"] = path
        units = sorted(sources.items())
        digest = reconcile.schema_digest(columns)
        todo = reconcile.plan(output, GROUP, units, digest)
        assert todo.add == ["u2"]

        real_replace = Path.replace

        def boom(self, target):
            raise OSError("simulated crash between write and rename")

        Path.replace = boom
        try:
            with pytest.raises(OSError):
                reconcile.apply(output, GROUP, todo, units, _read, digest,
                                COUNT_ATTR)
        finally:
            Path.replace = real_replace

        assert output.read_bytes() == before, "the old catalogue was modified"
        assert output.stat().st_mtime_ns == before_mtime
        assert not (work / "cat.h5.tmp").exists(), "tmp outlived the failure"
    finally:
        shutil.rmtree(work, ignore_errors=True)


def test_repeated_refresh_does_not_grow_the_file():
    """The leak the rebuild path exists to prevent, asserted directly.

    Twelve refreshes of one unit in a two-unit campaign. If ``apply`` ever
    copied the file and edited it in place, each would strand the previous
    dataset's bytes and the size would climb monotonically.
    """
    import shutil
    import tempfile

    work = Path(tempfile.mkdtemp(prefix="reconcile-growth-"))
    try:
        output = work / "cat.h5"
        columns = COLUMN_SETS[0]
        sources = {}
        for i, unit in enumerate(("u0", "u1")):
            path = work / f"{unit}.npy"
            _write_source(path, _array(columns, 4, i), 10**18 + i)
            sources[unit] = path
            _build(output, sources, columns)

        sizes = []
        for k in range(12):
            _write_source(sources["u0"], _array(columns, 4, 100 + k),
                          10**18 + 100 + k)
            todo = _build(output, sources, columns)
            assert todo.refresh == ["u0"], todo.describe()
            sizes.append(output.stat().st_size)
        assert len(set(sizes)) == 1, f"file size drifted across refreshes: {sizes}"
    finally:
        shutil.rmtree(work, ignore_errors=True)


def test_a_type_change_in_the_reader_refreshes_every_unit(tmp_path):
    """The column list is unchanged, so the digest is too; a reader that now
    yields another dtype must still leave one dtype in the file, by re-reading
    the units it would otherwise keep."""
    columns = COLUMN_SETS[0]
    sources = {}
    for i, unit in enumerate(UNITS[:2]):
        sources[unit] = tmp_path / f"{unit}.npy"
        _write_source(sources[unit], _array(columns, 3, i), 10**18 + i)
    _build(tmp_path / "cat.h5", sources, columns)

    sources["u2"] = tmp_path / "u2.npy"
    _write_source(sources["u2"], _array(columns, 3, 2), 10**18 + 2)
    units = sorted(sources.items())
    digest = reconcile.schema_digest(columns)
    todo = reconcile.plan(tmp_path / "cat.h5", GROUP, units, digest)
    assert (todo.add, todo.refresh) == (["u2"], [])

    narrow = lambda unit, source: _read(unit, source).astype(
        [(c, "<f4") for c in columns])
    reconcile.apply(tmp_path / "cat.h5", GROUP, todo, units, narrow, digest,
                    COUNT_ATTR)
    with h5py.File(tmp_path / "cat.h5", "r") as f:
        assert {f[GROUP][u].dtype["RA"] for u in f[GROUP]} == {np.dtype("<f4")}
        for unit, path in sources.items():
            np.testing.assert_array_equal(f[GROUP][unit][...],
                                          narrow(unit, path))


def test_a_schema_only_change_refreshes_every_unit(tmp_path):
    """The machine's change_columns also rewrites every source, so its stamps
    alone would refresh everything. Here no stamp moves: the sources hold the
    wider column set throughout and only the requested columns change, so
    schema invalidation is the only thing that can refresh a unit."""
    wide = COLUMN_SETS[1]
    sources = {}
    for i, unit in enumerate(UNITS[:3]):
        sources[unit] = tmp_path / f"{unit}.npy"
        _write_source(sources[unit], _array(wide, 3, i), 10**18 + i)
    units = sorted(sources.items())
    output = tmp_path / "cat.h5"

    def build(columns):
        read = lambda unit, source: np.ascontiguousarray(
            _read(unit, source)[list(columns)]).astype(
            [(c, "<f8") for c in columns])
        digest = reconcile.schema_digest(columns)
        todo = reconcile.plan(output, GROUP, units, digest)
        if not todo.empty():
            reconcile.apply(output, GROUP, todo, units, read, digest,
                            COUNT_ATTR)
        return todo

    build(COLUMN_SETS[0])
    stamps = {u: reconcile.stamp(p) for u, p in units}
    todo = build(wide)
    assert {u: reconcile.stamp(p) for u, p in units} == stamps
    assert (todo.add, sorted(todo.refresh)) == ([], sorted(sources))
    with h5py.File(output, "r") as f:
        assert {f[GROUP][u].dtype.names for u in f[GROUP]} == {wide}


def test_an_abandoned_tmp_does_not_count_against_free_space(tmp_path,
                                                             monkeypatch):
    """A killed rewrite leaves its tmp copy behind. The next run owns it (one
    writer per output), so the copy is deleted before free space is judged:
    2.5x the file free counting the orphan clears the 2.1x margin; 1.5x, as
    if the orphan still stood, would not."""
    import shutil

    columns = COLUMN_SETS[0]
    sources = {"u0": tmp_path / "u0.npy"}
    _write_source(sources["u0"], _array(columns, 3, 0), 10**18)
    output = tmp_path / "cat.h5"
    _build(output, sources, columns)
    size = output.stat().st_size
    orphan = output.with_name(output.name + ".tmp")
    shutil.copy2(output, orphan)

    usage = shutil.disk_usage(tmp_path)

    def disk_usage(_):
        free = int(2.5 * size) - (orphan.stat().st_size
                                  if orphan.exists() else 0)
        return type(usage)(10 * size, 10 * size - free, free)

    monkeypatch.setattr(reconcile.shutil, "disk_usage", disk_usage)
    sources["u1"] = tmp_path / "u1.npy"
    _write_source(sources["u1"], _array(columns, 3, 1), 10**18 + 1)
    assert _build(output, sources, columns).add == ["u1"]
    assert not orphan.exists()
    with h5py.File(output, "r") as f:
        assert set(f[GROUP]) == {"u0", "u1"}


def test_each_provenance_record_replaces_the_last(tmp_path):
    """An add-only merge copies the file, attributes and all. A merge run
    without a snapshot records code_head=unknown, and must not keep the last
    snapshot's branch, dirty flag, dirty files or time beside it."""
    columns = COLUMN_SETS[0]
    output = tmp_path / "cat.h5"
    digest = reconcile.schema_digest(columns)
    sources = {}

    def add(unit, provenance):
        sources[unit] = tmp_path / f"{unit}.npy"
        _write_source(sources[unit], _array(columns, 3, len(sources)),
                      10**18 + len(sources))
        units = sorted(sources.items())
        todo = reconcile.plan(output, GROUP, units, digest)
        assert todo.add == [unit] and not (todo.refresh or todo.remove)
        reconcile.apply(output, GROUP, todo, units, _read, digest,
                        COUNT_ATTR, provenance)

    add("u0", {"head": "abc123", "branch": "old", "dirty": True,
               "taken_at": "yesterday", "dirty_files": ["old.py"]})
    add("u1", {"head": "unknown"})
    with h5py.File(output, "r") as f:
        code = {k: f.attrs[k] for k in f.attrs if k.startswith("code_")}
    assert code == {"code_head": "unknown"}


def test_a_launch_tree_without_git_has_an_unknown_head(tmp_path):
    """``sp run`` from an unpacked tree writes null for what git would say."""
    snapshot = tmp_path / "snapshot.json"
    snapshot.write_text('{"head": null, "branch": null, "dirty": false}')
    assert reconcile.code_provenance(snapshot) == {"dirty": False}


def test_every_dataset_is_compressed_and_round_trips(tmp_path):
    """Units are written with the module's compression and read back exactly,
    through all three paths a dataset reaches the file by: a fresh build, an
    add-only append onto a copy, and a rewrite that group-copies kept units."""
    columns = COLUMN_SETS[0]
    output = tmp_path / "cat.h5"
    sources = {}
    for i, unit in enumerate(UNITS[:2]):
        sources[unit] = tmp_path / f"{unit}.npy"
        _write_source(sources[unit], _array(columns, 500, i), 10**18 + i)
    _build(output, sources, columns)                      # fresh
    sources["u2"] = tmp_path / "u2.npy"
    _write_source(sources["u2"], _array(columns, 500, 2), 10**18 + 2)
    _build(output, sources, columns)                      # add-only append
    _write_source(sources["u0"], _array(columns, 500, 9), 10**18 + 9)
    assert _build(output, sources, columns).refresh == ["u0"]  # rewrite
    with h5py.File(output, "r") as f:
        assert set(f[GROUP]) == set(sources)
        for unit, path in sources.items():
            dset = f[GROUP][unit]
            assert dset.compression == reconcile.COMPRESSION
            np.testing.assert_array_equal(dset[...], _read(unit, path))
