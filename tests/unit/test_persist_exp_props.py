"""What an exposure's archive keeps (workflow/scripts/persist_exp.py), and what a tile
does with an exposure that has no PSF (build_forest.py)."""

import fnmatch
import hashlib
import importlib.util
import json
import shutil
import sys
import tarfile
import tempfile
from pathlib import Path

import pytest
from hypothesis import HealthCheck, given, settings
from hypothesis import strategies as st

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = REPO_ROOT / "workflow" / "scripts"


def _load(name):
    path = SCRIPTS / f"{name}.py"
    assert path.exists(), f"{path} not found; the rule calls it by path"
    sys.path.insert(0, str(SCRIPTS))
    try:
        spec = importlib.util.spec_from_file_location(f"_{name}", path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(str(SCRIPTS))
    return module


persist = _load("persist_exp")
ALWAYS = persist.ALWAYS

# One concrete file name per catalogued product, in the module output dir the
# real chain writes it to. The names are shaped like the campaign's (module
# tag, exposure, CCD) so the catalogue's globs match them for the same reason
# they match the real thing.
LAYOUT = {
    "star_selection": ("setools", "mask", "star_selection-2079614-5.fits"),
    "star_train": ("setools", "rand_split",
                   "star_split_ratio_80-2079614-5.fits"),
    "star_test": ("setools", "rand_split",
                  "star_split_ratio_20-2079614-5.fits"),
    "star_stats": ("setools", "stat", "star_stat-2079614-5.txt"),
    "psf_model": ("psfex", "", "star_split_ratio_80-2079614-5.psf"),
    "psf_validation": ("psfex_interp", "", "validation_psf-2079614-5.fits"),
}
EXP = "2079614"


def _members(tar: Path) -> list:
    with tarfile.open(tar) as tf:
        return [ti.name for ti in tf.getmembers() if ti.isfile()]


class Store:
    """One exposure's scratch store, its destination, and how to pack it."""

    def __init__(self):
        self.root = Path(tempfile.mkdtemp(prefix="persist-exp-props-"))
        self.exp_dir = self.root / "exp" / EXP
        self.dest = self.root / "products" / "psf"
        self.manifest = self.root / "products" / "manifests" / f"{EXP}.json"
        self.tar = self.dest / f"{EXP}.tar"

    def close(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def path_of(self, product: str) -> Path:
        module, sub, name = LAYOUT[product]
        base = (self.exp_dir / "output" / persist.RUN_NAME
                / f"run_sp_{module}" / "output")
        return (base / sub / name) if sub else (base / name)

    def write(self, product: str, payload: bytes) -> None:
        path = self.path_of(product)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(payload)

    def drop(self, product: str) -> None:
        self.path_of(product).unlink(missing_ok=True)

    def pack(self, keep: list) -> int:
        """Run the script's ``main`` as the rule does. 0 on success."""
        argv = ["persist_exp.py", "--exp-dir", str(self.exp_dir),
                "--exp", EXP, "--dest", str(self.dest),
                "--manifest", str(self.manifest)]
        for entry in keep:
            argv += ["--pattern", entry]
        old = sys.argv
        sys.argv = argv
        try:
            persist.main()
            return 0
        except SystemExit as exc:
            return 1 if exc.code not in (0, None) else 0
        finally:
            sys.argv = old


@pytest.fixture()
def store():
    s = Store()
    yield s
    s.close()


def _seed(store, products=(ALWAYS,)):
    for i, product in enumerate(products):
        store.write(product, bytes([i + 1]) * (16 + i))


@settings(max_examples=80, deadline=None,
          suppress_health_check=[HealthCheck.too_slow])
@given(st.lists(st.sampled_from(
    [ALWAYS, "*.fits", "validation_psf-*.fits", "psf_validation",
     "star_*", "*.psf", "psf_model", "star_train"]),
    min_size=1, max_size=5))
def test_overlapping_patterns_never_fail(keep):
    """A file that two patterns match is packed once, with its digest."""
    s = Store()
    try:
        _seed(s, tuple(LAYOUT))
        assert s.pack(keep) == 0, f"overlapping keep list failed: {keep}"
        members = _members(s.tar)
        wanted = [name for _, _, name in LAYOUT.values() if any(
            fnmatch.fnmatch(name, persist.resolve(e).rsplit("/")[-1])
            for e in [ALWAYS, *keep])]
        assert members == sorted(wanted)
        files = json.loads(s.manifest.read_text())["files"]
        assert [f["name"] for f in files] == members
        with tarfile.open(s.tar) as tar:
            for f in files:
                assert f["sha256"] == hashlib.sha256(
                    tar.extractfile(f["name"]).read()).hexdigest()
    finally:
        s.close()


def _psf_verdict(exp_dir, found, status="warn"):
    """The PSF stage's verdict; the reason is from exposure 2086778 of tile 233.293."""
    reasons = ["process-2086778-1.log: Reserve-star gate failed, CCD rejected: "
               "17 stars, median |dg| = 0.1406, median |dT/T| = 0.2206  [x28]"]
    path = exp_dir / "manifests" / "exp_psf.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({
        "status": status,
        "runners": {"psfex_interp_runner": {"expect": 40, "found": found, "warn": True}},
        "failures": [{"runner": "psfex_interp_runner", "reasons": reasons}]}))
    return reasons


def test_an_exposure_with_every_ccd_rejected_is_packed(store):
    """The PSF models that failed are kept, and the manifest says why."""
    _seed(store, ("psf_model",))
    reasons = _psf_verdict(store.exp_dir, found=0)
    assert store.pack(["psf_model"]) == 0
    manifest = json.loads(store.manifest.read_text())
    assert manifest["no_usable_psf"] == reasons
    assert [f["product"] for f in manifest["files"]] == ["psf_model"]
    assert store.pack([]) == 0


@pytest.mark.parametrize("found, status", [(None, None), (3, "warn"), (0, "failed")])
def test_lost_validation_catalogues_are_refused(store, found, status):
    """Without a verdict that rejects every CCD, missing catalogues are a loss."""
    _seed(store, ("psf_model",))
    if status:
        _psf_verdict(store.exp_dir, found, status)
    assert store.pack(["psf_model"]) != 0
    assert not store.manifest.exists()


@pytest.mark.parametrize("n_rejected", [0, 1, 2])
def test_forest_records_exposures_without_a_psf(tmp_path, monkeypatch, n_rejected):
    """A tile keeps going while one exposure has a PSF, and stops when none has."""
    import sqlite3

    build_forest = _load("build_forest")
    exps = ["2086778", "2086791"]
    with sqlite3.connect(tmp_path / "index.sqlite") as con:
        con.execute("CREATE TABLE tile_exposures (tile_id, exp_id)")
        con.executemany("INSERT INTO tile_exposures VALUES ('233.293', ?)", [(e,) for e in exps])
    for i, exp in enumerate(exps):
        reasons = _psf_verdict(tmp_path / "exp" / exp[:2] / exp, found=0 if i < n_rejected else 40)
    forest = tmp_path / "forest"
    monkeypatch.setattr(sys, "argv", [
        "build_forest.py", "--tile", "233.293", "--run-dir", str(tmp_path),
        "--index", str(tmp_path / "index.sqlite"), "--forest", str(forest)])
    if n_rejected == len(exps):
        with pytest.raises(SystemExit, match="no exposure has a usable PSF"):
            build_forest.main()
    else:
        build_forest.main()
        record = json.loads((forest / "exposures_without_psf.json").read_text())
        assert record == {e: reasons for e in exps[:n_rejected]}
        # Relative links: a run directory kept in a tar unpacks anywhere.
        link = forest / "20/2086778/output"
        assert not Path(link.readlink()).is_absolute()
        assert link.parent.joinpath(link.readlink()).resolve() == (
            tmp_path / "exp/20/2086778/output").resolve()
