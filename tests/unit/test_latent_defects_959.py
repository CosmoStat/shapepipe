"""Regression tests for latent defects tracked in #959."""

import importlib.util
from pathlib import Path

import h5py
import numpy as np

from shapepipe.utilities.field_corners_extractor import FieldCornersExtractor


REPO_ROOT = Path(__file__).resolve().parents[2]


def _load_script(name):
    path = REPO_ROOT / "scripts" / "python" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(f"_{name}", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_breakdown_grid_make_arms_uses_gamma():
    """Injected shear arms scale with the requested --gamma."""
    mod = _load_script("run_breakdown_grid")
    arms = mod.make_arms(0.05)
    assert arms["g1p"] == ((0.05, 0.0), (0.0, 0.0))
    assert arms["g1m"] == ((-0.05, 0.0), (0.0, 0.0))
    assert arms["g2p"] == ((0.0, 0.05), (0.0, 0.0))
    assert arms["g2m"] == ((0.0, -0.05), (0.0, 0.0))


def test_create_final_cat_single_action_returns_1_when_id_missing(tmp_path):
    """single_action('check') returns 1 for an absent ID and 0 for a present ID."""
    mod = _load_script("create_final_cat")
    cat_path = tmp_path / "merged.hdf5"
    with h5py.File(cat_path, "w") as f:
        p = f.create_group("patches").create_group("P1")
        p.create_dataset("123.456", data=np.zeros(1))

    assert mod.single_action(
        {"single_op": "check", "merged_cat_path": str(cat_path), "ID": "123.456"}
    ) == 0
    assert mod.single_action(
        {"single_op": "check", "merged_cat_path": str(cat_path), "ID": "999.999"}
    ) == 1


def test_field_corners_extractor_resume_ignores_incomplete_rows(tmp_path):
    """get_done_ccds ignores truncated/incomplete rows and keeps complete ones."""
    out = tmp_path / "corners.txt"
    out.write_text(
        "1000001-0  10.00000  10.10000  10.10000  10.00000  20.00000  20.00000  20.10000  20.10000\n"
        "1000001-1  10.00000  10.10000\n"
        "1000001-2  10.00000  bad       10.10000  10.00000  20.00000  20.00000  20.10000  20.10000\n"
        "1000001-3  10.00000  nan       10.10000  10.00000  20.00000  20.00000  20.10000  20.10000\n"
    )
    extractor = FieldCornersExtractor()
    extractor._params["output_file"] = str(out)
    extractor._params["verbose"] = False

    assert extractor.get_done_ccds() == {"1000001-0"}
