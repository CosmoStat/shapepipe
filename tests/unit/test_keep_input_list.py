"""Tests for [FILE] KEEP_INPUT_LIST option (#522)."""

import logging
from pathlib import Path

import numpy as np
import pytest

from shapepipe.pipeline.config import create_config_parser
from shapepipe.pipeline.file_handler import FileHandler


def _make_run(
    tmp_path, modules="python_example_runner", keep_line="", extra_cfg=""
):
    """Create minimal input/output dirs and a valid config file."""
    in_dir = tmp_path / "inputs"
    out_dir = tmp_path / "output"
    in_dir.mkdir()
    out_dir.mkdir()

    for idx in (1, 2):
        (in_dir / f"numbers_{idx}.txt").write_text(f"{idx}\n")
        (in_dir / f"letters_{idx}.txt").write_text(f"a{idx}\n")

    cfg_path = tmp_path / "config.ini"
    cfg_path.write_text(
        "[DEFAULT]\n"
        "RUN_DATETIME = False\n"
        "VERBOSE = False\n"
        "[EXECUTION]\n"
        f"MODULE = {modules}\n"
        "[FILE]\n"
        f"INPUT_DIR = {in_dir}\n"
        f"OUTPUT_DIR = {out_dir}\n"
        "NUMBERING_SCHEME = _0\n"
        f"{keep_line}\n"
        f"{extra_cfg}\n"
    )

    config = create_config_parser(str(cfg_path))
    mod_list = config.getlist("EXECUTION", "MODULE")
    filehd = FileHandler("test_run", mod_list, config, verbose=False)
    filehd.log = logging.getLogger("test_keep_input_list")
    filehd.create_global_run_dirs()
    return config, filehd, in_dir, out_dir


def test_default_removes_process_list_npy(tmp_path):
    """By default KEEP_INPUT_LIST is False and process_list is removed."""
    config, filehd, _, out_dir = _make_run(tmp_path)

    assert config.getexpandedboolean("FILE", "KEEP_INPUT_LIST") is False

    filehd.set_up_module("python_example_runner")
    saved = Path(filehd.process_mmap)
    assert saved.exists()

    filehd.remove_process_mmap()
    assert not saved.exists()
    assert list((out_dir / "test_run" / "tmp").iterdir()) == []


def test_opt_in_keeps_readable_process_list_npy(tmp_path):
    """KEEP_INPUT_LIST = True preserves the module's .npy input path table."""
    config, filehd, in_dir, out_dir = _make_run(
        tmp_path, keep_line="KEEP_INPUT_LIST = True"
    )

    assert config.getexpandedboolean("FILE", "KEEP_INPUT_LIST") is True

    filehd.set_up_module("python_example_runner")
    saved = Path(filehd.process_mmap)
    filehd.remove_process_mmap()

    assert saved.exists()
    assert saved.name == "process_list_python_example_runner.npy"
    # Intermediate number-matching scratch files are still cleaned up.
    assert [p.name for p in (out_dir / "test_run" / "tmp").iterdir()] == [
        "process_list_python_example_runner.npy"
    ]

    rows = np.load(saved).tolist()
    assert rows == [
        ["_1", f"{in_dir}/numbers_1.txt", f"{in_dir}/letters_1.txt"],
        ["_2", f"{in_dir}/numbers_2.txt", f"{in_dir}/letters_2.txt"],
    ]


@pytest.mark.parametrize("env_val, expected", [(None, False), ("True", True)])
def test_keep_input_list_expands_env_var(tmp_path, monkeypatch, env_val, expected):
    """KEEP_INPUT_LIST accepts ${VAR:-default} boolean expansion."""
    if env_val is None:
        monkeypatch.delenv("SP_KEEP_INPUT_LIST", raising=False)
    else:
        monkeypatch.setenv("SP_KEEP_INPUT_LIST", env_val)

    _, filehd, _, _ = _make_run(
        tmp_path,
        keep_line="KEEP_INPUT_LIST = ${SP_KEEP_INPUT_LIST:-False}",
    )

    filehd.set_up_module("python_example_runner")
    saved = Path(filehd.process_mmap)
    filehd.remove_process_mmap()
    assert saved.exists() is expected


def test_multi_run_keeps_distinct_npy_per_module_run(tmp_path):
    """Repeated module runs save distinct process_list_<run_name>.npy files."""
    in_dir_2 = tmp_path / "inputs_run2"
    in_dir_2.mkdir()
    for idx in (3, 4):
        (in_dir_2 / f"numbers_{idx}.txt").write_text(f"{idx}\n")
        (in_dir_2 / f"letters_{idx}.txt").write_text(f"b{idx}\n")

    _, filehd, in_dir, out_dir = _make_run(
        tmp_path,
        modules="python_example_runner, python_example_runner",
        keep_line="KEEP_INPUT_LIST = True",
        extra_cfg=f"[PYTHON_EXAMPLE_RUNNER_RUN_2]\nINPUT_DIR = {in_dir_2}\n",
    )

    filehd.set_up_module("python_example_runner")
    first_mmap = Path(filehd.process_mmap)
    filehd.remove_process_mmap()

    filehd.set_up_module("python_example_runner")
    second_mmap = Path(filehd.process_mmap)
    filehd.remove_process_mmap()

    assert first_mmap.name == "process_list_python_example_runner_run_1.npy"
    assert second_mmap.name == "process_list_python_example_runner_run_2.npy"
    assert first_mmap.exists() and second_mmap.exists()

    first_rows = np.load(first_mmap).tolist()
    second_rows = np.load(second_mmap).tolist()
    assert first_rows == [
        ["_1", f"{in_dir}/numbers_1.txt", f"{in_dir}/letters_1.txt"],
        ["_2", f"{in_dir}/numbers_2.txt", f"{in_dir}/letters_2.txt"],
    ]
    assert second_rows == [
        ["_3", f"{in_dir_2}/numbers_3.txt", f"{in_dir_2}/letters_3.txt"],
        ["_4", f"{in_dir_2}/numbers_4.txt", f"{in_dir_2}/letters_4.txt"],
    ]
    assert sorted(p.name for p in (out_dir / "test_run" / "tmp").iterdir()) == [
        "process_list_python_example_runner_run_1.npy",
        "process_list_python_example_runner_run_2.npy",
    ]
