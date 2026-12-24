"""UNIT TESTS FOR FILE_HANDLER.

This module contains unit tests for the shapepipe.pipeline.file_handler
module, in particular the early validation of NUMBER_LIST entries
against the input file numbers actually found on disk (#746): a typo in
NUMBER_LIST must fail at start-up, not when a module first tries to
open the non-existent files.

:Author: Claude (on behalf of Cail Daley) <cail.daley@cea.fr>

"""

import numpy as np
import pytest

from shapepipe.pipeline.file_handler import FileHandler

RE_PATTERN = r"-\d{3}-\d{3}"
NUM_SCHEME = f"RE:{RE_PATTERN}"


def _format_process_list(tmp_path, number_list, scanned):
    """Run FileHandler._format_process_list on a bare instance."""
    handler = FileHandler.__new__(FileHandler)
    handler._number_list = number_list
    handler._verbose = False

    memory_map = str(tmp_path / "match.npy")
    np.save(memory_map, np.array(scanned))

    return handler._format_process_list(
        [("image", ".fits", str(tmp_path))],
        memory_map,
        RE_PATTERN,
        NUM_SCHEME,
        "parallel",
    )


def test_number_list_subset_of_scanned_passes(tmp_path):
    """NUMBER_LIST entries found on disk yield exactly those processes."""
    process_list = _format_process_list(
        tmp_path,
        number_list=["-277-282"],
        scanned=["-277-282", "-300-301"],
    )
    assert process_list == [
        ["-277-282", f"{tmp_path}/image-277-282.fits"],
    ]


def test_number_list_typo_fails_early(tmp_path):
    """A NUMBER_LIST entry absent from disk must raise at start-up."""
    with pytest.raises(ValueError, match="NUMBER_LIST"):
        _format_process_list(
            tmp_path,
            number_list=["-999-999"],
            scanned=["-277-282"],
        )


def test_no_number_list_uses_scanned(tmp_path):
    """Without NUMBER_LIST the scanned numbers drive the process list."""
    process_list = _format_process_list(
        tmp_path,
        number_list=None,
        scanned=["-277-282"],
    )
    assert process_list == [
        ["-277-282", f"{tmp_path}/image-277-282.fits"],
    ]


def test_file_handler_allow_existing_run_dir(tmp_path, monkeypatch):
    from shapepipe.pipeline.config import create_config_parser

    out_dir = tmp_path / "output"
    existing = out_dir / "run_reuse"
    (existing / "kept_runner" / "output").mkdir(parents=True)
    (existing / "kept_runner" / "output" / "sentinel.txt").write_text("ok")

    ini = tmp_path / "test.ini"
    ini.write_text(
        "[DEFAULT]\nRUN_NAME = run_reuse\nRUN_DATETIME = False\n"
        "[EXECUTION]\nMODULE = setools_runner\nMODE = SMP\n"
        f"[FILE]\nLOG_NAME = log_sp\nRUN_LOG_NAME = log_run\n"
        f"INPUT_DIR = {existing / 'kept_runner' / 'output'}\nOUTPUT_DIR = {out_dir}\n"
        "[JOB]\nSMP_BATCH_SIZE = 1\n"
        "[SETOOLS_RUNNER]\nFILE_PATTERN = sentinel\nFILE_EXT = .txt\n"
    )
    config = create_config_parser(str(ini))

    monkeypatch.delenv("SP_ALLOW_EXISTING_RUN_DIR", raising=False)
    fh1 = FileHandler("run_reuse", ["setools_runner"], config)
    with pytest.raises(OSError, match="already exists"):
        fh1.create_global_run_dirs()

    monkeypatch.setenv("SP_ALLOW_EXISTING_RUN_DIR", "1")
    fh2 = FileHandler("run_reuse", ["setools_runner"], config)
    fh2.create_global_run_dirs()
    assert (existing / "kept_runner" / "output" / "sentinel.txt").read_text() == "ok"
    assert (existing / "logs").is_dir()
    assert (existing / "tmp").is_dir()
