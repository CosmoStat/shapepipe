"""Config sections must each be read by the pipeline or by a module run."""

from pathlib import Path

import pytest

from shapepipe.pipeline.config import SetUpParser, create_config_parser


ROOT = Path(__file__).resolve().parents[2]

PIPELINE_CONFIGS = sorted(
    path
    for path in ROOT.glob("**/*.ini")
    if "[EXECUTION]" in path.read_text()
    and ".git" not in path.parts
)


def _write_config(tmp_path, modules, sections):
    text = (
        f"[EXECUTION]\nMODULE = {modules}\n"
        f"[FILE]\nINPUT_DIR = {tmp_path}\nOUTPUT_DIR = {tmp_path}\n"
    )
    text += "".join(f"[{section}]\nKEY = 1\n" for section in sections)
    path = tmp_path / "config.ini"
    path.write_text(text)
    return str(path)


@pytest.mark.parametrize(
    "modules, sections",
    [
        ("sextractor_runner", ["SEXTRACTOR_RUNNER", "JOB", "WORKER"]),
        ("sextractor_runner", []),
        (
            "python_example_runner, sextractor_runner, python_example_runner",
            ["PYTHON_EXAMPLE_RUNNER_RUN_2", "SEXTRACTOR_RUNNER"],
        ),
        # Settings for a shipped runner the MODULE list switches out.
        ("psfex_interp_runner", ["PSFEX_INTERP_RUNNER", "MCCD_INTERP_RUNNER"]),
        ("sextractor_runner,", ["SEXTRACTOR_RUNNER"]),
    ],
)
def test_sections_read_by_a_run_are_accepted(tmp_path, modules, sections):

    create_config_parser(_write_config(tmp_path, modules, sections))


@pytest.mark.parametrize(
    "modules, sections, message",
    [
        ("sextractor_runner", ["SEXTRACTR_RUNNER"], "Unknown config section"),
        ("sextractor_runner", ["sextractor_runner"], "Unknown config section"),
        ("sextractor_runner", ["EXECUTON"], "Unknown config section"),
        (
            "sextractor_runner",
            ["SEXTRACTOR_RUNNER_RUN_1"],
            r"expected \[SEXTRACTOR_RUNNER\]",
        ),
        (
            "sextractor_runner, sextractor_runner",
            ["SEXTRACTOR_RUNNER"],
            r"expected \[SEXTRACTOR_RUNNER_RUN_1\], \[SEXTRACTOR_RUNNER_RUN_2\]",
        ),
        (
            "sextractor_runner, sextractor_runner",
            ["SEXTRACTOR_RUNNER_RUN_3"],
            "read by no run of sextractor_runner",
        ),
    ],
)
def test_section_read_by_no_run_raises(tmp_path, modules, sections, message):

    with pytest.raises(ValueError, match=message):
        create_config_parser(_write_config(tmp_path, modules, sections))


@pytest.mark.parametrize("sp_psf", ["mccd", "psfex", "fake"])
@pytest.mark.parametrize(
    "config_path",
    PIPELINE_CONFIGS,
    ids=lambda path: str(path.relative_to(ROOT)),
)
def test_committed_config_sections_are_read(config_path, sp_psf, monkeypatch):

    monkeypatch.setenv("SP_PSF", sp_psf)
    setup = SetUpParser(str(config_path))
    setup.config.read(config_path)
    setup._check_module_sections()
