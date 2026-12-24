"""Config lineage of the campaign name and the campaign product paths.

Enforces workflow/CONTRACTS ``campaign-name-is-run``: the campaign's name has
one source, the run config's ``run:``, and every campaign product path is
rooted in ``PRODUCTS_DIR``.
"""

import re
from pathlib import Path

import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
WORKFLOW = REPO_ROOT / "workflow"
SNAKEFILE = WORKFLOW / "Snakefile"
RULES = sorted((WORKFLOW / "rules").glob("*.smk"))
SCRIPTS = sorted((WORKFLOW / "scripts").glob("*.py"))
LAUNCHER = WORKFLOW / "bin" / "sp"

SNAKEMAKE_SOURCES = [SNAKEFILE, *RULES]
ALL_SOURCES = [*SNAKEMAKE_SOURCES, *SCRIPTS, LAUNCHER]


def _code_lines(path):
    """Source lines with comment-only lines dropped."""
    return [(n, line) for n, line in
            enumerate(path.read_text().splitlines(), 1)
            if not line.lstrip().startswith("#")]


def test_campaign_is_bound_once_from_run():
    """``CAMPAIGN`` has exactly one binding, and it reads ``config["run"]``."""
    bindings = [(p.name, n, line.strip()) for p in SNAKEMAKE_SOURCES
                for n, line in _code_lines(p)
                if re.match(r"\s*CAMPAIGN\s*=", line)]
    assert [b[2] for b in bindings] == ['CAMPAIGN = config["run"]'], bindings


def test_no_second_campaign_source():
    """No source reads a ``campaign`` config key or names a campaign after a
    root directory; either could disagree with ``run:``."""
    forbidden = re.compile(
        r"""\[\s*['"]campaign['"]\s*\]"""
        r"""|\.get\(\s*['"]campaign['"]"""
        r"|\b(?:PRODUCTS_DIR|RUN_DIR|products_dir)\b[\w)\]]*"
        r"(?:\.parent)*\.(?:name|stem)\b")
    hits = [f"{p.relative_to(REPO_ROOT)}:{n}: {line.strip()}"
            for p in ALL_SOURCES for n, line in _code_lines(p)
            if forbidden.search(line)]
    assert not hits, "second campaign-name source:\n" + "\n".join(hits)


def _machine_outputs():
    config = yaml.safe_load((WORKFLOW / "config.yaml").read_text())
    for machine, entry in (config.get("machines") or {}).items():
        for input_type, defaults in entry.items():
            if isinstance(defaults, dict) and "outputs" in defaults:
                yield f"{machine}.{input_type}", defaults["outputs"]


@pytest.mark.parametrize("where,outputs", list(_machine_outputs()))
def test_machine_defaults_name_the_campaign_by_run(where, outputs):
    """Where a machine default sets the persistent root, the campaign in it
    is ``$run``, and the index lives beneath it."""
    products = outputs.get("products_dir")
    if products is None:
        pytest.skip(f"{where} sets no products_dir")
    assert products.rstrip("/").endswith("/$run"), products
    index = outputs.get("index_db")
    if index is not None:
        assert index.startswith(products.rstrip("/") + "/"), (index, products)
