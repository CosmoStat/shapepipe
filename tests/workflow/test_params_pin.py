"""Campaign-boundary checks on the shell and params.pre rerun surface."""

import json
from pathlib import Path

import pytest

from tests.workflow.harness import Campaign
from tests.workflow.params import params_pin

PIN = Path(__file__).with_name("params_pin.json")
# The plan of examples/psfex_and_round_filter.yaml, which reproduces older runs.
PSFEX_PIN = Path(__file__).with_name("params_pin_psfex_and_round_filter.json")
# The plan of examples/catalogue_joined.yaml, the whole-survey run's. The pins
# cover commands, not script hashes: see README.md, "Campaign-boundary pin".
CATALOGUE_JOINED_PIN = Path(__file__).with_name(
    "params_pin_catalogue_joined.json")
# The same with blend_handling: noisefill.
NOISEFILL_PIN = Path(__file__).with_name("params_pin_noisefill.json")
BOUNDARY_MESSAGE = (
    "params.pre is a rerun trigger under both profiles; this change reruns "
    "every finished unit of a resumed campaign — land it at a campaign "
    "boundary and update the pin"
)


def test_unit_pre_changes_at_campaign_boundary(psfex_dag, pytestconfig):
    """A shared prologue or per-rule shell edit must move the reviewed pin."""
    actual = params_pin(psfex_dag)
    if pytestconfig.getoption("--update-params-pin"):
        PIN.write_text(json.dumps(actual, indent=2, sort_keys=True) + "\n")
    assert PIN.is_file(), BOUNDARY_MESSAGE
    assert actual == json.loads(PIN.read_text()), BOUNDARY_MESSAGE


@pytest.mark.parametrize("pin, example, extra", [
    (PSFEX_PIN, "psfex_and_round_filter", {}),
    (CATALOGUE_JOINED_PIN, "catalogue_joined", {}),
    (NOISEFILL_PIN, "catalogue_joined", {"blend_handling": "noisefill"}),
], ids=["psfex_and_round_filter", "catalogue_joined", "noisefill"])
def test_example_plans_change_at_campaign_boundary(
        tmp_path, resolve_dag, pytestconfig, pin, example, extra):
    """The same pin for campaigns of the examples that reproduce older runs."""
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    campaign.apply_example(example, **extra)
    with resolve_dag(campaign) as dag:
        actual = params_pin(dag)
    if pytestconfig.getoption("--update-params-pin"):
        pin.write_text(json.dumps(actual, indent=2, sort_keys=True) + "\n")
    assert pin.is_file(), BOUNDARY_MESSAGE
    assert actual == json.loads(pin.read_text()), BOUNDARY_MESSAGE


def test_params_pin_ignores_fixture_root(tmp_path, resolve_dag):
    """A different temporary campaign directory cannot require a new pin."""
    pins = []
    for directory in ("first-root", "another-root"):
        campaign = Campaign(tmp_path / directory, "data", "psfex")
        with resolve_dag(campaign) as dag:
            pins.append(params_pin(dag))
    assert pins[0] == pins[1], "normalise fixture paths before hashing"


def test_params_is_a_rerun_trigger_under_both_profiles(profile):
    """Neither cluster profile can silently disable the protected trigger."""
    assert "params" in profile["rerun-triggers"], BOUNDARY_MESSAGE
