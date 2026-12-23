"""Whatever reruns a reader of the node-local stamps of a finished tile, changed
options and newly added photometry included, cuts the stamps again first: a
reader that ran without them would fail and take the tile's final_cat with it."""

import asyncio

import pytest
from snakemake.exceptions import WorkflowError
from snakemake.settings.types import ExecutionSettings

from tests.workflow.harness import Campaign
from tests.workflow.test_resume import seed_outputs

TRACTOR = {"band_dirs": ["/bands"], "bands": "r,i", "dust_map": "/dust.fits"}
FROSTZ = {"bundle": "/frostz.npz"}


def _finish(campaign, resolve_dag):
    """Leave the campaign as a run does: every output there and its params on
    record, but the stamps gone with their node."""
    campaign.write_config()
    seed_outputs(campaign, resolve_dag)
    with resolve_dag(campaign) as dag:
        dag.workflow.execution_settings = ExecutionSettings()
        for job in dag.jobs:
            asyncio.run(dag.workflow.persistence.finished(job))
    for tile in campaign.ready:
        campaign.tile_manifest(tile, "x").with_name("stamps_on_node").unlink()


@pytest.fixture
def finished(tmp_path, resolve_dag):
    """A campaign whose every job has run, and whose scratch is kept."""
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    campaign.config.update(clean=False, clean_tiles=False)
    _finish(campaign, resolve_dag)
    return campaign


def _needed(dag):
    return {(job.rule.name, job.wildcards_dict.get("tile"))
            for job in dag.workflow.dag.needrun_jobs()}


@pytest.mark.parametrize("extra", [
    {"tractor": TRACTOR},
    {"tractor": TRACTOR, "frostz": FROSTZ},
    {"tractor": TRACTOR, "frostz": {**FROSTZ, "fused_with_tractor": False}},
], ids=["tractor", "fused", "standalone_frostz"])
def test_the_catalogue_is_remade_with_its_stamps(finished, resolve_dag, extra):
    finished.config.update(extra)
    finished.write_config()
    with resolve_dag(finished) as dag:
        needed = _needed(dag)
    for tile in finished.ready:
        assert ("tile_tractor", tile) in needed
        assert ("tile_make_cat", tile) in needed
        assert ("tile_cutouts", tile) in needed
        assert ("tile_vignets", tile) in needed
        assert ("tile_ngmix", tile) in needed


STAMPS_ON = {"tile_cutouts", "tile_vignets", "tile_ngmix", "tile_merge_cats", "tile_make_cat"}


@pytest.mark.parametrize("psf", ["fp_global", "stack5"])
@pytest.mark.parametrize("change, first", [
    ({"tractor": {**TRACTOR, "n_iter": 20}}, "tile_tractor"),
    ({"metacal_noise": "fixnoise", "per_image_detection": False}, "tile_ngmix"),
    ("a photometry table is deleted", "tile_tractor"),
    (None, None),
], ids=["photometry", "shapes", "table", "nothing"])
def test_what_changes_on_a_finished_tile_cuts_its_stamps_again(
        tmp_path, resolve_dag, psf, change, first):
    """Whether or not the PSF waits for the photometry's colours."""
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    campaign.config.update(clean=False, clean_tiles=False, tractor=TRACTOR,
                           frostz=FROSTZ, psfex_reg_prior=psf)
    _finish(campaign, resolve_dag)
    if isinstance(change, dict):
        campaign.config.update(change)
        campaign.write_config()
    elif change:
        for tile in campaign.ready:
            campaign.final_cat(tile).with_name(f"tractor_phot-{tile}.parquet").unlink()
    with resolve_dag(campaign) as dag:
        needed = _needed(dag)
    if change is None:
        assert not needed
        return
    for tile in campaign.ready:
        rules = {rule for rule, t in needed if t == tile}
        assert STAMPS_ON | {first} <= rules
        assert not rules & {"tile_detect", "tile_exp_forest"}


def test_more_workers_rerun_nothing(tmp_path, resolve_dag):
    """The number of processes reaches the module and leaves what makes
    Snakemake rerun a finished job, its params and its shell template, alone."""
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    workers = {"tile_tractor": "SP_TRACTOR_N_WORKERS", "tile_frostz": "SP_FROSTZ_WORKERS"}
    triggers = []
    for n in (1, 5):
        campaign.config.update(
            tractor={**TRACTOR, "n_workers": n},
            frostz={**FROSTZ, "fused_with_tractor": False, "n_workers": n})
        campaign.write_config()
        with resolve_dag(campaign) as dag:
            triggers.append(sorted(
                (job.rule.name, str(job.wildcards), str(job.rule.shellcmd),
                 str(dict(job.params.items()))) for job in dag.jobs))
            for rule, name in workers.items():
                for job in dag.jobs_for(rule):
                    assert f"export {name}={n}\n" in job.shellcmd
    assert triggers[0] == triggers[1]


def test_photometry_takes_eight_cores_unless_the_run_says(tmp_path, resolve_dag):
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    for given, workers in (({}, 8), ({"n_workers": 12}, 12)):
        campaign.config["tractor"] = {**TRACTOR, **given}
        campaign.write_config()
        with resolve_dag(campaign) as dag:
            for job in dag.jobs_for("tile_tractor"):
                assert job.threads == workers


def test_reclaimed_exposures_refuse_new_photometry_and_nothing_else(
        finished, resolve_dag):
    """The stamps cannot be rebuilt, so the run stops before any job; without
    the photometry the finished campaign still plans."""
    for exp in finished.exposures:
        (finished.run_dir / "exp" / exp[:2] / exp / "cleaned.json").touch()
    with resolve_dag(finished) as dag:
        assert ("tile_make_cat", "123.220") not in _needed(dag)
    finished.config["tractor"] = TRACTOR
    finished.write_config()
    with pytest.raises(WorkflowError, match="finished without the photometry.*123.220"):
        with resolve_dag(finished):
            pass
    assert all(finished.final_cat(tile).exists() for tile in finished.ready)
