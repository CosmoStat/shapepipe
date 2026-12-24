"""Turning photometry on for finished tiles never leaves tile_make_cat to run
without the node-local stamps it reads: a job that fails there takes the tile's
existing final_cat with it."""

import pytest
from snakemake.exceptions import WorkflowError

from tests.workflow.harness import Campaign
from tests.workflow.test_resume import seed_outputs

def _phot_paths(root):
    bands = root / "bands"
    bands.mkdir(exist_ok=True)
    dust = root / "dust.fits"
    dust.touch()
    bundle = root / "frostz.npz"
    bundle.touch()
    return (
        {"band_dirs": [str(bands)], "bands": "r,i", "dust_map": str(dust)},
        {"bundle": str(bundle)},
    )


@pytest.fixture
def finished(tmp_path, resolve_dag):
    """A campaign whose every job has run, and whose scratch is kept."""
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    campaign.config.update(clean=False, clean_tiles=False)
    campaign.write_config()
    seed_outputs(campaign, resolve_dag)
    return campaign


def _needed(dag):
    return {(job.rule.name, job.wildcards_dict.get("tile"))
            for job in dag.workflow.dag.needrun_jobs()}


@pytest.mark.parametrize("mode", ["tractor", "fused", "standalone_frostz"])
def test_the_catalogue_is_remade_with_its_stamps(finished, resolve_dag, mode):
    tractor, frostz = _phot_paths(finished.root)
    extra = {
        "tractor": {"tractor": tractor},
        "fused": {"tractor": tractor, "frostz": frostz, "gaia_colour_cat": "none"},
        "standalone_frostz": {
            "tractor": tractor,
            "frostz": {**frostz, "fused_with_tractor": False},
            "gaia_colour_cat": "none",
        },
    }[mode]
    finished.config.update(extra)
    finished.write_config()
    with resolve_dag(finished) as dag:
        needed = _needed(dag)
    for tile in finished.ready:
        assert ("tile_tractor", tile) in needed
        assert ("tile_make_cat", tile) in needed
        assert ("tile_vignets", tile) in needed
        assert ("tile_ngmix", tile) in needed


@pytest.mark.parametrize("fused, table, rule", [
    (True, "tractor_phot", "tile_tractor"),
    (True, "frostz_sed", "tile_tractor"),
    (False, "frostz_sed", "tile_frostz"),
])
def test_photometry_that_reruns_remakes_the_stamps_too(
        finished, resolve_dag, fused, table, rule):
    """On tiles that have photometry, whatever reruns it (here a deleted table;
    a changed option schedules the same rule) takes the stamps along."""
    tractor, frostz = _phot_paths(finished.root)
    finished.config.update(
        tractor=tractor, frostz={**frostz, "fused_with_tractor": fused},
        gaia_colour_cat="none")
    finished.write_config()
    seed_outputs(finished, resolve_dag)
    with resolve_dag(finished) as dag:
        assert not _needed(dag)
    for tile in finished.ready:
        finished.final_cat(tile).with_name(f"{table}-{tile}.parquet").unlink()
    with resolve_dag(finished) as dag:
        needed = _needed(dag)
    for tile in finished.ready:
        assert {(rule, tile), ("tile_vignets", tile),
                ("tile_ngmix", tile), ("tile_make_cat", tile)} <= needed


def test_more_workers_rerun_nothing(tmp_path, resolve_dag):
    """The number of processes reaches the module and leaves what makes
    Snakemake rerun a finished job, its params and its shell template, alone."""
    campaign = Campaign(tmp_path / "campaign", "data", "psfex")
    tractor, frostz = _phot_paths(tmp_path)
    workers = {"tile_tractor": "SP_TRACTOR_N_WORKERS", "tile_frostz": "SP_FROSTZ_WORKERS"}
    triggers = []
    for n in (1, 5):
        campaign.config.update(
            tractor={**tractor, "n_workers": n},
            frostz={**frostz, "fused_with_tractor": False, "n_workers": n},
            gaia_colour_cat="none")
        campaign.write_config()
        with resolve_dag(campaign) as dag:
            triggers.append(sorted(
                (job.rule.name, str(job.wildcards), str(job.rule.shellcmd),
                 str(dict(job.params.items()))) for job in dag.jobs))
            for rule, name in workers.items():
                for job in dag.jobs_for(rule):
                    assert f"export {name}={n}\n" in job.shellcmd
    assert triggers[0] == triggers[1]


def test_reclaimed_exposures_refuse_new_photometry_and_nothing_else(
        finished, resolve_dag):
    """The stamps cannot be rebuilt, so the run stops before any job; without
    the photometry the finished campaign still plans."""
    tractor, _ = _phot_paths(finished.root)
    for exp in finished.exposures:
        (finished.run_dir / "exp" / exp[:2] / exp / "cleaned.json").touch()
    with resolve_dag(finished) as dag:
        assert ("tile_make_cat", "123.220") not in _needed(dag)
    finished.config["tractor"] = tractor
    finished.write_config()
    with pytest.raises(WorkflowError, match="finished without the photometry.*123.220"):
        with resolve_dag(finished):
            pass
    assert all(finished.final_cat(tile).exists() for tile in finished.ready)
