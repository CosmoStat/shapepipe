"""The Gaia stars around each exposure: fetched when the PSF fit needs them and
the run config names no file that holds them."""

import pytest
from snakemake.exceptions import WorkflowError

from tests.workflow.harness import Campaign
from tests.workflow.test_resume import seed_outputs

VETO = {"psf_star_selection": "star_selection_hsm_gaia_90", "gaia_binary_cat": ""}
COLOUR = {"psfex_reg_prior": "stack5", "tractor": {"bands": "u,r"},
          "frostz_photoz": True}


def _campaign(path, mode="data", psf="psfex", **config):
    campaign = Campaign(path, mode, psf)
    campaign.config.update(config)
    campaign.write_config()
    return campaign


def _exports(job):
    """The Gaia variables a job exports."""
    return dict(line.removeprefix("export ").replace("'", "").split("=", 1)
                for line in job.params.pre.split("\n") if line.startswith("export SP_GAIA_"))


@pytest.mark.parametrize("config, names", [
    (VETO, ["SP_GAIA_BINARY_CAT"]),
    (COLOUR, ["SP_GAIA_COLOUR_CAT"]),
    ({**VETO, **COLOUR}, ["SP_GAIA_BINARY_CAT", "SP_GAIA_COLOUR_CAT"]),
])
def test_the_psf_fit_reads_the_stars_fetched_around_its_exposure(
        tmp_path, resolve_dag, config, names):
    campaign = _campaign(tmp_path / "campaign", **config)
    with resolve_dag(campaign) as dag:
        assert len(dag.jobs_for("exp_gaia_stars")) == len(campaign.exposures)
        for job in dag.jobs_for("exp_psf"):
            exp = job.wildcards.exp
            stars = str(campaign.run_dir / "exp" / exp[:2] / exp / "gaia_stars.npz")
            assert stars in map(str, job.input)
            fetched = {k: v for k, v in _exports(job).items() if v == stars}
            assert fetched == dict.fromkeys(names, stars)
        for job in dag.jobs_for("exp_gaia_stars"):
            assert f"image-{job.wildcards.exp}.fitsfz" in job.shellcmd
        for job in dag.jobs_for("tile_vignets"):
            assert not _exports(job)


def test_files_the_run_config_names_are_read_instead(tmp_path, resolve_dag):
    mine = tmp_path / "mine.npz"
    mine.touch()
    config = {**VETO, **COLOUR, "gaia_binary_cat": str(mine)}
    with resolve_dag(_campaign(tmp_path / "one", **config)) as dag:
        for job in dag.jobs_for("exp_psf"):
            exports = _exports(job)
            assert exports["SP_GAIA_BINARY_CAT"] == str(mine)
            assert exports["SP_GAIA_COLOUR_CAT"].endswith("/gaia_stars.npz")
    bpz = tmp_path / "bpz"
    bpz.mkdir()
    for k, colours in enumerate(({"gaia_colour_cat": str(mine)}, {"bpz_dir": str(bpz)},
                                 {"own_star_colour_cat": str(mine)})):
        with resolve_dag(_campaign(tmp_path / f"all{k}", **config, **colours)) as dag:
            assert "exp_gaia_stars" not in dag.declared_rule_names


def test_a_dr4_selection_reads_the_file_of_the_whole_survey(tmp_path, resolve_dag):
    """Never the DR3 binaries fetched around the exposure, whose veto is another."""
    campaign = _campaign(tmp_path / "campaign", gaia_binary_cat="",
                         psf_star_selection="star_selection_hsm_gaia_dr4", **COLOUR)
    dr4 = campaign.root / "inputs/aux/gaia_dr4_unions.h5"
    with pytest.raises(WorkflowError, match=f"{dr4} is missing.*build_gaia_dr4_unions.py"):
        with resolve_dag(campaign):
            pass
    dr4.touch()
    with resolve_dag(campaign) as dag:
        for job in dag.jobs_for("exp_psf"):
            exports = _exports(job)
            assert exports["SP_GAIA_BINARY_CAT"] == str(dr4)
            assert exports["SP_GAIA_COLOUR_CAT"].endswith("/gaia_stars.npz")


@pytest.mark.parametrize("mode, psf", [
    ("data", "psfex"), ("image_sims", "psfex"), ("image_sims", "fake")])
def test_a_fit_without_gaia_and_a_simulation_fetch_none(
        tmp_path, resolve_dag, mode, psf):
    config = {"psfex_reg_prior": "stack5"} if mode == "image_sims" else {}
    with resolve_dag(_campaign(tmp_path / "campaign", mode, psf, **config)) as dag:
        assert "exp_gaia_stars" not in dag.declared_rule_names


@pytest.mark.parametrize("mode, config, key", [
    ("image_sims", VETO, "gaia_binary_cat"),
    ("data", {**VETO, "gaia_binary_cat": "/no/such.npz"}, "gaia_binary_cat"),
    ("data", {**COLOUR, "gaia_colour_cat": "/no/such.npz"}, "gaia_colour_cat"),
])
def test_a_file_nothing_fetches_must_be_there(tmp_path, resolve_dag, mode, config, key):
    with pytest.raises(WorkflowError, match=key):
        with resolve_dag(_campaign(tmp_path / "campaign", mode, "psfex", **config)):
            pass


def test_another_tile_reruns_no_finished_exposure(tmp_path, resolve_dag):
    campaign = _campaign(tmp_path / "campaign", **VETO, **COLOUR,
                         clean=False, clean_tiles=False)
    tile = campaign.tile_list.read_text().splitlines()[1]
    campaign.tile_list.write_text(next(t for t in campaign.ready if t != tile) + "\n")
    seed_outputs(campaign, resolve_dag)
    campaign.tile_list.write_text("\n".join(campaign.ready) + "\n")
    with resolve_dag(campaign) as dag:
        needed = {(job.rule.name, job.wildcards_dict.get("exp"))
                  for job in dag.workflow.dag.needrun_jobs()}
    finished = {e for t in campaign.ready if t != tile for e in campaign.ready[t]}
    assert ("tile_detect", None) in needed
    assert not {(rule, exp) for rule in ("exp_gaia_stars", "exp_psf")
                for exp in finished} & needed
