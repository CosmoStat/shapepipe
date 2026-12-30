"""Resolved-job checks for campaign scope, product paths, and PSF custody."""

import os
import re
import shutil
from collections import Counter
from pathlib import Path

import numpy as np
import pytest
from snakemake.exceptions import WorkflowError

from tests.workflow.harness import Campaign

BASE_RULES = {
    "all", "tile_get_images", "tile_uncompress", "tile_find_exposures",
    "exp_get_images", "exp_split", "exp_weightmask", "exp_psf", "clean_exposure",
    "tile_exp_forest", "tile_merge_headers", "tile_photometry", "tile_vignets",
    "tile_ngmix", "tile_make_cat", "clean_tile",
    "final_cat_merge",
}
PSF_RULES = {"exp_persist", "star_cat_merge", "exp_maps", "exposure_maps"}


def test_rule_set_matches_input_mode(campaign, dag):
    """A PSF gate cannot remove real-PSF products or add them to fake PSFs;
    both data and image_sims default to weightmask."""
    expected = BASE_RULES.copy()
    if campaign.psf_model != "fake":
        expected |= PSF_RULES
    assert dag.rule_names == expected


def test_clean_exposure_waits_on_persist_iff_psf(campaign, dag):
    """An exposure is deleted after what is kept of it is written, and after the
    tiles made of it have read it, which they do: they read the exposures until their final catalogue exists."""
    jobs = dag.jobs_for("clean_exposure")
    assert {job.wildcards.exp for job in jobs} == set(campaign.exposures)
    for job in jobs:
        exp = job.wildcards.exp
        expected = [
            campaign.final_cat(tile)
            for tile, exposures in campaign.tiles.items() if exp in exposures
        ]
        if campaign.psf_model != "fake":
            expected.append(campaign.persist_manifest(exp))
            expected.append(campaign.persist_manifest(exp).parent.parent
                            / "maps" / f"maps-{exp}.hsp")
        assert Counter(map(str, job.input)) == Counter(map(str, expected)), (
            "clean-exposure-waits-on-persist-iff-psf", exp, list(job.input)
        )


def test_final_cat_merge_reads_every_tile(campaign, dag):
    """The merge drops no tile of the list."""
    jobs = dag.jobs_for("final_cat_merge")
    assert len(jobs) == 1
    assert Counter(map(str, jobs[0].input)) == Counter(
        str(campaign.final_cat(tile)) for tile in campaign.tiles
    )


def test_products_use_products_dir_and_run_name(campaign, dag):
    """Neither scratch nor a directory basename can name durable products."""
    expected = {
        "tile_make_cat": {
            campaign.final_cat(tile) for tile in campaign.tiles
        },
        "final_cat_merge": {
            campaign.products_dir / f"final_cat_{campaign.name}.hdf5"
        },
        "star_cat_merge": set(),
        "exp_persist": set(),
    }
    if campaign.psf_model != "fake":
        expected["star_cat_merge"] = {
            campaign.products_dir / f"full_starcat_{campaign.name}.hdf5"
        }
        expected["exp_persist"] = {
            campaign.persist_manifest(exp) for exp in campaign.exposures
        }
    output_names = {"tile_make_cat": "final_cat", "exp_persist": "manifest"}
    for rule, paths in expected.items():
        actual = {
            Path(getattr(job.output, output_names[rule]) if rule in output_names else job.output[0])
            for job in dag.jobs_for(rule)
        }
        assert actual == paths, (rule, actual, paths)
        assert all(
            path.is_relative_to(campaign.products_dir) for path in actual
        )
    for job in dag.jobs_for("exp_persist"):
        assert Path(job.params.dest) == (
            campaign.products_dir / "exp" / job.wildcards.exp[:2]
            / job.wildcards.exp / "psf"
        )
    for rule in ("final_cat_merge", "star_cat_merge"):
        for job in dag.jobs_for(rule):
            assert rule == "star_cat_merge" or f"--campaign '{campaign.name}'" in job.shellcmd
    assert dag.namespace["CAMPAIGN"] == campaign.name
    assert Path(dag.namespace["INDEX_DB"]) == campaign.index_db


def test_exposure_maps_are_campaign_targets(campaign, dag):
    """Fitted-PSF campaigns publish all four maps on the persistent root."""
    jobs = dag.jobs_for("exposure_maps")
    if campaign.psf_model == "fake":
        assert not jobs
        return
    assert len(jobs) == 1
    expected = {campaign.products_dir / f"{name}_{campaign.name}.hsp"
                for name in ("npoint", "ntaken", "nexp", "nflagged")}
    assert set(map(Path, jobs[0].output)) == expected
    assert expected <= set(map(Path, dag.jobs_for("all")[0].input))
    for name in ("npoint", "ntaken", "nexp", "nflagged"):
        assert f"--{name} " in jobs[0].shellcmd


def test_missing_run_fails_during_parse(campaign, resolve_dag):
    """Explicit paths cannot bypass the required campaign name diagnostic."""
    campaign.omit_run()
    with pytest.raises(WorkflowError, match=(
        r"for machine='candide', input_type="
        r".*: run\. Set them in your run config\."
    )):
        with resolve_dag(campaign):
            pytest.fail("a campaign without run: must fail at parse time")


def test_a_key_that_is_gone_fails_during_parse(campaign, resolve_dag):
    campaign.config["photometry"] = {"fused_with_tractor": False}
    campaign.write_config()
    with pytest.raises(SystemExit, match="photometry.fused_with_tractor"):
        with resolve_dag(campaign):
            pass


def test_excluded_dateline_tile_is_refused_during_parse(tmp_path, resolve_dag):
    """A data batch cannot plan a tile excluded from the catalogue."""
    campaign = Campaign(tmp_path / "campaign", "data", "fitted")
    with campaign.tile_list.open("a") as f:
        f.write("579.253\n")
    with pytest.raises(ValueError, match="579.253"):
        with resolve_dag(campaign):
            pass


def test_plain_variables_of_the_launch_shell_change_nothing(
        tmp_path, resolve_dag):
    """A campaign launched from a shell that exports other options plans exactly
    the campaign launched from a clean one."""
    commands = []
    for env in ({}, STALE):
        with resolve_dag(Campaign(tmp_path / f"campaign{len(env)}", "data", "fitted"),
                         launch_env=env) as dag:
            commands.append(dag.commands())
    assert commands[0] == commands[1]


def test_a_run_that_keeps_its_work_deletes_nothing(tmp_path, resolve_dag):
    campaign = Campaign(tmp_path / "campaign", "data", "fitted")
    campaign.config["clean"] = False
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        assert not {"clean_exposure", "clean_tile"} & dag.rule_names


def test_before_the_exposures_are_known_only_the_images_are_planned(
        tmp_path, resolve_dag):
    """`prepare_all_tiles` runs before any exposure list exists."""
    campaign = Campaign(tmp_path / "campaign", "data", "fitted")
    shutil.rmtree(campaign.run_dir)
    with resolve_dag(campaign, target="prepare_all_tiles") as dag:
        assert dag.rule_names == {
            "prepare_all_tiles", "tile_get_images", "tile_uncompress",
            "tile_find_exposures"}
        assert len(dag.jobs_for("tile_get_images")) == len(campaign.tiles)


STALE = {"SP_SEG_VIGNET": "True", "SP_BLEND_HANDLING": "uberseg",
         "SP_EXP_MASK_RUNNER": "weightmask_runner",
         "SP_NGMIX_WEIGHT_SOURCE": "exposure_weight",
         "SP_GIVEN_PSF_DIR": "/psf"}


@pytest.mark.parametrize("prefix", ["APPTAINERENV_", "SINGULARITYENV_"])
@pytest.mark.parametrize("name", sorted(STALE))
def test_variables_that_would_enter_the_container_are_refused(
        tmp_path, resolve_dag, prefix, name):
    """A PREFIX_SP_* variable passes --cleanenv into every job and shows in no
    planned command, so the run stops and names it."""
    campaign = Campaign(tmp_path / "campaign", "data", "fitted")
    campaign.write_config()
    with pytest.raises(WorkflowError, match=f"{prefix}{name}.*apptainer_args"):
        with resolve_dag(campaign, launch_env={prefix + name: STALE[name]}):
            pytest.fail("the variable must fail at parse time")


def test_the_gpu_servers_addresses_enter_the_container(tmp_path, resolve_dag):
    campaign = Campaign(tmp_path / "campaign", "data", "fitted")
    campaign.write_config()
    servers = {f"APPTAINERENV_{name}": "server.sock" for name in (
        "SP_JAX_SERVER", "SP_NGMIX_SERVER")}
    with resolve_dag(campaign, launch_env=servers):
        assert {name: os.environ.get(name) for name in servers} == servers


def test_hsc_z_dir_reaches_ngmix_and_the_merge(tmp_path, resolve_dag):
    """hsc_z_dir exports SP_HSC_Z_DIR to tile_ngmix and appends the z columns
    to the merged catalogue's list, with per-image detection too, on both
    numba and jax."""
    hsc_z = tmp_path / "hsc_z"
    hsc_z.mkdir()
    for backend in ("numba", "jax"):
        campaign = Campaign(tmp_path / f"rz-{backend}", "data", "fitted")
        campaign.config.update(hsc_z_dir=str(hsc_z), ngmix_backend=backend)
        campaign.write_config()
        with resolve_dag(campaign) as dag:
            for job in dag.jobs_for("tile_ngmix"):
                assert f"export SP_HSC_Z_DIR='{hsc_z}'" in job.params.pre
                assert f"export SP_NGMIX_BACKEND='{backend}'" in job.params.pre
            (merge,) = dag.jobs_for("final_cat_merge")
            # The z columns follow final_cat.param in the composed list, however
            # the composition is spelled (cat a b, or cat a; cat b).
            assert re.search(r"final_cat\.param'.*final_cat_hsc_z\.param'",
                             merge.shellcmd)


def test_five_bands_on_data_fit_subaru_z_and_g(tmp_path, resolve_dag):
    """With photometry the shape fit takes Subaru's z and g from inputs.tiles, unless
    the run turns one off. Weights without colours in g stop a run that fits g."""
    bands = {"photometry": {"bands": "u,g,r,i,z"}}
    for name, extra, on in (("both", {}, "ZG"), ("no-g", {"hsc_g_dir": ""}, "Z")):
        campaign = Campaign(tmp_path / name, "data", "fitted")
        campaign.config.update(bands | extra)
        campaign.write_config()
        with resolve_dag(campaign) as dag:
            for job in dag.jobs_for("tile_ngmix"):
                for band in "ZG":
                    folder = f"{campaign.root}/inputs/{campaign.name}/tiles" if band in on else ""
                    assert f"export SP_HSC_{band}_DIR='{folder}'" in job.params.pre
                assert f"export SP_HSC_G_COLOUR='{int('G' in on)}'" in job.params.pre
        np.savez(tmp_path / "older.npz", b_ln=0.0)
        campaign.config["photometry"] = bands["photometry"] | {
            "photoz_weights": str(tmp_path / "older.npz")}
        campaign.write_config()
        if "G" in on:
            with pytest.raises(WorkflowError, match="no colours in Subaru g"):
                with resolve_dag(campaign):
                    pass
        else:
            with resolve_dag(campaign):
                pass


def test_subaru_g_is_fitted_only_where_a_run_asks_for_it(tmp_path, resolve_dag):
    """Without photometry, hsc_g_dir exports SP_HSC_G_DIR and appends the g
    columns; without it neither."""
    hsc_g = tmp_path / "hsc_g"
    hsc_g.mkdir()
    for name, folder in (("off", ""), ("on", str(hsc_g))):
        campaign = Campaign(tmp_path / name, "data", "fitted")
        campaign.config.update(hsc_g_dir=folder)
        campaign.write_config()
        with resolve_dag(campaign) as dag:
            for job in [*dag.jobs_for("tile_photometry"), *dag.jobs_for("tile_ngmix")]:
                assert f"export SP_HSC_G_DIR='{folder}'" in job.params.pre
            (merge,) = dag.jobs_for("final_cat_merge")
            for param in ("final_cat_hsc.param", "final_cat_hsc_g.param"):
                assert (param in merge.shellcmd) == bool(folder)


def test_every_step_is_told_the_threads_it_declares(tmp_path, resolve_dag):
    """The modules' pools follow the rule's threads, not the node's cores, from
    the first command of its shell on."""
    bands = tmp_path / "bands"
    bands.mkdir()
    dust = tmp_path / "dust.fits"
    dust.touch()
    bundle = tmp_path / "frostz.npz"
    np.savez(bundle, b_ln_hsc_g=0.0)
    campaign = Campaign(tmp_path / "threads", "data", "fitted")
    campaign.config.update(
        photometry={"band_dirs": [str(bands)], "bands": "r,i", "dust_map": str(dust),
                    "photoz_weights": str(bundle)},
    )
    campaign.write_config()
    with resolve_dag(campaign) as dag:
        steps = [job for job in dag.jobs if "shapepipe_run" in (job.shellcmd or "")]
        assert {"exp_psf", "tile_photometry", "tile_make_cat"} <= {
            job.rule.name for job in steps}
        for job in steps:
            assert job.shellcmd.startswith(
                f"export SP_THREADS={job.threads} NUMBA_NUM_THREADS={job.threads}"
                " OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1\n"
            )
        density = {job.rule.name: job.rule.priority / job.threads for job in dag.jobs}
        assert density["tile_make_cat"] > density["tile_photometry"] > density["tile_vignets"] > density["tile_ngmix"]


def test_a_tile_that_can_finish_goes_before_new_exposures(dag):
    """Per-core priority density (priority / threads) puts every tile stage
    ahead of new exposures, masks ahead of splits, multi-core tile stages
    ahead of single-core ngmix chunks, and exposure persistence/cleanup at
    tile_make_cat priority so finished exposures free disk immediately."""
    density = {job.rule.name: job.rule.priority / job.threads for job in dag.jobs}
    exposure = {r: d for r, d in density.items()
                if r.startswith("exp_") and r not in ("exp_get_images", "exp_persist", "exp_maps")}
    tile = {r: d for r, d in density.items() if r.startswith("tile_")
            and r not in ("tile_get_images", "tile_uncompress", "tile_find_exposures")}
    assert min(tile.values()) > max(exposure.values())
    assert exposure["exp_split"] > 0
    if "exp_weightmask" in exposure:
        assert exposure["exp_psf"] > exposure["exp_weightmask"] > exposure["exp_split"]
    assert density["tile_vignets"] > density["tile_ngmix"]
    for rule_name in ("exp_persist", "exp_maps", "clean_exposure", "clean_tile"):
        if rule_name in density:
            assert density[rule_name] == density["tile_make_cat"]
    assert density["tile_make_cat"] == max(density.values())


def test_tile_make_cat_reads_exposure_maps_iff_psf_is_fitted(campaign, dag):
    """Fitted-PSF runs feed each tile's exposure maps into tile_make_cat for N_POINT."""
    for job in dag.jobs_for("tile_make_cat"):
        tile = job.wildcards.tile
        expected = [
            str(campaign.products_dir / "exp" / exp[:2] / exp / "maps" / f"maps-{exp}.hsp")
            for exp in campaign.tiles[tile]
        ]
        if campaign.psf_model == "fitted":
            assert set(expected) <= set(map(str, job.input))
            assert f"export SP_EXP_MAP_PATHS='{','.join(expected)}'" in job.params.pre
        else:
            assert not any("maps-" in str(p) for p in job.input)
            assert "SP_EXP_MAP_PATHS" not in job.params.pre


def test_mixed_band_tile_list_sets_per_tile_photometry_and_hsc_z(tmp_path, resolve_dag):
    """One shard mixes tiles with different bands via `<tile> <bands>` in tiles.txt
    while run.yaml leaves photometry.bands at config.yaml's `u,g,r,i,z/z2` default."""
    campaign = Campaign(tmp_path / "mixed", "data", "fitted")
    del campaign.config["photometry"], campaign.config["gaia_binary_cat"]
    campaign.apply_example("self_contained")
    campaign.tile_list.write_text("123.220 u,g,r,i,z\n124.220 u,r\n")
    campaign.write_config()

    tiles_dir = campaign.root / "inputs" / campaign.name / "tiles"
    with resolve_dag(campaign) as dag:
        photometry = {j.wildcards.tile: j.params.pre for j in dag.jobs_for("tile_photometry")}
        assert "export SP_BANDS='u,g,r,i,z'" in photometry["123.220"]
        assert "export SP_BANDS='u,r'" in photometry["124.220"]
        assert f"export SP_HSC_Z_DIR='{tiles_dir}'" in photometry["123.220"]
        assert "/no_hsc_z'" in photometry["124.220"]

        ngmix = {j.wildcards.tile: j for j in dag.jobs_for("tile_ngmix")
                 if j.wildcards.chunk == "1"}
        assert f"export SP_HSC_Z_DIR='{tiles_dir}'" in ngmix["123.220"].params.pre
        assert f"export SP_HSC_G_DIR='{tiles_dir}'" in ngmix["123.220"].params.pre
        assert ngmix["123.220"].resources.mem_mb == 3600
        assert "/no_hsc_z'" in ngmix["124.220"].params.pre
        assert "/no_hsc_g'" in ngmix["124.220"].params.pre
        assert ngmix["124.220"].resources.mem_mb == 1600

        (merge,) = dag.jobs_for("final_cat_merge")
        for name in ("hsc_z", "hsc_g", "per_image", "colour", "tractor", "frostz", "aperture"):
            assert f"final_cat_{name}.param" in merge.shellcmd

    # Unknown band on a tile line is refused at parse time.
    campaign.tile_list.write_text("123.220 u,y\n124.220 u,r\n")
    with pytest.raises(WorkflowError, match="tile 123.220:.*unknown y"):
        with resolve_dag(campaign):
            pytest.fail("unknown per-tile band must fail at parse time")


def test_tile_ngmix_does_not_wait_on_tile_vignets(campaign, dag):
    """tile_ngmix evaluates its own PSF stamps and runs alongside tile_vignets."""
    for job in dag.jobs_for("tile_ngmix"):
        inputs = [str(p) for p in job.input]
        assert not any("tile_vignets" in p for p in inputs)
        assert any("tile_photometry" in p for p in inputs)
        assert any("exp_forest" in p for p in inputs)


def test_tile_make_cat_archives_tile_logs_in_products(campaign, dag):
    """Each tile's step logs and manifests are packed into products beside its catalogue."""
    expected = {
        campaign.products_dir / "tiles" / tile[:2] / tile / f"tile_logs-{tile}.tar.gz"
        for tile in campaign.tiles
    }
    actual = {Path(job.output.tile_logs) for job in dag.jobs_for("tile_make_cat")}
    assert actual == expected
    for job in dag.jobs_for("tile_make_cat"):
        assert "pack_tile_logs.py" in job.shellcmd
    for job in dag.jobs_for("tile_photometry"):
        assert ("pack_tile_logs.py --save-from" in job.shellcmd) == bool(
            campaign.config.get("clean", True)
        )

