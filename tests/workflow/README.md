# Workflow DAG checks

These checks need snakemake, which is a host tool and not in the image. Run them
in the development container with snakemake installed on top (a writable sandbox,
or a throwaway container), in the version that `workflow/bin/sp` installs:

```bash
uv pip install $(sed -n 's/^SNAKEMAKE=//p' workflow/bin/sp)
python -m pytest tests/workflow -o addopts='' -q -p no:cacheprovider
```

Where snakemake is absent, the root `conftest.py` leaves this directory out of
collection, so the in-image suite stays green. The image-build CI runs it as its
own step, `Test — workflow DAG (snakemake)`, which installs snakemake first.
These tests check planning, not job execution, container validity, or SLURM group execution.
They need no survey files, cluster access, or nested Apptainer process.

## Campaign and API

`harness.Campaign` writes run YAML, a tile list, exposure lists, and empty prepared-stage manifests under `tmp_path`.
Two tiles use two exposures, one of them shared, and the tile list names one of the tiles twice.
No images are prepared: the exposure lists that the prepare pass would write are written by hand, and the Snakefile plans from them.

The run configuration exercises `machine: candide` and `$base_dir`/`$run` expansion for both input types.
The files all tiles read (the sky masks, the dust map, the photo-z weights) are empty placeholders where that entry looks for them, since the parse stops without them.
Scratch and persistent roots differ, and the products directory's basename deliberately differs from `run:`.
The two modes are `data+psfex` and `image_sims+fake`.
`final_cat_merge` is present in both: it merges galaxy catalogues regardless of the PSF source.
Only `exp_persist` and `star_cat_merge` disappear for fake PSFs.

`resolve()` finds the run config, the image and the state directory as `sp run` does.
It isolates the environment, source cache, bare script imports, and Snakemake's shared global namespace.
An empty image sentinel satisfies parse-time image resolution without deploying software.
No executor starts.

The API sequence is `SnakemakeApi()` → `api.workflow(...)` → `workflow_api.dag(DAGSettings(targets={"all"}, ...))` → `dag_api.printdag()`.
`print_dag_as="dot"` matches Snakemake 9's renderer, which compares the CLI string rather than its enum default.
The resolved jobs come from `workflow_api._workflow.dag.jobs`; this last access is private because the public API exposes graph printing but not Job objects.
`ResolvedDAG` exposes the active rule set, declared rule set, namespace, and `jobs_for(rule)` for input/output, wildcard, params, and rendered-shell inspection.
Jobs retain the rules' thread counts rather than a local `--cores` cap.
The API context remains open while tests inspect jobs and closes before the fixture restores process state.

## Failure modes and mutation probes

Each check has a mutation that must make it fail.
Apply mutations only to a disposable checkout, run the named test, and require assertion failures rather than collection/setup errors.

| Check | Mutation probes |
|---|---|
| `test_rule_set_matches_input_mode` | Invert `PERSISTS_PSF`; omit `star_cat_targets()`; rename `final_cat_merge` to `merge_final_cats`. |
| `test_clean_exposure_waits_on_persist_iff_psf` | Drop the persist edge; make it unconditional under fake PSFs; drop a tile that reads the exposure. |
| `test_final_cat_merge_reads_every_tile` | Drop one tile. |
| `test_products_use_products_dir_and_run_name` | Rename either merged catalogue or the persist manifest; route products to scratch; derive `CAMPAIGN` from the products directory's basename. |
| `test_missing_run_fails_during_parse` | Remove `run` from `run_config.REQUIRED`; literal paths must still receive the required-key diagnostic, not a later `KeyError`. |
