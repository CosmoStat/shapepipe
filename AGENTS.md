# ShapePipe

ShapePipe is a galaxy shape-measurement pipeline for weak-lensing cosmology (object detection, PSF modelling, and shape measurement from survey images to calibrated shear catalogues). Development focuses on a tight loop between the pipeline and image simulations; reproducibility and clarity matter more than breadth.

## Environment

ShapePipe needs system tools (Source Extractor, PSFEx), MPI, and a pinned scientific-Python stack, so the container (`ghcr.io/cosmostat/shapepipe:<branch>`) is the source of truth.

- **Dependencies:** declare floor ranges in `pyproject.toml`; exact pins live in `uv.lock` (never hand-edited; Renovate keeps it current). System packages live in `Dockerfile`.
- **Running, shadowing, and rebuilding:** see `docs/source/container.md` and `docs/source/installation.md` for read-only SIF vs writable sandbox usage, `PYTHONPATH` shadowing without an image rebuild, and the remote-build / local-pull loop (do not run `apptainer build` on quota-limited clusters).
- **CI:** `.github/workflows/deploy-image.yml` builds the image and runs the test suite, example pipeline, and binary smokes inside it on every PR and push; there is no separate test workflow. See `cd.yml` for versioned API-doc builds.

## Invariants and workflow traps

See `tests/README.md`, `workflow/README.md`, and `docs/source/workflow.md` for directory structure and Snakemake orchestration details.

- **No catalogue-version or sky-patch branching:** nothing in the code branches on `v1.3`..`v1.6` or `v2.0`, and there are no sky patches (`P1`..`P9`); a campaign is a tile list and a catalogue version is the git tag that produced it. Keep the version-free bash job scripts (`scripts/sh/run_job_sp_canfar_v2.0.bash`, `job_sp_canfar_v2.0.bash`, `job_list_help.bash`, `functions.sh`): `sp_validation`'s image-simulation workflow calls them.
- **Completeness counts:** a stage's product count is checked against its `expect` in `workflow/scripts/completeness.py`; update both together. `tile_detect`'s catalogue-match record is read only when exactly one `sexcat*.fits` exists and is skipped without error otherwise.
- **Live `workflow/bin/sp` safety:** bash reads `workflow/bin/sp` while running. While jobs run from a checkout, write a replacement beside it and atomically `mv` it into place; never edit it in place.
- **Reclaimed scratch:** `tile_ngmix` chunk directories are Snakemake `temp()` outputs (logs are copied to `<tile>/logs/modules/<run name>/`), and production reclaims tile scratch (`clean_tile.py`) and split exposure products (`clean_exposure.py`). Stamp-level checks on a real tile need a private rebuild (see `scripts/validation/masked_pixels/tile_defect_flags.md`).
- **PSF hold-out stars:** PSF validation catalogues (`validation_psf-*`, merged into `full_starcat_<run>.hdf5`) hold only the hold-out stars (10%, or 20% with `psf_star_selection` `star_selection` and `star_selection_hsm_gaia`) and, with `star_selection_gaia_single` and the DR4 selections, every star kept out of the fit for another reason (`GAIA_BINARY` 1, a binary, or 2, not certainly single; ρ and τ statistics take 0), with the model fitted to the others interpolated at them (`HSM_*_PSF`) and the model galaxies receive (`HSM_*_PSF_GAL` at the same magnitude, `HSM_*_PSF_GAL_ZEROFLUX` as galaxies get it), which some `psfex_reg_prior` values also fit to the hold-out stars unless `psf_galaxies_held_out` is set.

## Development workflow

- **`develop` is the integration branch** (`main` / `master` are release branches). Redesign what you touch into the cleanest shape rather than stapling onto an old design. Open a PR when a human should review the change (a new interface, a change in a scientific quantity, or anything collaborators run by hand).
- **Rapid iteration:** a PR that changes science defaults does not need a completed full rerun to merge — state what the rerun is expected to show and verify on the real fixture (`.claude/skills/verify/SKILL.md`).
- **Project knowledge:** durable decisions live in PRs, issues, docstrings, `docs/`, and `astra.yaml`. Any local `.felt/` directory is gitignored and machine-local.

## Scientific decisions (`astra.yaml`)

`astra.yaml` and `analyses/<stage>/astra.yaml` hold the ASTRA 0.1 scientific decision record (`baseline_run1` and `committed` universes). Membership test: a choice belongs in `astra.yaml` if a different defensible option would change which objects enter the shear catalogue or the numbers attached to them (workflow policy stays in PRs and CosmoStat/shapepipe#848).

- **Tag placement:** in Python, place `@sc [decision:<id>]` in the docstring of the module, class, or function it governs, or in a comment directly above a module-level statement; a `# @sc` comment inside a function body has no site and fails `test_decisions.py`. In config files, preserve format rules (e.g., SExtractor `.conv` requires `CONV` on line 1) and run the real tool after tagging.
- **Snakemake stays in production** while `lc` reproduces its outputs stage by stage from `astra.yaml`.
- **Keep the record in sync:** when a change moves what the pipeline measures, amend `astra.yaml` (or `analyses/<stage>/astra.yaml`), pin the selected option in the `committed` universe, and note it in the PR body. Use `uvx --prerelease allow astra-tools@0.3.0rc5 guide` / `spec` for schema details.

## Verification

- Inspect `@sc` tags and decisions on touched sites:
  ```bash
  python -m tests.helpers.decisions <path>[:<line>]
  python -m tests.helpers.decisions --decision <id>
  python -m tests.helpers.decisions --diff origin/develop
  ```
- Validate the ASTRA spec before committing:
  ```bash
  uvx --prerelease allow astra-tools@0.3.0rc5 validate --verify-evidence
  ```
- Run tests inside the container (module tests also read `astra.yaml`, so run more than `test_decisions.py` after ASTRA changes):
  ```bash
  pytest --ignore=tests/science
  ```
- Run the real-data 1-tile fixture check before committing science or workflow changes (see `.claude/skills/verify/SKILL.md`):
  ```bash
  uv run workflow/scripts/verify.py --stage <stage> --baseline <baseline-dir> --out <out-dir>
  ```
