# The survey workflow

One command takes UNIONS coadds and exposures to a catalogue of shapes, five-band
photometry, and photo-z. Snakemake plans the steps (`Snakefile`, `rules/*.smk`); each step
runs one `shapepipe_run` inside the container on node-local disk, from a snapshot of the
code taken when the job starts.

Column definitions live in [PRODUCTS.md](PRODUCTS.md); scientific choices live in
`analyses/*/astra.yaml`.

## Run a tile in ten minutes

**1. Once per user**, obtain a CADC proxy certificate (needs [uv](https://docs.astral.sh/uv/)):

```bash
uvx --from cadcutils cadc-get-cert -u <CADC user>   # writes ~/.ssl/cadcproxy.pem
```

**2. Write a tile list and a three-line run config** (`workflow/examples/self_contained.yaml`):

```text
# tiles.txt
186.307
```

```yaml
# my_run.yaml
run: my_campaign
tile_list: /path/to/tiles.txt
machine: candide          # candide, fir, or trillium (or set base_dir, binds, shards)
```

**3. Launch on a node with internet** (login or data-transfer node, in `tmux` or a 1-core job):

```bash
workflow/bin/sp stream -c my_run.yaml
workflow/bin/sp status -c my_run.yaml
```

The first `sp` call installs Snakemake in `~/.cache/shapepipe` and pulls the container
image built by CI from `Dockerfile` and `uv.lock`. `sp stream` splits the tile list into
shards, the tiles of one HEALPix pixel (order 5: 13 in the median, 17 at most), fetches each
shard's images and shared inputs (masks, Gaia catalogues, dust map, photo-z weights) with
checksum verification, keeps Slurm jobs waiting that take one ready shard after another, and
deletes fetched images once finished so the 68 TB survey fits in 1.2 TB.

- **Resumable:** state is what is on disk and in the queue; re-run `sp stream` after any stop.
- **CPU or GPU, whichever comes free first:** `nodes:` names the kinds of node that jobs may
  run on, each with the keys that differ there. Jobs for all of them wait in the queue.
  For high GPU and CPU utilization on mixed clusters, decouple CPU-only exposure preparation
  from GPU tile compute with `shards.phase` (`prep`, `tile`, `auto`) and a `min_ready`
  watermark so GPU jobs launch only once enough prepared shards are ready and share
  job-level persistent GPU servers across concurrent shards (`each_job: 2`):

  ```yaml
  nodes:
    cpu:
      shards: {phase: auto, max_ready: 6}
    gpu:
      shards: {phase: tile, min_ready: 2, each_job: 2, cpus: 16, jobs: 2,
               sbatch: "--partition=pscomp --gres=gpu:L40S:1"}
      ngmix_backend: jax
      apptainer_args: --nv
      pythonpath: /path/to/jax-cuda12-plugin
  ```
  CPU `auto` jobs prepare exposures into `<run_dir>/prepared_exp` (shared across neighbouring
  shards) and publish shards to `queue_ready/` up to `max_ready`, then run full shards or
  drain `queue_ready/` if GPUs are busy. GPU `tile` jobs wait for `min_ready` prepared shards
  (relaxing to 1 at the campaign tail), start persistent `jax-psf` and `ngmix` servers once
  per Slurm job, and run prepared shards back-to-back until `queue_ready/` empties.
- **Several clusters, one campaign:** give the same command on each, with the same tile list
  and the same `shards.claims`, a directory of the archive's vault. A machine claims each
  shard there before it fetches it, and puts its products there, one tar a shard. A
  shard that fails twice on one goes to the others, and so do the unfinished shards of a
  machine not seen for a day. All begin with the first shard; `shards.begin` sends one whose
  jobs wait long to another part of the sky. To take a machine out, stop its `sp stream` and give
  `sp stream --leave`: the others have its shards within the hour.
- **Retries:** a shard that fails twice is set aside and named at the end; re-running tries it again.
- **Safe with existing files:** images already in `inputs.tiles`, `inputs.exposures`, or
  `inputs.held` are symlinked and never deleted. Setting `inputs.compressed` saves
  lossily compressed copies (1/16 noise quantization; ~24 TB for the survey) for reuse.
- **Other exposure kinds (`stream.kind`):** the same `sp stream` / `sp stage` / `sp take` /
  `sp status` loop streams individual Subaru HSC visits (`stream.kind: subaru_visit`,
  `stream.band: g|z`, `stream.visit_list: ...` or `archive`, optional `stream.footprint`
  visit list or coadd chipmap `.npz` to drop non-UNIONS visits) through
  `workflow/scripts/exposure_kinds.py`. Each visit fetches its 104 science chips via
  `stage_cadc.fetch`, fits `tael`'s 104-chip PSF via `python -m shapepipe.utilities.hsc_visit`
  into `<visit>.npz` and `<visit>_stars.npz` (linked into `<products_dir>/{psf,stars}/` so
  `hsc_visit_psf_dir` reads `<products_dir>/psf` directly), deletes raw chips as soon as both
  files are written, and optionally shares/delivers across clusters via `shards.claims` and
  multiple transfer nodes via `stream.fetch_hosts`.
- **Other verbs:** `sp stage -c my_run.yaml` fetches and keeps all images first;
  `sp run -c my_run.yaml` runs all listed tiles as one shard inside your current Slurm
  allocation; `sp container pull` pre-fetches the image.

## What comes out

Each shard writes `<products_dir>/shard_<pixel>/products/`:

- `final_cat_<run>_shard_<pixel>.hdf5` — galaxy shapes, photometry, and photo-z (one table per tile)
- `full_starcat_<run>_shard_<pixel>.hdf5` — PSF validation and fitted stars
- `npoint_`, `ntaken_`, `nexp_`, `nflagged_<run>_shard_<pixel>.hsp` — exposure footprint/defect maps
- `tiles/<prefix>/<tile>/` — per-tile catalogue, `tractor_phot` and `frostz_sed`
- `exp/<prefix>/<exposure>/psf/<exposure>.tar` — PSF models and validation tables (with `shards.publish_exp: true`)

Beside `products/` sit `COMPLETE.json` (written only when every tile finishes), `STATUS.json`
(commit, image, node, timing), `psf_headers.json`, `psf_gate.json`, and `logs/sp.log`.

To verify two runs of the same tiles agree:

```bash
workflow/bin/sp container exec python workflow/scripts/compare_runs.py summarize <dir_a> -o a.json
workflow/bin/sp container exec python workflow/scripts/compare_runs.py summarize <dir_b> -o b.json
workflow/bin/sp container exec python workflow/scripts/compare_runs.py compare a.json b.json
```

## Pipeline stages

`sp run` runs Snakemake in two passes: Pass 1 reads which exposures each tile needs from its
r coadd header (`rules/prepare.smk`), then Pass 2 runs exposures and tiles (`rules/exposure.smk`,
`rules/tile.smk`).

| stage | rules | what it does |
|---|---|---|
| Prepare | `tile_find_exposures` | list contributing r exposures |
| Exposure masks | `exp_get_images`, `exp_split`, `exp_weightmask` | split 40 CCDs; combine delivered flags with local-ratio bad pixels from CADC master flats (`inputs.flats`, unit-flat weights); mask saturation, bleed trails, cosmic rays, satellites; calibrate inverse-variance weights |
| PSF | `exp_psf`, `exp_persist`, `exp_maps` | detect stars, veto manual mask and Gaia DR4 binaries, fit one focal-plane pixel+colour PSF across 40 CCDs, archive `.psf` + validation tables, rasterize footprint/defect maps |
| Detection, photometry & photo-z | `tile_exp_forest`, `tile_merge_headers`, `tile_photometry` | link tile's exposures, merge WCS headers; stack r coadd from our masked exposures, detect on PSF-filtered r coadd, align Subaru z and g for the shapes and take their sky off, multi-band Tractor fluxes (`u,g,r,i,z/z2`), frostz photo-z + spectral moments |
| Galaxy PSF & shapes | `tile_vignets`, `tile_ngmix` (16 chunks) | interpolate per-epoch PSF at galaxy positions/colours; detect and fit metacalibrated shapes (in every one of r, Subaru z and Subaru g that an object has) |
| Assembly & apertures | `tile_make_cat`, `final_cat_merge`, `star_cat_merge`, `exposure_maps` | join the chunks into a catalogue per tile with sky masks, measure per-metacal-image aperture fluxes/photo-z, merge shard catalogues |

## Configuration

Defaults and comments live in [config.yaml](config.yaml). Any unlisted key stops the run.

| keys | purpose |
|---|---|
| `run`, `tile_list`, `machine`, `input_type`, `inputs`, `outputs`, `base_dir`, `binds`, `shards`, `nodes`, `container`, `apptainer_args`, `pythonpath` | campaign identity, paths, machine layout, container |
| `photometry`, `hsc_z_dir`, `hsc_g_dir` | bands (`photometry: {bands: }` runs r-alone shapes), dust map, photo-z weights; Subaru z and g in the shape fit, both on for data (`hsc_z_dir: ""` and `hsc_g_dir: ""` leave them out) |
| `psf_model`, `exposure_masking`, `gaia_star_cat`, `gaia_binary_cat`, `gaia_colour_cat`, `psf_dict` | simulation inputs and PSF/mask mode |
| `psfex_reg_prior`, `psf_galaxies_held_out` | PSF focal-plane prior; hold reserve stars out of galaxy PSF (needed for $\tau_2$) |
| `ngmix_backend`, `clean` | `numba` (CPU) or `jax` (GPU); keep/delete node-local work |

**GPUs.** When a job has GPUs and runs tile stages, `sp take` (or standalone `sp run`) starts
one persistent `jax-psf` server per GPU for `exp_psf`, Tractor scene batches, and batched
`frostz`, plus one pipelined `ngmix` GPU server per GPU when `ngmix_backend: jax` (keeping
per-image metacalibrated stamps resident on the server across `fit_rows` with fused GPU
aperture fluxes). All concurrent and sequential shards inside a Slurm job share the same
unpacked container sandbox and warm GPU servers. Pair `nodes.gpu.shards.phase: tile` with
`min_ready` and `each_job: 2` alongside CPU `phase: auto` (or `prep`) nodes so GPUs run
tile compute without sitting idle through exposure masking.

## Image simulations

Set `input_type: image_sims` (`workflow/examples/image_sims.yaml`). Differences from data:

- Nothing is fetched; provide `inputs.tiles`, `inputs.exposures`, and simulated star tables
  (`.npz` with `ra`, `dec`, plus `phot_g_mean_mag` for `gaia_star_cat` and `bp_rp` for
  `gaia_colour_cat`) for the default `psf_model: fitted` (or `psf_model: fake` with `psf_dict`,
  using a round detection filter, for simulations without stars or a smooth focal-plane PSF).
- `gaia_binary_cat` lists the binaries in `ra`, `dec`; name the certain single stars, which set
  the PSF's size, in `single_ra`, `single_dec`, or every star that is no binary counts as one.
- Weights/flags default to `exposure_masking: weightmask`, as on data (set `exposure_masking: survey`
  for simulated exposures drawn without a sky level).
- Photometry, photo-z and joint fits with Subaru's z and g run only when `photometry: {bands: }` is set.
- `config/cfis_image_sims/` overrides only files whose image naming, CTI, or mask/catalogue schema
  differs from `config/cfis/`; everything else symlinks to `config/cfis/`.

## Internals and adding a variant

- **Manifests:** a stage succeeds iff `scripts/completeness.py` counts all expected outputs and
  `shapepipe_run` exits 0; per-CCD PSF attrition warns rather than failing the exposure.
  `products/index/run_report.json` summarizes every stage and failure.
- **Contracts:** `workflow/CONTRACTS` lists invariants enforced by `tests/unit/` and `tests/workflow/`.
- **Adding a variant:** add the key in `config.yaml`, validate and export `SP_*` in `Snakefile`/rules,
  read it in the `.ini`, list new columns in `final_cat_<stage>.param`, test in `tests/workflow/`,
  and record the scientific decision in `analyses/<stage>/astra.yaml`.
- **Reproducing older releases:** check out the release commit (`v2.1.0-rc.2` config runs up to
  `73a766c79`; `v2.0.0`/`v2.0.1` ran at `61b6255f`, recorded in `astra.yaml` `baseline_run1`).
