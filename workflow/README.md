# ShapePipe Snakemake orchestration

Snakemake workflow that orchestrates real-data ShapePipe runs. It is the one
production orchestration: there is no CANFAR submission front end and no
per-site sbatch layer beside it. The two Gen-2 bash scripts
(`run_job_sp_canfar_v2.0.bash → job_sp_canfar_v2.0.bash`) are still in the tree
and still installed (`pyproject.toml`'s `[tool.setuptools] script-files`):
sp_validation's image-simulation workflow calls `run_job_sp_canfar_v2.0.bash` by
path, so they stay until that chain is ported or parked. **Module code is untouched**: rules call
`shapepipe_run -c <config>` on the existing config chains. Design and rationale:
[CosmoStat/shapepipe#848](https://github.com/CosmoStat/shapepipe/issues/848)
(the design document).

**There is no concept of a catalogue version in the code.** No path branches on
`v1.3`..`v1.6` or `v2.0`, and there are no sky patches: a campaign is a tile
list, and the version of a catalogue is the git tag of the code that produced
it.

Use `workflow/bin/sp` for everything. Bare `snakemake all` outside `sp` is
unsupported: `sp` sets the state directory, the SLURM profile, and
`SP_PHASE`, which the Snakefile needs to build the tile/exposure index at
parse time. Running snakemake directly skips all of that.

## From exposures to shapes, photometry and photo-z

A run config with a name and a tile list is a whole run:

```yaml
run: my_campaign
tile_list: /path/to/tiles.txt
tractor: {bands: "u,g,r,i,z"}   # photometry; leave out for shapes alone
frostz_photoz: true             # photo-z from it
```

```bash
export SP_PROFILE=candide                      # the machine; the default is nibi
export SP_SNAKEMAKE_ENV=/path/to/snakemake-env # made once: "Quick start" below
workflow/bin/sp stage  -c my_run.yaml    # fetch its inputs, on a node with internet
workflow/bin/sp submit -c my_run.yaml    # run it: "Campaigns as shards" below
```

More tiles than there is disk for, up to the whole survey, take one command instead of
the last two, [`sp stream`](#a-survey-sp-stream).

Each shard, a block of a few tiles in one Slurm job, ends in
`<products_dir>/shard_NNN/products/`: `final_cat_<run>_shard_NNN.hdf5` (shapes,
photometry, photo-z) and `full_starcat_<run>_shard_NNN.hdf5` (PSF stars). `sp run` and
`sp work`, which do not cut the campaign, end in one `<products_dir>/final_cat_<run>.hdf5`
and `full_starcat_<run>.hdf5`. `workflow/examples/` holds complete run
configs: `self_contained.yaml` (all of the above on two real tiles),
`psfex_and_round_filter.yaml` (PSFEx models and SExtractor's round detection
filter, to reproduce older runs), `catalogue_joined.yaml` (detections joined to
the UNIONS catalogue and stock ngmix, the whole-survey run's configuration),
`release_v2.1.0-rc.2.yaml` and `image_sims.yaml`.

| stage | rules | what it does | runs on |
|---|---|---|---|
| inputs | `tile_get_images`, `tile_uncompress`, `tile_find_exposures`, `exp_get_images`, `tile_gaia_stars`, `exp_gaia_stars` | fetch or link the coadds, the exposures in each one's header, and the Gaia stars around each tile and, where the PSF fit needs them, each exposure | CPU |
| masking | `exp_split`, `exp_weightmask` | split each exposure by CCD; from its pixels, mask saturation, bleed trails and cosmic rays and make inverse-variance weights (`exposure_masking: survey` takes the delivered weights and flags) | CPU |
| PSF | `exp_psf` | select stars and fit the PSF to their pixels over all CCDs together, with a colour term; or PSFEx on each CCD, smoothed over the focal plane (`psfex_reg_prior`) | pixel fit either; PSFEx CPU |
| detection | `tile_detect` | SExtractor on the coadd, objects chosen on the coadd filtered with its own PSF, with object IDs, blend groups and star masks | CPU |
| photometry | `tile_tractor` | Tractor fits of every detection in each of `tractor.bands`, when it is set; a tile without an image and weight in one of the bands is an error | either |
| photo-z | in `tile_tractor`, or `tile_frostz` | frostz redshifts and spectral moments, under `frostz_photoz: true` or `frostz.bundle` | either |
| stamps | `tile_vignets` | each galaxy's epochs, with the PSF at its position, and in its own colour where the PSF model has one | CPU |
| shapes | `tile_ngmix` | metacalibration; on each of the five images, detect again and fit | either |
| photometry of each image | `tile_aperture` | fluxes and photo-z of every row on its own five images, from the finished catalogue and the coadds, when `aperture_photometry` is set | CPU |
| catalogues | `tile_make_cat`, `final_cat_merge`, `star_cat_merge`, `exposure_maps` | one catalogue per tile, then the campaign's | CPU |

Every engine that can use a GPU also runs on a CPU from the image alone, and
its `backend:` key in `config.yaml` chooses: `auto` takes a GPU that JAX sees
and the CPU otherwise, and `gpu` fails without one. `sp run --in-allocation` starts a
JAX server on each of the job's GPUs for the pixel PSF fit and Tractor (photo-z
included when fused with it), beside ngmix's own: one process holds the
compiled programs, and the rules send it their exposures and tiles.
`ngmix_backend` alone decides whether `sp submit` asks for a GPU.

### What a run reads

`sp stage` fetches everything below but the file marked "by hand" into the directories
of the machine's entry in `config.yaml`, once for all campaigns. It needs a CADC
certificate of a member of the collaboration in `~/.ssl/cadcproxy.pem`
(`cadc-get-cert -u <CADC user>`, of the Python package cadcutils), and compares each
file with the archive's md5 or with one held in `scripts/stage_cadc.py`. A run
that lacks a file all its tiles read stops before any job and names it; `sp
submit` holds back a shard whose images are not all there.

| input | from | fetched | why it is not made here |
|---|---|---|---|
| r coadds and weights | CADC, `tiles_DR6` | for each tile, into `inputs.tiles` | pixels |
| u, i, z2 coadds and weights; g, z coadds, which hold their variance | CADC: `tiles_DR6` (u), `whigs` (g, HSC), `panstarrs/DR4gold` (i, z2), `wishes_1` (z, HSC) | those in `tractor.bands`, into `inputs.tiles`; not every tile has every band, and the stage first lists those that lack one | pixels |
| exposures, weights and flags | CADC: `pitcairn`, `weights`, `flags` | those named in each r coadd's header, into `inputs.exposures` | pixels |
| Gaia DR3 stars around each tile: star masks, `STAR_FLAG` | ESA's Gaia archive | into `inputs.gaia`; missing ones by `sp submit`, or by the run | public catalogue |
| Gaia DR3 stars around each exposure: the binaries that `psf_star_selection: star_selection_hsm_gaia`, `..._90` and `..._all` reject (when `gaia_binary_cat` is unset), and the colours of a PSF model with a colour term (`psfex_reg_prior: stack5`, ...) | the same | the same, when one of them is used | public catalogue |
| Gaia DR4 stars of the whole survey, `gaia_dr4_unions.h5` (1.7 GB): the certain single stars that the default `psf_star_selection: star_selection_gaia_single` fits the PSF to, and the binaries that candide's default `gaia_binary_cat`, `star_selection_hsm_gaia_dr4` and `star_selection_locus_gaia_dr4` reject | **by hand**, once: `scripts/build_gaia_dr4_unions.py`, its `fetch` where there is internet and its `assemble` in a job, into `inputs.aux` (candide's `machines:` entry names its copy) | no | its veto needs every star's neighbours and Gaia's tables of pairs over the whole survey, a download and a computing job that no single run should repeat |
| UNIONS sky masks, 11 HealSparse maps (4.4 GB) | CADC, `weak_lensing/ShapePipe/masks` | into `inputs.masks`, the version of 29 Sep 2026, MaxiMask's without its small patches (`scripts/python/drop_small_mask_patches.py`) | the regions around M33 and other large objects were drawn by hand, and keep their stars out of the PSF model |
| dust map (200 MB) | [Zenodo 8207175](https://doi.org/10.5281/zenodo.8207175), SFD E(B−V) | for photometry, into `inputs.aux` | public map, measured from infrared sky surveys |
| photo-z weights, `frostz_bundle-v1-own.npz` (2.7 MB) | [GitHub Release `frostz-weights-v1`](https://github.com/CosmoStat/shapepipe/releases/tag/frostz-weights-v1) | for photo-z, into `inputs.aux` | trained on ShapePipe's five-band photometry and public spectroscopic redshifts (`python -m shapepipe.modules.frostz_package.train`) |
| MegaCam optics and colour terms | in the code | no | the pixel PSF fit's prior on the focal plane, measured once on UNIONS stars |
| UNIONS tile catalogues | CADC, `tiles_DR6` | into `inputs.catalogues`, only for `tile_detection: unions_catalogue` | they are the catalogue that option joins |
| simulated PSF stamps | the simulation, `psf_dict` | no; only for `psf_model: fake` | the simulation's truth |

A key names a file of your own instead: `tractor.band_dirs`, `tractor.dust_map`,
`frostz.bundle`, `gaia_star_cat` (all tiles' stars), `gaia_binary_cat` and
`gaia_colour_cat` (all exposures'). Writing `gaia_binary_cat: none` on data
keeps binaries and every doubtful star among the PSF stars, and
`gaia_colour_cat: none` takes every PSF star at the mean star's colour, each
with a warning in the log. `hsc_z_fit: true` fits shapes in r and z with the z coadds of `inputs.tiles`, there when z is one of
`tractor.bands`; `hsc_z_dir` names another directory.
`python -m shapepipe.modules.frostz_package.train` builds
the template grid and trains a new bundle of weights, and `frostz_package.bundle`
packs an existing fit. The masks, the dust map and the photo-z weights change
version with the code; the stage stops at another version of a file rather than
using or replacing it. An image
that the archive has replaced since it was staged is not noticed: delete it to
fetch it again.

An image simulation fetches nothing. Where its PSF is fitted to stars selected
with Gaia, it names `gaia_binary_cat` and `gaia_star_cat` (see
[Image simulations](#image-simulations)).

### The default configuration

A run config that names only its tiles, inputs and bands computes what the PSF,
detection and shape tests on 50 real tiles measured. Each setting below is a key
of `config.yaml`, whose comments describe its other values; the value that
reproduces older runs is in the last column.

| setting | what it does | why this value | older runs |
|---|---|---|---|
| `psfex_reg_prior: stack5` | fits the PSF to the stars' pixels, all CCDs together, without PSFEx, and corrects it for each star's and each galaxy's colour | on held-out stars of 716 exposures, PSF size errors average 0.13%, against 0.37% for the PSFEx models of v2.1.0-rc.2, with less scatter in ellipticity (13σ) and size (30σ); the colour term takes the trend of size error with r−i from −1.66% to +0.03 ± 0.02% per magnitude | `fp_global` |
| `psf_star_selection: star_selection_gaia_single` | PSF stars have adaptive-moment sizes within 12% of the stellar locus, and Gaia DR4 shows each to be a single star: it moves, has no neighbour within 4″, and is no binary or galaxy candidate; 10% are held out. The other stars stay in the star catalogue with `GAIA_BINARY` 1 (binary) or 2 (not certainly single), so statistics of held-out stars take `GAIA_BINARY == 0` | on 107 exposures, with the star colours and with each star's leftover sky taken off, the PSF's area is −0.02 ± 0.02% from that of held-out certain single stars of r = 18.75–21, and within 0.06% in each quarter by star count (−0.22 ± 0.03% in the star-richest without them). The held-out stars take their colours from the same table and lose their sky the same way, so an error of either would not show: the table rests on DESI spectra. A held-out star's size in the star catalogue keeps its sky, which makes the PSF there look 0.07% smaller. Fewer stars raise ρ₁ at 1–5′ from 1.7 to 1.9 × 10⁻⁶ in the star-poorest quarter, and lower it in the star-richest | `star_selection` |
| `psf_star_thresh`, 10 where unset (22 for PSFEx) | a CCD with fewer fitted stars gets no PSF | the pixel PSF is fitted to 40 CCDs together: on CCDs with 10 to 22 certain single stars the squared ellipticity error of 132 held-out stars is not seen to grow, to about 2 × 10⁻⁶; 22 would drop about 6% of CCDs on 107 exposures | `22` |
| `psf_reserve_ref_n: 12` | the test that rejects a CCD's PSF on its held-out stars loosens below 12 of them | goes with holding out 10%; no measurement of its own found | `0` |
| `detect_kernel: coadd_psf_map` | an object exists if it is found on the coadd filtered with its own PSF | a round filter picks noise peaks aligned against the PSF, which leaks the PSF into faint shapes | `null` |
| `detect_thresh: 4.0` | the threshold on that image, in sigmas of its noise | on simulated tiles it finds as many galaxies as the round filter | not used |
| `detect_segmentation: round` | outlines and neighbours come from an ordinary SExtractor run | outlines drawn on the PSF-filtered image merge close pairs along the PSF | not used |
| `counter_psf_filter: true`, strength 0.6 | that ordinary run filters with a Gaussian stretched against the PSF | on 16 real tiles the excess of pairs merged along the PSF goes from +0.309 ± 0.081 to −0.003 ± 0.088 | `false` |
| `per_image_detection: true` | detects, centres and masks again on each metacalibrated image | in simulated close pairs the shear bias goes from −0.11 to −0.002 ± 0.007 | |
| `ngmix_backend: numba` | compiled metacalibration and fits on the CPU | the numbers of the GPU engine, to rounding | |
| `tractor.sky_refit_sigma: 5.0` | refits, with a free sky, objects whose sky is off by more than 5σ | of 1,250 artefacts on bad i-band sky in two real tiles, 18 instead of 59 got a confident false redshift | `""` |
| `tractor.n_workers: 8` | processes fitting one tile | speed only | |
| `frostz.fused_with_tractor: true` | photo-z in memory, in the photometry's own job | speed only | |

The PSF galaxies receive is fitted to the held-out stars too, so a correlation of
galaxy shapes with those stars' residuals (τ₂) needs `psf_galaxies_held_out: true`.

The same defaults serve every kind of run. Where one cannot apply, the run does
the nearest thing and its log says so:

- **Five bands**, with photo-z: everything above.
- **r alone**, or without photo-z: galaxies have no colours, so the PSF is fitted
  without its colour term (`rung2_nonaffine`, the same model otherwise). Correcting
  the stars alone would make galaxies' PSFs 0.4% too small, on the exposure where
  it was measured.
- **r alone, with a released photo-z table** (`bpz_dir` and `bpz_table`, both or
  neither): each galaxy takes its colour from that table by position, so the colour
  term stays on. The catalogue carries the coefficients each galaxy's PSF used
  (`B_LN`, `V_DCR`) and whether they were its own (`PSF_COLOUR_OWN`); a galaxy the
  table does not hold gets the PSF model's reference colour, and `tile_make_cat.json`
  records the share of such rows under `psf_colour`. A tile the table does not list
  falls back as a whole only when `bpz_dir` holds the file `COMPLETE`, which the
  table's builder writes last; without it the table is taken to be partial and the
  job stops.
- **Simulated images**: see [Image simulations](#image-simulations).
- **Joined to the UNIONS catalogue** (`tile_detection: unions_catalogue`): the
  detection keys stay off, since that catalogue was made with the round filter. The
  PSF defaults apply; `examples/catalogue_joined.yaml` sets the whole-survey run's.

### Adding a variant

A variant of a stage is a key in the run config, so that it runs in this
pipeline on every input:

1. Give the key its default, the present behaviour, and a comment in
   `config.yaml`. A default that holds only for some runs is filled in
   `scripts/run_config.py`'s `apply_defaults` instead.
2. Read and check it in the `Snakefile`, so that a bad value stops the run
   before any job. In the stage's rule, export it as an `SP_` variable only when
   it is not the default.
3. Read it in the stage's ini as `OPTION = ${SP_MY_OPTION:-default}`, and in the
   module's runner.
4. List new output columns in `config/cfis/final_cat_<name>.param`, and the file
   in `FINAL_CAT_EXTRA_PARAMS`. Give a new engine a case in
   `tests/module/test_jax_cpu_gpu_parity.py`.
5. Test the plan in `tests/workflow/`. Unchanged pins there
   (`params_pin*.json`) show that runs without the key keep their commands, so
   that the key makes no finished tile rerun (an edited workflow script or a new
   image still can). A science choice also gets an option in `analyses/<stage>/astra.yaml`.

## Quick start: one run, each rule its own Slurm job (Nibi)

A run can also send every rule to the queue through Snakemake's SLURM
executor, which needs a filesystem with sub-second mtimes (Nibi's /project).
Campaigns on the five Alliance clusters run as shards instead: see
[Campaigns as shards](#campaigns-as-shards-fir-nibi-narval-rorqual-trillium-candide).

```bash
# One-time per machine: a snakemake env on a SHARED filesystem (/project — NOT
# /tmp, which is node-local; every job uses it). `sp` activates the one
# SP_SNAKEMAKE_ENV names; unset, the one below, on Nibi.
export SP_SNAKEMAKE_ENV=/project/def-mjhudson/cdaley/snakemake-env
uv venv $SP_SNAKEMAKE_ENV --python 3.12
source $SP_SNAKEMAKE_ENV/bin/activate
uv pip install 'snakemake>=9,<10' 'snakemake-executor-plugin-slurm>=2.7,<3'

# Write a run config (see Run configuration below) that sets at least `run:`,
# the campaign's name; workflow/config.yaml's input_types: and machines: tables supply the rest.

# `psf_model` is `psfex` for data (`fake` for image sims). `mccd` is refused
# until `persist_exp.py` and `merge_star_cat.py` read MCCD products.
# `blend_handling` is chosen per campaign: flipping it on an existing run dir
# reruns tile_ngmix and the rest of the shape chain for every finished tile, and
# reclaimed exposures make that destructive, so a comparison needs its own
# `run:`. The same holds for `tile_detection` and `ngmix_backend`.

# The committed launcher loads apptainer/1.4.5 + the /project venv, so a
# fresh shell always has the right state.
workflow/bin/sp run -c my_run.yaml      # bring products on disk up to date with the tile list
workflow/bin/sp run -c my_run.yaml -n   # plan only; the first time, up to the exposure lists (it says how to go on)
workflow/bin/sp report -c my_run.yaml   # emit run_report.json now (mid-run is fine)
workflow/bin/sp cancel <run-name-substring>   # scancel this workflow's jobs
workflow/bin/sp container status              # which image the jobs will run
```

Supported ranges: `snakemake>=9,<10`, `snakemake-executor-plugin-slurm>=2.7,<3`.
The profiles use Snakemake 9's `--sdm` software deployment and executor plugins;
see `profiles/` for the rerun triggers.

Anything other than `run`, `report`, `container`, `cancel`, `stage`, `submit`,
`status` passes straight through to
snakemake with the workflow's profile and state dir — the direct command path for
`sp --unlock`, `sp --dag`, `sp exp_psf ...`.

## Campaigns as shards (Fir, Nibi, Narval, Rorqual, Trillium, candide)

On the Alliance clusters and candide a campaign runs as **shards**: blocks of a few tiles
contiguous on the sky, each run end to end inside one Slurm allocation by
`sp run --in-allocation`, on the node's local disk. Three verbs drive it from
a login node, all reading the same run config:

```bash
export SP_PROFILE=fir                          # the machine: profile + machines: entry
workflow/bin/sp container pull --tag docker://ghcr.io/cosmostat/shapepipe:<tag>
workflow/bin/sp stage  -c patch.yaml           # every input of the run: "What a run reads"
workflow/bin/sp submit -c patch.yaml           # one job per unfinished, staged shard
workflow/bin/sp status -c patch.yaml           # per-shard state and cost
```

A run config for a patch needs only its name and tile list; the machine's
`machines:` entry supplies the rest (`base_dir` holds `inputs/`, `masks/`,
and each campaign's `runs/<run>/`):

```yaml
run: hscz-blitz
tile_list: /path/to/tiles.txt
```

- **`sp stage`** (`scripts/stage_cadc.py`) fetches every tile of the tile
  list, in each band the run measures, and, from each tile header's HISTORY
  cards, its exposures, over parallel HTTPS streams with the CADC proxy
  (`~/.ssl/cadcproxy.pem`), with the other inputs of "What a run reads" above.
  A cut connection goes on where it stopped; files that did not come are named at the
  end, and a rerun fetches those alone. One thread holds all connections
  (`--connections`, 200); on candide's login node they bring about 140 MB/s. Where it
  may run: see below.
- **`sp submit`** (`scripts/shards.py`) splits the tile list into shards of
  `shards.tiles` neighboring tiles, 2 rows high, whose division
  `<products_dir>/SHARDS.json` keeps for the campaign's life, writes each
  shard's tile list and run config under `<products_dir>/shard_NNN/`, and
  submits every shard that is not complete, not queued and fully staged,
  round-robin over the machine's accounts. It first fetches the Gaia stars that
  `inputs.gaia` lacks for those shards' tiles and exposures. Rerun it as staging progresses or
  after failures: a failed shard is resubmitted whole. The machine entry's
  `shards:` block sets the shape (tiles, cores, memory, walltime, shards per
  job on whole-node clusters, sbatch flags); a run config's `shards:`
  overrides it. A key the run config leaves out takes the checkout's default at
  each `sp submit`, so before moving the checkout under an unfinished campaign,
  write the settings its finished shards ran with into the run config
  (`tile_detection`, `ngmix_backend`, and those of "The default configuration");
  nothing compares the shards.
- **`sp status`** reads each shard's published record and the queue, and the
  cost of every job from `sacct` (allocated core-hours, CPU-hours, peak RSS),
  per tile, into `<products_dir>/status.json`.
- **`sp run --in-allocation -c FILE`** (`scripts/allocation.py`) is one shard:
  the work tree, products, Snakemake state, tile store and an unpacked copy of
  the image all live under `$SLURM_TMPDIR`, the local executor runs with the
  allocation's cores and memory, starting steps while the threads and memory
  they declare fit, those of a tile near its end first (`priority:` in the
  rules), and at the end (or on the TERM Slurm sends before the walltime) the
  compact products are published once to
  `outputs.products_dir`: `products/` without the per-exposure trees,
  `single_epoch/`, `psf_headers.json`, `logs/sp.log`, `STATUS.json` (exit code,
  seconds, cores, memory, node, job, code snapshot HEAD, image and its
  revision), `MANIFEST.sha256`, and `COMPLETE.json` when every tile has its
  final catalogue. A shard starts clean and nothing resumes inside it.

### A survey: `sp stream`

```bash
workflow/bin/sp stream -c survey.yaml    # on a node with internet, in tmux or a one-core job
workflow/bin/sp status -c survey.yaml    # shards done, running and waiting; GB of images on disk
```

```yaml
run: survey
tile_list: /path/to/18894_tiles.txt
tractor: {bands: "u,g,r,i,z/z2"}   # Pan-STARRS z where there is no Subaru z
frostz_photoz: true
hsc_z_fit: true                    # shapes fitted in r and Subaru z
aperture_photometry: true          # photometry on each metacalibrated image
```

This is the ordinary way to run a survey. It ends in the same shards and catalogues as
`sp stage` and `sp submit`, but the images are on disk only while they are needed: each
shard's are fetched shortly before its job and deleted after it. The whole five-band
survey, 68 TB, then takes 1.2 TB at a time. The loop repeats three steps: submit the
shards whose images are on disk, up to `shards.jobs` jobs; fetch those of the next, up to
`shards.ahead` shards; delete the coadds of finished shards and, when a fetch needs the
room within `shards.images_gb`, the exposures unused longest. The exposures stay that long
because neighboring shards share them.

- **Stopping it loses nothing.** Its state is what is on disk and in the queue. The same
  command goes on after a kill or a reboot, while its jobs run on.
- **It deletes only what it fetched.** The images are in `<outputs.run_dir>/images`. One
  that `inputs.tiles` or `inputs.exposures` already hold is linked there, not fetched, and
  only the link is deleted.
- **A shard that fails `shards.attempts` times is set aside**, and named at the end. Running
  the command again tries it again. A tile that the archive lacks in one of the bands is
  named at the start and left out.
- **Logs** are in `<products_dir>/logs`: `fetch-shard_NNN.log` and `slurm-<job>.out`.

**Login nodes take short commands only**: `sp submit`, `sp status`, a look at
`squeue`. The Alliance limit is about 10 CPU-minutes and 4 GB per task, and
cluster staff end processes that exceed it. Anything that loops or runs for
hours goes inside a Slurm job, its polling included:

- **A driver** that submits shards as they are staged, collects and prunes is
  one small job (2 cores, 8 GB), resubmitted when it ends. It unsets `SLURM_*`
  first, so the jobs it submits do not inherit its allocation, and polls Slurm
  every few minutes at most.
- **`sp stage`** goes in a job where compute nodes reach the internet (Fir,
  Nibi). On Narval, Rorqual and Trillium they do not: there, run it in the
  foreground, one patch at a time with few streams, on the data transfer node
  the cluster's Alliance page names, and ask support before staging for hours.

Node-local disk is not an optimisation here. Lustre (Fir, Narval, Rorqual)
stores whole-second mtimes, which trip Snakemake's clock-skew check when
products land on it (#971); many jobs reading one SIF through squashfuse
livelock; and Trillium has no local disk and bills whole nodes, so two shards
share a node and its RAM disk (`shards.tmp_reserve_gb`).

On candide, `sp` names Slurm's per-job directory (`/scratch/$USER/$SLURM_JOB_ID`)
as `SLURM_TMPDIR` and as the job's `TMPDIR`, inside the container and out, so no
job writes to a node's `/tmp`. Shards go to either partition, or to n03's
RTX 8000 under `ngmix_backend: jax`. Image simulations are read where they are,
so `sp submit` needs no `sp stage` for them.

Two runs of the same tiles, on two machines or two commits, are compared with
`scripts/compare_runs.py`: `summarize` a run's products into a small JSON
(row counts, a hash of every column, shape statistics, PSF headers), then
`compare` two summaries for a verdict (bitwise-identical, shapes identical,
statistically identical, or DIFFERENT, with the differing columns):

```bash
sp container exec python workflow/scripts/compare_runs.py summarize <products_dir> -o mine.json
sp container exec python workflow/scripts/compare_runs.py compare reference.json mine.json
```

## CPU and GPU engines

Each stage that can use a GPU gives the same answer there as on a CPU. "Same
inputs" below is the stage run on both from one set of real inputs of tile
254.289, so that nothing is carried over from the stage before; "tests" is the
largest difference in `tests/module/test_jax_cpu_gpu_parity.py`, on simulated
inputs. Differences are in units of each quantity's own error unless stated.
Measured on candide (n03, RTX 8000; n36, L40S; CPU engines on n35 and n36, EPYC 9335).

| stage | key | CPU / GPU engine | tests | same inputs, real tile | faster on candide |
|---|---|---|---|---|---|
| pixel PSF fit | `psf_backend` | JAX / JAX | `test_pixel_psf_fit`: 1e-11 of the stamp's peak | three real exposures: 3e-8 of the peak, 5e-6 of the ellipticity's error; on one CPU, changing the last digit of the pixels moves one of them by 5e-9 | GPU: 11 exposures in 286 s on the RTX 8000, 1,355 s one after another on 2 cores |
| detection map (`detect_kernel: coadd_psf_map`) | `detect_backend` | SciPy / JAX | `test_detection_image`: 0.003 of the map's noise | real image, simulated PSFs: 0.008 of the noise, beside a star of 2e4; 99.9% of pixels within 0.0005 | CPU: 1.8 s on one core, 3 to 4 s on the L40S with JAX's start, so `auto` is the CPU |
| Tractor | `tractor.backend` | JAX, or NumPy / JAX | `test_tractor_*`: same shapes, flux 2e-4, and 2e-3 next to a source at S/N 3000 | same shapes: flux 4e-6 (median), at most 0.003 below S/N 70 outside close blends; GAaP at most 2e-4 there. Fitted shapes: see below | GPU: two tiles with photo-z in 547 s on the RTX 8000, 808 s on 8 cores |
| frostz | `frostz.backend` | numba / JAX | `test_frostz`: Z_PHOT 0.0005, B_LN 2e-6 absolute | Z_PHOT 1e-7 absolute (median), within 0.01 for all but 48 of 37,237 galaxies | GPU: 37,000 galaxies in 4 s on the L40S, 48 s with numba on 2 cores |
| ngmix | `ngmix_backend` | numba / JAX | `test_ngmix_*`, the GPU server's path included: 2e-12, and 4e-6 with per-image detection, which searches in float32; same detections, steps and flags | stamps around the tile's objects: 9e-12 over 6,277 rows, same detections, steps and flags | **CPU** on the RTX 8000: 81,000 objects took 8,556 s, against 6,999 s summed over one-core jobs, so it does less than one core. The L40S does the work of about four cores |

The stamps of a colour-dependent PSF are made on the CPU in every run.

**Tractor's fitted shapes.** At the same shapes the engines agree to rounding.
The fit takes twelve steps, and a scene with a bright star, or with a source at
the lowest allowed Sersic index (0.5), often has not reached its minimum by
then; where it stops depends on the last digits. Between a CPU and a GPU the
median flux moves by 1e-4 of its error, but 2% of galaxies move by more than
0.1 (1% of a shear selection), and photo-z and the PSF at the galaxy's colour
move with them. Two CPU engines differ in the same way, and so does one engine
when the positions change by 4e-7 arcsec. GAaP fluxes involve no fit and do not
have this tail. End to end, the mean shear of the two tiles' selected galaxies
moves by 3e-6 and the response by 4e-5.

Two runs whose tables are compared row by row should use the same engine;
`compare_runs.py` calls a CPU and a GPU run of the same tiles statistically
identical.

## ngmix backends

`ngmix_backend:` in a run config picks the engine that computes metacal and
the Gaussian fits. Every other rule is the same, and so are the catalogue's
columns. It reaches the module as `SP_NGMIX_BACKEND` →
`NGMIX_RUNNER.NGMIX_BACKEND`, and the choice is the
`shape_measurement.metacal_engine` decision in `astra.yaml`.

| value | runs | where |
|---|---|---|
| `numba`, or `cpu` (default) | compiled metacal and LM fits (`numba_metacal.py`), one object at a time, fitgauss only | CPU |
| `jax`, or `gpu` | batched metacal and fits (`jax_backend.py`), fitgauss or azgauss | GPU |
| `stock` | ngmix + esheldon/metacal, one object at a time, without per-image detection | CPU |
| `auto` | `jax` in a job that has GPUs, `numba` in one that has none | either |

`numba` and `jax` are one estimator: they fit the same model with the same
rules (Gaussian evaluated on every pixel, deterministic starts, the stopping
rule `LM_PARS` in `batches.py`, one retry of a failed fit, the same
covariance). On real tiles they agree object by object to rounding (worst
|Δe| 3e-9 over 81k selected galaxies; iteration counts equal; whether a fit
succeeds differs for 3 objects in 224k, none selected). Tiles from the two
can sit in one catalogue
under one image-sim calibration. `stock` is a different estimator in the
tails (random restarts, ngmix's looser tolerance), so a stock catalogue needs
its own m. `auto` is resolved by `sp run --in-allocation` from
`CUDA_VISIBLE_DEVICES`, and STATUS.json records the engine that ran; it does
not change the job's shape, so a whole-shard `auto` run asks for CPU jobs and
a split one (`shards.ngmix_job`) for GPU finish jobs. Only `numba` fits two
bands, so a joint CFIS r + HSC z run (`hsc_z_dir`, see `config.yaml`) refuses
the others at parse time.

`stock` and `numba` need nothing beyond the image (numba caches its kernels in
`<run_dir>/.numba-cache`). A GPU needs `--nv` and JAX's CUDA plugin, of the
version of the image's JAX, on the PYTHONPATH; the same site serves every stage
that uses one. Install it once per cluster, on a login node:

```bash
sp container exec bash -c 'uv pip install --target '$SITE'/jaxsite \
  "jax-cuda12-plugin[with-cuda]==$(python -c "import jax; print(jax.__version__)")"'
```

and name it in the run config:

```yaml
ngmix_backend: jax
apptainer_args: --nv
pythonpath: $SITE/jaxsite
```

**GPU servers.** A jax campaign runs one server per GPU
(`ngmix_package/gpu_server.py`), which holds the compiled programs and fits
every ngmix process's objects in fixed batches across chunks and tiles; the
`tile_ngmix` jobs are CPU feeders that cut stamps, build observations and send
them over a Unix socket. `sp run --in-allocation` starts one server per GPU it
sees (`CUDA_VISIBLE_DEVICES`) before Snakemake and stops them before
publishing; feeders take the servers named in `SP_NGMIX_SERVER`
(colon-separated) in turn. A job script that runs several campaigns starts
them itself with `eval "$(sp serve -c run.yaml <logdir>)"`. `ngmix_gpu_batch:`
sets the batch (default 512, the optimum on an H100; use 256 on a 40 GB A100).

**Job shapes.** Each machine's `machines.<m>.gpu:` entry (request flag, cores,
memory, accounts, walltime per GPU) shapes jax jobs, so a run config needs no
Slurm detail. The DAG has one clean cut, before `tile_ngmix`, so exposures and
tile prep always share a disk and a shard runs in one of two shapes:

- **Whole** (no `shards.ngmix_job`): the shard runs end to end in one
  allocation with its GPUs; exposures are processed once per shard. A wide
  shard, up to a whole patch on one GPU node, keeps the duplicated exposure
  work to the shard edges and lets ngmix overlap prep.
- **Split** (`shards.ngmix_job:`): the shard's own job runs everything before
  `tile_ngmix` on CPU and publishes `work_keep.tar`; once it is kept,
  `sp submit` sends groups of `ngmix_job.per_job` shards to one GPU job that
  runs `tile_ngmix` onward. Use it when CPU and GPU fair-share are separate
  pools and prep dominates.

```yaml
shards:
  tiles: 2
  ngmix_job:
    per_job: 6          # 12 tiles, 12 feeders, one H100
```

`shards.keep_work: true` publishes `work_keep.tar` for any shard, so its
`tile_ngmix` can be rerun later with another backend. Kept work is ~12 GB per
tile (mostly the vignet stores). With `per_image_detection` ngmix cuts its own
stamps from the exposures, so the kept work holds no stamps but every exposure's
split images, ~9 GB each: about the same per tile for a wide shard, whose tiles
share exposures, and several times more for a shard of a few tiles.
`shards.keep_dir:` writes each shard's tar to
another filesystem, linked from `work_keep.tar`.

Wide prep shards repeat less exposure work: a tile list cut into contiguous
shards processes each exposure once per shard it touches, so a 216-tile patch
with 246 unique exposures costs 4.75x that at 2 tiles per shard, 3.15x at 6
and 1.24x at 72. On Fir a patch runs as three ~71-tile shards, each prepped on
a whole 192-core node in under an hour (1.5 core-hours per tile, 2.4 with the
tar of its kept work), then each finished on one H100 with 12 feeders in about
2.4 h (30 tiles per GPU-hour).

On a Fir H100 with 12 feeder cores, jax fits 32 tiles per GPU-hour (89% of the
device's own rate). `scripts/sh/ngmix_gpu_check.sh` checks a new cluster's GPU
(nvidia-smi, every JAX engine on the GPU against the CPU, ngmix's against
stock, the device rate from `scripts/python/ngmix_jax_bench.py`).

## Run-2 publication planning

`python workflow/scripts/tile_universe.py DR6.txt tiles.txt` writes the sorted catalogue tile list.
The workflow refuses excluded data tiles at parse time rather than silently changing the requested campaign; image simulations are not subject to the survey cut.

`pixel_lists.py` builds the `pixel,tile_id` and `pixel,exp_id` CSV files from that list and the workflow's prepared SQLite run index.
Each pixel's exposure list is the union of exposures used by its listed tiles; missing or inconsistent tile associations are rejected.

`claims.py initial` claims 60% of included tiles by default, leaving cells for `claims.py propose`.
Use `--fraction 1` to reproduce the full-sky 40:60 example; `claims.py closure` lists the tiles and exposures for one owner.
The 243 duplicate runs reported for the example used sampled image footprints; conservative 0.4° tile caps yield 328 on the same tiles and full ownership.
At the default fraction, 32 cells are claimed and the same cap calculation yields 67 duplicate runs between the currently claimed owners.
A claim is a commit to the shared claims file: push it before using the cell, and treat a rejected push as the lock.
After a rejection, pull and recompute the proposal; the script never runs git.

## Publishing owned survey pixels

`workflow/scripts/publish_pixel.py` builds one order-5 pixel's galaxy and star catalogues, per-pixel exposure metadata slice, and four maps, uploads each file, and rebuilds the catalogue partition lists from VOSpace.
It refuses a pixel whose order-2 parent is not assigned to the supplied cluster in `claims.yaml`.
Every galaxy row is keyed by `OBJECT_ID` (int64), the tile catalogue's own where it has one and its `TILE_UNIQUE_ID` otherwise (`tile_detection: unions_catalogue`), and carries a boolean `PRIMARY` column computed by `tile_universe.primary_mask` from the tile ID and the row's position alone (`RA`, `DEC` under `per_image_detection`, else `XWIN_WORLD`, `YWIN_WORLD`): true when the object falls inside the tile's half-open declination band `[dec0 - 0.25°, dec0 + 0.25°)` (`dec0 = y/2 - 90`) and the circularly wrapped RA midpoint interval between grid neighbours `x - 1` and `x + 1` (pairing `x = 0` across RA 0°/360° with the row's last included tile `x_max = ceil(720 cos(dec0)) - 1`).
Every star row matches within 0.5" on the unit sphere against pre-slice `PRIMARY == True` tile detections for the pixel to carry the same nullable `int64` `OBJECT_ID` across exposures and tile overlaps (Parquet `NULL` when unmatched), while keeping `(EXP_ID, CCD_NB, SOURCE_ORDINAL)` as its per-row key.
`persist_exp.py` captures FITS header telemetry (`MJD_OBS`, `AIRMASS`, `EXPTIME`, `QRUNID`, `CRUNID`, `RUNID`, `PHOTZP`, `SPOZPMED`, weather telemetry) under `exposure_header` in `exp_persist.json` before scratch cleanup; exposures reclaimed without that key carry null header columns.
`build_hats_pixel.py` combines `exposure_header` with sky-coordinate validation-star HSM seeing (`FWHM_STAR_MEDIAN`/`P16`/`P84`/`IQR` and `FWHM_PSF_MEDIAN` in arcsec, `T_STAR_MEDIAN`/`T_PSF_MEDIAN` in arcsec², ratio-of-sums `DT_FRAC`, reduced-shear `G1_STAR_MEDIAN`/`G2_STAR_MEDIAN`/`DG1_MEAN`/`DG2_MEAN`, `N_STARS_CLEAN`, `N_CCDS_VALID`) into a write-once per-pixel slice `exposures/by_pixel/Npix=<p>.parquet`.
All overlap rows remain in the catalogue; downstream consumers select `PRIMARY == True` instead of recomputing tile overlaps from whichever tiles happen to be present.
Because `PRIMARY` is fixed by the tile grid rather than by processed neighbours, an unprocessed or abandoned tile's half of the overlap strip stays empty rather than being filled by its neighbour.
Run it with `--help` for the explicit planning lists, product paths, masks, code SHA, and VOSpace root.
Supply `--galaxy-schema-from` or `--star-schema-from` when all sources for that catalogue are abandoned and an empty pixel needs a schema.
The root and CADC credentials must already be available; each pixel must have a single owner and publisher.
`partition_info.csv` is rebuilt on every publish, and concurrent rebuilds can temporarily omit a newly uploaded pixel until the next rebuild.
Run `python workflow/scripts/index_vos.py <catalogue-root>` to rebuild `partition_info.csv`, and run `python workflow/scripts/index_vos.py --exposures <release-root>` once at release time to concatenate and deduplicate `exposures/by_pixel/Npix=*.parquet` into `<release-root>/exposure_metadata.parquet`.
The uploader checks CADC's size and MD5 before and after the temporary-node move, re-reading lagging properties with up to 60 seconds of retry waits.
A persistent mismatch fails rather than treating the file as published.
A failed publication can leave local outputs or remote temporary nodes and must be inspected before retrying; the build and upload steps refuse existing final paths.

A collaborator with a CADC proxy certificate can open a catalogue over HTTPS using lsdb and a serializable client factory:

```python
import ssl
import aiohttp
import lsdb
from upath import UPath

async def cadc_client(loop=None, certfile=None, **kwargs):
    context = ssl.create_default_context()
    context.load_cert_chain(certfile)
    return aiohttp.ClientSession(connector=aiohttp.TCPConnector(ssl=context), **kwargs)

root = UPath(
    'https://ws-cadc.canfar.net/vault/files/cfis/weak_lensing/ShapePipe/v2.0/galaxies',
    get_client=cadc_client,
    client_kwargs={'certfile': '/path/to/cadcproxy.pem'},
)
cat = lsdb.read_hats(root, columns=['XWIN_WORLD', 'YWIN_WORLD'])
```

Use the deployed CADC files endpoint for the release if it differs from this example.
The proxy needs access to the catalogue, and distributed workers need access to the certificate and client factory.
The catalogue omits an aggregate row count while it grows, so `len(cat)` is unavailable.

## Image simulations

The same workflow runs the SKiLLS image simulations used to measure the shear
multiplicative bias, so that m calibrates the pipeline that makes the real
catalogue rather than a frozen copy of it. The detection, the metacalibration
and the fitting engine have the same defaults for both, and a simulation of a
campaign that changes them changes them too. The defaults that differ are:

- **the pixel weights of the shape fit**: data fit with each exposure's weight
  map (`ngmix_weight_source: exposure_weight`), simulations with the background
  RMS (`bkg_rms`), because the weight follows `exposure_masking`. Setting
  `ngmix_weight_source` in a run config makes them the same;
- the PSF, the exposure masks and the CCD bounds (`config.yaml`'s
  `input_types:`);
- the detection filter, under the simulation's known PSF: the kernel of the data's
  detection is made from fitted PSFs, so these runs detect through SExtractor's
  round filter. A shear bias measured that way is not that of the data's detection;
- the PSF's colour term, which no simulation has: its stars and galaxies share one
  colour;
- the Gaia stars and the dust map, which a simulation does not fetch.

A simulation run sets `input_type: image_sims`, which points `$SP_CONFIG` at
`config/cfis_image_sims/`. That directory holds real files only for the stages
whose input naming differs (tile Git/Uz/Fe, exposure Gie/Sp) and for the true-PSF
model; everything else is a symlink into `config/cfis/`, so a change to the
real-data chain reaches the simulations with no second edit. Keep the diff of
each overlay file to its `cfis/` original confined to input naming.

`psf_model: fake` is the simulations' true PSF: the exposure stage runs only
SExtractor (for the background maps the vignets read), and `tile_vignets` runs
`fake_interp_runner`, which writes the `galaxy_psf` product from `psf_dict`.
With no PSF model there is nothing to persist per exposure, so `exp_persist`,
`exp_maps` and the two merges after them do not run and `clean_exposure` does
not wait on them.

Simulations that contain stars can set `psf_model: psfex`, and then select stars,
fit the PSF (`stack5` without its colour term) and detect as the data do. SKiLLS
images have one constant PSF per CCD taken from unrelated exposures and no
180-degree CCD rotation, so they break the focal-plane pixel PSF and need
`psfex_reg_prior: fp_global` (simulations drawn on MegaCam's real layout with a
smooth PSF do not). Their
stars are in no archive, so the run config names two files, and a run without them
stops before any job:

| key | what it holds | `.npz` arrays, or columns of a FITS table |
|---|---|---|
| `gaia_star_cat` | the simulated stars, which the tile's star masks and `STAR_FLAG` read | `ra`, `dec` (degrees), `phot_g_mean_mag`, one entry per star |
| `gaia_binary_cat` | the stars to keep out of the PSF fit. Every star not in it counts as single, so with empty arrays the PSF is fitted to stars down to r = 22.5, where on data Gaia is sure of few beyond r = 21.3; list the faint ones in the same proportion to fit the stars the data are fitted to | `ra`, `dec` (degrees); empty arrays reject none |

`psf_star_selection: star_selection` needs neither. `mccd` is refused until
`persist_exp.py` and `merge_star_cat.py` read MCCD products.

One campaign per shear branch, each with its own run config:

```bash
SP_PROFILE=candide workflow/bin/sp run -c /path/run_1p2z_grid_1.yaml
```

## Run configuration

A run config passed with `-c/--config-file` is merged on top of
`workflow/config.yaml` and snapshotted with the code. (`-c` is `sp`'s own flag;
pass snakemake's cores as `--cores`/`-j`. `SP_RUN_CONFIG` still works and is what
the jobs read.) `SP_PROFILE` (default `nibi`, or `machine:` in the run config, which must
agree with it) and `input_type:` then select defaults for whatever the run
config leaves unset: first the `input_types:` entry, which supplies what follows
from the kind of input (`psf_model`, `exposure_masking`), then, overriding it,
the `machines:` entry, which supplies `tile_list`, `retrieve` (`symlink` or
`vos`), `inputs`, `outputs`, `container` and `psf_dict` (`$base_dir` expands
to that machine's `base_dir`, and `$name` or `${name}` to any top-level scalar
of the run config, e.g. `$run` to `run:`; write `${name}` when word characters
follow). `run:` is
required: it also names the campaign's merged catalogues, and config.yaml leaves
it unset. An unset required key, or a value of `TBD`, stops the run at parse time
until it is set. A run config therefore only needs what differs, e.g. for one
SKiLLS shear branch on candide:

```yaml
machine: candide
input_type: image_sims
run: 1z2z_grid_3
tile_list: /path/to/tiles.txt
inputs:
  tiles: /n09data/hervas/skills_out/1z2z_grid_3/images/SP_tiles
  exposures: /n09data/hervas/skills_out/1z2z_grid_3/images/SP_exp
outputs:
  run_dir: /path/to/run
  products_dir: /path/to/product
  index_db: /path/to/run/index.sqlite
```

sp_validation's image-simulation workflow drives these campaigns and measures m
from their final catalogues. A simulation campaign ends in the same merged
catalogue as a data campaign, written by the same `final_cat_merge` rule:
`<products_dir>/final_cat_<run>.hdf5`, with the columns of
`config/cfis_image_sims/final_cat.param` and the tile count as the file's
`n_tiles` attribute (there is no `n_tiles_final.txt`).

On candide, when each rule is its own Slurm job, the tile store is not node-local: the profile binds a shared NFS
directory of the user's to `/local/scratch`, never the node's `/tmp`. To use another
directory, set `tile_store_root:` in the run config; `sp run` binds it to
`/local/scratch` for that campaign, inside an allocation too, where the store is
otherwise with the work on the job's node-local disk. The store names carry a per-campaign hash, so all branches can
share one root.

Two run-config keys add to the profile's container flags for one campaign:
`apptainer_args:` is appended to them (`--nv` for a GPU run, `--env NAME=VALUE`
for a variable a module reads and no key sets, such as `SP_GIVEN_PSF_DIR`; `sp`
refuses one exported as `APPTAINERENV_NAME`, which no config would show), and
`pythonpath:` (colon-separated) is appended to the container's PYTHONPATH after
the snapshot's `src/`, for packages outside the image:

```yaml
apptainer_args: --nv
pythonpath: /project/rrg-kyi/cdaley/unions/analyses/gpu-ngmix/jaxsite
```

## The container image

`sp container` owns which image the jobs run inside. Two layers, and the second
only exists if you ask for one:

* your **cached SIF** (`~/.cache/shapepipe/shapepipe.sif`, `SP_CACHE_DIR` or
  `SP_CONTAINER` to move it) — a read-only pull of the published image, private
  to you, so nobody else's refresh moves the ground under your running jobs;
* an optional **sandbox** (`~/.cache/shapepipe/sandbox/`, `SP_SANDBOX`) — the
  same image unpacked writable, so a `pip install` into it sticks. The escape
  hatch for work needing a package the image does not carry yet.

The Snakefile's `container:` is that resolution, in one order shared by the CLI
and the workflow: **sandbox → cached SIF → the `container:` path in
`config.yaml`**. With an empty cache, resolution falls back to the configured shared image.

```bash
sp container status                      # layers present, active one, revision vs HEAD
sp container pull                        # ghcr.io/cosmostat/shapepipe:develop
sp container pull --tag docker://...     # some other image
sp container sandbox                     # unpack the SIF writable (opt-in)
sp container exec --writable pip install <pkg>
sp container exec python -c 'import shapepipe'
sp container resolve                     # just the path the workflow will run
```

`status` reads the image's OCI labels and places its
`org.opencontainers.image.revision` against this checkout's HEAD:
in-sync / behind / ahead / diverged, or unknown when the image carries no label
or the commit was never fetched here.

**`pull` needs the network.** Nibi compute nodes have it, so there `pull` runs
from a login node, an `salloc` allocation or a batch job alike. On candide not
every compute node does (n18 has none), so build the image on the login node,
on one core:
`apptainer build --mksquashfs-args "-processors 1" $SP_CACHE_DIR/shapepipe.sif docker://ghcr.io/cosmostat/shapepipe:<tag>`.
`pull` and `sandbox` both stage to a sibling path and swap it in, so
an in-flight job never sees a half-written image and a failed rebuild leaves the
one you had intact.

## Execution: two static invocations

The exposure job set is data-derived from the tiles' `find_exposures` output,
so it cannot live in the same static DAG that produces it. `sp run` is
therefore two snakemake invocations over one Snakefile:

1. **PREPARE** — `snakemake prepare_all_tiles`: per-tile static DAG
   (`Git_vos → Uz → Fe`), `keep-going` so tile failures are independent. A
   nonzero exit still allows COMPUTE to run, but makes `sp run` fail.
   Tiles without exposure lists are dropped at the compute parse, subject to
   `SP_MISSING_THRESHOLD` (default 0.0).
2. **COMPUTE** — `snakemake all`: this invocation's *parse* builds the
   tile↔exposure index (`build_index.py`, imported at parse time, not a DAG
   node) and runs the full tile/exposure compute chain. The index
   accumulates across invocations, so appending tiles later changes which
   jobs exist without invalidating completed work.

`sp run` chains both so the UX is one command; both exit codes are checked
and the run fails if either phase failed.

## The launch code snapshot

`sp run` copies the code it is about to launch — `workflow/` (config symlinks
dereferenced), `src/`, the repo's `scripts/` (`final_cat_merge` loads
`scripts/python/create_final_cat.py` by path) and the profile — into
`<state dir>/code`, records HEAD
plus a dirty flag in `<state dir>/code/snapshot.json`, and runs the campaign
entirely out of that copy. It matters because a campaign is not one process: the
SLURM executor re-invokes snakemake on every job's node, so jobs re-parse the
Snakefile and read `workflow/scripts/*` and the ini chain hours after launch.
**Editing the checkout while a campaign runs is therefore harmless; a change
takes effect on the next `sp run`.**

Everything workflow-internal hangs off `workflow.basedir`, which *is* the
snapshot, including the profile's `PYTHONPATH`
pin, which YAML cannot interpolate: `sp run` rewrites that single path in the
snapshot's copy of the profile and launches `--profile` at the copy. The snapshot
is refreshed wholesale on every `sp run` — a new `sp run` *is* the relaunch — and
the other verbs run out of the existing snapshot, `sp container` excepted (it is
about the image you are working with now, not about a campaign). The mechanism
and its rationale live in one place: `bin/sp`.

## Execution mode: SLURM rules and groups

The profile (`profiles/nibi/config.yaml`) sets `executor: slurm`. Ungrouped rule instances become individual SLURM jobs; grouped rules share a job.
Rules define attempt-scaled resources (`cpus_per_task = threads`, `mem_mb`,
`runtime`) and run inside
`apptainer exec` via the profile's software-deployment method — the workflow
never calls apptainer directly. Snakemake feeds the queue as jobs finish, so
the full campaign's job count never needs to queue at once, and multi-node
scaling is inherent. `jobs:` in the profile caps concurrent submissions at a
fraction of the cluster's per-user submit limit (queried, not invented — see
the comment in the profile file for the query and date). Inside an allocation it
would switch Snakemake's core limit off, so `sp run --in-allocation` drops it.

The profile intentionally sets no `set-resources` / `set-threads` overrides:
those replace a rule's own values wholesale, which would kill the
attempt-scaled `mem_mb = lambda wc, attempt: ...` OOM retries and the tuned
ngmix thread count. Rules own their own resources; the profile only supplies
defaults for rules that state nothing.

The rule files define the groups and their resource constraints.
See `workflow/rules/prepare.smk`, `exposure.smk`, and `tile.smk` for their composition.

## Layout

```
workflow/
  Snakefile              parse-time index load; global container:; onsuccess/onerror report hooks
  config.yaml            every option and its default; the machines' paths and job shapes
  examples/              complete run configs
  bin/sp                 committed launcher (module load + /project venv + launch code snapshot + run/report/container/cancel/stage/submit/stream/status)
  rules/
    prepare.smk          tile get_images/uncompress/find_exposures
    exposure.smk         per-exposure: get_images, gaia_stars, split, weightmask, psf, persist, maps (no temp()); campaign star_cat_merge, exposure_maps
    tile.smk             per-tile: exp forest, merge_headers, gaia_stars, detect, tractor, frostz, vignets, ngmix, merge, make_cat; campaign final_cat_merge
  scripts/
    build_index.py       prepare-phase run_index.sqlite builder (plain script)
    build_forest.py      per-tile exposure symlink forest (group-compatible shell)
    completeness.py      the ported count-floor table + the `check` every rule ends with
    run_report.py        standalone report (NOT a DAG node; run_report hooks call it)
    container.py         image layers + the resolution order behind `sp container` (stdlib-only)
    ngmix_range.py       the ngmix chunk partition: written once by tile_vignets, read by each chunk
    persist_exp.py       ONE exposure's keepable PSF products -> one tar on products_dir (the exp_persist rule)
    hdf5_reconcile.py    bring an hdf5 catalogue into agreement with a campaign (shared by both merges)
    merge_star_cat.py    ALL exposures' validation_psf, out of the tars -> full_starcat_<run>.hdf5
    merge_final_cat.py   ALL tiles' final_cat -> final_cat_<run>.hdf5 (the final_cat_merge rule)
    clean_exposure.py    ONE exposure's store + manifests + logs -> tombstone (the clean_exposure rule)
    exp_maps.py          ONE exposure's valid-PSF CCD footprints + flagged-pixel counts -> healsparse fragment (the exp_maps rule)
    merge_exposure_maps.py  ALL fragments -> nexp_<run>.hsp, nflagged_<run>.hsp (the exposure_maps rule)
    clean_tile.py        ONE finished tile's store -> tombstone (the clean_tile rule)
    allocation.py        `sp run --in-allocation`: one campaign on node-local disk, published once
    shards.py            `sp stage` / `submit` / `stream` / `status`: a campaign as shards, one Slurm job each
    stage_cadc.py        what `sp stage` and `sp stream` fetch, and how: tiles in every band, exposures, catalogues and masks from the CADC vault, stars from Gaia, the dust map from Zenodo
    build_gaia_binaries.py  the Gaia stars and binaries around tiles or an exposure (rules tile_gaia_stars, exp_gaia_stars)
    compare_runs.py      summarize a run's products; compare two summaries
profiles/<machine>/config.yaml  per cluster (fir, nibi, narval, rorqual, trillium, candide): SLURM executor; apptainer SDM and binds
```

## Products and lifecycle

- **The atom is one rule == one `shapepipe_run` on one unit.** Its single
  declared output is that unit's manifest
  (`<unit dir>/manifests/<stage>.json`), not its product files — a missing
  CCD is often legitimate, and at DR6 scale per-CCD declaration means
  millions of paths.
- **Manifests are the DAG's currency, and they are success-only.**
  `completeness.py check` writes its full verdict — per-runner counts against
  expected counts, scraped failure reasons, the `shapepipe_run` exit status when nonzero
  — to the rule's `log:` (`<unit dir>/logs/<stage>.json`) on *every* run, and
  additionally to the declared `<stage>.json` manifest only when that verdict is
  a success. So `<stage>.json` on disk means "this stage succeeded", and a
  resume after an unclean death cannot schedule downstream work on top of a
  failure. Nothing unlinks anything: Snakemake deletes a failed job's declared
  output natively and never touches its log, which is why the profile runs
  *without* `keep-incomplete`. `sp report` reads both dirs — the manifest for
  success, the log for failure — and a unit with neither ran nothing.
- **Completeness is a count floor, not a taxonomy.** There is no per-unit
  wrapper script: the Snakefile's `unit_pre()` builds the unit's furniture and
  clears the stage's run dir as bash inlined into the rule's `params`, and
  `sp_shell()` composes every rule's shell as *prologue, one `shapepipe_run`,
  one `completeness.py check`*. That check counts products per mandatory runner
  against `completeness.py`'s floor and exits nonzero below it. Per-CCD
  attrition between floor and `expect` is tolerated. No 3-class taxonomy, no
  error-signature whitelist. `--keep-going` isolates a failure to its own
  DAG cone.
- **Stores are sharded.** Every tile/exposure runs its own `shapepipe_run`
  in `tiles/<2-char prefix>/<ID>/` or `exp/<prefix>/<base>/`. Configs are
  committed under `workflow/config/cfis/` and version with the rules that set
  the env vars they interpolate — there is no `config_src` knob, and no per-unit
  config symlink; `$SP_CONFIG` points straight at the committed directory.
- **Pixels are masked on the exposures; the sky is masked by lookup.**
  `exp_weightmask` finds saturation, bleed trails and cosmic rays in each CCD
  and writes the flag image SExtractor reads as `IMAFLAGS_ISO`, with the
  inverse-variance weights ngmix uses; it keeps the delivered image's static bad
  pixels. Everything fixed on the sky — star
  halos, manual masks, per-band coverage, MaxiMask — is supplied as
  healsparse maps and QUERIED once per object: the `mask_query` module writes a
  `MASK_EXT` column onto each CCD's detection catalogue (inside `exp_psf`), and
  `make_cat` writes one `MASK_<band>` column per band onto the final catalogue
  (inside `tile_make_cat`). Instrument flags mark corrupted measurements and
  reject objects here; the healsparse masks are location flags, and decisions
  about them are downstream, with one exception: PSF-star selection rejects
  candidates on the UNIONS manual mask (bit 8, `MASK_EXT == 0`), because
  extended objects such as M33 otherwise enter the PSF model itself. The final
  catalogue's `MASK_<band>` columns are never cut on. Map paths are config, not
  code, so regenerated products cost a config edit. `tile_detect` also masks
  stars itself, in `MASK_NATIVE`, by each object's distance to the Gaia stars
  `tile_gaia_stars` fetched. Nothing is rasterized.
- **Four HealSparse maps come out of the exposures.** At nside 131072,
  `npoint_<run>.hsp` counts filled pointing hulls of present main-array CCDs 0–35.
  The hull fills CCD gaps and excludes ear CCDs 36–39, regardless of PSF success.
  `ntaken_<run>.hsp` counts exposures covering each pixel with any CCD's DATASEC, ears included.
  `nexp_<run>.hsp` counts only CCDs with a validated PSF; `ntaken - nexp` measures CCD-level PSF losses.
  These three counts are uint8.
  `nflagged_<run>.hsp` (uint16) counts flagged CCD pixel centres inside validated CCD DATASEC coverage, with ~74 CCD pixels per sky pixel.
  The overscan border contributes neither coverage nor flags.
  `exp_maps` writes one packed uint16 fragment beside each PSF tar: the low three bits store 1 = pointing, 2 = taken, 4 = validated, and bits 3–10 store flag counts clipped at 255.
  Scalar fragments use compressed image storage (~2.6 MB per exposure); record-array table storage costs ~31 MB.
  `exposure_maps` sums the fragments; nothing in the workflow reads the four maps.
  `npoint` follows the v1.X npoint3 coverage-cut lineage, `nexp` supports an `N_EPOCH` cut, and `nflagged` diagnoses detector defects rather than exposures lost to the defect veto.
  A plain uint8 fragment is rejected with an exposure-specific backfill command.
  For reclaimed scratch stores, raw-MEF mode rewrites both the fragment and its completion manifest (the fragment is the durable DAG edge):

  ```bash
  python workflow/scripts/exp_maps.py --exp "$exp" \
    --image-mef "$raw/${exp}p.fits.fz" --flag-mef "$raw/${exp}p.flag.fits.fz" \
    --persist-manifest "$products/exp/${exp:0:2}/$exp/manifests/exp_persist.json" \
    --fragment "$products/exp/${exp:0:2}/$exp/maps/maps-$exp.hsp" \
    --manifest "$products/exp/${exp:0:2}/$exp/manifests/exp_maps.json"
  ```
- **External masks are wired.** `inputs.masks` is a third input root beside
  tiles and exposures, set per machine in the `machines:` table, required for
  data runs (a simulation without it vetoes no PSF star), exported as `$SP_INPUT_MASKS` and
  pointing at the UNIONS DR6 ugriz bit ladder: one boolean healsparse map per
  bit, nside 131072, `True` = masked. `config_tile_Mc.ini` names all 11 of them
  in `MASK_EXT_PATHS` under a `<flag value>_<name>` label, so `make_cat`
  writes `MASK_1_Faint_star_halos` … `MASK_2048_z2` and `final_cat.param`
  carries the matching 11 names; the config holds the label table.
  `MASK_2048_z2` is True where there is *no* Pan-STARRS z data, so an OR over
  every column masks everything. ShapePipe cuts on none of them; the mask
  choice is sp_validation's.
- **The index is parse-time data, never a rule input.** Appending tiles
  changes which jobs exist without invalidating completed work.
- **Exposure products are not `temp()`.** Exposures overlap tiles, so
  `temp()` would cascade destructive reruns when a tile is appended later.
  Reclamation is the in-DAG `clean_exposure` rule instead: one job per
  exposure, taking every consuming tile's `tile_vignets` manifest as input, or
  its `final_cat` under `per_image_detection`, where ngmix reads the exposures
  (the campaign-wide consumer set comes from the accumulating index), which
  deletes the store *and* the exposure's `manifests/` and `logs/`, and leaves a
  `cleaned.json` tombstone. Deleting the manifests is what makes a late append
  correct: the
  appended tile finds an unbuilt chain and regenerates it. The `clean:` flag
  in `config.yaml` gates it; flipping it on later reclaims retroactively,
  since the missing tombstones schedule exactly the outstanding clean jobs.
  The tombstone is written *before* anything is deleted, so a crash can cost
  disk but never the record.
- **Tile epoch-cut diagnostics survive cleaning.**
  `tile_ngmix` completeness checks capture PR #922's five counters before each chunk's temporary directory goes away.
  `tile_make_cat` sums all configured chunks and publishes `tile_make_cat.json` beside the tile's persistent `final_cat`.
  Its `epoch_cuts` field contains `schema_version: 2`, `n_chunks`, per-chunk `chunks`, and tile `totals` for `considered`, `masked_fraction`, `footprint_defect`, `failed`, and `objects_emptied`.
  `footprint_defect` counts epochs rejected for a defect on the object's own ISO footprint (D0), or an unavailable footprint.
  Schema-1 records, which count `central_veto` (the fixed-radius veto before D0) in its place, remain valid; one tile's chunks cannot mix the two.
  Counts are sequential veto counts, not independent cut incidences; `objects_emptied` counts objects whose considered epochs were all removed before fitting.
  Missing, malformed, or duplicate summaries fail completeness rather than becoming zeros.
  `clean_tile` validates the durable count record before touching scratch, so `clean_tiles: true` needs no module-log retention override.
  This requires an ngmix build with PR #922's end-of-loop `epoch cuts:` summary, including on empty chunks.
  Older code without that summary fails the ngmix completeness check and leaves scratch intact.

  Every tile joined to the external catalogue (`tile_detection: unions_catalogue`) also publishes `catalogue_match` in this same `tile_make_cat.json` (under `<products_dir>/tiles/<shard>/<tile>/`).
  It contains integer `n_sextractor`, `n_external`, `n_paired`, `n_external_only`, `n_dropped`, plus `external_paired_fraction` (zero for an empty external catalogue) and `external_warning_budget`.
  The budget is `max(20, 0.02 * n_external + 50)` when any pairs exist, otherwise `max(20, 0.02 * n_external)`; exceeding it only warns.
  The SExtractor-side mismatch still fails hard.
  The record travels from detection FITS headers through `tile_detect.json` before scratch cleanup, without changing catalogue rows.
  Join the manifest's `unit` converted to float to the final catalogue's `TILE_ID` to cut downstream; records exist for passing and warning tiles alike, including zero-object tiles.
  Runs without an external join omit `catalogue_match`.
  A zero-detection tile is valid: detection writes zero-row `LDAC_OBJECTS`/`EPOCH_*` tables and an explicitly shaped `SEG_VIGNET`; pairing records zero pairs and warns when above budget.
  PSF interpolation and vignette extraction write empty SQLite stores, each ngmix chunk and their merge write five zero-row shear HDUs with zero epoch-cut counts, and make-cat publishes an HDF5 catalogue with the normal columns and zero rows.
  Completeness counts these files, not their rows; the campaign merge retains the tile as a zero-length structured dataset rather than losing its identity.
  The workflow keeps its configured static ngmix fan-out even for zero objects: `ngmix_range.py` writes a normal ranges document with every chunk set to the positive empty interval `(2, 1)`.
  This avoids the unbounded `ROW_MAX <= 0` sentinel and lets every scheduled chunk publish its normal empty product, so merge and completeness need no separate zero-chunk graph.
  Nonzero partitions are unchanged.
  For example, real b619 tile 058.220 has `(n_sextractor, n_external, n_paired, n_external_only, n_dropped) = (774, 845, 774, 71, 0)`, fraction `774/845 = 0.9159763313609467`, budget `66.9`, and now warns rather than failing.

  For an **idle existing campaign** with kept logs, use `workflow/scripts/backfill_epoch_cuts.py --run-dir <run> --products-dir <products> --n-chunks <N> --dry-run` first.
  Alternatively pass `--config <run_config.yaml>` to resolve products and chunk count from the run's frozen `workflow/config.yaml` plus its run config.
  The script skips tiles without a nonempty persisted catalogue and refuses missing or ambiguous chunk evidence.
  Without `--dry-run`, it publishes the same manifest schema and reclaims through `clean_tile.reclaim`, including its survivor checks and tombstone.
  Don't use it while jobs or another cleaner are writing the campaign.
  Dry-run reads metadata and small logs only, writes nothing, and reports logical regular-file bytes (not allocated blocks), without following symlinks.

  **Deploy at a campaign boundary.**
  The completeness/helper hash is part of every ShapePipe rule's `params`; this change also alters make-cat's params, outputs and shell, and clean-tile's inputs and shell.
  An ordinary resume against old completed tiles can therefore schedule science stages again, even after their exposure stores have been reclaimed.
  Backfill old campaigns without changing their frozen code or resuming them against this workflow; removing the log-retention override is appropriate for new campaigns running this contract.

- **A finished tile declares no reclaimed exposures.** Deleting an exposure's
  manifests would otherwise rerun every other tile that reads it, and those
  reruns spread across the exposure-overlap component. So a tile whose
  `final_cat` exists drops the exposure manifests that are gone from its input
  list, and holds the rest through `ancient()`. This is why the profile runs
  with `rerun-triggers: [mtime, params, code, software-env]`: the `input`
  trigger reads that cut as a reason to rerun the very tiles it protects.
  Know the consequence — `--forcerun` on a tile whose `final_cat` exists will
  not rebuild its reclaimed exposures. Delete the `final_cat` first.
- **PSF products are persisted independently of scratch cleanup.** `exp_persist`
  writes `<products_dir>/exp/<prefix>/<base>/psf/<base>.tar` and a manifest,
  even with `clean: false`. See `workflow/scripts/persist_exp.py` for retention
  guarantees, measured storage costs, and packing details; see
  `workflow/CONTRACTS` for cleanup ordering.
- **Configure optional retention with `persist_exp:`.** Product names and their
  meanings live in `workflow/scripts/persist_exp.py`; `persist_exp.py --list-products`
  prints them. The default is `psf_model` and `psfex_cat`, and `psf_validation` is mandatory
  regardless of the list. Retention is additive: shrinking the list does not
  remove saved products. Remove products explicitly from `products_dir`.
- **The campaign ends in two merged catalogues, and the workflow makes both.**
  Everything above is per unit; the two products downstream analysis actually
  opens are per *campaign*.
  `star_cat_merge` collects every exposure's every CCD's `psf_validation` into
  `<products_dir>/full_starcat_<run>.hdf5`, one dataset per exposure at
  `exposures/<exp>` — the rho/tau statistics input. It reads the members
  straight out of the per-exposure tars (`tarfile`; unpacking ~800k files to
  merge them would defeat the tar's whole purpose), keeps their native dtypes,
  and stores `CCD_NB` as an int. Every row also carries the ASCII exposure ID
  `EXP_ID` and zero-based `SOURCE_ORDINAL` within the CCD, including when
  the merge reads older validation files without those columns.
  Each row of `exposures/<exp>` is a validation star: every fitted star when
  no reserve is held out (`psf_star_selection: star_selection_hsm_gaia_all`),
  or each held-out reserve star when a split is used (every other selection).
  `HSM_*_STAR` are the star's moments; `HSM_*_PSF` are those of the PSF model without this star
  (without the held-out reserve when a reserve is used, or with the saved
  leave-one-out shift from `STAR_FIT` added before rendering when every star is
  fitted); `HSM_*_PSF_GAL` those of the PSF model galaxies receive, at the
  magnitude `HSM_*_PSF` is evaluated at, so that `PSF_GAL` minus `PSF` is the
  pull of the star (or reserve) alone; `HSM_*_PSF_GAL_ZEROFLUX` those of the
  galaxies' model in the zero-flux limit of the brighter-fatter effect, as
  galaxies receive it. All are at the star's position and colour. **Do not
  correlate one-star-out `HSM_*_PSF` residuals directly across star pairs as if
  stars were independent:** each star pulls the model at its neighbours, giving
  `rho_1` the wrong sign; compute pair-out residuals from `STAR_FIT` via
  `shapepipe.modules.psfex_reg_package.star_fit.rebuild_exposure_precision`.
  `joint_stars`, `jax_pixel` and the pixel PSF fitted without PSFEx fit the
  galaxies' model to every selected star (including any reserve); for every
  other `psfex_reg_prior` the three PSFs are equal. Only the pixel PSF fitted
  without PSFEx depends on flux; for the others `PSF_GAL_ZEROFLUX` equals
  `PSF_GAL`. Under `psf_galaxies_held_out: true` galaxies receive the fit
  without the held-out stars, so `PSF_GAL` equals `PSF`. With `SP_TRUE_PSF_DIR`
  both `PSF_GAL` sets are the simulation's input model, and with
  `SP_GIVEN_PSF_DIR`, which needs a PSF option fitted without PSFEx, all sets
  are the given model's; one that depends on flux and was written without the
  galaxies' model at the reference magnitude leaves `PSF_GAL` NaN with
  `HSM_FLAG_PSF_GAL` 1. A validation file without the `PSF_GAL` columns gives
  its stars NaN and flag 1 in them; the merge requires the `PSF` and `STAR`
  columns.

  Each `.psf` file written by `joint_stars`, `jax_pixel`, `stack5`,
  `stack5_shared_optics`, or the other standalone pixel-PSF modes carries a
  `STAR_FIT` binary table (one row per fitted star on that CCD): pixel position
  (`X`, `Y`), sky position (`RA`, `DEC`), `SNR`, `MAG`, final-solve values
  (`Y_G1`, `Y_G2`, `Y_T`) and diagonal noise variances (`N_G1`, `N_G2`, `N_T`)
  in the focal-plane frame, and the leave-one-out model shifts (`DG1_LOO`,
  `DG2_LOO`, `DT_LOO`, model without star minus model with star in the
  focal-plane frame). Its header stores the CCD id (`SF_CCD`), kernel name
  (`SF_KERN`), shape and size kernel hyperparameters (`SF_PS0`..`SF_PS6`,
  `SF_PT0`..`SF_PT6`), shared-optics flags and settings (`SF_OPT`, `SF_KDYN`,
  `SF_PDEG`, `SF_OFILE`), whether a reserve was held out (`SF_RSV`), the total
  fitted star count (`SF_NSTAR`), the star-noise scale (`SF_EPS`), and the
  reference PSF size in arcsec² (`SF_TREF`).

  The pixel PSF fitted without PSFEx has two stages, and pair-out residuals from
  `STAR_FIT` leave the two stars out of the second only. Its rho statistics
  therefore need a term for the first stage, measured once per version of the
  PSF model on about 80 exposures:

  ```bash
  python -m shapepipe.modules.jax_psf_package.first_stage \
      --prior stack5 --out DIR [--part K/N] EXPOSURE...
  ```

  It refits each exposure ten times without a tenth of its stars (3 to 10
  minutes per exposure on 4 cores) and writes `DIR/first_stage.npz`, whose
  `difference` is what to add to `rho_1` to `rho_5` of pairs left out, for two
  stars in one exposure and in different exposures. `joint_stars` needs no such
  term: its residuals equal full refits.

  The same HDF5 file holds every exposure's fitted stars at `psfex_stars/<exp>`:
  `X`, `Y` (CCD pixels), `RA`, `DEC` (degrees), `SNR_PSF` (from `psfex_cat`
  when present, NaN when fitted without PSFEx), `SNR_WIN`, `MAG_AUTO`,
  `Y_G1`, `Y_G2`, `Y_T`, `N_G1`, `N_G2`, `N_T`, `DG1_LOO`, `DG2_LOO`, `DT_LOO`,
  and `CCD_NB`, with the exposure's kernel parameters stored as `sf_*` dataset
  attributes (`sf_kernel`, `sf_p_shape`, `sf_p_size`, `sf_shared_optics`,
  `sf_has_reserve`, `sf_n_stars`, `sf_eps`, `sf_t_ref`, plus `sf_k_dyn`,
  `sf_poly_deg`, `sf_optics_file` for shared optics). `merge_star_cat.py` reads `STAR_FIT`
  straight out of `*.psf` members without requiring `psfex_cat`, and falls back
  to `psfex_cat` for models without `STAR_FIT` (leaving the `STAR_FIT` columns
  NaN). sp_validation opens the flat FITS name, `full_starcat-0000000.fits`;
  its readers move to this file under
  [sp_validation#340](https://github.com/CosmoStat/sp_validation/issues/340),
  the same migration that retires the `patches/` key on the tile side. The rule
  exists whenever the campaign has a persisted exposure.
  **Two writers, one schema.** The module runner still emits the flat FITS
  table through `MergeStarCatPSFEX`, and this rule emits the hdf5; they are
  separate implementations on purpose, because only one of them reads tars,
  keeps native dtypes and reconciles. Their column names must agree;
  `tests/unit/test_star_cat_columns.py` enforces that coupling.
  `final_cat_merge` collects every ready tile's `final_cat-<ID>.hdf5` into
  `<products_dir>/final_cat_<run>.hdf5`: one dataset per tile under a group
  named `patches/<run>`, the `final_cat.param` columns, an `n_tiles` attribute.
  That schema is what sp_validation's reader opens, so it is fixed; the column
  extraction reuses `scripts/python/create_final_cat.py` while the file is
  written here, because that script's own discovery walks a directory layout
  this workflow does not have. The run config's `run:` names both files and the
  group.
  Each optional stage of the run appends its own list, `final_cat_<stage>.param`.
  **sp_validation's redshift bins read these columns by name, so their names and
  meanings are fixed:**

  | column | meaning |
  |---|---|
  | `OBJECT_ID` | the tile detection, 10¹² + TILE_ID·10⁶ + NUMBER (native detection columns) |
  | `FLUX_SW_<band>` | Tractor's shape-weighted flux [µJy, AB], corrected for Galactic extinction unless `tractor.dust_map` is empty; `<band>` is `u`, `g`, `r`, `i`, `z` (HSC) or `z2` (Pan-STARRS); NaN where `OK_<band>` is false |
  | `FLUXERR_SW_<band>` | its 1σ error, in the same units and with the same correction |
  | `OK_<band>` | whether the band was measured for the object: at most half of the galaxy's light, by its model profile, falls on pixels without data |
  | `Z_PHOT` | frostz's photo-z, the posterior median; NaN with fewer than `frostz.min_bands` bands |

  Each tile's `final_cat-<ID>.hdf5` also has the attributes `PHOTOMETRY_BANDS`,
  the bands measured, and `PHOTOMETRY_PSF_STARS`, the stars Tractor's PSFs were
  made from: a tile with none has no photometry. The columns describe the tile detection. With per-image detection a detection has one
  row per `NGMIX_SLOT`, which repeats them, so `OBJECT_ID` alone is not unique:
  `NGMIX_SLOT == 0` keeps each detection once, and (`OBJECT_ID`, `NGMIX_SLOT`)
  names a row.

  Per-image detection (`per_image_detection: true`) finds galaxies on the whole
  sky of the tile, whatever the tile detection found, and adds
  (`<TYPE>` is `NOSHEAR`, `1P`, `1M`, `2P` or `2M`; the full list is
  `config/cfis/final_cat_per_image.param`):

  | column | meaning |
  |---|---|
  | `NGMIX_SLOT` | the row's place among those that share a tile object, from 0; a tile object with no galaxy nearest to it keeps one row, which no image detected |
  | `RA`, `DEC` | the row's own position [deg]; the `MASK_*` columns of the UNIONS sky maps and `PRIMARY` are read there |
  | `NGMIX_DETECTED_<TYPE>` | whether this image has a galaxy in the row: select on it for the image whose shapes are averaged |
  | `NGMIX_RA_<TYPE>`, `NGMIX_DEC_<TYPE>` | the centre fitted on this image, on the unsheared sky [deg] |
  | `NGMIX_DET_STATUS_<TYPE>`, `NGMIX_DET_NU_<TYPE>`, `NGMIX_DET_AREA_<TYPE>` | how it was found, its peak significance, and its outline's area [pixels] |
  | `TILE_OBJECT_DIST` | from (`RA`, `DEC`) to the nearest tile object [arcsec], at any distance: the object whose `NUMBER`, `OBJECT_ID`, `XWIN_WORLD`, photometry and photo-z the row carries |

  With `aperture_photometry`, the merged catalogue adds each row's own photometry
  on every image (`config/cfis/final_cat_aperture.param`): `FLUX_AP_<band>_<TYPE>`
  and `FLUXERR_AP_<band>_<TYPE>` [uJy], NaN where the band has no data, and
  `Z_PHOT_<TYPE>`. They stay in `aperture_phot-<tile>.parquet` beside each tile's
  `final_cat`, which does not hold them.

  `TILE_OBJECT_DIST` is a diagnostic: **never cut or bin on it**. The rows far
  from a tile object are the galaxies the tile's one detection missed, so
  dropping them selects on that detection, which does not respond to shear, and
  biases the shear.
  Both reconcile through one shared module (`hdf5_reconcile.py`) so the
  campaign's two products cannot disagree about what an output owes its inputs.
  Each adds the units that have no dataset, drops datasets whose unit left the
  campaign, re-reads one whose source changed (every dataset records its
  source's size and mtime) or whose column set moved (a digest on the file's
  root), and leaves the rest unread — because re-reading a campaign to add one
  unit is ~800 GB of IO at DR6 scale. The *content* is still a function of the
  input set; the byte layout is not, and a no-op leaves the file untouched
  rather than rewritten.
  Both rerun when the set changes: the unit ids' fingerprint rides on `params`.
  Neither is a `localrule` — one job over ~20k units is real work — and neither
  puts its input paths in its shell, which is not fastidiousness: ~20k paths is
  an order of magnitude over Linux's 128 KiB `MAX_ARG_STRLEN` for a single argv
  entry, so each job is handed the tile list and the run index and derives the
  same set from them.
- **A dead tile can be told to stop pinning exposures.** An exposure is
  cleanable only once every consuming tile has its vignets, so one
  permanently-failed tile holds its ~80 exposures for the life of the
  campaign. List it under `clean_ignore_tiles:` in `config.yaml` and it leaves
  the consumer sets. Retrying an ignored tile later is legal and expensive:
  its exposure chains are gone and rebuild from scratch.
- **A reclaimed exposure reports as `cleaned`.** `run_report.py` reads the
  absorbed manifests out of `cleaned.json`, so a reclaimed exposure keeps its
  per-runner counts and blocks no tile. The logs go with the manifests — a log
  claiming `complete` for a store that is gone would contradict the unbuilt
  chain the DAG must see, and its content duplicates the manifest anyway.
  The `exp_psf` benchmark tsv lives beside both dirs, not inside either, so
  reclamation does not eat the memory-sizing data.
- **Failure is a report, not a gate.** `run_report.py` disk-scans the trees
  against the count table and enumerates shortfalls (whole-unit absence vs
  per-CCD attrition). It runs standalone — a DAG report node would itself be
  poisoned by the failures it must enumerate — and fires automatically from
  the COMPUTE invocation's `onsuccess`/`onerror` hooks, or on demand via
  `sp report`.
