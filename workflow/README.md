# The survey workflow

One command takes UNIONS exposures and coadds to a catalogue of shapes, photometry and
photo-z. Snakemake plans the steps; each step is one `shapepipe_run` on one tile or one
exposure. `workflow/bin/sp` is the only entry point, and a job runs from a copy of the code
taken when it starts, so that editing the checkout never reaches it.

What the catalogues hold, column by column, is in [PRODUCTS.md](PRODUCTS.md). Why each
choice was made is in `analyses/*/astra.yaml`.

## Run it

```yaml
# my_run.yaml
run: my_campaign
tile_list: /path/to/tiles.txt      # one tile per line, 186.307
machine: candide                   # or fir, nibi, narval, rorqual, trillium
```

```bash
workflow/bin/sp stream -c my_run.yaml    # on a node with internet, in tmux or a one-core job
workflow/bin/sp status -c my_run.yaml    # shards done, running and waiting; cost per tile
```

`sp stream` cuts the tile list into shards, blocks of a few neighboring tiles that run end
to end in one Slurm job on the node's own disk. It fetches each shard's images shortly
before its job and deletes them when no shard needs them, so that the whole five-band
survey, 68 TB, takes 1.2 TB at a time.

- **Stopping it loses nothing.** Its state is what is on disk and in the queue: give the
  same command again after a kill or a reboot.
- **A shard that fails twice** (`shards.attempts`) is set aside and named at the end; the
  command given again tries it again. A shard starts clean and nothing resumes inside it.
- **It deletes only what it fetched.** Images that `inputs.tiles` or `inputs.exposures`
  already hold are linked, and only the link goes.
- `inputs.compressed` names a directory where each job leaves compressed copies of its
  images, 24 TB for the whole survey, which any later run that names it reads instead of
  fetching. Coadds are stored in steps of 1/16 of their noise: on two tiles the median
  galaxy's shape moved by 0.014 of its error, its photo-z by 0.008, its fluxes by 0.02 to
  0.03, and 2% had a flux move by more than its error, where Tractor's fit settled on
  another model.
- Logs are in `<products_dir>/logs`.

`sp stage -c my_run.yaml` fetches every image into `inputs.tiles` and `inputs.exposures`
first, for tiles whose images should stay. `sp run -c my_run.yaml` runs a tile list as one
shard inside the Slurm job it is called from, which is what `sp stream` submits.
`workflow/examples/` has a run config of real tiles and one of a simulation.

**Once per user:** a certificate of a member of the collaboration, which the archive asks for.

```bash
uvx --from cadcutils cadc-get-cert -u <CADC user>             # ~/.ssl/cadcproxy.pem
```

`uvx` comes with [uv](https://docs.astral.sh/uv/).

Everything else comes by itself. The first command makes an environment for Snakemake, and
`sp stream` pulls the image that CI built from this checkout's `Dockerfile` and `uv.lock`.
Both are kept in `~/.cache/shapepipe`, which all nodes see; `sp container pull` fetches them
ahead, for `sp run` alone. To run on another machine, give its `base_dir`, `binds` and
`shards`, as an entry of `config.yaml` has them, in the run config.

Login nodes take short commands only. On Narval, Rorqual, Trillium and Candide the compute
nodes have no internet, so what fetches runs on a login or data-transfer node.

## What goes in

`sp stream` and `sp stage` fetch everything, once for all campaigns, into directories under
the machine's `base_dir`, and compare each file with its checksum. A run that lacks a file
stops before any job and names it.

| input | from |
|---|---|
| r coadds and weights; the exposures named in their headers, with weights and flags | CADC |
| coadds of the other bands: u, g and z (Subaru), i and z2 (Pan-STARRS) | CADC |
| UNIONS sky masks, 11 HealSparse maps | CADC |
| Gaia DR3 stars of the whole survey: star masks, star colours (`scripts/build_gaia_dr3_unions.py`) | CADC |
| dust map, SFD E(B−V) | [Zenodo 8207175](https://doi.org/10.5281/zenodo.8207175) |
| Gaia DR4 stars of the whole survey: which are certainly single, and which binaries (`scripts/build_gaia_dr4_unions.py`) | CADC |
| photo-z weights, trained on this pipeline's own photometry (`python -m shapepipe.modules.frostz_package.train`) | [GitHub release](https://github.com/CosmoStat/shapepipe/releases/tag/frostz-weights-v2) |

## What comes out

Each shard ends in `<products_dir>/shard_NNN/products/`: `final_cat_<run>_shard_NNN.hdf5`
(shapes, photometry, photo-z), `full_starcat_<run>_shard_NNN.hdf5` (the PSF at the stars held
out of its fit), and maps of the exposures; `shards.publish_exp: true` keeps the PSF models too.
Beside `products/`, `COMPLETE.json` is there when every tile has its catalogue, and
`STATUS.json` records the commit, the image, the node and the time.

`scripts/compare_runs.py` says whether two runs of the same tiles agree: `summarize` each,
then `compare` the two summaries.

## What it computes

| step | rule | what it does |
|---|---|---|
| masks and weights | `exp_split`, `exp_weightmask` | splits an exposure by CCD, masks saturation, bleed trails, cosmic rays and satellite trails, makes inverse-variance weights |
| PSF | `exp_psf` | selects stars, takes the sky left around each off its stamp, and fits the PSF to the pixels of those Gaia DR4 shows to be single, all 40 CCDs together, with a term for each star's colour |
| detection | `exp_psf`, `tile_detect` | finds, splits and measures the stars of each CCD and the objects of the coadd, which is filtered with its own PSF, with ShapePipe's own code (`utilities/detection.py`) |
| photometry, photo-z | `tile_tractor` | fits every object in every band with Tractor, then frostz's redshift and spectrum |
| PSF at the galaxies | `tile_vignets` | the PSF of each exposure at each galaxy's position and colour |
| shapes | `tile_ngmix` | metacalibration; detects again on each of the five images, and fits |
| photometry on each image | `tile_aperture` | fluxes and photo-z of every row on its own five images |
| catalogues | `tile_make_cat`, `final_cat_merge`, `star_cat_merge`, `exposure_maps` | one catalogue per tile, then the shard's |

## What a run config can change

A setting that nobody is comparing has one value, written where it is used. These keys
remain, and a run config that sets any other stops.

| key | why it is a choice |
|---|---|
| `run`, `tile_list`, `machine`, `input_type`, `inputs`, `outputs`, `base_dir`, `binds`, `shards`, `container`, `apptainer_args`, `pythonpath` | what to run, and where |
| `tractor`, `frostz` | the bands of a tile and where a simulation's are; photo-z weights are being retrained |
| `hsc_z_fit`, `hsc_z_dir`, `hsc_g_fit`, `hsc_g_dir`, `aperture_photometry` | their effect on the shear bias is being measured |
| `psf_model`, `exposure_masking`, `ccd_size`, `gaia_star_cat`, `gaia_binary_cat`, `gaia_colour_cat`, `psf_dict` | what a simulation knows of its own PSF, noise, CCDs and stars |
| `psfex_reg_prior` | the PSF's focal-plane prior is being compared |
| `clean`, `persist_exp` | what a run deletes and keeps |
| `psf_galaxies_held_out` | τ₂, galaxy shapes against the residuals of the held-out stars, needs a PSF fitted without them |
| `ngmix_backend` | shapes on the CPU or a GPU |

`config.yaml` describes each beside its default. `tractor: {bands: }` measures shapes in r
alone. Without photometry galaxies have no colour, so the PSF is then fitted without its
colour term, and the log says so.

**On a GPU.** `sp run` starts a JAX server on each GPU of its job, and the
rules send it their exposures and tiles. The run config asks for the GPU (`shards.sbatch`),
names an account that may use GPUs (`shards.accounts`) where the cluster has them apart,
adds `apptainer_args: --nv`, and names in `pythonpath` a directory with
`jax-cuda12-plugin[with-cuda]` in the version of the image's JAX. `ngmix_backend: jax` fits
shapes there too — r alone or r and Subaru z together — running metacalibration in single
precision and adaptive moments, shear transforms and Levenberg-Marquardt in double. Use a
GPU for compute-bound runs (such as image simulations) on H100s (~40–55 tiles/h
device-limited for five-image r+z, fed by 16–24 CPU cores) or L40S (~14–19 tiles/h, ~18–24
EPYC cores' worth of shape fitting); leave low-FP64 GPUs such as RTX 8000 (~1.5 tiles/h)
and download-bound survey shards on CPU `numba` (1.3 core-hours/tile on EPYC 9335; JAX on
CPU is 5–9× slower).

## Image simulations

`input_type: image_sims` runs the same pipeline on simulated images, so that the shear bias
measured there is that of the catalogue. What differs from data:

- **The PSF** is the simulation's own, read from `psf_dict` (`psf_model: fake`). Images with
  stars and a PSF that varies smoothly over the focal plane can have it fitted
  (`psf_model: psfex`); SKiLLS images cannot, having one unrelated PSF per CCD.
- **Weights and flags** are those delivered with the images. Exposures drawn with a sky level
  take `exposure_masking: weightmask`, as data do.
- **Detection** under the known PSF uses a round filter, because the filter of the data is
  made from fitted PSFs. The bias measured that way is not that of the data's detection.
- **Photometry** is measured where `tractor.bands` and `tractor.band_dirs` are named, photo-z
  where `frostz.bundle` and `tractor.dust_map` are too, and shapes in r and z together where `hsc_z_dir` is.
- **Nothing is fetched.** A fitted PSF needs the simulated stars, in `.npz` files:

| key | what it holds | arrays |
|---|---|---|
| `gaia_star_cat` | the stars, for the tile's star masks | `ra`, `dec` [deg], `phot_g_mean_mag` |
| `gaia_binary_cat` | the stars to keep out of the PSF fit. All others count as single, so with empty arrays the fit takes stars down to r = 22.5, where on data Gaia is sure of few beyond r = 21.3; list the faint ones in that proportion to fit the stars the data are fitted to | `ra`, `dec` [deg]; empty arrays reject none |
| `gaia_colour_cat` | the stars' colours, if they have any: the PSF then keeps its colour term, given photo-z | `ra`, `dec` [deg], `bp_rp` |

`config/cfis_image_sims/` holds files of its own only where the images are named differently,
and a star selection without `MAX_TRAIN`: on data a CCD's stars beyond 200 join the held-out
ones, in simulations the fit draws 200 of them and leaves the rest;
everything else links to `config/cfis/`.

## Add a variant

1. Give the key its default and a comment in `config.yaml`, and a line in the table above
   that says who is comparing what.
2. Check its value in the `Snakefile`, so that a bad one stops the run before any job, and
   export it as an `SP_` variable in the step's rule.
3. Read it in the step's ini as `OPTION = ${SP_MY_OPTION:-default}`, and in the module.
4. List new columns in `config/cfis/final_cat_<name>.param`, and the file in
   `FINAL_CAT_EXTRA_PARAMS`.
5. Test the plan in `tests/workflow/`, and record the choice in `analyses/<stage>/astra.yaml`.

When the comparison is settled, the key goes and the value stays.

## Reproduce a release

Check out its commit; that checkout's own README and examples say how to run it.

| catalogue | commit | configuration |
|---|---|---|
| v2.1.0-rc.2 | tag `v2.1.0-rc.2`; `73a766c79` is the last commit whose workflow can still run its configuration | `workflow/examples/release_v2.1.0-rc.2.yaml` at `73a766c79` |
| v2.0.0, v2.0.1 | `61b6255f` for most tiles; the others in `astra.yaml`, `baseline_run1` | the settings in the same entry |

## Inside

- **Two passes.** Which exposures a tile needs is written in its image, so `sp run` first
  prepares the tiles, then plans everything else from the exposures they name.
- **A manifest means success.** A step's one declared output is
  `<unit>/manifests/<step>.json`, written only when `completeness.py` counts the products it
  expects. The same report goes to `<unit>/logs/` every time. A CCD without a usable PSF is
  tolerated; the tile goes on without that epoch.
- **Masks of the sky never touch pixels.** Star halos, manual masks and coverage are looked up
  per object into `MASK_*` columns, and nothing is cut on them here, except that PSF stars
  avoid the manual mask.
- **Exposures and tiles are deleted when nothing needs them** (`clean`), after
  their products are in `products_dir`.
- `logs/sp.log` ends with what failed and why, and `products/index/run_report.json` has all
  of it. When a block runs again, the failed attempt's log stays as `logs/sp-<job>.log`.
- `CONTRACTS` holds the rules that `workflow/` must keep.
