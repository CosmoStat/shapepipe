# The Snakemake workflow

Production ShapePipe runs — a tile list, not a tile — are orchestrated by the
Snakemake workflow in `workflow/`. It is the only orchestration for real data;
the bit-coded bash job scripts (`run_job_sp_canfar_v2.0.bash`,
`job_sp_canfar_v2.0.bash`) remain only as the entry point of sp_validation's
image-simulation chain.

**Module code is untouched by it.** Every rule ultimately calls
`shapepipe_run -c <config>` on the config chains described in
[Configuration](configuration.md); the workflow supplies the scheduling, the
per-unit isolation, the bookkeeping and the reclamation around them. Reading
[Basic execution](basic_execution.md) first is still the right order.

[`workflow/README.md`](https://github.com/CosmoStat/shapepipe/blob/develop/workflow/README.md)
says how to run it, what goes in and comes out, and how to add a variant;
[`workflow/PRODUCTS.md`](https://github.com/CosmoStat/shapepipe/blob/develop/workflow/PRODUCTS.md)
describes the catalogues column by column. The design record is
[issue #848](https://github.com/CosmoStat/shapepipe/issues/848), and
[Container workflow](container.md) says how the images are built.

## Neighbour masks on the exposure grid

The workflow detects galaxies on each metacalibrated image, and their neighbour masks come from there.
A configuration of your own can instead have ngmix fit the tile catalogue's objects on single-exposure stamps, whose neighbour, footprint and off-tile masks come from detection on the tile.
The multi-epoch vignetmaker then takes tile detection's `segmentation` image as a fourth input (after `sexcat`, `log_exp_headers` and `exp_numbers`) and stores, with every image epoch, the segmentation sampled at that exposure stamp's own pixel centres through both WCSs: `SEG_VIGNET` (int32 labels), `NEIGHBOUR` and `OFF_TILE` (bool).
Its labels are the catalogue's `NUMBER`, and -1 for light that is no object's own.
