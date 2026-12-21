"""MORPHOLOGY RUNNER.

Module runner for ``morphology``: PSF-deconvolved morphology of the tile's
detections, written to ``morphology-XXX-YYY.parquet``.

Config ([MORPHOLOGY_RUNNER]):
    TILE_DIRS        comma-separated directories with the r-band tile and weight
    PSF_GRID         optional coadd PSF lattice (.npz) from the exposure PSF
                     models; default is a stack of the tile's own stars
    N_CELL           PSF cells per tile side for the star stack (default 5)
    MIN_PSF_STARS    stars a cell needs for its own stack (default 12)
    N_ITER           iterations per model (default 15)
    N_WORKERS        CPU worker processes (default 1; ignored on a GPU)

"""

from pathlib import Path

from shapepipe.modules.module_decorator import module_runner
from shapepipe.modules.morphology_package.morphology import measure_tile
from shapepipe.modules.tractor_package.tile import tile_name_dash


@module_runner(
    version="1.0",
    input_module="sextractor_runner",
    file_pattern="tile_sexcat",
    file_ext=".fits",
    depends=["numpy", "scipy", "astropy", "jax", "pyarrow"],
)
def morphology_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Define The Morphology Runner."""

    def opt(key, default):
        if config.has_option(module_config_sec, key):
            return config.getexpanded(module_config_sec, key)
        return default

    tile_dirs = [
        d.strip()
        for d in config.getexpanded(module_config_sec, "TILE_DIRS").split(",")
    ]
    name = f"morphology-{tile_name_dash(file_number_string)}.parquet"
    measure_tile(
        input_file_list[0],
        file_number_string,
        tile_dirs,
        Path(run_dirs["output"]) / name,
        psf_grid_path=opt("PSF_GRID", "") or None,
        n_cell=int(opt("N_CELL", "5")),
        min_psf_stars=int(opt("MIN_PSF_STARS", "12")),
        n_iter=int(opt("N_ITER", "15")),
        n_workers=int(opt("N_WORKERS", "1")),
        w_log=w_log,
    )
    return None, None
