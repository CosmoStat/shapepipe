"""MORPHOLOGY RUNNER.

Module runner for ``morphology``: PSF-deconvolved morphology of the tile's
detections, written to ``morphology-XXX-YYY.hdf5``.

Config ([MORPHOLOGY_RUNNER]):
    PSF_GRID         optional coadd PSF lattice (.npz) from the exposure PSF
                     models; default is a stack of the tile's own stars
    N_CELL           PSF cells per tile side for the star stack (default 5)
    MIN_PSF_STARS    stars a cell needs for its own stack (default 12)
    N_ITER           iterations per model (default 15)
    N_WORKERS        CPU worker processes; 1 (default) fits in this process,
                     on a GPU if JAX has one

"""

from pathlib import Path

from shapepipe.modules.module_decorator import module_runner
from shapepipe.modules.morphology_package.morphology import measure_tile


@module_runner(
    version="1.0",
    input_module=[
        "sextractor_runner",
        "get_images_runner",
        "uncompress_fits_runner",
    ],
    file_pattern=["tile_sexcat", "CFIS_image", "CFIS_weight"],
    file_ext=[".fits", ".fits", ".fits"],
    depends=["numpy", "scipy", "astropy", "h5py", "jax"],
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

    det_cat_path, image_path, weight_path = input_file_list
    measure_tile(
        det_cat_path,
        image_path,
        weight_path,
        file_number_string,
        Path(run_dirs["output"]) / f"morphology{file_number_string}.hdf5",
        psf_grid_path=opt("PSF_GRID", "") or None,
        n_cell=int(opt("N_CELL", "5")),
        min_psf_stars=int(opt("MIN_PSF_STARS", "12")),
        n_iter=int(opt("N_ITER", "15")),
        n_workers=int(opt("N_WORKERS", "1")),
        w_log=w_log,
    )
    return None, None
