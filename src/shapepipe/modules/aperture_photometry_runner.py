"""APERTURE PHOTOMETRY RUNNER.

Module runner for ``aperture_photometry``: fluxes and a photo-z for every row
of a finished shape catalogue on each of its five metacalibrated images.

Config ([APERTURE_PHOTOMETRY_RUNNER]):
    BAND_DIRS       comma-separated directories holding the tile's coadds
    BANDS           comma-separated bands to measure
    DUST_MAP_PATH   HEALPix map of E(B-V)
    BUNDLE_PATH     trained weights, from ``frostz_package.train``
    N_WORKERS       threads for the photo-z (default 1)

"""

from pathlib import Path

from shapepipe.modules.aperture_photometry_package import AperturePhotometry
from shapepipe.modules.module_decorator import module_runner


@module_runner(
    version="1.0",
    input_module="make_cat_runner",
    file_pattern="final_cat",
    file_ext=".hdf5",
    depends=["numpy", "scipy", "astropy", "h5py", "numba", "pyarrow"],
)
def aperture_photometry_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Define The Aperture Photometry Runner."""
    def names(key):
        value = config.getexpanded(module_config_sec, key)
        return [item.strip() for item in value.split(",") if item.strip()]

    stage = AperturePhotometry(
        input_file_list[0],
        file_number_string,
        names("BAND_DIRS"),
        config.getexpanded(module_config_sec, "DUST_MAP_PATH"),
        config.getexpanded(module_config_sec, "BUNDLE_PATH"),
        Path(run_dirs["output"]) / f"aperture_phot{file_number_string}.parquet",
        bands=names("BANDS"),
        n_workers=int(
            config.getexpanded(module_config_sec, "N_WORKERS")
            if config.has_option(module_config_sec, "N_WORKERS")
            else 1
        ),
        gaia_cat=(
            config.getexpanded(module_config_sec, "GAIA_STAR_CAT").strip() or None
            if config.has_option(module_config_sec, "GAIA_STAR_CAT")
            else None
        ),
        w_log=w_log,
    )
    out = stage.process()
    w_log.info(
        f"aperture photometry of {len(out['OBJECT_ID'])} rows; zeros of the "
        f"coadds [counts]: {stage.sky}"
    )
    return None, None
