"""FROSTZ RUNNER.

Module runner for ``frostz``: photometric redshifts and r-band spectral
moments from the Tractor photometry of a tile.

Config ([FROSTZ_RUNNER]):
    BUNDLE_PATH    trained weights, from ``frostz_package.bundle``
    N_WORKERS      threads for CPU execution (default 1)
    BACKEND        ``auto`` (default), ``gpu``, ``cpu``, ``jax``, ``numba``, or ``numpy``
    FLUX_MODE      ``shape_weighted`` (default), ``tractor``, or ``gaap``
    MIN_BANDS      minimum usable bands for colour fit (default 2)

"""

from pathlib import Path

from shapepipe.modules.frostz_package.frostz import FrostzPhotoz
from shapepipe.modules.module_decorator import module_runner


@module_runner(
    version="1.0",
    input_module="tractor_runner",
    file_pattern="tractor_phot",
    file_ext=".parquet",
    depends=["numpy", "pyarrow"],
)
def frostz_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Define The Frostz Runner."""
    bundle_path = config.getexpanded(module_config_sec, "BUNDLE_PATH")
    n_workers = int(
        config.getexpanded(module_config_sec, "N_WORKERS")
        if config.has_option(module_config_sec, "N_WORKERS")
        else 1
    )
    backend = (
        config.getexpanded(module_config_sec, "BACKEND")
        if config.has_option(module_config_sec, "BACKEND")
        else "auto"
    )
    flux_mode = (
        config.getexpanded(module_config_sec, "FLUX_MODE").strip()
        if config.has_option(module_config_sec, "FLUX_MODE")
        else "shape_weighted"
    ) or "shape_weighted"
    min_bands = int(
        config.getexpanded(module_config_sec, "MIN_BANDS").strip()
        if config.has_option(module_config_sec, "MIN_BANDS")
        else 2
    )
    output_path = (
        Path(run_dirs["output"]) / f"frostz_sed{file_number_string}.parquet"
    )
    res = FrostzPhotoz(
        input_file_list[0],
        bundle_path,
        output_path,
        n_workers=n_workers,
        backend=backend,
        flux_mode=flux_mode,
        min_bands=min_bands,
    ).process()
    w_log.info(
        f"frostz: {int(res['CHROM_VALID'].sum())} of {len(res['NBAND'])}"
        + " objects fitted"
    )
    return None, None
