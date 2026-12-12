"""PSFEX FOCAL-PLANE EMPIRICAL-BAYES RUNNER.

Opt-in whole-exposure post-processor for ``psfex_runner`` that shrinks each
CCD's linear and quadratic PSFEx polynomial atoms toward an exposure-wide
sky-oriented focal-plane polynomial prior.
"""

from collections.abc import Iterable
import os
from pathlib import Path

from shapepipe.modules.module_decorator import module_runner
from shapepipe.modules.psfex_fp_eb_package.psfex_fp_eb import (
    regularize_exposure_psfex,
)


def _flatten_paths(input_file_list):
    """Recursively flatten ShapePipe's nested serial input file list/arrays."""
    out = []
    for item in input_file_list:
        if isinstance(item, (str, bytes, os.PathLike)):
            out.append(str(item))
        elif isinstance(item, Iterable):
            out.extend(_flatten_paths(item))
        else:
            out.append(str(item))
    return out


def _parse_bool(val):
    """Parse standard INI boolean text after env expansion."""
    low = str(val).strip().lower()
    if low in {"1", "true", "yes", "on"}:
        return True
    if low in {"0", "false", "no", "off", ""}:
        return False
    raise ValueError(f"Invalid boolean value: {val!r}")


@module_runner(
    version="1.0",
    input_module=["psfex_runner"],
    file_pattern=["star_split_ratio_80"],
    file_ext=[".psf"],
    numbering_scheme="-0000000-0",
    depends=["numpy", "astropy"],
    run_method="serial",
)
def psfex_fp_eb_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Define the Focal-Plane Empirical-Bayes PSFEx Regularization Runner."""
    enabled = (
        _parse_bool(config.getexpanded(module_config_sec, "ENABLED"))
        if config.has_option(module_config_sec, "ENABLED")
        else False
    )
    if not enabled:
        w_log.info("psfex_fp_eb_runner disabled (ENABLED=False); no-op.")
        return None, None

    psf_paths = _flatten_paths(input_file_list)
    image_dir = Path(config.getexpanded(module_config_sec, "IMAGE_DIR"))
    image_pattern = (
        config.getexpanded(module_config_sec, "IMAGE_PATTERN")
        if config.has_option(module_config_sec, "IMAGE_PATTERN")
        else "image"
    )
    image_paths = sorted(image_dir.glob(f"{image_pattern}-*.fits"))

    fp_degree = (
        int(config.getexpanded(module_config_sec, "FP_DEGREE"))
        if config.has_option(module_config_sec, "FP_DEGREE")
        else 6
    )
    n_lin = (
        float(config.getexpanded(module_config_sec, "N_LIN"))
        if config.has_option(module_config_sec, "N_LIN")
        else 40.0
    )
    n_quad = (
        float(config.getexpanded(module_config_sec, "N_QUAD"))
        if config.has_option(module_config_sec, "N_QUAD")
        else 200.0
    )
    min_stars = (
        int(config.getexpanded(module_config_sec, "MIN_STARS"))
        if config.has_option(module_config_sec, "MIN_STARS")
        else 22
    )
    max_chi2 = (
        float(config.getexpanded(module_config_sec, "MAX_CHI2"))
        if config.has_option(module_config_sec, "MAX_CHI2")
        else 2.0
    )
    ridge = (
        float(config.getexpanded(module_config_sec, "RIDGE"))
        if config.has_option(module_config_sec, "RIDGE")
        else 1e-3
    )

    summary = regularize_exposure_psfex(
        psf_paths=psf_paths,
        image_paths=image_paths,
        fp_degree=fp_degree,
        n_lin=n_lin,
        n_quad=n_quad,
        min_stars=min_stars,
        max_chi2=max_chi2,
        ridge=ridge,
    )
    w_log.info(
        f"psfex_fp_eb_runner: deg={fp_degree}, n_lin={n_lin}, n_quad={n_quad}, "
        f"fit_ccds={summary['n_fit_ccds']}, updated={summary['n_updated']}/{summary['n_total']}, "
        f"med_w1={summary['median_w1']:.3f}, med_w2={summary['median_w2']:.3f}"
    )
    return None, None
