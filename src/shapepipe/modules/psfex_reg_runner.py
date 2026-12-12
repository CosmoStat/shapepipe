"""PSFEX REGULARIZATION RUNNER.

Serial per-exposure module runner for Gram-matrix Ridge / focal-plane
regularization of PSFEx degree-2 models.
"""

import math
import os

from shapepipe.modules.module_decorator import module_runner
from shapepipe.modules.psfex_reg_package.psfex_reg import regularize_exposure_psfs


@module_runner(
    version="1.0",
    input_module="psfex_runner",
    file_pattern=["star_split_ratio_80", "psfex_cat"],
    file_ext=[".psf", ".cat"],
    depends=["numpy", "astropy"],
    run_method="serial",
)
def psfex_reg_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Regularize an exposure's PSFEx degree-2 `.psf` models in place."""
    raw_lam = (
        config.getexpanded(module_config_sec, "LAMBDA_QUAD").strip()
        if config.has_option(module_config_sec, "LAMBDA_QUAD")
        else "0"
    )
    if raw_lam.lower() in ("inf", "infinity"):
        lambda_quad = math.inf
    else:
        lambda_quad = float(raw_lam)

    raw_lam_lin = (
        config.getexpanded(module_config_sec, "LAMBDA_LIN").strip()
        if config.has_option(module_config_sec, "LAMBDA_LIN")
        else "0"
    )
    lambda_lin = float(raw_lam_lin)

    prior_mode = (
        config.getexpanded(module_config_sec, "PRIOR_MODE").strip()
        if config.has_option(module_config_sec, "PRIOR_MODE")
        else "zero"
    )
    fp_degree = (
        int(config.getexpanded(module_config_sec, "FP_DEGREE").strip())
        if config.has_option(module_config_sec, "FP_DEGREE")
        else 1
    )
    static_template = (
        config.getexpanded(module_config_sec, "STATIC_TEMPLATE").strip()
        if config.has_option(module_config_sec, "STATIC_TEMPLATE")
        else ""
    ) or None
    star_thresh = (
        config.getint(module_config_sec, "STAR_THRESH")
        if config.has_option(module_config_sec, "STAR_THRESH")
        else 20
    )
    chi2_thresh = (
        config.getfloat(module_config_sec, "CHI2_THRESH")
        if config.has_option(module_config_sec, "CHI2_THRESH")
        else 10.0
    )

    psf_paths = list(input_file_list[0])
    cat_paths = list(input_file_list[1])
    summary_path = os.path.join(run_dirs["output"], "psfex_reg_summary.json")

    summary = regularize_exposure_psfs(
        psf_paths=psf_paths,
        cat_paths=cat_paths,
        lambda_quad=lambda_quad,
        lambda_lin=lambda_lin,
        prior_mode=prior_mode,
        fp_degree=fp_degree,
        static_template_path=static_template,
        star_thresh=star_thresh,
        chi2_thresh=chi2_thresh,
        output_summary_path=summary_path,
    )
    w_log.info(f"psfex_reg_runner summary: {summary}")
    return None, None
