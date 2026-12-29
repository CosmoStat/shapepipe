"""WEIGHTMASK RUNNER.

Module runner for ``weightmask``.

"""

from shapepipe.modules.module_decorator import module_runner
from shapepipe.modules.weightmask_package.weightmask import WeightMaskProcessor


@module_runner(
    version="1.0",
    input_module="split_exp_runner",
    file_pattern=["image", "weight", "flag"],
    file_ext=[".fits", ".fits", ".fits"],
    depends=["numpy", "astropy", "weightmask"],
    run_method="parallel",
)
def weightmask_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Define The WeightMask Runner.

    @sc [decision:masking.pixel_mask_source]
    Builds per-CCD weight maps and defect flag masks from split single-exposure
    CCDs using ``astroai/weightmask``.

    """
    image_path = input_file_list[0]
    weight_path = input_file_list[1] if len(input_file_list) > 1 else None
    flag_path = input_file_list[2] if len(input_file_list) > 2 else None

    if config.has_option(module_config_sec, "OUTPUT_SUFFIX"):
        output_suffix = config.getlist(module_config_sec, "OUTPUT_SUFFIX")
    else:
        output_suffix = ["weight", "flag"]

    config_path = (
        config.getexpanded(module_config_sec, "WEIGHTMASK_CONFIG").strip()
        if config.has_option(module_config_sec, "WEIGHTMASK_CONFIG")
        else ""
    )

    if config.has_option(module_config_sec, "STREAK_MASKING"):
        streak_raw = config.getexpanded(
            module_config_sec, "STREAK_MASKING"
        ).strip()
        streak_masking = (
            config.getexpandedboolean(module_config_sec, "STREAK_MASKING")
            if streak_raw
            else None
        )
    else:
        streak_masking = None

    preserve_survey_mask = (
        config.getexpandedboolean(module_config_sec, "PRESERVE_SURVEY_MASK")
        if config.has_option(module_config_sec, "PRESERVE_SURVEY_MASK")
        else True
    )

    flat_dir = (
        config.getexpanded(module_config_sec, "FLAT_DIR").strip()
        if config.has_option(module_config_sec, "FLAT_DIR")
        else ""
    )

    survey_mef_dir = (
        config.getexpanded(module_config_sec, "SURVEY_MEF_DIR").strip()
        if config.has_option(module_config_sec, "SURVEY_MEF_DIR")
        else ""
    )

    processor = WeightMaskProcessor(
        image_path=image_path,
        output_dir=run_dirs["output"],
        file_number_string=file_number_string,
        weight_path=weight_path,
        flag_path=flag_path,
        survey_mef_dir=survey_mef_dir or None,
        config_path=config_path or None,
        streak_masking=streak_masking,
        preserve_survey_mask=preserve_survey_mask,
        flat_dir=flat_dir or None,
        output_suffix=output_suffix,
        w_log=w_log,
    )
    processor.process()

    return None, None
