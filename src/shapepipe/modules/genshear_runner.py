"""GENSHEAR RUNNER.

ShapePipe module runner for optional un-dilated, zero-fixnoise multi-epoch
``genshear`` shape measurement with exact Stein shear, selection, and smooth
inverse-variance weight responses.
"""

import os

from shapepipe.modules.genshear_package.genshear_measure import (
    DEFAULT_CHUNK_SIZE,
    DEFAULT_IV_SNR_KNEE,
    DEFAULT_SIZE_CUTS,
    DEFAULT_SIZE_HI,
    DEFAULT_SNR_HI,
    DEFAULT_SNR_LO,
    GenshearShapePipe,
    GenshearShapePipeConfig,
    empty_genshear_result,
    open_vignet_store,
    tile_seed_offset,
    write_genshear_fits,
)
from shapepipe.modules.module_decorator import module_runner


def _parse_float_tuple(raw: str) -> tuple[float, ...]:
    vals = [float(tok.strip()) for tok in raw.replace(";", ",").split(",") if tok.strip()]
    return tuple(vals) if vals else DEFAULT_SIZE_CUTS


@module_runner(
    version="0.2.0",
    input_module=[
        "sextractor_runner",
        "psfex_interp_runner",
        "vignetmaker_runner",
        "merge_headers_runner",
    ],
    file_pattern=[
        "tile_sexcat",
        "image",
        "exp_background",
        "galaxy_psf",
        "weight",
        "flag",
        "log_exp_headers",
    ],
    file_ext=[".fits", ".sqlite", ".sqlite", ".sqlite", ".sqlite", ".sqlite", ".sqlite"],
    depends=["numpy", "scipy", "galsim", "astropy"],
)
def genshear_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Run un-dilated ``genshear`` on ShapePipe's multi-epoch vignet stores."""
    zero_point = config.getfloat(module_config_sec, "MAG_ZP", fallback=30.0)
    bkg_sub = config.getboolean(module_config_sec, "BKG_SUB", fallback=True)
    estimator = (
        config.getexpanded(module_config_sec, "ESTIMATOR").strip()
        if config.has_option(module_config_sec, "ESTIMATOR")
        else "moments"
    ) or "moments"
    gamma_scale = config.getfloat(module_config_sec, "GAMMA_SCALE", fallback=1.25)
    symmetrise = config.getboolean(module_config_sec, "SYMMETRISE", fallback=True)
    snr_lo = (
        float(config.getexpanded(module_config_sec, "SNR_LO"))
        if config.has_option(module_config_sec, "SNR_LO")
        and config.getexpanded(module_config_sec, "SNR_LO").strip()
        else DEFAULT_SNR_LO
    )
    snr_hi = config.getfloat(module_config_sec, "SNR_HI", fallback=DEFAULT_SNR_HI)
    size_hi = config.getfloat(module_config_sec, "SIZE_HI", fallback=DEFAULT_SIZE_HI)
    iv_snr_knee = (
        float(config.getexpanded(module_config_sec, "IV_SNR_KNEE"))
        if config.has_option(module_config_sec, "IV_SNR_KNEE")
        and config.getexpanded(module_config_sec, "IV_SNR_KNEE").strip()
        else DEFAULT_IV_SNR_KNEE
    )
    chunk_size = config.getint(module_config_sec, "CHUNK_SIZE", fallback=DEFAULT_CHUNK_SIZE)
    size_cuts = (
        _parse_float_tuple(config.getexpanded(module_config_sec, "SIZE_CUTS"))
        if config.has_option(module_config_sec, "SIZE_CUTS")
        else DEFAULT_SIZE_CUTS
    )
    mask_radius = (
        config.getfloat(module_config_sec, "MASK_RADIUS")
        if config.has_option(module_config_sec, "MASK_RADIUS")
        and config.getexpanded(module_config_sec, "MASK_RADIUS").strip()
        else None
    )
    id_obj_min = (
        int(config.getexpanded(module_config_sec, "ID_OBJ_MIN"))
        if config.has_option(module_config_sec, "ID_OBJ_MIN")
        else 1
    )
    id_obj_max = (
        int(config.getexpanded(module_config_sec, "ID_OBJ_MAX"))
        if config.has_option(module_config_sec, "ID_OBJ_MAX")
        else -1
    )
    seed_offset = (
        int(config.getexpanded(module_config_sec, "SEED_OFFSET"))
        if config.has_option(module_config_sec, "SEED_OFFSET")
        and config.getexpanded(module_config_sec, "SEED_OFFSET").strip()
        else tile_seed_offset(file_number_string)
    )
    centroid_source = (
        config.getexpanded(module_config_sec, "CENTROID_SOURCE").strip()
        if config.has_option(module_config_sec, "CENTROID_SOURCE")
        else "wcs"
    ) or "wcs"
    blend_handling = (
        config.getexpanded(module_config_sec, "BLEND_HANDLING").strip()
        if config.has_option(module_config_sec, "BLEND_HANDLING")
        else "uberseg_noisefill"
    ) or "uberseg_noisefill"
    dilate_neighbour = config.getint(module_config_sec, "DILATE_NEIGHBOUR", fallback=0)
    mask_off_tile = config.getboolean(module_config_sec, "MASK_OFF_TILE", fallback=False)
    margin = config.getint(module_config_sec, "MARGIN", fallback=12)
    pad = config.getint(module_config_sec, "PAD", fallback=12)

    tile_cat_path = input_file_list[0]
    image_vignet_path = input_file_list[1]
    if bkg_sub:
        bkg_vignet_path = input_file_list[2]
        psf_vignet_path = input_file_list[3]
        weight_vignet_path = input_file_list[4]
        flag_vignet_path = input_file_list[5]
        wcs_headers_path = input_file_list[6]
    else:
        bkg_vignet_path = None
        psf_vignet_path = input_file_list[2]
        weight_vignet_path = input_file_list[3]
        flag_vignet_path = input_file_list[4]
        wcs_headers_path = input_file_list[5]

    bkg_rms_vignet_path = None
    if config.has_option(module_config_sec, "BKG_RMS_VIGNET_PATH"):
        raw_rms = config.getexpanded(module_config_sec, "BKG_RMS_VIGNET_PATH").strip()
        if raw_rms:
            bkg_rms_vignet_path = raw_rms.format(file_number_string=file_number_string)
            if not os.path.exists(bkg_rms_vignet_path):
                raise FileNotFoundError(
                    f"Background RMS vignet file not found: {bkg_rms_vignet_path}"
                )

    external_centroid_path = None
    if config.has_option(module_config_sec, "EXTERNAL_CENTROID_PATH"):
        raw_ext = config.getexpanded(module_config_sec, "EXTERNAL_CENTROID_PATH").strip()
        if raw_ext:
            external_centroid_path = raw_ext.format(file_number_string=file_number_string)

    # Short-circuit empty PSF/image stores (matching ngmix_runner's empty-tile guard).
    with open_vignet_store(psf_vignet_path) as db:
        keys = list(db.keys())
        all_empty_psf = bool(keys) and all(db[k] == "empty" or len(db[k]) == 0 for k in keys)
    if all_empty_psf:
        w_log.warning(
            f"All {len(keys)} PSF vignet entries are empty in {psf_vignet_path} — writing empty genshear table."
        )
        write_genshear_fits(
            os.path.join(run_dirs["output"], f"genshear{file_number_string}.fits"),
            empty_genshear_result(size_cuts=size_cuts, iv_snr_knee=iv_snr_knee),
        )
        return None, None

    gs_cfg = GenshearShapePipeConfig(
        estimator=estimator,
        gamma_scale=gamma_scale,
        symmetrise=symmetrise,
        zero_point=zero_point,
        bkg_sub=bkg_sub,
        size_cuts=size_cuts,
        snr_lo=snr_lo,
        snr_hi=snr_hi,
        size_hi=size_hi,
        iv_snr_knee=iv_snr_knee,
        centroid_source=centroid_source,
        blend_handling=blend_handling,
        dilate_neighbour=dilate_neighbour,
        mask_off_tile=mask_off_tile,
        mask_radius=mask_radius,
        chunk_size=chunk_size,
        id_obj_min=id_obj_min,
        id_obj_max=id_obj_max,
        seed_offset=seed_offset,
        margin=margin,
        pad=pad,
    )
    runner = GenshearShapePipe(
        tile_cat_path=tile_cat_path,
        image_vignet_path=image_vignet_path,
        psf_vignet_path=psf_vignet_path,
        weight_vignet_path=weight_vignet_path,
        flag_vignet_path=flag_vignet_path,
        wcs_headers_path=wcs_headers_path,
        output_dir=run_dirs["output"],
        file_number_string=file_number_string,
        config=gs_cfg,
        bkg_vignet_path=bkg_vignet_path,
        bkg_rms_vignet_path=bkg_rms_vignet_path,
        external_centroid_path=external_centroid_path,
        w_log=w_log,
    )
    runner.process()
    return None, None
