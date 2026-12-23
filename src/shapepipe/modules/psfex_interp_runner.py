"""PSFEX_INTERP RUNNER.

Module runner for ``psfex_interp``.

:Author: Axel Guinot, Martin Kilbinger

"""

from shapepipe.modules.module_decorator import module_runner
from shapepipe.modules.psfex_interp_package import psfex_interp

from shapepipe.pipeline.exp_utils import get_exp_output_dirs


@module_runner(
    version="1.1",
    input_module=["psfex_runner", "setools_runner"],
    file_pattern=["star_selection", "galaxy_selection"],
    file_ext=[".psf", ".fits"],
    depends=["numpy", "astropy", "galsim", "sqlitedict"],
)
def psfex_interp_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Define The PSFEx Interpolation Runner."""
    # Fetch interpolation run mode
    mode = config.get(module_config_sec, "MODE")
    # Fetch parameter values
    pos_params = config.getlist(module_config_sec, "POSITION_PARAMS")
    get_shapes = config.getboolean(module_config_sec, "GET_SHAPES")
    star_thresh = int(config.getexpanded(module_config_sec, "STAR_THRESH").strip())
    chi2_thresh = config.getint(module_config_sec, "CHI2_THRESH")
    stamp_phase = config.getexpandedboolean(
        module_config_sec, "STAMP_PHASE", fallback=True
    )
    galaxies_held_out = config.getexpandedboolean(
        module_config_sec, "GALAXIES_HELD_OUT", fallback=False
    )
    # Colour at which a colour-dependent PSF model is evaluated for objects
    # without their own (galaxies); needed only for such a model
    default_colour = (
        config.getfloat(module_config_sec, "DEFAULT_COLOUR")
        if config.has_option(module_config_sec, "DEFAULT_COLOUR")
        else None
    )
    bpz_dir = (
        config.getexpanded(module_config_sec, "BPZ_DIR").strip()
        if config.has_option(module_config_sec, "BPZ_DIR")
        else ""
    ) or None
    bpz_table = (
        config.getexpanded(module_config_sec, "BPZ_TABLE").strip()
        if config.has_option(module_config_sec, "BPZ_TABLE")
        else ""
    ) or None
    frostz_sed = (
        config.getexpanded(module_config_sec, "FROSTZ_SED").strip()
        if config.has_option(module_config_sec, "FROSTZ_SED")
        else ""
    ) or None
    gaia_cat = (
        config.getexpanded(module_config_sec, "GAIA_COLOUR_CAT").strip()
        if config.has_option(module_config_sec, "GAIA_COLOUR_CAT")
        else ""
    ) or None
    own_star_cat = (
        config.getexpanded(module_config_sec, "OWN_STAR_COLOUR_CAT").strip()
        if config.has_option(module_config_sec, "OWN_STAR_COLOUR_CAT")
        else ""
    ) or None

    # Run in CLASSIC mode
    if mode == "CLASSIC":

        # Set input paths
        psfcat_path, galcat_path = input_file_list

        # Create instance of PSFExInterpolator
        pi_inst = psfex_interp.PSFExInterpolator(
            psfcat_path,
            galcat_path,
            run_dirs["output"],
            file_number_string,
            w_log,
            pos_params,
            get_shapes,
            star_thresh,
            chi2_thresh,
            stamp_phase,
            default_colour,
            galaxies_held_out=galaxies_held_out,
        )

        # Process inputs
        pi_inst.process()

    # Run in MULTI-EPOCH mode
    elif mode == "MULTI-EPOCH":

        # Fetch multi-epoch parameters. The psfex_runner output dirs are
        # located through the per-exposure work tree.
        exp_base_dir = config.getexpanded(
            module_config_sec, "ME_DOT_PSF_EXP_DIR"
        )
        if len(input_file_list) < 3:
            raise ValueError(
                "ME_DOT_PSF_EXP_DIR requires the exposure-numbers file"
                + " as a third input; add 'exp_numbers' to FILE_PATTERN"
                + f" and FILE_EXT in the [{module_config_sec}] config"
                + " section."
            )
        exp_numbers_file = input_file_list[2]
        dot_psf_dirs = get_exp_output_dirs(
            exp_base_dir, exp_numbers_file, "psfex_runner", w_log
        )

        dot_psf_pattern = config.getexpanded(
            module_config_sec,
            "ME_DOT_PSF_PATTERN",
        )
        # Set input paths. The WCS log is a positional input (via
        # FILE_PATTERN) in MULTI-EPOCH mode, not a decorator default.
        galcat_path = input_file_list[0]
        if len(input_file_list) < 2:
            raise ValueError(
                "MULTI-EPOCH mode requires the WCS log file as a second"
                + " input; add 'log_exp_headers' to FILE_PATTERN and"
                + f" FILE_EXT in the [{module_config_sec}] config section."
            )
        f_wcs_path = input_file_list[1]

        # Create instance of PSFExInterpolator
        psfex_interp_inst = psfex_interp.PSFExInterpolator(
            None,
            galcat_path,
            run_dirs["output"],
            file_number_string,
            w_log,
            pos_params,
            get_shapes,
            star_thresh,
            chi2_thresh,
            stamp_phase,
            default_colour,
            bpz_dir=bpz_dir,
            bpz_table=bpz_table,
            frostz_sed=frostz_sed,
            galaxies_held_out=galaxies_held_out,
        )

        # Process inputs multi-epoch
        psfex_interp_inst.process_me(dot_psf_dirs, dot_psf_pattern, f_wcs_path)

    # Run in VALIDATION mode
    elif mode == "VALIDATION":

        # Set input paths (psfex_cat is optional in standalone zero-PSFEx modes)
        psfcat_path, galcat_path = input_file_list[0], input_file_list[1]
        psfex_cat_path = input_file_list[2] if len(input_file_list) >= 3 else None

        # Reserve-star gate thresholds; without them the reserve stars are
        # measured but the model is not judged
        reserve_gate = (
            {
                "max_dg": config.getfloat(module_config_sec, "RESERVE_MAX_DG"),
                "max_dT": config.getfloat(module_config_sec, "RESERVE_MAX_DT"),
                **(
                    {
                        "ref_n": float(
                            config.getexpanded(module_config_sec, "RESERVE_REF_N")
                        )
                    }
                    if config.has_option(module_config_sec, "RESERVE_REF_N")
                    else {}
                ),
            }
            if config.has_option(module_config_sec, "RESERVE_MAX_DG")
            else None
        )

        # Create instance of PSFExInterpolator
        psfex_interp_inst = psfex_interp.PSFExInterpolator(
            psfcat_path,
            galcat_path,
            run_dirs["output"],
            file_number_string,
            w_log,
            pos_params,
            get_shapes,
            star_thresh,
            chi2_thresh,
            stamp_phase,
            default_colour,
            reserve_gate,
            bpz_dir=bpz_dir,
            bpz_table=bpz_table,
            gaia_cat=gaia_cat,
            own_star_cat=own_star_cat,
            galaxies_held_out=galaxies_held_out,
        )

        # Process inputs validation
        psfex_interp_inst.process_validation(psfex_cat_path)

    else:
        # Raise error for invalid run mode
        raise ValueError("MODE has to be in : [CLASSIC, MULTI-EPOCH, VALIDATION]")

    # No return objects
    return None, None
