"""MAKE CATALOGUE RUNNER.

Module runner for ``make_cat``.

:Authors: Axel Guinot, Martin Kilbinger

"""

import numpy as np

from shapepipe.modules.make_cat_package import make_cat
from shapepipe.modules.module_decorator import module_runner
from shapepipe.utilities import mask_query, threads


@module_runner(
    version="2.0",
    input_module=[
        "sextractor_runner",
        "psfex_interp_runner",
        "ngmix_runner",
    ],
    file_pattern=[
        "tile_sexcat",
        "galaxy_psf",
        "ngmix",
    ],
    file_ext=[".fits", ".sqlite", ".fits"],
    depends=["numpy", "h5py", "sqlitedict"],
)
def make_cat_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Define The Make Catalogue Runner.

    @sc [decision:catalogue_assembly.star_galaxy_classification]

    @sc [decision:masking.sky_mask_application]
    """
    tile_sexcat_path = input_file_list[0]
    galaxy_psf_path = input_file_list[1]
    shape_cat_paths = input_file_list[2:]

    # Fetch shape measurement type
    shape_type_list = config.getlist(
        module_config_sec,
        "SHAPE_MEASUREMENT_TYPE",
    )
    for shape_type in shape_type_list:
        if shape_type.lower() not in ("ngmix", "genshear"):
            raise ValueError("SHAPE_MEASUREMENT_TYPE entries must be in [ngmix, genshear]")
    if len(shape_cat_paths) < len(shape_type_list):
        raise ValueError(
            f"Expected {len(shape_type_list)} shape catalogue input(s) for "
            f"SHAPE_MEASUREMENT_TYPE={shape_type_list}, got {len(shape_cat_paths)}"
        )

    # Fetch PSF data option
    if config.has_option(module_config_sec, "SAVE_PSF_DATA"):
        save_psf = config.getboolean(module_config_sec, "SAVE_PSF_DATA")
    else:
        save_psf = False
    if config.has_option(module_config_sec, "N_EPOCH_SLOTS"):
        n_epoch_slots = config.getint(module_config_sec, "N_EPOCH_SLOTS")
    else:
        n_epoch_slots = None

    # The catalogue is assembled in memory, column by column, and written once.
    w_log.info("Save SExtractor data")
    final_cat = make_cat.read_sextractor_data(tile_sexcat_path)

    n_chunks = (
        int(config.getexpanded(module_config_sec, "N_CHUNKS"))
        if config.has_option(module_config_sec, "N_CHUNKS")
        else 1
    )
    shape_cats = {
        shape_type.lower(): make_cat.read_chunks(path, n_chunks)
        for shape_type, path in zip(shape_type_list, shape_cat_paths)
    }
    if "ngmix" in shape_cats:
        make_cat.expand_slots(final_cat, shape_cats["ngmix"])

    sc_inst = make_cat.SaveCatalogue(
        final_cat, len(final_cat["NUMBER"]), w_log
    )
    w_log.info("Save shape measurement data")
    for shape_type, shape_cat in shape_cats.items():
        w_log.info(f"Save {shape_type} data")
        err_msg = sc_inst.process(shape_type, shape_cat)
        # An incomplete catalogue is never written.
        if err_msg is not None:
            w_log.info(err_msg)
            return None, None

    if "NGMIX_SLOT" in final_cat:
        make_cat.drop_doubles(final_cat)

    # N_EPOCH (epochs with a validated PSF) always; the per-epoch PSF
    # columns only when SAVE_PSF_DATA is set.
    sc_inst.process(
        "psf",
        galaxy_psf_path,
        n_epoch_slots=n_epoch_slots,
        epoch_slots=save_psf,
    )

    # Optional per-band external healsparse mask lookup (UNIONS-WL/spherex#38):
    # add one MASK_<BAND> column per band, queried at each object's world
    # position. Absent config is a strict no-op.
    if config.has_option(module_config_sec, "MASK_EXT_PATHS"):
        band_paths = make_cat.parse_mask_ext_paths(
            config.getexpanded(module_config_sec, "MASK_EXT_PATHS")
        )
        w_log.info("Save external mask data")
        make_cat.save_mask_ext_data(final_cat, band_paths, w_log)

    if config.has_option(module_config_sec, "EXP_MAP_PATHS"):
        exp_map_paths = mask_query.parse_map_paths(
            config.getexpanded(module_config_sec, "EXP_MAP_PATHS")
        )
        if exp_map_paths:
            w_log.info("Save pointing count data")
            make_cat.save_npoint_data(final_cat, exp_map_paths, w_log)

    # Tractor's photometry and frostz's photo-z, where those stages ran.
    tables = {
        key: config.getexpanded(module_config_sec, key).strip()
        if config.has_option(module_config_sec, key)
        else ""
        for key in ("TRACTOR_PHOT", "FROSTZ_SED")
    }
    attrs = {}
    for path in filter(None, tables.values()):
        attrs |= make_cat.save_tile_table(
            final_cat, path, file_number_string, w_log
        )

    # PSF_COLOUR_OWN: whether each object's chromatic PSF correction used its
    # own colour (1), the table's B_LN and V_DCR, or a fallback (0). A per-image
    # detection farther than 1 arcsec from its nearest tile object is another
    # galaxy and uses the sample mean colour, so PSF_COLOUR_OWN is 0 there.
    if config.getexpandedboolean(module_config_sec, "CHROMATIC_PSF", fallback=False):
        if "CHROM_VALID" in final_cat:
            own = np.asarray(final_cat["CHROM_VALID"], dtype=bool)
            if "TILE_OBJECT_DIST" in final_cat:
                own = own & (np.asarray(final_cat["TILE_OBJECT_DIST"]) <= 1.0)
            final_cat["PSF_COLOUR_OWN"] = own.astype("int8")
        else:
            final_cat["PSF_COLOUR_OWN"] = np.zeros(
                len(final_cat["NUMBER"]), dtype="int8"
            )

    # Photometry and photo-z of every row on its own five images.
    if (
        config.has_option(module_config_sec, "APERTURE_BUNDLE")
        and (bundle := config.getexpanded(module_config_sec, "APERTURE_BUNDLE").strip())
    ):
        from shapepipe.modules.aperture_photometry_package import AperturePhotometry

        band_dirs, bands = (
            config.getexpanded(module_config_sec, key).split(",")
            for key in ("APERTURE_BAND_DIRS", "APERTURE_BANDS")
        )
        apertures = AperturePhotometry(
            file_number_string, band_dirs,
            config.getexpanded(module_config_sec, "APERTURE_DUST_MAP"),
            bundle, bands=bands, n_workers=threads.claimed(),
            gaia_cat=(
                config.getexpanded(module_config_sec, "GAIA_STAR_CAT").strip() or None
                if config.has_option(module_config_sec, "GAIA_STAR_CAT")
                else None
            ),
            w_log=w_log,
        )
        final_cat |= apertures.measure(final_cat)
        w_log.info(
            f"aperture photometry of {len(final_cat['NUMBER'])} rows; zeros of"
            f" the coadds [counts]: {apertures.sky}"
        )

    make_cat.write_final_cat(
        make_cat.get_output_name(run_dirs["output"], file_number_string),
        final_cat,
        attrs,
    )

    return None, None
