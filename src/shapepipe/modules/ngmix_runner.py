"""NGMIX RUNNER.

Module runner for per-image metadetection and shape measurement with ``ngmix``.

:Author: Axel Guinot

"""

import os

from astropy.io import fits

from shapepipe.modules.module_decorator import module_runner
from shapepipe.modules.ngmix_package.exposures import (
    Exposures,
    GivenPsfs,
    PsfexModels,
    patch_range,
)
from shapepipe.modules.ngmix_package.ngmix import (
    NGMIX_BACKEND,
    WEIGHT_SOURCE,
    WEIGHT_SOURCES,
    ExposureWCSLog,
    Ngmix,
)
from shapepipe.modules.psfex_interp_package.psfex_interp import load_tile_sed
from shapepipe.modules.tractor_package.tile import band_filenames
from shapepipe.pipeline.exp_utils import get_exp_output_dirs


def open_exposures(
    config, section, cat_path, f_wcs_path, exp_numbers, tile, bkg_sub,
    weight_source, w_log,
):
    """Open the exposures per-image detection searches and load tile colours.

    Reads from ``section`` where the per-exposure runners wrote each image
    plane (``ME_IMAGE_EXP_DIR``, ``ME_IMAGE_EXP_RUNNERS``, ``ME_IMAGE_PATTERN``)
    and the PSFs: fitted models when ``PSF_MODEL`` is ``fitted``
    (``ME_DOT_PSF_PATTERN``, ``STAR_THRESH``, ``CHI2_THRESH``,
    ``GALAXIES_HELD_OUT``, ``FROSTZ_SED``), or the stamps of a simulation
    dictionary when ``PSF_MODEL`` is ``fake`` (``PSF_DICT_PATH``).

    Returns
    -------
    exposures : .exposures.Exposures
    sed : dict of numpy.ndarray or None
        :func:`.psfex_interp.load_tile_sed`.
    """
    base = config.getexpanded(section, "ME_IMAGE_EXP_DIR")
    kinds = config.getlist(section, "ME_IMAGE_PATTERN")
    runners = config.getlist(section, "ME_IMAGE_EXP_RUNNERS")
    unused = set() if bkg_sub else {"background"}
    if weight_source != "bkg_rms":
        unused.add("background_rms")
    image_dirs = {
        kind: get_exp_output_dirs(base, exp_numbers, runner, w_log)
        for kind, runner in zip(kinds, runners) if kind not in unused
    }
    given = config.getexpanded(section, "PSF_MODEL") == "fake"
    if given:
        psfs = GivenPsfs(config.getexpanded(section, "PSF_DICT_PATH"))
    else:
        psfs = PsfexModels(
            get_exp_output_dirs(base, exp_numbers, "psfex_runner", w_log),
            config.getexpanded(section, "ME_DOT_PSF_PATTERN"),
            dict(
                star_thresh=float(config.getexpanded(section, "STAR_THRESH")),
                chi2_thresh=config.getfloat(section, "CHI2_THRESH"),
                held_out=config.getexpandedboolean(section, "GALAXIES_HELD_OUT"),
            ),
            w_log,
        )
    exposures = Exposures(ExposureWCSLog(f_wcs_path), image_dirs, psfs, w_log)
    if given:
        return exposures, None
    dust_map = (
        config.getexpanded(section, "DUST_MAP_PATH").strip()
        if config.has_option(section, "DUST_MAP_PATH")
        else ""
    ) or None
    sed = load_tile_sed(
        fits.getdata(cat_path, 2),
        tile,
        config.getexpanded(section, "FROSTZ_SED").strip(),
        w_log,
        chromatic=config.getexpandedboolean(
            section, "CHROMATIC_PSF", fallback=False
        ),
        dust_map=dust_map,
    )
    return exposures, sed


@module_runner(
    version="0.0.1",
    input_module=[
        "tile_detection_runner",
        "merge_headers_runner",
        "find_exposures_runner",
    ],
    file_pattern=[
        "sexcat",
        "log_exp_headers",
        "exp_numbers",
    ],
    file_ext=[".fits", ".sqlite", ".txt"],
    depends=["numpy", "ngmix", "galsim", "astropy"],
)
def ngmix_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Run per-image metadetection and shape measurement on one tile chunk.

    @sc [decision:detection.per_image_detection,decision:shape_measurement.metacal_engine,decision:shape_measurement.galaxy_pixel_weights]
    @sc [label:operations] empty-tile-product
    A tile with no detections or no usable epochs still writes a five-HDU empty
    catalogue so campaign completeness checks see one catalogue per tile.
    """
    cat_path, f_wcs_path, exp_numbers = input_file_list[:3]
    zero_point = config.getfloat(module_config_sec, "MAG_ZP")
    bkg_sub = config.getboolean(module_config_sec, "BKG_SUB", fallback=True)

    weight_source = WEIGHT_SOURCE
    if config.has_option(module_config_sec, "WEIGHT_SOURCE"):
        weight_source = (
            config.getexpanded(module_config_sec, "WEIGHT_SOURCE").strip()
            or WEIGHT_SOURCE
        )
    if weight_source not in WEIGHT_SOURCES:
        raise ValueError(
            f"Unknown WEIGHT_SOURCE '{weight_source}'; expected one of"
            + f" {WEIGHT_SOURCES}"
        )
    w_log.info(f"WEIGHT_SOURCE = {weight_source}")

    id_obj_min, id_obj_max = patch_range(*(
        int(config.getexpanded(module_config_sec, key))
        for key in ("CHUNK", "N_CHUNKS")
    ))

    hsc_z_path = None
    if config.has_option(module_config_sec, "HSC_Z_DIR"):
        hsc_z_dir = config.getexpanded(module_config_sec, "HSC_Z_DIR").strip()
        if hsc_z_dir:
            paths = [
                os.path.join(hsc_z_dir, name)
                for name in band_filenames(file_number_string, "z")
            ]
            hsc_z_path = next(filter(os.path.exists, paths), paths[0])
            w_log.info(f"HSC z coadd = {hsc_z_path}")
    hsc_z_visits_dir = None
    if config.has_option(module_config_sec, "HSC_Z_VISITS_DIR"):
        hsc_z_visits_dir = config.getexpanded(
            module_config_sec, "HSC_Z_VISITS_DIR"
        ).strip() or None

    exposures, sed = open_exposures(
        config, module_config_sec, cat_path, f_wcs_path,
        exp_numbers, file_number_string, bkg_sub, weight_source, w_log,
    )

    backend = NGMIX_BACKEND
    if config.has_option(module_config_sec, "NGMIX_BACKEND"):
        backend = (
            config.getexpanded(module_config_sec, "NGMIX_BACKEND").strip()
            or NGMIX_BACKEND
        )
    w_log.info(f"NGMIX_BACKEND = {backend}")

    ngmix_inst = Ngmix(
        cat_path,
        run_dirs["output"],
        file_number_string,
        zero_point,
        w_log,
        exposures=exposures,
        sed=sed,
        id_obj_min=id_obj_min,
        id_obj_max=id_obj_max,
        weight_source=weight_source,
        backend=backend,
        hsc_z_path=hsc_z_path,
        hsc_z_visits_dir=hsc_z_visits_dir,
    )

    w_log.info("ngmix processing start")
    ngmix_inst.process()
    w_log.info("ngmix end")

    return None, None
