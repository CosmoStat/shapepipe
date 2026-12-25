"""NGMIX RUNNER.

Module runner for ``ngmix``.

:Author: Axel Guinot

"""

import os

from astropy.io import fits
from sqlitedict import SqliteDict

from shapepipe.modules.module_decorator import module_runner
from shapepipe.modules.ngmix_package.exposures import (
    Exposures,
    GivenPsfs,
    PsfexModels,
    patch_range,
)
from shapepipe.modules.ngmix_package.ngmix import (
    DEFECT_FILL,
    DEFECT_WEIGHTING,
    METACAL_NOISE,
    METACAL_PSF,
    NGMIX_BACKEND,
    WEIGHT_SOURCE,
    WEIGHT_SOURCES,
    ExposureWCSLog,
    Ngmix,
    write_empty_tile_output,
)
from shapepipe.modules.psfex_interp_package.psfex_interp import load_tile_sed
from shapepipe.modules.tractor_package.tile import band_filenames
from shapepipe.pipeline.exp_utils import get_exp_output_dirs


def open_exposures(
    config, section, cat_path, f_wcs_path, exp_numbers, tile, bkg_sub,
    weight_source, w_log,
):
    """The exposures per-image detection searches, and the tile objects' colours.

    Reads, from the module's config section, where the per-exposure runners
    wrote each kind of image (``ME_IMAGE_EXP_DIR``, ``ME_IMAGE_EXP_RUNNERS``,
    ``ME_IMAGE_PATTERN``, as ``vignetmaker_runner``) and the PSFs. With
    ``PSF_MODEL`` ``psfex`` these are fitted models (``ME_DOT_PSF_PATTERN``,
    ``STAR_THRESH``, ``CHI2_THRESH``, ``FROSTZ_SED``, as
    ``psfex_interp_runner``); with ``fake``, the stamps of a simulation's dictionary (``PSF_DICT_PATH``, as
    ``fake_interp_runner``).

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
    sed = load_tile_sed(
        fits.getdata(cat_path, 2), tile,
        config.getexpanded(section, "FROSTZ_SED").strip(), w_log,
    )
    return exposures, sed


@module_runner(
    version="0.0.1",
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
    depends=["numpy", "ngmix", "galsim", "sqlitedict", "astropy"],
)
def ngmix_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Define The Ngmix Runner.

    @sc [decision:shape_measurement.blend_handling,decision:shape_measurement.centroid_source,decision:shape_measurement.defect_fill,decision:shape_measurement.metacal_scheme,decision:shape_measurement.metacal_engine,decision:shape_measurement.galaxy_pixel_weights,decision:shape_measurement.defect_weighting]

    @sc [label:operations] empty-tile-product
    A tile whose PSF or galaxy vignette store is entirely empty never
    reaches ``Ngmix``: an early guard in this runner writes the empty
    catalogue and logs the zero-fitted run itself, before either store is
    opened for its stamps. A tile that is only partly empty runs
    ``Ngmix.process`` as usual, which skips each empty object individually
    and writes the same empty-catalogue product if every object ends up
    skipped. Either way, campaign completeness checks see one catalogue per
    tile.
    """
    # Read config file entries

    # Photometric zero point
    zero_point = config.getfloat(module_config_sec, "MAG_ZP")

    # Background subtraction: disable for image sims, where there is no
    # background image to subtract. The background vignet occupies one input
    # slot, so the f_wcs headers -- and the optional background-rms vignet --
    # shift by one when it is absent.
    bkg_sub = config.getboolean(module_config_sec, "BKG_SUB", fallback=True)
    wcs_idx = 6 if bkg_sub else 5

    # PER_IMAGE_DETECTION (optional boolean): detect,
    # deblend, centre and mask on the five metacalibrated images of the sky
    # (ngmix_package.per_image_detection), on stamps cut from the exposures
    # (ngmix_package.exposures) instead of the vignette stores. The inputs are
    # then the tile catalogue, the WCS log and the exposure numbers.
    per_image_detection = config.getexpandedboolean(
        module_config_sec, "PER_IMAGE_DETECTION", fallback=False
    )
    w_log.info(f"PER_IMAGE_DETECTION = {per_image_detection}")
    if per_image_detection:
        wcs_idx = 1

    # Path to merged single-exposure single-HDU headers
    f_wcs_path = input_file_list[wcs_idx]

    # WEIGHT_SOURCE (optional, environment-expanded): per-pixel inverse-
    # variance weight source, one of WEIGHT_SOURCES ("bkg_rms" reads
    # BKG_RMS_VIGNET_PATH for 1/RMS^2; "exposure_weight" reads weight_vignet
    # directly with matching fixnoise sigma 1/sqrt(weight)). Absent or empty
    # takes WEIGHT_SOURCE ("bkg_rms").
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

    # Optional background-rms vignet -> ngmix inverse-variance weight map (#779);
    # all-or-nothing under weight_source="bkg_rms". Appended as the final
    # positional input after the wcs slice. Under "exposure_weight", ngmix
    # reads weight_vignet directly and does not open the background-RMS store.
    if per_image_detection:
        input_file_list, exp_numbers = input_file_list[:1], input_file_list[2]
    elif weight_source == "bkg_rms" and config.has_option(
        module_config_sec, "BKG_RMS_VIGNET_PATH"
    ):
        bkg_rms_vignet_path = config.getexpanded(
            module_config_sec,
            "BKG_RMS_VIGNET_PATH",
        ).format(file_number_string=file_number_string)
        if not os.path.exists(bkg_rms_vignet_path):
            raise FileNotFoundError(
                f"Background RMS vignet file not found: {bkg_rms_vignet_path}"
            )
        input_file_list = input_file_list[:wcs_idx] + [bkg_rms_vignet_path]
    else:
        input_file_list = input_file_list[:wcs_idx]

    # Batch save option
    if config.has_option(module_config_sec, "SAVE_BATCH"):
        save_batch = config.getint(
            module_config_sec,
            "SAVE_BATCH",
        )
    else:
        # No batch saving
        save_batch = -1

    # The part of the tile to process: with per-image detection the CHUNK-th of
    # N_CHUNKS equal runs of its patches, otherwise its catalogue's rows
    # ID_OBJ_MIN to ID_OBJ_MAX. ``getexpanded`` expands environment variables.
    if per_image_detection:
        id_obj_min, id_obj_max = patch_range(*(
            int(config.getexpanded(module_config_sec, key))
            for key in ("CHUNK", "N_CHUNKS")
        ))
    else:
        id_obj_min = int(config.getexpanded(module_config_sec, "ID_OBJ_MIN"))
        id_obj_max = int(config.getexpanded(module_config_sec, "ID_OBJ_MAX"))

    # Centroid source for the galaxy Jacobian origin: "wcs" (default -- the
    # coadd-centroid offset the stamp extractor propagates on the vignette)
    # or "hsm" (adaptive-moment centroid re-measured from the stamp; opt-in).
    # See make_ngmix_observation.
    if config.has_option(module_config_sec, "CENTROID_SOURCE"):
        centroid_source = config.get(module_config_sec, "CENTROID_SOURCE")
    else:
        centroid_source = "wcs"

    # Neighbour treatment, from the tile segmentation registered on each
    # exposure stamp: "noisefill" (default) zero-weights and noise-fills every
    # other object's footprint; "uberseg" zeroes the weight of every pixel
    # closer to a neighbour than to the central object and leaves its image
    # raw. Defect pixels (flagged,
    # zero-weight, invalid-RMS or off-tile) are zero-weighted and filled the
    # same way under both, and the epoch cuts are fixed; see
    # prepare_postage_stamps and prepare_ngmix_weights.
    if config.has_option(module_config_sec, "BLEND_HANDLING"):
        blend_handling = config.getexpanded(module_config_sec, "BLEND_HANDLING")
    else:
        blend_handling = "noisefill"

    # DEFECT_WEIGHTING (optional, environment-expanded): how interpolated
    # defects are weighted, one of DEFECT_WEIGHTINGS (see
    # defect_weighting_masks). Absent or empty takes DEFECT_WEIGHTING; the
    # workflow sets it from the run config's `defect_weighting`.
    defect_weighting = DEFECT_WEIGHTING
    if config.has_option(module_config_sec, "DEFECT_WEIGHTING"):
        defect_weighting = (
            config.getexpanded(module_config_sec, "DEFECT_WEIGHTING").strip()
            or DEFECT_WEIGHTING
        )
    w_log.info(f"DEFECT_WEIGHTING = {defect_weighting}")

    # DEFECT_FILL (optional, environment-expanded): what defect pixels hold
    # before metacal, one of DEFECT_FILLS (see interpolated_defects).
    # "interpolate" interpolates short bounded runs and noise-fills the rest;
    # "noise" noise-fills every defect. Absent or empty takes DEFECT_FILL; the
    # workflow sets it from the run config's `defect_fill`.
    defect_fill = DEFECT_FILL
    if config.has_option(module_config_sec, "DEFECT_FILL"):
        defect_fill = (
            config.getexpanded(module_config_sec, "DEFECT_FILL").strip()
            or DEFECT_FILL
        )
    w_log.info(f"DEFECT_FILL = {defect_fill}")

    # DILATE_NEIGHBOUR (optional): binary-dilation iterations enlarging the
    # uberseg neighbour mask, to absorb the few-pixel coadd-vs-epoch seg-overlay
    # offset. Ignored unless BLEND_HANDLING = uberseg. Default 1 (~one pixel).
    if config.has_option(module_config_sec, "DILATE_NEIGHBOUR"):
        dilate_neighbour = config.getint(module_config_sec, "DILATE_NEIGHBOUR")
    else:
        dilate_neighbour = 1

    # HSC_Z_DIR (optional, environment-expanded): directory of WISHES HSC z
    # coadds (WISHES.<tile>.z.fits). Set, the tile is fitted jointly in
    # CFIS r and HSC z wherever z covers an object, and its catalogue, empty
    # or not, carries the z columns; absent or empty, r only.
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

    # HSC_G_DIR (optional, environment-expanded): directory of WHIGS HSC g
    # coadds (calexp-CFIS_<x>_<y>.fits). Used where no HSC z coadd is available.
    hsc_g_path = None
    if config.has_option(module_config_sec, "HSC_G_DIR"):
        hsc_g_dir = config.getexpanded(module_config_sec, "HSC_G_DIR").strip()
        if hsc_g_dir:
            paths = [
                os.path.join(hsc_g_dir, name)
                for name in band_filenames(file_number_string, "g")
            ]
            hsc_g_path = next(filter(os.path.exists, paths), paths[0])
            w_log.info(f"HSC g coadd = {hsc_g_path}")

    hsc_g_only_without_z = config.getexpandedboolean(
        module_config_sec, "HSC_G_ONLY_WITHOUT_Z", fallback=False
    )

    exposures = sed = None
    if per_image_detection:
        exposures, sed = open_exposures(
            config, module_config_sec, input_file_list[0], f_wcs_path,
            exp_numbers, file_number_string, bkg_sub, weight_source, w_log,
        )
    else:
        # Check PSF vignets first: if all are empty dicts {}, the exposures for this
        # tile are absent from the PSF dictionary and no shape measurement is possible.
        # This check must come before reading image vignets to avoid a C-level malloc
        # crash that occurs when large numbers of numpy arrays are allocated then freed.
        psf_idx = 3 if bkg_sub else 2
        psf_vignet_path = input_file_list[psf_idx]
        # all() stops at the first populated entry: every ngmix chunk runs this
        # check, and reading every payload of a tile's store over NFS takes ~15 min.
        with SqliteDict(psf_vignet_path, flag="r") as db:
            psf_keys = list(db.keys())
            all_empty_psf = all(len(db[k]) == 0 for k in psf_keys)
        if psf_keys and all_empty_psf:
            w_log.warning(
                f"All {len(psf_keys)} PSF vignet entries are empty in "
                f"{psf_vignet_path} — no PSF coverage for this tile. Skipping ngmix."
            )
            write_empty_tile_output(
                run_dirs["output"], file_number_string, w_log, len(psf_keys),
                hsc_z=hsc_z_path is not None,
                hsc_g=hsc_g_path is not None,
            )
            return None, None

        # Check that image vignets are not all empty before initialising ngmix
        image_vignet_path = input_file_list[1]
        with SqliteDict(image_vignet_path, flag="r") as db:
            keys = list(db.keys())
            all_empty = all(db[k] == "empty" for k in keys)
        if keys and all_empty:
            w_log.warning(
                f"All {len(keys)} image vignets are 'empty' in {image_vignet_path} "
                "— no valid CCD coverage for this tile. Skipping ngmix."
            )
            write_empty_tile_output(
                run_dirs["output"], file_number_string, w_log, len(keys),
                hsc_z=hsc_z_path is not None,
                hsc_g=hsc_g_path is not None,
            )
            return None, None

    # Metacal reconvolution-kernel scheme (optional, environment-expanded).
    metacal_psf = METACAL_PSF
    if config.has_option(module_config_sec, "METACAL_PSF"):
        metacal_psf = (
            config.getexpanded(module_config_sec, "METACAL_PSF").strip()
            or METACAL_PSF
        )
    w_log.info(f"METACAL_PSF = {metacal_psf}")

    # Metacal noise-correction scheme (optional, environment-expanded):
    # "fixnoise" (default), "fusion", or "fusion_full".
    metacal_noise = METACAL_NOISE
    if config.has_option(module_config_sec, "METACAL_NOISE"):
        metacal_noise = (
            config.getexpanded(module_config_sec, "METACAL_NOISE").strip()
            or METACAL_NOISE
        )
    w_log.info(f"METACAL_NOISE = {metacal_noise}")

    # NGMIX_BACKEND (optional, environment-expanded): the engine computing
    # metacal and the fits, one of NGMIX_BACKENDS (stock, numba, jax). Absent
    # or empty takes NGMIX_BACKEND; the workflow sets it from the run
    # config's `ngmix_backend`.
    backend = NGMIX_BACKEND
    if config.has_option(module_config_sec, "NGMIX_BACKEND"):
        backend = (
            config.getexpanded(module_config_sec, "NGMIX_BACKEND").strip()
            or NGMIX_BACKEND
        )
    w_log.info(f"NGMIX_BACKEND = {backend}")

    # Initialise class instance
    ngmix_inst = Ngmix(
        input_file_list,
        run_dirs["output"],
        file_number_string,
        zero_point,
        f_wcs_path,
        w_log,
        save_batch=save_batch,
        id_obj_min=id_obj_min,
        id_obj_max=id_obj_max,
        bkg_sub=bkg_sub,
        centroid_source=centroid_source,
        blend_handling=blend_handling,
        dilate_neighbour=dilate_neighbour,
        metacal_psf=metacal_psf,
        metacal_noise=metacal_noise,
        defect_weighting=defect_weighting,
        defect_fill=defect_fill,
        weight_source=weight_source,
        backend=backend,
        hsc_z_path=hsc_z_path,
        hsc_g_path=hsc_g_path,
        hsc_g_only_without_z=hsc_g_only_without_z,
        exposures=exposures,
        sed=sed,
    )

    # Process ngmix shape measurement and metacalibration
    w_log.info("ngmix processing start")
    ngmix_inst.process()
    w_log.info("ngmix end")

    # No return objects
    return None, None
