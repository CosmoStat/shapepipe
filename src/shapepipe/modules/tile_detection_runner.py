"""TILE DETECTION RUNNER.

Module runner for ``detection`` on a coadd.

"""

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from shapepipe.modules.detection_package import detection, psf_filter
from shapepipe.modules.detection_package.epochs import epochs
from shapepipe.modules.detection_package.native_detection import native_columns
from shapepipe.modules.module_decorator import module_runner
from shapepipe.pipeline.exp_utils import get_exp_output_dirs
from shapepipe.utilities import cfis


@module_runner(
    version="1.0",
    input_module=[
        "get_images_runner", "uncompress_fits_runner", "merge_headers_runner",
        "find_exposures_runner",
    ],
    file_pattern=["CFIS_image", "CFIS_weight", "log_exp_headers", "exp_numbers"],
    file_ext=[".fits", ".fits", ".sqlite", ".txt"],
    depends=["numpy", "numba", "scipy", "astropy", "galsim"],
)
def tile_detection_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Define The Tile Detection Runner.

    @sc [decision:detection.detection_source_mode]
    """
    def option(name, kind=str):
        return kind(config.getexpanded(module_config_sec, name).strip())

    image_path, weight_path, headers, exp_numbers = input_file_list
    image, header = fits.getdata(image_path, header=True)
    image = image.astype(np.float32)
    weight = fits.getdata(weight_path).astype(np.float32)
    if option("PSF_MODEL") == "psfex":
        with open(exp_numbers) as f:
            exposures = f.read().split()
        ccds = psf_filter.collect_ccds(
            headers,
            exposures,
            get_exp_output_dirs(option("PSF_EXP_DIR"), exp_numbers, "psfex_runner"),
            option("PSF_PATTERN"),
        )
        kernel, filtered, mean = psf_filter.tile_filters(
            image,
            weight,
            WCS(header),
            ccds,
            star_thresh=option("STAR_THRESH", int),
            chi2_thresh=option("CHI2_THRESH", float),
            default_colour=option("DEFAULT_COLOUR", float),
        )
        w_log.info(
            "Tile's mean PSF: g1 {:+.4f}, g2 {:+.4f}, sigma {:.3f} pixels".format(
                *psf_filter.moments(mean)
            )
        )
    else:
        kernel, filtered = detection.read_kernel(option("KERNEL_FILE")), None
    # The threshold is set in sigma of a pixel.
    pixels = 1 / np.sqrt(np.sum((kernel / kernel.sum()) ** 2))
    size = option("STAMP_SIZE", int)
    columns, labels, _, _ = detection.detect_image(
        image,
        weight,
        header,
        kernel,
        nsigma=option("THRESHOLD", float) * pixels,
        minarea=option("MIN_AREA", int),
        mesh=option("SKY_MESH", int),
        mesh_filter=option("SKY_FILTER", int),
        filtered=filtered,
        filtered_nsigma=option("PSF_FILTERED_THRESHOLD", float),
        stamp=size,
    )
    columns.update(native_columns(
        columns, labels, weight, image, float(header.get("SATURATE", np.inf)),
        cfis.get_tile_id(file_number_string), option("GAIA_STAR_CAT"), w_log,
    ))
    columns["SEG_VIGNET"] = detection.cut(
        labels, columns["X_IMAGE"], columns["Y_IMAGE"], size, 0
    )
    columns["N_EPOCH"], exposures = epochs(
        columns["NUMBER"], columns["XWIN_WORLD"], columns["YWIN_WORLD"], header,
        headers, option("CCD_SIZE").split(","), w_log,
    )
    out = f"{run_dirs['output']}/{{}}{file_number_string}.fits".format
    catalogue = detection.ldac(columns, header)
    catalogue.extend(exposures)
    catalogue.writeto(out("sexcat"))
    fits.writeto(out("segmentation"), labels, header)
    return None, None
