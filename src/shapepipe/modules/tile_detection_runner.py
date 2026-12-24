"""TILE DETECTION RUNNER.

Module runner for ``detection`` on a coadd.

"""

import numpy as np
from astropy.io import fits

from shapepipe.modules.detection_package import detection
from shapepipe.modules.detection_package.epochs import epochs
from shapepipe.modules.detection_package.native_detection import native_columns
from shapepipe.modules.module_decorator import module_runner
from shapepipe.utilities import cfis


@module_runner(
    version="1.0",
    input_module=[
        "get_images_runner", "uncompress_fits_runner", "merge_headers_runner",
    ],
    file_pattern=["CFIS_image", "CFIS_weight", "log_exp_headers"],
    file_ext=[".fits", ".fits", ".sqlite"],
    depends=["numpy", "numba", "scipy", "astropy"],
)
def tile_detection_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Define The Tile Detection Runner."""
    def option(name, kind=str):
        return kind(config.getexpanded(module_config_sec, name).strip())

    image_path, weight_path, headers = input_file_list
    image, header = fits.getdata(image_path, header=True)
    weight = fits.getdata(weight_path)
    kernel = detection.read_kernel(option("KERNEL_FILE"))
    # The threshold is set in sigma of a pixel.
    pixels = 1 / np.sqrt(np.sum((kernel / kernel.sum()) ** 2))
    chooser = option("CHOOSER_IMAGE")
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
        chooser=fits.getdata(chooser) if chooser else None,
        chooser_nsigma=option("CHOOSER_THRESHOLD", float),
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
