"""DETECTION RUNNER.

Module runner for ``detection``.

"""

import numba
import numpy as np
from astropy.io import fits

from shapepipe.modules.detection_package import detection
from shapepipe.modules.module_decorator import module_runner
from shapepipe.utilities import mask_query as mask_query_util


@module_runner(
    version="1.0",
    input_module="split_exp_runner",
    file_pattern=["image", "weight", "flag"],
    file_ext=[".fits", ".fits", ".fits"],
    depends=["numpy", "numba", "scipy", "astropy"],
)
def detection_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Define The Detection Runner."""
    def option(name, kind=str):
        return kind(config.getexpanded(module_config_sec, name))

    # The pipeline runs a CCD on each of its cores.
    numba.set_num_threads(1)
    image, header = fits.getdata(input_file_list[0], header=True)
    weight, flags = (fits.getdata(path) for path in input_file_list[1:])
    map_names = option("MAPS").replace(",", " ").split()
    gaia_star_cat = (
        option("GAIA_STAR_CAT")
        if config.has_option(module_config_sec, "GAIA_STAR_CAT")
        else ""
    )
    columns, _, level, noise, faint_xy = detection.detect_exposure(
        image,
        weight,
        header,
        detection.read_kernel(option("KERNEL_FILE")),
        nsigma=option("THRESHOLD", float),
        minarea=option("MIN_AREA", int),
        mesh=option("SKY_MESH", int),
        mesh_filter=option("SKY_FILTER", int),
        flags=flags,
        stamp=option("STAMP_SIZE", int),
        zero_point=float(header[option("ZP_KEY")]),
        faint_nsigma=3.0 if "BACKGROUND" in map_names else None,
    )
    mask_value = (
        option("MASK_PATHS").strip()
        if config.has_option(module_config_sec, "MASK_PATHS")
        else ""
    )
    if mask_value:
        unmasked = mask_value.lower() == "none"
        mask_paths = (
            [] if unmasked else mask_query_util.parse_map_paths(mask_value)
        )
        bits = (
            config.getint(module_config_sec, "MASK_BITS")
            if config.has_option(module_config_sec, "MASK_BITS")
            else None
        )
        flag_ext = mask_query_util.flag_positions(
            mask_paths,
            columns["XWIN_WORLD"],
            columns["YWIN_WORLD"],
            bits=bits,
            w_log=w_log,
        ).astype(np.int32)
        columns["MASK_EXT"] = flag_ext
        if mask_paths:
            w_log.info(
                f"MASK_EXT nonzero for {int(np.count_nonzero(flag_ext))} objects"
            )
    out = f"{run_dirs['output']}/{{}}{file_number_string}.fits".format
    detection.ldac(columns, header).writeto(out("sexcat"))
    sky = level
    compact_sky = None
    if "BACKGROUND" in map_names:
        sky, compact_sky = detection.exposure_sky_components(
            image,
            weight,
            flags,
            header,
            columns,
            faint_xy=faint_xy,
            gaia_star_cat=gaia_star_cat or None,
        )
    for name in map_names:
        if name == "BACKGROUND":
            detection.write_compact_sky(out("background"), header, *compact_sky)
        elif name == "BACKGROUND_RMS":
            fits.writeto(out("background_rms"), noise, header)
        else:
            raise ValueError(f"Unknown exposure map {name!r}")
    w_log.info(
        f"{len(columns['NUMBER'])} objects; sky {np.median(sky):.2f},"
        f" noise {np.median(noise):.3f}"
    )
    return None, None
