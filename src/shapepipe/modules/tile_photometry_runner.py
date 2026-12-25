"""TILE PHOTOMETRY RUNNER.

One unified tile stage from coadd pixels to detection catalogue, prepared
Subaru z planes (``$SP_RUN/prepared/``), multi-band Tractor photometry, and
fused ``frostz`` photo-z.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from shapepipe.modules.detection_package import detection, psf_filter
from shapepipe.modules.detection_package.epochs import epochs
from shapepipe.modules.detection_package.native_detection import native_columns
from shapepipe.modules.module_decorator import module_runner
from shapepipe.modules.tractor_package import TractorPhotometry
from shapepipe.modules.tractor_package.tile import tile_name_dash
from shapepipe.modules.tractor_package.tractor import (
    catalogue_from_dict,
    prepare_hsc_z,
)
from shapepipe.pipeline.exp_utils import get_exp_output_dirs
from shapepipe.utilities import cfis


@module_runner(
    version="1.0",
    input_module=[
        "get_images_runner",
        "uncompress_fits_runner",
        "merge_headers_runner",
        "find_exposures_runner",
    ],
    file_pattern=[
        "CFIS_image",
        "CFIS_weight",
        "log_exp_headers",
        "exp_numbers",
    ],
    file_ext=[".fits", ".fits", ".sqlite", ".txt"],
    depends=["numpy", "numba", "scipy", "astropy", "galsim", "pyarrow"],
)
def tile_photometry_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Run r coadd detection, Subaru z preparation, Tractor photometry, and frostz.

    @sc [decision:detection.detection_source_mode]
    """

    def _opt(key, default="", kind=str):
        if config.has_option(module_config_sec, key):
            val = config.getexpanded(module_config_sec, key).strip()
            return kind(val) if kind is not str else val
        return default

    bands = [b.strip() for b in _opt("BANDS").split(",") if b.strip()]
    band_dirs = [d.strip() for d in _opt("BAND_DIRS").split(",") if d.strip()]
    if bands and not band_dirs:
        raise ValueError(
            "TILE_PHOTOMETRY_RUNNER requires BAND_DIRS when BANDS is set"
        )

    image_path, weight_path, headers, exp_numbers = input_file_list
    image, header = fits.getdata(image_path, header=True)
    image = image.astype(np.float32)
    weight = fits.getdata(weight_path).astype(np.float32)

    if _opt("PSF_MODEL") == "psfex":
        with open(exp_numbers) as f:
            exposures = f.read().split()
        ccds = psf_filter.collect_ccds(
            headers,
            exposures,
            get_exp_output_dirs(
                _opt("PSF_EXP_DIR"), exp_numbers, "psfex_runner"
            ),
            _opt("PSF_PATTERN"),
        )
        kernel, filtered, mean = psf_filter.tile_filters(
            image,
            weight,
            WCS(header),
            ccds,
            star_thresh=_opt("STAR_THRESH", 10, int),
            chi2_thresh=_opt("CHI2_THRESH", 2.0, float),
        )
        w_log.info(
            "Tile's mean PSF: g1 {:+.4f}, g2 {:+.4f}, sigma {:.3f} pixels".format(
                *psf_filter.moments(mean)
            )
        )
    else:
        kernel, filtered = detection.read_kernel(_opt("KERNEL_FILE")), None

    pixels = 1 / np.sqrt(np.sum((kernel / kernel.sum()) ** 2))
    columns, labels, _, _ = detection.detect_image(
        image,
        weight,
        header,
        kernel,
        nsigma=_opt("THRESHOLD", 1.0, float) * pixels,
        minarea=_opt("MIN_AREA", 3, int),
        mesh=_opt("SKY_MESH", 512, int),
        mesh_filter=_opt("SKY_FILTER", 9, int),
        filtered=filtered,
        filtered_nsigma=_opt("PSF_FILTERED_THRESHOLD", 4.0, float),
    )
    columns.update(
        native_columns(
            columns,
            labels,
            weight,
            image,
            float(header.get("SATURATE", np.inf)),
            cfis.get_tile_id(file_number_string),
            _opt("GAIA_STAR_CAT"),
            w_log,
        )
    )
    del labels, filtered
    columns["N_EPOCH"], exp_hdus = epochs(
        columns["NUMBER"],
        columns["XWIN_WORLD"],
        columns["YWIN_WORLD"],
        header,
        headers,
        _opt("CCD_SIZE", "33,2080,1,4612").split(","),
        w_log,
    )
    catalogue = detection.ldac(columns, header)
    catalogue.extend(exp_hdus)
    out_dir = Path(run_dirs["output"])
    det_cat_path = out_dir / f"sexcat{file_number_string}.fits"
    catalogue.writeto(det_cat_path)

    ldac_data = catalogue["LDAC_OBJECTS"].data
    cat = catalogue_from_dict(
        {name: np.asarray(ldac_data[name]) for name in ldac_data.dtype.names},
        file_number_string,
    )
    del catalogue, columns, exp_hdus, ldac_data

    hsc_z_dir = _opt("HSC_Z_DIR") or None
    prepared_dir = _opt("PREPARED_DIR") or None
    if not bands:
        if hsc_z_dir and prepared_dir:
            prepare_hsc_z(cat, file_number_string, hsc_z_dir, prepared_dir)
        return None, None

    weightless = [
        b.strip() for b in _opt("WEIGHTLESS_BANDS").split(",") if b.strip()
    ]
    tile_dash = tile_name_dash(file_number_string)
    frostz_bundle = _opt("FROSTZ_BUNDLE_PATH") or None
    sky_refit_raw = _opt("SKY_REFIT_SIGMA")
    tr_kwargs = {
        "det_cat_path": str(det_cat_path),
        "tile_id": str(file_number_string),
        "band_dirs": band_dirs,
        "output_path": str(out_dir / f"tractor_phot-{tile_dash}.parquet"),
        "bands": bands,
        "weightless_bands": weightless,
        "dust_map_path": _opt("DUST_MAP_PATH") or None,
        "dust_scale": float(_opt("DUST_SCALE", "1.0") or "1.0"),
        "backend": _opt("BACKEND", "auto") or "auto",
        "sky": _opt("SKY", "False").lower() in ("true", "1", "yes"),
        "sky_refit_sigma": float(sky_refit_raw) if sky_refit_raw else None,
        "n_workers": int(_opt("N_WORKERS", "1") or "1"),
        "frostz_bundle_path": frostz_bundle,
        "frostz_output_path": (
            str(Path(_opt("FROSTZ_OUTPUT_DIR") or out_dir) / f"frostz_sed-{tile_dash}.parquet")
            if frostz_bundle
            else None
        ),
        "frostz_backend": _opt("FROSTZ_BACKEND") or None,
        "frostz_flux_mode": _opt("FROSTZ_FLUX_MODE", "shape_weighted") or "shape_weighted",
        "frostz_min_bands": int(_opt("FROSTZ_MIN_BANDS", "2") or "2"),
        "sp_run": os.environ.get("SP_RUN", "").strip() or None,
        "hsc_z_dir": hsc_z_dir,
        "prepared_dir": prepared_dir,
    }

    jax_srv = os.environ.get("SP_JAX_SERVER", "").strip()
    if jax_srv and tr_kwargs["backend"].lower().strip() in ("auto", "gpu", "jax"):
        from shapepipe.modules.jax_psf_package.gpu_server import (
            _choose_socket,
            submit_to_server,
        )

        if hsc_z_dir and prepared_dir:
            prepare_hsc_z(cat, file_number_string, hsc_z_dir, prepared_dir)
        meta = submit_to_server(
            _choose_socket(jax_srv), {"op": "tractor", **tr_kwargs}
        )
    else:
        preloaded = {"r": (image, None if "r" in weightless else weight, header)}
        meta = TractorPhotometry(
            **tr_kwargs, cat=cat, preloaded=preloaded, w_log=w_log
        ).process()

    if not meta["n_psf_stars_sel"]:
        w_log.warning(
            f"tractor: tile {meta['tile']} has no PSF star, so none of its "
            f"{meta['n_cat']} objects has photometry"
        )
    return None, None
