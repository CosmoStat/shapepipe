"""TILE PHOTOMETRY RUNNER.

One unified tile stage from coadd pixels to detection catalogue, prepared
Subaru z and g planes (``$SP_RUN/prepared/``), multi-band Tractor photometry, and
fused ``frostz`` photo-z.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from shapepipe.modules.detection_package import detection, psf_filter
from shapepipe.modules.detection_package.coadd_r import (
    SKY_FILTER_DEFAULT,
    SKY_MESH_DEFAULT,
    coadd_r_tile,
)
from shapepipe.modules.detection_package.epochs import epochs
from shapepipe.modules.detection_package.native_detection import native_columns
from shapepipe.modules.module_decorator import module_runner
from shapepipe.modules.ngmix_package.batches import HSC_BANDS
from shapepipe.modules.tractor_package import TractorPhotometry
from shapepipe.modules.tractor_package.tile import SATURATED, pixel_xy, tile_name_dash
from shapepipe.modules.tractor_package.tractor import (
    catalogue_from_dict,
    prepare_hsc,
)
from shapepipe.pipeline.exp_utils import get_exp_output_dirs
from shapepipe.utilities import cfis, threads


@module_runner(
    version="1.0",
    input_module=["merge_headers_runner", "find_exposures_runner"],
    file_pattern=["log_exp_headers", "exp_numbers"],
    file_ext=[".sqlite", ".txt"],
    depends=["numpy", "numba", "scipy", "astropy", "galsim", "pyarrow"],
)
def tile_photometry_runner(
    input_file_list, run_dirs, file_number_string, config, module_config_sec, w_log,
):
    """Run r coadd detection, Subaru z and g preparation, Tractor photometry, and frostz.

    @sc [decision:detection.detection_source_mode]
    """
    def option(key, kind=str):
        return kind(config.getexpanded(module_config_sec, key).strip())

    def _opt(key, default=""):
        return option(key) if config.has_option(module_config_sec, key) else default

    bands = [b.strip() for b in _opt("BANDS").split(",") if b.strip()]
    band_dirs = [d.strip() for d in _opt("BAND_DIRS").split(",") if d.strip()]
    if bands and not band_dirs:
        raise ValueError("TILE_PHOTOMETRY_RUNNER requires BAND_DIRS when BANDS is set")

    prepared_dir = Path(option("PREPARED_DIR"))
    prepared_dir.mkdir(parents=True, exist_ok=True)
    if len(input_file_list) == 4:
        image_path, weight_path, headers, exp_numbers = input_file_list
        image, header = fits.getdata(image_path, header=True)
        image = image.astype(np.float32)
        header["SATURATE"] = SATURATED["r"]  # the coadd's own card is too high
        weight = fits.getdata(weight_path).astype(np.float32)
    else:
        headers, exp_numbers = input_file_list
        exp_dir = _opt("EXP_DIR") or option("PSF_EXP_DIR")
        image, weight, header = coadd_r_tile(
            file_number_string,
            headers,
            exp_numbers,
            exp_dir,
            mask_runner=_opt("EXP_MASK_RUNNER", "split_exp_runner"),
            sky_mesh=int(
                _opt("COADD_SKY_MESH", str(SKY_MESH_DEFAULT)) or SKY_MESH_DEFAULT
            ),
            sky_filter=int(
                _opt("COADD_SKY_FILTER", str(SKY_FILTER_DEFAULT)) or SKY_FILTER_DEFAULT
            ),
            out_dir=prepared_dir,
            w_log=w_log,
        )

    kernel = detection.read_kernel(option("KERNEL_FILE"))
    ccds = None
    if option("PSF_MODEL") == "fitted":
        with open(exp_numbers) as f:
            exposures = f.read().split()
        ccds = psf_filter.collect_ccds(
            headers, exposures,
            get_exp_output_dirs(option("PSF_EXP_DIR"), exp_numbers, "psfex_runner"),
            option("PSF_PATTERN"),
        )
        filtered, mean = psf_filter.tile_filtered(
            image, weight, WCS(header), ccds,
            star_thresh=option("STAR_THRESH", int),
            chi2_thresh=option("CHI2_THRESH", float),
        )
        w_log.info(
            "Tile's mean PSF: g1 {:+.4f}, g2 {:+.4f}, sigma {:.3f} pixels".format(
                *psf_filter.moments(mean)
            )
        )
    else:
        filtered = None

    pixels = 1 / np.sqrt(np.sum((kernel / kernel.sum()) ** 2))
    columns, labels, _, _ = detection.detect_image(
        image, weight, header, kernel,
        nsigma=option("THRESHOLD", float) * pixels,
        minarea=option("MIN_AREA", int),
        mesh=option("SKY_MESH", int),
        mesh_filter=option("SKY_FILTER", int),
        filtered=filtered,
        filtered_nsigma=option("PSF_FILTERED_THRESHOLD", float),
    )
    columns.update(native_columns(
        columns, labels, weight, image, float(header.get("SATURATE", np.inf)),
        cfis.get_tile_id(file_number_string), option("GAIA_STAR_CAT"), w_log,
    ))
    del labels, filtered
    columns["N_EPOCH"], exp_hdus = epochs(
        columns["NUMBER"], columns["XWIN_WORLD"], columns["YWIN_WORLD"],
        header, headers, option("CCD_SIZE").split(","), w_log,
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

    weightless = [b.strip() for b in _opt("WEIGHTLESS_BANDS").split(",") if b.strip()]
    tile_dash = tile_name_dash(file_number_string)
    want_r_psf = bool(bands and ccds is not None and "r" in bands and len(cat["XWIN_WORLD"]))
    hsc_tasks = [(band, folder) for band in HSC_BANDS if (folder := _opt(f"HSC_{band.upper()}_DIR"))]
    visit_psfs = _opt("HSC_VISIT_PSF_DIR") or None

    def _compute_r_psf():
        ccd_size = [int(v) for v in option("CCD_SIZE").split(",")]
        x_pix, y_pix = pixel_xy(header, cat["XWIN_WORLD"], cat["YWIN_WORLD"])
        return psf_filter.coadd_r_psfs(
            WCS(header, naxis=2),
            image.shape,
            None if "r" in weightless else weight,
            ccds,
            x_pix,
            y_pix,
            ccd_size=ccd_size,
        )

    r_psf = None
    if want_r_psf and hsc_tasks and threads.claimed() > 1:
        # Overlap exposure-summed r-PSF construction with sequential HSC prep
        # (kept sequential on the main thread so HDF5 Gaia queries never race).
        with ThreadPoolExecutor(max_workers=1) as pool:
            r_psf_fut = pool.submit(_compute_r_psf)
            for band, folder in hsc_tasks:
                prepare_hsc(
                    cat, file_number_string, band, folder, prepared_dir,
                    headers_path=headers, gaia_cat=_opt("GAIA_STAR_CAT"),
                    visit_psfs=visit_psfs,
                )
            r_psf = r_psf_fut.result()
    else:
        for band, folder in hsc_tasks:
            prepare_hsc(
                cat, file_number_string, band, folder, prepared_dir,
                headers_path=headers, gaia_cat=_opt("GAIA_STAR_CAT"),
                visit_psfs=visit_psfs,
            )
        if want_r_psf:
            r_psf = _compute_r_psf()

    if not bands:
        return None, None

    if r_psf is not None:
        w_log.info(
            "r coadd PSF: %d CCDs, %d groups (%dx%d), wing scale %.5f, weight resid %.3f",
            r_psf["n_used_ccds"],
            r_psf["n_groups"],
            r_psf["n_cell"],
            r_psf["n_cell"],
            float(np.median(r_psf["wing_scale"][r_psf["index"]])),
            float(r_psf["solve_info"]["rel_resid"]),
        )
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
            if frostz_bundle else None
        ),
        "frostz_backend": _opt("FROSTZ_BACKEND") or None,
        "frostz_flux_mode": _opt("FROSTZ_FLUX_MODE", "shape_weighted") or "shape_weighted",
        "frostz_min_bands": int(_opt("FROSTZ_MIN_BANDS", "2") or "2"),
        "sp_run": os.environ.get("SP_RUN", "").strip() or None,
        "prepared_dir": str(prepared_dir),
        "unfitted_map": _opt("UNFITTED_MAP") or None,
        "gaia_cat": _opt("GAIA_STAR_CAT") or None,
        "gaia_zp_cat": os.environ.get("SP_GAIA_BINARY_CAT", "").strip() or None,
    }

    preloaded = {"r": (image, None if "r" in weightless else weight, header)}
    meta = TractorPhotometry(
        **tr_kwargs, cat=cat, preloaded=preloaded, r_psf=r_psf, w_log=w_log
    ).process()

    if not meta["n_psf_stars_sel"]:
        w_log.warning(
            f"tractor: tile {meta['tile']} has no PSF star, so none of its "
            f"{meta['n_cat']} objects has photometry"
        )
    return None, None
