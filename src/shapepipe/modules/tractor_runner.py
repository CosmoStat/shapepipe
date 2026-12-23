"""TRACTOR RUNNER.

Module runner for ``tractor``: GPU/CPU batched multi-band forward-model
photometry on the shared 10,000 x 10,000 UNIONS TAN tile grid
(``u, g, r, i, z, z2``), writing ``tractor_phot-XXX-YYY.parquet``.

Config ([TRACTOR_RUNNER]):
    BAND_DIRS           comma-separated directories holding multi-band tile FITS
    BANDS               comma-separated bands to measure (default
                        ``u,g,r,i,z,z2``); each must have an image and a weight
    WEIGHTLESS_BANDS    comma-separated bands without weights, whose noise is
                        estimated from the sky (default none)
    DUST_MAP_PATH       optional HEALPix dust map FITS path for E(B-V)
    DUST_SCALE          multiplicative dust recalibration factor (default 1.0)
    BACKEND             ``auto`` (default), ``gpu``, ``cpu``, ``jax``, or ``numpy``
    N_ITER              Levenberg-Marquardt iterations (default 12)
    SKY                 fit constant stamp sky jointly during LM (default False)
    SKY_REFIT_SIGMA     optional |SKYSIG| threshold for a sky=True refit
    N_CELL              PSF spatial cell grid per axis (default 5)
    MIN_PSF_STARS       minimum stars per cell PSF (default 12)
    N_WORKERS           cores that JAX CPU worker processes share (default 1)
    FROSTZ_BUNDLE_PATH  optional frostz bundle .npz for fused Stage 3->4 output
    FROSTZ_OUTPUT_DIR   optional directory for fused frostz_sed Parquet
    FROSTZ_BACKEND      optional frostz backend override (default follows Tractor)

"""

from __future__ import annotations

import os
from pathlib import Path

from shapepipe.modules.module_decorator import module_runner
from shapepipe.modules.tractor_package.constants import BANDS
from shapepipe.modules.tractor_package.tile import tile_name_dash
from shapepipe.modules.tractor_package.tractor import TractorPhotometry


@module_runner(
    version="1.0",
    input_module="sextractor_runner",
    file_pattern="sexcat",
    file_ext=".fits",
    depends=["numpy", "scipy", "astropy", "pyarrow"],
)
def tractor_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Define The Tractor Runner."""

    def _opt(key, default):
        if config.has_option(module_config_sec, key):
            return config.getexpanded(module_config_sec, key)
        return default

    det_cat_path = input_file_list[0]
    band_dirs_raw = _opt("BAND_DIRS", "")
    band_dirs = [d.strip() for d in band_dirs_raw.split(",") if d.strip()]
    if not band_dirs:
        raise ValueError(
            "TRACTOR_RUNNER requires BAND_DIRS pointing to multi-band tiles"
        )

    bands_raw = _opt("BANDS", ",".join(BANDS))
    bands = [b.strip() for b in bands_raw.split(",") if b.strip()]
    weightless = [
        b.strip() for b in _opt("WEIGHTLESS_BANDS", "").split(",") if b.strip()
    ]
    dust_map = _opt("DUST_MAP_PATH", "") or None
    dust_scale = float(_opt("DUST_SCALE", "1.0"))
    backend = _opt("BACKEND", "auto")
    n_iter = int(_opt("N_ITER", "12"))
    sky = _opt("SKY", "False").strip().lower() in ("true", "1", "yes")
    sky_refit_raw = _opt("SKY_REFIT_SIGMA", "")
    sky_refit_sigma = float(sky_refit_raw) if sky_refit_raw else None
    ncell = int(_opt("N_CELL", "5"))
    min_psf_stars = int(_opt("MIN_PSF_STARS", "12"))
    n_workers = int(_opt("N_WORKERS", "1"))
    frostz_bundle = _opt("FROSTZ_BUNDLE_PATH", "") or None
    frostz_out_dir = _opt("FROSTZ_OUTPUT_DIR", "") or None
    frostz_backend = _opt("FROSTZ_BACKEND", "") or None
    frostz_flux_mode = _opt("FROSTZ_FLUX_MODE", "shape_weighted") or "shape_weighted"
    frostz_min_bands = int(_opt("FROSTZ_MIN_BANDS", "2") or "2")

    tile_dash = tile_name_dash(file_number_string)
    out_path = Path(run_dirs["output"]) / f"tractor_phot-{tile_dash}.parquet"
    frostz_out = (
        Path(frostz_out_dir or run_dirs["output"])
        / f"frostz_sed-{tile_dash}.parquet"
        if frostz_bundle
        else None
    )

    # Dispatch to persistent multi-op JAX GPU server when configured.
    jax_srv = os.environ.get("SP_JAX_SERVER", "").strip()
    if jax_srv and backend.lower().strip() in ("auto", "gpu", "jax"):
        from shapepipe.modules.jax_psf_package.gpu_server import (
            _choose_socket,
            submit_to_server,
        )

        sock = _choose_socket(jax_srv)
        payload = {
            "op": "tractor",
            "det_cat_path": str(det_cat_path),
            "tile_id": str(file_number_string),
            "band_dirs": [str(d) for d in band_dirs],
            "output_path": str(out_path),
            "bands": list(bands),
            "weightless_bands": weightless,
            "dust_map_path": str(dust_map) if dust_map else None,
            "dust_scale": dust_scale,
            "backend": backend,
            "n_iter": n_iter,
            "sky": sky,
            "sky_refit_sigma": sky_refit_sigma,
            "ncell": ncell,
            "min_psf_stars": min_psf_stars,
            "n_workers": n_workers,
            "frostz_bundle_path": str(frostz_bundle) if frostz_bundle else None,
            "frostz_output_path": str(frostz_out) if frostz_out else None,
            "frostz_backend": frostz_backend,
            "frostz_flux_mode": frostz_flux_mode,
            "frostz_min_bands": frostz_min_bands,
            "sp_run": os.environ.get("SP_RUN", "").strip() or None,
        }
        meta = submit_to_server(sock, payload)
    else:
        meta = TractorPhotometry(
            det_cat_path=det_cat_path,
            tile_id=file_number_string,
            band_dirs=band_dirs,
            output_path=out_path,
            bands=bands,
            weightless_bands=weightless,
            dust_map_path=dust_map,
            dust_scale=dust_scale,
            backend=backend,
            n_iter=n_iter,
            sky=sky,
            sky_refit_sigma=sky_refit_sigma,
            ncell=ncell,
            min_psf_stars=min_psf_stars,
            n_workers=n_workers,
            frostz_bundle_path=frostz_bundle,
            frostz_output_path=frostz_out,
            frostz_backend=frostz_backend,
            frostz_flux_mode=frostz_flux_mode,
            frostz_min_bands=frostz_min_bands,
            w_log=w_log,
        ).process()
    if not meta["n_psf_stars_sel"]:
        w_log.warning(
            f"tractor: tile {meta['tile']} has no PSF star, so none of its "
            f"{meta['n_cat']} objects has photometry"
        )
    return None, None
