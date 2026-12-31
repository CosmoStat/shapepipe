"""FILTER MADE FROM THE COADD'S PSF.

Thin ShapePipe adapter over :mod:`sourcier.psf_filter`, supplying ShapePipe's
SQLite exposure-header reader (:func:`collect_ccds`), PSFEx evaluator
(:func:`evaluate_psfex`), and power-law wing extension (:func:`with_wing`).
"""

import os

from astropy.io import fits
from sourcier import psf_filter as _pf
from sourcier.psf_filter import (
    _ccd_bounds,
    _cell_spans,
    _extract_padded_cell,
    _hat,
    _to_tile_grid_flux,
    jacobians_batch,
    moments,
    psf_filtered,
    solve_coadd_exposure_weights,
    to_tile_grid,
)

from shapepipe.modules.ngmix_package.exposures import WING_SIZE, with_wing
from shapepipe.modules.psfex_interp_package.psfex_interp import evaluate_psfex


def collect_ccds(headers_path, exp_ids, psf_dirs, pattern):
    """Collect exposure CCD metadata and PSFEx paths for one tile."""
    from shapepipe.pipeline.sqlite_store import ImmutableSqliteDict

    store = ImmutableSqliteDict(headers_path)
    out = []
    try:
        for exp_id, psf_dir in zip(exp_ids, psf_dirs):
            # data lists the indexed name (2362093p); headers and .psf files
            # carry the base ID, as get_exp_output_dirs strips it.
            exp = exp_id[:-1] if exp_id[-1].isalpha() else exp_id
            hdrs = store[exp] if exp in store else store[exp_id]
            for ccd, h in enumerate(hdrs):
                if not isinstance(h, dict):
                    continue
                path = os.path.join(psf_dir, f"{pattern}-{exp}-{ccd}.psf")
                if not os.path.exists(path):
                    continue
                hd = fits.Header.fromstring(h["header"])
                out.append(
                    dict(
                        exp=exp,
                        ccd=ccd,
                        wcs=h["WCS"],
                        psf_path=path,
                        shape=(int(hd["NAXIS2"]), int(hd["NAXIS1"])),
                        fscale=float(hd.get("FSCALE", 1.0)),
                    )
                )
    finally:
        store.close()
    return out


def coadd_psf_grid(
    tile_wcs,
    tile_shape,
    ccds,
    n_grid=16,
    size=25,
    star_thresh=22,
    chi2_thresh=2.0,
    reserve_verdict=True,
    eval_psf=None,
):
    """Coadd PSF on an ``n_grid x n_grid`` lattice using ``evaluate_psfex``."""
    if eval_psf is None:
        eval_psf = evaluate_psfex
    return _pf.coadd_psf_grid(
        tile_wcs,
        tile_shape,
        ccds,
        n_grid=n_grid,
        size=size,
        star_thresh=star_thresh,
        chi2_thresh=chi2_thresh,
        reserve_verdict=reserve_verdict,
        eval_psf=eval_psf,
    )


def tile_filtered(image, weight, wcs, ccds, eval_psf=None, **gates):
    """A tile's PSF-filtered image and mean PSF.

    @sc [decision:detection.detection_kernel]
    """
    if eval_psf is None:
        eval_psf = evaluate_psfex
    return _pf.tile_filtered(
        image, weight, wcs, ccds, eval_psf=eval_psf, **gates
    )


def _default_wing_fn(stamps):
    return with_wing(stamps, None, WING_SIZE)


def coadd_r_psfs(
    tile_wcs,
    tile_shape,
    tile_weight,
    ccds,
    x_pix,
    y_pix,
    *,
    ccd_size=None,
    size=41,
    n_cell=10,
    max_groups=480,
    wing=True,
    eval_psf=None,
    wing_fn=None,
):
    """Build grouped r-band coadd PSFs using ``evaluate_psfex`` and wings."""
    if eval_psf is None:
        eval_psf = evaluate_psfex
    if wing and wing_fn is None:
        wing_fn = _default_wing_fn
    return _pf.coadd_r_psfs(
        tile_wcs,
        tile_shape,
        tile_weight,
        ccds,
        x_pix,
        y_pix,
        ccd_size=ccd_size,
        size=size,
        n_cell=n_cell,
        max_groups=max_groups,
        wing=wing,
        eval_psf=eval_psf,
        wing_fn=wing_fn,
    )


__all__ = [
    "_ccd_bounds",
    "_cell_spans",
    "_extract_padded_cell",
    "_hat",
    "_to_tile_grid_flux",
    "coadd_psf_grid",
    "coadd_r_psfs",
    "collect_ccds",
    "jacobians_batch",
    "moments",
    "psf_filtered",
    "solve_coadd_exposure_weights",
    "tile_filtered",
    "to_tile_grid",
]
