"""NGMIX.

This module contains a class for ngmix shape measurement.

:Authors: Lucie Baumont, Axel Guinot

"""

import functools
import os
import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import compress, repeat
from threading import Lock
from typing import NamedTuple

import galsim
import ngmix
import ngmix.fitting.results
import numpy as np
from astropy.io import fits
from cs_util import size as cs_size
from modopt.math.stats import sigma_mad
from ngmix.gexceptions import GMixRangeError
from ngmix.gmix import gmix_nb as _gmix_nb
from ngmix.observation import Observation, ObsList
from scipy.ndimage import binary_dilation, distance_transform_edt
from scipy.sparse import coo_array
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from shapepipe.modules.ngmix_package.defect_interpolation import (
    fourfold,
    interpolable_defects,
    interpolate_defects,
)
from shapepipe.modules.ngmix_package.exposures import (
    DOUBLE,
    N_PATCHES,
    PATCH_SIZE,
    PatchGrid,
    offset_sky,
    sky_offset,
)
from shapepipe.modules.ngmix_package.per_image_detection import (
    INTERPOLATED,
    MISSING,
    place,
)
from shapepipe.pipeline import file_io
from shapepipe.pipeline.sqlite_store import ImmutableSqliteDict


def _fill_fdiff_checked(gmix, pixels, fdiff, start):
    """ngmix ``fill_fdiff`` that never raises from inside numba.

    A numba function that raises leaks one reference to every array it was
    called with. ngmix's LM residual (``FitModel.calc_fdiff``) calls
    ``fill_fdiff`` with the convolved mixture's norms unset, so a trial step
    with a degenerate Gaussian raises ``GMixRangeError`` inside numba and
    leaks that epoch's whole pixel array and the residual vector: 1-3 MB per
    object on real tiles, 10-18 GB per stock chunk. This checks the
    condition ``gauss2d_set_norm`` raises on, in Python, then sets the norms
    with ngmix's own kernel; ``calc_fdiff`` catches the error exactly as
    before (residual filled with LOWVAL), so fits are unchanged.
    """
    if gmix["norm_set"][0] == 0:
        low = _GMIX_LOW_DETVAL
        if (gmix["det"] < low).any() or (gmix["irr"] + gmix["icc"] <= low).any():
            raise GMixRangeError("det or T too low")
        _gmix_nb.gmix_set_norms(gmix)
    _gmix_nb.fill_fdiff(gmix, pixels, fdiff, start)


_GMIX_LOW_DETVAL = _gmix_nb.GMIX_LOW_DETVAL
ngmix.fitting.results.fill_fdiff = _fill_fdiff_checked

# Neighbour treatments selectable with the BLEND_HANDLING option.
BLEND_HANDLINGS = ("noisefill", "uberseg", "uberseg_noisefill")

# How interpolated defects enter the image and the weight map, selectable
# with the DEFECT_WEIGHTING option (see :func:`defect_weighting_masks`), and
# the value an absent or empty option takes.
DEFECT_WEIGHTINGS = ("des_y6", "fourfold_zero", "hole", "full")
# @sc [decision:shape_measurement.defect_weighting]
DEFECT_WEIGHTING = "fourfold_zero"

# What defect pixels hold before metacal, selectable with the DEFECT_FILL
# option (see :func:`interpolated_defects`), and the value an absent or empty
# option takes: "interpolate" interpolates short bounded runs and noise-fills
# the rest, "noise" noise-fills every defect.
DEFECT_FILLS = ("interpolate", "noise")
# @sc [decision:shape_measurement.defect_fill]
DEFECT_FILL = "interpolate"

# Cosmic-ray bit of the exposure flags weightmask writes
# (weightmask.contract.QualityBit.COSMIC_RAY).
COSMIC_RAY = 4

# @sc [decision:shape_measurement.defect_fill] cosmic-ray-run
# Longest row or column run of a cosmic ray's pixels, its unflagged edge
# included, that is interpolated: a compact patch has kept pixels all around
# it, unlike a bleed of the same width.
MAX_COSMIC_RAY_RUN = 7

# Where ngmix reads per-pixel inverse-variance weights from, selectable with
# the WEIGHT_SOURCE option (see :func:`prepare_ngmix_weights`):
#   "bkg_rms"         — 1 / bkg_rms**2 from BKG_RMS_VIGNET_PATH (or scalar
#                       1 / sigma_mad**2 when bkg_rms is None);
#   "exposure_weight" — the exposure weight stamp directly (already
#                       flux-rescaled as weight / Fscale**2 by
#                       :func:`rescale_epoch_fluxes`), with matching
#                       fixnoise sigma 1 / sqrt(weight).
WEIGHT_SOURCES = ("bkg_rms", "exposure_weight")
# @sc [decision:shape_measurement.galaxy_pixel_weights]
WEIGHT_SOURCE = "bkg_rms"

# The epoch cuts (see :func:`prepare_postage_stamps`) reject stamps with
# more than 10% defects or a defect on the object's own ISO footprint (D0).
# Both interpolated and noise-filled defects count; neighbours do not.
# The fraction cut matches DES Y3/Y6 and guards against real-data effects
# the simulations do not model.
# @sc [decision:shape_measurement.epoch_masked_fraction_cut]
EPOCH_MASKED_FRACTION_CUT = 0.10

# @sc [decision:shape_measurement.metacal_scheme]
METACAL_TYPES = ('noshear', '1p', '1m', '2p', '2m')

# Metacalibration noise-correction scheme, selectable with METACAL_NOISE:
# "fixnoise" uses ngmix's rotated-noise addition (2x noise variance);
# "fusion" uses Erin Sheldon's minimal-power FusionFilter (esheldon/metacal);
# "fusion_full" runs the fusion machinery with full rotated noise (diagnostic).
METACAL_NOISES = ("fixnoise", "fusion", "fusion_full")
# @sc [decision:shape_measurement.metacal_scheme]
METACAL_NOISE = "fixnoise"

# Metacalibration reconvolution PSF target, selectable with METACAL_PSF.
METACAL_PSFS = (
    "fitgauss",
    "azgauss",
    "gauss",
    "dilate",
    "symmetrize4",
    "symmetrize8",
)
# @sc [decision:shape_measurement.metacal_scheme]
METACAL_PSF = "fitgauss"

# Engine computing metacal and the Gaussian fits, selectable with
# NGMIX_BACKEND: "stock" runs ngmix and esheldon/metacal (the reference);
# "numba" (alias "cpu") runs the compiled engine in numba_metacal (fitgauss
# only), one object at a time; "jax" (alias "gpu") runs batches of objects on a
# GPU (jax_backend); "auto" selects "jax" when a GPU or SP_NGMIX_SERVER is
# available and "numba" otherwise. numba and jax compute the same numbers.
NGMIX_BACKENDS = ("stock", "numba", "jax", "auto", "gpu", "cpu")
# @sc [decision:shape_measurement.metacal_engine]
NGMIX_BACKEND = "stock"


def resolve_ngmix_backend(backend):
    """Resolve ``NGMIX_BACKEND`` (including ``auto``/``gpu``/``cpu``) to ``stock``, ``numba``, or ``jax``."""
    norm = str(backend or NGMIX_BACKEND).strip().lower()
    if norm not in NGMIX_BACKENDS:
        raise ValueError(
            f"Unknown NGMIX_BACKEND '{backend}'; expected one of {NGMIX_BACKENDS}"
        )
    if norm == "gpu":
        return "jax"
    if norm == "cpu":
        return "numba"
    if norm == "auto":
        if os.environ.get("SP_NGMIX_SERVER", "").strip():
            return "jax"
        if os.environ.get("CUDA_VISIBLE_DEVICES", "").strip() not in ("", "-1") or os.path.exists("/dev/nvidia0"):
            try:
                import jax
                if jax.devices("gpu"):
                    return "jax"
            except Exception:
                pass
        return "numba"
    return norm
# Objects sharing a position_seed box get their own streams (box_ranks).
SEED_BOX_RANK = True

# Columns per-image detection adds to every HDU (see per_image_detection):
# whether the image detected something in the row's slot, how, its existence
# significance, footprint area, and the sky position of the fitted centre.
# Each with its value where the image detected nothing, and the final
# catalogue's type.
PER_IMAGE_COLUMNS = {
    'detected': (0, 'int8'),
    'det_status': (-1, 'int8'),
    'det_nu': (np.nan, 'float32'),
    'det_area': (-1, 'int32'),
    'ra': (np.nan, 'float64'),
    'dec': (np.nan, 'float64'),
}

# The centre [deg] of the stamp a row's five images are fitted on.
STAMP_COLUMNS = ('ra_stamp', 'dec_stamp')

# Per-image detection: side [pixels] of the stamps its rows are fitted on, how
# far [pixels] a patch's centre may lie off a CCD that still sees the patch's
# cell, and the patches searched together.
STAMP_SIZE = 51
PATCH_MARGIN = 78
PATCH_BATCH = 48

# Noise budget for the PSF observation's flat weight map (psf_wt =
# 1/PSF_NOISE**2). Mirrors the esheldon/aguinot pattern (sigma ~ 1e-5/1e-6);
# 1e-5 is the value Axel Guinot's #749 reproduction used. The fit is driven
# by the *relative* weighting of the likelihood vs the prior, so the exact
# value is non-critical once it is finite (validated on the digital twin: the
# recovered PSF shape/size are flat across 1e-4..1e-6). See
# make_ngmix_observation.
# @sc [decision:shape_measurement.psf_likelihood_noise]
from shapepipe.modules.ngmix_package.batches import PRIOR_PARS, PSF_NOISE


class MetacalResult(NamedTuple):
    """Return of :func:`do_ngmix_metacal`: the metacal fit plus both PSFs.

    A NamedTuple so the two PSF families are named, not positional — guarding
    against a reconv/orig transposition at call sites. Still a plain tuple, so
    ``resdict, psf_res, psf_orig_res = do_ngmix_metacal(...)`` keeps working.

    Attributes
    ----------
    resdict : dict
        MetacalBootstrapper result dict (one entry per metacal type).
    reconv : dict
        Averaged metacal *reconvolution*-kernel PSF (round, enlarged):
        :func:`average_multiepoch_psf`.
    orig : dict
        Averaged *original* image-PSF (psfex/mccd, its true shape and size):
        :func:`average_original_psf`.
    """

    resdict: dict
    reconv: dict
    orig: dict


def get_type_flags(fit):
    """Get Type Flags.

    Fit flags of one metacal type, reading absence of evidence of success
    as failure.

    @sc [decision:catalogue_assembly.failure_sentinels,label:convention] mcal-flags-zero-means-measured
    A flag of 0 means the fit ran, reported success and returned a finite
    shear; no default or fallback may produce 0. FLAGS_<SHEAR>, MCAL_FLAGS
    (OR) and MCAL_TYPES_FAIL (count) all derive from this function, and
    sp_validation selects galaxies on MCAL_FLAGS == 0 and
    MCAL_TYPES_FAIL == 0 as "measured". Every failure carries one of
    ngmix's own bits (``ngmix.flags``); ShapePipe adds none:

    - the fitter reported failure: its own ``flags``, unchanged;
    - the fitter reported success (``flags == 0``) without a finite shear
      ``g``, or the result has no ``flags``, or the type is absent:
      ``LM_FUNC_NOTFINITE`` (2**12). The shear the catalogue holds for
      such a type is NaN or a sentinel, never a finite measurement.

    An object ngmix never fit (no usable epoch, or its fit raised) has no
    metacal result at all; make_cat evaluates it as ``{}`` for every type,
    so it carries ``LM_FUNC_NOTFINITE`` in every flag column and fails all
    five types. ``NGMIX_N_EPOCH == 0`` tells it apart from a fitted object
    whose LM fit set the same bit.

    Parameters
    ----------
    fit : dict
        One metacal type's fit result; ``{}`` when the type is absent.

    Returns
    -------
    int
        The fit's own ``flags``, or ``ngmix.flags.LM_FUNC_NOTFINITE`` when
        the result is absent, lacks ``flags``, or claims success
        (``flags == 0``) without a finite shear ``g``.
    """
    notfinite = ngmix.flags.LM_FUNC_NOTFINITE
    flags = int(fit.get('flags', notfinite))
    g = np.asarray(fit.get('g', (np.nan, np.nan)), dtype=float)
    if flags == 0 and not np.all(np.isfinite(g)):
        return notfinite
    return flags


def get_mcal_flags(res):
    """Get Metacal Flags.

    Object-level metacal flags: the bitwise OR of :func:`get_type_flags`
    over :data:`METACAL_TYPES` (the NGMIX_MCAL_FLAGS column).

    Parameters
    ----------
    res : dict
        MetacalBootstrapper result dict with one entry per metacal type.

    Returns
    -------
    int
        OR of all per-type flags; 0 only if every type was measured.
    """
    return int(np.bitwise_or.reduce(
        [get_type_flags(res.get(name, {})) for name in METACAL_TYPES]
    ))


def get_mcal_types_fail(res):
    """Get Metacal Types Fail.

    Number of metacal types (0-5) with nonzero :func:`get_type_flags` (the
    NGMIX_MCAL_TYPES_FAIL column).

    Parameters
    ----------
    res : dict
        MetacalBootstrapper result dict with one entry per metacal type.

    Returns
    -------
    int
        Count of failed metacal types.
    """
    return sum(
        get_type_flags(res.get(name, {})) != 0 for name in METACAL_TYPES
    )


def log_run_health(w_log, count, n_fitted, n_flagged):
    """Log Run Health.

    Log an error when a run's metacal fits failed wholesale: either no
    object fitted at all, or every fitted object carries nonzero
    ``mcal_flags``.

    @sc [label:operations] run-health-logs-not-raises
    Wholesale metacal failure is logged at error level, never raised: one
    empty edge tile or broken input must not abort a multi-tile campaign
    job, and the error line is the signal to catch in review.

    Parameters
    ----------
    w_log : logging.Logger
        Logging instance
    count : int
        Number of objects considered for fitting
    n_fitted : int
        Number of objects that were fitted (present in the results list)
    n_flagged : int
        Number of fitted objects whose ``mcal_flags`` ended up nonzero

    """
    if count > 0 and n_fitted == 0:
        w_log.error(
            f'ngmix: all {count} objects failed the metacal fit'
            ' (0 fitted); writing an empty catalogue. Expected only for a'
            ' tile with no usable epochs; otherwise check the vignettes,'
            ' PSFs and ngmix installation.'
        )
    if n_fitted > 0 and n_flagged == n_fitted:
        w_log.error(
            f'ngmix: 100% of {n_fitted} fitted objects carry nonzero'
            ' mcal_flags -- the metacal fit failed wholesale; outputs'
            ' are unusable.'
        )


# Columns the HSC z band adds (Ngmix hsc_z_path): per metacal type, whether
# the fit was joint with z, the S/N of the r epochs alone (s2n is that of both
# bands) and the z flux; and the z band's original and reconvolution PSF shape
# and size.
HSC_Z_COLUMNS = [
    'hsc_z',
    's2n_r',
    'flux_z',
    'flux_err_z',
    'g1_psf_orig_z',
    'g2_psf_orig_z',
    'T_psf_orig_z',
    'g1_psf_reconv_z',
    'g2_psf_reconv_z',
    'T_psf_reconv_z',
]


def empty_metacal_output(hsc_z=False, per_image=False):
    """Empty Metacal Output.

    The five-HDU-shaped output dict :meth:`Ngmix.compile_results` returns
    for zero fitted objects: one empty list per column, per metacal type.
    Factored out so a tile with no measurable objects gets the identical
    catalogue shape whether it is discovered by :meth:`Ngmix.process`
    (partly-empty tile, one skipped object at a time) or by one of
    ``ngmix_runner``'s all-empty-store guards (wholesale-empty tile, before
    any object is read).

    Returns
    -------
    dict
        ``{metacal_type: {column: []}}``, matching an empty
        :meth:`Ngmix.compile_results` call.

    Raises
    ------
    ValueError
        If the hardcoded HDU name list drifts out of sync with
        :data:`METACAL_TYPES`.
    """
    # Output HDU order. Same set as METACAL_TYPES, but kept in this
    # fixed order so output catalogues stay byte-reproducible; the check
    # below guards against the two lists silently diverging.
    names = ["1m", "1p", "2m", "2p", "noshear"]
    if set(names) != set(METACAL_TYPES):
        raise ValueError(
            "compile_results metacal type list is out of sync with"
            + " METACAL_TYPES"
        )
    names2 = [
        'id',
        'n_epoch_model',
        # epochs dropped because building their observation raised
        # (failed-epoch-dropped)
        'n_epoch_failed',
        'mcal_types_fail',
        'neighbour_flag',
        # defect diagnostics (Postage_stamp.record_defects)
        'n_epoch_interp',
        'imaflags_iso',
        'n_epoch_interp_iso',
        'min_dist_interp',
        'min_dist_noisefill',
        'nfev_fit',
        # galaxy
        'g1',
        'g1_err',
        'g2',
        'g2_err',
        'T',
        'T_err',
        'flux',
        'flux_err',
        's2n',
        'mag',
        'mag_err',
        'flags',
        'mcal_flags',
        # original image PSF (psfex/mccd), fit by average_original_psf
        'g1_psf_orig',
        'g2_psf_orig',
        'g1_err_psf_orig',
        'g2_err_psf_orig',
        'T_psf_orig',
        'T_err_psf_orig',
        # metacal reconvolution kernel, fit by average_multiepoch_psf
        'g1_psf_reconv',
        'g2_psf_reconv',
        'g1_err_psf_reconv',
        'g2_err_psf_reconv',
        'T_psf_reconv',
        'T_err_psf_reconv',
    ] + (HSC_Z_COLUMNS if hsc_z else []) + (
        [*PER_IMAGE_COLUMNS, *STAMP_COLUMNS] if per_image else []
    )
    return {k: {kk: [] for kk in names2} for k in names}


def per_image_entries(out, fit, row):
    """Append one image's ``PER_IMAGE_COLUMNS`` of one row to ``out``.

    ``ra`` and ``dec`` are the fitted centre, or the detection centre when
    the fit failed, on the unsheared sky (metacalibration shears positions
    about the stamp's centre; a cut on position must not respond to it). An
    image that detected nothing in this slot takes the fill values of
    ``PER_IMAGE_COLUMNS``. ``STAMP_COLUMNS`` are the same for the five images.
    """
    for key in STAMP_COLUMNS:
        out[key].append(row[key])
    detected = int(fit.get("detected", 0))
    out["detected"].append(detected)
    for key in ("status", "area"):
        out[f"det_{key}"].append(int(fit.get(f"det_{key}", -1)))
    out["det_nu"].append(float(fit.get("det_nu", np.nan)))
    ra = dec = np.nan
    if detected:
        u, v = fit["det_u"], fit["det_v"]
        if fit.get("flags", 1) == 0:
            u, v = u + fit["pars"][1], v + fit["pars"][0]
        u, v = fit["det_unshear"] @ (u, v)
        ra, dec = offset_sky(row["ra_stamp"], row["dec_stamp"], u, v)
    out["ra"].append(ra)
    out["dec"].append(dec)


def write_ngmix_fits(output_path, output_dict):
    """Write Ngmix Fits.

    Write a compiled ngmix results dict to a fresh output FITS file, one
    HDU per metacal type. The file must not already exist; an existing
    output is appended to by :meth:`Ngmix.save_results`, not this function.

    Parameters
    ----------
    output_path : str
        Path of the FITS file to create
    output_dict : dict
        Compiled results, as returned by :meth:`Ngmix.compile_results` or
        :func:`empty_metacal_output`

    Raises
    ------
    IndexError
        If ``output_dict`` does not have exactly five HDUs
    """
    n_hdu = len(output_dict.keys())
    if n_hdu != 5:
        raise IndexError(
            f"FITS output file data has {n_hdu} HDUs,"
            + " expected are 5"
        )
    f_out = file_io.FITSCatalogue(
        output_path, open_mode=file_io.BaseCatalogue.OpenMode.ReadWrite
    )
    for key in output_dict.keys():
        f_out.save_as_fits(output_dict[key], ext_name=key.upper())


def write_empty_tile_output(
    output_dir, file_number_string, w_log, count, hsc_z=False,
):
    """Write Empty Tile Output.

    Write ngmix's empty-tile product for a guard that fires before any
    stamp is read: the same five-HDU empty catalogue and run-health error
    line that :meth:`Ngmix.process` writes once every object in a tile has
    been skipped, without constructing an ``Ngmix`` instance (which would
    open the galaxy vignette store) or reading any vignette.

    Used by ``ngmix_runner``'s all-empty-store guards, which must return
    before the galaxy vignette store is opened at all -- reading its
    many-epoch, many-object arrays is what triggers a C-level malloc crash
    when the store is large (see the PSF-empty guard's own comment).

    Parameters
    ----------
    output_dir : str
        Output directory
    file_number_string : str
        File numbering scheme
    w_log : logging.Logger
        Logging instance
    count : int
        Number of objects considered for fitting (see :func:`log_run_health`);
        for these guards, the number of entries in the empty store.
    hsc_z : bool, optional
        Carry the HSC z columns, as a joint r + z run's catalogue does.
    """
    log_run_health(w_log, count, n_fitted=0, n_flagged=0)
    output_path = f"{output_dir}/ngmix{file_number_string}.fits"
    if not os.path.exists(output_path):
        write_ngmix_fits(
            output_path, empty_metacal_output(hsc_z=hsc_z)
        )


def check_wcs_centroid_offset(centroid_source, tile_cat, gal_vign_cat):
    """Check WCS Centroid Offset.

    Fail once, up front, when ``centroid_source="wcs"`` would have no
    coadd-centroid offset to place the galaxy Jacobian at.

    @sc [label:coupling] wcs-centroid-needs-offset
    ``centroid_source="wcs"`` reads the ``OFFSET`` the stamp extractor
    (:func:`shapepipe.modules.vignetmaker_package.vignetmaker.get_stamps`)
    writes into every vignette epoch entry; vignettes cut before that
    extractor carry none. Left unchecked, :func:`make_ngmix_observation`
    raises for every object in turn and :meth:`Ngmix.process`'s per-object
    exception handling turns the whole tile into a silently empty
    catalogue. OFFSET is a property of the extraction run, not of any one
    object, so the first object with epochs speaks for the whole vignette
    file: checking it is enough, and scanning every object would only cost
    more sqlitedict unpickling for the same answer.

    Parameters
    ----------
    centroid_source : {"wcs", "hsm"}
        The configured centroid source; a no-op unless it is ``"wcs"``.
    tile_cat : Tile_cat
        Tile catalogue, read for its object ID order.
    gal_vign_cat : Mapping
        Galaxy vignette store, keyed by ``str(obj_id)``.

    Raises
    ------
    ValueError
        If ``centroid_source == "wcs"`` and the first object with epochs
        has an epoch entry with no ``OFFSET``.
    """
    if centroid_source != "wcs":
        return
    for obj_id in tile_cat.obj_id:
        gal_obj = gal_vign_cat[str(obj_id)]
        if gal_obj == 'empty' or not gal_obj:
            continue
        first_epoch = next(iter(gal_obj.values()))
        if 'OFFSET' not in first_epoch:
            raise ValueError(
                "centroid_source='wcs' requires the coadd-centroid OFFSET"
                " the stamp extractor writes into every vignette epoch,"
                " but this tile's vignettes carry none: re-extract the"
                " stamps with the current vignetmaker, or set"
                " centroid_source='hsm'."
            )
        return


def get_prior(pixel_scale, rng, T_range=None, F_range=None):
    """Build ngmix joint prior for a 6-parameter galaxy model.

    Parameters
    ----------
    pixel_scale : float
        Pixel scale in arcsec (sets centroid prior width).
    rng : numpy.random.RandomState
        Random state for all priors.
    T_range : tuple of float, optional
        (min, max) for flat size prior; default (-1, 1e3).
    F_range : tuple of float, optional
        (min, max) for flat flux prior; default (-100, 1e9).

    Returns
    -------
    ngmix.joint_prior.PriorSimpleSep

    @sc [decision:shape_measurement.fit_priors]
    """
    if T_range is None:
        T_range = [PRIOR_PARS["T_min"], PRIOR_PARS["T_max"]]
    if F_range is None:
        F_range = [PRIOR_PARS["F_min"], PRIOR_PARS["F_max"]]

    cen_prior = ngmix.priors.CenPrior(
        cen1=0.0, cen2=0.0,
        sigma1=pixel_scale, sigma2=pixel_scale,
        rng=rng,
    )
    g_prior = ngmix.priors.GPriorBA(sigma=PRIOR_PARS["g_sigma"], rng=rng)
    T_prior = ngmix.priors.FlatPrior(minval=T_range[0], maxval=T_range[1], rng=rng)
    F_prior = ngmix.priors.FlatPrior(minval=F_range[0], maxval=F_range[1], rng=rng)

    return ngmix.joint_prior.PriorSimpleSep(
        cen_prior=cen_prior,
        g_prior=g_prior,
        T_prior=T_prior,
        F_prior=F_prior,
    )


def chunk_rows(n_obj, row_min, row_max):
    """Catalogue rows of one ngmix chunk.

    A chunk is a closed range of 1-based row positions in the tile
    catalogue, independent of the ``NUMBER`` values those rows carry, so a
    partition of ``1..n_obj`` covers every object once however ``NUMBER``
    is ordered or spaced. A bound ``<= 0`` is unbounded on that side.

    Parameters
    ----------
    n_obj : int
        Number of rows in the tile catalogue
    row_min, row_max : int
        First and last row of the chunk (1-based, inclusive)

    Returns
    -------
    range
        0-based row indices of the chunk

    """
    start = row_min - 1 if row_min > 0 else 0
    stop = min(row_max, n_obj) if row_max > 0 else n_obj
    return range(start, max(start, stop))


def position_seed(ra, dec, ccd, box_rank=0):
    """Deterministic RNG seed from an object's sky position (ngmix#796).

    Position seeding gives the same object the same RNG stream in each image
    branch, provided its sky position falls in the same seed box. It also makes
    the result independent of how the tile is split into
    ``ID_OBJ_MIN``/``ID_OBJ_MAX`` row chunks, which is why it is now the only
    mode.

    Box math (kept exactly as Fabian's issue #796)::

        box_x = floor(ra  * 3600 / 3) + (ccd + 1)
        box_y = floor(dec * 3600 / 3) + (ccd + 2)

    The 3-arcsec boxes make the seed robust to detection-order changes and to
    small centroid jitter within a box: the same physical object lands in the
    same box across branches and so gets the same seed. The ``+ccd`` offsets
    disambiguate exposure overlap.

    **Deviation from #796.** Fabian combines the boxes as ``box_x + box_y``,
    which collides along anti-diagonals — e.g. boxes ``(10, 20)`` and
    ``(11, 19)`` both give seed 30, so two distinct objects share a noise
    stream. We instead combine them with a Cantor pairing (a bijection on
    non-negative integers), after a zig-zag fold that maps signed box indices
    (dec can be negative) onto non-negative ones. The result is reduced mod
    ``2**32`` to land in the valid ``numpy.random.RandomState`` seed range
    ``[0, 2**32)``. The box math is untouched; only the collision-prone sum is
    replaced.

    **Objects sharing a box.** Two objects in one box with the same
    first-epoch CCD would get one seed, hence identical metacal noise images
    and correlated shapes. ``box_rank`` (:func:`box_ranks`: the object's rank
    in (RA, Dec) among the tile's objects in its box) breaks the tie: rank 0
    keeps the box seed, and rank ``k > 0`` pairs the box seed with ``k``. An
    object keeps its stream across image-simulation branches as long as the
    detections that share its box are the same.

    Parameters
    ----------
    ra, dec : float
        Object sky position in degrees (first-epoch coordinates; all epochs of
        one object share them).
    ccd : int
        CCD number of the first epoch.
    box_rank : int, optional
        The object's rank among the tile's objects in its box
        (:func:`box_ranks`); 0 for the first or only one.

    Returns
    -------
    int
        Seed in ``[0, 2**32)`` for ``numpy.random.RandomState``.

    @sc [decision:shape_measurement.ngmix_seed_mode]
    """
    box_x = int(np.floor((ra * 3600) / 3) + (ccd + 1))
    box_y = int(np.floor((dec * 3600) / 3) + (ccd + 2))
    # Zig-zag fold signed -> non-negative (0,-1,1,-2,... -> 0,1,2,3,...) so the
    # Cantor pairing, which is a bijection on the non-negative integers, stays
    # injective for southern (dec<0) boxes.
    zx = 2 * box_x if box_x >= 0 else -2 * box_x - 1
    zy = 2 * box_y if box_y >= 0 else -2 * box_y - 1
    seed = ((zx + zy) * (zx + zy + 1) // 2 + zy) % (2 ** 32)
    if box_rank:
        seed = ((seed + box_rank) * (seed + box_rank + 1) // 2
                + box_rank) % (2 ** 32)
    return seed


def stamp_seed(stamp):
    """:func:`position_seed` of a :class:`Postage_stamp`'s object."""
    return position_seed(stamp.ra[0], stamp.dec[0], stamp.ccd, stamp.box_rank)


def box_ranks(ra, dec):
    """Each object's rank in (RA, Dec) among the objects in its seed box.

    The box is :func:`position_seed`'s 3-arcsec (RA, Dec) cell. Computed over
    a whole tile catalogue, so an object's rank does not depend on how the
    tile is split into row chunks.

    Parameters
    ----------
    ra, dec : numpy.ndarray
        Object positions in degrees.

    Returns
    -------
    numpy.ndarray
        Integer rank, 0 for the first object of each box.
    """
    bx = np.floor(np.asarray(ra) * 3600 / 3)
    by = np.floor(np.asarray(dec) * 3600 / 3)
    order = np.lexsort((dec, ra, by, bx))
    first = np.ones(len(order), dtype=bool)
    first[1:] = (bx[order][1:] != bx[order][:-1]) | (by[order][1:] != by[order][:-1])
    start = np.maximum.accumulate(np.where(first, np.arange(len(order)), 0))
    ranks = np.empty(len(order), dtype=int)
    ranks[order] = np.arange(len(order)) - start
    return ranks


def object_prior(stamp):
    """The object's fit prior and RNG, seeded from its sky position.

    The RNG is seeded from (ra, dec, ccd, box rank), see :func:`stamp_seed`.
    The prior is built from that same RNG because the guesser draws its
    initial guess via prior.sample() (ngmix guessers.py), which consumes the
    RNG the prior was CONSTRUCTED with: a per-object rng alone would leave the
    guess drawing from a shared stream and break the invariance. The centroid
    prior is one pixel wide, in this object's own epochs.

    Returns
    -------
    tuple
        ``(prior, rng)``.
    """
    rng = np.random.RandomState(stamp_seed(stamp))
    return get_prior(stamp_pixel_scale(stamp.jacobs), rng), rng


class ChunkStamps():
    """One stamp column of the tile catalogue, held for one chunk's rows.

    Indexed by tile-catalogue row like the full column it stands in for, so
    ``stamps[i_tile]`` is the stamp of row ``i_tile``; rows outside the chunk
    raise ``IndexError``.

    Parameters
    ----------
    column : numpy.ndarray
        Full stamp column, one stamp per catalogue row. A memory-mapped
        column is read only over ``rows``.
    rows : range
        0-based catalogue rows to hold (see :func:`chunk_rows`).

    """
    def __init__(self, column, rows):
        self.rows = rows
        self._stamps = np.array(column[rows.start:rows.stop])

    def __getitem__(self, i_tile):
        if not self.rows.start <= i_tile < self.rows.stop:
            raise IndexError(
                f"tile-catalogue row {i_tile} is outside this chunk's rows"
                + f" {self.rows.start}..{self.rows.stop - 1}"
            )
        return self._stamps[i_tile - self.rows.start]


class Tile_cat():
    """Tile_cat.

    catalog measured on a tile

    The per-object columns (``obj_id``, ``ra``, ``dec``, ``flux``) are held
    for every row. The stamp column ``seg`` is held only for
    the chunk's rows (``self.rows``) as :class:`ChunkStamps`, still indexed
    by tile-catalogue row: the catalogues are memory-mapped, so a chunk reads
    only its own stamps.

    Parameters
    ----------
    cat_path : str
        Path to the tile SExtractor catalogue. Its optional ``SEG_VIGNET``
        column becomes ``self.seg`` for the catalogue-level neighbour flag
        and centre-label diagnostic. Epoch masks come from the registered
        categories in the image vignette store.
    row_min, row_max : int, optional
        First and last catalogue row of the chunk (1-based, inclusive; see
        :func:`chunk_rows`). The default, ``-1``, is unbounded, so the whole
        catalogue.
    seg : bool, optional
        Whether to read ``SEG_VIGNET``; without, ``self.seg`` is ``None``.

    """
    def __init__(
        self,
        cat_path,
        row_min=-1,
        row_max=-1,
        seg=True,
    ):
        self.cat_path = cat_path
        self.row_min = row_min
        self.row_max = row_max
        self._read_seg = seg
        if cat_path:
            self.get_data(cat_path)

    def get_data(self, cat_path):
        tile_cat = file_io.FITSCatalogue(
            cat_path,
            SEx_catalogue=True,
            memmap=True,
        )
        tile_cat.open()
        data = tile_cat.get_data()
        cols = data.dtype.names

        self.obj_id = np.copy(data['NUMBER'])
        self.ra = np.copy(data['XWIN_WORLD'])
        self.dec = np.copy(data['YWIN_WORLD'])
        self.box_rank = box_ranks(self.ra, self.dec)
        self.rows = chunk_rows(len(self.obj_id), self.row_min, self.row_max)

        # Optional columns — may be absent in external (non-SExtractor) catalogs
        # Tile-grid labels supply the catalogue-level neighbour flag.
        # Per-epoch registered labels are read from the image vignette store.
        self.seg = (
            ChunkStamps(data['SEG_VIGNET'], self.rows)
            if self._read_seg and 'SEG_VIGNET' in cols
            else None
        )

        tile_cat.close()

class Postage_stamp():
    """Galaxy Postage Stamp.

    Class to hold catalog of postage stamps for a single galaxy

    Parameters
    ----------
    bkg_sub: bool
        Subtract per-epoch backgrounds.

    """
    def __init__(self, bkg_sub=True):
        self.gals = []
        self.psfs = []
        self.weights = []
        self.flags = []
        # Exposure-grid neighbour masks from full-tile foreign nonzero
        # segmentation footprints. Epoch cuts do not count neighbours.
        self.neighbours = []
        self.bkg_rms = []
        # Exposure-grid segmentation stamps, sampled upstream from the full
        # tile segmentation. UberSeg partitions these native-grid labels.
        self.segs = []
        self.jacobs = []
        # Per-epoch sub-pixel [row, col] coadd-centroid offset propagated from
        # the stamp extractor; the "wcs" centroid source places the Jacobian
        # origin there (unused by "hsm").
        self.offsets = []
        # Per-epoch sub-pixel [row, col] position of the PSF within its stamp
        # (None for a centred PSF stamp); see make_ngmix_observation.
        self.psf_offsets = []
        # The object's sky position, per epoch; seeds the per-object RNG (see
        # :func:`position_seed`).
        self.ra = []
        self.dec = []
        # CCD number of the first epoch and rank in the seed box, used only
        # to build the per-object position seed (see :func:`position_seed`).
        self.ccd = None
        self.box_rank = 0
        self.epoch_cuts = Counter(
            considered=0, masked_fraction=0, footprint_defect=0
        )
        # The exposure-CCD name of each kept epoch, for the log.
        self.epoch_names = []
        # Each kept epoch's CCD pixel position of the object (1-based FITS
        # convention), for the single-epoch refit catalogue.
        self.xy = []
        # ``(epoch name, exception)`` for each kept epoch whose observation
        # raised while being built; :func:`do_ngmix_metacal` drops the epoch
        # and records it here (failed-epoch-dropped).
        self.epoch_failures = []
        # Per-epoch pair of unit-variance noise stamps, for metacalibration's
        # noise image and for filled defects; empty, both are drawn from the
        # object's random stream.
        self.unit_noise = []
        # Defect diagnostics over the epochs kept (see
        # :meth:`record_defects`).
        self.n_epoch_interp = 0
        self.imaflags_iso = 0
        self.n_epoch_interp_iso = 0
        self.min_dist_interp = np.inf
        self.min_dist_noisefill = np.inf
        self.bkg_sub = bkg_sub
        # HSC z coadd stamp (HscZBand.stamps), fitted jointly with the
        # epochs above as a second band; None fits the epochs alone. A
        # joint fit sets z_psf, the z band's PSF fits ({"reconv", "orig"}). A
        # joint fit that raised leaves its exception in z_failure, and the
        # object is refitted on its epochs alone (StockBackend).
        self.z = None
        self.z_psf = None
        self.z_failure = None

    def keep_epochs(self, names):
        """Drop the epochs that are not in ``names``; the defect diagnostics
        recorded so far stay."""
        keep = [name in names for name in self.epoch_names]
        for key in ("gals", "psfs", "weights", "flags", "bkg_rms", "jacobs", "offsets",
                    "psf_offsets", "unit_noise", "ra", "dec", "epoch_names"):
            setattr(self, key, list(compress(getattr(self, key), keep)))

    def record_defects(self, defect, interpolated):
        """Add one kept epoch to the defect diagnostics.

        @sc [label:schema] defect-diagnostic-columns
        Per object, over the epochs handed to the fit: ``n_epoch_interp``
        counts those with an interpolated defect pixel, and
        ``min_dist_interp`` (``min_dist_noisefill``) is the smallest distance
        in pixels from the stamp centre to an interpolated (noise-filled)
        defect pixel (:func:`centre_distance`). A distance is -1 when no
        kept epoch has such a pixel. Under per-image detection they cover
        every epoch of the row's stamp, also one that a defect near the
        centre keeps out of the fit. These detector-mask diagnostics are
        conditional on the footprint-based epoch selection; downstream cuts
        on them also need selection calibration.

        Parameters
        ----------
        defect : numpy.ndarray of bool
            The epoch's defect mask (:func:`defect_mask`).
        interpolated : numpy.ndarray of bool
            Its interpolated defect pixels (:func:`interpolated_defects`).
        """
        if not defect.any():
            return
        distance = centre_distance(defect.shape)
        noisefill = defect & ~interpolated
        if interpolated.any():
            self.n_epoch_interp += 1
            self.min_dist_interp = min(
                self.min_dist_interp, distance[interpolated].min()
            )
        if noisefill.any():
            self.min_dist_noisefill = min(
                self.min_dist_noisefill, distance[noisefill].min()
            )

    def record_footprint_defects(self, flag, interpolated, seg, obj_id):
        """Accumulate adaptive defect diagnostics for one kept epoch.

        @sc [decision:shape_measurement.defect_flagging,label:schema] footprint-defect-flags
        ``imaflags_iso`` is the bitwise OR of all instrument bits in the
        exposure flag stamp on ``seg == obj_id``, OR'ed across epochs kept
        after the masked-fraction and footprint cuts. ``seg`` is the tile
        segmentation sampled on the native exposure grid, not an exposure
        detection. ``n_epoch_interp_iso``
        counts kept epochs with any interpolated defect on that footprint.
        Zero-weight/off-tile pixels with flag 0 contribute no instrument bit
        (SExtractor semantics), but count if interpolated. Neither quantity
        includes clean quarter-turn copies introduced by defect weighting.
        Missing segmentation, an empty footprint, or a footprint touching
        any stamp edge makes both quantities -1 (unknown/incomplete), not
        clean; this sentinel persists across epochs. Never-fit rows in the
        final catalogue carry 0, as do the other count diagnostics.
        Under D0, complete kept footprints have zero defect hits; clipped
        footprints retain the unknown sentinel. Stamp-wide diagnostics still
        describe off-footprint defects for stricter downstream cuts.
        These diagnostics do not change the fit or impose a catalogue cut.

        Parameters
        ----------
        flag : numpy.ndarray
            Exposure instrument flags; integral floats are accepted because
            vignet extraction can store flags in floating-point arrays.
            Non-finite, fractional, negative or int64-overflow values on
            the footprint raise ValueError rather than silently losing bits.
        interpolated : numpy.ndarray of bool
            Interpolated defects, as used by the fill.
        seg : numpy.ndarray or None
            Coadd segmentation stamp in the epoch's orientation.
        obj_id : int
            Tile object's segmentation label.
        """
        footprint = None if seg is None else seg == obj_id
        if (footprint is None or not footprint.any()
                or footprint[[0, -1], :].any()
                or footprint[:, [0, -1]].any()):
            self.imaflags_iso = self.n_epoch_interp_iso = -1
            return
        if self.imaflags_iso == -1:
            return
        values = np.asarray(flag)[footprint]
        if (not np.isfinite(values).all() or (values < 0).any()
                or (values >= 2**63).any()
                or (values != np.floor(values)).any()):
            raise ValueError("Non-integral or out-of-range footprint flags")
        self.imaflags_iso |= int(np.bitwise_or.reduce(values.astype(np.int64)))
        self.n_epoch_interp_iso += int((interpolated & footprint).any())

    def defect_diagnostics(self):
        """The defect diagnostic columns, -1 for an absent distance."""
        return {
            "n_epoch_interp": self.n_epoch_interp,
            "imaflags_iso": self.imaflags_iso,
            "n_epoch_interp_iso": self.n_epoch_interp_iso,
            "min_dist_interp": (
                float(self.min_dist_interp)
                if np.isfinite(self.min_dist_interp) else -1.0
            ),
            "min_dist_noisefill": (
                float(self.min_dist_noisefill)
                if np.isfinite(self.min_dist_noisefill) else -1.0
            ),
        }


def resample_to_grid(src, src_jac, src_off, dst_jac, dst_off):
    """Sample a categorical stamp onto another stamp's pixel grid.

    Each destination pixel is carried to the sky through ``dst_jac`` about
    the object (stamp centre plus ``dst_off``), then into the source stamp
    through the inverse of ``src_jac`` about the same object, and takes the
    nearest source pixel's value; pixels landing off the source stamp take
    0. Used to put an epoch's registered segmentation and neighbour maps on
    the HSC z coadd's grid.

    Parameters
    ----------
    src : numpy.ndarray
        Square source stamp (labels or booleans).
    src_jac, dst_jac : galsim.JacobianWCS
        Local Jacobians of the source and destination grids.
    src_off, dst_off : array_like
        Object's sub-pixel ``[row, col]`` offset from each stamp centre.

    Returns
    -------
    numpy.ndarray
        ``src`` sampled on the destination grid (same shape and dtype).
    """
    n = src.shape[0]
    c = (n - 1) / 2
    rr, cc = np.mgrid[0:n, 0:n]
    dx = cc - c - dst_off[1]
    dy = rr - c - dst_off[0]
    u = dst_jac.dudx * dx + dst_jac.dudy * dy
    v = dst_jac.dvdx * dx + dst_jac.dvdy * dy
    inv = np.linalg.inv(
        [[src_jac.dudx, src_jac.dudy], [src_jac.dvdx, src_jac.dvdy]]
    )
    col = np.rint(c + src_off[1] + inv[0, 0] * u + inv[0, 1] * v).astype(int)
    row = np.rint(c + src_off[0] + inv[1, 0] * u + inv[1, 1] * v).astype(int)
    inside = (row >= 0) & (row < n) & (col >= 0) & (col < n)
    out = np.zeros_like(src)
    out[inside] = src[row[inside], col[inside]]
    return out


class HscZBand():
    """The tile's WISHES HSC z coadd, a second band in the ngmix fit.

    Cuts z stamps at any sky position near those of one chunk: the coadd's
    image, inverse-variance and mask planes, with the native LSST
    ``CoaddPsf`` rendered at the position's sub-pixel phase
    (:class:`shapepipe.utilities.hsc.HscCoadd`). Positions are placed on the
    coadd through the tile's galaxy-calibrated astrometric offset
    (:func:`shapepipe.utilities.hsc.galaxy_astrometric_offset`), measured on
    the tile catalogue's bright resolved objects.

    Parameters
    ----------
    path : str
        HSC z coadd of the tile.
    cat_path : str
        Tile SExtractor catalogue.
    ra, dec : numpy.ndarray
        Positions [deg] of the chunk's objects or patches. Only the pixels
        within half a patch of the box they span stay in memory.

    @sc [decision:shape_measurement.hsc_z_band]
    """
    def __init__(self, path, cat_path, ra, dec):
        from shapepipe.utilities.hsc import HscCoadd, galaxy_astrometric_offset

        cat = file_io.FITSCatalogue(cat_path, SEx_catalogue=True, memmap=True)
        cat.open()
        data = cat.get_data()
        # Bright, unflagged and resolved: FLUX_RADIUS above 1.3 times the
        # stellar locus, the peak of bright objects' FLUX_RADIUS.
        bright = (data["FLAGS"] == 0) & (data["SNR_WIN"] > 50)
        radius = data["FLUX_RADIUS"]
        counts, edges = np.histogram(
            radius[bright], bins=np.arange(0.5, 6.0, 0.05)
        )
        locus = edges[np.argmax(counts)] + 0.025
        reference = bright & (radius > 1.3 * locus)
        galaxies = [data[c][reference] for c in ("XWIN_WORLD", "YWIN_WORLD")]
        cat.close()

        self._coadd = HscCoadd(path)
        self.offset = galaxy_astrometric_offset(self._coadd, *galaxies)
        self._coadd.crop(ra, dec, PATCH_SIZE // 2)
        self._wcs = galsim.fitswcs.AstropyWCS(wcs=self._coadd.wcs)

    def stamps(self, ra, dec, noise=None):
        """The z stamp at each position, ``None`` where none is fit to use.

        A position has no usable z stamp outside the coadd or when more than
        ``EPOCH_MASKED_FRACTION_CUT`` of its stamp is masked. The weight is
        the sky inverse variance, the stamp's median weight over unmasked
        pixels outside every HSC detection, so that bright objects are not
        down-weighted by their own photon noise.

        Parameters
        ----------
        ra, dec : numpy.ndarray
            Stamp centres [deg].
        noise : callable, optional
            Two unit-variance noise stamps for the coadd pixel ``(row, col)``
            at a stamp's centre; without it they come from the object's
            random stream.

        Yields
        ------
        dict or None
            Keyword arguments for :func:`make_ngmix_observation`, and
            ``psf_wrong``: the pixels where the coadd left out a visit
            (``REJECTED``), whose light the ``CoaddPsf`` still counts.
        """
        b = self._coadd.extract_stamps(
            ra, dec, stamp_size=STAMP_SIZE, astrometric_offset=self.offset,
        )
        world = self._coadd.wcs.all_pix2world(b.pixel_pos, 0)
        rejected = b.mask & self._coadd.bad_bitmask(("REJECTED",)) != 0
        detected = b.mask & self._coadd.bad_bitmask(("DETECTED",)) != 0
        for k in range(len(b.valid)):
            weight = b.weight[k]
            defect = (weight <= 0) | (b.flag[k] != 0)
            if not b.valid[k] or defect.mean() > EPOCH_MASKED_FRACTION_CUT:
                yield None
                continue
            sky = ~defect & ~detected[k]
            w_sky = float(np.median(weight[sky] if sky.any() else weight[~defect]))
            yield dict(
                gal=b.image[k].astype(np.float64),
                weight=np.where(defect, 0.0, w_sky),
                flag=defect.astype(np.int32),
                psf=b.psf[k],
                wcs=self._wcs.jacobian(world_pos=galsim.CelestialCoord(
                    *(x * galsim.degrees for x in world[k])
                )),
                offset=b.offsets[k],
                psf_offset=b.offsets[k],
                unit_noise=None if noise is None else noise(*b.int_pos[k]),
                psf_wrong=rejected[k],
            )


def z_with_footprints(z, stamp, object_number):
    """A z stamp with the tile's footprints, or ``None`` if a defect is on the object's.

    The segmentation and neighbour maps are the first epoch's, sampled onto
    the z grid (:func:`resample_to_grid`). A masked pixel on the object's own
    footprint leaves the stamp out, as it does an epoch
    (:func:`footprint_defect_vetoes`), and so does a wrong PSF at its centre.
    """
    from shapepipe.utilities.hsc import psf_wrong_at

    centre = (np.array(z["gal"].shape) - 1) / 2 + z["offset"]
    if psf_wrong_at(z["psf_wrong"], *centre):
        return None
    epoch_offset = stamp.offsets[0] if stamp.offsets[0] is not None else (0.0, 0.0)
    seg, neighbour = (
        resample_to_grid(a[0], stamp.jacobs[0], epoch_offset, z["wcs"], z["offset"])
        for a in (stamp.segs, stamp.neighbours)
    )
    if footprint_defect_vetoes(z["flag"] != 0, seg, object_number):
        return None
    return dict(z, seg=seg, neighbour=neighbour)


class ExposureWCSLog(dict):
    """The exposure WCS log (lock-free ImmutableSqliteDict), decoded once.

    An entry holds every CCD's pickled astropy WCS, so decoding one costs
    ~40 WCS constructions; objects share exposures, so each is decoded on
    first use and kept for the run.
    """

    def __init__(self, path):
        super().__init__()
        self._db = ImmutableSqliteDict(path)

    def names(self):
        """Every exposure in the log."""
        return list(self._db.keys())

    def __missing__(self, exp_name):
        self[exp_name] = self._db[exp_name]
        return self[exp_name]

    def close(self):
        self._db.close()


class Vignet():
    """Vignet.

    Class to hold catalog of postage stamps; the WCS header log is an
    :class:`ExposureWCSLog`.

    Parameters
    ----------
    gal_vignet_path
    bkg_vignet_path
    psf_vignet_path
    weight_vignet_path
    flag_vignet_path
    f_wcs_path
    bkg_rms_vignet_path
    """
    def __init__(
        self,
        gal_vignet_path,
        bkg_vignet_path,
        psf_vignet_path,
        weight_vignet_path,
        flag_vignet_path,
        f_wcs_path,
        bkg_rms_vignet_path=None,
    ):
        self.f_wcs_file = ExposureWCSLog(f_wcs_path)
        self.gal_vign_cat = ImmutableSqliteDict(gal_vignet_path)
        self.bkg_vign_cat = (
            ImmutableSqliteDict(bkg_vignet_path)
            if bkg_vignet_path is not None
            else None
        )
        self.psf_vign_cat = ImmutableSqliteDict(psf_vignet_path)
        self.weight_vign_cat = ImmutableSqliteDict(weight_vignet_path)
        self.flag_vign_cat = ImmutableSqliteDict(flag_vignet_path)
        self.bkg_rms_vign_cat = (
            ImmutableSqliteDict(bkg_rms_vignet_path)
            if bkg_rms_vignet_path is not None
            else None
        )

    def close(self):
        self.f_wcs_file.close()
        self.gal_vign_cat.close()
        if self.bkg_vign_cat is not None:
            self.bkg_vign_cat.close()
        self.flag_vign_cat.close()
        self.weight_vign_cat.close()
        self.psf_vign_cat.close()
        if self.bkg_rms_vign_cat is not None:
            self.bkg_rms_vign_cat.close()

class Ngmix(object):
    """Ngmix.

    Class to handle NGMIX shapepe measurement.

    Parameters
    ----------
    input_file_list : list
        Input files
    output_dir : str
        Output directory
    file_number_string : str
        File numbering scheme
    zero_point : float
        Photometric zero point
    f_wcs_path : str
        Path to merged single-exposure single-HDU headers
    w_log : logging.Logger
        Logging instance
    save_batch : int, optional
        Save output catalogue in batches of this size; detaul is ``-1`` (no
        batch save)
    id_obj_min : int, optional
        First catalogue row to process (1-based, see :func:`chunk_rows`),
        not used if the value is set to ``-1``; the default is ``-1``
    id_obj_max : int, optional
        Last catalogue row to process (1-based, inclusive), not used if the
        value is set to ``-1``; the default is ``-1``
    centroid_source : {"wcs", "hsm"}, optional
        How to place the galaxy Jacobian origin for the centroid prior. The
        default ``"wcs"`` places it at the coadd centroid: the sub-pixel
        offset the stamp extractor computed when it cut the stamp,
        propagated on the vignette. ``"hsm"`` re-centers on the
        adaptive-moment centroid measured from the stamp pixels. See
        :func:`make_ngmix_observation`.
    blend_handling : {"noisefill", "uberseg"}, optional
        Neighbour treatment. ``"noisefill"`` (default) zero-weights and
        noise-fills foreign nonzero segmentation footprints on the exposure
        grid. ``"uberseg"`` zeroes neighbour-side weights using the nearest
        segment partition of those registered labels. Defect pixels are filled
        under both (see :func:`prepare_ngmix_weights`).
    dilate_neighbour : int, optional
        Neighbour-mask dilation iterations for ``"uberseg"`` (see
        :func:`uberseg_mask`); the default is ``1``.
    metacal_psf : str, optional
        Metacal reconvolution-kernel scheme (see :func:`do_ngmix_metacal`).
    defect_weighting : str, optional
        How interpolated defects are weighted, one of ``DEFECT_WEIGHTINGS``
        (see :func:`defect_weighting_masks`); the default is
        ``DEFECT_WEIGHTING``.
    defect_fill : str, optional
        What defect pixels hold before metacal, one of ``DEFECT_FILLS``
        (see :func:`interpolated_defects`); the default is ``DEFECT_FILL``.
    weight_source : str, optional
        Where ngmix reads per-pixel inverse-variance weights from, one of
        ``WEIGHT_SOURCES`` (see :func:`prepare_ngmix_weights`); the default is
        ``WEIGHT_SOURCE``.
    backend : str, optional
        Metacal and fitting engine, one of ``NGMIX_BACKENDS`` (see
        :func:`do_ngmix_metacal`); the default is ``NGMIX_BACKEND``.
    seed_box_rank : bool, optional
        Give objects sharing a seed box their own random streams
        (:func:`box_ranks`); ``False`` gives every object rank 0, the box's
        one stream. The default is ``SEED_BOX_RANK``.
    hsc_z_path : str, optional
        The tile's WISHES HSC z coadd. Given, the catalogue carries the z
        columns and every object with a usable z stamp (:class:`HscZBand`)
        is fitted jointly on its epochs and z; a path that does not exist
        gives the z columns with every object fitted on its epochs. Needs
        the numba backend. The default, ``None``, is the epochs-only fit and
        catalogue.
    exposures : .exposures.Exposures, optional
        The tile's exposures. Given, detection, deblending, centring and
        neighbour masking are decided on the five metacalibrated images of
        the sky (:mod:`.per_image_detection`) and ``input_file_list`` holds
        the tile catalogue only, whose rows lend detections their number.
        ``id_obj_min`` and ``id_obj_max`` then count patches of the tile's
        grid (:class:`.exposures.PatchGrid`), and the catalogue gains
        ``PER_IMAGE_COLUMNS``. Needs the numba or jax backend and the
        minimal-power FusionFilter (``fusion``). The default, ``None``, is
        the tile catalogue's rows, centres and masks.
    sed : dict of numpy.ndarray, optional
        With ``exposures``, the tile objects' colours
        (:func:`.psfex_interp.load_tile_sed`), for a colour-dependent PSF.

    Notes
    -----
    The RNG is always per object and seeded from that object's sky position;
    :func:`position_seed` says what that buys.

    Raises
    ------
    IndexError
        If the length of the input file list is incorrect
    ValueError
        If ``blend_handling``, ``defect_weighting``, ``defect_fill`` or
        ``weight_source`` is unknown, or ``hsc_z_path`` is given with
        another backend than stock or another metacal noise than fusion.

    """

    _weight_source = WEIGHT_SOURCE
    _backend = NGMIX_BACKEND
    _seed_box_rank = SEED_BOX_RANK
    _hsc_z_path = None
    _per_image = False

    def __init__(
        self,
        input_file_list,
        output_dir,
        file_number_string,
        zero_point,
        f_wcs_path,
        w_log,
        save_batch=-1,
        id_obj_min=-1,
        id_obj_max=-1,
        bkg_sub=True,
        centroid_source="wcs",
        blend_handling="noisefill",
        dilate_neighbour=1,
        metacal_psf=METACAL_PSF,
        metacal_noise=METACAL_NOISE,
        defect_weighting=DEFECT_WEIGHTING,
        defect_fill=DEFECT_FILL,
        weight_source=WEIGHT_SOURCE,
        backend=NGMIX_BACKEND,
        seed_box_rank=SEED_BOX_RANK,
        hsc_z_path=None,
        exposures=None,
        sed=None,
    ):

        # Per-image detection cuts its stamps from the exposures and reads
        # only the tile catalogue; ``sed`` is its objects' colours.
        per_image_detection = exposures is not None
        self._exposures = exposures
        self._sed = sed

        # Base count = catalogue + vignets, excluding the f_wcs headers (passed
        # separately). One fewer when the background vignet is absent
        # (``bkg_sub=False``, image sims). An extra trailing slot may carry the
        # optional background-rms vignet (#779), so both counts are valid.
        n_base = 6 if bkg_sub else 5
        if not per_image_detection and len(input_file_list) not in {n_base, n_base + 1}:
            raise IndexError(
                f"Input file list has length {len(input_file_list)},"
                + f" required is {n_base} or {n_base + 1}"
            )

        if blend_handling not in BLEND_HANDLINGS:
            raise ValueError(
                f"Unknown BLEND_HANDLING '{blend_handling}'; expected one of"
                + f" {BLEND_HANDLINGS}"
            )

        if defect_weighting not in DEFECT_WEIGHTINGS:
            raise ValueError(
                f"Unknown DEFECT_WEIGHTING '{defect_weighting}'; expected one"
                + f" of {DEFECT_WEIGHTINGS}"
            )

        if defect_fill not in DEFECT_FILLS:
            raise ValueError(
                f"Unknown DEFECT_FILL '{defect_fill}'; expected one of"
                + f" {DEFECT_FILLS}"
            )

        if weight_source not in WEIGHT_SOURCES:
            raise ValueError(
                f"Unknown WEIGHT_SOURCE '{weight_source}'; expected one of"
                + f" {WEIGHT_SOURCES}"
            )

        if metacal_noise not in METACAL_NOISES:
            raise ValueError(
                f"Unknown METACAL_NOISE '{metacal_noise}'; expected one of"
                + f" {METACAL_NOISES}"
            )

        if metacal_psf not in METACAL_PSFS:
            raise ValueError(
                f"Unknown METACAL_PSF '{metacal_psf}'; expected one of"
                + f" {METACAL_PSFS}"
            )

        if backend not in NGMIX_BACKENDS:
            raise ValueError(
                f"Unknown NGMIX_BACKEND '{backend}'; expected one of"
                + f" {NGMIX_BACKENDS}"
            )
        backend = resolve_ngmix_backend(backend)
        if backend == "numba" and metacal_psf != "fitgauss":
            raise ValueError(
                "NGMIX_BACKEND = numba implements METACAL_PSF = fitgauss"
                + f" only, not '{metacal_psf}'"
            )
        if hsc_z_path is not None and backend not in ("numba", "jax"):
            raise ValueError(
                f"the HSC z band needs NGMIX_BACKEND = numba or jax, not {backend}"
            )

        if per_image_detection and (
            backend not in ("numba", "jax") or metacal_noise != "fusion"
        ):
            raise ValueError(
                "PER_IMAGE_DETECTION needs NGMIX_BACKEND = numba or jax and"
                + f" METACAL_NOISE = fusion, not {backend} and {metacal_noise}"
            )
        if per_image_detection:
            blend_handling = "none"

        self._tile_cat_path = input_file_list[0]
        self._vignet_cat = None
        if not per_image_detection:
            bkg_path = input_file_list[2] if bkg_sub else None
            self._vignet_cat = Vignet(
                input_file_list[1],
                bkg_path,
                *input_file_list[n_base - 3:n_base],
                f_wcs_path,
                input_file_list[n_base]
                if len(input_file_list) == n_base + 1 else None,
            )

        self._output_dir = output_dir
        self._file_number_string = file_number_string

        self._zero_point = zero_point

        self._f_wcs_path = f_wcs_path

        self._save_batch = save_batch
        self._id_obj_min = id_obj_min
        self._id_obj_max = id_obj_max
        self._bkg_sub = bkg_sub
        self._centroid_source = centroid_source
        self._blend_handling = blend_handling
        self._dilate_neighbour = dilate_neighbour
        self._metacal_psf = metacal_psf
        self._metacal_noise = metacal_noise
        self._defect_weighting = defect_weighting
        self._defect_fill = defect_fill
        self._weight_source = weight_source
        self._backend = backend
        self._seed_box_rank = seed_box_rank
        self._hsc_z_path = hsc_z_path
        self._per_image = per_image_detection

        self._w_log = w_log

        self._w_log.info(
            'Per-object RNG seeded from sky position (ngmix#796): results are'
            ' invariant to how the tile is split into object chunks'
        )

    @classmethod
    def MegaCamFlip(self, vign, ccd_nb):
        """Flip for MegaCam.

        MegaPipe has CCDs that are upside down. This function flips the
        postage stamps in these CCDs. TO DO: This will give incorrect results
        when used with THELI ccds.  Fix this.

        Parameters
        ----------
        vign : numpy.ndarray
            Array containing the postage stamp to flip
        ccd_nb : int
            ID of the CCD containing the postage stamp

        Returns
        -------
        numpy.ndarray
            The flipped postage stamp

        """
        if ccd_nb < 18 or ccd_nb in [36, 37]:
            # swap x axis so origin is on top-right
            return np.rot90(vign, k=2)
        else:
            # swap y axis so origin is on bottom-left
            return vign

    def compile_results(self, results):
        """Compile Results.

        Prepare the results of NGMIX before saving. TO DO: add snr_r and T_r
        This needs to be updated
        Parameters
        ----------
        results : dict
            Results of NGMIX metacal

        Returns
        -------
        dict
            Compiled results ready to be written to a file.

            Two PSF column families — each carrying ellipticity *and* size,
            for *different* PSFs (shapepipe#749). See the function docstrings
            for what each family IS:

            * ``*_psf_orig`` (``g1``/``g2`` + ``*_err``, ``T``) — the original
              image PSF, fit by :func:`average_original_psf`.
            * ``*_psf_reconv`` — the metacal reconvolution kernel, fit by
              :func:`average_multiepoch_psf`.

        Raises
        ------
        KeyError
            If SNR key not found

        """
        # Column layout (HDU names and per-type columns) lives in
        # empty_metacal_output, shared with the runner's all-empty-store
        # guards so every zero-object catalogue has the identical shape.
        hsc_z = self._hsc_z_path is not None
        output_dict = empty_metacal_output(
            hsc_z=hsc_z, per_image=self._per_image
        )
        names = list(output_dict.keys())
        for idx in range(len(results)):
            # Object-level quality columns, derived from the same per-type
            # flags as the ``flags`` column below (see get_type_flags).
            mcal_flags = get_mcal_flags(results[idx])
            mcal_types_fail = get_mcal_types_fail(results[idx])
            for name in names:
                fit = results[idx].get(name, {})
                flags = get_type_flags(fit)

                # ngmix 2.x does not raise on fit failure: after ntry the
                # result keeps flags != 0 and carries none of the
                # measurement keys (g, g_cov, T, T_err, flux, flux_err,
                # s2n). NaN-fill those (and an absent type) so failed types
                # are recorded with their flags instead of crashing the tile
                # on a KeyError.
                flux = fit.get("flux", np.nan)
                flux_err = fit.get("flux_err", np.nan)
                # A joint r + z fit carries one flux per band.
                flux_z = flux_err_z = np.nan
                if np.ndim(flux) > 0:
                    flux, flux_z = flux
                    flux_err, flux_err_z = flux_err
                g = np.asarray(fit.get("g", (np.nan, np.nan)))
                g_cov = np.asarray(
                    fit.get("g_cov", np.full((2, 2), np.nan))
                )
                T_gal = fit.get("T", np.nan)
                T_gal_err = fit.get("T_err", np.nan)

                mag = -2.5 * np.log10(flux) + self._zero_point
                mag_err = np.abs(-2.5 * flux_err / (flux * np.log(10)))

                output_dict[name]["id"].append(results[idx]["obj_id"])
                output_dict[name]["n_epoch_model"].append(
                    results[idx]["n_epoch_model"]
                )
                output_dict[name]["n_epoch_failed"].append(
                    results[idx]["n_epoch_failed"]
                )
                output_dict[name]["mcal_types_fail"].append(mcal_types_fail)
                # Per-object blend flag (see process()); replicated across all
                # shear types like id / n_epoch_model / mcal_types_fail.
                output_dict[name]["neighbour_flag"].append(
                    results[idx]["neighbour_flag"]
                )
                # Defect diagnostics (Postage_stamp.record_defects), likewise
                # object-level and replicated.
                for key in (
                    "n_epoch_interp", "min_dist_interp", "min_dist_noisefill",
                    "imaflags_iso", "n_epoch_interp_iso"
                ):
                    output_dict[name][key].append(results[idx][key])
                # ngmix 2.x reports the solver's function-evaluation count
                # (nfev, ~tens-hundreds; -1 on some failures), not the v1
                # 1-5 retry count, so the column is named accordingly. Fits
                # that fail before nfev is ever set (e.g. the NaN-filled
                # branch above) fall back to the same -1 sentinel, keeping
                # the column int64 (FITS 'K') across every batch: nfev_fit
                # is int64 with -1 meaning failed/absent.
                output_dict[name]["nfev_fit"].append(
                    fit.get("nfev", -1)
                )
                # The two PSF families are object-level (one value per
                # object, not per shear type) and self-named: every key
                # below is copied straight through from compile-loop input to
                # output, so the column name *is* the value's provenance.
                #   *_psf_orig   = original image PSF (average_original_psf)
                #   *_psf_reconv = reconvolution kernel (average_multiepoch_psf)
                for psf_key in (
                    'g1_psf_orig', 'g2_psf_orig',
                    'g1_err_psf_orig', 'g2_err_psf_orig',
                    'T_psf_orig', 'T_err_psf_orig',
                    'g1_psf_reconv', 'g2_psf_reconv',
                    'g1_err_psf_reconv', 'g2_err_psf_reconv',
                    'T_psf_reconv', 'T_err_psf_reconv',
                ):
                    output_dict[name][psf_key].append(results[idx][psf_key])

                output_dict[name]["g1"].append(g[0])
                output_dict[name]["g2"].append(g[1])
                output_dict[name]["g1_err"].append(np.sqrt(g_cov[0, 0]))
                output_dict[name]["g2_err"].append(np.sqrt(g_cov[1, 1]))
                output_dict[name]["T"].append(T_gal)
                output_dict[name]["T_err"].append(T_gal_err)
                output_dict[name]["flux"].append(flux)
                output_dict[name]["flux_err"].append(flux_err)
                output_dict[name]["mag"].append(mag)
                output_dict[name]["mag_err"].append(mag_err)

                if "s2n" in fit:
                    output_dict[name]["s2n"].append(fit["s2n"])
                elif "s2n_r" in fit:
                    output_dict[name]["s2n"].append(fit["s2n_r"])
                elif flags != 0:
                    output_dict[name]["s2n"].append(np.nan)
                else:
                    raise KeyError("No SNR key (s2n, s2n_r) found in results")

                output_dict[name]["flags"].append(flags)
                output_dict[name]["mcal_flags"].append(mcal_flags)

                if self._per_image:
                    per_image_entries(
                        output_dict[name], fit, results[idx]
                    )

                if hsc_z:
                    output_dict[name]["flux_z"].append(flux_z)
                    output_dict[name]["flux_err_z"].append(flux_err_z)
                    output_dict[name]["hsc_z"].append(fit.get("hsc_z", 0))
                    output_dict[name]["s2n_r"].append(
                        fit.get("s2n_r", fit.get("s2n", np.nan))
                    )
                    for key in HSC_Z_COLUMNS[4:]:
                        output_dict[name][key].append(results[idx][key])

        return output_dict

    def get_output_path(self, directory):
        """Get Output Path.

        Return path of output ngmix catalogue file.

        Parameters
        ----------
        directoy: str
            directory name

        Returns
        -------
        str
            output path

        """
        return f"{directory}/ngmix{self._file_number_string}.fits"


    def save_results(self, output_dict):
        """Save Results.

        Save the results into a FITS file.

        Parameters
        ----------
        output_dict: dict
            Dictionary containing the results

        """
        n_hdu = len(output_dict.keys())
        if n_hdu != 5:
            raise IndexError(
                f"FITS output file data has {n_hdu} HDUs,"
                + " expected are 5"
            )

        output_name = self.get_output_path(self._output_dir)
        if not os.path.exists(output_name):
            write_ngmix_fits(output_name, output_dict)
            return

        with fits.open(output_name, mode='update') as hdul:

            # Iterate through HDUs (assuming they are Binary Table HDUs with data)
            for idx, hdu in enumerate(hdul):
                if isinstance(hdu, fits.BinTableHDU):  # Check for table data

                    # HDU extension name
                    ext_name = hdu.name.lower()
                    if ext_name not in output_dict:
                        raise ValueError(
                            f"HDU extension {ext_name} from existing FITS"
                            + " file not found in data"
                        )

                    # Existing data
                    existing_data = hdu.data
                    existing_dtype = hdu.data.dtype

                    # New data
                    new_data = output_dict[ext_name]

                    # Verify that all column names in existing_data exist
                    # in new_data_dict
                    if not all(
                        colname in new_data
                        for colname in existing_dtype.names
                    ):
                        raise ValueError(
                            "Mismatch between existing columns"
                            + f" ({existing_dtype.names}) and new data"
                            + f" columns ({list(new_data)})."
                        )

                    # New data to be appended
                    structured_data = np.zeros(
                        len(next(iter(new_data.values()))),
                        dtype=existing_data.dtype,
                    )
                    for colname in existing_data.dtype.names:
                        structured_data[colname] = new_data[colname]

                    # Combine existing and new data
                    updated_data = np.append(existing_data, structured_data)

                    # Update the data in the HDU
                    hdu.data = updated_data

            # Save changes to the FITS file
            hdul.flush()

    @classmethod
    def check_key(self, expccd_name_tmp, vign_cat, vignet_path):
        if expccd_name_tmp not in vign_cat:
            raise KeyError(
                f"Key '{expccd_name_tmp}' (exposure CCD ID from PSF postage stamp list)"
                + " not found in postage stamp database"
                + f" file '{vignet_path}'"
            )

    def _check_central_seg_label(self, seg, obj_id):
        """Cross-check the seg stamp's centre pixel against the object's NUMBER.

        The authoritative central label is ``obj_id`` (the SExtractor NUMBER);
        this checks the tile catalogue's label integrity. Two outcomes:

        * The seg stamp does not contain ``obj_id`` anywhere — the object's own
          footprint fell outside the cutout (bad centroid / dropped detection),
          so uberseg has no central object to keep. Raise; the per-object
          ``try/except`` in :meth:`process` drops it, loud in the log.
        * The centre-pixel label is nonzero and ``!= obj_id`` — the tile
          barycentre lies on a neighbour. Log this diagnostic and proceed;
          native-grid masks use the target's NUMBER, not the centre label.

        Parameters
        ----------
        seg : numpy.ndarray
            Coadd segmentation stamp for this object (integer labels).
        obj_id : int
            The object's SExtractor NUMBER — the authoritative central label.
        """
        if not np.any(seg == obj_id):
            raise ValueError(
                f"seg stamp for object NUMBER={obj_id} contains that label"
                + " nowhere; the object's footprint fell outside the cutout"
                + " (bad centroid / registration). Cannot define the central"
                + " object for uberseg."
            )
        cy, cx = seg.shape[0] // 2, seg.shape[1] // 2
        centre_label = int(seg[cy, cx])
        if centre_label != 0 and centre_label != obj_id:
            self._w_log.info(
                f"uberseg: object NUMBER={obj_id} but seg centre pixel carries"
                + f" label {centre_label}; the tile barycentre lies on a"
                + " neighbour. Proceeding with the authoritative NUMBER."
            )

    def log_mean_ellipticity(self):
        """Log mean ellipticity from NOSHEAR HDU to the run log.

        Reports <e1>, <e2> with standard errors for all objects and for
        objects passing diagnostic cuts (flags==0, mcal_flags==0,
        10 <= SNR <= 500, T/T_psf_reconv >= 0.5).

        @sc [label:schema] mean-ellipticity-reconvolution-psf
        Use the reconvolution PSF family, as sp_validation.calibration.metacal
        does in _read_data_ngmix and _masking_gal for its relative-size cut.
        This summary only reads the catalogue; it does not select saved rows.
        """
        output_path = self.get_output_path(self._output_dir)
        try:
            with fits.open(output_path) as hdul:
                d = hdul['NOSHEAR'].data
                g1 = d['g1'].astype(float)
                g2 = d['g2'].astype(float)
                flags = d['flags']
                mcal_flags = d['mcal_flags']
                s2n = d['s2n'].astype(float)
                T = d['T'].astype(float)
                Tpsf = d['T_psf_reconv'].astype(float)
        except Exception as e:
            self._w_log.warning(f"Could not compute mean ellipticity: {e}")
            return

        n_total = len(g1)
        if n_total == 0:
            self._w_log.info("Mean ellipticity: no objects in output catalogue")
            return

        def _log_stats(g1_sel, g2_sel, label):
            n = len(g1_sel)
            if n == 0:
                self._w_log.info(f"  {label}: 0 objects")
                return
            mean_g1 = g1_sel.mean()
            mean_g2 = g2_sel.mean()
            err_g1 = g1_sel.std() / np.sqrt(n)
            err_g2 = g2_sel.std() / np.sqrt(n)
            self._w_log.info(
                f"  {label} (N={n}):"
                f"  <e1> = {mean_g1:+.4e} +/- {err_g1:.4e},"
                f"  <e2> = {mean_g2:+.4e} +/- {err_g2:.4e}"
            )

        self._w_log.info(f"Mean ellipticity (NOSHEAR, N_total={n_total}):")
        _log_stats(g1, g2, "no cuts")

        with np.errstate(invalid='ignore'):
            mask = (
                (flags == 0)
                & (mcal_flags == 0)
                & (s2n >= 10.0)
                & (s2n <= 500.0)
                & (T / Tpsf >= 0.5)
            )
        _log_stats(g1[mask], g2[mask], "SNR in [10, 500], T/T_psf_reconv >= 0.5")

    def process(self):
        """Process.

        Funcion to processs NGMIX.
        organizes object cutouts from detection catalog in image, 
        weight, and flag files
        per object: 
            gathers wcs and psf info from exposures
            background subtracts (make this an option)
            scales by relative zeropoints
            runs metacal convolutions and ngmix fitting
        Returns
        -------
        dict
            Dictionary containing the NGMIX metacal results

        Raises
        ------
        ValueError
            If ``centroid_source == "wcs"`` and the vignette catalogue
            carries no coadd-centroid OFFSET (see
            :func:`check_wcs_centroid_offset`).

        @sc [decision:shape_measurement.fit_initialisation,decision:shape_measurement.ngmix_seed_mode]
        """
        tile_cat = Tile_cat(
            self._tile_cat_path,
            self._id_obj_min,
            self._id_obj_max,
            # per-image detection's chunks are ranges of patches, not of rows
            seg=not self._per_image,
        )
        if not self._seed_box_rank:
            tile_cat.box_rank = np.zeros(len(tile_cat.obj_id), dtype=int)
        vignet_cat = self._vignet_cat

        # Fail before the per-object loop, whose try/except would otherwise
        # drop every object one by one (shapepipe#776).
        if self._blend_handling in ("uberseg", "uberseg_noisefill") and tile_cat.seg is None:
            raise ValueError(
                "BLEND_HANDLING = uberseg needs the tile catalogue's"
                + f" SEG_VIGNET column, which {self._tile_cat_path} lacks;"
                + " write it at tile detection (SEG_VIGNET = True)."
            )
        if tile_cat.seg is None and not self._per_image:
            self._w_log.warning(
                f"{self._tile_cat_path} has no SEG_VIGNET column:"
                + " catalogue-level neighbour_flag is unknown (written 0)."
            )

        if not self._per_image:
            check_wcs_centroid_offset(
                self._centroid_source, tile_cat, vignet_cat.gal_vign_cat
            )

        n_hsc_z = 0

        final_res = []
        # Directory for the per-epoch refit catalogue; unset, no refits.
        single_epoch_dir = os.environ.get("SP_SINGLE_EPOCH_DIR")
        # A second set of refits with this noise correction, written to the
        # directory's subdirectory of that name.
        second_noise = os.environ.get("SP_SINGLE_EPOCH_METACAL_NOISE")
        # (backend, directory, rows) of each set of refits.
        single_epoch_sets = []
        if self._per_image and single_epoch_dir:
            raise ValueError(
                "SP_SINGLE_EPOCH_DIR refits the tile's rows; per-image"
                + " detection has none to refit"
            )
        n_ngmix_fail = 0
        n_fitted = 0
        n_flagged = 0
        count_batch = 0
        tally = Counter()
        saved_batch_cumul = 0

        def fit_and_record(jobs):
            """Fit queued objects with the backend and record their results."""
            nonlocal n_ngmix_fail, n_fitted, n_flagged, count_batch
            nonlocal saved_batch_cumul, final_res, n_hsc_z
            results = backend.fit(jobs)
            fitted = []
            for job, result in zip(jobs, results):
                obj_id, i_tile, stamp = job.obj_id, job.i_tile, job.stamp
                # Epochs build_observations dropped (failed-epoch-dropped).
                tally["failed"] += len(stamp.epoch_failures)
                for epoch_name, err in stamp.epoch_failures:
                    self._w_log.warning(
                        f"ngmix: tile {self._file_number_string} object"
                        + f" {obj_id} epoch {epoch_name} dropped:"
                        + f" {type(err).__name__}: {err}"
                    )
                if self._hsc_z_path is not None and stamp.z_failure is not None:
                    self._w_log.info(
                        f"ngmix: joint r + z fit failed for object ID={obj_id}"
                        + f" ({type(stamp.z_failure).__name__}:"
                        + f" {stamp.z_failure}); refitted on r"
                    )
                if isinstance(result, Exception):
                    self._w_log.info(
                        f'ngmix failed for object ID={obj_id}.'
                        + f'\nMessage: {result}'
                    )
                    n_ngmix_fail += 1
                    continue
                if isinstance(result, PerImageResult):
                    psf_res, psf_orig_res = result.reconv, result.orig
                    rows = [
                        dict(row, ra_stamp=stamp.ra[0], dec_stamp=stamp.dec[0])
                        for row in result.rows
                    ]
                else:
                    res, psf_res, psf_orig_res = result
                    rows = [res]
                n_fitted += 1
                fitted.append(job)
                if rows and all(get_mcal_flags(r) != 0 for r in rows):
                    n_flagged += 1
                for res in rows:
                    res['obj_id'] = obj_id
                    # Neighbour flag: does the coadd seg stamp hold any non-central,
                    # non-zero label? Systematics-test hook (shapepipe#776); computed
                    # from the raw coadd seg, 0 when the seg is absent, -1 for a
                    # row of per-image detection, which has no tile footprint.
                    res['neighbour_flag'] = (
                        -1 if self._per_image else int(
                            getattr(tile_cat, "seg", None) is not None
                            and seg_has_neighbour(tile_cat.seg[i_tile], obj_id)
                        )
                    )
                    # epochs that survived the PSF fit and entered the model,
                    # not the number of epochs submitted (v1 contract)
                    res['n_epoch_model'] = psf_res['n_epoch']
                    res['n_epoch_failed'] = len(stamp.epoch_failures)
                    res.update(stamp.defect_diagnostics())
                    # Two distinct PSF families (shapepipe#749), each carrying its own
                    # ellipticity AND size: the metacal reconvolution kernel (psf_res)
                    # and the original image PSF (psf_orig_res). Tag both into res from
                    # ONE template so the families stay symmetric — same quantities,
                    # parallel ``*_psf_{family}`` names — and cannot drift apart by a
                    # hand-edit to one and not the other.
                    for family, psf in (("reconv", psf_res), ("orig", psf_orig_res)):
                        res[f"g1_psf_{family}"] = psf["g_psf"][0]
                        res[f"g2_psf_{family}"] = psf["g_psf"][1]
                        res[f"g1_err_psf_{family}"] = psf["g_psf_err"][0]
                        res[f"g2_err_psf_{family}"] = psf["g_psf_err"][1]
                        res[f"T_psf_{family}"] = psf["T_psf"]
                        res[f"T_err_psf_{family}"] = psf["T_psf_err"]
                    if self._hsc_z_path is not None:
                        psf_z = stamp.z_psf
                        n_hsc_z += res.get("noshear", {}).get("hsc_z", 0)
                        for family in ("reconv", "orig"):
                            psf = psf_z[family] if psf_z is not None else None
                            g_psf = psf["g_psf"] if psf else (np.nan, np.nan)
                            res[f"g1_psf_{family}_z"] = g_psf[0]
                            res[f"g2_psf_{family}_z"] = g_psf[1]
                            res[f"T_psf_{family}_z"] = (
                                psf["T_psf"] if psf else np.nan
                            )
                    final_res.append(res)
                    count_batch += 1

                    if self._save_batch > 0 and count_batch == self._save_batch:
                        res_dict = self.compile_results(final_res)
                        self.save_results(res_dict)
                        saved_batch_cumul += count_batch
                        self._w_log.info(
                            f"Batch-saved {count_batch} rows,"
                            + f" cumul={saved_batch_cumul}"
                        )
                        final_res = []
                        count_batch = 0

            for epoch_backend, _, epoch_rows in single_epoch_sets:
                for rows in epoch_backend.single_epoch(fitted):
                    epoch_rows.extend(rows)

        # A batched backend fits one batch in a worker thread while this loop
        # prepares the next (the fit mostly waits on the device); batches are
        # recorded in order, so the output is as if fitted inline.
        inflight = None

        def finish(jobs):
            nonlocal inflight
            if backend.batch_size == 1:
                fit_and_record(jobs)
                return
            if inflight is not None:
                inflight.result()
            inflight = worker.submit(fit_and_record, jobs)

        fit_options = dict(
            centroid_source=self._centroid_source,
            blend_handling=self._blend_handling,
            dilate_neighbour=self._dilate_neighbour,
            metacal_psf=self._metacal_psf,
            metacal_noise=self._metacal_noise,
            defect_weighting=self._defect_weighting,
            defect_fill=self._defect_fill,
            weight_source=self._weight_source,
        )
        backend = make_backend(
            self._backend, per_image=self._per_image, **fit_options
        )
        if single_epoch_dir:
            single_epoch_sets.append((backend, single_epoch_dir, []))
            if second_noise:
                self._w_log.info(f"second single-epoch set: {second_noise}")
                single_epoch_sets.append((
                    make_backend(
                        self._backend,
                        **{**fit_options, "metacal_noise": second_noise},
                    ),
                    os.path.join(single_epoch_dir, second_noise), [],
                ))
        worker = ThreadPoolExecutor(1)
        pending = []
        jobs = (
            self._patch_jobs(tile_cat, backend, tally) if self._per_image
            else self._tile_jobs(tile_cat, vignet_cat, tally)
        )
        for job in jobs:
            pending.append(job)
            if len(pending) >= backend.batch_size:
                finish(pending)
                pending = []
        finish(pending)
        if inflight is not None:
            inflight.result()
        worker.shutdown()

        self._w_log.info(
            f"ngmix loop finished: {tally['iterated']} iterated,"
            + f" {tally['empty_cat']} empty catalog,"
            + f" {tally['no_epoch']} no valid epoch,"
            + f" {n_ngmix_fail} fit failed,"
            + f" {n_fitted} fitted"
        )

        self._w_log.info(
            "epoch cuts:"
            + f" considered={tally['considered']}"
            + f" masked_fraction={tally['masked_fraction']}"
            + f" footprint_defect={tally['footprint_defect']}"
            + f" failed={tally['failed']}"
            + f" objects_emptied={tally['emptied']}"
        )
        log_run_health(self._w_log, tally['iterated'], n_fitted, n_flagged)
        if self._hsc_z_path is not None:
            self._w_log.info(
                f"HSC z band: {n_hsc_z} unsheared fits joint with z,"
                + f" of {n_fitted} fitted objects"
            )

        if not self._per_image:
            vignet_cat.close()

        # Put all results together
        res_dict = self.compile_results(final_res)

        # Save results
        self.save_results(res_dict)

        # Log mean ellipticity statistics
        self.log_mean_ellipticity()

        for _, epoch_dir, epoch_rows in single_epoch_sets:
            os.makedirs(epoch_dir, exist_ok=True)
            write_single_epoch(
                f"{epoch_dir}/ngmix_1ep{self._file_number_string}"
                + f"_{self._id_obj_min}.fits",
                epoch_rows,
            )

    def _open_hsc_z(self, ra, dec):
        """The tile's :class:`HscZBand` around these positions, ``None`` without one."""
        if self._hsc_z_path is None:
            return None
        if not os.path.exists(self._hsc_z_path):
            self._w_log.info(
                f"HSC z band: no coadd at {self._hsc_z_path};"
                + " every object fitted on its epochs alone"
            )
            return None
        hsc_z = HscZBand(self._hsc_z_path, self._tile_cat_path, ra, dec)
        self._w_log.info(
            f"HSC z band: {self._hsc_z_path}, galaxy-calibrated"
            + f" offset ({hsc_z.offset.dra_arcsec * 1e3:+.1f},"
            + f" {hsc_z.offset.ddec_arcsec * 1e3:+.1f}) mas from"
            + f" {hsc_z.offset.n_matched} galaxies"
        )
        return hsc_z

    def _tile_jobs(self, tile_cat, vignet_cat, tally):
        """An :class:`ObjectJob` for each tile row of this chunk with an epoch.

        ``tally`` counts the rows seen (``iterated``), those without vignets
        (``empty_cat``) or left without epochs by the cuts (``no_epoch``,
        ``emptied``), and the epochs each cut drops.
        """
        rows = chunk_rows(len(tile_cat.obj_id), self._id_obj_min, self._id_obj_max)
        z_stamps = repeat(None)
        if self._hsc_z_path is not None:
            sky = [a[rows.start:rows.stop] for a in (tile_cat.ra, tile_cat.dec)]
            hsc_z = self._open_hsc_z(*sky)
            if hsc_z is not None:
                z_stamps = hsc_z.stamps(*sky)
        for i_tile, z in zip(rows, z_stamps):
            obj_id = tile_cat.obj_id[i_tile]
            tally["iterated"] += 1

            # Skip objects with no multi-epoch PSF or vignet data.
            # Read each store once here and pass the dicts down: every
            # sqlitedict access unpickles the object's whole all-epoch dict.
            psf_obj = vignet_cat.psf_vign_cat[str(obj_id)]
            # Avoid allocating galaxy stamp arrays when there is no PSF coverage.
            if psf_obj == 'empty' or not psf_obj:
                tally["empty_cat"] += 1
                continue
            gal_obj = vignet_cat.gal_vign_cat[str(obj_id)]
            if gal_obj == 'empty' or not gal_obj:
                tally["empty_cat"] += 1
                continue

            stamp = prepare_postage_stamps(
                vignet_cat,
                obj_id,
                i_tile,
                tile_cat,
                self._bkg_sub,
                psf_obj,
                gal_obj,
                blend_handling=self._blend_handling,
                defect_fill=self._defect_fill,
                weight_source=self._weight_source,
            )
            tally.update(stamp.epoch_cuts)

            if len(stamp.gals) == 0:
                tally["no_epoch"] += 1
                tally["emptied"] += stamp.epoch_cuts["considered"] > 0
                continue

            # The central object's segmentation label IS its SExtractor
            # NUMBER (obj_id): seg labels are the NUMBERs of the same SE run
            # that produced the tile catalogue, so obj_id is authoritative
            # and is used for both the uberseg mask and the neighbour flag.
            # NUMBER defines the target even if its tile-stamp centre
            # falls on sky or a neighbour. The central label is diagnostic.
            if self._blend_handling in ("uberseg", "uberseg_noisefill"):
                self._check_central_seg_label(tile_cat.seg[i_tile], obj_id)
            if z is not None:
                stamp.z = z_with_footprints(z, stamp, obj_id)
            yield ObjectJob(obj_id, i_tile, stamp, *object_prior(stamp))

    def _patch_jobs(self, tile_cat, backend, tally):
        """An :class:`ObjectJob` for each stamp that per-image detection fits.

        Searches this chunk's patches of the tile's grid, groups detections
        within :data:`.exposures.DOUBLE` across all five images into one stamp
        per galaxy, and cuts a stamp at each group's mean position. A job takes
        the ``NUMBER`` of the nearest tile object, whose photometry stands
        beside its shapes in the final catalogue and whose colour its PSF
        takes; nothing else of the tile's detection enters.

        @sc [decision:detection.per_image_detection]
        """
        grid = PatchGrid(self._file_number_string)
        if len(tile_cat.obj_id) == 0:
            return
        objects = cKDTree(grid.plane(tile_cat.ra, tile_cat.dec))
        patches = chunk_rows(N_PATCHES, self._id_obj_min, self._id_obj_max)
        hsc_z = self._open_hsc_z(*grid.sky(grid.xy[patches]))
        for start in range(0, len(patches), PATCH_BATCH):
            batch = patches[start:start + PATCH_BATCH]
            ra, dec = grid.sky(grid.xy[batch])
            stamps = self._exposures.stamps(ra, dec, PATCH_SIZE, margin=PATCH_MARGIN)
            tally["iterated"] += len(batch)
            seen = [k for k, stamp in enumerate(stamps) if stamp.gals]
            tally["no_epoch"] += len(batch) - len(seen)

            def owner(k):
                return lambda uv: grid.owns(
                    batch[k], grid.plane(*offset_sky(ra[k], dec[k], *uv.T))
                )

            found = backend.detect([stamps[k] for k in seen], [owner(k) for k in seen])
            items = []
            for k, rows in zip(seen, found):
                for name, err in stamps[k].epoch_failures:
                    self._w_log.warning(
                        f"ngmix: tile {self._file_number_string} patch"
                        + f" {batch[k]} epoch {name} dropped:"
                        + f" {type(err).__name__}: {err}"
                    )
                if isinstance(rows, Exception):
                    self._w_log.warning(
                        f"ngmix: tile {self._file_number_string} patch"
                        + f" {batch[k]} not searched:"
                        + f" {type(rows).__name__}: {rows}"
                    )
                    tally["no_epoch"] += 1
                    continue
                for row in rows:
                    items.append((row, offset_sky(ra[k], dec[k], *row["sky"])))
            if not items:
                continue
            pts = grid.plane(
                [sky[0] for _, sky in items], [sky[1] for _, sky in items]
            )
            groups = _group_detections(pts, DOUBLE)
            xy = np.array([pts[g].mean(axis=0) for g in groups])
            ra_s, dec_s = grid.sky(xy)
            _, nearest = objects.query(xy)
            sed = self._sed and {k: v[nearest] for k, v in self._sed.items()}
            fitted = self._exposures.stamps(ra_s, dec_s, STAMP_SIZE, sed=sed)
            z_stamps = repeat(None) if hsc_z is None else hsc_z.stamps(
                ra_s, dec_s,
                noise=lambda r, c: self._exposures.noise_at("z", r, c, STAMP_SIZE),
            )
            for idx_group, stamp, z, i_tile, ra0, dec0 in zip(
                groups, fitted, z_stamps, nearest, ra_s, dec_s
            ):
                if not stamp.gals:
                    tally["no_epoch"] += 1
                    continue
                tally["considered"] += len(stamp.gals) + len(stamp.epoch_failures)
                stamp.z = z
                for planes in zip(stamp.weights, stamp.flags, stamp.bkg_rms):
                    defect = defect_mask(*planes, weight_source=self._weight_source)
                    stamp.record_defects(defect, interpolated_defects(
                        defect, None, self._blend_handling, self._defect_fill,
                        planes[1],
                    ))
                # No tile footprint says which defects touch the galaxy.
                stamp.imaflags_iso = stamp.n_epoch_interp_iso = -1
                rows = [items[i] for i in idx_group]
                for row, sky in rows:
                    place(row, *sky_offset(ra0, dec0, *sky))
                prior, rng = object_prior(stamp)
                # Only the epochs a fit uses count in its PSF and epoch columns.
                stamp.keep_epochs(set().union(*(row["epochs"] for row, _ in rows)))
                if not stamp.gals:
                    tally["no_epoch"] += 1
                    continue
                yield ObjectJob(
                    tile_cat.obj_id[i_tile], i_tile, stamp, prior, rng,
                    [row for row, _ in rows],
                )


def _group_detections(pts, radius, max_offset=1.0):
    """Group tangent-plane positions ``pts`` [arcsec] into one stamp per galaxy.

    Detections linked by steps shorter than ``radius`` form a group, whichever
    of the five images they come from. A group that reaches farther than
    ``max_offset`` from its mean is split into half-arcsecond cells.

    Returns
    -------
    list of numpy.ndarray
        The indices of each group's positions.
    """
    pairs = cKDTree(pts).query_pairs(radius, output_type="ndarray")
    links = coo_array((np.ones(len(pairs)), pairs.T), shape=(len(pts), len(pts)))
    n_group, label = connected_components(links, directed=False)
    groups = []
    for k in range(n_group):
        group = np.nonzero(label == k)[0]
        if np.hypot(*(pts[group] - pts[group].mean(axis=0)).T).max() <= max_offset:
            groups.append(group)
            continue
        _, cell = np.unique(np.rint(2 * pts[group]), axis=0, return_inverse=True)
        groups += [group[cell.ravel() == c] for c in range(cell.max() + 1)]
    return groups


def prepare_postage_stamps(
    vignet,
    obj_id,
    i_tile,
    tile_cat,
    bkg_sub=True,
    psf_obj=None,
    gal_obj=None,
    blend_handling="noisefill",
    defect_fill=DEFECT_FILL,
    weight_source=WEIGHT_SOURCE,
):
    """Gather one object's epoch stamps, dropping epochs its defects spoil.

    @sc [decision:preparation.categorical_registration]
    Categorical inputs are already on each epoch's native extraction grid.

    @sc [decision:shape_measurement.footprint_defect_veto,decision:shape_measurement.epoch_masked_fraction_cut] epoch-cut-on-defect-mask
    An epoch is dropped when more than ``EPOCH_MASKED_FRACTION_CUT`` of its
    stamp lies in :func:`defect_mask`, the set :func:`prepare_ngmix_weights`
    zero-weights and fills, or when :func:`footprint_defect_vetoes` finds a
    defect on the object's ISO footprint or an unavailable footprint.
    The quarter-turn copies of interpolated pixels that ``DEFECT_WEIGHTING``
    zero-weights or interpolates are not counted.

    @sc [decision:shape_measurement.footprint_defect_veto,decision:shape_measurement.epoch_masked_fraction_cut,decision:shape_measurement.blend_handling] neighbour-footprints-are-not-defects
    Foreign nonzero segmentation footprints, sampled upstream on each
    exposure grid, are the epoch's neighbour mask (``stamp.neighbours``),
    not defects. Counting neighbours would reject blended objects.

    @sc [decision:shape_measurement.footprint_defect_veto,decision:shape_measurement.epoch_masked_fraction_cut,decision:shape_measurement.defect_fill] off-tile-pixels-are-defects
    Beyond the tile's edge the epoch holds the object's own light, cut off by
    the tile, so those pixels get zero exposure weight and join the defect
    set under every ``blend_handling``. On a 51-px stamp an object within
    about 8.5 px of the tile edge fails the masked-fraction cut.

    Parameters
    ----------
    vignet : Vignet
        Per-object vignet stores.
    obj_id : int
        Object ID (SExtractor ``NUMBER``).
    i_tile : int
        Row of the object in ``tile_cat``.
    tile_cat : Tile_cat
        Tile catalogue.
    bkg_sub : bool, optional
        Subtract the background vignet; the default is ``True``.
    psf_obj, gal_obj : dict, optional
        The object's PSF and galaxy vignet dicts, if already read.
    blend_handling : {"noisefill", "uberseg"}, optional
        The neighbour treatment :func:`prepare_ngmix_weights` will apply;
        the default is ``"noisefill"``.
    defect_fill : str, optional
        One of ``DEFECT_FILLS``, which with ``blend_handling`` decides the
        interpolated defects; the default is ``DEFECT_FILL``.
        The footprint cut is independent of the fill.
    weight_source : str, optional
        One of ``WEIGHT_SOURCES``, passed to :func:`defect_mask`. Under
        ``"exposure_weight"`` the background-RMS vignet store is not read;
        the default is ``WEIGHT_SOURCE``.

    Returns
    -------
    Postage_stamp
        The surviving epochs' stamps.
    """
    if weight_source not in WEIGHT_SOURCES:
        raise ValueError(
            f"Unknown WEIGHT_SOURCE '{weight_source}'; expected one of"
            + f" {WEIGHT_SOURCES}"
        )
    # define per-object lists of individual exposures to go into ngmix
    stamp = Postage_stamp(bkg_sub=bkg_sub)
    # Read each store's per-object dict ONCE: every sqlitedict access
    # unpickles the object's whole all-epoch dict, so keeping these out of
    # the epoch loop below saves O(n_epoch) full unpickles per store.
    if psf_obj is None:
        psf_obj = vignet.psf_vign_cat[str(obj_id)]
    if gal_obj is None:
        gal_obj = vignet.gal_vign_cat[str(obj_id)]
    bkg_obj = (
        vignet.bkg_vign_cat[str(obj_id)]
        if stamp.bkg_sub and vignet.bkg_vign_cat is not None
        else None
    )
    flag_obj = vignet.flag_vign_cat[str(obj_id)]
    weight_obj = vignet.weight_vign_cat[str(obj_id)]
    bkg_rms_obj = (
        vignet.bkg_rms_vign_cat[str(obj_id)]
        if weight_source == "bkg_rms" and vignet.bkg_rms_vign_cat is not None
        else None
    )
    #identify exposure and ccd number from psf catalog
    psf_expccd_names = list(psf_obj.keys())
    for expccd_name in psf_expccd_names:
        exp_name, ccd_n = re.split('-', expccd_name)

        gal_vign = gal_obj[expccd_name]['VIGNET']

        if np.all(gal_vign == 0):
            continue
        
        if stamp.bkg_sub:
            bkg_vign = bkg_obj[expccd_name]['VIGNET']
            gal_vign_sub_bkg = background_subtract(
                gal_vign,
                bkg_vign
            )
        else:
            gal_vign_sub_bkg = gal_vign

        # Skip epochs where sigma_mad=0 (CCD edge: mostly-zero stamp).
        # prepare_ngmix_weights divides by sig_noise; zero sigma causes NaN/inf
        # weights that corrupt GalSim's C-level FFT allocations.
        if not sigma_mad(gal_vign_sub_bkg) > 0:
            continue

        # Segmentation, neighbour and off-tile maps on this epoch's own pixel
        # grid (vignetmaker's register_categories).
        epoch = gal_obj[expccd_name]
        tile_seg = epoch["SEG_VIGNET"]
        neighbour = epoch["NEIGHBOUR"]
        off_tile = epoch["OFF_TILE"]
        flag_vign = flag_obj[expccd_name]['VIGNET']
        weight_vign = np.where(off_tile, 0, weight_obj[expccd_name]['VIGNET'])
        bkg_rms_vign = (
            bkg_rms_obj[expccd_name]['VIGNET']
            if bkg_rms_obj is not None
            else None
        )
        defect = defect_mask(
            weight_vign, flag_vign, bkg_rms_vign, weight_source=weight_source
        )
        stamp.epoch_cuts["considered"] += 1
        if defect.mean() > EPOCH_MASKED_FRACTION_CUT:
            stamp.epoch_cuts["masked_fraction"] += 1
            continue
        if footprint_defect_vetoes(defect, tile_seg, obj_id):
            stamp.epoch_cuts["footprint_defect"] += 1
            continue
        interpolated = interpolated_defects(
            defect, neighbour, blend_handling, defect_fill, flag_vign
        )
        stamp.record_defects(defect, interpolated)
        stamp.record_footprint_defects(flag_vign, interpolated, tile_seg, obj_id)

        ccd_wcs = vignet.f_wcs_file[exp_name][int(ccd_n)]

        epoch_wcs = ccd_wcs['WCS']
        galsim_wcs = ccd_wcs.get('_galsim_wcs')
        if galsim_wcs is None:
            galsim_wcs = galsim.fitswcs.AstropyWCS(wcs=epoch_wcs)
            ccd_wcs['_galsim_wcs'] = galsim_wcs
        xy_pix = np.ravel(epoch_wcs.all_world2pix(
            tile_cat.ra[i_tile], tile_cat.dec[i_tile], 1
        ))
        jacob = get_galsim_jacobian(
            galsim_wcs,
            tile_cat.ra[i_tile],
            tile_cat.dec[i_tile],
            image_pos=xy_pix,
        )

        header = parse_header(ccd_wcs['header'])

        # rescale by relative zero-points
        (
            gal_vign_scaled,
            weight_vign_scaled,
            bkg_rms_vign_scaled,
        ) = rescale_epoch_fluxes(
            gal_vign_sub_bkg,
            weight_vign,
            header,
            bkg_rms_vign,
        )

        # gather postage stamps in all of the epochs
        stamp.gals.append(gal_vign_scaled)
        stamp.psfs.append(psf_obj[expccd_name]['VIGNET'])
        stamp.weights.append(weight_vign_scaled)
        stamp.flags.append(flag_vign)
        stamp.neighbours.append(neighbour)
        stamp.bkg_rms.append(bkg_rms_vign_scaled)
        stamp.epoch_names.append(expccd_name)
        stamp.segs.append(tile_seg)
        stamp.jacobs.append(jacob)
        stamp.xy.append(xy_pix)
        # Coadd-centroid offset the stamp extractor used, propagated on the
        # galaxy vignette. Consumed only by the "wcs" centroid source (see
        # make_ngmix_observation), which raises if it is missing; the "hsm"
        # path ignores it, so read it leniently rather than coupling hsm to a
        # field it never uses.
        stamp.offsets.append(gal_obj[expccd_name].get('OFFSET'))
        # Present only when psfex_interp rendered the PSF at the object's
        # sub-pixel phase (STAMP_PHASE); absent for centred stamps.
        stamp.psf_offsets.append(psf_obj[expccd_name].get('OFFSET'))
        stamp.ra.append(tile_cat.ra[i_tile])
        stamp.dec.append(tile_cat.dec[i_tile])
        stamp.box_rank = int(tile_cat.box_rank[i_tile])
        # CCD of the first surviving epoch — Fabian's coord_list[0] convention
        # for the position seed. All epochs of one object share the ra/dec
        # above, so first-epoch CCD pins one deterministic seed stream.
        if stamp.ccd is None:
            stamp.ccd = int(ccd_n)

    return stamp

def background_subtract(gal,bkg):
    """background subtraction.
        
    Parameters
    ----------
    gal : numpy.ndarray
        galaxy image
    bkg : numpy.ndarray
        background
        
    Returns
    -------
    numpy.ndarray
        background subtracted galaxy
    @sc [decision:shape_measurement.galaxy_pixel_weights]
    """

    # background subtraction
    gal_vign_sub_bkg = gal - bkg

    return gal_vign_sub_bkg

@functools.lru_cache(maxsize=None)
def parse_header(header):
    """A CCD's FITS header from its WCS-log string, parsed once per run.

    The returned header is shared between calls; callers only read it.
    """
    return fits.Header.fromstring(header)


def rescale_epoch_fluxes(gal, weight, header, bkg_rms=None):
    """rescale epochs by relative zeropoints to be on the same flux scale
        
    Parameters
    ----------
    gal : numpy.ndarray
        background subtracted galaxy image
    weight : numpy.ndarray
        weight image
    header : 
        image header
    bkg_rms : numpy.ndarray, optional
        Background RMS image
        
    Returns
    -------
    numpy.ndarray
        rescaled galaxy image
    numpy.ndarray
        rescaled weight image
    numpy.ndarray or None
        rescaled background RMS image
    @sc [decision:shape_measurement.epoch_flux_rescaling]
    """
    Fscale = header['FSCALE']

    gal_scaled = gal * Fscale
    weight_scaled = weight * 1 / Fscale ** 2
    bkg_rms_scaled = bkg_rms * Fscale if bkg_rms is not None else None

    return gal_scaled, weight_scaled, bkg_rms_scaled

def get_galsim_jacobian(wcs, ra, dec, image_pos=None):
    """Get local wcs.
    This produces a galsim jacobian at a point.  We call it local_wcs because we convert to a ngmix object to create the jacobian later.
    TO DO: can we do this within ngmix?

    Parameters
    ----------
    wcs : astropy.wcs.WCS
        WCS object for which we want the Jacobian
    ra : float
        RA position of the center of the vignet (in degrees)
    dec : float
        Dec position of the center of the vignet (in degress)
    image_pos : sequence of float, optional
        Precomputed 1-indexed ``(x, y)`` pixel position of ``(ra, dec)`` in
        ``wcs``; avoids a redundant ``all_world2pix`` call when supplied.

    Returns
    -------
    galsim.wcs.BaseWCS.jacobian
        Jacobian of the WCS at the required position

    """
    g_wcs = (
        wcs
        if isinstance(wcs, galsim.BaseWCS)
        else galsim.fitswcs.AstropyWCS(wcs=wcs)
    )
    if image_pos is not None:
        return g_wcs.jacobian(
            image_pos=galsim.PositionD(float(image_pos[0]), float(image_pos[1]))
        )
    world_pos = galsim.CelestialCoord(
        ra=ra * galsim.angle.degrees,
        dec=dec * galsim.angle.degrees,
    )
    return g_wcs.jacobian(world_pos=world_pos)


def stamp_pixel_scale(jacobs):
    """Pixel scale (arcsec) of one object's epochs, for its centroid prior.

    Each epoch's linear scale is ``sqrt(|det J|)``: the side of a square
    pixel of the same sky area, blind to the CCD's rotation and flip. The
    object's scale is the mean over its epochs, because the centroid prior is
    one Gaussian in the sky frame those epochs share.

    Parameters
    ----------
    jacobs : list of galsim.JacobianWCS
        The object's per-epoch Jacobians, from :func:`get_galsim_jacobian`.

    Returns
    -------
    float
        Pixel scale in arcsec.

    @sc [decision:shape_measurement.fit_priors]
    """
    return float(np.mean([np.sqrt(abs(jac.pixelArea())) for jac in jacobs]))


def get_noise(gal, weight, guess, pixel_scale, thresh=1.2):
    """Get Noise.
    TO DO: modify guess, pixel scale
    Compute the sigma of the noise from an object postage stamp.
    Use a guess on the object size, ellipticity and flux to create a window
    function.

    Parameters
    ----------
    gal : numpy.ndarray
        Galaxy image
    weight : numpy.ndarray
        Weight image
    guess : list
        Gaussian parameters fot the window function
        ``[x0, y0, g1, g2, T, flux]``
    pixel_scale : float
        Pixel scale of the galaxy image
    thresh : float, optional
        Threshold to cut the window function,
        cut = ``thresh`` * sigma_noise;  the default is ``1.2``

    Returns
    -------
    float
        Sigma of the noise on the galaxy image

    """
    img_shape = gal.shape
    m_weight = weight != 0

    sig_tmp = sigma_mad(gal[m_weight])

    gauss_win = galsim.Gaussian(sigma=cs_size.T_to_sigma(guess[4]), flux=guess[5])
    gauss_win = gauss_win.shear(g1=guess[2], g2=guess[3])
    gauss_win = gauss_win.drawImage(
        nx=img_shape[0], ny=img_shape[1], scale=pixel_scale
    ).array

    m_weight = weight[gauss_win < thresh * sig_tmp] != 0

    sig_noise = sigma_mad(gal[gauss_win < thresh * sig_tmp][m_weight])

    return sig_noise


def central_seg_label(seg):
    """Centre-pixel label of a seg stamp — a *diagnostic*, not the central id.

    The authoritative central label is the object's SExtractor ``NUMBER``
    (``obj_id``), which is plumbed straight through: segmentation labels ARE
    the NUMBERs of the same SE run, so ``obj_id`` names the central footprint
    directly (shapepipe#776). This helper reads the centre pixel only as a
    label diagnostic: a neighbour can occupy the centre pixel, so the
    centre pixel must NOT define the central object (trusting it there would
    invert the uberseg mask). See :meth:`Ngmix._check_central_seg_label`.

    Parameters
    ----------
    seg : numpy.ndarray
        Segmentation stamp (integer SExtractor labels; 0 for sky).

    Returns
    -------
    int
        Segmentation label at the centre pixel.

    Raises
    ------
    ValueError
        If the centre pixel is sky (label 0): the cutout is not centred on any
        detected footprint (bad centroid / dropped detection), so uberseg
        cannot define a central object. Fail fast and loud; the object is then
        dropped by the per-object ``try/except`` in :meth:`Ngmix.process`.
    """
    cy, cx = seg.shape[0] // 2, seg.shape[1] // 2
    label = int(seg[cy, cx])
    if label == 0:
        raise ValueError(
            "central_seg_label: centre pixel is sky (label 0); the"
            + " segmentation stamp is not centred on a detected object."
        )
    return label


def seg_has_neighbour(seg, object_number):
    """Whether a seg stamp holds any non-central, non-zero label.

    The per-object neighbour flag (shapepipe#776, a systematics-test hook):
    ``True`` when the coadd segmentation stamp contains a footprint other than
    the central object's, i.e. the object is blended.

    Parameters
    ----------
    seg : numpy.ndarray
        Segmentation stamp (integer SExtractor labels; 0 for sky).
    object_number : int
        Central object's segmentation label.

    Returns
    -------
    bool
        ``True`` if any non-zero label differs from ``object_number``.
    """
    labels = seg[seg != 0]
    return bool(labels.size and np.any(labels != object_number))


def uberseg_mask(seg, object_number, dilate_neighbour=0):
    """Neighbour-side pixels of a stamp: the UberSeg mask.

    UberSeg is Erin Sheldon's MEDS/ngmix neighbour mask (``esheldon/meds``,
    https://github.com/esheldon/meds — ``MEDS.get_uberseg`` /
    ``meds._uberseg.uberseg_tree``, in MEDS itself "adapted from Niall MacCrann
    and Joe Zuntz", and used in the DES shear pipeline). Each stamp pixel is
    assigned to the object whose segmentation footprint it lies nearest to — a
    nearest-segment Voronoi partition — and the pixels assigned to a neighbour
    are masked.

    This function **reimplements** the partition rather than depending on
    ``meds``: it is a five-line ``scipy.spatial.cKDTree`` nearest-neighbour
    query, and pulling in the whole MEDS-file library — plus ``esutil`` and a
    C-extension build (``fitsio`` is already in the ShapePipe stack; ``esutil``
    is not) — for one standard geometric operation is disproportionate. The
    reimplementation was validated bit-for-bit against Sheldon's own reference
    ``get_uberseg`` over a battery of synthetic and random multi-object seg
    maps: the two masks agree on every pixel except exact Voronoi-boundary ties
    (a measure-zero tie-break convention — ``argmin`` first-min vs cKDTree
    order — scientifically inert). See the ``uberseg`` fiber's ``validation/``
    harness for the equivalence proof and figures. The cKDTree stands in for
    the C k-d tree; results are identical up to that boundary convention.

    Because the partition is by distance to the nearest footprint, the pixels
    surviving around a compact central object form a single connected,
    roughly circular core; the "circularisation" is emergent geometry, not a
    separate aperture. :func:`prepare_ngmix_weights` zeroes the weight of the
    masked pixels and keeps their image values, so metacal shears the
    neighbour's light along with the target's.

    Parameters
    ----------
    seg : numpy.ndarray
        Segmentation stamp: 0 for sky, the SExtractor object number for each
        detected object's footprint.
    object_number : int
        Segmentation label of the central object — its SExtractor ``NUMBER``
        (``obj_id``), authoritative because seg labels are the NUMBERs of the
        same detection run, including any catalogue join. A neighbour can
        occupy the centre pixel, so its label cannot define the target.
    dilate_neighbour : int, optional
        Enlarge the mask by this many binary-dilation iterations of the
        neighbour footprints (4-connected, ~one pixel per iteration) on top of
        the Voronoi partition on the registered exposure-grid labels.
        ``0`` (the default) is the pure Sheldon
        UberSeg mask. The dilation only ever adds pixels, so over-masking a
        boundary pixel costs a little central-object S/N but never leaks
        neighbour flux into the fit.

    Returns
    -------
    numpy.ndarray of bool
        ``True`` on pixels nearer a neighbour's footprint than the central
        object's; all ``False`` when the stamp holds no neighbour.
    @sc [decision:shape_measurement.blend_handling]
    """
    seg = np.asarray(seg)
    nonzero = seg != 0
    nbr = nonzero & (seg != object_number)
    # No neighbour footprint on the stamp: nothing to mask (cf. MEDS' early
    # ``len(np.unique(seg)) == 2`` return).
    if not np.any(nbr):
        return np.zeros(seg.shape, dtype=bool)

    self_mask = seg == object_number
    if not np.any(self_mask):
        return np.ones(seg.shape, dtype=bool)

    # Exact linear-time Euclidean distances to the target footprint vs any
    # neighbour footprint. Strictly closer pixels resolve directly; the rare
    # equidistant Voronoi-boundary ties fall back to cKDTree on those few
    # pixels alone so the mask matches full cKDTree bit-for-bit with zero
    # scan-line tie-break shear bias.
    d_self = distance_transform_edt(~self_mask)
    d_nbr = distance_transform_edt(~nbr)
    masked = d_nbr < d_self
    ties = np.abs(d_nbr - d_self) <= 1e-12
    if np.any(ties):
        obj_pix = np.argwhere(nonzero)
        labels = seg[nonzero]
        tie_pts = np.argwhere(ties)
        _, nearest = cKDTree(obj_pix).query(tie_pts)
        masked[ties] = labels[nearest] != object_number

    if dilate_neighbour > 0:
        masked |= binary_dilation(
            nbr,
            iterations=dilate_neighbour,
        )

    return masked


def defect_mask(weight, flag, bkg_rms=None, weight_source=WEIGHT_SOURCE):
    """Defect pixels of one epoch stamp.

    @sc [decision:shape_measurement.defect_fill,label:physics] defect-set-unsymmetrized
    A defect is a pixel with zero exposure weight (off-tile pixels
    included), a nonzero exposure flag, or, under ``weight_source="bkg_rms"``
    when a background RMS map is given, a non-finite or non-positive RMS.
    Under ``weight_source="exposure_weight"`` any non-finite or non-positive
    exposure weight is a defect and ``bkg_rms`` is ignored. This one set is
    zero-weighted and filled by :func:`prepare_ngmix_weights` and counted by
    the epoch cuts. It is not ORed with its rotations: a four-fold fill
    quadruples the filled area near the object and with it m (astra option
    ``defect_fill.symmetrized_4fold_noise``).

    Parameters
    ----------
    weight : numpy.ndarray
        Exposure weight stamp.
    flag : numpy.ndarray
        Exposure flag stamp.
    bkg_rms : numpy.ndarray, optional
        Background RMS stamp. Ignored when ``weight_source="exposure_weight"``.
    weight_source : {"bkg_rms", "exposure_weight"}, optional
        Per-pixel inverse-variance weight source; the default is
        ``WEIGHT_SOURCE``.

    Returns
    -------
    numpy.ndarray of bool
        ``True`` on defect pixels.
    """
    if weight_source not in WEIGHT_SOURCES:
        raise ValueError(
            f"Unknown WEIGHT_SOURCE '{weight_source}'; expected one of"
            + f" {WEIGHT_SOURCES}"
        )
    if weight_source == "exposure_weight":
        return (~np.isfinite(weight)) | (weight <= 0) | (flag != 0)
    defect = (weight == 0) | (flag != 0)
    if bkg_rms is not None:
        defect |= ~(np.isfinite(bkg_rms) & (bkg_rms > 0))
    return defect


def grown_cosmic_rays(flag):
    """``flag`` with every pixel that touches a cosmic ray, corners included,
    marked as one.

    @sc [decision:shape_measurement.defect_fill] flags-miss-the-edge-of-cosmic-rays
    The exposure flags cover the core of a cosmic ray and leave light in the
    pixels around it (above 10 sigma next to 37% of cosmic rays, and not
    above the field's own level one pixel further out). Interpolating the
    core from those pixels puts the cosmic ray back into the stamp. Columns,
    bleeds and edge bands stay as flagged: grown by a pixel, a 3-pixel bleed
    is too wide to interpolate, and the hole it leaves biases the shear.
    The epoch cuts and the defect diagnostics read the flags as delivered.
    """
    flag = np.asarray(flag).astype(np.int64)
    ray_src = (flag & COSMIC_RAY) != 0
    if not ray_src.any():
        return flag
    ray = binary_dilation(ray_src, structure=np.ones((3, 3), dtype=bool))
    return flag | ray * COSMIC_RAY


def interpolated_defects(defect, neighbour, blend_handling,
                         defect_fill=DEFECT_FILL, flag=None):
    """The defect pixels :func:`prepare_ngmix_weights` interpolates.

    @sc [decision:shape_measurement.defect_fill] fill-option
    Under ``defect_fill="noise"`` no pixel is interpolated: every defect is
    noise-filled. Under ``"interpolate"``, the short bounded runs of
    :func:`interpolable_defects` are, up to ``MAX_COSMIC_RAY_RUN`` pixels
    long on cosmic rays. There, under ``"noisefill"`` the
    neighbour pixels' light is replaced, so they neither support the
    interpolant nor are interpolated (``removed=neighbour``); under
    ``"uberseg"`` their light stays and supports it. The image preparation
    (after :func:`grown_cosmic_rays`) and the defect diagnostics use this
    same rule.
    The footprint cut reads the entire defect set, independent of fill.

    Parameters
    ----------
    defect : numpy.ndarray of bool
        Defect mask of one epoch stamp (:func:`defect_mask`).
    neighbour : numpy.ndarray of bool or None
        The epoch's neighbour mask (``Postage_stamp.neighbours``); ``None``
        marks no pixel.
    blend_handling : {"noisefill", "uberseg"}
        Neighbour treatment.
    defect_fill : str, optional
        One of ``DEFECT_FILLS``; the default is ``DEFECT_FILL``.
    flag : numpy.ndarray, optional
        Exposure flag stamp, which says where the cosmic rays are; ``None``
        marks none.

    Returns
    -------
    numpy.ndarray of bool
        ``True`` on the defect pixels to interpolate; the other defect
        pixels are noise-filled.

    Raises
    ------
    ValueError
        If ``defect_fill`` is unknown.
    """
    if defect_fill not in DEFECT_FILLS:
        raise ValueError(
            f"Unknown DEFECT_FILL '{defect_fill}'; expected one of"
            + f" {DEFECT_FILLS}"
        )
    defect = np.asarray(defect, dtype=bool)
    if defect_fill == "noise" or not defect.any():
        return np.zeros_like(defect)
    removed = neighbour if blend_handling == "noisefill" else None
    short = interpolable_defects(defect, removed)
    if flag is None:
        return short
    ray = (np.asarray(flag).astype(np.int64) & COSMIC_RAY) != 0
    if not (ray & defect).any():
        return short
    return short | (
        ray & interpolable_defects(defect, removed, MAX_COSMIC_RAY_RUN)
    )


def footprint_defect_vetoes(defect, seg, object_number):
    """Whether a defect touches the object's own ISO footprint (D0).

    @sc [decision:shape_measurement.footprint_defect_veto] defect-touches-footprint
    Reject any overlap of the raw defect mask with ``seg == object_number``,
    counting both interpolated and noise-filled defects, without dilation.
    ``seg`` is the tile segmentation registered on the epoch's own pixel
    grid, so the footprint and the defects share pixels. A footprint
    touching the stamp border is tested within the stamp. An epoch where the
    footprint is absent from the stamp is rejected: its overlap cannot be
    established.

    Parameters
    ----------
    defect : numpy.ndarray of bool
        Defect mask of one epoch stamp (:func:`defect_mask`).
    seg : numpy.ndarray
        Registered segmentation stamp of the same epoch.
    object_number : int
        Object's catalogue ``NUMBER``.

    Returns
    -------
    bool
        ``True`` if the epoch should be dropped.
    """
    footprint = seg == object_number
    return bool(not footprint.any() or (defect & footprint).any())


def centre_distance(shape):
    """Distance of every stamp pixel from the stamp centre, in pixels."""
    rows, cols = np.indices(shape)
    return np.hypot(rows - (shape[0] - 1) / 2, cols - (shape[1] - 1) / 2)


def defect_weighting_masks(interpolated, clean, defect_weighting):
    """The pixels each DEFECT_WEIGHTING interpolates, re-weights and zeroes.

    @sc [decision:shape_measurement.defect_weighting,label:physics] one-place-decides-defect-weights
    ``interpolated`` (:func:`interpolated_defects`) starts at weight 0, like
    every defect. The options:

    * ``"fourfold_zero"``: interpolate it; the weight is also zeroed on its
      three quarter-turn copies about the stamp centre, which keep their
      light, so the likelihood hole has no spin-2 part.
    * ``"des_y6"``: DES Y6's pizza-cutter symmetrization on a per-object
      stamp. The mask is ORed with its quarter turn (``np.rot90``, k=1)
      about the stamp centre, the union is interpolated, and every
      interpolated pixel keeps its full weight. Copies that land on a pixel
      whose light is already replaced (a noise-filled defect, a noisefill
      neighbour) stay as they are, and so do copies the interpolant cannot
      reach: a copy is interpolated only where it passes
      :func:`interpolable_defects` among the pixels the image keeps, so a
      copy wedged into a corner of the clean region (an edge band beside
      the stamp edge) keeps its light rather than leaving the fill
      non-finite.
    * ``"hole"``: interpolate it and leave it at weight 0.
    * ``"full"``: interpolate it at full weight.

    Under ``DEFECT_FILL = "noise"`` no pixel is interpolated, so every
    option leaves the weights and the image as they are.

    Parameters
    ----------
    interpolated : numpy.ndarray of bool
        The interpolable defect pixels of a square stamp.
    clean : numpy.ndarray of bool
        Pixels whose light the image keeps raw.
    defect_weighting : str
        One of ``DEFECT_WEIGHTINGS``.

    Returns
    -------
    fill : numpy.ndarray of bool
        Pixels to replace by the interpolant.
    restore : numpy.ndarray of bool
        Defect pixels that get their full inverse-variance weight back.
    zero : numpy.ndarray of bool
        Pixels whose weight is zeroed though their light stays.

    Raises
    ------
    ValueError
        If ``defect_weighting`` is unknown.
    """
    none = np.zeros_like(interpolated)
    if defect_weighting == "des_y6":
        copy = interpolable_defects(np.rot90(interpolated) & clean, ~clean)
        return interpolated | copy, interpolated, none
    if defect_weighting == "fourfold_zero":
        return interpolated, none, fourfold(interpolated)
    if defect_weighting == "hole":
        return interpolated, none, none
    if defect_weighting == "full":
        return interpolated, interpolated, none
    raise ValueError(
        f"Unknown DEFECT_WEIGHTING '{defect_weighting}'; expected one of"
        + f" {DEFECT_WEIGHTINGS}"
    )


def prepare_ngmix_weights(
    gal, weight, flag, rng, bkg_rms=None,
    blend_handling="noisefill", seg=None, object_number=None,
    dilate_neighbour=0, neighbour=None, defect_weighting=DEFECT_WEIGHTING,
    defect_fill=DEFECT_FILL, weight_source=WEIGHT_SOURCE, noise_rot_k=1,
    unit_noise=None,
):
    """Build one epoch's image, weight map and noise image for ngmix.

    Every stamp pixel falls in one of four classes. A clean pixel keeps its
    light and its weight. A pixel whose light is replaced by noise keeps
    neither: a defect that is not interpolated, or under ``"noisefill"`` a
    foreign-footprint pixel. An interpolated pixel takes the interpolant, at
    the weight ``defect_weighting`` gives it. A pixel whose light stays at
    zero weight is a hole in the likelihood only: under ``"fourfold_zero"``
    the quarter-turn copies of the interpolated defects, under ``"uberseg"``
    a neighbour-side pixel.

    @sc [decision:shape_measurement.defect_fill,decision:shape_measurement.blend_handling] defects-filled-whatever-the-blend-handling
    Every pixel of :func:`defect_mask` gets weight 0 and is filled the same
    way under every ``blend_handling``. The short runs of
    :func:`interpolated_defects` take a Clough-Tocher interpolant of the
    pixels whose light the image keeps (:func:`interpolate_defects`), in the
    image and the noise image alike; the other defects take noise at the
    background RMS. Metacal shears the whole image whatever the weights, so
    no raw defect value may reach it.

    @sc [decision:shape_measurement.blend_handling] noisefill-fills-footprints
    Under ``"noisefill"`` the ``neighbour`` pixels (registered foreign nonzero
    segmentation footprints) get weight 0 and noise. Their light is gone, so they
    neither support the interpolant nor receive it.

    @sc [decision:shape_measurement.blend_handling] uberseg-weights-footprints
    Under ``"uberseg"`` the foreign footprints seed the partition: the pixels of
    :func:`uberseg_mask` get weight 0 and keep their light, which is real
    sky that metacal shears with the target and which supports the
    interpolant.

    @sc [decision:shape_measurement.defect_weighting] defect-weighting-option
    ``defect_weighting`` decides which pixels are interpolated and how they
    and their quarter-turn copies are weighted
    (:func:`defect_weighting_masks`). Noise-filled pixels and the uberseg
    neighbour side are never symmetrized, and an interpolated pixel on the
    uberseg neighbour side stays at weight 0. Under ``defect_fill="noise"``
    there are no interpolated pixels for it to act on. Measurements: astra
    decision ``shape_measurement.defect_weighting``; guarded by
    ``tests/science/test_defect_recovery.py``.

    @sc [decision:shape_measurement.defect_weighting,label:physics] noise-image-in-the-fixnoise-frame
    Metacal's ``fixnoise`` turns the noise image a quarter turn
    (``np.rot90``, k=1) before shearing it and turns the result back (k=3)
    before adding it to the sheared image. The noise image is therefore
    interpolated in that turned frame, by the operator that interpolates the
    science image: in the frame where both are sheared, the interpolated
    pixels and their correlated noise coincide. Interpolating it in the
    detector frame instead puts its interpolated pixels a quarter turn away
    from the science image's, and the correlated noise of an interpolated
    column then survives the cancellation as an additive bias.
    ``tests/module/test_ngmix_defect_fill.py`` pins ngmix's k=1/k=3.

    Parameters
    ----------
    gal : numpy.ndarray
        Background-subtracted galaxy stamp.
    weight : numpy.ndarray
        Exposure weight stamp; zero marks a defect.
    flag : numpy.ndarray
        Exposure flag stamp; nonzero marks a defect.
    rng : numpy.random.RandomState
        Random state for the noise realisations (seeded per object; see
        :func:`position_seed`).
    bkg_rms : numpy.ndarray, optional
        Per-pixel background RMS map. If supplied, clean pixels use
        ``1 / bkg_rms**2`` as the ngmix inverse variance, and non-finite or
        non-positive values mark defects. Otherwise every clean pixel gets
        ``1 / sigma_mad(gal)**2``.
    blend_handling : {"noisefill", "uberseg"}, optional
        Neighbour treatment. ``"noisefill"`` (default) zero-weights and
        noise-fills the ``neighbour`` pixels. ``"uberseg"`` ignores
        ``neighbour``, zeroes the weight of the pixels of
        :func:`uberseg_mask` and keeps their raw image values.
    seg : numpy.ndarray, optional
        Segmentation map on the stamp grid (object NUMBERs). Required for
        ``blend_handling="uberseg"``; ignored otherwise.
    object_number : int, optional
        Central object's segmentation label. Required for
        ``blend_handling="uberseg"``; ignored otherwise.
    dilate_neighbour : int, optional
        Neighbour-mask dilation iterations, passed to :func:`uberseg_mask`
        under ``blend_handling="uberseg"``; ignored otherwise.
    neighbour : numpy.ndarray of bool, optional
        The epoch's neighbour mask (``Postage_stamp.neighbours``); read only
        under ``blend_handling="noisefill"``. ``None`` marks no pixel.
    defect_weighting : str, optional
        One of ``DEFECT_WEIGHTINGS``; the default is ``DEFECT_WEIGHTING``.
    defect_fill : str, optional
        One of ``DEFECT_FILLS``; the default is ``DEFECT_FILL``. Under
        ``"noise"`` every defect is noise-filled and none interpolated.
    weight_source : {"bkg_rms", "exposure_weight"}, optional
        Where clean pixels take their inverse-variance weights and matching
        ``fixnoise`` noise scale from. ``"bkg_rms"`` (default) uses
        ``1 / bkg_rms**2`` (or scalar ``1 / sigma_mad(gal)**2`` when
        ``bkg_rms`` is ``None``). ``"exposure_weight"`` uses ``weight``
        directly (with ``sig_noise = 1 / sqrt(weight)`` on valid pixels and
        the clean-pixel median on defects) and ignores ``bkg_rms``.
    unit_noise : sequence of numpy.ndarray, optional
        Unit-variance realisations for the noise image and for the filled
        pixels, instead of two draws from ``rng``.

    Returns
    -------
    numpy.ndarray
        Galaxy image with defect pixels, and under noisefill marked
        neighbour pixels, filled.
    numpy.ndarray
        Inverse-variance weight map for ngmix.
    numpy.ndarray
        Noise image: an independent realisation over the whole stamp, for
        metacal's ``fixnoise``, interpolated in fixnoise's quarter-turned
        frame where the galaxy image is interpolated.

    Raises
    ------
    ValueError
        If ``blend_handling``, ``defect_weighting``, ``defect_fill`` or
        ``weight_source`` is unknown, or ``"uberseg"`` lacks ``seg`` or
        ``object_number``.
    RuntimeError
        If the interpolant does not reach a pixel :func:`interpolated_defects`
        selected (degenerate support, or non-finite image values in it).
    @sc [decision:masking.pixel_mask_source,decision:shape_measurement.blend_handling,decision:shape_measurement.defect_fill,decision:shape_measurement.galaxy_pixel_weights,decision:shape_measurement.defect_weighting]
    """
    # "none" keeps every pixel's light and weight: per-image detection builds
    # its observations so and masks neighbours on each metacalibrated image.
    if blend_handling not in (*BLEND_HANDLINGS, "none"):
        raise ValueError(
            f"Unknown blend_handling '{blend_handling}'; expected one of"
            + f" {BLEND_HANDLINGS}"
        )
    if defect_weighting not in DEFECT_WEIGHTINGS:
        raise ValueError(
            f"Unknown defect_weighting '{defect_weighting}'; expected one of"
            + f" {DEFECT_WEIGHTINGS}"
        )
    if weight_source not in WEIGHT_SOURCES:
        raise ValueError(
            f"Unknown WEIGHT_SOURCE '{weight_source}'; expected one of"
            + f" {WEIGHT_SOURCES}"
        )
    if blend_handling in ("uberseg", "uberseg_noisefill") and (seg is None or object_number is None):
        raise ValueError(
            "blend_handling='uberseg' requires a segmentation map and the"
            + " central object_number; none reached prepare_ngmix_weights."
            + " The image vignette store must carry registered SEG_VIGNET."
        )

    defect = defect_mask(weight, flag, bkg_rms, weight_source=weight_source)
    no_pixel = np.zeros_like(defect)
    # Neighbour pixels whose light noisefill replaces (noisefill-fills-footprints)
    # or whose weight uberseg zeroes (uberseg-weights-footprints).
    removed_neighbour, neighbour_side = no_pixel, no_pixel
    if blend_handling == "noisefill" and neighbour is not None:
        removed_neighbour = np.asarray(neighbour, dtype=bool)
    elif blend_handling == "uberseg":
        neighbour_side = uberseg_mask(seg, object_number, dilate_neighbour)
    elif blend_handling == "uberseg_noisefill":
        removed_neighbour = uberseg_mask(seg, object_number, dilate_neighbour)
        neighbour_side = removed_neighbour
    # "none": every pixel keeps its light and weight.
    # Pixels whose light the image keeps raw.
    clean = ~(defect | removed_neighbour)
    weighted = clean & ~neighbour_side

    if weight_source == "exposure_weight":
        weight_map = np.zeros_like(gal, dtype=float)
        weight_map[weighted] = weight[weighted]
        valid_w = np.isfinite(weight) & (weight > 0)
        if clean.any():
            safe_w = np.where(valid_w, weight, 1.0).astype(float)
            inv_sqrt_w = 1.0 / np.sqrt(safe_w)
            sig_noise = np.where(
                valid_w, inv_sqrt_w, np.median(inv_sqrt_w[clean])
            )
        else:
            sig_noise = sigma_mad(gal)
    elif bkg_rms is None:
        sig_noise = sigma_mad(gal)
        # Guard the degenerate constant stamp (sigma_mad == 0): 0 * inf
        # would otherwise put NaN in a fully-masked weight map.
        weight_map = (
            weighted.astype(float) / sig_noise ** 2
            if sig_noise > 0
            else np.zeros_like(gal, dtype=float)
        )
    else:
        weight_map = np.zeros_like(gal, dtype=float)
        weight_map[weighted] = 1.0 / bkg_rms[weighted] ** 2
        # Per-pixel noise sigma for the realisations below: metacal's
        # fixnoise bookkeeping (1/w + 1/w_noise) assumes the noise image
        # is a faithful realisation of the per-pixel variance the weights
        # claim; a scalar sigma there mis-reports errors and erodes the
        # inverse-variance advantage whenever the RMS map actually varies.
        # Pixels without a valid RMS take the median over clean pixels.
        valid_rms = np.isfinite(bkg_rms) & (bkg_rms > 0)
        sig_noise = (
            np.where(valid_rms, bkg_rms, np.median(bkg_rms[clean]))
            if clean.any()
            else sigma_mad(gal)
        )

    # Guard: sig_noise=0 means galaxy is at the CCD edge (mostly-zero stamp).
    # Division by zero would make weight_map NaN/inf, crashing GalSim C code.
    # np.all keeps the guard valid for the per-pixel bkg_rms path (any zero
    # pixel would produce the same NaN weight the scalar case guards against).
    if not np.all(sig_noise > 0):
        return np.zeros_like(gal), np.zeros_like(weight_map), np.zeros_like(gal)

    if unit_noise is None:
        unit_noise = [rng.standard_normal(gal.shape) for _ in range(2)]
    noise_img, noise_img_gal = (unit * sig_noise for unit in unit_noise)
    gal_filled = np.where(clean, gal, noise_img_gal).astype(gal.dtype)
    interpolated = interpolated_defects(
        defect, neighbour, blend_handling, defect_fill, flag
    )
    if interpolated.any():
        fill, restore, zero = defect_weighting_masks(
            interpolated, clean, defect_weighting
        )
        # One operator for the image and the noise image, the latter in the
        # quarter-turned correction frame (noise-image-in-the-fixnoise-frame).
        filled = interpolate_defects(
            [gal, np.rot90(noise_img, k=noise_rot_k)], ~clean | fill, fill
        )
        if not np.all(np.isfinite(filled[:, fill])):
            raise RuntimeError(
                "The defect interpolant is not finite on pixels"
                + " defect_weighting_masks selected."
            )
        gal_filled[fill] = filled[0, fill]
        noise_img = np.rot90(filled[1], k=-noise_rot_k)
        restore = restore & ~neighbour_side
        weight_map[restore] = np.broadcast_to(
            1.0 / np.asarray(sig_noise) ** 2, gal.shape
        )[restore]
        weight_map[zero] = 0.0

    return gal_filled, weight_map, noise_img


def make_ngmix_observation(
    gal, weight, flag, psf, wcs, rng,
    bkg_rms=None, centroid_source="wcs", offset=None, psf_offset=None,
    blend_handling="noisefill", seg=None, object_number=None,
    dilate_neighbour=0, neighbour=None, defect_weighting=DEFECT_WEIGHTING,
    defect_fill=DEFECT_FILL, weight_source=WEIGHT_SOURCE,
    metacal_noise=METACAL_NOISE, unit_noise=None,
):
    """Build an ngmix Observation for a single galaxy epoch.

    The galaxy Jacobian origin sets where the centroid prior is centered, so
    it must sit on the object. Two ways to place it, selected by
    ``centroid_source``:

    * ``"wcs"`` (default) — the **coadd centroid**: place the origin at the
      object's catalogue sky position as a sub-pixel ``offset`` from the
      stamp center, with no shape measurement. The offset is not recomputed
      here — it is the value the stamp extractor already used to round the
      extraction pixel
      (:func:`shapepipe.modules.vignetmaker_package.vignetmaker.get_stamps`),
      propagated on the vignette. One projection, one rounding: the
      extraction and the centroid prior cannot disagree near a rounding tie.
      Stable for both galaxies and stars, and correct when the object sits
      off the stamp center.
    * ``"hsm"`` — re-center on the HSM adaptive-moment centroid measured from
      the stamp pixels, following the light rather than the astrometry.
      Noisier, notably for stars; the option for stamps that carry no
      propagated offset.

    Parameters
    ----------
    gal : numpy.ndarray
    weight : numpy.ndarray
    flag : numpy.ndarray
    psf : numpy.ndarray
    wcs : galsim.BaseWCS
        Local WCS Jacobian at the object position.
    rng : numpy.random.RandomState
        Random state for the noise realisations (seeded per object; see
        :func:`position_seed`).
    bkg_rms : numpy.ndarray, optional
        Per-pixel background RMS map.
    centroid_source : {"wcs", "hsm"}, optional
        How to place the galaxy Jacobian origin; the default is ``"wcs"``.
    offset : array_like, optional
        Sub-pixel ``[row, col]`` coadd-centroid offset propagated from the
        stamp extractor. Required for ``centroid_source="wcs"`` (ignored for
        ``"hsm"``).
    blend_handling : {"noisefill", "uberseg"}, optional
        Neighbour treatment passed through to :func:`prepare_ngmix_weights`;
        the default ``"noisefill"`` zero-weights and noise-fills the
        ``neighbour`` pixels.
    seg : numpy.ndarray, optional
        Segmentation map on the stamp grid. Required for
        ``blend_handling="uberseg"`` (ignored otherwise).
    object_number : int, optional
        Central object's segmentation label. Required for
        ``blend_handling="uberseg"`` (ignored otherwise).
    dilate_neighbour : int, optional
        Neighbour-mask dilation iterations passed through to
        :func:`prepare_ngmix_weights` under ``blend_handling="uberseg"``.
    neighbour : numpy.ndarray of bool, optional
        Neighbour mask passed through to :func:`prepare_ngmix_weights`.
    defect_weighting : str, optional
        Interpolated-defect weighting passed through to
        :func:`prepare_ngmix_weights`.
    defect_fill : str, optional
        Defect fill passed through to :func:`prepare_ngmix_weights`.
    weight_source : str, optional
        Per-pixel inverse-variance weight source passed through to
        :func:`prepare_ngmix_weights`.
    unit_noise : sequence of numpy.ndarray, optional
        Noise realisations passed through to :func:`prepare_ngmix_weights`.

    Returns
    -------
    ngmix.observation.Observation
    @sc [decision:shape_measurement.centroid_source,decision:shape_measurement.psf_likelihood_noise]
    """
    # A phase-rendered PSF stamp (psfex_interp STAMP_PHASE) carries the PSF at
    # ``psf_offset`` [row, col] from its stamp centre; a centred stamp has
    # none. Metacal deconvolves each epoch's galaxy stamp by its PSF stamp as
    # images, ignoring both Jacobian origins, so a PSF displaced by
    # ``psf_offset`` moves the deconvolved (and reconvolved) galaxy by
    # ``-psf_offset``. The galaxy origin below follows it; without that the
    # epochs are misregistered by up to half a pixel each and the joint fit is
    # smeared (size up, response down).
    psf_row, psf_col = (
        (0.0, 0.0) if psf_offset is None
        else (float(psf_offset[0]), float(psf_offset[1]))
    )
    psf_jacob = ngmix.Jacobian(
        row=(psf.shape[0] - 1) / 2 + psf_row,
        col=(psf.shape[1] - 1) / 2 + psf_col,
        wcs=wcs,
    )
    # A model fit always needs a weight: without one ngmix defaults to unit
    # weights on a unit-flux PSF stamp, so the galaxy GPriorBA(0.4) prior
    # handed to the diagnostic PSF fitter swamps the (tiny) likelihood and the
    # recovered PSF shape collapses toward the prior (#749). PSFEx/MCCD models
    # already carry a little noise, so a finite flat weight matching the
    # esheldon/aguinot noise budget (psf_noise ~ 1e-5) suffices to restore the
    # likelihood — no explicit stamp-noise injection needed (#774). This is the
    # PSF analogue of the galaxy weight built just below; force float so an
    # integer-typed stamp cannot truncate the weight (matching that build).
    # Metacal's own PSF fit is prior-free (AdmomFitter) and so is insensitive
    # to this flat weight's scale, leaving the calibration untouched.
    psf_wt = np.full_like(psf, 1.0 / PSF_NOISE ** 2, dtype=float)
    psf_obs = Observation(psf, weight=psf_wt, jacobian=psf_jacob)

    noise_rot_k = 1
    if metacal_noise in ("fusion", "fusion_full"):
        jac = wcs.jacobian()
        if jac.dudx * jac.dvdy - jac.dudy * jac.dvdx > 0:
            noise_rot_k = -1

    flag = grown_cosmic_rays(flag)
    # Per-image detection reads here where an epoch shows the sky.
    bmask = None
    if blend_handling == "none":
        defect = defect_mask(weight, flag, bkg_rms, weight_source=weight_source)
        interpolated = interpolated_defects(
            defect, neighbour, blend_handling, defect_fill, flag
        )
        bmask = np.where(interpolated, INTERPOLATED, MISSING * defect)
        bmask = bmask.astype(np.int32)

    gal_masked, weight_map, noise_img = prepare_ngmix_weights(
        gal, weight, flag, rng, bkg_rms=bkg_rms,
        blend_handling=blend_handling, seg=seg, object_number=object_number,
        dilate_neighbour=dilate_neighbour, neighbour=neighbour,
        defect_weighting=defect_weighting,
        defect_fill=defect_fill,
        weight_source=weight_source,
        noise_rot_k=noise_rot_k,
        unit_noise=unit_noise,
    )

    if centroid_source == "hsm":
        # Re-center the Jacobian on the HSM adaptive-moment centroid (pixel
        # offset from the stamp center), measured on the filled image so no
        # raw defect value pulls it; fall back to the stamp center if HSM
        # fails.
        try:
            _hsm = galsim.hsm.FindAdaptiveMom(
                galsim.Image(gal_masked, scale=1.0), strict=False
            )
            if _hsm.error_message != "":
                raise galsim.hsm.GalSimHSMError(_hsm.error_message)
            _cen = _hsm.moments_centroid - galsim.Image(gal, scale=1.0).center
            cen_row, cen_col = _cen.y, _cen.x
        except Exception:
            cen_row, cen_col = 0.0, 0.0
    elif centroid_source == "wcs":
        # Coadd centroid: use the sub-pixel offset the stamp extractor already
        # computed and rounded against (propagated on the vignette), rather
        # than re-projecting the sky position through the WCS and re-rounding:
        # one projection, one rounding, so a milli-pixel WCS disagreement
        # cannot flip a rounding tie and put the prior a whole pixel off.
        if offset is None:
            raise ValueError(
                "centroid_source='wcs' requires the coadd-centroid offset "
                + "propagated from the stamp extractor (the vignette's "
                + "OFFSET), but none was given: re-extract the stamps with "
                + "the current vignetmaker, or opt in to "
                + "centroid_source='hsm'"
            )
        cen_row, cen_col = float(offset[0]), float(offset[1])
    else:
        raise ValueError(
            f"Unknown centroid_source '{centroid_source}'; expected"
            + " 'hsm' or 'wcs'"
        )

    gal_jacob = ngmix.Jacobian(
        row=(gal.shape[0] - 1) / 2 + cen_row - psf_row,
        col=(gal.shape[1] - 1) / 2 + cen_col - psf_col,
        wcs=wcs,
    )

    return Observation(
        gal_masked,
        weight=weight_map,
        jacobian=gal_jacob,
        psf=psf_obs,
        noise=noise_img,
        bmask=bmask,
    )

def _average_psf_fits(results_and_weights):
    """Weight-average a set of per-epoch ngmix PSF-fit results.

    Shared core for both PSF families this module exports: the metacal
    reconvolution kernel (:func:`average_multiepoch_psf`) and the original
    image PSF (:func:`average_original_psf`). Epochs whose PSF fit failed
    (``flags != 0``, carrying only flags/pars and no T/g) are dropped.

    Parameters
    ----------
    results_and_weights : iterable of (dict, float)
        Per-epoch ``(result, weight)`` pairs, where ``result`` is an ngmix
        Fitter result with keys ``flags``, ``g``, ``g_err``, ``T``,
        ``T_err`` and ``weight`` is the epoch's averaging weight.

    Returns
    -------
    dict
        Keys ``g_psf``, ``g_psf_err``, ``T_psf``, ``T_psf_err`` (weighted
        averages over the surviving epochs) and ``n_epoch`` (their count).
    @sc [decision:shape_measurement.psf_epoch_averaging]
    """
    n_epoch_used = 0
    wsum = 0
    g_psf_sum = np.array([0., 0.])
    g_psf_err_sum = np.array([0., 0.])
    T_psf_sum = 0
    T_psf_err_sum = 0
    for result, weight in results_and_weights:
        if result['flags'] != 0:
            continue
        n_epoch_used += 1
        wsum += weight
        g_psf_sum += result['g'] * weight
        g_psf_err_sum += result['g_err'] * weight
        T_psf_sum += result['T'] * weight
        T_psf_err_sum += result['T_err'] * weight

    if wsum == 0:
        raise ZeroDivisionError('Sum of weights = 0, division by zero')

    return {
        'g_psf': g_psf_sum / wsum,
        'g_psf_err': g_psf_err_sum / wsum,
        'T_psf': T_psf_sum / wsum,
        'T_psf_err': T_psf_err_sum / wsum,
        'n_epoch': n_epoch_used,
    }


def average_multiepoch_psf(obsdict):
    """Average the metacal *reconvolution* PSF over epochs.

    The PSF carried by each metacal observation (``obs.psf``) is the
    Gaussian reconvolution kernel that metacal fit and convolved back in —
    round by construction and slightly enlarged relative to the original
    PSF. This is the kernel defining the sheared galaxy images, exported to
    the reconvolution-kernel columns
    (``NGMIX_G1/G2_PSF_RECONV``, ``NGMIX_T_PSF_RECONV``). The independent fit
    of the *original* image PSF is :func:`average_original_psf`.

    Parameters
    ----------
    obsdict : dict
        Observation dict returned by MetacalBootstrapper.go().

    Returns
    -------
    dict
        Keys: 'g_psf', 'g_psf_err', 'T_psf', 'T_psf_err' (weighted
        averages over the epochs whose PSF fit succeeded) and 'n_epoch'
        (the number of those surviving epochs).

    @sc [decision:shape_measurement.psf_epoch_averaging]
    """
    # ignore_failed_psf=True drops failed-PSF epochs from the galaxy fit but
    # keeps them in obsdict; _average_psf_fits skips them on flags != 0.
    return _average_psf_fits(
        (obs.psf.meta['result'], obs.weight.sum())
        for obs in obsdict['noshear']
    )


def average_original_psf(gal_obs_list, psf_runner):
    """Fit and average the *original* image PSF over epochs.

    The original PSF is the psfex/mccd model stamp handed to ngmix
    (``gal_obs.psf``), fit here with the same ``psf_runner`` (hence the same
    fit prior and guesser) used inside metacal, but on the PSF *before*
    metacal's reconvolution. Exported to the original-PSF columns
    (``NGMIX_G1/G2_PSF_ORIG``, ``NGMIX_T_PSF_ORIG``). Distinct from the
    reconvolution-kernel fit (:func:`average_multiepoch_psf`): the original
    PSF retains its true ellipticity and size, whereas the reconvolution
    kernel is round and enlarged by construction. This is the PSF whose true
    shape and size enter object-wise PSF-leakage diagnostics.

    Weighted by the raw galaxy inverse variance (``gal_obs.weight.sum()`` per
    epoch); :func:`average_multiepoch_psf` uses the same scheme but the
    fixnoise-combined metacal-image weight instead.

    The fit runs on a *copy* of each PSF observation so ``gal_obs.psf`` —
    the object metacal later deep-copies and consumes via
    ``boot.go(gal_obs_list)`` — is never mutated. ``PSFRunner.go`` sets both
    ``.meta['result']`` and, on success, the ``.gmix`` attribute of the
    observation it fits; were that ``gal_obs.psf`` itself, the stray gmix
    would survive metacal's deep copy and be reused as the
    ``MetacalFitGaussPSF`` fallback when its own admom+ML PSF fits both fail,
    silently rescuing objects the base branch dropped (``BootPSFFailure``) and
    changing the galaxy/shear result set. Fitting a copy closes this
    PSF-aliasing channel; combined with :func:`do_ngmix_metacal` seeding this
    pre-fit from a *snapshot* of the metacal RNG (so the pre-fit does not
    advance it), the add-column refactor stays bit-identical on the galaxy
    results.

    Parameters
    ----------
    gal_obs_list : ngmix.observation.ObsList
        Per-epoch galaxy observations; each ``gal_obs.psf`` is the original
        (pre-metacal) PSF observation to fit, with no further ``.psf`` of
        its own so the runner fits the stamp itself. Left pristine.
    psf_runner : ngmix.runners.PSFRunner
        The module's PSF runner (built by :func:`make_runners` from the
        shared ``prior``).

    Returns
    -------
    dict
        Same keys as :func:`average_multiepoch_psf`.
    @sc [decision:shape_measurement.psf_epoch_averaging]
    """
    def fit(gal_obs):
        # Fit a COPY so gal_obs.psf stays pristine for metacal — see docstring.
        # Failed fits keep flags != 0 and are dropped by _average_psf_fits.
        psf_obs = gal_obs.psf.copy()
        psf_runner.go(psf_obs)
        return psf_obs.meta['result'], gal_obs.weight.sum()

    return _average_psf_fits(fit(gal_obs) for gal_obs in gal_obs_list)


def make_runners(prior, rng):
    """Build the module's galaxy and PSF runners.

    Single source of truth for the fitter configuration (Gaussian galaxy
    and PSF models, guessers, retry counts), shared by the metacal
    bootstrap below and by validation tests that fit module-built
    observations directly.

    Parameters
    ----------
    prior : ngmix.joint_prior.PriorSimpleSep
        Priors for the fitting parameters.
    rng : numpy.random.RandomState
        Random state for the guessers.

    Returns
    -------
    tuple
        (runner, psf_runner) : ngmix.runners.Runner, ngmix.runners.PSFRunner
    @sc [decision:shape_measurement.fit_initialisation,decision:shape_measurement.fit_priors,decision:shape_measurement.galaxy_model]
    """
    fitter = ngmix.fitting.Fitter(model='gauss', prior=prior)
    guesser = ngmix.guessers.TPSFFluxAndPriorGuesser(rng=rng, T=0.25, prior=prior)

    psf_fitter = ngmix.fitting.Fitter(model='gauss', prior=prior)
    psf_guesser = PSFStampFluxGuesser(rng=rng, T=0.25, prior=prior)

    return (
        ngmix.runners.Runner(fitter=fitter, guesser=guesser, ntry=5),
        ngmix.runners.PSFRunner(fitter=psf_fitter, guesser=psf_guesser, ntry=2),
    )


class PSFStampFluxGuesser(ngmix.guessers.TFluxGuesser):
    """TFluxGuesser whose central flux is the sum of the PSF stamp it fits.

    The PSF runner fits both the original PSF stamps and metacal's
    reconvolution kernels, whose fluxes are those of their stamps, not of
    the galaxy.
    @sc [decision:shape_measurement.fit_initialisation]
    """

    def __init__(self, rng, T, prior):
        super().__init__(rng=rng, T=T, flux=1.0, prior=prior)

    def __call__(self, nrand=1, obs=None):
        self.fluxes = np.array([obs.image.sum()], dtype="f8")
        return super().__call__(nrand=nrand, obs=obs)


def _resolve_fusion_target_psf(obs, metacal_psf, rng):
    """Build the reconvolution target PSF once per epoch for ``metacal``."""
    import metacal
    from ngmix.metacal.fitgauss_target_psf import get_fitgauss_target_psf

    psf_flux = float(np.sum(obs.psf.image))
    if metacal_psf == "fitgauss":
        return get_fitgauss_target_psf(
            psfobs=obs.psf.copy(), rng=rng, flux=psf_flux,
        )

    # The profile is centred on the PSF Jacobian origin, where the stamp
    # carries the PSF (off the stamp centre for a phase-rendered stamp), so
    # AZGauss's annular k-profile sees the PSF and not a phase ramp.
    wcs = obs.jacobian.get_galsim_wcs()
    pimg = galsim.Image(np.asarray(obs.psf.image, dtype=float), wcs=wcs)
    row, col = obs.psf.jacobian.get_cen()
    nrow, ncol = obs.psf.image.shape
    psf_int = galsim.InterpolatedImage(
        pimg, x_interpolant="lanczos15",
        offset=galsim.PositionD(col - (ncol - 1) / 2, row - (nrow - 1) / 2),
    )
    if metacal_psf == "azgauss":
        return metacal.AZGauss()(psf_int, flux=psf_flux)
    if metacal_psf == "symmetrize4":
        return metacal.Symmetrize(nrot=4, rng=rng)(psf_int, flux=psf_flux)
    if metacal_psf == "symmetrize8":
        return metacal.Symmetrize(nrot=8, rng=rng)(psf_int, flux=psf_flux)
    raise ValueError(
        f"metacal_psf={metacal_psf!r} is not supported with fusion noise; "
        "use 'azgauss', 'fitgauss', 'symmetrize4', or 'symmetrize8'"
    )


def _run_fusion_metacal(
    gal_obs_list, runner, psf_runner, rng, metacal_psf, full=False,
):
    """Run esheldon/metacal FusionFilter per epoch and fit with ngmix."""
    import metacal

    noise_filter = metacal.FusionFilter(full=full)
    noise_kernel = metacal.DeltaImpulse()
    obsdict = {t: ObsList() for t in METACAL_TYPES}

    for obs in gal_obs_list:
        tpsf = _resolve_fusion_target_psf(obs, metacal_psf, rng)
        todict = metacal.metacal_obs(
            obs=obs,
            noise_filter=noise_filter,
            noise_kernel=noise_kernel,
            target_psf=tpsf,
            rng=rng,
            types=METACAL_TYPES,
        )
        for t in METACAL_TYPES:
            obsdict[t].append(todict[t])

    resdict = {
        t: ngmix.bootstrap.bootstrap(
            obs=tobs,
            runner=runner,
            psf_runner=psf_runner,
            ignore_failed_psf=True,
        )
        for t, tobs in obsdict.items()
    }
    return resdict, obsdict


MCAL_TYPES = ("noshear", "1p", "1m", "2p", "2m")


def single_epoch_jobs(stamp, obj_id):
    """Split an object into one-epoch jobs for the single-epoch refits.

    Every epoch becomes a one-epoch stamp with its own RNG, seeded from the
    object's position seed and the epoch's index, so the refits are
    reproducible and independent of the multi-epoch fit's noise realisation.

    Returns
    -------
    list of (dict, ObjectJob)
        Per epoch, the identifying part of its output row and its job.
    """
    seed0 = stamp_seed(stamp)
    jobs = []
    for n_e in range(len(stamp.gals)):
        exp_name, ccd_n = re.split("-", stamp.epoch_names[n_e])
        one = Postage_stamp(bkg_sub=stamp.bkg_sub)
        for key in (
            "gals", "psfs", "weights", "flags", "neighbours", "bkg_rms",
            "segs", "jacobs", "offsets", "psf_offsets", "ra", "dec",
            "epoch_names",
        ):
            values = getattr(stamp, key)
            if n_e < len(values):
                getattr(one, key).append(values[n_e])
        one.ccd = int(ccd_n)
        rng = np.random.RandomState((seed0 + 7919 * (n_e + 1)) % 2 ** 32)
        prior = get_prior(stamp_pixel_scale(one.jacobs), rng)
        row = {
            "id": obj_id, "exp": int(exp_name), "ccd": int(ccd_n),
            "i_epoch": n_e, "n_epoch": len(stamp.gals),
            "x": stamp.xy[n_e][0], "y": stamp.xy[n_e][1],
        }
        jobs.append((row, ObjectJob(obj_id, -1, one, prior, rng)))
    return jobs


def single_epoch_row(row, result):
    """Complete a single-epoch row from its fit (an exception if it failed).

    A failed refit keeps its row with ``flags_noshear = -1``.
    """
    if isinstance(result, Exception):
        res, psf_res, psf_orig_res = {}, None, None
    else:
        res, psf_res, psf_orig_res = result
    for name in MCAL_TYPES:
        fit = res.get(name, {})
        g = np.asarray(fit.get("g", (np.nan, np.nan)))
        g_cov = np.asarray(fit.get("g_cov", np.full((2, 2), np.nan)))
        row[f"g1_{name}"] = g[0]
        row[f"g2_{name}"] = g[1]
        row[f"g1g1_cov_{name}"] = g_cov[0, 0]
        row[f"g2g2_cov_{name}"] = g_cov[1, 1]
        row[f"g1g2_cov_{name}"] = g_cov[0, 1]
        row[f"T_{name}"] = fit.get("T", np.nan)
        row[f"s2n_{name}"] = fit.get("s2n", fit.get("s2n_r", np.nan))
        row[f"flux_{name}"] = fit.get("flux", np.nan)
        row[f"flags_{name}"] = get_type_flags(fit) if fit else -1
    for family, psf in (("reconv", psf_res), ("orig", psf_orig_res)):
        psf = psf or {
            "g_psf": (np.nan, np.nan), "T_psf": np.nan,
        }
        row[f"g1_psf_{family}"] = psf["g_psf"][0]
        row[f"g2_psf_{family}"] = psf["g_psf"][1]
        row[f"T_psf_{family}"] = psf["T_psf"]
    return row


class ObjectJob(NamedTuple):
    """One object queued for a backend: its stamps and per-object priors.

    ``rows`` (per-image detection only) are the detections its stamp fits.
    """
    obj_id: int
    i_tile: int
    stamp: "Postage_stamp"
    prior: object
    rng: np.random.RandomState
    rows: object = None


class PerImageResult(NamedTuple):
    """Return of :func:`do_per_image_metacal`.

    Attributes
    ----------
    rows : list of dict
        One ``{metacal type: result}`` per slot (see
        :func:`.numba_metacal.metacal_fit_per_image`).
    reconv, orig : dict
        As :class:`MetacalResult`.
    """

    rows: list
    reconv: dict
    orig: dict


def fitted_epochs(stamp):
    """The names of the epochs :func:`build_observations` kept."""
    failed = {name for name, _ in stamp.epoch_failures}
    return [name for name in stamp.epoch_names if name not in failed]


def patch_observations(stamp, options):
    """A patch's observations: every pixel's light kept, defects marked.

    ``defect_weighting`` symmetrizes a defect about the galaxy at a stamp's
    centre, and a patch has none.
    """
    keep = ("defect_fill", "weight_source", "metacal_noise")
    return build_observations(
        stamp, None, blend_handling="none", defect_weighting="hole",
        **{k: options[k] for k in keep}
    )


def named_epochs(rows, stamp):
    """``rows`` with their epochs' indices on ``stamp`` turned into names."""
    names = fitted_epochs(stamp)
    for row in rows:
        row["epochs"] = {names[e] for e in row["epochs"]}
    return rows


class StockBackend:
    """One object at a time on the CPU, through :func:`do_ngmix_metacal`.

    Its ``backend`` keyword picks the engine there: stock ngmix and
    esheldon/metacal, or numba. An object whose fit with its HSC z stamp
    raises is refitted on the epochs alone with a fresh position seed, so it
    comes out exactly as an epochs-only run measures it; the joint fit's
    exception stays in ``stamp.z_failure``.
    """

    batch_size = 1

    def __init__(self, per_image=False, **kwargs):
        self._per_image = per_image
        self._kwargs = kwargs

    def _fit(self, job):
        fit = do_per_image_metacal if self._per_image else do_ngmix_metacal
        extra = {"rows": job.rows} if self._per_image else {}
        try:
            return fit(
                job.stamp, job.prior, job.rng,
                object_number=job.obj_id, **extra, **self._kwargs,
            )
        except Exception as err:
            if job.stamp.z is None:
                return err
            job.stamp.z, job.stamp.z_psf, job.stamp.z_failure = None, None, err
        job.stamp.epoch_failures.clear()
        prior, rng = object_prior(job.stamp)
        return self._fit(job._replace(prior=prior, rng=rng))

    def fit(self, jobs):
        """Fit each job: a MetacalResult, or the exception it raised."""
        return [self._fit(job) for job in jobs]

    def detect(self, stamps, owners):
        """Per-image detection's rows on each patch.

        Parameters
        ----------
        stamps : list of Postage_stamp
            One per patch (:meth:`.exposures.Exposures.stamps`).
        owners : list of callable
            Each patch's ``owns`` (:func:`.per_image_detection.patch_rows`).

        Returns
        -------
        list
            Per patch, its list of :class:`.per_image_detection.Row`, or the
            exception that kept it from being searched.
        """
        from shapepipe.modules.ngmix_package import numba_metacal

        out = []
        for stamp, owns in zip(stamps, owners):
            try:
                obs = patch_observations(stamp, self._kwargs)
                rows = named_epochs(numba_metacal.detect_patch(obs, owns), stamp)
            except Exception as err:
                rows = err
            out.append(rows)
        return out

    def single_epoch(self, jobs):
        """Single-epoch refit rows of each job."""
        return [
            [single_epoch_row(row, self._fit(one))
             for row, one in single_epoch_jobs(job.stamp, job.obj_id)]
            for job in jobs
        ]


class JaxBackend(StockBackend):
    """Batched metacal and fits in JAX (GPU), see ``jax_backend``.

    Observations are built on the CPU exactly as for the stock backend;
    metacal and the fits of a whole batch of objects run on the device: in
    this process, or, with ``SP_NGMIX_SERVER`` naming its socket, in the
    node's :mod:`.gpu_server`, which batches every ngmix process's objects.
    """

    batch_size = 1024

    def __init__(self, per_image=False, **kwargs):
        super().__init__(**kwargs)
        self._per_image = per_image
        self._obs_kwargs = {
            k: v for k, v in kwargs.items() if k != "metacal_psf"
        }
        engine = {
            "metacal_noise": kwargs.get("metacal_noise", METACAL_NOISE),
            "metacal_psf": kwargs.get("metacal_psf", METACAL_PSF),
        }
        if os.environ.get("SP_NGMIX_SERVER"):
            from shapepipe.modules.ngmix_package.batches import fit_remote
            from shapepipe.modules.ngmix_package.gpu_server import ServerClient

            client = ServerClient(os.environ["SP_NGMIX_SERVER"], **engine)
            self._run = lambda objs, cs, program="pipeline": fit_remote(
                client, objs, cs, program
            )
        else:
            from shapepipe.modules.ngmix_package.jax_backend import JaxEngine

            self._run = JaxEngine(**engine).run
        # The patches of the next batch are searched while one is fitted.
        run, lock = self._run, Lock()

        def one_at_a_time(*args):
            with lock:
                return run(*args)

        self._run = one_at_a_time

    def detect(self, stamps, owners):
        from ngmix.gexceptions import BootPSFFailure
        from shapepipe.modules.ngmix_package import per_image_detection as pid
        from shapepipe.modules.ngmix_package.batches import obs_arrays

        out = [None] * len(stamps)
        built = {}
        for k, stamp in enumerate(stamps):
            try:
                built[k] = patch_observations(stamp, self._obs_kwargs)
            except Exception as err:
                out[k] = err
        objs = [obs_arrays(o) for o in built.values()]
        for (k, gal_obs), o, m in zip(
            built.items(), objs, self._run(objs, [1.0] * len(objs), "patches"),
        ):
            n_e = len(gal_obs)
            if not np.all(m["psf_ok"][:n_e]):
                out[k] = BootPSFFailure("adaptive moments failed on the PSF stamp")
                continue
            coadder = pid.coadder_from_arrays(
                o["jac"], o["offset"], o["weight"], pid.defect_masks(gal_obs),
                m["nvf"][:n_e], m["tables"][:n_e], m["sigma"][:n_e],
            )
            out[k] = named_epochs(
                pid.patch_rows(coadder, m["images"][:, :n_e], owners[k]), stamps[k]
            )
        return out

    def _build_z_obs(self, job):
        blend = (
            "none" if self._per_image
            else self._obs_kwargs.get("blend_handling", "noisefill")
        )
        z_kw = {
            k: self._obs_kwargs[k]
            for k in (
                "centroid_source", "defect_weighting",
                "defect_fill", "metacal_noise",
            )
            if k in self._obs_kwargs
        }
        if not self._per_image:
            z_kw["object_number"] = job.obj_id
            if "dilate_neighbour" in self._obs_kwargs:
                z_kw["dilate_neighbour"] = self._obs_kwargs["dilate_neighbour"]
        return z_observation(job.stamp, job.rng, blend, **z_kw)

    def _retry_without_z(self, jobs, out, retry_items):
        """Refit objects whose joint z step failed on their r epochs alone."""
        if not retry_items:
            return
        retry_jobs = []
        for k, err in retry_items:
            job = jobs[k]
            job.stamp.z, job.stamp.z_psf, job.stamp.z_failure = None, None, err
            job.stamp.epoch_failures.clear()
            prior, rng = object_prior(job.stamp)
            retry_jobs.append(job._replace(prior=prior, rng=rng))
        for (k, _), res in zip(retry_items, self.fit(retry_jobs)):
            out[k] = res

    def fit(self, jobs):
        from shapepipe.modules.ngmix_package.batches import (
            obs_arrays,
            psf_epoch_fits,
        )

        out = [None] * len(jobs)
        idx, objs, cen_sigmas, z_obs_list = [], [], [], []
        for k, job in enumerate(jobs):
            try:
                obs = build_observations(
                    job.stamp, job.rng, object_number=job.obj_id,
                    **self._obs_kwargs,
                )
            except Exception as err:
                out[k] = err
                continue
            z_obs = None
            if job.stamp.z is not None:
                try:
                    z_obs = self._build_z_obs(job)
                except Exception as err:
                    job.stamp.z = None
                    job.stamp.z_psf = None
                    job.stamp.z_failure = err
            all_obs = list(obs) + ([z_obs] if z_obs is not None else [])
            idx.append(k)
            objs.append(obs_arrays(all_obs, joint=z_obs is not None))
            cen_sigmas.append(job.prior.cen_prior.sigma1)
            z_obs_list.append(z_obs)
        if not idx:
            return out
        retry_items = []
        if self._per_image:
            results = self._fit_per_image(
                [jobs[k] for k in idx], objs, cen_sigmas, z_obs_list
            )
            for k, r in zip(idx, results):
                if isinstance(r, Exception) and jobs[k].stamp.z is not None:
                    retry_items.append((k, r))
                else:
                    out[k] = r
        else:
            raw = self._run(objs, cen_sigmas)
            for k, o, r in zip(idx, objs, raw):
                try:
                    reconv_fits, orig_fits = psf_epoch_fits(
                        r["psf"], len(o["image"])
                    )
                    reconv, orig = split_z_psf(
                        jobs[k].stamp, reconv_fits, orig_fits
                    )
                except Exception as err:
                    if jobs[k].stamp.z is not None:
                        retry_items.append((k, err))
                    else:
                        out[k] = err
                    continue
                out[k] = MetacalResult(r["resdict"], reconv, orig)
        self._retry_without_z(jobs, out, retry_items)
        return out

    def _fit_per_image(self, jobs, objs, cen_sigmas, z_obs_list):
        """Metacal of every stamp, then the cold fits of every row on it.

        @sc [decision:detection.per_image_detection]
        """
        from shapepipe.modules.ngmix_package import per_image_detection as pid
        from shapepipe.modules.ngmix_package.batches import (
            TYPES,
            psf_epoch_fits,
            row_arrays,
        )

        mcal = self._run(objs, cen_sigmas, "metacal")
        results = [None] * len(jobs)
        psfs = {}
        rows, row_cs, owners = [], [], []
        for k, (job, o, m, z_obs) in enumerate(
            zip(jobs, objs, mcal, z_obs_list)
        ):
            n_e, n = o["image"].shape[:2]
            try:
                reconv_fits, orig_fits = psf_epoch_fits(m, n_e)
                psfs[k] = split_z_psf(job.stamp, reconv_fits, orig_fits)
            except Exception as err:
                results[k] = err
                continue
            c = (n - 1) / 2.0
            wts, sigma = m["weights"][:n_e], m["sigma"][:n_e]
            epochs = pid.stamp_epochs(o["jac"], o["offset"], (n, n))
            r_names = fitted_epochs(job.stamp)
            z_bmask = pid.defect_masks([z_obs])[0] if z_obs is not None else None
            z_sigma = sigma[-1] if z_obs is not None else None
            z_psf_wrong = z_obs.meta["psf_wrong"] if z_obs is not None else None
            for row in job.rows:
                joint, n_use, masks, origins = pid.prepare_row_for_stamp(
                    row, epochs, r_names, (n, n),
                    z_bmask, z_sigma, z_psf_wrong,
                )
                rows.append(row_arrays(
                    m["images"][row["type"], :n_use], wts[:n_use] * ~masks,
                    o["jac"][:n_use], origins - c, sigma[:n_use] ** 2,
                    joint=joint,
                ))
                row_cs.append(cen_sigmas[k])
                owners.append((k, row["type"], row))
        per_type = [[[] for _ in TYPES] for _ in objs]
        if rows:
            for (k, t, row), fit in zip(
                owners, self._run(rows, row_cs, "fit_rows")
            ):
                fit.update(pid.detection_columns(row))
                per_type[k][t].append(fit)
        for k in psfs:
            reconv, orig = psfs[k]
            results[k] = PerImageResult(
                rows=pid.slot_rows(per_type[k], TYPES),
                reconv=reconv, orig=orig,
            )
        return results

    def single_epoch(self, jobs):
        per_job = [
            single_epoch_jobs(job.stamp, job.obj_id)
            for job in jobs
        ]
        flat = [one for parts in per_job for _, one in parts]
        results = iter(self.fit(flat))
        return [
            [single_epoch_row(row, next(results)) for row, _ in parts]
            for parts in per_job
        ]


def single_epoch_fits(stamp, obj_id, **kwargs):
    """Single-epoch refit rows of one object with the stock backend."""
    job = ObjectJob(obj_id, -1, stamp, None, None)
    return StockBackend(**kwargs).single_epoch([job])[0]


def make_backend(name, per_image=False, **kwargs):
    """The ngmix backend called ``name`` (one of ``NGMIX_BACKENDS``).

    ``per_image`` selects per-image detection (numba or jax).
    """
    resolved = resolve_ngmix_backend(name)
    if resolved in ("stock", "numba"):
        return StockBackend(backend=resolved, per_image=per_image, **kwargs)
    if resolved == "jax":
        return JaxBackend(per_image=per_image, **kwargs)
    raise ValueError(
        f"Unknown NGMIX_BACKEND {name!r}; expected one of {NGMIX_BACKENDS}"
    )


def write_single_epoch(path, rows):
    """Write the single-epoch refit rows as one FITS table."""
    if not rows:
        return
    cols = [
        fits.Column(
            name=key,
            format="K" if np.issubdtype(np.asarray(rows[0][key]).dtype,
                                        np.integer) else "D",
            array=np.array([row[key] for row in rows]),
        )
        for key in rows[0]
    ]
    tmp = path + ".tmp"
    fits.BinTableHDU.from_columns(cols).writeto(tmp, overwrite=True)
    os.replace(tmp, path)


def build_observations(
    stamp, rng, centroid_source="wcs", blend_handling="noisefill",
    object_number=None, dilate_neighbour=0, defect_weighting=DEFECT_WEIGHTING,
    defect_fill=DEFECT_FILL, weight_source=WEIGHT_SOURCE,
    metacal_noise=METACAL_NOISE,
):
    """Build one object's per-epoch ngmix observations.

    The observations every backend fits (see :func:`do_ngmix_metacal` for
    the parameters). An epoch whose observation raises while being built is
    dropped (failed-epoch-dropped): its name and exception are appended to
    ``stamp.epoch_failures``.

    Returns
    -------
    ngmix.observation.ObsList

    Raises
    ------
    ValueError
        If the stamp has no epoch, or every epoch failed to build.
    """
    n_epoch = len(stamp.gals)
    if n_epoch == 0:
        raise ValueError("0 epoch to process")

    gal_obs_list = ObsList()
    for n_e in range(n_epoch):
        bkg_rms = stamp.bkg_rms[n_e] if len(stamp.bkg_rms) > n_e else None
        try:
            gal_obs = make_ngmix_observation(
                stamp.gals[n_e],
                stamp.weights[n_e],
                stamp.flags[n_e],
                stamp.psfs[n_e],
                stamp.jacobs[n_e],
                rng,
                bkg_rms=bkg_rms,
                centroid_source=centroid_source,
                offset=(
                    stamp.offsets[n_e] if n_e < len(stamp.offsets) else None
                ),
                psf_offset=(
                    stamp.psf_offsets[n_e]
                    if n_e < len(stamp.psf_offsets) else None
                ),
                blend_handling=blend_handling,
                seg=stamp.segs[n_e] if n_e < len(stamp.segs) else None,
                object_number=object_number,
                dilate_neighbour=dilate_neighbour,
                neighbour=(
                    stamp.neighbours[n_e]
                    if n_e < len(stamp.neighbours) else None
                ),
                defect_weighting=defect_weighting,
                defect_fill=defect_fill,
                weight_source=weight_source,
                metacal_noise=metacal_noise,
                unit_noise=stamp.unit_noise[n_e] if stamp.unit_noise else None,
            )
        except Exception as err:
            stamp.epoch_failures.append((
                stamp.epoch_names[n_e]
                if n_e < len(stamp.epoch_names) else str(n_e),
                err,
            ))
            continue
        gal_obs_list.append(gal_obs)
    if len(gal_obs_list) == 0:
        raise ValueError(
            f"all {n_epoch} epochs failed to build an observation"
        )
    return gal_obs_list


def z_observation(stamp, rng, blend_handling, **kwargs):
    """The observation of an object's HSC z stamp (``stamp.z``), or ``None``.

    Built as an epoch's is (:func:`make_ngmix_observation`), after the
    epochs' so that their random numbers do not depend on it. Its weight is
    the sky inverse variance :meth:`HscZBand.stamps` gives it.

    @sc [decision:shape_measurement.hsc_z_band]
    """
    if stamp.z is None:
        return None
    z = dict(stamp.z)
    psf_wrong = z.pop("psf_wrong")
    obs = make_ngmix_observation(
        rng=rng, blend_handling=blend_handling,
        weight_source="exposure_weight", **kwargs, **z,
    )
    obs.update_meta_data({"psf_wrong": psf_wrong})
    return obs


def split_z_psf(stamp, reconv_fits, orig_fits):
    """Epoch averages of the two PSF families; z's own go to ``stamp.z_psf``."""
    if stamp.z is not None:
        stamp.z_psf = {
            "reconv": _average_psf_fits(reconv_fits[-1:]),
            "orig": _average_psf_fits(orig_fits[-1:]),
        }
        reconv_fits, orig_fits = reconv_fits[:-1], orig_fits[:-1]
    return _average_psf_fits(reconv_fits), _average_psf_fits(orig_fits)


def do_per_image_metacal(
    stamp, prior, rng, rows, centroid_source="wcs",
    blend_handling="none", object_number=None, dilate_neighbour=0,
    metacal_psf=METACAL_PSF, defect_weighting=DEFECT_WEIGHTING,
    defect_fill=DEFECT_FILL, weight_source=WEIGHT_SOURCE,
    metacal_noise="fusion", backend="numba",
):
    """Metacalibrate one stamp and fit the rows detected on each image.

    The per-image detection counterpart of :func:`do_ngmix_metacal`, on the
    numba engine (:func:`.numba_metacal.metacal_fit_per_image`). The
    observations carry no neighbour treatment: the neighbours' light is
    metacalibrated with the object's, and each image's rows mask the
    neighbours that image detects. An HSC z stamp (``stamp.z``) joins the
    fits as a second band.

    Parameters
    ----------
    rows : list of per_image_detection.Row
        The detections the stamp fits.
    The others
        As :func:`do_ngmix_metacal`; ``blend_handling`` must be ``"none"``
        and ``backend`` ``"numba"``.

    Returns
    -------
    PerImageResult

    @sc [decision:detection.per_image_detection]
    """
    from shapepipe.modules.ngmix_package import numba_metacal

    if blend_handling != "none" or backend != "numba":
        raise ValueError(
            "per-image detection builds its observations with"
            + " blend_handling='none' and fits with the numba engine here,"
            + f" not {blend_handling!r} and {backend!r}"
        )
    gal_obs_list = build_observations(
        stamp, rng, centroid_source=centroid_source, blend_handling="none",
        object_number=object_number, defect_weighting=defect_weighting,
        defect_fill=defect_fill, weight_source=weight_source,
        metacal_noise=metacal_noise,
    )
    z_obs = z_observation(
        stamp, rng, "none", centroid_source=centroid_source,
        defect_weighting=defect_weighting, defect_fill=defect_fill,
        metacal_noise=metacal_noise,
    )
    rows, reconv_fits, orig_fits = numba_metacal.metacal_fit_per_image(
        gal_obs_list, fitted_epochs(stamp), prior, rows, z_obs
    )
    reconv, orig = split_z_psf(stamp, reconv_fits, orig_fits)
    return PerImageResult(rows=rows, reconv=reconv, orig=orig)


def do_ngmix_metacal(
    stamp, prior, rng, centroid_source="wcs",
    blend_handling="noisefill", object_number=None, dilate_neighbour=0,
    metacal_psf=METACAL_PSF, defect_weighting=DEFECT_WEIGHTING,
    defect_fill=DEFECT_FILL, weight_source=WEIGHT_SOURCE,
    metacal_noise=METACAL_NOISE, backend=NGMIX_BACKEND,
):
    """Do Ngmix Metacal.

    Performs metacalibration on a single multi-epoch object and returns the
    joint shape measurement with NGMIX.

    @sc [decision:shape_measurement.epoch_masked_fraction_cut,label:operations] failed-epoch-dropped
    An epoch whose observation raises while being built (for example the
    non-finite interpolant guard in :func:`prepare_ngmix_weights`) is
    dropped and the object is fitted on its other epochs. The epoch's name
    and exception are appended to ``stamp.epoch_failures``; the caller logs
    them and writes their count as ``n_epoch_failed``. Errors outside
    building the observations propagate.

    Parameters
    ----------
    stamp : Postage_stamp
        Postage stamps for all epochs of one galaxy.
    prior : ngmix.joint_prior.PriorSimpleSep
        Priors for the fitting parameters.
    rng : numpy.random.RandomState
        Random state for guesses and priors.
    centroid_source : {"wcs", "hsm"}, optional
        How to place the galaxy Jacobian origin; passed through to
        :func:`make_ngmix_observation`. The default is ``"wcs"`` (the
        coadd-centroid offset in ``stamp.offsets``, propagated from the stamp
        extractor); ``"hsm"`` uses the adaptive-moment centroid from the
        stamp pixels — see that function.
    blend_handling : {"noisefill", "uberseg"}, optional
        Neighbour treatment passed through to
        :func:`make_ngmix_observation`; the default ``"noisefill"``
        zero-weights and noise-fills the pixels of ``stamp.neighbours``.
        ``"uberseg"`` consumes ``stamp.segs`` and ``object_number``.
    object_number : int, optional
        Central object's segmentation label — its SExtractor ``NUMBER``
        (``obj_id``), authoritative because seg labels are the NUMBERs of the
        same SE run (shapepipe#776). Required for ``blend_handling="uberseg"``
        (ignored otherwise).
    dilate_neighbour : int, optional
        Neighbour-mask dilation iterations passed through to
        :func:`make_ngmix_observation` under ``blend_handling="uberseg"``.
    metacal_psf : {"fitgauss", "gauss", "dilate", "azgauss"}, optional
        The metacal reconvolution-kernel scheme passed to ngmix as
        ``metacal_pars['psf']``. The default ``"fitgauss"`` fits a Gaussian to
        the PSF and rounds it (``MetacalFitGaussPSF``); ``"gauss"`` reconvolves
        with a fixed round Gaussian sized from the PSF (``MetacalGaussPSF``);
        ``"dilate"`` dilates the original PSF; ``"azgauss"`` (ngmix >= 2.4.1) is
        a noise-robust variant of ``"gauss"``. This kernel is a SEPARATE object
        from the PSF-model fit (the ``psf_runner`` above) — it only sets the
        round PSF that metacal reconvolves with after shearing, so it moves the
        metacal *response* (and therefore the recovered shear) but never reaches
        the deconvolution, which is by the PSF image.
    defect_weighting : str, optional
        Interpolated-defect weighting (one of ``DEFECT_WEIGHTINGS``) passed
        through to :func:`make_ngmix_observation`.
    defect_fill : str, optional
        Defect fill (one of ``DEFECT_FILLS``) passed through to
        :func:`make_ngmix_observation`.
    weight_source : str, optional
        Per-pixel inverse-variance weight source (one of ``WEIGHT_SOURCES``)
        passed through to :func:`make_ngmix_observation`.
    backend : {"stock", "numba"}, optional
        Engine for metacal and the fits, given the same observations.
        ``"stock"`` (default) runs ngmix and esheldon/metacal; ``"numba"``
        runs :func:`~shapepipe.modules.ngmix_package.numba_metacal.metacal_fit`
        (fitgauss only), whose reconvolution PSF is the analytic round
        Gaussian.

    Returns
    -------
    MetacalResult
        Named 3-tuple ``(resdict, reconv, orig)``: the MetacalBootstrapper
        result dict, the averaged metacal *reconvolution*-kernel PSF dict
        (:func:`average_multiepoch_psf`), and the averaged *original* image-PSF
        dict (:func:`average_original_psf`). The two PSF dicts share keys but
        describe different PSFs; the named fields guard against transposing
        them. Unpacks positionally as ``resdict, psf_res, psf_orig_res``.
        A stamp carrying an HSC z stamp (``stamp.z``, numba backend) is
        fitted jointly on its epochs and z as two bands, and gets
        ``stamp.z_psf``, the z band's two PSF fits; the PSF dicts returned
        are the epochs'.

    Raises
    ------
    ValueError
        If the stamp has no epoch, or every epoch failed to build.
    @sc [decision:shape_measurement.defect_fill,decision:shape_measurement.metacal_scheme,decision:shape_measurement.defect_weighting,decision:shape_measurement.hsc_z_band]
    """
    gal_obs_list = build_observations(
        stamp, rng, centroid_source=centroid_source,
        blend_handling=blend_handling, object_number=object_number,
        dilate_neighbour=dilate_neighbour, defect_weighting=defect_weighting,
        defect_fill=defect_fill, weight_source=weight_source,
        metacal_noise=metacal_noise,
    )

    if backend == "numba":
        from shapepipe.modules.ngmix_package import numba_metacal

        z_obs = z_observation(
            stamp, rng, blend_handling, centroid_source=centroid_source,
            object_number=object_number, dilate_neighbour=dilate_neighbour,
            defect_weighting=defect_weighting, defect_fill=defect_fill,
            metacal_noise=metacal_noise,
        )
        resdict, reconv_fits, orig_fits = numba_metacal.metacal_fit(
            gal_obs_list, prior, metacal_noise, z_obs
        )
        reconv, orig = split_z_psf(stamp, reconv_fits, orig_fits)
        return MetacalResult(resdict=resdict, reconv=reconv, orig=orig)

    runner, psf_runner = make_runners(prior, rng)

    # Fit the ORIGINAL (psfex/mccd) PSF before metacal reconvolves it. Use a
    # psf_runner seeded from a snapshot of rng's state so this prefit does NOT
    # advance the rng that boot.go consumes below — keeping the galaxy/shear
    # results bit-identical to the no-prefit branch. average_original_psf fits a
    # COPY of each gal_obs.psf, so gal_obs_list also reaches boot.go pristine.
    prefit_rng = np.random.RandomState()
    prefit_rng.set_state(rng.get_state())
    _, prefit_psf_runner = make_runners(prior, prefit_rng)
    psf_orig_res = average_original_psf(gal_obs_list, prefit_psf_runner)

    if metacal_noise == "fixnoise":
        metacal_pars = {
            'types': ['noshear', '1p', '1m', '2p', '2m'],
            'step': 0.01,
            'psf': metacal_psf,
            'fixnoise': True,
            'use_noise_image': True,
        }
        boot = ngmix.metacal.MetacalBootstrapper(
            runner=runner,
            psf_runner=psf_runner,
            ignore_failed_psf=True,
            rng=rng,
            **metacal_pars,
        )
        resdict, obsdict = boot.go(gal_obs_list)
    elif metacal_noise in ("fusion", "fusion_full"):
        resdict, obsdict = _run_fusion_metacal(
            gal_obs_list=gal_obs_list,
            runner=runner,
            psf_runner=psf_runner,
            rng=rng,
            metacal_psf=metacal_psf,
            full=(metacal_noise == "fusion_full"),
        )
    else:
        raise ValueError(
            f"Unknown metacal_noise {metacal_noise!r}; expected one of "
            f"{METACAL_NOISES}"
        )
    psf_res = average_multiepoch_psf(obsdict)
    del obsdict

    # Each FitModel in resdict retains the full metacal observations
    # (``.obs``, a plain attribute set by FitModel._set_obs) plus the pixel
    # arrays derived from them (``._pixels_list``) — several MB per object.
    # Results accumulate until the SAVE_BATCH flush, and compile_results
    # reads only scalar dict keys, so release the arrays now to keep
    # resident memory flat.
    for _fm in resdict.values():
        if hasattr(_fm, 'obs'):
            _fm.obs = None
        if hasattr(_fm, '_pixels_list'):
            _fm._pixels_list = None

    return MetacalResult(resdict=resdict, reconv=psf_res, orig=psf_orig_res)
