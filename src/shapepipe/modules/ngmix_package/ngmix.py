"""NGMIX.

Per-image metadetection and multi-epoch Gaussian shape measurement.

:Authors: Lucie Baumont, Axel Guinot

"""

import functools
import os
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from itertools import compress
from threading import Lock
from typing import NamedTuple

import galsim
import ngmix
import numpy as np
from astropy.io import fits
from astropy.wcs.utils import proj_plane_pixel_area
from modopt.math.stats import sigma_mad
from ngmix.observation import Observation, ObsList
from numba import njit
from scipy.ndimage import affine_transform
from scipy.sparse import coo_array
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from shapepipe.modules.ngmix_package.batches import PRIOR_PARS, PSF_NOISE
from shapepipe.modules.ngmix_package.defect_interpolation import (
    fourfold,
    interpolable_defects,
    interpolate_defects,
)
from shapepipe.modules.ngmix_package.exposures import (
    DOUBLE,
    N_PATCHES,
    PATCH_SIZE,
    WING_SIZE,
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
from shapepipe.utilities.hsc import with_missing_light

# How interpolated defects are weighted: "fourfold_zero" zeroes the weight on
# the defect and its three quarter-turn copies about the stamp centre (used on
# 51-px object stamps); "hole" leaves only the defect at weight 0 (used on
# 255-px detection patches, which have no central galaxy).
DEFECT_WEIGHTINGS = ("fourfold_zero", "hole")
# @sc [decision:shape_measurement.defect_weighting]
DEFECT_WEIGHTING = "fourfold_zero"

# Cosmic-ray bit of the exposure flags weightmask writes
# (weightmask.contract.QualityBit.COSMIC_RAY).
COSMIC_RAY = 4

# @sc [decision:shape_measurement.defect_fill] cosmic-ray-run
# Longest row or column run of a cosmic ray's pixels, its unflagged edge
# included, that is interpolated: a compact patch has kept pixels all around
# it, unlike a bleed of the same width.
MAX_COSMIC_RAY_RUN = 7

# Per-pixel inverse-variance weight source:
#   "bkg_rms"         — 1 / bkg_rms**2 (or scalar 1 / sigma_mad**2 when None);
#   "exposure_weight" — calibrated exposure weight map directly (flux-rescaled
#                       as weight / Fscale**2), with matching noise sigma
#                       1 / sqrt(weight).
WEIGHT_SOURCES = ("bkg_rms", "exposure_weight")
# @sc [decision:shape_measurement.galaxy_pixel_weights]
WEIGHT_SOURCE = "bkg_rms"

# Maximum raw defect fraction allowed on an HSC z stamp.
# @sc [decision:shape_measurement.epoch_masked_fraction_cut]
EPOCH_MASKED_FRACTION_CUT = 0.10

# @sc [decision:shape_measurement.metacal_scheme]
METACAL_TYPES = ("noshear", "1p", "1m", "2p", "2m")

# Engine computing metacal (FusionFilter, fitgauss target) and the multi-epoch
# Gaussian fits: "numba" (alias "cpu") runs on CPUs, "jax" (alias "gpu") runs
# batched on a GPU, and "auto" selects "jax" when a GPU or SP_NGMIX_SERVER is
# available and "numba" otherwise.
NGMIX_BACKENDS = ("numba", "jax", "auto", "gpu", "cpu")
# @sc [decision:shape_measurement.metacal_engine]
NGMIX_BACKEND = "numba"


def resolve_ngmix_backend(backend):
    """Resolve ``NGMIX_BACKEND`` (including ``auto``/``gpu``/``cpu``) to ``numba`` or ``jax``."""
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
        if (
            os.environ.get("CUDA_VISIBLE_DEVICES", "").strip() not in ("", "-1")
            or os.path.exists("/dev/nvidia0")
        ):
            try:
                import jax
                if jax.devices("gpu"):
                    return "jax"
            except Exception:
                pass
        return "numba"
    return norm


# Columns per-image detection adds to every HDU (see per_image_detection):
# whether the image detected something in the row's slot, how, its existence
# significance, footprint area, the sky position of the fitted centre, and r's
# flux in the aperture and its error (see aperture). Each with its value where
# the image detected nothing, and the final catalogue's type.
PER_IMAGE_COLUMNS = {
    "detected": (0, "int8"),
    "det_status": (-1, "int8"),
    "det_nu": (np.nan, "float32"),
    "det_area": (-1, "int32"),
    "ra": (np.nan, "float64"),
    "dec": (np.nan, "float64"),
    "flux_ap": (np.nan, "float32"),
    "flux_ap_err": (np.nan, "float32"),
}

# The centre [deg] of the stamp a row's five images are fitted on.
STAMP_COLUMNS = ("ra_stamp", "dec_stamp")

# Per-image detection: side [pixels] of the stamps its rows are fitted on, how
# far [pixels] a patch's centre may lie off a CCD that still sees the patch's
# cell, and the patches searched together.
# @sc [decision:postage_stamp_size]
STAMP_SIZE = 51
PATCH_MARGIN = 78
PATCH_BATCH = 24

# What the search multiplies a Subaru coadd's pixels by before it averages them
# with the r exposures': the coadd's zero point to r's, 10^(0.4 (30 - 27)), and
# the flux ratio of a typical faint galaxy, r - z = 0.55 or g - r = 0.6, the
# medians at r = 23 to 24.5 of COSMOS2020's galaxies as Narcissus draws them.
# Such a galaxy then has one flux in every band, and the inverse-variance
# weights are those of its best S/N. They are the same for every galaxy.
DETECTION_SCALE = {
    band: 10 ** (0.4 * (3.0 + colour))
    for band, colour in (("z", -0.55), ("g", 0.6))
}


# Fixed number of per-epoch sky-ivar slots carried from ngmix to make_cat
# (matches config_tile_Mc.ini N_EPOCH_SLOTS).
N_EPOCH_IVAR_SLOTS = 12


def epoch_ivar_columns(n_slots=N_EPOCH_IVAR_SLOTS):
    """Intermediate per-epoch identity and sky-ivar columns in ngmix FITS."""
    cols = []
    for k in range(1, n_slots + 1):
        cols.extend((f"exp_id_{k}", f"exp_ccd_{k}", f"exp_ivar_{k}"))
    return cols


def calibrated_sky_ivar(w_sky, wcs, band, zp=None):
    """Calibrated sky inverse variance in ``uJy^-2 arcsec^2`` (``(uJy^2 / arcsec^2)^-1``).

    Converts a per-pixel sky inverse variance ``w_sky`` [counts^-2] on pixels
    of local area ``Omega_pix = |det J|`` [arcsec^2] at AB zero point ``zp``
    (default ``BAND_ZP[band]``) into ``w_sky * Omega_pix / s_b**2``, where
    ``s_b = counts_to_ujy_factor(band, 0.0, zp=zp)`` [uJy / count].

    Invariant to pixel scale (2x2 rebinning leaves ``w_sky * Omega_pix``
    unchanged) and directly comparable across MegaCam r (0.1857") and HSC g/z
    (0.168"), so ``IVAR_b / (T_fid + T_PSF_b)`` has units of ``uJy^-2``.
    """
    from shapepipe.modules.tractor_package.calibration import counts_to_ujy_factor

    if not np.isfinite(w_sky) or w_sky <= 0.0:
        return 0.0
    pix_area = abs(float(wcs.pixelArea()))
    if not np.isfinite(pix_area) or pix_area <= 0.0:
        return 0.0
    scale = float(counts_to_ujy_factor(band, 0.0, zp=zp))
    return float(w_sky * pix_area / (scale * scale))


def stamp_r_epoch_ivars(stamp, weight_source=WEIGHT_SOURCE, zero_point=None):
    """Per-epoch calibrated sky inverse variances ``[(exp_id, ccd, ivar), ...]``
    and their sum over the kept ``r`` epochs of ``stamp``."""
    failed = {name for name, _ in stamp.epoch_failures}
    total = 0.0
    entries = []
    for i, name in enumerate(stamp.epoch_names):
        if name in failed:
            continue
        weight = stamp.weights[i]
        flag = stamp.flags[i]
        bkg_rms = stamp.bkg_rms[i] if i < len(stamp.bkg_rms) else None
        defect = defect_mask(weight, flag, bkg_rms, weight_source=weight_source)
        clean = ~defect
        if not clean.any():
            w_sky = 0.0
        elif weight_source == "exposure_weight":
            w_sky = float(np.median(weight[clean]))
        elif bkg_rms is not None:
            rms_med = float(np.median(bkg_rms[clean]))
            w_sky = 1.0 / (rms_med * rms_med) if rms_med > 0.0 else 0.0
        else:
            w_pos = weight[clean & (weight > 0)]
            w_sky = float(np.median(w_pos)) if w_pos.size else 0.0
        ivar = calibrated_sky_ivar(w_sky, stamp.jacobs[i], "r", zp=zero_point)
        total += ivar
        try:
            exp_str, ccd_str = name.rsplit("-", 1)
            entries.append((int(exp_str), int(ccd_str), ivar))
        except ValueError:
            pass
    return total, entries


def hsc_columns(band):
    """Columns that a Subaru coadd adds to a table of the ngmix catalogue.

    Per metacal type whether the fit had the band, and the band's S/N, flux,
    and flux in the aperture (:mod:`.aperture`); and per stamp the band's PSF
    shape and size (original and reconvolved, in names containing ``psf``),
    calibrated sky inverse variance (``ivar_<band>``, ``uJy^-2 arcsec^2``),
    and contributing visit count (``n_visits_<band>``). The PSF is NaN and
    ``ivar_<band>`` / ``n_visits_<band>`` are 0 where the stamp has no usable
    coadd in the band; the S/N and fluxes are NaN where the fit did not have
    the band. ``s2n_r``, the S/N of the r epochs alone, joins them once
    (``s2n`` is that of all fitted bands).
    """
    keys = ("hsc", "s2n", "flux", "flux_err", "flux_ap", "flux_ap_err")
    return [f"{key}_{band}" for key in keys] + [
        f"{key}_psf_{family}_{band}"
        for family in ("orig", "reconv") for key in ("g1", "g2", "T")
    ] + [f"ivar_{band}", f"n_visits_{band}"]


class MetacalResult(NamedTuple):
    """Return of :func:`do_ngmix_metacal`: the metacal fit plus both PSFs."""

    resdict: dict
    reconv: dict
    orig: dict


class ObjectJob(NamedTuple):
    """One object queued for a backend: its stamps, per-object prior, and rows."""

    obj_id: int
    i_tile: int
    stamp: "Postage_stamp"
    prior: object
    rng: np.random.RandomState
    rows: object = None


class PerImageResult(NamedTuple):
    """Return of :func:`do_per_image_metacal`: per-slot rows plus both PSFs."""

    rows: list
    reconv: dict
    orig: dict


def get_type_flags(fit):
    """Fit flags of one metacal type, reading absence of evidence of success as failure.

    @sc [decision:catalogue_assembly.failure_sentinels,label:convention] mcal-flags-zero-means-measured
    A flag of 0 means the fit ran, reported success and returned a finite
    shear; no default or fallback may produce 0. Every failure carries one of
    ngmix's own bits (``ngmix.flags``); missing flags or non-finite shears
    return ``ngmix.flags.LM_FUNC_NOTFINITE``.
    """
    notfinite = ngmix.flags.LM_FUNC_NOTFINITE
    flags = int(fit.get("flags", notfinite))
    g = np.asarray(fit.get("g", (np.nan, np.nan)), dtype=float)
    if flags == 0 and not np.all(np.isfinite(g)):
        return notfinite
    return flags


def get_mcal_flags(res):
    """Bitwise OR of :func:`get_type_flags` over :data:`METACAL_TYPES`."""
    return int(np.bitwise_or.reduce(
        [get_type_flags(res.get(name, {})) for name in METACAL_TYPES]
    ))


def get_mcal_types_fail(res):
    """Count of metacal types (0-5) with nonzero :func:`get_type_flags`."""
    return sum(
        get_type_flags(res.get(name, {})) != 0 for name in METACAL_TYPES
    )


def log_run_health(w_log, count, n_fitted, n_flagged):
    """Log an error when a run's metacal fits failed wholesale.

    @sc [label:operations] run-health-logs-not-raises
    Wholesale metacal failure is logged at error level, never raised: one
    empty edge tile must not abort a multi-tile campaign job.
    """
    if count > 0 and n_fitted == 0:
        w_log.error(
            f"ngmix: all {count} objects failed the metacal fit"
            " (0 fitted); writing an empty catalogue. Expected only for a"
            " tile with no usable epochs; otherwise check the exposures,"
            " PSFs and ngmix installation."
        )
    if n_fitted > 0 and n_flagged == n_fitted:
        w_log.error(
            f"ngmix: 100% of {n_fitted} fitted objects carry nonzero"
            " mcal_flags -- the metacal fit failed wholesale; outputs"
            " are unusable."
        )


def empty_metacal_output(hsc_bands=()):
    """Five-HDU empty output dict matching :meth:`Ngmix.compile_results`."""
    # Fixed HDU order so output catalogues stay byte-reproducible.
    names = ["1m", "1p", "2m", "2p", "noshear"]
    if set(names) != set(METACAL_TYPES):
        raise ValueError(
            "compile_results metacal type list is out of sync with METACAL_TYPES"
        )
    cols = [
        "id",
        "n_epoch_model",
        "n_epoch_failed",
        "mcal_types_fail",
        "n_epoch_interp",
        "min_dist_interp",
        "min_dist_noisefill",
        "ivar_r",
        *epoch_ivar_columns(),
        "nfev_fit",
        "g1",
        "g1_err",
        "g2",
        "g2_err",
        "T",
        "T_err",
        "flux",
        "flux_err",
        "s2n",
        "mag",
        "mag_err",
        "flags",
        "mcal_flags",
        "g1_psf_orig",
        "g2_psf_orig",
        "g1_err_psf_orig",
        "g2_err_psf_orig",
        "T_psf_orig",
        "T_err_psf_orig",
        "g1_psf_reconv",
        "g2_psf_reconv",
        "g1_err_psf_reconv",
        "g2_err_psf_reconv",
        "T_psf_reconv",
        "T_err_psf_reconv",
        *(["s2n_r"] if hsc_bands else []),
        *(col for band in hsc_bands for col in hsc_columns(band)),
        *PER_IMAGE_COLUMNS,
        *STAMP_COLUMNS,
    ]
    return {k: {col: [] for col in cols} for k in names}


def per_image_entries(out, fit, row):
    """Append one image's ``PER_IMAGE_COLUMNS`` and ``STAMP_COLUMNS`` to ``out``.

    ``ra`` and ``dec`` are the fitted centre, or the detection centre when the
    fit failed, on the unsheared sky (metacalibration shears positions about
    the stamp centre; a cut on position must not respond to it). ``flux_ap``
    and ``flux_ap_err`` are NaN where the fit failed.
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
    for key in ("flux_ap", "flux_ap_err"):
        out[key].append(fit.get(key, np.nan))


def write_ngmix_fits(output_path, output_dict):
    """Write a compiled five-HDU ngmix results dict to a fresh FITS file."""
    n_hdu = len(output_dict)
    if n_hdu != 5:
        raise IndexError(f"FITS output file data has {n_hdu} HDUs, expected are 5")
    f_out = file_io.FITSCatalogue(
        output_path, open_mode=file_io.BaseCatalogue.OpenMode.ReadWrite
    )
    for key in output_dict:
        f_out.save_as_fits(output_dict[key], ext_name=key.upper())


def get_prior(pixel_scale, rng, T_range=None, F_range=None):
    """Build ngmix joint prior for a 6-parameter Gaussian galaxy model.

    @sc [decision:shape_measurement.fit_priors]
    """
    if T_range is None:
        T_range = [PRIOR_PARS["T_min"], PRIOR_PARS["T_max"]]
    if F_range is None:
        F_range = [PRIOR_PARS["F_min"], PRIOR_PARS["F_max"]]

    return ngmix.joint_prior.PriorSimpleSep(
        cen_prior=ngmix.priors.CenPrior(
            cen1=0.0, cen2=0.0,
            sigma1=pixel_scale, sigma2=pixel_scale,
            rng=rng,
        ),
        g_prior=ngmix.priors.GPriorBA(sigma=PRIOR_PARS["g_sigma"], rng=rng),
        T_prior=ngmix.priors.FlatPrior(minval=T_range[0], maxval=T_range[1], rng=rng),
        F_prior=ngmix.priors.FlatPrior(minval=F_range[0], maxval=F_range[1], rng=rng),
    )


def chunk_rows(n_obj, row_min, row_max):
    """0-based range for a 1-based closed chunk slice; bounds <= 0 are unbounded."""
    start = row_min - 1 if row_min > 0 else 0
    stop = min(row_max, n_obj) if row_max > 0 else n_obj
    return range(start, max(start, stop))


def position_seed(ra, dec, ccd):
    """Deterministic RNG seed from sky position (3-arcsec boxes) and CCD.

    Combines signed box indices via zig-zag fold and Cantor pairing mod 2**32.

    @sc [decision:shape_measurement.ngmix_seed_mode]
    """
    box_x = int(np.floor((ra * 3600) / 3) + (ccd + 1))
    box_y = int(np.floor((dec * 3600) / 3) + (ccd + 2))
    zx = 2 * box_x if box_x >= 0 else -2 * box_x - 1
    zy = 2 * box_y if box_y >= 0 else -2 * box_y - 1
    return ((zx + zy) * (zx + zy + 1) // 2 + zy) % (2 ** 32)


def stamp_seed(stamp):
    """:func:`position_seed` of a :class:`Postage_stamp`'s object."""
    return position_seed(stamp.ra[0], stamp.dec[0], stamp.ccd)


def object_prior(stamp):
    """Return ``(prior, rng)`` seeded from the stamp's sky position."""
    rng = np.random.RandomState(stamp_seed(stamp))
    return get_prior(stamp_pixel_scale(stamp.jacobs), rng), rng


class Tile_cat:
    """Tile detection catalogue positions and object IDs."""

    def __init__(self, cat_path):
        self.cat_path = cat_path
        if cat_path:
            self.get_data(cat_path)

    def get_data(self, cat_path):
        tile_cat = file_io.FITSCatalogue(
            cat_path, SEx_catalogue=True, memmap=True
        )
        tile_cat.open()
        data = tile_cat.get_data()
        self.obj_id = np.copy(data["NUMBER"])
        self.ra = np.copy(data["XWIN_WORLD"])
        self.dec = np.copy(data["YWIN_WORLD"])
        tile_cat.close()


class Postage_stamp:
    """Per-epoch cutouts and metadata for one galaxy or detection patch."""

    def __init__(self, bkg_sub=True):
        self.gals = []
        self.psfs = []
        self.psf_sigmas = []
        self.weights = []
        self.flags = []
        self.bkg_rms = []
        self.jacobs = []
        self.offsets = []
        self.psf_offsets = []
        self.ra = []
        self.dec = []
        self.ccd = None
        self.epoch_names = []
        self.epoch_failures = []
        self.unit_noise = []
        self.n_epoch_interp = 0
        self.min_dist_interp = np.inf
        self.min_dist_noisefill = np.inf
        self.bkg_sub = bkg_sub
        self.hsc = {}  # {band: stamp} of the Subaru coadds, in HSC_BANDS order
        self.hsc_psf = {}
        self.hsc_failure = None

    def keep_epochs(self, names):
        """Drop epochs not in ``names``."""
        keep = [name in names for name in self.epoch_names]
        for key in (
            "gals", "psfs", "weights", "flags", "bkg_rms", "jacobs", "offsets",
            "psf_offsets", "unit_noise", "ra", "dec", "epoch_names",
        ):
            setattr(self, key, list(compress(getattr(self, key), keep)))
        if self.psf_sigmas:
            self.psf_sigmas = list(compress(self.psf_sigmas, keep))

    def record_defects(self, defect, interpolated):
        """Add one epoch to the stamp-wide defect diagnostics.

        @sc [label:schema] defect-diagnostic-columns
        Counts epochs with an interpolated defect pixel and tracks the smallest
        distance in pixels from the stamp centre to an interpolated or
        noise-filled defect pixel (-1 when absent).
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

    def defect_diagnostics(self):
        """Return defect diagnostic columns, with -1 for an absent distance."""
        return {
            "n_epoch_interp": self.n_epoch_interp,
            "min_dist_interp": (
                float(self.min_dist_interp)
                if np.isfinite(self.min_dist_interp) else -1.0
            ),
            "min_dist_noisefill": (
                float(self.min_dist_noisefill)
                if np.isfinite(self.min_dist_noisefill) else -1.0
            ),
        }


def hsc_psf(psf, offset, scale, b_ln, band="g", visit_psf=False):
    """A Subaru ``band`` ('g' or 'z') coadd's PSF stamp, stretched to the size
    of an object's of colour ``b_ln`` about its centre, ``offset`` ``(row, col)``
    from the middle pixel; ``None`` where the stamp has no size to stretch.
    ``scale`` is that of its pixels [arcsec]. Set ``visit_psf=True`` where the
    coadd stacks single-visit ``tael`` PSF models (zero offset)."""
    from tael.colour_term import hsc_dlnT

    shape = galsim.hsm.FindAdaptiveMom(galsim.ImageD(psf), strict=False)
    if shape.error_message:
        return None
    e = shape.observed_shape.e
    T = 2 * (shape.moments_sigma * scale) ** 2 / np.sqrt(1 - e**2)
    stretch = np.exp(hsc_dlnT(band, b_ln, T, visit_psf=visit_psf) / 2)
    centre = np.add(offset, (np.array(psf.shape) - 1) / 2)
    return affine_transform(
        psf, np.full(2, 1 / stretch), centre * (1 - 1 / stretch), order=5,
    ) / stretch**2


def hsc_g_psf(psf, offset, scale, b_ln, visit_psf=False):
    """A Subaru g coadd's PSF stamp, stretched for colour ``b_ln_hsc_g``."""
    return hsc_psf(psf, offset, scale, b_ln, band="g", visit_psf=visit_psf)


class HscBand:
    """The tile's prepared Subaru HSC coadd in z or g, one more band in the search
    and in the ngmix fit.

    Opens the :class:`shapepipe.utilities.hsc.HscCoadd` prepared by the tile
    step, with its image, mask and variance planes mapped read-only from disk
    and its galaxy-calibrated astrometric offset already measured. The image
    is the one Tractor fits, without the sky and the light around stars.

    @sc [decision:shape_measurement.hsc_z_band]
    """

    band = "g"

    def __init__(self, path):
        from shapepipe.utilities.hsc import HscCoadd

        self._coadd = HscCoadd.load_prepared(path)
        self.offset = self._coadd.offset
        self._wcs = galsim.fitswcs.AstropyWCS(wcs=self._coadd.wcs)
        self._pixel_scale = 3600 * np.sqrt(proj_plane_pixel_area(self._coadd.wcs))
        self.n_masked_fraction = 0

    def stamps(self, ra, dec, noise, b_ln=None):
        """Yield a stamp dict per position, or ``None`` where unusable.

        ``b_ln``, in g or z, is each position's colour (``b_ln_hsc_g`` or
        ``b_ln_hsc_z``), which the coadd's PSF is stretched to; without it the
        PSF is the coadd's.
        Either has the light that the coadd's stars have beyond it. The coadd's
        zero point holds for the PSF without that light, so the pixels are
        divided by what the light adds to the PSF's sum, and a star keeps its flux.

        That light lies far from the centre: on the scale of a galaxy the PSF is
        the coadd's over the same sum, and deconvolving by it takes the division
        back out of the noise. The weight is therefore that of the coadd's own
        pixels, while the noise image, which the same PSF deconvolves, is divided
        as they are.
        """
        b = self._coadd.extract_stamps(
            ra, dec, stamp_size=STAMP_SIZE, astrometric_offset=self.offset,
        )
        world = self._coadd.wcs.all_pix2world(b.pixel_pos, 0)
        detected = b.mask & self._coadd.bad_bitmask(("DETECTED",)) != 0
        for k in range(len(b.valid)):
            weight = b.weight[k]
            defect = (weight <= 0) | (b.flag[k] != 0)
            if not b.valid[k]:
                yield None
                continue
            if defect.mean() > EPOCH_MASKED_FRACTION_CUT:
                self.n_masked_fraction += 1
                yield None
                continue
            psf = b.psf[k]
            if b_ln is not None:
                psf = hsc_psf(
                    psf, b.offsets[k], self._pixel_scale, b_ln[k],
                    band=self.band, visit_psf=bool(self._coadd.visit_psfs),
                )
                if psf is None:
                    yield None
                    continue
            full = with_missing_light(
                psf, self._coadd.missing_light, STAMP_SIZE, b.offsets[k]
            )
            total = full.sum() / psf.sum()
            sky = ~defect & ~detected[k]
            w_sky = float(np.median(weight[sky] if sky.any() else weight[~defect]))
            yield dict(
                gal=b.image[k].astype(np.float64) / total,
                weight=np.where(defect, 0.0, w_sky),
                flag=defect.astype(np.int32),
                psf=full / total,
                wcs=self._wcs.jacobian(world_pos=galsim.CelestialCoord(
                    *(x * galsim.degrees for x in world[k])
                )),
                offset=b.offsets[k],
                psf_offset=b.offsets[k],
                unit_noise=[n / total for n in noise(*b.int_pos[k])],
                psf_wrong=b.psf_wrong[k],
                n_visits=int(b.n_visits[k]) if b.n_visits is not None else 0,
            )

    def patches(self, ra, dec, scale, noise):
        """Yield a stamp dict of ``PATCH_SIZE`` pixels per position, times
        ``scale``, for the search, or ``None`` where the coadd shows nothing.

        As a patch of an r exposure, it has the PSF at its centre, centred on
        its stamp and with the light that the coadd's stars have beyond it
        (:func:`shapepipe.utilities.hsc.missing_light`).

        @sc [decision:detection.per_image_detection]
        """
        from shapepipe.modules.ngmix_package.numba_metacal import psf_sigma

        b = self._coadd.extract_stamps(
            ra, dec, stamp_size=PATCH_SIZE, astrometric_offset=self.offset,
            eval_psf=False,
        )
        world = self._coadd.wcs.all_pix2world(b.pixel_pos, 0)
        for k in range(len(b.valid)):
            weight = b.weight[k]
            defect = (weight <= 0) | (b.flag[k] != 0)
            if not b.valid[k] or defect.all():
                yield None
                continue
            psf = self._coadd.psf.evaluate(*b.pixel_pos[k], stamp_size=STAMP_SIZE)
            if psf is None:
                yield None
                continue
            wcs = self._wcs.jacobian(world_pos=galsim.CelestialCoord(
                *(x * galsim.degrees for x in world[k])
            ))
            psf = with_missing_light(psf, self._coadd.missing_light, WING_SIZE)
            psf /= psf.sum()
            _, ok = psf_sigma(psf, np.array(
                [[wcs.dudx, wcs.dudy], [wcs.dvdx, wcs.dvdy]]
            ))
            if not ok:
                yield None
                continue
            yield dict(
                gal=b.image[k].astype(np.float64) * scale,
                weight=np.where(defect, 0.0, np.median(weight[~defect]) / scale**2),
                flag=defect.astype(np.int32),
                psf=np.pad(psf, (PATCH_SIZE - len(psf)) // 2),
                wcs=wcs,
                offset=b.offsets[k],
                unit_noise=noise(*b.int_pos[k]),
            )


class ExposureWCSLog(dict):
    """The exposure WCS log (lock-free ImmutableSqliteDict), decoded once."""

    def __init__(self, path):
        super().__init__()
        self._db = ImmutableSqliteDict(path)

    def names(self):
        """Every exposure in the log, in sorted order."""
        return sorted(k for k in self._db.keys() if k != "TILE_ID")

    def __missing__(self, exp_name):
        self[exp_name] = self._db[exp_name]
        return self[exp_name]

    def close(self):
        self._db.close()

    def __enter__(self):
        return self

    def __exit__(self, *_exc):
        self.close()


class Ngmix:
    """Per-image metadetection and shape measurement over a tile chunk."""

    _weight_source = WEIGHT_SOURCE
    _backend = NGMIX_BACKEND
    _hsc_paths = {}
    _hsc_colour: frozenset[str] = frozenset()

    def __init__(
        self,
        cat_path,
        output_dir,
        file_number_string,
        zero_point,
        w_log,
        exposures,
        sed=None,
        id_obj_min=-1,
        id_obj_max=-1,
        weight_source=WEIGHT_SOURCE,
        backend=NGMIX_BACKEND,
        hsc_paths=None,
        hsc_g_colour=False,
        hsc_z_colour=False,
    ):
        if weight_source not in WEIGHT_SOURCES:
            raise ValueError(
                f"Unknown WEIGHT_SOURCE '{weight_source}'; expected one of"
                + f" {WEIGHT_SOURCES}"
            )
        if backend not in NGMIX_BACKENDS:
            raise ValueError(
                f"Unknown NGMIX_BACKEND '{backend}'; expected one of"
                + f" {NGMIX_BACKENDS}"
            )

        self._tile_cat_path = cat_path
        self._output_dir = output_dir
        self._file_number_string = file_number_string
        self._zero_point = zero_point
        self._w_log = w_log
        self._exposures = exposures
        self._sed = sed
        self._id_obj_min = id_obj_min
        self._id_obj_max = id_obj_max
        self._weight_source = weight_source
        self._backend = resolve_ngmix_backend(backend)
        self._hsc_paths = hsc_paths or {}
        self._hsc_colour = frozenset(
            band for band, on in (("g", hsc_g_colour), ("z", hsc_z_colour))
            if on and sed is not None
        )

        self._w_log.info(
            "Per-object RNG seeded from sky position (ngmix#796): results are"
            " invariant to how the tile is split into chunks"
        )

    def compile_results(self, results):
        """Compile per-object metacal results into the five-HDU output dict."""
        output_dict = empty_metacal_output(hsc_bands=self._hsc_paths)
        names = list(output_dict)
        for row in results:
            mcal_flags = get_mcal_flags(row)
            mcal_types_fail = get_mcal_types_fail(row)
            for name in names:
                fit = row.get(name, {})
                flags = get_type_flags(fit)

                flux = fit.get("flux", np.nan)
                flux_err = fit.get("flux_err", np.nan)
                g = np.asarray(fit.get("g", (np.nan, np.nan)))
                g_cov = np.asarray(
                    fit.get("g_cov", np.full((2, 2), np.nan))
                )
                T_gal = fit.get("T", np.nan)
                T_gal_err = fit.get("T_err", np.nan)

                mag = -2.5 * np.log10(flux) + self._zero_point
                mag_err = np.abs(-2.5 * flux_err / (flux * np.log(10)))

                out = output_dict[name]
                out["id"].append(row["obj_id"])
                out["n_epoch_model"].append(row["n_epoch_model"])
                out["n_epoch_failed"].append(row["n_epoch_failed"])
                out["mcal_types_fail"].append(mcal_types_fail)
                for key in ("n_epoch_interp", "min_dist_interp", "min_dist_noisefill"):
                    out[key].append(row[key])
                out["ivar_r"].append(float(row.get("ivar_r", 0.0)))
                exp_ivars = row.get("exp_ivars", ())
                for slot_i in range(N_EPOCH_IVAR_SLOTS):
                    k1 = slot_i + 1
                    if slot_i < len(exp_ivars):
                        eid, eccd, eiv = exp_ivars[slot_i]
                        out[f"exp_id_{k1}"].append(int(eid))
                        out[f"exp_ccd_{k1}"].append(int(eccd))
                        out[f"exp_ivar_{k1}"].append(float(eiv))
                    else:
                        out[f"exp_id_{k1}"].append(-1)
                        out[f"exp_ccd_{k1}"].append(-1)
                        out[f"exp_ivar_{k1}"].append(0.0)
                out["nfev_fit"].append(fit.get("nfev", -1))
                for psf_key in (
                    "g1_psf_orig", "g2_psf_orig",
                    "g1_err_psf_orig", "g2_err_psf_orig",
                    "T_psf_orig", "T_err_psf_orig",
                    "g1_psf_reconv", "g2_psf_reconv",
                    "g1_err_psf_reconv", "g2_err_psf_reconv",
                    "T_psf_reconv", "T_err_psf_reconv",
                ):
                    out[psf_key].append(row[psf_key])

                out["g1"].append(g[0])
                out["g2"].append(g[1])
                out["g1_err"].append(np.sqrt(g_cov[0, 0]))
                out["g2_err"].append(np.sqrt(g_cov[1, 1]))
                out["T"].append(T_gal)
                out["T_err"].append(T_gal_err)
                out["flux"].append(flux)
                out["flux_err"].append(flux_err)
                out["mag"].append(mag)
                out["mag_err"].append(mag_err)

                if "s2n" in fit:
                    out["s2n"].append(fit["s2n"])
                elif "s2n_r" in fit:
                    out["s2n"].append(fit["s2n_r"])
                elif flags != 0:
                    out["s2n"].append(np.nan)
                else:
                    raise KeyError("No SNR key (s2n, s2n_r) found in results")

                out["flags"].append(flags)
                out["mcal_flags"].append(mcal_flags)

                per_image_entries(out, fit, row)

                if self._hsc_paths:
                    out["s2n_r"].append(fit.get("s2n_r", fit.get("s2n", np.nan)))
                for band in self._hsc_paths:
                    joint = fit.get(f"hsc_{band}", 0)
                    out[f"hsc_{band}"].append(joint)
                    for col in hsc_columns(band)[1:]:
                        if "psf" in col:
                            out[col].append(row[col])
                        elif col.startswith("ivar_"):
                            out[col].append(float(row.get(col, 0.0)))
                        elif col.startswith("n_visits_"):
                            out[col].append(int(row.get(col, 0)))
                        else:
                            out[col].append(fit.get(col, np.nan) if joint else np.nan)

        return output_dict

    def get_output_path(self, directory):
        """Return path of output ngmix catalogue file."""
        return f"{directory}/ngmix{self._file_number_string}.fits"

    def save_results(self, output_dict):
        """Write compiled results to the chunk's FITS file in one pass."""
        write_ngmix_fits(self.get_output_path(self._output_dir), output_dict)

    def log_mean_ellipticity(self):
        """Log mean ellipticity from NOSHEAR HDU to the run log.

        @sc [label:schema] mean-ellipticity-reconvolution-psf
        Uses the reconvolution PSF family for the diagnostic T/T_psf_reconv
        summary cut.
        """
        output_path = self.get_output_path(self._output_dir)
        try:
            with fits.open(output_path) as hdul:
                d = hdul["NOSHEAR"].data
                g1 = d["g1"].astype(float)
                g2 = d["g2"].astype(float)
                flags = d["flags"]
                mcal_flags = d["mcal_flags"]
                s2n = d["s2n"].astype(float)
                T = d["T"].astype(float)
                Tpsf = d["T_psf_reconv"].astype(float)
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

        with np.errstate(invalid="ignore"):
            mask = (
                (flags == 0)
                & (mcal_flags == 0)
                & (s2n >= 10.0)
                & (s2n <= 500.0)
                & (T / Tpsf >= 0.5)
            )
        _log_stats(g1[mask], g2[mask], "SNR in [10, 500], T/T_psf_reconv >= 0.5")

    def process(self):
        """Search patches, fit detected rows, and write the chunk catalogue.

        @sc [decision:shape_measurement.fit_initialisation,decision:shape_measurement.ngmix_seed_mode,decision:shape_measurement.galaxy_model]
        """
        tile_cat = Tile_cat(self._tile_cat_path)
        n_hsc = Counter()
        final_res = []
        n_ngmix_fail = 0
        n_fitted = 0
        n_flagged = 0
        tally = Counter()

        def fit_and_record(jobs):
            nonlocal n_ngmix_fail, n_fitted, n_flagged
            results = backend.fit(jobs)
            for job, result in zip(jobs, results):
                obj_id, stamp = job.obj_id, job.stamp
                tally["failed"] += len(stamp.epoch_failures)
                for epoch_name, err in stamp.epoch_failures:
                    self._w_log.warning(
                        f"ngmix: tile {self._file_number_string} object"
                        + f" {obj_id} epoch {epoch_name} dropped:"
                        + f" {type(err).__name__}: {err}"
                    )
                if stamp.hsc_failure is not None:
                    self._w_log.info(
                        f"ngmix: joint fit failed for object ID={obj_id}"
                        + f" ({type(stamp.hsc_failure).__name__}:"
                        + f" {stamp.hsc_failure}); refitted on r"
                    )
                if isinstance(result, Exception):
                    self._w_log.info(
                        f"ngmix failed for object ID={obj_id}."
                        + f"\nMessage: {result}"
                    )
                    n_ngmix_fail += 1
                    continue
                psf_res, psf_orig_res = result.reconv, result.orig
                rows = [
                    dict(row, ra_stamp=stamp.ra[0], dec_stamp=stamp.dec[0])
                    for row in result.rows
                ]
                n_fitted += 1
                if rows and all(get_mcal_flags(r) != 0 for r in rows):
                    n_flagged += 1
                ivar_r, exp_ivars = stamp_r_epoch_ivars(
                    stamp,
                    weight_source=self._weight_source,
                    zero_point=self._zero_point,
                )
                hsc_calib = {}
                for band in self._hsc_paths:
                    cut = stamp.hsc.get(band)
                    if cut is not None:
                        clean = (cut["weight"] > 0) & (cut["flag"] == 0)
                        w_sky = (
                            float(np.median(cut["weight"][clean]))
                            if clean.any() else 0.0
                        )
                        hsc_calib[f"ivar_{band}"] = calibrated_sky_ivar(
                            w_sky, cut["wcs"], band
                        )
                        hsc_calib[f"n_visits_{band}"] = int(cut.get("n_visits", 0))
                    else:
                        hsc_calib[f"ivar_{band}"] = 0.0
                        hsc_calib[f"n_visits_{band}"] = 0
                for res in rows:
                    res["obj_id"] = obj_id
                    res["n_epoch_model"] = psf_res["n_epoch"]
                    res["n_epoch_failed"] = len(stamp.epoch_failures)
                    res.update(stamp.defect_diagnostics())
                    res["ivar_r"] = ivar_r
                    res["exp_ivars"] = exp_ivars
                    for family, psf in (("reconv", psf_res), ("orig", psf_orig_res)):
                        res[f"g1_psf_{family}"] = psf["g_psf"][0]
                        res[f"g2_psf_{family}"] = psf["g_psf"][1]
                        res[f"g1_err_psf_{family}"] = psf["g_psf_err"][0]
                        res[f"g2_err_psf_{family}"] = psf["g_psf_err"][1]
                        res[f"T_psf_{family}"] = psf["T_psf"]
                        res[f"T_err_psf_{family}"] = psf["T_psf_err"]
                    for band in self._hsc_paths:
                        n_hsc[band] += res.get("noshear", {}).get(f"hsc_{band}", 0)
                        res[f"ivar_{band}"] = hsc_calib[f"ivar_{band}"]
                        res[f"n_visits_{band}"] = hsc_calib[f"n_visits_{band}"]
                        for family in ("reconv", "orig"):
                            psf = stamp.hsc_psf.get(band, {}).get(family)
                            g_psf = psf["g_psf"] if psf else (np.nan, np.nan)
                            res[f"g1_psf_{family}_{band}"] = g_psf[0]
                            res[f"g2_psf_{family}_{band}"] = g_psf[1]
                            res[f"T_psf_{family}_{band}"] = (
                                psf["T_psf"] if psf else np.nan
                            )
                    final_res.append(res)

        inflight = None

        def finish(jobs):
            nonlocal inflight
            if backend.batch_size == 1:
                fit_and_record(jobs)
                return
            if inflight is not None:
                inflight.result()
            inflight = worker.submit(fit_and_record, jobs)

        backend = make_backend(
            self._backend, per_image=True, weight_source=self._weight_source,
        )
        worker = ThreadPoolExecutor(1)
        pending = []
        for job in self._patch_jobs(tile_cat, backend, tally):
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
        tally["ccds_without_psf"] = (
            self._exposures.n_ccd_no_psf + len(self._exposures.declined_psfs)
        )
        self._w_log.info(
            "epoch cuts:"
            + f" considered={tally['considered']}"
            + f" masked_fraction={tally['masked_fraction']}"
            + f" footprint_defect={tally['footprint_defect']}"
            + f" failed={tally['failed']}"
            + f" objects_emptied={tally['emptied']}"
            + f" patches_not_searched={tally['patches_not_searched']}"
            + f" detections_dropped={tally['detections_dropped']}"
            + f" ccds_without_psf={tally['ccds_without_psf']}"
        )
        log_run_health(self._w_log, tally["iterated"], n_fitted, n_flagged)
        for band in self._hsc_paths:
            self._w_log.info(
                f"HSC {band} band: {n_hsc[band]} unsheared fits joint with {band},"
                + f" of {n_fitted} fitted objects"
            )

        self.save_results(self.compile_results(final_res))
        self.log_mean_ellipticity()

    def _open_hsc(self):
        """The tile's Subaru coadds, ``{band: HscBand}``, without a band where
        the tile has no coadd or one with too few galaxies to be aligned."""
        from shapepipe.utilities.hsc import TooFewMatches

        bands = {}
        for band, path in self._hsc_paths.items():
            try:
                hsc = HscBand(path)
                hsc.band = band
            except TooFewMatches as err:
                self._w_log.info(f"HSC {band} band: no object fitted on it: {err}")
                continue
            self._w_log.info(
                f"HSC {band} band: {path}, galaxy-calibrated"
                + f" offset ({hsc.offset.dra_arcsec * 1e3:+.1f},"
                + f" {hsc.offset.ddec_arcsec * 1e3:+.1f}) mas from"
                + f" {hsc.offset.n_matched} galaxies"
            )
            bands[band] = hsc
        return bands

    def _patch_jobs(self, tile_cat, backend, tally):
        """Yield an :class:`ObjectJob` for each stamp that per-image detection fits.

        @sc [decision:detection.per_image_detection,decision:shape_measurement.footprint_defect_veto]
        """
        grid = PatchGrid(self._file_number_string)
        if len(tile_cat.obj_id) == 0:
            return
        objects = cKDTree(grid.plane(tile_cat.ra, tile_cat.dec))
        patches = chunk_rows(N_PATCHES, self._id_obj_min, self._id_obj_max)
        hsc = self._open_hsc()
        for start in range(0, len(patches), PATCH_BATCH):
            batch = patches[start:start + PATCH_BATCH]
            ra, dec = grid.sky(grid.xy[batch])
            stamps = self._exposures.stamps(ra, dec, PATCH_SIZE, margin=PATCH_MARGIN)
            tally["iterated"] += len(batch)
            seen = [k for k, stamp in enumerate(stamps) if stamp.gals]
            tally["no_epoch"] += len(batch) - len(seen)
            for band, coadd in hsc.items():
                patch_noise = partial(
                    self._exposures.coadd_noise_at, self._file_number_string, band,
                    size=PATCH_SIZE,
                )
                for stamp, patch in zip(stamps, coadd.patches(
                    ra, dec, DETECTION_SCALE[band], patch_noise,
                )):
                    if patch is not None:
                        stamp.hsc[band] = patch

            def owner(k):
                return lambda uv: grid.owns(
                    batch[k], grid.plane(*offset_sky(ra[k], dec[k], *uv.T))
                )

            found = backend.detect(
                [stamps[k] for k in seen], [owner(k) for k in seen], counts=tally,
            )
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
                    tally["patches_not_searched"] += 1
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
            dist, nearest = objects.query(xy)
            sed = None
            if self._sed is not None:
                from tael.colour_term import (
                    galaxy_fallback_spectral_moments,
                    redden_moments,
                )
                matched = dist <= 1.0
                # Detections unmatched to the r-coadd list are faint (g/z-only);
                # give them the faint-end (r = 25) fallback colour moments.
                faint = galaxy_fallback_spectral_moments(np.full(len(xy), 25.0))
                if "ebv" in self._sed:
                    faint = redden_moments(faint, self._sed["ebv"][nearest])
                sed = {
                    name: np.where(matched, self._sed[name][nearest], other)
                    for name, other in (*faint.items(), ("valid", True))
                }
            fitted = self._exposures.stamps(ra_s, dec_s, STAMP_SIZE, sed=sed)
            hsc_stamps = {
                band: coadd.stamps(
                    ra_s, dec_s,
                    noise=partial(
                        self._exposures.coadd_noise_at, self._file_number_string, band,
                        size=STAMP_SIZE,
                    ),
                    b_ln=(
                        sed[f"b_ln_hsc_{band}"]
                        if band in self._hsc_colour and f"b_ln_hsc_{band}" in sed
                        else None
                    ),
                )
                for band, coadd in hsc.items()
            }
            for idx_group, stamp, i_tile, ra0, dec0, *on_hsc in zip(
                groups, fitted, nearest, ra_s, dec_s, *hsc_stamps.values()
            ):
                if not stamp.gals:
                    if stamp.epoch_failures:
                        tally["considered"] += len(stamp.epoch_failures)
                        tally["failed"] += len(stamp.epoch_failures)
                        tally["emptied"] += 1
                    tally["no_epoch"] += 1
                    continue
                tally["considered"] += len(stamp.gals) + len(stamp.epoch_failures)
                stamp.hsc = {
                    band: cut for band, cut in zip(hsc_stamps, on_hsc)
                    if cut is not None
                }
                rows = [items[i] for i in idx_group]
                for row, sky in rows:
                    place(row, *sky_offset(ra0, dec0, *sky))
                prior, rng = object_prior(stamp)
                n_before = len(stamp.gals)
                stamp.keep_epochs(set().union(*(row["epochs"] for row, _ in rows)))
                tally["footprint_defect"] += n_before - len(stamp.gals)
                if not stamp.gals:
                    tally["emptied"] += 1
                    tally["no_epoch"] += 1
                    continue
                for planes in zip(stamp.weights, stamp.flags, stamp.bkg_rms):
                    defect = defect_mask(*planes, weight_source=self._weight_source)
                    stamp.record_defects(
                        defect, interpolated_defects(defect, planes[1])
                    )
                yield ObjectJob(
                    tile_cat.obj_id[i_tile], i_tile, stamp, prior, rng,
                    [row for row, _ in rows],
                )
        tally["masked_fraction"] += sum(
            getattr(coadd, "n_masked_fraction", 0) for coadd in hsc.values()
        )


def _group_detections(pts, radius, max_offset=1.0):
    """Group tangent-plane positions ``pts`` [arcsec] into one stamp per galaxy."""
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


@functools.lru_cache(maxsize=None)
def parse_header(header):
    """A CCD's FITS header from its WCS-log string, parsed once per run."""
    return fits.Header.fromstring(header)


def rescale_epoch_fluxes(gal, weight, header, bkg_rms=None):
    """Rescale an epoch's image, weight, and background RMS by header FSCALE.

    @sc [decision:shape_measurement.epoch_flux_rescaling]
    """
    fscale = header["FSCALE"]
    gal_scaled = gal * fscale
    weight_scaled = weight * 1 / fscale ** 2
    bkg_rms_scaled = bkg_rms * fscale if bkg_rms is not None else None
    return gal_scaled, weight_scaled, bkg_rms_scaled


def get_galsim_jacobian(wcs, ra, dec, image_pos=None):
    """Return the local ``galsim.JacobianWCS`` of ``wcs`` at ``(ra, dec)``."""
    g_wcs = (
        wcs if isinstance(wcs, galsim.BaseWCS)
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
    """Mean pixel scale ``sqrt(|det J|)`` [arcsec] over an object's epochs.

    @sc [decision:shape_measurement.fit_priors]
    """
    return float(np.mean([np.sqrt(abs(jac.pixelArea())) for jac in jacobs]))


def defect_mask(weight, flag, bkg_rms=None, weight_source=WEIGHT_SOURCE):
    """Defect pixels of one epoch stamp.

    @sc [decision:shape_measurement.defect_fill,label:physics] defect-set-unsymmetrized
    A defect is a pixel with zero or non-finite/non-positive exposure weight,
    a nonzero exposure flag, or (under ``bkg_rms``) an invalid background RMS.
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


@njit(cache=True)
def _grow_cosmic_rays_nb(flag, bit):
    """Set ``bit`` on every pixel 8-connected to one already carrying ``bit``."""
    ny, nx = flag.shape
    any_ray = False
    for r in range(ny):
        for c in range(nx):
            if (flag[r, c] & bit) != 0:
                any_ray = True
                break
        if any_ray:
            break
    if not any_ray:
        return flag
    out = flag.copy()
    for r in range(ny):
        r0 = r - 1 if r > 0 else 0
        r1 = r + 2 if r + 1 < ny else ny
        for c in range(nx):
            if (flag[r, c] & bit) != 0:
                c0 = c - 1 if c > 0 else 0
                c1 = c + 2 if c + 1 < nx else nx
                for rr in range(r0, r1):
                    for cc in range(c0, c1):
                        out[rr, cc] |= bit
    return out


def grown_cosmic_rays(flag):
    """Mark every pixel touching a cosmic ray (8-connected) as a cosmic ray.

    @sc [decision:shape_measurement.defect_fill] flags-miss-the-edge-of-cosmic-rays
    Exposure flags cover the core of a cosmic ray and miss its edge, so
    weightmask bit 4 is grown by one pixel before defect interpolation.
    """
    flag = np.ascontiguousarray(flag, dtype=np.int64)
    return _grow_cosmic_rays_nb(flag, COSMIC_RAY)


def interpolated_defects(defect, flag=None):
    """Return the short bounded defect runs interpolated before metacal.

    @sc [decision:shape_measurement.defect_fill] fill-option
    Short bounded defect runs (and grown cosmic-ray runs up to
    ``MAX_COSMIC_RAY_RUN``) are Clough-Tocher interpolated; wider defects are
    noise-filled.
    """
    defect = np.asarray(defect, dtype=bool)
    if not defect.any():
        return np.zeros_like(defect)
    short = interpolable_defects(defect)
    if flag is None:
        return short
    ray = (np.asarray(flag, dtype=np.int64) & COSMIC_RAY) != 0
    if not (ray & defect).any():
        return short
    return short | (ray & interpolable_defects(defect, None, MAX_COSMIC_RAY_RUN))


@functools.lru_cache(maxsize=16)
def centre_distance(shape):
    """Distance of every stamp pixel from the stamp centre, in pixels."""
    rows, cols = np.indices(shape)
    return np.hypot(rows - (shape[0] - 1) / 2, cols - (shape[1] - 1) / 2)


def defect_weighting_masks(interpolated, defect_weighting):
    """Return ``(fill, zero)`` masks for interpolated defects.

    @sc [decision:shape_measurement.defect_weighting,label:physics] one-place-decides-defect-weights
    ``"fourfold_zero"`` zeroes the weight on ``interpolated`` and its three
    quarter-turn copies about the stamp centre while keeping those copies'
    light; ``"hole"`` zeroes only the defect pixels themselves.
    """
    if defect_weighting == "fourfold_zero":
        return interpolated, fourfold(interpolated)
    if defect_weighting == "hole":
        return interpolated, np.zeros_like(interpolated)
    raise ValueError(
        f"Unknown DEFECT_WEIGHTING '{defect_weighting}'; expected one of"
        + f" {DEFECT_WEIGHTINGS}"
    )


def prepare_ngmix_weights(
    gal, weight, flag, rng, bkg_rms=None,
    defect_weighting=DEFECT_WEIGHTING, weight_source=WEIGHT_SOURCE,
    noise_rot_k=1, unit_noise=None, defect=None, interpolated=None,
):
    """Build one epoch's filled image, inverse-variance weight map, and noise image.

    @sc [decision:masking.pixel_mask_source,decision:shape_measurement.defect_fill,decision:shape_measurement.galaxy_pixel_weights,decision:shape_measurement.defect_weighting]
    @sc [decision:shape_measurement.defect_weighting,label:physics] noise-image-in-the-fixnoise-frame
    Short defect runs are Clough-Tocher interpolated identically in the galaxy
    image and the quarter-turned noise image; wider defects are noise-filled, and
    so are pixels of a short run that the interpolant does not reach, which are
    taken out of ``interpolated`` in place.
    """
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

    if defect is None:
        defect = defect_mask(weight, flag, bkg_rms, weight_source=weight_source)
    clean = ~defect

    if weight_source == "exposure_weight":
        weight_map = np.zeros_like(gal, dtype=float)
        weight_map[clean] = weight[clean]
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
        weight_map = (
            clean.astype(float) / sig_noise ** 2
            if sig_noise > 0
            else np.zeros_like(gal, dtype=float)
        )
    else:
        weight_map = np.zeros_like(gal, dtype=float)
        weight_map[clean] = 1.0 / bkg_rms[clean] ** 2
        valid_rms = np.isfinite(bkg_rms) & (bkg_rms > 0)
        sig_noise = (
            np.where(valid_rms, bkg_rms, np.median(bkg_rms[clean]))
            if clean.any()
            else sigma_mad(gal)
        )

    if not np.all(sig_noise > 0):
        return np.zeros_like(gal), np.zeros_like(weight_map), np.zeros_like(gal)

    if unit_noise is None:
        unit_noise = [rng.standard_normal(gal.shape) for _ in range(2)]
    noise_img, noise_img_gal = (unit * sig_noise for unit in unit_noise)
    gal_filled = np.where(clean, gal, noise_img_gal).astype(gal.dtype)
    if interpolated is None:
        interpolated = interpolated_defects(defect, flag)
    if interpolated.any():
        turned = np.rot90(noise_img, k=noise_rot_k)
        filled = interpolate_defects([gal, turned], defect, interpolated)
        interpolated &= np.isfinite(filled[1])
        fill, zero = defect_weighting_masks(interpolated, defect_weighting)
        if not np.all(np.isfinite(filled[0, fill])):
            raise RuntimeError("The image is not finite beside a defect.")
        gal_filled[fill] = filled[0, fill]
        noise_img = np.rot90(np.where(fill, filled[1], turned), k=-noise_rot_k)
        weight_map[zero] = 0.0

    return gal_filled, weight_map, noise_img


def make_ngmix_observation(
    gal, weight, flag, psf, wcs, rng,
    bkg_rms=None, offset=None, psf_offset=None,
    defect_weighting=DEFECT_WEIGHTING, weight_source=WEIGHT_SOURCE,
    unit_noise=None, psf_sigma=None,
):
    """Build an ngmix Observation for one galaxy epoch with WCS centroid origin.

    @sc [decision:shape_measurement.centroid_source,decision:shape_measurement.psf_likelihood_noise]
    """
    if offset is None:
        raise ValueError(
            "make_ngmix_observation requires the sub-pixel [row, col] offset "
            "from the stamp centre."
        )
    psf_row, psf_col = (
        (0.0, 0.0) if psf_offset is None
        else (float(psf_offset[0]), float(psf_offset[1]))
    )
    psf_jacob = ngmix.Jacobian(
        row=(psf.shape[0] - 1) / 2 + psf_row,
        col=(psf.shape[1] - 1) / 2 + psf_col,
        wcs=wcs,
    )
    psf_wt = np.full_like(psf, 1.0 / PSF_NOISE ** 2, dtype=float)
    psf_obs = Observation(psf, weight=psf_wt, jacobian=psf_jacob)

    jac = wcs.jacobian()
    noise_rot_k = -1 if jac.dudx * jac.dvdy - jac.dudy * jac.dvdx > 0 else 1

    flag = grown_cosmic_rays(flag)
    defect = defect_mask(weight, flag, bkg_rms, weight_source=weight_source)
    interpolated = interpolated_defects(defect, flag)
    gal_masked, weight_map, noise_img = prepare_ngmix_weights(
        gal, weight, flag, rng, bkg_rms=bkg_rms,
        defect_weighting=defect_weighting,
        weight_source=weight_source,
        noise_rot_k=noise_rot_k,
        unit_noise=unit_noise,
        defect=defect,
        interpolated=interpolated,
    )
    bmask = np.where(interpolated, INTERPOLATED, MISSING * defect).astype(np.int32)

    gal_jacob = ngmix.Jacobian(
        row=(gal.shape[0] - 1) / 2 + float(offset[0]) - psf_row,
        col=(gal.shape[1] - 1) / 2 + float(offset[1]) - psf_col,
        wcs=wcs,
    )

    obs = Observation(
        gal_masked,
        weight=weight_map,
        jacobian=gal_jacob,
        psf=psf_obs,
        noise=noise_img,
        bmask=bmask,
    )
    if psf_sigma is not None:
        obs.update_meta_data({"psf_sigma": psf_sigma})
    return obs


def _average_psf_fits(results_and_weights):
    """Weight-average per-epoch PSF-fit results, skipping failed epochs.

    @sc [decision:shape_measurement.psf_epoch_averaging]
    """
    n_epoch_used = 0
    wsum = 0.0
    g_psf_sum = np.array([0.0, 0.0])
    g_psf_err_sum = np.array([0.0, 0.0])
    T_psf_sum = 0.0
    T_psf_err_sum = 0.0
    for result, weight in results_and_weights:
        if result["flags"] != 0:
            continue
        n_epoch_used += 1
        wsum += weight
        g_psf_sum += result["g"] * weight
        g_psf_err_sum += result["g_err"] * weight
        T_psf_sum += result["T"] * weight
        T_psf_err_sum += result["T_err"] * weight

    if wsum == 0:
        raise ZeroDivisionError("Sum of weights = 0, division by zero")

    return {
        "g_psf": g_psf_sum / wsum,
        "g_psf_err": g_psf_err_sum / wsum,
        "T_psf": T_psf_sum / wsum,
        "T_psf_err": T_psf_err_sum / wsum,
        "n_epoch": n_epoch_used,
    }


def fitted_epochs(stamp):
    """Return the names of the epochs :func:`build_observations` kept."""
    failed = {name for name, _ in stamp.epoch_failures}
    return [name for name in stamp.epoch_names if name not in failed]


def patch_observations(stamp, weight_source=WEIGHT_SOURCE):
    """Build a detection patch's observations (no fourfold weight
    symmetrization): the r epochs', and after them one of each Subaru coadd."""
    obs = build_observations(
        stamp, None, defect_weighting="hole", weight_source=weight_source,
    )
    return [*obs, *(
        make_ngmix_observation(
            rng=None, defect_weighting="hole", weight_source="exposure_weight", **cut,
        )
        for cut in stamp.hsc.values()
    )]


def named_epochs(rows, stamp):
    """Convert per-row epoch indices on ``stamp`` into exposure-CCD names."""
    names = fitted_epochs(stamp)
    for row in rows:
        row["epochs"] = {names[e] for e in row["epochs"]}
    return rows


def _reset_job_to_r(job, err):
    """Drop the Subaru stamps of a joint fit that failed with ``err`` and
    rebuild the object's r-only prior and RNG."""
    job.stamp.hsc, job.stamp.hsc_psf, job.stamp.hsc_failure = {}, {}, err
    job.stamp.epoch_failures.clear()
    prior, rng = object_prior(job.stamp)
    return job._replace(prior=prior, rng=rng)


class NumbaBackend:
    """One object at a time on the CPU through :mod:`.numba_metacal`.

    An object whose joint fit with Subaru raises is refitted on its r epochs
    alone with a fresh position seed; the joint fit's exception stays in
    ``stamp.hsc_failure``.
    """

    batch_size = 1

    def __init__(self, per_image=False, weight_source=WEIGHT_SOURCE,
                 defect_weighting=DEFECT_WEIGHTING):
        self._per_image = per_image
        self._weight_source = weight_source
        self._defect_weighting = defect_weighting

    def _fit(self, job):
        try:
            if self._per_image:
                return do_per_image_metacal(
                    job.stamp, job.prior, job.rng, job.rows,
                    defect_weighting=self._defect_weighting,
                    weight_source=self._weight_source,
                )
            return do_ngmix_metacal(
                job.stamp, job.prior, job.rng,
                defect_weighting=self._defect_weighting,
                weight_source=self._weight_source,
            )
        except Exception as err:
            if not job.stamp.hsc:
                return err
            return self._fit(_reset_job_to_r(job, err))

    def fit(self, jobs):
        """Fit each job: a PerImageResult/MetacalResult, or the exception raised."""
        return [self._fit(job) for job in jobs]

    def detect(self, stamps, owners, counts=None):
        """Detect rows on each metacalibrated patch."""
        from shapepipe.modules.ngmix_package import numba_metacal

        out = []
        for stamp, owns in zip(stamps, owners):
            try:
                obs = patch_observations(stamp, self._weight_source)
                rows = named_epochs(
                    numba_metacal.detect_patch(obs, owns, len(stamp.hsc), counts=counts),
                    stamp,
                )
            except Exception as err:
                rows = err
            out.append(rows)
        return out


class JaxBackend(NumbaBackend):
    """Batched metacal and fits in JAX (GPU), see :mod:`.jax_backend`."""

    batch_size = 1024

    def __init__(self, per_image=False, weight_source=WEIGHT_SOURCE,
                 defect_weighting=DEFECT_WEIGHTING):
        super().__init__(
            per_image=per_image,
            weight_source=weight_source,
            defect_weighting=defect_weighting,
        )
        self._client = None
        if os.environ.get("SP_NGMIX_SERVER"):
            from shapepipe.modules.ngmix_package.batches import fit_remote
            from shapepipe.modules.ngmix_package.gpu_server import ServerClient

            self._client = ServerClient(os.environ["SP_NGMIX_SERVER"])
            self._run = lambda objs, cs, program="pipeline": fit_remote(  # noqa: E731
                self._client, objs, cs, program
            )
        else:
            from shapepipe.modules.ngmix_package.jax_backend import JaxEngine

            engine = JaxEngine()
            lock = Lock()

            def one_at_a_time(*args):
                with lock:
                    return engine.run(*args)

            self._run = one_at_a_time

    def detect(self, stamps, owners, counts=None):
        from ngmix.gexceptions import BootPSFFailure
        from shapepipe.modules.ngmix_package import per_image_detection as pid
        from shapepipe.modules.ngmix_package.batches import obs_arrays

        out = [None] * len(stamps)
        built = {}
        for k, stamp in enumerate(stamps):
            try:
                built[k] = patch_observations(stamp, self._weight_source)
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
                len(stamps[k].hsc),
            )
            out[k] = named_epochs(
                pid.patch_rows(coadder, m["images"][:, :n_e], owners[k]), stamps[k]
            )
            if counts is not None:
                counts["detections_dropped"] += coadder.n_dropped
        return out

    def _retry_on_r(self, jobs, out, retry_items):
        if not retry_items:
            return
        retry_jobs = [_reset_job_to_r(jobs[k], err) for k, err in retry_items]
        for (k, _), res in zip(retry_items, self.fit(retry_jobs)):
            out[k] = res

    def fit(self, jobs):
        from shapepipe.modules.ngmix_package.batches import (
            obs_arrays,
            psf_epoch_fits,
            tag_band_result,
        )

        out = [None] * len(jobs)
        idx, objs, cen_sigmas, hsc_obs_list = [], [], [], []
        for k, job in enumerate(jobs):
            try:
                obs = build_observations(
                    job.stamp, job.rng,
                    defect_weighting=self._defect_weighting,
                    weight_source=self._weight_source,
                )
            except Exception as err:
                out[k] = err
                continue
            try:
                hsc_obs = hsc_observations(
                    job.stamp, job.rng, defect_weighting=self._defect_weighting,
                )
            except Exception as err:
                job.stamp.hsc, job.stamp.hsc_failure = {}, err
                hsc_obs = []
            idx.append(k)
            objs.append(obs_arrays(
                [*obs, *(o for _, o in hsc_obs)], n_hsc=len(hsc_obs)
            ))
            cen_sigmas.append(job.prior.cen_prior.sigma1)
            hsc_obs_list.append(hsc_obs)
        if not idx:
            return out
        retry_items = []
        if self._per_image:
            results = self._fit_per_image(
                [jobs[k] for k in idx], objs, cen_sigmas, hsc_obs_list
            )
            for k, r in zip(idx, results):
                if isinstance(r, Exception) and jobs[k].stamp.hsc:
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
                    reconv, orig = split_hsc_psf(
                        jobs[k].stamp, reconv_fits, orig_fits
                    )
                except Exception as err:
                    if jobs[k].stamp.hsc:
                        retry_items.append((k, err))
                    else:
                        out[k] = err
                    continue
                for fit in r["resdict"].values():
                    tag_band_result(fit, list(jobs[k].stamp.hsc))
                out[k] = MetacalResult(r["resdict"], reconv, orig)
        self._retry_on_r(jobs, out, retry_items)
        return out

    def _fit_per_image(self, jobs, objs, cen_sigmas, hsc_obs_list):
        """Metacalibrate every stamp, then fit every detected row on it.

        @sc [decision:detection.per_image_detection]
        """
        from shapepipe.modules.ngmix_package import per_image_detection as pid
        from shapepipe.modules.ngmix_package.batches import (
            TYPES,
            aperture_band_columns,
            fit_rows_remote_resident,
            metacal_remote_keep,
            psf_epoch_fits,
            row_arrays,
            row_ref_arrays,
            tag_band_result,
        )

        handles = []
        loc = None
        if self._client is not None:
            mcal, handles, loc = metacal_remote_keep(self._client, objs, cen_sigmas)
        else:
            mcal = self._run(objs, cen_sigmas, "metacal")
        try:
            results = [None] * len(jobs)
            psfs = {}
            rows, row_cs, owners = [], [], []
            for k, (job, o, m, hsc_obs) in enumerate(
                zip(jobs, objs, mcal, hsc_obs_list)
            ):
                n_e, n = o["image"].shape[:2]
                try:
                    reconv_fits, orig_fits = psf_epoch_fits(m, n_e)
                    psfs[k] = split_hsc_psf(job.stamp, reconv_fits, orig_fits)
                except Exception as err:
                    results[k] = err
                    continue
                c = (n - 1) / 2.0
                sigma = m["sigma"][:n_e]
                epochs = pid.stamp_epochs(o["jac"], o["offset"], (n, n))
                r_names = fitted_epochs(job.stamp)
                hsc = pid.hsc_epochs(hsc_obs, sigma, o["psf_offset"])
                if self._client is not None:
                    hid, obj_idx = loc[k]
                    for row in job.rows:
                        bands, use, masks, origins = pid.prepare_row_for_stamp(
                            row, epochs, r_names, (n, n), hsc
                        )
                        rows.append(row_ref_arrays(
                            hid, obj_idx, row["type"], use, masks,
                            o["jac"][use], origins - c, sigma[use] ** 2,
                            n_hsc=len(bands),
                        ))
                        row_cs.append(cen_sigmas[k])
                        owners.append((k, row, bands))
                else:
                    wts = m["weights"][:n_e]
                    for row in job.rows:
                        bands, use, masks, origins = pid.prepare_row_for_stamp(
                            row, epochs, r_names, (n, n), hsc
                        )
                        rows.append(row_arrays(
                            m["images"][row["type"], use], wts[use], masks,
                            o["jac"][use], origins - c, sigma[use] ** 2,
                            n_hsc=len(bands),
                        ))
                        row_cs.append(cen_sigmas[k])
                        owners.append((k, row, bands))
            per_type = [[[] for _ in TYPES] for _ in objs]
            if rows:
                fits = (
                    fit_rows_remote_resident(self._client, rows, row_cs)
                    if self._client is not None
                    else self._run(rows, row_cs, "fit_rows")
                )
                for (k, row, bands), fit in zip(owners, fits):
                    tag_band_result(fit, bands).update(
                        aperture_band_columns(fit, bands)
                    )
                    fit.update(pid.detection_columns(row))
                    per_type[k][row["type"]].append(fit)
            for k in psfs:
                reconv, orig = psfs[k]
                results[k] = PerImageResult(
                    rows=pid.slot_rows(per_type[k], TYPES),
                    reconv=reconv, orig=orig,
                )
            return results
        finally:
            if handles and self._client is not None:
                self._client.release(handles)


def make_backend(name, per_image=False, **kwargs):
    """Instantiate the ``numba`` or ``jax`` backend."""
    resolved = resolve_ngmix_backend(name)
    if resolved == "numba":
        return NumbaBackend(per_image=per_image, **kwargs)
    return JaxBackend(per_image=per_image, **kwargs)


def build_observations(
    stamp, rng, defect_weighting=DEFECT_WEIGHTING, weight_source=WEIGHT_SOURCE,
):
    """Build per-epoch ngmix observations, dropping any epoch that raises.

    @sc [decision:shape_measurement.epoch_masked_fraction_cut,label:operations] failed-epoch-dropped
    An epoch whose observation raises while being built is dropped and appended
    to ``stamp.epoch_failures``.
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
                offset=(
                    stamp.offsets[n_e] if n_e < len(stamp.offsets) else None
                ),
                psf_offset=(
                    stamp.psf_offsets[n_e]
                    if n_e < len(stamp.psf_offsets) else None
                ),
                defect_weighting=defect_weighting,
                weight_source=weight_source,
                unit_noise=stamp.unit_noise[n_e] if stamp.unit_noise else None,
                psf_sigma=(
                    stamp.psf_sigmas[n_e]
                    if n_e < len(stamp.psf_sigmas) else None
                ),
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
        raise ValueError(f"all {n_epoch} epochs failed to build an observation")
    return gal_obs_list


def hsc_observations(stamp, rng, defect_weighting=DEFECT_WEIGHTING):
    """Build the ``(band, observation)`` of each of ``stamp.hsc``, after the r epochs'.

    @sc [decision:shape_measurement.hsc_z_band]
    """
    out = []
    for band, cut in stamp.hsc.items():
        cut = dict(cut)
        psf_wrong = cut.pop("psf_wrong", None)
        cut.pop("n_visits", None)
        obs = make_ngmix_observation(
            rng=rng, defect_weighting=defect_weighting,
            weight_source="exposure_weight", **cut,
        )
        obs.update_meta_data({"psf_wrong": psf_wrong})
        out.append((band, obs))
    return out


def split_hsc_psf(stamp, reconv_fits, orig_fits):
    """Average the r epochs' PSF fits, and store those of the Subaru bands,
    which follow them in the lists, on ``stamp.hsc_psf``."""
    n_r = len(orig_fits) - len(stamp.hsc)
    stamp.hsc_psf = {
        band: {
            "reconv": _average_psf_fits(reconv_fits[e:e + 1]),
            "orig": _average_psf_fits(orig_fits[e:e + 1]),
        }
        for e, band in enumerate(stamp.hsc, start=n_r)
    }
    return _average_psf_fits(reconv_fits[:n_r]), _average_psf_fits(orig_fits[:n_r])


def do_per_image_metacal(
    stamp, prior, rng, rows,
    defect_weighting=DEFECT_WEIGHTING, weight_source=WEIGHT_SOURCE,
):
    """Metacalibrate one stamp and fit every row detected on its five images.

    @sc [decision:detection.per_image_detection]
    """
    from shapepipe.modules.ngmix_package import numba_metacal

    gal_obs_list = build_observations(
        stamp, rng, defect_weighting=defect_weighting,
        weight_source=weight_source,
    )
    hsc_obs = hsc_observations(stamp, rng, defect_weighting=defect_weighting)
    rows, reconv_fits, orig_fits = numba_metacal.metacal_fit_per_image(
        gal_obs_list, fitted_epochs(stamp), prior, rows, hsc_obs
    )
    reconv, orig = split_hsc_psf(stamp, reconv_fits, orig_fits)
    return PerImageResult(rows=rows, reconv=reconv, orig=orig)


def do_ngmix_metacal(
    stamp, prior, rng,
    defect_weighting=DEFECT_WEIGHTING, weight_source=WEIGHT_SOURCE,
):
    """Metacalibrate and fit a single multi-epoch stamp with the numba engine.

    @sc [decision:shape_measurement.defect_fill,decision:shape_measurement.metacal_scheme,decision:shape_measurement.defect_weighting,decision:shape_measurement.hsc_z_band]
    """
    from shapepipe.modules.ngmix_package import numba_metacal

    gal_obs_list = build_observations(
        stamp, rng, defect_weighting=defect_weighting,
        weight_source=weight_source,
    )
    hsc_obs = hsc_observations(stamp, rng, defect_weighting=defect_weighting)
    resdict, reconv_fits, orig_fits = numba_metacal.metacal_fit(
        gal_obs_list, prior, hsc_obs
    )
    reconv, orig = split_hsc_psf(stamp, reconv_fits, orig_fits)
    return MetacalResult(resdict=resdict, reconv=reconv, orig=orig)
