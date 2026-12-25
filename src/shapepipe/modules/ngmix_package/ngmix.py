"""NGMIX.

Per-image metadetection and multi-epoch Gaussian shape measurement.

:Authors: Lucie Baumont, Axel Guinot

"""

import functools
import os
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import compress, repeat
from threading import Lock
from typing import NamedTuple

import galsim
import ngmix
import numpy as np
from astropy.io import fits
from modopt.math.stats import sigma_mad
from ngmix.observation import Observation, ObsList
from scipy.ndimage import binary_dilation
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
# significance, footprint area, and the sky position of the fitted centre.
# Each with its value where the image detected nothing, and the final
# catalogue's type.
PER_IMAGE_COLUMNS = {
    "detected": (0, "int8"),
    "det_status": (-1, "int8"),
    "det_nu": (np.nan, "float32"),
    "det_area": (-1, "int32"),
    "ra": (np.nan, "float64"),
    "dec": (np.nan, "float64"),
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

# Columns the HSC z band adds: per metacal type, whether the fit was joint with
# z, the S/N of the r epochs alone (s2n is that of both bands) and the z flux;
# and the z band's original and reconvolution PSF shape and size.
HSC_Z_COLUMNS = [
    "hsc_z",
    "s2n_r",
    "flux_z",
    "flux_err_z",
    "g1_psf_orig_z",
    "g2_psf_orig_z",
    "T_psf_orig_z",
    "g1_psf_reconv_z",
    "g2_psf_reconv_z",
    "T_psf_reconv_z",
    "n_z",
]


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


def empty_metacal_output(hsc_z=False):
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
        "neighbour_flag",
        "n_epoch_interp",
        "imaflags_iso",
        "n_epoch_interp_iso",
        "min_dist_interp",
        "min_dist_noisefill",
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
    ] + (HSC_Z_COLUMNS if hsc_z else []) + [*PER_IMAGE_COLUMNS, *STAMP_COLUMNS]
    return {k: {col: [] for col in cols} for k in names}


def per_image_entries(out, fit, row):
    """Append one image's ``PER_IMAGE_COLUMNS`` and ``STAMP_COLUMNS`` to ``out``.

    ``ra`` and ``dec`` are the fitted centre, or the detection centre when the
    fit failed, on the unsheared sky (metacalibration shears positions about
    the stamp centre; a cut on position must not respond to it).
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
        self.weights = []
        self.flags = []
        self.bkg_rms = []
        self.jacobs = []
        self.offsets = []
        self.psf_offsets = []
        self.ra = []
        self.dec = []
        self.ccd = None
        self.epoch_cuts = Counter(
            considered=0, masked_fraction=0, footprint_defect=0
        )
        self.epoch_names = []
        self.epoch_failures = []
        self.unit_noise = []
        self.n_epoch_interp = 0
        self.imaflags_iso = 0
        self.n_epoch_interp_iso = 0
        self.min_dist_interp = np.inf
        self.min_dist_noisefill = np.inf
        self.bkg_sub = bkg_sub
        self.z = []
        self.z_psf = None
        self.z_failure = None

    def keep_epochs(self, names):
        """Drop epochs not in ``names`` while keeping recorded defect diagnostics."""
        keep = [name in names for name in self.epoch_names]
        for key in (
            "gals", "psfs", "weights", "flags", "bkg_rms", "jacobs", "offsets",
            "psf_offsets", "unit_noise", "ra", "dec", "epoch_names",
        ):
            setattr(self, key, list(compress(getattr(self, key), keep)))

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


class HscZBand:
    """The tile's WISHES HSC z images, a second band in the ngmix fit.

    Cuts z stamps at sky positions near one chunk: image, inverse-variance and
    mask planes, with the PSF rendered at the position's sub-pixel phase and
    aligned by the tile's galaxy-calibrated astrometric offset. A position has
    one stamp of the coadd with its native LSST ``CoaddPsf``, or, given
    ``visits_dir``, one of each single visit in the coadd
    (:class:`shapepipe.utilities.hsc.HscVisits`).

    @sc [decision:shape_measurement.hsc_z_band]
    """

    def __init__(self, path, cat_path, ra, dec, visits_dir=None):
        from shapepipe.utilities.hsc import (
            HscCoadd,
            HscVisits,
            galaxy_astrometric_offset,
        )

        cat = file_io.FITSCatalogue(cat_path, SEx_catalogue=True, memmap=True)
        cat.open()
        data = cat.get_data()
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
        if visits_dir is not None:
            self.visits = HscVisits(self._coadd.psf, visits_dir, ra, dec)
            return
        self.visits = None
        self._coadd.crop(ra, dec, PATCH_SIZE // 2)
        self._wcs = galsim.fitswcs.AstropyWCS(wcs=self._coadd.wcs)

    def stamps(self, ra, dec, noise=None):
        """Yield each position's list of z stamp dicts, empty where unusable."""
        if self.visits is not None:
            from shapepipe.modules.ngmix_package import numba_metacal
            from shapepipe.utilities.hsc import apply_astrometric_offset

            for stamps in self.visits.stamps(
                *apply_astrometric_offset(ra, dec, self.offset), STAMP_SIZE, noise
            ):
                yield [
                    z for z in stamps
                    if numba_metacal.psf_sigma(z["psf"], np.array(
                        [[z["wcs"].dudx, z["wcs"].dudy], [z["wcs"].dvdx, z["wcs"].dvdy]]
                    ))[1]
                ]
            return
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
                yield []
                continue
            sky = ~defect & ~detected[k]
            w_sky = float(np.median(weight[sky] if sky.any() else weight[~defect]))
            yield [dict(
                gal=b.image[k].astype(np.float64),
                weight=np.where(defect, 0.0, w_sky),
                flag=defect.astype(np.int32),
                psf=b.psf[k],
                wcs=self._wcs.jacobian(world_pos=galsim.CelestialCoord(
                    *(x * galsim.degrees for x in world[k])
                )),
                offset=b.offsets[k],
                psf_offset=b.offsets[k],
                unit_noise=None if noise is None else noise("z", *b.int_pos[k]),
                psf_wrong=rejected[k],
            )]


class ExposureWCSLog(dict):
    """The exposure WCS log (lock-free ImmutableSqliteDict), decoded once."""

    def __init__(self, path):
        super().__init__()
        self._db = ImmutableSqliteDict(path)

    def names(self):
        """Every exposure in the log, in sorted order."""
        return sorted(self._db.keys())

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
    _hsc_z_path = None
    _hsc_z_visits_dir = None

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
        hsc_z_path=None,
        hsc_z_visits_dir=None,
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
        self._hsc_z_path = hsc_z_path
        self._hsc_z_visits_dir = hsc_z_visits_dir

        self._w_log.info(
            "Per-object RNG seeded from sky position (ngmix#796): results are"
            " invariant to how the tile is split into chunks"
        )

    def compile_results(self, results):
        """Compile per-object metacal results into the five-HDU output dict."""
        hsc_z = self._hsc_z_path is not None
        output_dict = empty_metacal_output(hsc_z=hsc_z)
        names = list(output_dict)
        for row in results:
            mcal_flags = get_mcal_flags(row)
            mcal_types_fail = get_mcal_types_fail(row)
            for name in names:
                fit = row.get(name, {})
                flags = get_type_flags(fit)

                flux = fit.get("flux", np.nan)
                flux_err = fit.get("flux_err", np.nan)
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

                out = output_dict[name]
                out["id"].append(row["obj_id"])
                out["n_epoch_model"].append(row["n_epoch_model"])
                out["n_epoch_failed"].append(row["n_epoch_failed"])
                out["mcal_types_fail"].append(mcal_types_fail)
                out["neighbour_flag"].append(row["neighbour_flag"])
                for key in (
                    "n_epoch_interp", "min_dist_interp", "min_dist_noisefill",
                    "imaflags_iso", "n_epoch_interp_iso",
                ):
                    out[key].append(row[key])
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

                if hsc_z:
                    out["flux_z"].append(flux_z)
                    out["flux_err_z"].append(flux_err_z)
                    out["hsc_z"].append(fit.get("hsc_z", 0))
                    out["s2n_r"].append(fit.get("s2n_r", fit.get("s2n", np.nan)))
                    out["n_z"].append(fit.get("n_z", 0))
                    for key in HSC_Z_COLUMNS[4:-1]:
                        out[key].append(row[key])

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
        n_hsc_z = 0
        final_res = []
        n_ngmix_fail = 0
        n_fitted = 0
        n_flagged = 0
        tally = Counter()

        def fit_and_record(jobs):
            nonlocal n_ngmix_fail, n_fitted, n_flagged, n_hsc_z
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
                if self._hsc_z_path is not None and stamp.z_failure is not None:
                    self._w_log.info(
                        f"ngmix: joint r + z fit failed for object ID={obj_id}"
                        + f" ({type(stamp.z_failure).__name__}:"
                        + f" {stamp.z_failure}); refitted on r"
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
                for res in rows:
                    res["obj_id"] = obj_id
                    res["neighbour_flag"] = -1
                    res["n_epoch_model"] = psf_res["n_epoch"]
                    res["n_epoch_failed"] = len(stamp.epoch_failures)
                    res.update(stamp.defect_diagnostics())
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
        self._w_log.info(
            "epoch cuts:"
            + f" considered={tally['considered']}"
            + f" masked_fraction={tally['masked_fraction']}"
            + f" footprint_defect={tally['footprint_defect']}"
            + f" failed={tally['failed']}"
            + f" objects_emptied={tally['emptied']}"
        )
        log_run_health(self._w_log, tally["iterated"], n_fitted, n_flagged)
        if self._hsc_z_path is not None:
            self._w_log.info(
                f"HSC z band: {n_hsc_z} unsheared fits joint with z,"
                + f" of {n_fitted} fitted objects"
            )

        self.save_results(self.compile_results(final_res))
        self.log_mean_ellipticity()

    def _open_hsc_z(self, ra, dec):
        """Open the tile's :class:`HscZBand` around these positions, or ``None``."""
        from shapepipe.utilities.hsc import TooFewMatches

        if self._hsc_z_path is None:
            return None
        if not os.path.exists(self._hsc_z_path):
            self._w_log.info(
                f"HSC z band: no coadd at {self._hsc_z_path};"
                + " every object fitted on its epochs alone"
            )
            return None
        try:
            hsc_z = HscZBand(
                self._hsc_z_path, self._tile_cat_path, ra, dec,
                visits_dir=self._hsc_z_visits_dir,
            )
        except TooFewMatches as err:
            self._w_log.info(
                f"HSC z band: {self._hsc_z_path} can't be aligned: {err}"
                + " Every object fitted on its epochs alone"
            )
            return None
        self._w_log.info(
            f"HSC z band: {self._hsc_z_path}, galaxy-calibrated"
            + f" offset ({hsc_z.offset.dra_arcsec * 1e3:+.1f},"
            + f" {hsc_z.offset.ddec_arcsec * 1e3:+.1f}) mas from"
            + f" {hsc_z.offset.n_matched} galaxies"
        )
        if hsc_z.visits is not None:
            self._w_log.info(
                f"HSC z band: {len(hsc_z.visits.ccds)} CCDs of single visits;"
                + f" not in {self._hsc_z_visits_dir}: {hsc_z.visits.missing}"
            )
        return hsc_z

    def _patch_jobs(self, tile_cat, backend, tally):
        """Yield an :class:`ObjectJob` for each stamp that per-image detection fits.

        @sc [decision:detection.per_image_detection,decision:shape_measurement.footprint_defect_veto]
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
            dist, nearest = objects.query(xy)
            if self._sed is not None:
                from shapepipe.modules.jax_psf_package.colour_term import (
                    MEAN_GALAXY_BLN_644,
                    MEAN_GALAXY_VDCR,
                    MW_DUST_DBLN_PER_EBV,
                    MW_DUST_DVDCR_PER_EBV,
                )
                matched = dist <= 1.0
                fb_b = MEAN_GALAXY_BLN_644
                fb_v = MEAN_GALAXY_VDCR
                if "ebv" in self._sed:
                    ebv_near = self._sed["ebv"][nearest]
                    fb_b = fb_b + MW_DUST_DBLN_PER_EBV * ebv_near
                    fb_v = fb_v + MW_DUST_DVDCR_PER_EBV * ebv_near
                sed = {
                    "b_ln": np.where(matched, self._sed["b_ln"][nearest], fb_b),
                    "v_dcr_45": np.where(
                        matched, self._sed["v_dcr_45"][nearest], fb_v
                    ),
                    "valid": np.where(matched, self._sed["valid"][nearest], True),
                }
            else:
                sed = None
            fitted = self._exposures.stamps(ra_s, dec_s, STAMP_SIZE, sed=sed)
            z_stamps = repeat([]) if hsc_z is None else hsc_z.stamps(
                ra_s, dec_s,
                noise=lambda name, r, c: self._exposures.noise_at(
                    name, r, c, STAMP_SIZE
                ),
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
                    stamp.record_defects(
                        defect, interpolated_defects(defect, planes[1])
                    )
                # No tile footprint says which defects touch the galaxy.
                stamp.imaflags_iso = stamp.n_epoch_interp_iso = -1
                rows = [items[i] for i in idx_group]
                for row, sky in rows:
                    place(row, *sky_offset(ra0, dec0, *sky))
                prior, rng = object_prior(stamp)
                stamp.keep_epochs(set().union(*(row["epochs"] for row, _ in rows)))
                if not stamp.gals:
                    tally["no_epoch"] += 1
                    continue
                yield ObjectJob(
                    tile_cat.obj_id[i_tile], i_tile, stamp, prior, rng,
                    [row for row, _ in rows],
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


def grown_cosmic_rays(flag):
    """Mark every pixel touching a cosmic ray (8-connected) as a cosmic ray.

    @sc [decision:shape_measurement.defect_fill] flags-miss-the-edge-of-cosmic-rays
    Exposure flags cover the core of a cosmic ray and miss its edge, so
    weightmask bit 4 is grown by one pixel before defect interpolation.
    """
    flag = np.asarray(flag).astype(np.int64)
    ray_src = (flag & COSMIC_RAY) != 0
    if not ray_src.any():
        return flag
    ray = binary_dilation(ray_src, structure=np.ones((3, 3), dtype=bool))
    return flag | ray * COSMIC_RAY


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
    ray = (np.asarray(flag).astype(np.int64) & COSMIC_RAY) != 0
    if not (ray & defect).any():
        return short
    return short | (ray & interpolable_defects(defect, None, MAX_COSMIC_RAY_RUN))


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
    noise_rot_k=1, unit_noise=None,
):
    """Build one epoch's filled image, inverse-variance weight map, and noise image.

    @sc [decision:masking.pixel_mask_source,decision:shape_measurement.defect_fill,decision:shape_measurement.galaxy_pixel_weights,decision:shape_measurement.defect_weighting]
    @sc [decision:shape_measurement.defect_weighting,label:physics] noise-image-in-the-fixnoise-frame
    Short defect runs are Clough-Tocher interpolated identically in the galaxy
    image and the quarter-turned noise image; wider defects are noise-filled.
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
    interpolated = interpolated_defects(defect, flag)
    if interpolated.any():
        fill, zero = defect_weighting_masks(interpolated, defect_weighting)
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
        weight_map[zero] = 0.0

    return gal_filled, weight_map, noise_img


def make_ngmix_observation(
    gal, weight, flag, psf, wcs, rng,
    bkg_rms=None, offset=None, psf_offset=None,
    defect_weighting=DEFECT_WEIGHTING, weight_source=WEIGHT_SOURCE,
    unit_noise=None,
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
    bmask = np.where(interpolated, INTERPOLATED, MISSING * defect).astype(np.int32)

    gal_masked, weight_map, noise_img = prepare_ngmix_weights(
        gal, weight, flag, rng, bkg_rms=bkg_rms,
        defect_weighting=defect_weighting,
        weight_source=weight_source,
        noise_rot_k=noise_rot_k,
        unit_noise=unit_noise,
    )

    gal_jacob = ngmix.Jacobian(
        row=(gal.shape[0] - 1) / 2 + float(offset[0]) - psf_row,
        col=(gal.shape[1] - 1) / 2 + float(offset[1]) - psf_col,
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
    """Build a detection patch's observations (no fourfold weight symmetrization)."""
    return build_observations(
        stamp, None, defect_weighting="hole", weight_source=weight_source,
    )


def named_epochs(rows, stamp):
    """Convert per-row epoch indices on ``stamp`` into exposure-CCD names."""
    names = fitted_epochs(stamp)
    for row in rows:
        row["epochs"] = {names[e] for e in row["epochs"]}
    return rows


def _reset_job_without_z(job, err):
    """Clear a failed z stamp and rebuild the object's r-only prior and RNG."""
    job.stamp.z, job.stamp.z_psf, job.stamp.z_failure = [], None, err
    job.stamp.epoch_failures.clear()
    prior, rng = object_prior(job.stamp)
    return job._replace(prior=prior, rng=rng)


class NumbaBackend:
    """One object at a time on the CPU through :mod:`.numba_metacal`.

    An object whose joint fit with HSC z raises is refitted on its r epochs
    alone with a fresh position seed; the joint fit's exception stays in
    ``stamp.z_failure``.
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
            if not job.stamp.z:
                return err
            return self._fit(_reset_job_without_z(job, err))

    def fit(self, jobs):
        """Fit each job: a PerImageResult/MetacalResult, or the exception raised."""
        return [self._fit(job) for job in jobs]

    def detect(self, stamps, owners):
        """Detect rows on each metacalibrated patch."""
        from shapepipe.modules.ngmix_package import numba_metacal

        out = []
        for stamp, owns in zip(stamps, owners):
            try:
                obs = patch_observations(stamp, self._weight_source)
                rows = named_epochs(numba_metacal.detect_patch(obs, owns), stamp)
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
        if os.environ.get("SP_NGMIX_SERVER"):
            from shapepipe.modules.ngmix_package.batches import fit_remote
            from shapepipe.modules.ngmix_package.gpu_server import ServerClient

            client = ServerClient(os.environ["SP_NGMIX_SERVER"])
            run = lambda objs, cs, program="pipeline": fit_remote(  # noqa: E731
                client, objs, cs, program
            )
        else:
            from shapepipe.modules.ngmix_package.jax_backend import JaxEngine

            run = JaxEngine().run
        lock = Lock()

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
            )
            out[k] = named_epochs(
                pid.patch_rows(coadder, m["images"][:, :n_e], owners[k]), stamps[k]
            )
        return out

    def _retry_without_z(self, jobs, out, retry_items):
        if not retry_items:
            return
        retry_jobs = [_reset_job_without_z(jobs[k], err) for k, err in retry_items]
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
                    job.stamp, job.rng,
                    defect_weighting=self._defect_weighting,
                    weight_source=self._weight_source,
                )
            except Exception as err:
                out[k] = err
                continue
            try:
                z_obs = z_observations(
                    job.stamp, job.rng,
                    defect_weighting=self._defect_weighting,
                )
            except Exception as err:
                z_obs = job.stamp.z = []
                job.stamp.z_psf = None
                job.stamp.z_failure = err
            idx.append(k)
            objs.append(obs_arrays([*obs, *z_obs], n_z=len(z_obs)))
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
                if isinstance(r, Exception) and jobs[k].stamp.z:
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
                    if jobs[k].stamp.z:
                        retry_items.append((k, err))
                    else:
                        out[k] = err
                    continue
                out[k] = MetacalResult(r["resdict"], reconv, orig)
        self._retry_without_z(jobs, out, retry_items)
        return out

    def _fit_per_image(self, jobs, objs, cen_sigmas, z_obs_list):
        """Metacalibrate every stamp, then fit every detected row on it.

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
            for row in job.rows:
                n_z, use, masks, origins = pid.prepare_row_for_stamp(
                    row, epochs, r_names, (n, n), z_obs, sigma, o["psf_offset"],
                )
                rows.append(row_arrays(
                    m["images"][row["type"], use], wts[use] * ~masks,
                    o["jac"][use], origins - c, sigma[use] ** 2, n_z=n_z,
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


def z_observations(stamp, rng, defect_weighting=DEFECT_WEIGHTING):
    """Build the observations of ``stamp.z``, which follow the r epochs.

    @sc [decision:shape_measurement.hsc_z_band]
    """
    out = []
    for z in stamp.z:
        z = dict(z)
        psf_wrong = z.pop("psf_wrong")
        obs = make_ngmix_observation(
            rng=rng, defect_weighting=defect_weighting,
            weight_source="exposure_weight", **z,
        )
        obs.update_meta_data({"psf_wrong": psf_wrong})
        out.append(obs)
    return out


def split_z_psf(stamp, reconv_fits, orig_fits):
    """Average r-epoch PSF fits and store z-band PSF fits on ``stamp.z_psf``."""
    if stamp.z:
        n_r = len(orig_fits) - len(stamp.z)
        stamp.z_psf = {
            "reconv": _average_psf_fits(reconv_fits[n_r:]),
            "orig": _average_psf_fits(orig_fits[n_r:]),
        }
        reconv_fits, orig_fits = reconv_fits[:n_r], orig_fits[:n_r]
    return _average_psf_fits(reconv_fits), _average_psf_fits(orig_fits)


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
    z_obs = z_observations(stamp, rng, defect_weighting=defect_weighting)
    rows, reconv_fits, orig_fits = numba_metacal.metacal_fit_per_image(
        gal_obs_list, fitted_epochs(stamp), prior, rows, z_obs
    )
    reconv, orig = split_z_psf(stamp, reconv_fits, orig_fits)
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
    z_obs = z_observations(stamp, rng, defect_weighting=defect_weighting)
    resdict, reconv_fits, orig_fits = numba_metacal.metacal_fit(
        gal_obs_list, prior, z_obs
    )
    reconv, orig = split_z_psf(stamp, reconv_fits, orig_fits)
    return MetacalResult(resdict=resdict, reconv=reconv, orig=orig)
