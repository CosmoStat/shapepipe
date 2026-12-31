"""STRING HANDLER.

This module defines a class for handling string operations.

:Author: Axel Guinot

"""

import itertools
import operator
import os
import re

import numpy as np
from modopt.math.stats import sigma_mad
from scipy.spatial import cKDTree

from shapepipe.utilities.gaia import stars_near

# Kernel bandwidth, in the input's units (px for FWHM_IMAGE): close to the
# median stellar-locus width over 80 CCDs in 0.53 and 0.69 arcsec seeing.
# @sc [decision:star_selection_psf.star_selection_box]
LOCUS_BANDWIDTH = 0.1
# Smallest locus width returned, in the input's units.
# @sc [decision:star_selection_psf.star_selection_box]
LOCUS_WIDTH_FLOOR = 0.02
# Below this many values the locus is the median and normalised MAD.
# @sc [decision:star_selection_psf.star_selection_box]
LOCUS_MIN_SIZE = 20
# Smallest KDE peak height, as a fraction of the highest, that can be the locus.
# @sc [decision:star_selection_psf.star_selection_box]
LOCUS_PEAK_FRACTION = 0.2
# A lower peak is a population of its own only if the density between it and
# the highest peak falls below this fraction of its height.
# @sc [decision:star_selection_psf.star_selection_box]
LOCUS_DIP_FRACTION = 0.8
FWHM_PER_SIGMA = 2.0 * np.sqrt(2.0 * np.log(2.0))


def stellar_locus(values, bandwidth=LOCUS_BANDWIDTH, floor=LOCUS_WIDTH_FLOOR):
    """Locate the stellar locus as the smallest-valued population of a 1D sample.

    The centre is the lowest local maximum of the Gaussian kernel density
    estimate that is at least ``LOCUS_PEAK_FRACTION`` of the highest and
    separated from it by a dip below ``LOCUS_DIP_FRACTION`` of its own
    height; with no such peak it is the highest. It is refined by a parabola
    through the peak and its neighbours on a grid of spacing
    ``bandwidth / 10``. The width is the peak's full width at half
    maximum, converted to a Gaussian standard deviation and with the kernel
    removed in quadrature, so it measures the locus and not the kernel.
    Each half-maximum walk stops early at a density minimum, so a
    neighbouring bump (galaxies next to a broad locus) does not widen it.

    Parameters
    ----------
    values : array_like
        Sample, e.g. the equivalent FWHM of the bright objects on a CCD.
    bandwidth : float, optional
        Standard deviation of the Gaussian kernel.
    floor : float, optional
        Smallest width returned.

    Returns
    -------
    tuple of float
        ``(centre, width)``; ``(median, max(normalised MAD, floor))`` below
        ``LOCUS_MIN_SIZE`` values; ``(-1, -1)`` when empty.

    """
    data = np.asarray(values, dtype=float)
    if len(data) == 0:
        return -1.0, -1.0
    if len(data) < LOCUS_MIN_SIZE:
        centre = float(np.median(data))
        return centre, max(float(sigma_mad(data)), floor)

    step = bandwidth / 10.0
    grid = np.arange(
        data.min() - 3.0 * bandwidth, data.max() + 3.0 * bandwidth, step
    )
    density = np.zeros_like(grid)
    # Chunk over the data to bound memory for large samples.
    for chunk in np.array_split(data, max(1, len(data) // 1000)):
        density += np.exp(
            -0.5 * ((grid[:, None] - chunk[None, :]) / bandwidth) ** 2
        ).sum(axis=1)

    # Stars are the smallest sources, so the locus is the lowest distinct
    # population: on a star-poor CCD in sharp seeing, compact galaxies form a
    # taller peak above it. A lower peak joined to the highest by a shallow
    # dip is a bump on the same locus and does not count.
    # The grid extends 3 bandwidths past the data, so every peak is interior.
    peak = int(np.argmax(density))
    inner = density[1:-1]
    peaks = np.flatnonzero(
        (inner > density[:-2])
        & (inner >= density[2:])
        & (inner >= LOCUS_PEAK_FRACTION * density[peak])
    ) + 1
    for candidate in peaks[peaks < peak]:
        if density[candidate:peak].min() < LOCUS_DIP_FRACTION * density[candidate]:
            peak = int(candidate)
            break
    centre = grid[peak]
    if 0 < peak < len(grid) - 1:
        left, top, right = density[peak - 1:peak + 2]
        curvature = left - 2.0 * top + right
        if curvature < 0:
            centre += 0.5 * step * (left - right) / curvature

    half = density[peak] / 2.0
    lo = peak
    while lo > 0 and density[lo] > half and density[lo - 1] <= density[lo]:
        lo -= 1
    hi = peak
    while (
        hi < len(grid) - 1
        and density[hi] > half
        and density[hi + 1] <= density[hi]
    ):
        hi += 1
    x_lo = (
        np.interp(half, density[[lo, lo + 1]], grid[[lo, lo + 1]])
        if density[lo] <= half
        else grid[lo]
    )
    x_hi = (
        np.interp(half, density[[hi, hi - 1]], grid[[hi, hi - 1]])
        if density[hi] <= half
        else grid[hi]
    )
    sigma_peak = (x_hi - x_lo) / FWHM_PER_SIGMA
    width = np.sqrt(max(sigma_peak ** 2 - bandwidth ** 2, floor ** 2))
    return float(centre), float(width)


# Stellar locus in windowed size T = X2WIN_IMAGE + Y2WIN_IMAGE (see
# :func:`size_locus`).
# Relative change of stellar size per magnitude, about LOCUS_T_MAG_PIVOT: the
# median over 140 r-band MegaCam exposures (seeing 0.5-1.1 arcsec) of fits to
# Gaia-confirmed single stars, 5-95% range -0.016 to -0.008.
# @sc [decision:star_selection_psf.star_selection_box]
LOCUS_T_SLOPE = -0.012
# @sc [decision:star_selection_psf.star_selection_box]
LOCUS_T_MAG_PIVOT = 19.0
# Magnitude range of the objects that place the locus.
# @sc [decision:star_selection_psf.star_selection_box]
LOCUS_T_MAG_MIN = 18.0
# @sc [decision:star_selection_psf.star_selection_box]
LOCUS_T_MAG_MAX = 20.5


def size_locus(size, mag, veto=None):
    """Windowed size of the stellar locus at ``LOCUS_T_MAG_PIVOT``.

    Each object's size is divided by the locus trend
    ``1 + LOCUS_T_SLOPE * (mag - LOCUS_T_MAG_PIVOT)``, converted to the FWHM
    of the Gaussian with that second-moment size (``T = 2 sigma**2``), and
    the locus is :func:`stellar_locus` of these FWHMs over the objects with
    ``LOCUS_T_MAG_MIN < mag < LOCUS_T_MAG_MAX`` and no ``veto``: the lowest
    distinct peak, so compact galaxies outnumbering the stars do not take it.

    Parameters
    ----------
    size, mag : numpy.ndarray
        Windowed size and magnitude of every object.
    veto : numpy.ndarray, optional
        Nonzero for objects that may not place the locus (flagged or
        masked); by default every object may.

    Returns
    -------
    float
        Locus size, in the units of ``size``; ``nan`` with no positive size
        in the magnitude range.

    """
    size = np.asarray(size, dtype=float)
    mag = np.asarray(mag, dtype=float)
    trend = 1.0 + LOCUS_T_SLOPE * (mag - LOCUS_T_MAG_PIVOT)
    bright = (size > 0) & (mag > LOCUS_T_MAG_MIN) & (mag < LOCUS_T_MAG_MAX)
    if veto is not None:
        bright &= np.asarray(veto) == 0
    if not bright.any():
        return np.nan
    fwhm = FWHM_PER_SIGMA * np.sqrt(size[bright] / trend[bright] / 2.0)
    return 2.0 * (stellar_locus(fwhm)[0] / FWHM_PER_SIGMA) ** 2


def hsm_t_rel(vignets, mag, veto=None):
    """Relative adaptive-moment size offset ``|T_HSM - T_bright| / T_bright`` per object.

    Measures HSM adaptive moments (``T = 2 * sigma**2``) directly on each
    unflagged SExtractor vignet (masking sentinel pixels and raw-zero blocks
    below ``-6 sigma`` of the sky border), sets ``T_bright`` from the CCD's
    bright-star locus (``18 < mag < 20.5``), and returns ``|T / T_bright - 1|``.
    Objects with failed moments or outside the candidate magnitude range return
    ``inf``.
    """
    import galsim

    mag = np.asarray(mag, dtype=float)
    n = len(mag)
    out = np.full(n, np.inf, dtype=float)
    vigs = np.asarray(vignets, dtype=np.float64)
    if vigs.ndim != 3 or len(vigs) != n:
        return out

    cand = np.isfinite(mag) & (mag > 16.0) & (mag < 23.0)
    if veto is not None:
        cand &= np.asarray(veto) == 0

    t_hsm = np.full(n, np.nan, dtype=float)
    ny, nx = vigs.shape[1], vigs.shape[2]
    border = np.zeros((ny, nx), dtype=bool)
    border[:4, :] = True
    border[-4:, :] = True
    border[:, :4] = True
    border[:, -4:] = True

    for i in np.flatnonzero(cand):
        v = vigs[i]
        valid = np.isfinite(v) & (v > -1e20)
        bvals = v[border & valid]
        if bvals.size < 16:
            continue
        sky_med = float(np.median(bvals))
        mad = float(np.median(np.abs(bvals - sky_med)))
        sig_sky = 1.4826 * mad
        bad = ~valid
        if sig_sky > 0.0:
            bad |= v < (sky_med - 6.0 * sig_sky)
        if int(np.sum(bad)) > (ny * nx) // 2:
            continue
        im = galsim.ImageD(np.where(bad, 0.0, v - sky_med), scale=1.0)
        bmask = galsim.ImageI(bad.astype(np.int32), scale=1.0)
        mom = galsim.hsm.FindAdaptiveMom(im, badpix=bmask, strict=False)
        if (
            mom.moments_status == 0
            and mom.moments_sigma > 0.0
            and np.isfinite(mom.moments_sigma)
        ):
            t_hsm[i] = 2.0 * (float(mom.moments_sigma) ** 2)

    bright = (
        cand
        & (mag > LOCUS_T_MAG_MIN)
        & (mag < LOCUS_T_MAG_MAX)
        & np.isfinite(t_hsm)
        & (t_hsm > 0.0)
    )
    if int(np.sum(bright)) < 3:
        return out
    fwhm_b = FWHM_PER_SIGMA * np.sqrt(0.5 * t_hsm[bright])
    centre_fwhm = stellar_locus(fwhm_b)[0]
    if np.isfinite(centre_fwhm) and centre_fwhm > 0.0:
        t_bright = 2.0 * (centre_fwhm / FWHM_PER_SIGMA) ** 2
    else:
        t_bright = float(np.median(t_hsm[bright]))
    if not (np.isfinite(t_bright) and t_bright > 0.0):
        return out

    ok = np.isfinite(t_hsm) & (t_hsm > 0.0)
    out[ok] = np.abs(t_hsm[ok] - t_bright) / t_bright
    return out


# A certain single star moves by more than this many times Gaia DR4's typical
# proper-motion error at its magnitude, and has no other source this close.
SINGLE_MIN_PM_SIGMA = 6.7
# @sc [decision:star_selection_psf.star_selection_box]
SINGLE_MIN_SEP_ARCSEC = 4.0
# @sc [decision:star_selection_psf.star_selection_box]
CANDIDATE_MIN_SEP_ARCSEC = 2.5
# @sc [decision:star_selection_psf.star_selection_box]
GAIA_PAIR_VETO_ARCSEC = 2.0
# @sc [decision:star_selection_psf.star_selection_box]
GOLDEN_MAG_MAX = 22.5
# @sc [decision:star_selection_psf.star_selection_box]
GOLDEN_HSM_T_REL_MAX = 0.12
NSS_GALAXY_CANDIDATE = 32
GAIA_DR4_EPOCH = 2017.5


def gaia_dr4_pm_error(g_mag):
    """Typical Gaia DR4 proper-motion error along RA [mas/yr] at magnitude G.

    ESA's performance model: 0.58 per year times the DR4 parallax error, which is
    0.749 times DR3's.
    """
    z = 10.0 ** (0.4 * (np.maximum(g_mag, 13.0) - 15.0))
    return 0.58 * 0.749e-3 * np.sqrt(40.0 + 800.0 * z + 30.0 * z**2)


def gaia_single(ra, dec):
    """Return 1 for objects that Gaia shows to be a single star, else 0.

    Read from the whole-survey Gaia DR4 file (``.h5``) named by
    ``$SP_GAIA_BINARY_CAT``: within 1 arcsec of a source that is not one of its
    binaries (``veto_cut_a``) nor a galaxy candidate, moves by more than
    ``SINGLE_MIN_PM_SIGMA`` typical errors, which no galaxy does, and has no
    other source within ``SINGLE_MIN_SEP_ARCSEC``. A simulation's ``.npz`` file
    can carry ``single_ra`` and ``single_dec`` for its certified single stars,
    kept separate from its ``ra``, ``dec`` binaries; without those arrays, or
    with FITS or ``none``, every object that is not a binary counts as single.
    """
    cat_path = os.environ["SP_GAIA_BINARY_CAT"]
    if cat_path.endswith((".h5", ".hdf5")):
        out = np.zeros(len(ra), dtype=np.int8)
        ok, ra, dec = _on_sky(ra, dec)
        if not ok.any():
            return out
        src = _gaia_dr4_sources(cat_path, ra, dec)
        dist, i = _nearest(src["ra"], src["dec"], ra, dec)
        src = {name: values[i] for name, values in src.items()}
        moves = np.hypot(src["pmra"], src["pmdec"]) > (
            SINGLE_MIN_PM_SIGMA * gaia_dr4_pm_error(src["phot_g_mean_mag"])
        )
        out[ok] = (
            (dist < 1.0)
            & (src["veto_cut_a"] == 0)
            & (src["nss_flags"] & NSS_GALAXY_CANDIDATE == 0)
            & moves
            & (src["sep2_arcsec"] > SINGLE_MIN_SEP_ARCSEC)
        )
        return out
    singles = _list_of_singles(cat_path)
    if singles is None:
        return (gaia_binary(ra, dec) == 0).astype(np.int8)
    out = np.zeros(len(ra), dtype=np.int8)
    ok, ra_ok, dec_ok = _on_sky(ra, dec)
    if not ok.any():
        return out
    out[ok] = _match_list(singles[0], singles[1], ra_ok, dec_ok, cat_path) & (
        gaia_binary(ra_ok, dec_ok) == 0
    )
    return out


def _on_sky(ra, dec):
    """Which positions are on the sky, and those."""
    ra, dec = np.asarray(ra, dtype=np.float64), np.asarray(dec, dtype=np.float64)
    ok = np.isfinite(ra) & np.isfinite(dec) & (np.abs(dec) <= 90.0)
    return ok, ra[ok], dec[ok]


def _unit_vectors(ra, dec):
    r, d = np.deg2rad(np.asarray(ra, dtype=np.float64)), np.deg2rad(np.asarray(dec, dtype=np.float64))
    c = np.cos(d)
    return np.column_stack([c * np.cos(r), c * np.sin(r), np.sin(d)])


def _nearest(cat_ra, cat_dec, ra, dec):
    """Distance [arcsec] and index of the catalogue's entry nearest to each position."""
    dist, i = cKDTree(_unit_vectors(cat_ra, cat_dec)).query(_unit_vectors(ra, dec))
    return np.rad2deg(dist) * 3600.0, i


def _gaia_dr4_sources(cat_path, ra, dec):
    """The columns of Gaia DR4's sources around some positions, moved to 2020.0."""
    names = ("ra", "dec", "pmra", "pmdec", "phot_g_mean_mag", "sep2_arcsec",
             "nss_flags", "veto_cut_a")
    src = dict(zip(names, stars_near(cat_path, ra, dec, names)))
    years = 2020.0 - GAIA_DR4_EPOCH
    cos_d = np.maximum(np.cos(np.deg2rad(src["dec"])), 1e-6)
    src["ra"] = src["ra"] + np.nan_to_num(src["pmra"]) * years / 3.6e6 / cos_d
    src["dec"] = src["dec"] + np.nan_to_num(src["pmdec"]) * years / 3.6e6
    return src


def _list_of_binaries(cat_path):
    """``ra``, ``dec`` of a simulation's binaries, in an ``.npz`` or FITS file."""
    if cat_path.endswith(".npz"):
        with np.load(cat_path) as z:
            return z["ra"], z["dec"]
    from astropy.io import fits

    data = fits.getdata(cat_path, 1)
    return data["ra"], data["dec"]


def _list_of_singles(cat_path):
    """``single_ra``, ``single_dec`` of a simulation's certified single stars, or ``None``."""
    if not cat_path.endswith(".npz"):
        return None
    with np.load(cat_path) as z:
        if "single_ra" not in z.files:
            return None
        return z["single_ra"], z["single_dec"]


def _match_list(cat_ra, cat_dec, ra, dec, cat_path):
    """Boolean match within 1 arcsec against a coordinate list, guarding against off-sky files."""
    if len(cat_ra) == 0:
        return np.zeros(len(ra), dtype=bool)
    dist, _ = _nearest(cat_ra, cat_dec, ra, dec)
    if dist.min() > 3600.0:
        raise ValueError(
            f"SP_GAIA_BINARY_CAT={cat_path!r} has no entry within 1 deg of "
            f"RA {ra.min():.3f} to {ra.max():.3f}, "
            f"Dec {dec.min():.3f} to {dec.max():.3f}"
        )
    return dist < 1.0


def gaia_star(ra, dec, star_ra, star_dec):
    """Whether a star is within 1 arcsec: a source of Gaia DR4 that is not a galaxy
    candidate, where ``$SP_GAIA_BINARY_CAT`` is its table (``.h5``), and else, as in a
    simulation, one of the stars at ``star_ra``, ``star_dec``."""
    cat_path = os.environ.get("SP_GAIA_BINARY_CAT", "")
    out = np.zeros(len(ra), dtype=bool)
    ok, ra, dec = _on_sky(ra, dec)
    if cat_path.endswith((".h5", ".hdf5")) and ok.any():
        src = _gaia_dr4_sources(cat_path, ra, dec)
        dist, i = _nearest(src["ra"], src["dec"], ra, dec)
        out[ok] = (dist < 1.0) & (src["nss_flags"][i] & NSS_GALAXY_CANDIDATE == 0)
    elif len(star_ra) and ok.any():
        out[ok] = _nearest(star_ra, star_dec, ra, dec)[0] < 1.0
    return out


def gaia_binary(ra, dec):
    """Return 1 for objects within 1 arcsec of a Gaia binary in ``$SP_GAIA_BINARY_CAT``, else 0.

    The file is the whole-survey Gaia DR4 table (``.h5``, built with
    ``workflow/scripts/build_gaia_dr4_unions.py``) or a list of binaries (``.npz`` or
    FITS). ``none`` in its place, or an empty list, marks no object; a file for another
    part of the sky raises ``ValueError``.
    """
    cat_path = os.environ["SP_GAIA_BINARY_CAT"]
    out = np.zeros(len(ra), dtype=np.int8)
    ok, ra, dec = _on_sky(ra, dec)
    if cat_path == "none" or not ok.any():
        return out
    if cat_path.endswith((".h5", ".hdf5")):
        src = _gaia_dr4_sources(cat_path, ra, dec)
        binary = src["veto_cut_a"] != 0
        dist, _ = _nearest(src["ra"][binary], src["dec"][binary], ra, dec)
        out[ok] = dist < 1.0
    else:
        cat_ra, cat_dec = _list_of_binaries(cat_path)
        out[ok] = _match_list(cat_ra, cat_dec, ra, dec, cat_path)
    return out


def neighbor_sep(ra, dec):
    """Angular separation [arcsec] to the nearest other detection in the catalogue."""
    n = len(ra)
    out = np.full(n, np.inf, dtype=np.float64)
    ok, ra_ok, dec_ok = _on_sky(ra, dec)
    if int(np.sum(ok)) < 2:
        return out
    pts = _unit_vectors(ra_ok, dec_ok)
    dist, _ = cKDTree(pts).query(pts, k=2)
    out[ok] = np.rad2deg(dist[:, 1]) * 3600.0
    return out


def gaia_psf_veto(ra, dec):
    """Return 1 for objects vetoed by Gaia DR4 for PSF fitting, else 0.

    On the whole-survey Gaia DR4 table (``.h5``) this vetoes objects within
    1 arcsec of a Gaia binary (``veto_cut_a``), a Gaia galaxy candidate
    (``NSS_GALAXY_CANDIDATE``), or a source with another Gaia neighbour within
    ``GAIA_PAIR_VETO_ARCSEC``. On simulation ``.npz``, FITS, or ``none`` inputs
    this matches :func:`gaia_binary`.
    """
    cat_path = os.environ["SP_GAIA_BINARY_CAT"]
    if not cat_path.endswith((".h5", ".hdf5")):
        return gaia_binary(ra, dec)
    out = np.zeros(len(ra), dtype=np.int8)
    ok, ra_ok, dec_ok = _on_sky(ra, dec)
    if not ok.any():
        return out
    src = _gaia_dr4_sources(cat_path, ra_ok, dec_ok)
    dist, i = _nearest(src["ra"], src["dec"], ra_ok, dec_ok)
    veto = (dist < 1.0) & (
        (src["veto_cut_a"][i] != 0)
        | ((src["nss_flags"][i] & NSS_GALAXY_CANDIDATE) != 0)
        | (src["sep2_arcsec"][i] <= GAIA_PAIR_VETO_ARCSEC)
    )
    binary = src["veto_cut_a"] != 0
    if np.any(binary):
        dist_b, _ = _nearest(src["ra"][binary], src["dec"][binary], ra_ok, dec_ok)
        veto |= dist_b < 1.0
    out[ok] = veto
    return out


def psf_golden_single(ra, dec, mag, vignets, veto=None):
    """Return 1 for isolated certain single stars that anchor the first PSF fit, else 0.

    A golden star is a Gaia DR4 certain single star (:func:`gaia_single`), has
    no other detection in the CCD catalogue within ``SINGLE_MIN_SEP_ARCSEC``,
    lies below ``GOLDEN_MAG_MAX``, and sits within ``GOLDEN_HSM_T_REL_MAX`` of
    the CCD bright-star adaptive-moment size locus.
    """
    mag = np.asarray(mag, dtype=float)
    single = gaia_single(ra, dec) == 1
    iso = neighbor_sep(ra, dec) > SINGLE_MIN_SEP_ARCSEC
    t_rel = hsm_t_rel(vignets, mag, veto)
    return (
        single
        & iso
        & np.isfinite(mag)
        & (mag < GOLDEN_MAG_MAX)
        & (t_rel < GOLDEN_HSM_T_REL_MAX)
    ).astype(np.int8)


class StrInterpreter(object):
    """String Interpreter Class.

    Class to handle operation/comparison in a string.

    Parameters
    ----------
    string : str
        String to interpret
    catralog : dict, recarray or str
        If type(catalogue) == str : assume a SExtractor fits catalogue and
        read parameter in it else : assume the catalogue is already open and
        look into it
    make_compare : bool
        If true assume a comparison in the string
    mask_dict : dict
        Dictionary containing mask usable for the operation
    autorun : bool
        If true return directly the result

    """

    def __init__(self, string, catalogue, make_compare=False, mask_dict=None):

        if type(string) is not str:
            raise ValueError("string has to be str type")
        else:
            self._string = string

        if catalogue is not None:
            if type(catalogue) is str:
                from shapepipe.pipeline.file_io import FITSCatalogue

                file = FITSCatalogue(catalogue, SEx_catalogue=True)
                file.open()
                self._cat = file.get_data()
                file.close()
            else:
                self._cat = catalogue
        else:
            raise ValueError("catalogue not provided")

        self._make_compare = make_compare

        if mask_dict is not None:
            self._mask = mask_dict

        self._init_stat_function()
        self._comp_dict = {
            "<": operator.lt,
            ">": operator.gt,
            "<=": operator.le,
            ">=": operator.ge,
            "==": operator.eq,
            "!=": operator.ne,
        }

        self.result = self.interpret(self._string, self._make_compare)

    def interpret(
        self,
        string,
        make_compare=False,
        make_func=True,
        make_operate=True,
    ):
        """Interpret.

        This function handles the different possible operations

        Parameters
        ----------
        str:  string
            string to interpret
        make_compare : bool
            If true look for a comparison
        make_func : bool
            If true look for a function
        make_operate : bool
            If true look for an operation

        Returns
        -------
        array or float
            Result of the current operation.

        Notes
        -----
        This is a recursive function.

        """
        if make_compare:
            result = self._compare(string)
        else:
            if make_operate:
                string_split = re.split(r"\*|\/|\-|\+\s*(?![^()]*\))", string)
                result = self._operate(string, string_split)
            else:
                if make_func:
                    result = self._apply_func(string)
                else:
                    result = self._get_value(string)

        return result

    def _compare(self, string):
        """Handle Comparison in a String.

        This function transform condition in a string to real condition.

        Parameters
        ----------
        string : str
            strind containing the comparison.

        """
        comp = "<|>|<=|>=|==|!="

        if len(re.split(comp, string)) != 2:
            raise Exception(
                "Only one comparison in [<, >, <=, >=, ==, !=] per line"
            )

        for operator in ["<=", ">=", "<", ">", "==", "!="]:
            terms = re.split(operator, string)
            if len(terms) == 2:
                self._make_compare = False
                first = self.interpret(terms[0], self._make_compare)
                second = self.interpret(terms[1], self._make_compare)

                return self._comp_dict[operator](first, second)

    def _apply_func(self, string):
        """Parse Input String for Function Name and Apply Function.

        Parameters
        ----------
        str: string
            input string

        Returns
        -------
        float
            result of the function

        """
        str_split = re.split(r"\(|\)", string)

        if len(str_split) == 1:
            return self.interpret(
                str_split[0],
                self._make_compare,
                make_func=False,
                make_operate=False,
            )
        elif len(str_split) == 3:
            str_split_2 = re.split(",", str_split[1])
            if len(str_split_2) > 1:
                param = [
                    self.interpret(
                        char,
                        self._make_compare,
                        make_func=False,
                        make_operate=True,
                    )
                    for char in str_split_2
                ]

                # Evaluate statistical function, raise error if failure
                # occurs during computation
                try:
                    res = self._stat_func[str_split[0]](*param)
                except Exception:
                    raise
                return res

            else:
                if str_split[0] not in self._stat_func:
                    raise KeyError(
                        f"Invalid function '{str_split[0]}' in expression "
                        + f"'{string}'"
                    )
                return self._stat_func[str_split[0]](
                    self.interpret(
                        str_split[1],
                        self._make_compare,
                        make_func=False,
                        make_operate=True,
                    )
                )
        else:
            raise Exception(
                "Only one function can be applied. Problem with the "
                + f"term: {string}"
            )

    def _init_stat_function(self):
        """Initialise Available Stat Functions.

        Create a dictionary containing the functions.

        """
        self._stat_func = {}
        self._stat_func["mean"] = np.mean
        self._stat_func["median"] = np.median
        self._stat_func["mode"] = self._mode
        self._stat_func["locus_width"] = self._locus_width
        self._stat_func["size_locus"] = size_locus
        self._stat_func["hsm_t_rel"] = hsm_t_rel
        self._stat_func["gaia_binary"] = gaia_binary
        self._stat_func["gaia_single"] = gaia_single
        self._stat_func["neighbor_sep"] = neighbor_sep
        self._stat_func["gaia_psf_veto"] = gaia_psf_veto
        self._stat_func["psf_golden_single"] = psf_golden_single
        self._stat_func["sqrt"] = np.sqrt
        self._stat_func["pow"] = pow
        self._stat_func["log"] = np.log
        self._stat_func["log10"] = np.log10
        self._stat_func["exp"] = np.exp
        self._stat_func["std"] = np.std
        self._stat_func["var"] = np.var
        self._stat_func["sigma_mad"] = self._sigma_mad
        self._stat_func["len"] = len
        self._stat_func["min"] = min
        self._stat_func["max"] = max
        self._stat_func["homogen"] = self._test_homogeneity

    def _mean(self, input):
        """Get Mean.

        Compute the mean of a distribution.

        Parameters
        ----------
        input : numpy.ndarray
            Numpy array containing the data.

        Returns
        -------
        float
            mean, if input array has size > 0; -1, otherwise

        """
        cat_size = len(input)
        if cat_size == 0:
            return -1
        else:
            return np.mean()

    def _mode(self, input):
        """Get Mode.

        Compute the stellar-locus peak of a continuous distribution: the
        lowest significant peak of its Gaussian kernel density estimate; see
        :func:`stellar_locus`.

        Parameters
        ----------
        input : numpy.ndarray
            Numpy array containing the data.

        Returns
        -------
        float
            mode, if input array has 20 or more elements;
            median, if input array has >0 and <20 elements;
            -1, if input array has 0 elements

        """
        return stellar_locus(input)[0]

    def _locus_width(self, input):
        """Get Locus Width.

        Compute the Gaussian-equivalent standard deviation of the peak whose
        centre ``mode`` returns; see :func:`stellar_locus`.

        Parameters
        ----------
        input : numpy.ndarray
            Numpy array containing the data.

        Returns
        -------
        float
            width of the peak, if input array has 20 or more elements;
            normalised MAD about the median, if it has >0 and <20 elements;
            -1, if input array has 0 elements

        """
        return stellar_locus(input)[1]

    def _sigma_mad(self, input):
        """Get Mean Absolute Deviation.

        Compute median absolute deviation (MAD).

        Parameters
        ----------
        input : numpy.ndarray
            input data

        Returns
        -------
        float
            MAD, if input size > 0;
            -1 if input size is 0

        """
        if len(input) == 0:
            return -1
        else:
            return sigma_mad(input)

    def _test_homogeneity(self, *args):
        """Test Homogeneity.

        Test homogeneity on 1D or 2D space.

        Parameters
        ----------
        param1 : numpy.ndarray
            Array on which the homogeneity test is performed
        param2 : numpy.ndarray, optional
            Array on which the homogeneity test is performed
        nb_cells : int
            Number of cells in the space. (note : has to be a square number)

        Returns
        -------
        float
            Percentage of inhomogeneity compared to worse possible case
            (based on the standard deviation)

        """
        if len(args) == 2:
            n_param = 1
            param = [args[0]]
            n_cells = args[1]
        elif len(args) == 3:
            n_param = 2
            param = [args[0], args[1]]
            n_cells = args[2]
        else:
            raise ValueError(
                "Inputs should be param_1, param_2 [optional], n_cells"
            )

        if n_param == 2:
            if len(param[0]) != len(param[1]):
                raise ValueError(
                    "Both param_1 and param_2 must have the same "
                    + f"length : {len(param[0])}, {len(param[1])}"
                )

        if np.sqrt(n_cells) % 1 != 0:
            raise ValueError("N_cells must be a square number")

        n_tot = len(param[0])
        homo_ratio = float(n_tot) / float(n_cells)

        param_min = []
        param_max = []
        for idx in param:
            step = (np.max(idx) - np.min(idx)) / pow(
                n_cells, 1.0 / float(n_param)
            )
            param_min.append(
                [val for val in np.arange(np.min(idx), np.max(idx), step)]
            )
            param_max.append(
                [
                    val
                    for val in np.arange(
                        np.min(idx) + step, np.max(idx) + step, step
                    )
                ]
            )

        if n_param == 1:
            n_obj = np.asarray(
                [
                    float(
                        len(
                            np.where(
                                (param[0] >= param_min[0][idx])
                                & (param[0] <= param_max[0][idx])
                            )[0]
                        )
                    )
                    for idx in range(int(n_cells))
                ]
            )
        elif n_param == 2:
            it = itertools.product(range(int(np.sqrt(n_cells))), repeat=2)
            n_obj = np.asarray(
                [
                    float(
                        len(
                            np.where(
                                (param[0] >= param_min[0][idx_i])
                                & (param[0] <= param_max[0][idx_i])
                                & (param[1] >= param_min[1][idx_j])
                                & (param[1] <= param_max[1][idx_j])
                            )[0]
                        )
                    )
                    for idx_i, idx_j in it
                ]
            )

        actual_std = np.std(n_obj / homo_ratio)

        worse_std = np.zeros((int(n_cells), 1))
        worse_std[0] = n_tot / homo_ratio
        worse_std = np.std(worse_std)

        return actual_std / worse_std * 100.0

    def _operate(self, string, string_split):
        """Handle Operation in a String.

        Make operation between catalogue's parameters and/or numbers.

        Parameters
        ----------
        string : str
            Parameter or linear combination of parameters.
        string_split : str
            String split option

        Returns
        -------
        float
            Result of the operation

        Notes
        -----
        It's used as a recursive function

        """
        op = r"\*|\/|\-|\+\s*(?![^()]*\))"
        if string is None:
            raise ValueError("Parameter not specified")
        if string_split is None:
            raise ValueError("Parameters splited not specified")

        if len(re.split(op, string)) == 1:
            return self.interpret(string, make_operate=False)

        tmp = self._string_op_func(
            re.split(r"\+\s*(?![^()]*\))", string),
            string_split,
            operator.add,
            0,
        )
        if not np.isscalar(tmp) or tmp != "pass":
            return tmp
        else:
            tmp = self._string_op_func(
                re.split(r"\-\s*(?![^()]*\))", string),
                string_split,
                operator.sub,
                "init",
            )
            if not np.isscalar(tmp) or tmp != "pass":
                return tmp
            else:
                tmp = self._string_op_func(
                    re.split(r"\*\s*(?![^()]*\))", string),
                    string_split,
                    operator.mul,
                    1,
                )
                if not np.isscalar(tmp) or tmp != "pass":
                    return tmp
                else:
                    return self._string_op_func(
                        re.split(r"\/\s*(?![^()]*\))", string),
                        string_split,
                        operator.truediv,
                        "init",
                    )

    def _string_op_func(self, string_op, string_split, op, tmp):
        r"""Perform a Specified Operation.

        This function handle the posible operation between parameters.

        Parameters
        ----------
        string_op : list
            List of parameters to operate.
        string_split : list
            The different parameter splitted using
            '\*|\/|\-|\+\s*(?![^()]*\))' as delimiter.
        op : func
            The kind of operation provided as an operator function
            (Example : operator.sub).
        tmp : str or float
            Temporary result of the global operation or value to
            initiate operation.

        Returns
        -------
        float or str
            Result of the operation or 'pass' if there are remaining operations

        """
        if len(string_op) > 2:
            for operator in string_op:
                if isinstance(tmp, str) and tmp == "init":
                    tmp = self._operate(operator, string_split)
                else:
                    tmp = op(tmp, self._operate(operator, string_split))
            return tmp
        elif len(string_op) == 2:
            if string_op[0] in string_split:
                first = self.interpret(string_op[0], make_operate=False)
            else:
                first = self._operate(string_op[0], string_split)
            if string_op[1] in string_split:
                second = self.interpret(string_op[1], make_operate=False)
            else:
                second = self._operate(string_op[1], string_split)
            return op(first, second)
        else:
            return "pass"

    def _get_value(self, string):
        """Get Value.

        Return the value of the corresponding parameter. Or return a float
        with a number as parameter.

        Parameters
        ----------
        string : str
            Parameter of the catalogue.

        Returns
        -------
        float
            Value of the parameter. Or float

        Notes
        -----
        You can't perform operations here!

        """
        if string is None:
            raise ValueError("Parameter not specified")

        try:
            string_value = float(string)
            return string_value
        except Exception:
            str_split = re.split(r"\{|\}", string)
            if len(str_split) == 1:
                try:
                    return self._cat[string]
                except Exception:
                    raise ValueError(
                        "String has to be a float or a catalogue parameter. "
                        + f"{string} not found"
                    )
            if len(str_split) == 3:
                if str_split[1] in self._mask.keys():
                    try:
                        return self._cat[str_split[0]][self._mask[str_split[1]]]
                    except Exception:
                        raise ValueError(
                            "String has to be a catalogue parameter. "
                            + f"{str_split[0]} not found"
                        )
                else:
                    raise ValueError(
                        f"Mask has to be provided. {str_split[1]} not "
                        + "found in mask"
                    )
