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
# :func:`locus_nsigma`). The constants are medians over 140 r-band MegaCam
# exposures (seeing 0.5-1.1 arcsec), fitted per exposure to the windowed size
# of Gaia-confirmed single stars; 5-95% ranges: LOCUS_T_WIDTH 0.014-0.028,
# LOCUS_T_NOISE 2.1-3.5, LOCUS_T_SLOPE -0.016 to -0.008.
# Intrinsic relative width of the locus in size.
# @sc [decision:star_selection_psf.star_selection_box]
LOCUS_T_WIDTH = 0.022
# Measurement noise: relative size scatter is LOCUS_T_NOISE / SNR.
# @sc [decision:star_selection_psf.star_selection_box]
LOCUS_T_NOISE = 2.8
# Relative change of stellar size per magnitude, about LOCUS_T_MAG_PIVOT.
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


def locus_nsigma(size, mag, snr, veto=None):
    """Distance of each object from the stellar locus, in sigma.

    The locus is a line in size against magnitude, through
    :func:`size_locus` of the objects without ``veto`` at
    ``LOCUS_T_MAG_PIVOT``, with the relative slope
    ``LOCUS_T_SLOPE``. An object's distance is its relative size offset
    from that line in units of
    ``sqrt(LOCUS_T_WIDTH**2 + (LOCUS_T_NOISE / snr)**2)``, the locus's own
    width and the object's measurement noise, so the selection widens with
    magnitude as the measurement does. Every object gets a distance, vetoed
    or not. In SETools:
    ``locus_nsigma(X2WIN_IMAGE+Y2WIN_IMAGE,MAG_AUTO,SNR_WIN,FLAGS+IMAFLAGS_ISO) < 4``,
    so the locus is placed on the unflagged objects the selection keeps. The
    constants were measured for that size.

    Parameters
    ----------
    size, mag, snr : numpy.ndarray
        Windowed size, magnitude and signal-to-noise of every object.
    veto : numpy.ndarray, optional
        Nonzero for objects that may not place the locus; see
        :func:`size_locus`.

    Returns
    -------
    numpy.ndarray
        Distance from the locus in sigma; ``inf`` for objects with no
        positive size and on CCDs where the locus is undefined.

    """
    size = np.asarray(size, dtype=float)
    mag = np.asarray(mag, dtype=float)
    snr = np.asarray(snr, dtype=float)
    out = np.full(len(size), np.inf)
    centre = size_locus(size, mag, veto)
    usable = (size > 0) & np.isfinite(centre)
    trend = 1.0 + LOCUS_T_SLOPE * (mag[usable] - LOCUS_T_MAG_PIVOT)
    sigma = np.sqrt(
        LOCUS_T_WIDTH ** 2 + (LOCUS_T_NOISE / np.maximum(snr[usable], 1.0)) ** 2
    )
    out[usable] = np.abs(size[usable] / centre - trend) / sigma
    return out


_GAIA_BINARY_CACHE = {}
_EMPTY_GAIA_TREE = object()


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


def _healpix_query_pixels(nside, ra_ok, dec_ok):
    """Return sorted unique order-N nested pixels and their 8 neighbours."""
    try:
        import hpgeom

        spix = np.unique(hpgeom.angle_to_pixel(nside, ra_ok, dec_ok, nest=True, lonlat=True))
        nbrs = hpgeom.neighbors(nside, spix, nest=True).ravel()
        qpix = set(int(x) for x in spix) | {int(x) for x in nbrs if x >= 0}
        return sorted(qpix)
    except ImportError:
        import healpy as hp

        spix = np.unique(hp.ang2pix(nside, ra_ok, dec_ok, nest=True, lonlat=True))
        qpix = set(int(x) for x in spix)
        for x in spix:
            for nb in hp.get_all_neighbours(nside, int(x), nest=True):
                if nb >= 0:
                    qpix.add(int(nb))
        return sorted(qpix)


# A certain single star moves by more than this many times Gaia DR4's typical
# proper-motion error at its magnitude, and has no other source this close.
SINGLE_MIN_PM_SIGMA = 6.7
SINGLE_MIN_SEP_ARCSEC = 4.0
NSS_GALAXY_CANDIDATE = 32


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
    other source within ``SINGLE_MIN_SEP_ARCSEC``. A list of binaries (``.npz``
    or FITS, as image simulations write) knows no stars: there, and with
    ``none``, every object that is not a binary counts as single.
    """
    cat_path = os.environ.get("SP_GAIA_BINARY_CAT", "").strip()
    if not cat_path.endswith((".h5", ".hdf5")):
        return (gaia_binary(ra, dec) == 0).astype(np.int8)
    ra = np.asarray(ra, dtype=np.float64)
    dec = np.asarray(dec, dtype=np.float64)
    out = np.zeros(len(ra), dtype=np.int8)
    ok = np.isfinite(ra) & np.isfinite(dec) & (np.abs(dec) <= 90.0)
    if not np.any(ok):
        return out
    dist, src = _gaia_nearest_hdf5(
        cat_path,
        (cat_path, os.stat(cat_path).st_mtime_ns),
        ra[ok],
        dec[ok],
        ("veto_cut_a", "nss_flags", "sep2_arcsec", "phot_g_mean_mag", "pmra", "pmdec"),
    )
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


def _unit_vectors(ra, dec):
    r, d = np.deg2rad(ra), np.deg2rad(dec)
    c = np.cos(d)
    return np.column_stack([c * np.cos(r), c * np.sin(r), np.sin(d)])


def _gaia_nearest_hdf5(cat_path, cache_key, ra, dec, columns=(), veto_only=False):
    """Nearest source of a HEALPix-indexed Gaia DR4 HDF5 catalogue to each position.

    Returns the distance in arcsec, at the epoch ``$SP_GAIA_EPOCH``, and that
    source's ``columns``; with ``veto_only``, among the binaries (``veto_cut_a``)
    alone. ``footprint_pix6`` lists the pixels the catalogue was
    built for, with or without a source in them. Positions none of whose pixels,
    nor their neighbours (~0.9 deg), are among them lie off the catalogue, which
    raises.
    """
    import h5py
    from scipy.spatial import cKDTree

    meta = _GAIA_BINARY_CACHE.get(cache_key)
    if meta is None:
        with h5py.File(cat_path, "r") as h:
            offsets = np.asarray(h["hpx6_offsets"][:], dtype=np.int64)
            covered = set(h["footprint_pix6"][:].tolist())
            nside = int(h.attrs["healpix_nside"])
            ref_epoch = float(h.attrs.get("ref_epoch", 2017.5))
        meta = (offsets, covered, nside, ref_epoch)
        _GAIA_BINARY_CACHE[cache_key] = meta

    offsets, covered, nside, ref_epoch = meta
    qpix = _healpix_query_pixels(nside, ra, dec)
    if covered.isdisjoint(qpix):
        raise ValueError(
            f"SP_GAIA_BINARY_CAT={cat_path!r} does not cover the queried positions "
            f"(RA [{ra.min():.3f}, {ra.max():.3f}], "
            f"Dec [{dec.min():.3f}, {dec.max():.3f}] deg)."
        )

    names = {"ra", "dec", "pmra", "pmdec", "veto_cut_a", *columns}
    with h5py.File(cat_path, "r") as h:
        src = {
            name: np.concatenate(
                [h[name][offsets[px]:offsets[px + 1]] for px in qpix]
            )
            for name in names
        }
    if veto_only:
        src = {name: v[src["veto_cut_a"] != 0] for name, v in src.items()}
    if len(src["ra"]) == 0:
        return np.full(len(ra), np.inf), {
            name: np.zeros(len(ra), src[name].dtype) for name in columns
        }

    dt = float(os.environ.get("SP_GAIA_EPOCH", "2020.0") or "2020.0") - ref_epoch
    cos_d = np.maximum(np.cos(np.deg2rad(src["dec"])), 1e-6)
    gra = src["ra"] + np.nan_to_num(src["pmra"]) * dt / 3.6e6 / cos_d
    gdec = src["dec"] + np.nan_to_num(src["pmdec"]) * dt / 3.6e6
    dist, i = cKDTree(_unit_vectors(gra, gdec)).query(_unit_vectors(ra, dec))
    return np.rad2deg(dist) * 3600.0, {name: src[name][i] for name in columns}


def gaia_binary(ra, dec):
    """Return 1 for objects within 1 arcsec of a Gaia binary in ``$SP_GAIA_BINARY_CAT``, else 0.

    Supports compact whole-footprint HEALPix-indexed Gaia DR4 HDF5 files
    (``.h5``/``.hdf5``, built with ``workflow/scripts/build_gaia_dr4_unions.py``)
    as well as per-patch ``.npz`` and FITS binary catalogues. ``none`` in place
    of a catalogue marks no object. Raises ``ValueError`` if ``SP_GAIA_BINARY_CAT`` is unset and
    ``FileNotFoundError`` if the configured catalogue file does not exist.
    """
    cat_path = os.environ.get("SP_GAIA_BINARY_CAT", "").strip()
    if not cat_path:
        raise ValueError(
            "SP_GAIA_BINARY_CAT is not set; Gaia binary veto requires a "
            "catalogue built with workflow/scripts/build_gaia_dr4_unions.py "
            "or workflow/scripts/build_gaia_binaries.py."
        )
    if cat_path == "none":
        return np.zeros(len(ra), dtype=np.int8)
    if not os.path.isfile(cat_path):
        raise FileNotFoundError(
            f"SP_GAIA_BINARY_CAT={cat_path!r} does not exist."
        )

    ra = np.asarray(ra, dtype=np.float64)
    dec = np.asarray(dec, dtype=np.float64)
    n = len(ra)
    out = np.zeros(n, dtype=np.int8)
    if n == 0:
        return out

    ok = np.isfinite(ra) & np.isfinite(dec) & (dec >= -90.0) & (dec <= 90.0)
    if not np.any(ok):
        return out

    cache_key = (cat_path, os.stat(cat_path).st_mtime_ns)
    if cat_path.endswith((".h5", ".hdf5")):
        dist, _ = _gaia_nearest_hdf5(cat_path, cache_key, ra[ok], dec[ok], veto_only=True)
        out[ok] = dist < 1.0
        return out

    tree = _GAIA_BINARY_CACHE.get(cache_key)
    if tree is None:
        if cat_path.endswith(".npz"):
            with np.load(cat_path) as z:
                gra = np.asarray(z["ra"], dtype=np.float64)
                gdec = np.asarray(z["dec"], dtype=np.float64)
        else:
            from astropy.io import fits

            with fits.open(cat_path, memmap=True) as hdul:
                d = hdul[1].data
                gra = np.asarray(d["ra"], dtype=np.float64)
                gdec = np.asarray(d["dec"], dtype=np.float64)
        if gra.size == 0:
            tree = _EMPTY_GAIA_TREE
        else:
            from scipy.spatial import cKDTree

            r_rad, d_rad = np.deg2rad(gra), np.deg2rad(gdec)
            c = np.cos(d_rad)
            gxyz = np.column_stack(
                [c * np.cos(r_rad), c * np.sin(r_rad), np.sin(d_rad)]
            )
            tree = cKDTree(gxyz)
        _GAIA_BINARY_CACHE[cache_key] = tree

    if tree is _EMPTY_GAIA_TREE:
        return out

    r_rad, d_rad = np.deg2rad(ra[ok]), np.deg2rad(dec[ok])
    c = np.cos(d_rad)
    xyz = np.column_stack([c * np.cos(r_rad), c * np.sin(r_rad), np.sin(d_rad)])
    rad_1as = np.deg2rad(1.0 / 3600.0)
    dist, _ = tree.query(xyz, distance_upper_bound=rad_1as)
    matched = dist < rad_1as
    if not np.any(matched):
        rad_1deg = 2.0 * np.sin(np.deg2rad(1.0) / 2.0)
        d_cov, _ = tree.query(xyz, distance_upper_bound=rad_1deg)
        if not np.any(np.isfinite(d_cov)):
            raise ValueError(
                f"SP_GAIA_BINARY_CAT={cat_path!r} has no entry within 1 deg of "
                f"the queried positions (RA [{ra[ok].min():.3f}, "
                f"{ra[ok].max():.3f}], Dec [{dec[ok].min():.3f}, "
                f"{dec[ok].max():.3f}] deg)."
            )
    out[ok] = matched.astype(np.int8)
    return out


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
        self._stat_func["locus_nsigma"] = locus_nsigma
        self._stat_func["size_locus"] = size_locus
        self._stat_func["hsm_t_rel"] = hsm_t_rel
        self._stat_func["gaia_binary"] = gaia_binary
        self._stat_func["gaia_single"] = gaia_single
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
