"""THE PSF OF ONE SUBARU VISIT, FITTED TO ITS STARS ON ALL CHIPS TOGETHER.

Reads the calibrated chips of a visit, ``CORR-<visit>-<chip>.fits``, cuts out its
stars, and fits tael's model of the whole camera to them::

    python -m shapepipe.utilities.hsc_visit --band g --visit 261150 \\
        --chips-dir CHIPS --gaia gaia_dr4_unions.h5 \\
        --out-psf 261150.npz --out-stars 261150_stars.npz --threads 8

``--out-psf`` is what :class:`~shapepipe.utilities.hsc.HscCoaddPsf` reads from its
``visit_psfs`` folder. ``--out-stars`` is enough to fit the visit again, or to test
its PSF, without the images: every array has one row per star, in pixels and axes of
the star's own chip. Each file is written under another name and renamed, the PSF
last, so a PSF on disk means that the visit is done. Nothing is fetched.

The stars are Gaia DR4's single ones and, beside them, every other unsaturated peak
of the visit that looks like Subaru's own PSF at its place. Gaia's alone are half of
what a visit holds: the rest is brighter than they go, too faint for Gaia, or fails
its checks. tael tests each of the rest against a first fit to Gaia's.

A visit is fitted again from its stars alone, taking its band and number from them::

    python -m shapepipe.utilities.hsc_visit --stars 261150_stars.npz --out-psf 261150.npz
"""

import argparse
import json
import os
import re
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from functools import partial
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import NoConvergence, WCS
from scipy.ndimage import gaussian_filter, maximum_filter

from shapepipe.pipeline.str_handler import GAIA_DR4_EPOCH, NSS_GALAXY_CANDIDATE
from shapepipe.utilities.gaia import stars_near
from shapepipe.utilities.hsc import held_monomials

STAMP = 51
HALF = STAMP // 2
_Y, _X = np.mgrid[:STAMP, :STAMP] - HALF
_R = np.hypot(_X, _Y)

# A chip's extensions, by place: those of z have no names.
IMAGE, MASK, VARIANCE = 1, 2, 3

# A pixel in one of these planes of a chip's mask is not used.
BAD_PLANES = ("BAD", "SAT", "EDGE", "CR", "NO_DATA", "SUSPECT", "INTRP", "UNMASKEDNAN")

# Gaia's single stars: fainter than saturation in a visit, moving as no galaxy does
# [mas/yr], no other source so close [arcsec], and a color the PSF's laws cover.
GMAX_SATURATED = 17.5
MIN_MOTION = 3.0
MIN_SEPARATION = 4.0
BP_RP = (0.6, 2.9)

MIN_SNR = 20.0
# The visit's own stars enter the fit above this S/N. Their moments agree with Subaru's
# PSF at their place, in the logarithm of the area and in ellipticity, to this or to
# 3 and 4 sigma.
OWN_MIN_SNR = 30.0
OWN_LN_AREA, OWN_SHAPE = 0.1, 0.05
# An own star's box is placed anew on its center if that lies further out [pixels].
MAX_OFF_CENTER = 0.7
# tael's term in flux is made for magnitudes from 18, where a star saturates. This many
# electrons are 18 on that scale. tael takes single stars down to 22.5 and would leave out
# fainter ones; here it tests those as it does the visit's own.
ELECTRONS_AT_18 = 4e6
MAG_SINGLE, MAG_MIN, MAG_MAX = 22.5, 17.5, 26.0
# The stars of a chip that enter the fit, those of highest S/N: the memory grows with the
# square of their number, to 17 GB for 12,000 on the camera.
MAX_PER_CHIP = 120
# The image may be this far [pixels] from Gaia's place: a chip's own astrometry is off
# by 0.1 arcsec, and more means that something else was measured.
MAX_SHIFT = 2.0


def single_stars(gaia, ra, dec, year):
    """Gaia DR4's single stars around the positions ``ra``, ``dec``, where they were in ``year``."""
    names = ("ra", "dec", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp",
             "nss_flags", "veto_cut_a", "sep2_arcsec")
    s = dict(zip(names, stars_near(gaia, ra, dec, names)))
    keep = (
        (s["veto_cut_a"] == 0)
        & (s["nss_flags"] & NSS_GALAXY_CANDIDATE == 0)
        & (np.hypot(s["pmra"], s["pmdec"]) > MIN_MOTION)
        & (s["sep2_arcsec"] > MIN_SEPARATION)
        & (s["phot_g_mean_mag"] > GMAX_SATURATED)
        & (s["bp_rp"] > BP_RP[0]) & (s["bp_rp"] < BP_RP[1])
    )
    s = {k: v[keep].astype(np.float64) for k, v in s.items()}
    moved = (year - GAIA_DR4_EPOCH) / 3.6e6
    return {
        "ra": s["ra"] + s["pmra"] * moved / np.cos(np.radians(s["dec"])),
        "dec": s["dec"] + s["pmdec"] * moved,
        "mag": s["phot_g_mean_mag"],
        "bp_rp": s["bp_rp"],
    }


def _moments(stamp):
    """Adaptive moments: g1, g2, area T, and the place of the center from the middle."""
    import galsim

    m = galsim.hsm.FindAdaptiveMom(
        galsim.ImageD(np.ascontiguousarray(stamp, np.float64)), strict=False
    )
    if m.moments_status != 0:
        return np.full(5, np.nan)
    s = m.observed_shape
    middle = (np.array(stamp.shape[::-1]) + 1) / 2
    return np.array([
        s.g1, s.g2, 2.0 * m.moments_sigma**2 / np.sqrt(1.0 - s.e**2),
        m.moments_centroid.x - middle[0], m.moments_centroid.y - middle[1],
    ])


def _has_neighbor(stamp, noise):
    """Whether another object peaks between 5 and 18 pixels from the star."""
    smooth = gaussian_filter(stamp, 1.5)
    peak = (smooth == maximum_filter(smooth, 5)) & (_R > 5.0) & (_R < 18.0)
    peak &= smooth > 5.0 * noise / (3.0 * np.pi**0.5)
    return bool((peak & (smooth > 0.003 * smooth[HALF, HALF])).any())


def _stored_psf(hdul):
    """Subaru's own PSFEx model of a chip: a function of the pixel position that gives
    its moments, in the chip's pixels."""
    head = hdul[0].header
    first = int(head["AR_HDU"]) - 1
    index = hdul[first].data
    meta, model = (
        hdul[first + int(r["cat.archive"])].data[int(r["row0"])]
        for part in (0, 1)
        for r in index[(index["id"] == int(head["PSF_ID"])) & (index["cat.persistable"] == part)][:1]
    )
    nx, ny, n = (int(v) for v in model["_size"][:3])
    basis = np.asarray(model["_comp"], np.float64)[: n * ny * nx].reshape(n, ny, nx)
    step, degree = float(meta["_pixstep"]), int(model["degree"])
    zero, scale = (np.array(model[k], np.float64) for k in ("_context_first", "_context_second"))

    def moments(xy):
        u, v = (xy - zero) / scale
        g1, g2, area, *_ = _moments(np.tensordot(held_monomials(u, v, degree, basis), basis, (0, 0)))
        return g1, g2, area * step**2

    return moments


def _pixels_of(wcs, ra, dec, shape):
    """Where stars lie on a chip, and NaN for those off it. The distortion can only be
    inverted near the chip, so its linear part chooses the stars first."""
    x, y = wcs.wcs_world2pix(ra, dec, 0)
    near = (x > -400) & (x < shape[1] + 400) & (y > -400) & (y < shape[0] + 400)
    xy = np.full((len(ra), 2), np.nan)
    if near.any():
        try:
            sol = np.column_stack(wcs.all_world2pix(ra[near], dec[near], 0))
        except NoConvergence as exc:
            sol = np.atleast_2d(np.array(exc.best_solution, dtype=np.float64, copy=True))
            for bad in (exc.divergent, exc.slow_conv):
                if bad is not None and len(bad):
                    sol[bad] = np.nan
        xy[near] = sol
    return xy


def _axes_on_sky(wcs, xy):
    """d(sky)/d(pixel) at each position, in arcsec to the east and the north: (n, 2, 2)."""
    ra, dec = (
        np.reshape(c, (3, -1))
        for c in wcs.all_pix2world(np.concatenate([xy, xy + [1, 0], xy + [0, 1]]), 0).T
    )
    east = ((ra[1:] - ra[0] + 180.0) % 360.0 - 180.0) * np.cos(np.radians(dec[0]))
    return 3600.0 * np.stack([east, dec[1:] - dec[0]]).transpose(2, 0, 1)


def _peaks(image, good, noise):
    """Pixels ``(x, y)`` where the smoothed image peaks as a star above ``MIN_SNR`` does."""
    smooth = gaussian_filter(np.where(good, image, 0.0), 1.5)
    # A star of S/N 20 within 10 pixels peaks at 4 to 12 times the noise, by its seeing.
    y, x = np.nonzero((smooth == maximum_filter(smooth, 7)) & good & (smooth > 0.2 * MIN_SNR * noise))
    return np.column_stack([x, y]).astype(float)


def _cut(image, variance, good, place):
    """The box around ``place`` if a star there can be used: its stamp without the sky
    around it, good pixels, noise, S/N, moments, and the pixel in the middle."""
    column, row = np.floor(place + 0.5).astype(int)
    if min(column, row) < HALF or column + HALF >= image.shape[1] or row + HALF >= image.shape[0]:
        return None
    box = np.s_[row - HALF : row + HALF + 1, column - HALF : column + HALF + 1]
    ok, var = good[box], variance[box]
    ring = ok & (_R > 19.0) & (_R < 25.5)
    if not ok[_R <= 8.0].all() or ring.sum() <= 100:
        return None
    stamp = np.where(ok, image[box] - np.median(image[box][ring]), 0.0)
    sky = np.median(var[ok])
    disk = _R <= 10.0
    snr = stamp[disk].sum() / var[disk & ok].sum() ** 0.5
    if not snr > MIN_SNR or _has_neighbor(stamp, sky**0.5):
        return None
    star = _moments(stamp)
    if not (np.abs(star[3:]) < MAX_SHIFT).all():
        return None
    return stamp, ok, var, sky, snr, star, np.array([column, row])


def _is_like(star, psf, snr):
    """Whether moments ``(g1, g2, area)`` are the PSF's, within the noise of a star."""
    sigma = 0.985 / snr
    return (
        abs(np.log(star[2] / psf[2])) < max(OWN_LN_AREA, 3.0 * 2**0.5 * sigma)
        and np.hypot(star[0] - psf[0], star[1] - psf[1]) < max(OWN_SHAPE, 4.0 * sigma)
    )


def cut_stars(path, gaia):
    """The usable stars of one chip: one dict of arrays with a row per star, or ``None``.
    ``single`` marks those of ``gaia``; the others have no ``mag`` and ``bp_rp``."""
    with fits.open(path) as hdul:
        image = hdul[IMAGE].data.astype(np.float64)
        variance = hdul[VARIANCE].data.astype(np.float64)
        head = hdul[MASK].header
        planes = sum(1 << head[f"MP_{p}"] for p in BAD_PLANES if f"MP_{p}" in head)
        good = (hdul[MASK].data.astype(np.int64) & planes) == 0
        wcs = WCS(hdul[IMAGE].header)
        stored = _stored_psf(hdul)
    good &= np.isfinite(image) & (variance > 0)

    expected = _pixels_of(wcs, gaia["ra"], gaia["dec"], image.shape)
    places = [(i, expected[i]) for i in np.flatnonzero(np.isfinite(expected).all(1))]
    places += [(-1, xy) for xy in _peaks(image, good, np.sqrt(np.median(variance[good])))]
    rows, found = [], np.empty((0, 2))
    for i, place in places:
        if i < 0 and (np.hypot(*(found - place).T) < 4.0).any():
            continue
        cut = _cut(image, variance, good, place)
        if i < 0 and cut and np.hypot(*cut[5][3:]) > MAX_OFF_CENTER:
            cut = _cut(image, variance, good, cut[6] + cut[5][3:])
        if not cut:
            continue
        stamp, ok, var, sky, snr, star, middle = cut
        xy = middle + star[3:]
        psf = stored(xy)
        if i < 0 and not _is_like(star, psf, snr):
            continue
        found = np.vstack([found, xy])
        rows.append({
            "gaia": i, "vignet": stamp.astype(np.float32), "good": ok, "pos": xy,
            "offset": star[3:], "expected": place if i >= 0 else xy, "sky_std": sky**0.5,
            "snr": snr, "moments": star[:3], "subaru_psf": psf,
            # The variance above the sky's is the star's light over the gain.
            "light": np.array([
                (stamp[c] ** 2).sum(), (stamp[c] * (var[c] - sky)).sum()
            ]) if (c := (_R <= 6.0) & ok & (stamp > 20.0 * sky**0.5)).any() else np.zeros(2),
        })
    if not rows:
        return None
    chip = {k: np.array([r[k] for r in rows]) for k in rows[0]}
    light, variance_of_light = chip.pop("light").sum(0)
    chip["gain"] = np.full(len(rows), light / variance_of_light if variance_of_light > 0 else np.nan)
    chip["ccd"] = np.full(len(rows), int(re.search(r"-(\d+)\.fits$", str(path))[1]))
    chip["axes_on_sky"] = _axes_on_sky(wcs, chip["pos"])
    which = chip.pop("gaia")
    chip["single"] = which >= 0
    unknown = dict(zip(("ra", "dec"), wcs.all_pix2world(chip["pos"], 0).T))
    for k, v in gaia.items():
        chip[k] = np.where(chip["single"], v[which], unknown.get(k, np.nan))
    return chip


def visit_stars(visit, chips_dir, gaia, threads):
    """The stars of a visit's chips in ``chips_dir``, and the first chip's header."""
    paths = [
        p for p in sorted(Path(chips_dir).glob(f"CORR-{visit:07d}-*.fits"))
        if int(p.stem.split("-")[2]) < 104  # the guide and focus chips follow
    ]
    if not paths:
        raise FileNotFoundError(f"no CORR-{visit:07d}-*.fits in {chips_dir}")
    middles = []
    for p in paths:
        with fits.open(p) as hdul:
            shape = hdul[IMAGE].shape
            middles.append(WCS(hdul[IMAGE].header).all_pix2world(shape[1] / 2, shape[0] / 2, 0))
    header = fits.getheader(paths[0])
    year = Time(float(header["MJD"]), format="mjd").jyear
    stars = single_stars(gaia, *np.array(middles, dtype=float).T, year)
    with ProcessPoolExecutor(threads) as pool:
        chips = [c for c in pool.map(partial(cut_stars, gaia=stars), paths) if c]
    out = {k: np.concatenate([c[k] for c in chips]) for k in chips[0]}
    out["gain"] = np.where(np.isfinite(out["gain"]), out["gain"], np.nanmedian(out["gain"]))
    return out, {k: str(v) for k, v in header.items() if k not in ("", "COMMENT", "HISTORY")}, len(paths)


def fit(visit, band, stars):
    """tael's model of all chips, without its color term: the PSF's dependence on color
    is applied to the coadd's PSF. Its term in flux takes each star's electrons."""
    from tael import hsc_nonaffine_config, jax_nonaffine_star_fields
    from tael.data import build_camera_exposure

    n, ccd, snr = len(stars["ccd"]), stars["ccd"], stars["snr"]
    light = (stars["vignet"] * (stars["good"] & (_R <= 10.0))).sum((1, 2)) * stars["gain"]
    mag = 18.0 - 2.5 * np.log10(np.maximum(light, 1.0) / ELECTRONS_AT_18)
    of_gaia = stars.get("single", np.ones(n, bool))  # a file without it holds Gaia's alone
    order = np.lexsort((-snr, ccd))
    rank = np.empty(n, int)
    rank[order] = np.arange(n) - np.searchsorted(ccd[order], ccd[order])
    used = (of_gaia | (snr > OWN_MIN_SNR)) & (rank < MAX_PER_CHIP)
    stars = {**stars, "mag": mag, "single": of_gaia & (mag < MAG_SINGLE)}
    stars = {k: v[used] for k, v in stars.items()}
    exposure = build_camera_exposure(
        visit, ccd=stars["ccd"], vignets_local=stars["vignet"], masks_local=stars["good"],
        pos_ccd=stars["pos"], offsets_local=stars["offset"], sky_std=stars["sky_std"],
        gain=stars["gain"], snr=stars["snr"], mag=stars["mag"], ra=stars["ra"], dec=stars["dec"],
        single=stars["single"],
    )
    config = replace(
        hsc_nonaffine_config(band, chromatic_mode="none"),
        mag_min=MAG_MIN, mag_max=MAG_MAX, added_snr_min=MIN_SNR,
    )
    return jax_nonaffine_star_fields(exposure, config)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--band", choices=("g", "z"))
    parser.add_argument("--visit", type=int)
    parser.add_argument("--chips-dir", type=Path)
    parser.add_argument("--gaia", help="Gaia DR4 over the survey (.h5)")
    parser.add_argument("--out-stars", type=Path)
    parser.add_argument("--stars", type=Path,
                        help="fit the stars of an earlier --out-stars again, instead of the chips")
    parser.add_argument("--out-psf", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=1)
    a = parser.parse_args(argv)
    os.environ["SP_THREADS"] = str(a.threads)  # the cores tael gives to JAX

    if a.stars:
        with np.load(a.stars) as f:
            visit, band = int(f["visit"]), str(f["band"])
            stars = {k: f[k] for k in f.files if k not in ("visit", "band", "header")}
    else:
        if None in (a.band, a.visit, a.chips_dir, a.gaia, a.out_stars):
            parser.error("give --band, --visit, --chips-dir, --gaia and --out-stars, or --stars")
        visit, band = a.visit, a.band
        stars, header, n_chips = visit_stars(visit, a.chips_dir, a.gaia, a.threads)
        partial_file = a.out_stars.with_name(f".{a.out_stars.name}.part.npz")
        np.savez_compressed(
            partial_file, visit=visit, band=band, header=json.dumps(header), **stars
        )
        os.replace(partial_file, a.out_stars)
        print(f"{visit}: {stars['single'].sum()} stars of Gaia and {(~stars['single']).sum()} "
              f"others on {n_chips} chips", flush=True)

    from tael.visit_file import write_visit_psf

    write_visit_psf(a.out_psf, visit, band, fit(visit, band, stars),
                    stars="Gaia DR4 and the visit's own", n_stars=len(stars["ccd"]))


if __name__ == "__main__":
    main()
