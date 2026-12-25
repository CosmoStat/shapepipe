"""APERTURE PHOTOMETRY OF A SHAPE CATALOGUE.

Measures every row of a finished catalogue with per-image detection on each
metacalibrated image's own terms: u, g, i and z on the tile's coadds, r from
the shape fit.

The r coadd holds the photons the shapes are made of. An aperture sheared the
opposite way would shear its noise as well, which the real sky does not do, and
the shapes carry the same noise: bins cut on such an r get a false response as
large as the one of bins made once on the tile. Metacalibration cancels this in
its own images with added noise, so r is the light that the Gaussian fitted to
each of them has in the aperture, and so is z for the rows whose shape was
fitted in r and z together. Noise in the other bands is independent of the
shapes.
"""

from concurrent.futures import ThreadPoolExecutor
import logging
from pathlib import Path

import h5py
import numpy as np

from scipy.spatial import cKDTree

from shapepipe.modules.frostz_package.frostz import load_bundle
from shapepipe.modules.ngmix_package.batches import (
    HSC_BANDS,
    TYPES,
    shear_matrices,
)
from shapepipe.modules.tractor_package import tile
from shapepipe.modules.tractor_package.calibration import counts_to_ujy_factor
from shapepipe.modules.tractor_package.constants import (
    AB_UJY_ZP,
    BANDS,
    PIX_SCALE,
)

from . import apertures

LOGGER = logging.getLogger(__name__)

# Width [arcsec] of the aperture.
SIGMA = 0.65

# A band is measured where at most this share of a point source's light falls
# on missing pixels. The flux is scaled up as a point source's; for an extended
# galaxy with its core missing that is too much, by up to 0.1 mag at this share.
MAX_MISSING = 0.15

# A coadd's zero is read on a grid of places this far apart [pixels], where no
# row of the catalogue lies within EMPTY [arcsec].
GRID = 100
EMPTY = 6.0


def fitted_flux(cat, name, band="r"):
    """Flux and variance [counts] of each fitted Gaussian in the aperture, in r
    or in a Subaru band of a joint fit; NaN for a source without a fit.

    The error is that of the fit's matched filter in that band, or the fit's own
    of the flux where the matched filter has no positive S/N.
    """
    if band == "r":
        flux = cat[f"NGMIX_FLUX_{name}"]
        snr = cat.get(f"NGMIX_SNR_R_{name}", cat[f"NGMIX_SNR_{name}"])
    else:
        flux, snr = (cat[f"NGMIX_{k}_{band.upper()}_{name}"] for k in ("FLUX", "SNR"))
    size = np.maximum(cat[f"NGMIX_T_{name}"], 0)
    g_sq = cat[f"NGMIX_G1_{name}"] ** 2 + cat[f"NGMIX_G2_{name}"] ** 2
    round_part = (1 - g_sq) / (1 + g_sq)
    with np.errstate(invalid="ignore", divide="ignore"):
        # the determinant of the aperture's covariance plus the Gaussian's
        det = SIGMA**4 + SIGMA**2 * size + (size / 2 * round_part) ** 2
        scale = SIGMA**2 / np.sqrt(det)
        flux = flux * scale
        err = np.abs(flux) / snr
        if band != "r":
            fallback = cat[f"NGMIX_FLUX_ERR_{band.upper()}_{name}"] * scale
            err = np.where((snr > 0) & np.isfinite(err) & (err > 0), err, fallback)
    fitted = (cat[f"NGMIX_FLAGS_{name}"] == 0) & np.isfinite(err) & (err > 0)
    return np.where(fitted, flux, np.nan), np.where(fitted, err**2, np.nan)


def is_star(cat):
    """Which rows are stars: sources the shape fit gives no size.

    The fit has the PSF of every exposure, so this holds under any seeing,
    where the size on the coadd changes from one part of a tile to the next.
    """
    return (
        (cat["NGMIX_SLOT"] == 0)
        & (cat["FLAGS"] == 0)
        & (cat["MAG_AUTO"] > 18)  # not saturated
        & (cat["NGMIX_FLAGS_NOSHEAR"] == 0)
        & (cat["NGMIX_SNR_NOSHEAR"] > 60)
        & (np.abs(cat["NGMIX_T_NOSHEAR"]) < 0.015)
    )


def sky_level(image, ivar, x, y, psf_k):
    """Median flux of the aperture at empty places of a coadd.

    ``image`` has lost the clipped median of cells of 200 pixels, which counts
    the light of faint galaxies as sky; the exposures behind the shapes have
    lost SExtractor's mode, which does not. This is the difference, and it is
    the same for the aperture of every shear.

    Parameters
    ----------
    image, ivar, psf_k
        As for :func:`.apertures.aperture_fluxes`.
    x, y : numpy.ndarray
        Pixel positions of the catalogue's rows.
    """
    px, py = (
        g.ravel() for g in np.meshgrid(
            *(np.arange(GRID / 2, side, GRID) for side in image.shape[::-1])
        )
    )
    distance, _ = cKDTree(np.column_stack([x, y])).query(np.column_stack([px, py]))
    empty = distance * PIX_SCALE > EMPTY
    px, py = px[empty], py[empty]
    flux, _, missing = apertures.aperture_fluxes(
        image, ivar, px, py,
        tile.cell_index(px, py, image.shape), psf_k,
        apertures.weight_transforms(psf_k, (SIGMA / PIX_SCALE) ** 2 * np.eye(2)),
    )
    good = missing < 0.01
    return float(np.median(flux[good])) if np.any(good) else float("nan")


class AperturePhotometry:
    """Photometry and photo-z of one tile's rows on their five images.

    Parameters
    ----------
    cat_path : path-like
        ``final_cat`` made with per-image detection.
    tile_id : str
        The tile, for the names of its coadds.
    band_dirs : iterable of path-like
        Directories that hold the coadds and their weights.
    dust_map_path, bundle_path : path-like
        HEALPix map of ``E(B-V)``, and the frostz weights.
    output_path : path-like
        The table to write, row for row with ``cat_path``.
    bands : iterable of str
        Bands to measure; the table holds NaN for the others.
    n_workers : int
        Threads for coadd-band measurement and the photo-z.
    """

    def __init__(
        self, cat_path, tile_id, band_dirs, dust_map_path, bundle_path,
        output_path, bands=BANDS, n_workers=1, gaia_cat=None, w_log=None,
    ):
        self.cat_path = cat_path
        self.tile_id = tile_id
        self.band_dirs = band_dirs
        self.dust_map_path = dust_map_path
        self.bundle_path = bundle_path
        self.output_path = Path(output_path)
        self.bands = tuple(bands)
        self.n_workers = n_workers
        self.gaia_cat = None if not gaia_cat else str(gaia_cat)
        self.w_log = LOGGER if w_log is None else w_log
        self.sky = {}  # what each coadd's zero was moved by [counts]
        self._star_grid = None

    def process(self):
        """Measure, write the table, and return it as a dict of columns."""
        with h5py.File(self.cat_path) as f:
            keys = ("T", "G1", "G2", "FLUX", "SNR", "FLAGS", "DETECTED", "RA", "DEC")
            names = [f"NGMIX_{k}_{t.upper()}" for k in keys for t in TYPES]
            names += [
                "OBJECT_ID", "NGMIX_SLOT", "XWIN_WORLD", "YWIN_WORLD",
                "MAG_AUTO", "FLAGS",
            ]
            if "FLUX_RADIUS" in f:
                names.append("FLUX_RADIUS")
            hsc = [b for b in HSC_BANDS if f"NGMIX_HSC_{b.upper()}_NOSHEAR" in f]
            names += [
                f"NGMIX_{k}_{t.upper()}" for t in TYPES
                for k in (["SNR_R"] if hsc else []) + [
                    f"{k}_{b.upper()}"
                    for b in hsc for k in ("HSC", "SNR", "FLUX", "FLUX_ERR")
                ]
            ]
            cat = {name: f[name][()] for name in names}
        ebv = tile.lookup_ebv(
            cat["XWIN_WORLD"], cat["YWIN_WORLD"], self.dust_map_path
        )
        extinction = tile.extinction_per_band(ebv)
        n = len(ebv)
        flux = np.full((len(TYPES), n, len(BANDS)), np.nan)
        err = flux.copy()

        self._init_star_grid(cat)
        r_light = (
            tile.smooth_light(*self.load_coadd("r")[:2])
            if "r" in self.bands else None
        )

        def _one_band(band):
            k = BANDS.index(band)
            scale = counts_to_ujy_factor(band, extinction[band])
            measured = (
                [fitted_flux(cat, name.upper()) for name in TYPES]
                if band == "r" else list(self.measure_band(band, cat, r_light))
            )
            if band in hsc:
                measured = [
                    np.where(
                        cat[f"NGMIX_HSC_{band.upper()}_{name.upper()}"] == 1,
                        fitted_flux(cat, name.upper(), band), coadd,
                    )
                    for name, coadd in zip(TYPES, measured)
                ]
            return k, scale, measured

        band_workers = min(max(int(self.n_workers), 1), len(self.bands))
        if band_workers > 1:
            with ThreadPoolExecutor(max_workers=band_workers) as pool:
                band_results = list(pool.map(_one_band, self.bands))
        else:
            band_results = [_one_band(band) for band in self.bands]

        for k, scale, measured in band_results:
            for t, (f, v) in enumerate(measured):
                flux[t, :, k], err[t, :, k] = f * scale, np.sqrt(v) * scale

        bundle = load_bundle(self.bundle_path)
        out = {key: cat[key] for key in ("OBJECT_ID", "NGMIX_SLOT")}
        r = BANDS.index("r")
        for t, name in enumerate(TYPES):
            name = name.upper()
            mag = AB_UJY_ZP - 2.5 * np.log10(np.maximum(flux[t, :, r], 1e-9))
            fit = bundle.fit(
                flux[t], err[t], np.isfinite(flux[t]), mag,
                n_workers=self.n_workers, backend="cpu",
            )
            out[f"Z_PHOT_{name}"] = fit["Z_PHOT"]
            for k, band in enumerate(BANDS):
                out[f"FLUX_AP_{band}_{name}"] = flux[t, :, k].astype("f4")
                out[f"FLUXERR_AP_{band}_{name}"] = err[t, :, k].astype("f4")
        self.write(out)
        return out

    def _init_star_grid(self, cat):
        """Prepare object-free masks and Gaia bright stars once on the tile WCS."""
        self._star_grid = None
        if not self.gaia_cat or not self.bands:
            return
        ref_band = "r" if "r" in self.bands else self.bands[0]
        img0, _, header, _ = tile.load_band_image(
            self.tile_id, ref_band, self.band_dirs
        )
        shape = img0.shape
        del img0
        s0 = cat["NGMIX_SLOT"] == 0
        ra, dec = cat["XWIN_WORLD"][s0], cat["YWIN_WORLD"][s0]
        if not len(ra):
            return
        x, y = tile.pixel_xy(header, ra, dec)
        fr = (
            cat["FLUX_RADIUS"][s0]
            if "FLUX_RADIUS" in cat
            else np.full(len(ra), 2.5, dtype=np.float64)
        )
        from shapepipe.modules.detection_package.native_detection import (
            load_gaia_stars,
        )

        sra, sdec, sg = load_gaia_stars(self.gaia_cat, ra, dec)
        keep_s = np.isfinite(sg) & (sg <= tile.STAR_SKY_GMAX)
        sx, sy = tile.pixel_xy(header, sra[keep_s], sdec[keep_s])
        self._star_grid = {
            "clear": tile.clear_of_objects(shape, x, y, cat["MAG_AUTO"][s0], fr),
            "clear_gal": tile.clear_of_galaxies(
                shape, x, y, cat["MAG_AUTO"][s0], fr, sx, sy
            ),
            "sx": sx,
            "sy": sy,
            "sg": sg[keep_s],
        }

    def load_coadd(self, band):
        """Return a coadd without its sky, its inverse variance and header."""
        image, ivar, header, good = tile.load_band_image(
            self.tile_id, band, self.band_dirs
        )
        grid = self._star_grid
        image, ivar, _ = tile.calibrate_band(
            image, ivar, good, inplace=True, clear=grid["clear"] if grid else None
        )
        if grid:
            image = tile.subtract_star_radial_sky(
                image, good, grid["clear_gal"], grid["sx"], grid["sy"], grid["sg"],
                inplace=True,
            )
        return image, ivar, header

    def measure_band(self, band, cat, r_light=None):
        """Yield each image's fluxes and variances [counts] on one coadd.

        Light that r lacks (``r_light``, from :func:`.tile.smooth_light`) is
        left out. A band without clean stars for its PSF or empty sky for its
        zero yields NaN so the photo-z use the remaining bands.
        """
        image, ivar, header = self.load_coadd(band)
        if r_light is not None and band in tile.LONE_BANDS:
            tile.mask_lone_light(
                ivar, tile.smooth_light(image, ivar), r_light, img=image
            )
        stars = is_star(cat)
        try:
            psf, x, y, _ = tile.nearest_star_psfs(image, ivar, *tile.pixel_xy(
                header, cat["XWIN_WORLD"][stars], cat["YWIN_WORLD"][stars]
            ))
        except tile.NoCleanStars:
            reason = "no clean PSF stars"
        else:
            wings = tile.psf_wing_correction(image, ivar, x, y)
            psf_k = apertures.psf_transforms(psf)
            found = cat["NGMIX_DETECTED_NOSHEAR"] == 1
            sky = sky_level(image, ivar, *tile.pixel_xy(
                header, cat["NGMIX_RA_NOSHEAR"][found], cat["NGMIX_DEC_NOSHEAR"][found]
            ), psf_k)
            reason = None if np.isfinite(sky) else "no clear sky"
        if reason is not None:
            self.w_log.warning(
                "aperture_photometry: tile %s band %s has %s; leaving it empty",
                self.tile_id, band, reason,
            )
            self.sky[band] = float("nan")
            for _ in TYPES:
                yield np.full(len(stars), np.nan), np.full(len(stars), np.nan)
            return
        self.sky[band] = sky * wings
        image -= sky / (2 * np.pi * (SIGMA / PIX_SCALE) ** 2)

        # GalSim's u grows to the west as x does, v to the north as y does.
        for name, shear in zip(TYPES, shear_matrices()):
            name = name.upper()
            flux, var = np.full((2, len(stars)), np.nan)
            rows = np.flatnonzero(cat[f"NGMIX_DETECTED_{name}"] == 1)
            x, y = tile.pixel_xy(
                header,
                cat[f"NGMIX_RA_{name}"][rows],
                cat[f"NGMIX_DEC_{name}"][rows],
            )
            cell = tile.cell_index(x, y, image.shape)
            weight_k = apertures.weight_transforms(
                psf_k,
                (SIGMA / PIX_SCALE) ** 2 * np.linalg.inv(shear.T @ shear),
            )
            f, v, missing = apertures.aperture_fluxes(
                image, ivar, x, y, cell, psf_k, weight_k
            )
            seen = np.where(missing <= MAX_MISSING, 1 - missing, np.nan)
            flux[rows], var[rows] = f / seen, v / seen**2
            yield flux * wings, var * wings**2

    def write(self, columns):
        """Write the table."""
        import pyarrow as pa
        import pyarrow.parquet as pq

        self.output_path.parent.mkdir(parents=True, exist_ok=True)
        pq.write_table(pa.table(columns), self.output_path)
