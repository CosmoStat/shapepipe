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
from pathlib import Path

import h5py
import numpy as np

from scipy.spatial import cKDTree

from shapepipe.modules.frostz_package.frostz import load_bundle
from shapepipe.modules.ngmix_package.batches import TYPES, shear_matrices
from shapepipe.modules.tractor_package import tile
from shapepipe.modules.tractor_package.calibration import counts_to_ujy_factor
from shapepipe.modules.tractor_package.constants import (
    AB_UJY_ZP,
    BANDS,
    PIX_SCALE,
)

from . import apertures

# Width [arcsec] of the aperture.
SIGMA = 0.65

# A band is measured where at most this share of a point source's light falls
# on missing pixels. The flux is scaled up as a point source's; for an extended
# galaxy with its core missing that is too much, by up to 0.1 mag at this share.
MAX_MISSING = 0.15

# A coadd's PSF changes where one of its exposures ends. Each of 10 x 10 cells
# has the PSF of the PSF_STARS stars nearest to its middle whose light in the
# band is above PSF_SNR, or of the tile's brightest where fewer are.
PSF_CELLS = 10
PSF_STARS = 20
PSF_SNR = 30

# A coadd's zero is read on a grid of places this far apart [pixels], where no
# row of the catalogue lies within EMPTY [arcsec].
GRID = 100
EMPTY = 6.0


def fitted_flux(cat, name, band="r"):
    """Flux and variance [counts] of each fitted Gaussian in the aperture, in r
    or in the z of a joint fit; NaN for a source without a fit.

    The error is that of the fit's matched filter in that band.
    """
    flux, snr = cat[f"NGMIX_FLUX_{name}"], cat[f"NGMIX_SNR_{name}"]
    snr_r = cat.get(f"NGMIX_SNR_R_{name}", snr)
    if band == "z":
        flux, snr = cat[f"NGMIX_FLUX_Z_{name}"], np.sqrt(snr**2 - snr_r**2)
    else:
        snr = snr_r
    size = np.maximum(cat[f"NGMIX_T_{name}"], 0)
    g_sq = cat[f"NGMIX_G1_{name}"] ** 2 + cat[f"NGMIX_G2_{name}"] ** 2
    round_part = (1 - g_sq) / (1 + g_sq)
    with np.errstate(invalid="ignore", divide="ignore"):
        # the determinant of the aperture's covariance plus the Gaussian's
        det = SIGMA**4 + SIGMA**2 * size + (size / 2 * round_part) ** 2
        flux = flux * SIGMA**2 / np.sqrt(det)
        err = np.abs(flux) / snr
    fitted = (cat[f"NGMIX_FLAGS_{name}"] == 0) & (err > 0)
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


def nearest_star_psfs(image, ivar, x, y):
    """PSF of each cell of a coadd, and the positions of the stars used.

    ``image, ivar`` are as for :func:`.apertures.aperture_fluxes`; ``x, y``
    are the pixel positions of the tile's stars.
    """
    stamps, x, y, snr = tile.star_stamps(image, ivar, x, y)
    bright = snr >= min(PSF_SNR, *np.sort(snr)[-PSF_STARS:])
    stamps, x, y = stamps[bright], x[bright], y[bright]
    row, col = np.indices((PSF_CELLS, PSF_CELLS)).reshape(2, -1) + 0.5
    middles = np.column_stack([col, row]) * image.shape[::-1] / PSF_CELLS
    _, near = cKDTree(np.column_stack([x, y])).query(
        middles, np.arange(1, min(PSF_STARS, len(x)) + 1)
    )
    psf = [
        tile.stack_stars(own[tile.typical_stars(own)])
        for own in (stamps[stars] for stars in near)
    ]
    return np.array(psf), x, y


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
        tile.cell_index(px, py, image.shape, ncell=PSF_CELLS), psf_k,
        apertures.weight_transforms(psf_k, (SIGMA / PIX_SCALE) ** 2 * np.eye(2)),
    )
    return np.median(flux[missing < 0.01])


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
        output_path, bands=BANDS, n_workers=1,
    ):
        self.cat_path = cat_path
        self.tile_id = tile_id
        self.band_dirs = band_dirs
        self.dust_map_path = dust_map_path
        self.bundle_path = bundle_path
        self.output_path = Path(output_path)
        self.bands = tuple(bands)
        self.n_workers = n_workers
        self.sky = {}  # what each coadd's zero was moved by [counts]

    def process(self):
        """Measure, write the table, and return it as a dict of columns."""
        with h5py.File(self.cat_path) as f:
            keys = ("T", "G1", "G2", "FLUX", "SNR", "FLAGS", "DETECTED", "RA", "DEC")
            names = [f"NGMIX_{k}_{t.upper()}" for k in keys for t in TYPES]
            names += [
                "OBJECT_ID", "NGMIX_SLOT", "XWIN_WORLD", "YWIN_WORLD",
                "MAG_AUTO", "FLAGS",
            ]
            if "NGMIX_HSC_Z_NOSHEAR" in f:
                names += [
                    f"NGMIX_{k}_{t.upper()}"
                    for k in ("HSC_Z", "SNR_R", "FLUX_Z") for t in TYPES
                ]
            cat = {name: f[name][()] for name in names}
        ebv = tile.lookup_ebv(
            cat["XWIN_WORLD"], cat["YWIN_WORLD"], self.dust_map_path
        )
        extinction = tile.extinction_per_band(ebv)
        n = len(ebv)
        flux = np.full((len(TYPES), n, len(BANDS)), np.nan)
        err = flux.copy()

        def _one_band(band):
            k = BANDS.index(band)
            scale = counts_to_ujy_factor(band, extinction[band])
            measured = (
                [fitted_flux(cat, name.upper()) for name in TYPES]
                if band == "r" else list(self.measure_band(band, cat))
            )
            if band == "z" and "NGMIX_HSC_Z_NOSHEAR" in cat:
                measured = [
                    np.where(
                        cat[f"NGMIX_HSC_Z_{name.upper()}"] == 1,
                        fitted_flux(cat, name.upper(), "z"), coadd,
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

    def measure_band(self, band, cat):
        """Yield each image's fluxes and variances [counts] on one coadd."""
        image, ivar, header, good = tile.load_band_image(
            self.tile_id, band, self.band_dirs
        )
        image, ivar, _ = tile.calibrate_band(image, ivar, good, inplace=True)
        del good
        stars = is_star(cat)
        psf, x, y = nearest_star_psfs(image, ivar, *tile.pixel_xy(
            header, cat["XWIN_WORLD"][stars], cat["YWIN_WORLD"][stars]
        ))
        wings = tile.psf_wing_correction(image, ivar, x, y)
        psf_k = apertures.psf_transforms(psf)
        found = cat["NGMIX_DETECTED_NOSHEAR"] == 1
        sky = sky_level(image, ivar, *tile.pixel_xy(
            header, cat["NGMIX_RA_NOSHEAR"][found], cat["NGMIX_DEC_NOSHEAR"][found]
        ), psf_k)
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
            cell = tile.cell_index(x, y, image.shape, ncell=PSF_CELLS)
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
