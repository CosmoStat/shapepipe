"""EXPOSURES.

Stamps of any size at any sky position, cut straight from a tile's exposures,
and the regular grid of sky patches that per-image detection searches.

:class:`Exposures` builds :class:`.ngmix.Postage_stamp` instances directly from
a tile's exposures for arbitrary sky positions. :class:`PatchGrid` divides a
tile into square cells on its tangent plane; each patch of sky is searched
beyond its cell, and a detection belongs to the patch whose cell holds it.

@sc [decision:preparation.stamp_positioning_and_padding]
"""

import functools
import math
import os
import pickle
import zlib

import galsim
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree

from shapepipe.modules.detection_package.detection import read_compact_sky
from shapepipe.modules.psfex_interp_package.psfex_interp import evaluate_galaxy_psf
from shapepipe.utilities import cfis

# Side of a patch's cell [arcsec]: 144 MegaCam pixels.
CELL = 26.928
# Side of the patch [pixels]: 10.4 arcsec of sky on every side of the cell.
PATCH_SIZE = 255
# Side of the sky a tile covers [arcsec]: 10,000 pixels of 0.1857 arcsec.
TILE_SIDE = 1857.0
# Rows and columns of the grid.
N_SIDE = int(np.ceil(TILE_SIDE / CELL))
N_PATCHES = N_SIDE**2

# How far a patch keeps detections beyond its cell [arcsec]. Two patches put a
# galaxy's centre at slightly different places: on a real tile 0.015 arcsec
# apart in the median on the unsheared image and 0.03 on the sheared ones, more
# than 0.2 for 0.5% and 4% of the galaxies. Each patch keeps one that near their border, so fewer
# than 1 galaxy in 10,000 is lost; :func:`doubles` then finds it twice.
CELL_MARGIN = 0.2
# Rows of one image closer than this [arcsec] are one galaxy. One patch finds
# two that close about once in 50,000 rows.
DOUBLE = 0.5

# The light of a star falls as this power of radius beyond the fitted PSF, which
# is zero from 20 pixels on.
WING_SLOPE = -3.9
# Side of the largest stamp that wing fills [pixels].
WING_SIZE = 101

# Side of the unit-variance noise field that every CCD takes its noise from.
NOISE_FIELD = 4801

# Correlation of the noise of a Subaru coadd with the pixel 1, 2, ... further
# along a row or a column, and at the four nearest diagonals (COADD_NOISE_DIAG).
# The median of 36 coadds in z and 80 in g, fitted at |k| >= 1.0 rad/pixel where
# the light of faint galaxies does not reach. On the scale of the PSF this noise
# has 0.90 (z) and 0.90 (g) times the power of white noise, +- 0.02 from coadd
# to coadd.
COADD_NOISE = {
    "z": (-0.0499, 0.0403, -0.0226, 0.0084, -0.0024, 0.0005),
    "g": (-0.0498, 0.0402, -0.0220, 0.0087, -0.0023, 0.0008),
}
COADD_NOISE_DIAG = {
    "z": 0.0042,
    "g": 0.0048,
}
# Reach of the filter that gives white noise this correlation [pixels].
COADD_NOISE_REACH = 8


def patch_range(chunk, n_chunks):
    """First and last patch, from 1, of the ``chunk``-th of ``n_chunks`` equal runs."""
    size = -(-N_PATCHES // n_chunks)
    return (chunk - 1) * size + 1, min(chunk * size, N_PATCHES)


class PatchGrid:
    """The patches of one tile.

    Patch ``k`` is centred on ``xy[k]`` [arcsec] of the tangent plane at the
    tile's centre (x toward West, y toward North, as GalSim's u and v), and
    owns the square cell of side ``CELL`` around it, and ``CELL_MARGIN`` beyond.
    Consecutive patches are
    neighbours in declination, so a range of them opens few CCDs.

    Parameters
    ----------
    tile : str
        Tile number, ``"-xxx-yyy"`` or ``"xxx.yyy"``.
    """

    def __init__(self, tile):
        nix, niy = tile.strip("-").replace(".", "-").split("-")
        ra, dec = cfis.get_tile_coord_from_nixy(nix, niy)
        self.wcs = WCS(naxis=2)
        self.wcs.wcs.ctype = "RA---TAN", "DEC--TAN"
        self.wcs.wcs.crval = ra.degree, dec.degree
        self.wcs.wcs.crpix = 1.0, 1.0
        self.wcs.wcs.cdelt = -1 / 3600.0, 1 / 3600.0
        side = (np.arange(N_SIDE) - (N_SIDE - 1) / 2) * CELL
        x, y = np.meshgrid(side, side, indexing="ij")
        self.xy = np.column_stack([x.ravel(), y.ravel()])

    def sky(self, xy):
        """``(ra, dec)`` [deg] of plane positions [arcsec]."""
        return self.wcs.all_pix2world(np.atleast_2d(xy), 0).T

    def plane(self, ra, dec):
        """Plane positions ``(n, 2)`` [arcsec] of sky positions [deg]."""
        return self.wcs.all_world2pix(np.column_stack([ra, dec]), 0)

    def owns(self, k, xy):
        """Whether each plane position lies in patch ``k``'s cell or its margin."""
        d = np.atleast_2d(xy) - self.xy[k]
        return np.all(np.abs(d) < CELL / 2 + CELL_MARGIN, axis=1)


def doubles(ra, dec):
    """The rows of one image that repeat an earlier one, as a boolean mask.

    A galaxy next to a border between cells is found from the patches on both
    sides, within ``DOUBLE`` of the same place.
    """
    a, d = np.radians(ra), np.radians(dec)
    xyz = np.column_stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    pairs = cKDTree(xyz).query_pairs(np.radians(DOUBLE / 3600), output_type="ndarray")
    out = np.zeros(len(xyz), dtype=bool)
    out[pairs.max(axis=1)] = True
    return out


def offset_sky(ra0, dec0, u, v):
    """``(ra, dec)`` [deg] at GalSim offsets ``(u, v)`` [arcsec] from a position."""
    ra = (ra0 - np.asarray(u) / 3600.0 / np.cos(np.radians(dec0))) % 360.0
    # the remainder of a tiny negative number rounds to 360
    return ra % 360.0, dec0 + np.asarray(v) / 3600.0


def sky_offset(ra0, dec0, ra, dec):
    """The ``(u, v)`` that :func:`offset_sky` takes from ``(ra0, dec0)`` to ``(ra, dec)``."""
    west = (ra0 - ra + 180.0) % 360.0 - 180.0
    return west * 3600.0 * np.cos(np.radians(dec0)), (dec - dec0) * 3600.0


def _image(path):
    """A CCD's pixels, mapped from the file unless FITS scales them or the file
    stores a compact exposure sky model.

    ``denywrite`` maps the file read-only: astropy's default is a private
    writable map, all of which counts as reserved memory where the kernel
    forbids overcommit.
    """
    with fits.open(path, mode="denywrite", memmap=True) as hdus:
        header = hdus[0].header
        if header.get("SKYCOMP"):
            return read_compact_sky(hdus)
        if {"BZERO", "BSCALE", "BLANK"} & set(header):
            return fits.getdata(path, memmap=False)
        return hdus[0].data


def cut(image, row, col, size, outside=0.0):
    """The ``size``-pixel square of ``image`` around pixel ``(row, col)``."""
    h = size // 2
    ny, nx = image.shape
    y0, y1 = max(row - h, 0), min(row + h + 1, ny)
    x0, x1 = max(col - h, 0), min(col + h + 1, nx)
    out = np.full((size, size), outside, dtype=float)
    if y1 > y0 and x1 > x0:
        out[y0 - row + h:y1 - row + h, x0 - col + h:x1 - col + h] = image[y0:y1, x0:x1]
    return out


def _dir_index(directories):
    """Map every filename in ``directories`` to its first matching path."""
    index = {}
    for directory in directories:
        try:
            with os.scandir(directory) as entries:
                for entry in entries:
                    index.setdefault(entry.name, entry.path)
        except OSError:
            continue
    return index


def _unit_vectors(ra, dec):
    """Unit Cartesian vectors ``(N, 3)`` of sky coordinates ``(ra, dec)`` [deg]."""
    a = np.radians(ra)
    d = np.radians(dec)
    cd = np.cos(d)
    return np.column_stack([cd * np.cos(a), cd * np.sin(a), np.sin(d)])


@functools.lru_cache(maxsize=None)
def _noise_start(name):
    """Deterministic ``(2, 2)`` starting offsets into the noise field for ``name``."""
    return np.random.default_rng(zlib.crc32(name.encode())).integers(
        0, NOISE_FIELD, (2, 2)
    )


@functools.lru_cache(maxsize=None)
def coadd_noise_filter(band, size):
    """``rfft2`` of the filter that turns white noise into a Subaru coadd's
    (:data:`COADD_NOISE`, :data:`COADD_NOISE_DIAG`), for a ``size`` x ``size`` stamp."""
    k = 2 * np.pi * np.fft.fftfreq(size)
    lag = np.arange(1, len(COADD_NOISE[band]) + 1)
    along = 2 * np.cos(k[:, None] * lag) @ COADD_NOISE[band]
    diag = (
        4 * COADD_NOISE_DIAG[band]
        * np.cos(k)[:, None] * np.cos(k)[None, : size // 2 + 1]
    )
    return np.sqrt(1 + along[:, None] + along[None, : size // 2 + 1] + diag)


def with_wing(psfs, offsets, size):
    """PSF stamps whose light goes on beyond the fitted PSF, as a star's does.

    Between 16 and 19 pixels from its centre each stamp goes over to a power
    law, :data:`WING_SLOPE`, that has the stamp's own light at 13 to 17 pixels.
    Without it a star's or galaxy's light beyond 20 pixels is left in the
    sheared images as a ring, in which the search finds objects.

    Parameters
    ----------
    psfs : numpy.ndarray
        ``(N, n, n)``, ``n`` odd and at least 41.
    offsets : numpy.ndarray, optional
        ``(N, 2)``, each PSF's centre from its stamp's [pixels]; ``None``: 0.
    size : int
        Side of the stamps they are for [pixels], odd.

    Returns
    -------
    numpy.ndarray
        Stamps of unit sum, :data:`WING_SIZE` or ``size`` wide, whichever is less.
    """
    n = max(min(size, WING_SIZE), psfs.shape[-1])
    pad = (n - psfs.shape[-1]) // 2
    psfs = np.pad(np.asarray(psfs, dtype=float), ((0, 0), (pad, pad), (pad, pad)))
    dx, dy = np.zeros((2, len(psfs))) if offsets is None else np.transpose(offsets)
    at = np.arange(n) - n // 2
    r = np.hypot(at - dx[:, None, None], at[:, None] - dy[:, None, None])
    wing = np.maximum(r, 5.0) ** WING_SLOPE
    ring = (r > 13) & (r < 17)
    wing *= ((psfs * ring).sum((1, 2)) / (wing * ring).sum((1, 2)))[:, None, None]
    out = psfs + np.clip((r - 16) / 3, 0, 1) * (wing - psfs)
    return out / out.sum((1, 2), keepdims=True)


class PsfexModels:
    """The PSF that each CCD's fitted model gives at a position.

    Parameters
    ----------
    directories : list of str
        Where the models are, as ``<pattern>-<exposure>-<ccd>.psf``.
    pattern : str
    options : dict
        ``star_thresh``, ``chi2_thresh`` and ``held_out`` of
        :func:`.psfex_interp.evaluate_galaxy_psf`.
    w_log : logging.Logger
    """

    # Rendered at the position's sub-pixel phase where one is asked for.
    phased = True

    def __init__(self, directories, pattern, options, w_log):
        self._index = _dir_index(directories)
        self._pattern = pattern
        self._options, self._w_log = options, w_log

    def _path(self, name):
        return self._index.get(f"{self._pattern}-{name}.psf")

    def __contains__(self, name):
        return self._path(name) is not None

    def stamps(self, name, xy, offsets, sed, size):
        """PSF stamps at 0-based ``(x, y)`` for images ``size`` pixels wide, or
        the reason there are none."""
        chrom = None if sed is None else (sed["b_ln"], sed["v_dcr_45"], sed["valid"])
        pos = xy + 1.0  # the models' polynomials take SExtractor's 1-based pixels
        psfs = evaluate_galaxy_psf(
            self._path(name), *name.rsplit("-", 1), pos, offsets=offsets,
            chrom_sed=chrom, reserve_verdict=True, w_log=self._w_log,
            **self._options,
        )
        return psfs if isinstance(psfs, str) else with_wing(psfs, offsets, size)


class GivenPsfs:
    """One PSF stamp per CCD, centred, from a simulation's dictionary.

    Parameters
    ----------
    path : str
        Pickled ``{"<exposure>-<ccd>": {"VIGNET": stamp, ...}}``, as
        :class:`.fake_psf.FakePsf` reads.
    """

    phased = False

    def __init__(self, path):
        with open(path, "rb") as f:
            self._psfs = pickle.load(f)

    def __contains__(self, name):
        return name in self._psfs

    def stamps(self, name, xy, offsets, sed, size):
        """The CCD's stamp, once per position."""
        return [self._psfs[name]["VIGNET"]] * len(xy)


class Exposures:
    """The exposures of one tile, as stamps at any sky position.

    Parameters
    ----------
    wcs_log : .ngmix.ExposureWCSLog
        Every exposure's CCD WCSs and headers.
    image_dirs : dict of str to list of str
        For ``image``, ``weight``, ``flag`` and, where they exist,
        ``background`` and ``background_rms``: the directories holding the
        ``<kind>-<exposure>-<ccd>.fits`` files.
    psfs : PsfexModels or GivenPsfs
        The PSF of each CCD.
    w_log : logging.Logger
    """

    def __init__(self, wcs_log, image_dirs, psfs, w_log):
        self._dirs = image_dirs
        self._dir_indices = {
            kind: _dir_index(directories)
            for kind, directories in image_dirs.items()
        }
        self._psfs = psfs
        self._w_log = w_log
        self._ccds = []
        self.n_ccd_no_psf = 0
        self.declined_psfs = {}
        for exp in wcs_log.names():
            for ccd, entry in enumerate(wcs_log[exp]):
                name = f"{exp}-{ccd}"
                if name not in psfs:
                    w_log.info(f"No PSF for exposure {exp} CCD {ccd}")
                    self.n_ccd_no_psf += 1
                    continue
                self._ccds.append((name, entry["WCS"], entry["header"]))
        corner = np.array(
            [w.pixel_shape for _, w, _ in self._ccds], dtype=float
        ).reshape(-1, 2)
        centre = np.array([
            w.all_pix2world([c / 2], 0)[0]
            for (_, w, _), c in zip(self._ccds, corner)
        ]).reshape(-1, 2)
        self._cvec = (
            _unit_vectors(centre[:, 0], centre[:, 1])
            if len(centre) else np.empty((0, 3), dtype=float)
        )
        self._radius = np.hypot(*corner.T) / 2 * 0.19 / 3600
        self._pixels = {}
        self._galsim_wcs = {}
        self._noise = np.random.default_rng(796).standard_normal(
            (2, NOISE_FIELD, NOISE_FIELD), dtype=np.float32
        )

    def _planes(self, name):
        """The CCD's images, opened on first use."""
        if name not in self._pixels:
            planes = {}
            for kind, index in self._dir_indices.items():
                path = index.get(f"{kind}-{name}.fits")
                if path is None:
                    raise FileNotFoundError(f"Could not find image {kind}-{name}.fits")
                planes[kind] = _image(path)
            self._pixels[name] = planes
        return self._pixels[name]

    def noise_at(self, name, row, col, size):
        """Two unit-variance noise stamps, fixed for each pixel of each image ``name``."""
        start = _noise_start(name)
        h = size // 2
        out = []
        for field, (r, c) in zip(self._noise, start):
            r0 = int((r + row - h) % NOISE_FIELD)
            c0 = int((c + col - h) % NOISE_FIELD)
            if r0 + size <= NOISE_FIELD and c0 + size <= NOISE_FIELD:
                out.append(field[r0:r0 + size, c0:c0 + size].astype(float))
            else:
                out.append(
                    field[np.ix_(
                        np.arange(r + row - h, r + row + h + 1) % NOISE_FIELD,
                        np.arange(c + col - h, c + col + h + 1) % NOISE_FIELD,
                    )].astype(float)
                )
        return out

    def coadd_noise_at(self, tile, band, row, col, size):
        """:meth:`noise_at` for a tile's Subaru coadd in ``band``, correlated
        between pixels as its noise is.

        Metacalibration shears an image's noise with it and adds a noise image to
        cancel that. The two cancel if they have the same power spectrum: white
        noise in place of a coadd's lowers the shear of faint galaxies.

        @sc [decision:shape_measurement.metacal_scheme]
        """
        wide = size + 2 * COADD_NOISE_REACH
        inside = slice(COADD_NOISE_REACH, -COADD_NOISE_REACH)
        return [
            np.fft.irfft2(
                np.fft.rfft2(white) * coadd_noise_filter(band, wide), s=(wide, wide)
            )[inside, inside]
            for white in self.noise_at(f"{tile}{band}", row, col, wide)
        ]

    def stamps(self, ra, dec, size, margin=0, sed=None):
        """Every position's epochs, as a :class:`.ngmix.Postage_stamp`.

        Parameters
        ----------
        ra, dec : numpy.ndarray
            Stamp centres [deg].
        size : int
            Stamp side [pixels], odd.
        margin : int, optional
            Take a CCD whose edge is within this many pixels of the centre.
            The PSF is that of the nearest pixel, centred on its stamp. With 0
            (default) the centre must lie on the CCD, and the PSF is rendered
            at the position's sub-pixel phase.
        sed : dict of numpy.ndarray, optional
            ``b_ln``, ``v_dcr_45`` and ``valid`` per position: the colour at
            which a colour-dependent PSF is evaluated.

        Returns
        -------
        list of Postage_stamp
            A CCD whose PSF gives metacalibration no width for its
            reconvolution at a position (:func:`.numba_metacal.psf_sigma`) is
            left out there and recorded in ``epoch_failures``.
        """
        from shapepipe.modules.ngmix_package.ngmix import (
            Postage_stamp,
            get_galsim_jacobian,
            parse_header,
            rescale_epoch_fluxes,
        )
        from shapepipe.modules.ngmix_package.numba_metacal import (
            BootPSFFailure,
            psf_sigma,
        )

        ra, dec = np.asarray(ra, dtype=float), np.asarray(dec, dtype=float)
        out = [Postage_stamp(bkg_sub="background" in self._dirs) for _ in ra]
        pvec = _unit_vectors(ra, dec) if len(ra) else np.empty((0, 3), dtype=float)
        margin_deg = math.sqrt(2.0) * margin * 0.19 / 3600.0
        used = set()
        for (name, wcs, header), cvec, radius in zip(
            self._ccds, self._cvec, self._radius
        ):
            r_lim = min(float(radius) + margin_deg, 180.0)
            chord2_lim = (2.0 * math.sin(0.5 * math.radians(r_lim))) ** 2
            d = pvec - cvec
            near = np.flatnonzero(d[:, 0] ** 2 + d[:, 1] ** 2 + d[:, 2] ** 2 < chord2_lim)
            if len(near) == 0:
                continue
            nx, ny = wcs.pixel_shape
            xy = wcs.all_world2pix(np.column_stack([ra[near], dec[near]]), 0)
            on = np.all(
                (np.rint(xy) >= -margin) & (np.rint(xy) < [nx + margin, ny + margin]),
                axis=1,
            )
            near, xy = near[on], xy[on]
            if len(near) == 0:
                continue
            clipped = np.clip(xy, 0, [nx - 1, ny - 1])
            offsets = None if margin else xy - np.round(xy)
            psfs = self._psfs.stamps(
                name, clipped, offsets,
                None if sed is None else {k: v[near] for k, v in sed.items()},
                size,
            )
            if isinstance(psfs, str):
                if name not in self.declined_psfs:
                    self.declined_psfs[name] = psfs
                    self._w_log.info(f"PSF declined for {name}: {psfs}")
                continue
            planes = self._planes(name)
            used.add(name)
            header = parse_header(header)
            g_wcs = self._galsim_wcs.get(name)
            if g_wcs is None:
                g_wcs = galsim.fitswcs.AstropyWCS(wcs=wcs)
                self._galsim_wcs[name] = g_wcs
            world_clipped = wcs.all_pix2world(clipped, 0)
            for i, (x, y), (w_ra, w_dec), psf in zip(near, xy, world_clipped, psfs):
                row, col = int(np.round(y)), int(np.round(x))
                flag = cut(planes["flag"], row, col, size, outside=1)
                weight = cut(planes["weight"], row, col, size)
                if not np.any((flag == 0) & (weight > 0)):
                    continue
                stamp = out[i]
                jacob = get_galsim_jacobian(g_wcs, w_ra, w_dec)
                sig, ok = psf_sigma(np.asarray(psf, dtype=float), np.array([
                    [jacob.dudx, jacob.dudy], [jacob.dvdx, jacob.dvdy],
                ]))
                if not ok:
                    stamp.epoch_failures.append(
                        (name, BootPSFFailure("adaptive moments failed on the PSF stamp"))
                    )
                    continue
                gal = cut(planes["image"], row, col, size)
                if "background" in planes:
                    gal = gal - cut(planes["background"], row, col, size)
                rms = (
                    cut(planes["background_rms"], row, col, size)
                    if "background_rms" in planes else None
                )
                gal, weight, rms = rescale_epoch_fluxes(gal, weight, header, rms)
                pad = (size - psf.shape[0]) // 2
                stamp.gals.append(gal)
                stamp.weights.append(weight)
                stamp.flags.append(flag)
                stamp.bkg_rms.append(rms)
                stamp.psfs.append(np.pad(psf, pad) if pad > 0 else psf)
                stamp.psf_sigmas.append(sig)
                stamp.jacobs.append(jacob)
                stamp.offsets.append(np.array([y - row, x - col]))
                stamp.psf_offsets.append(
                    np.array([y - row, x - col])
                    if offsets is not None and self._psfs.phased else None
                )
                stamp.unit_noise.append(self.noise_at(name, row, col, size))
                stamp.epoch_names.append(name)
                stamp.ra.append(ra[i])
                stamp.dec.append(dec[i])
                if stamp.ccd is None:
                    stamp.ccd = int(name.rsplit("-", 1)[1])
        # A range of patches moves across the tile: drop the CCDs behind it.
        for name in set(self._pixels) - used:
            del self._pixels[name]
        return out
