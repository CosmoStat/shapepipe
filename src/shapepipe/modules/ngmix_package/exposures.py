"""EXPOSURES.

Stamps of any size at any sky position, cut straight from a tile's exposures,
and the regular grid of sky patches that per-image detection searches.

:class:`Exposures` returns the same :class:`.ngmix.Postage_stamp` that
:func:`.ngmix.prepare_postage_stamps` builds from the vignette stores, for
positions no catalogue holds. :class:`PatchGrid` divides a tile into square
cells on its tangent plane; each patch of sky is searched beyond its cell, and
a detection belongs to the patch whose cell holds it.
"""

import os
import pickle
import zlib

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree

from shapepipe.modules.psfex_interp_package.psfex_interp import (
    evaluate_galaxy_psf,
    local_wcs_list,
)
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

# Side of the unit-variance noise field that every CCD takes its noise from.
NOISE_FIELD = 4801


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
    """A CCD's pixels, mapped from the file unless FITS scales them.

    ``denywrite`` maps the file read-only: astropy's default is a private
    writable map, all of which counts as reserved memory where the kernel
    forbids overcommit.
    """
    with fits.open(path, mode="denywrite", memmap=True) as hdus:
        if {"BZERO", "BSCALE", "BLANK"} & set(hdus[0].header):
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
    """Map each directory to its set of filenames (empty if absent)."""
    out = []
    for directory in directories:
        try:
            entries = set(os.listdir(directory))
        except OSError:
            entries = set()
        out.append((directory, entries))
    return out


def _find(index, name):
    for directory, entries in index:
        if name in entries:
            return f"{directory}/{name}"
    return None


class PsfexModels:
    """The PSF that each CCD's fitted model gives at a position.

    Parameters
    ----------
    directories : list of str
        Where the models are, as ``<pattern>-<exposure>-<ccd>.psf``.
    pattern : str
    options : dict
        ``star_thresh``, ``chi2_thresh``, ``default_colour`` and ``held_out``
        of :func:`.psfex_interp.evaluate_galaxy_psf`.
    w_log : logging.Logger
    """

    # Rendered at the position's sub-pixel phase where one is asked for.
    phased = True

    def __init__(self, directories, pattern, options, w_log):
        self._index, self._pattern = _dir_index(directories), pattern
        self._options, self._w_log = options, w_log

    def _path(self, name):
        return _find(self._index, f"{self._pattern}-{name}.psf")

    def __contains__(self, name):
        return self._path(name) is not None

    def stamps(self, name, xy, offsets, sed):
        """PSF stamps at 0-based ``(x, y)``, or the reason there are none."""
        chrom = None if sed is None else (sed["b_ln"], sed["v_dcr_45"], sed["valid"])
        pos = xy + 1.0  # the models' polynomials take SExtractor's 1-based pixels
        return evaluate_galaxy_psf(
            self._path(name), *name.rsplit("-", 1), pos, offsets=offsets,
            chrom_sed=chrom, reserve_verdict=True, w_log=self._w_log,
            **self._options,
        )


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

    def stamps(self, name, xy, offsets, sed):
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
        seen_dirs = {}
        self._dir_indices = {}
        for kind, directories in image_dirs.items():
            key = tuple(directories)
            if key not in seen_dirs:
                seen_dirs[key] = _dir_index(directories)
            self._dir_indices[kind] = seen_dirs[key]
        self._psfs = psfs
        self._ccds = []
        for exp in wcs_log.names():
            for ccd, entry in enumerate(wcs_log[exp]):
                name = f"{exp}-{ccd}"
                if name not in psfs:
                    w_log.info(f"No PSF for exposure {exp} CCD {ccd}")
                    continue
                self._ccds.append((name, entry["WCS"], entry["header"]))
        corner = np.array(
            [w.pixel_shape for _, w, _ in self._ccds], dtype=float
        ).reshape(-1, 2)
        centre = np.array([
            w.all_pix2world([c / 2], 0)[0]
            for (_, w, _), c in zip(self._ccds, corner)
        ]).reshape(-1, 2)
        self._centres = SkyCoord(*centre.T, unit="deg")
        self._radius = np.hypot(*corner.T) / 2 * 0.19 / 3600
        self._pixels = {}
        self._gwcs = {}
        self._noise_starts = {}
        self._noise = np.random.default_rng(796).standard_normal(
            (2, NOISE_FIELD, NOISE_FIELD), dtype=np.float32
        )

    def _planes(self, name):
        """The CCD's images, opened on first use."""
        if name not in self._pixels:
            planes = {}
            for kind, index in self._dir_indices.items():
                path = _find(index, f"{kind}-{name}.fits")
                if path is None:
                    raise FileNotFoundError(f"Could not find image {kind}-{name}.fits")
                planes[kind] = _image(path)
            self._pixels[name] = planes
        return self._pixels[name]

    def noise_at(self, name, row, col, size):
        """Two unit-variance noise stamps, fixed for each pixel of each image ``name``."""
        starts = getattr(self, "_noise_starts", None)
        if starts is None:
            starts = self._noise_starts = {}
        start = starts.get(name)
        if start is None:
            start = starts[name] = np.random.default_rng(
                zlib.crc32(name.encode())
            ).integers(0, NOISE_FIELD, (2, 2))
        h = size // 2
        out = []
        for field, (r, c) in zip(self._noise, start):
            r0 = (int(r) + row - h) % NOISE_FIELD
            c0 = (int(c) + col - h) % NOISE_FIELD
            if r0 + size <= NOISE_FIELD and c0 + size <= NOISE_FIELD:
                out.append(field[r0:r0 + size, c0:c0 + size].astype(float))
            else:
                out.append(field[np.ix_(
                    np.arange(r0, r0 + size) % NOISE_FIELD,
                    np.arange(c0, c0 + size) % NOISE_FIELD,
                )].astype(float))
        return out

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
        """
        import galsim
        from shapepipe.modules.ngmix_package.ngmix import (
            Postage_stamp,
            background_subtract,
            parse_header,
            rescale_epoch_fluxes,
        )

        ra, dec = np.asarray(ra, dtype=float), np.asarray(dec, dtype=float)
        out = [Postage_stamp(bkg_sub="background" in self._dirs) for _ in ra]
        sky = SkyCoord(ra, dec, unit="deg")
        used = set()
        for (name, wcs, header), centre, radius in zip(
            self._ccds, self._centres, self._radius
        ):
            near = np.flatnonzero(
                sky.separation(centre).degree < radius + np.sqrt(2) * margin * 0.19 / 3600
            )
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
            offsets = None if margin else xy - np.round(xy)
            clipped = np.clip(xy, 0, [nx - 1, ny - 1])
            psfs = self._psfs.stamps(
                name, clipped, offsets,
                None if sed is None else {k: v[near] for k, v in sed.items()},
            )
            if isinstance(psfs, str):
                continue
            planes = self._planes(name)
            used.add(name)
            header = parse_header(header)
            g_wcs = self._gwcs.get(name)
            if g_wcs is None:
                g_wcs = self._gwcs[name] = galsim.fitswcs.AstropyWCS(wcs=wcs)
            jacobs = local_wcs_list(g_wcs, clipped + 1.0)
            for i, (x, y), psf, jacob in zip(near, xy, psfs, jacobs):
                row, col = int(np.round(y)), int(np.round(x))
                flag = cut(planes["flag"], row, col, size, outside=1)
                weight = cut(planes["weight"], row, col, size)
                if not np.any((flag == 0) & (weight > 0)):
                    continue
                gal = cut(planes["image"], row, col, size)
                if "background" in planes:
                    gal = background_subtract(gal, cut(planes["background"], row, col, size))
                rms = (
                    cut(planes["background_rms"], row, col, size)
                    if "background_rms" in planes else None
                )
                gal, weight, rms = rescale_epoch_fluxes(gal, weight, header, rms)
                pad = (size - psf.shape[0]) // 2
                stamp = out[i]
                stamp.gals.append(gal)
                stamp.weights.append(weight)
                stamp.flags.append(flag)
                stamp.bkg_rms.append(rms)
                stamp.psfs.append(np.pad(psf, pad) if pad > 0 else psf)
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
