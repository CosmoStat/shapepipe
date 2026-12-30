"""DETECTION SCRIPT.

Detects and measures the objects of an image (:mod:`shapepipe.utilities.detection`)
and writes them as a FITS_LDAC catalogue, under SExtractor's column names.

"""

import zlib

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from numba import njit, prange
from scipy.interpolate import CubicSpline, PPoly
from scipy.ndimage import binary_erosion

from shapepipe.modules.detection_package import choice
from shapepipe.modules.detection_package.native_detection import (
    gaia_star_body_radius,
    load_gaia_stars,
)
from shapepipe.modules.tractor_package import tile
from shapepipe.utilities import detection

# VIGNET where a pixel has no data or belongs to another object.
MASKED = -1e30


def read_kernel(path):
    """The filter of a SExtractor ``.conv`` file."""
    with open(path) as f:
        rows = [line.split() for line in f if line.strip() and line[0] not in "#C"]
    return np.array(rows, float)


@njit(cache=True)
def flags_under(labels, flags, n):
    """Flags of the pixels of each footprint, OR'ed."""
    out = np.zeros(n + 1, np.int32)
    for y in range(labels.shape[0]):
        for x in range(labels.shape[1]):
            if labels[y, x] > 0:
                out[labels[y, x]] |= flags[y, x]
    return out[1:]


def cut(array, x, y, size, fill):
    """A stamp of ``size`` pixels per object, whose pixel ``size // 2`` is the
    one that holds the object's centre ``(x, y)``, counted from 1; ``fill`` off
    the array."""
    ny, nx = array.shape
    out = np.full((len(x), size, size), fill, array.dtype)
    for k in range(len(x)):
        x0 = int(x[k] - 1 + 0.49999) - size // 2
        y0 = int(y[k] - 1 + 0.49999) - size // 2
        rows = slice(max(y0, 0), min(y0 + size, ny))
        cols = slice(max(x0, 0), min(x0 + size, nx))
        out[k, rows.start - y0:rows.stop - y0, cols.start - x0:cols.stop - x0] = (
            array[rows, cols]
        )
    return out


def stamps(image, var, labels, x, y, size):
    """``VIGNET``: a stamp per object (:func:`cut`), :data:`MASKED` off the
    image, where there are no data and on other objects."""
    label = cut(labels, x, y, size, detection.NO_ROW)
    own = np.arange(1, len(x) + 1)[:, None, None]
    good = ((label == 0) | (label == own)) & cut(np.isfinite(var), x, y, size, False)
    return np.where(good, cut(image, x, y, size, 0), np.float32(MASKED))


def magnitudes(flux, error, zero_point):
    """Magnitudes and their errors; 99 where the flux is not positive."""
    good = flux > 0
    safe = np.where(good, flux, 1)
    return (
        np.where(good, zero_point - 2.5 * np.log10(safe), 99.0),
        np.where(good, 2.5 / np.log(10) * error / safe, 99.0),
    )


def _detect_image(
    image, weight, header, kernel, *, nsigma, minarea, mesh, mesh_filter,
    filtered=None, filtered_nsigma=None, flags=None, stamp=0, zero_point=30.0,
    faint_nsigma=None,
):
    """Objects of an image.

    @sc [decision:detection.tile_detection]
    @sc [decision:detection.saturation_level]

    Parameters
    ----------
    image, weight : numpy.ndarray
        Image, and its inverse variance up to a constant factor.
    header : astropy.io.fits.Header
        Its header: WCS, ``GAIN`` and ``SATURATE``.
    kernel : numpy.ndarray
        Detection filter.
    nsigma : float
        Threshold, in sigma of the filtered noise.
    minarea : int
        Fewest pixels of a footprint.
    mesh, mesh_filter : int
        Sky mesh [pixels] and its median filter [meshes].
    filtered : numpy.ndarray, optional
        The image filtered by its PSF, which decides which objects are kept or
        added (:func:`~shapepipe.modules.detection_package.choice.choose`).
    filtered_nsigma : float
        Its threshold, in sigma of its own noise there.
    flags : numpy.ndarray, optional
        Flag image, OR'ed over each footprint as ``IMAFLAGS_ISO``.
    stamp : int, optional
        Side of ``VIGNET``; without it there is none.
    zero_point : float
        Magnitude of a flux of 1.

    Returns
    -------
    columns : dict
    labels, level, noise : numpy.ndarray
        Footprints (``NUMBER``, 0 for sky, -1 for one without a row), sky
        level and noise per pixel.
    """
    image = image.astype(np.float32, copy=False)
    weight = weight.astype(np.float32, copy=False)
    level, noise, scale = detection.sky(image, weight, mesh, mesh_filter)
    image = image - level
    good = (weight > 0) & np.isfinite(image)
    var = np.where(good, np.float32(scale) / np.where(good, weight, 1), np.inf)
    filt, filt_noise = detection.smooth(image, var, kernel)
    labels, _, under = detection.detect(filt, filt_noise, nsigma, minarea=minarea)
    status = None
    if filtered is not None:
        filtered = filtered.astype(np.float32)
        level_f, noise_f, _ = detection.sky(filtered, weight, mesh, mesh_filter)
        filtered = filtered - level_f
        # The filter follows the PSF, so the noise it leaves changes over the
        # tile: measured in each mesh, with the weight's steps inside it.
        with np.errstate(divide="ignore", invalid="ignore"):  # no data
            noise_f = noise_f / noise * np.sqrt(var)
        found, _, _ = detection.detect(filtered, noise_f, filtered_nsigma, minarea=minarea)
        labels, under, status = choice.choose(labels, under, found > 0, filtered)
    faint_xy = None
    if faint_nsigma is not None:
        lab_faint, _, _ = detection.detect(
            filt, filt_noise, faint_nsigma, minarea=3
        )
        n_faint = int(lab_faint.max())
        if n_faint > 0:
            faint_xy = _label_centroids(lab_faint, n_faint)
    del filt_noise
    # A new object's disc may hold no light above the sky: equal weights then.
    light = np.maximum(filt, 1e-6 * np.median(noise))
    cat = detection.measure(
        image, var, labels, under, light,
        gain=float(header.get("GAIN", 0)),
        saturation=float(header.get("SATURATE", np.inf)) - np.median(level),
    )
    n = len(cat["NUMBER"])
    if status is not None:
        cat["PSF_DET"] = status
    cat["MAG_AUTO"], cat["MAGERR_AUTO"] = magnitudes(
        cat["FLUX_AUTO"], cat["FLUXERR_AUTO"], zero_point
    )
    cat["MAG_WIN"], cat["MAGERR_WIN"] = magnitudes(
        cat["FLUX_WIN"], cat["FLUXERR_WIN"], zero_point
    )
    wcs = WCS(header)
    for win in ("", "WIN"):
        cat[f"X{win}_WORLD"], cat[f"Y{win}_WORLD"] = wcs.all_pix2world(
            cat[f"X{win}_IMAGE"], cat[f"Y{win}_IMAGE"], 1
        )
    cat["FWHM_WORLD"] = cat["FWHM_IMAGE"] * np.sqrt(
        abs(np.linalg.det(wcs.pixel_scale_matrix))
    )
    if flags is not None:
        cat["IMAFLAGS_ISO"] = flags_under(labels, flags.astype(np.int32), n)
    if stamp:
        cat["VIGNET"] = stamps(
            image, var, labels, cat["X_IMAGE"], cat["Y_IMAGE"], stamp
        )
    return cat, labels, level, noise, faint_xy


def detect_image(
    image, weight, header, kernel, *, nsigma, minarea, mesh, mesh_filter,
    filtered=None, filtered_nsigma=None, flags=None, stamp=0, zero_point=30.0,
):
    """Objects of an image.

    @sc [decision:detection.tile_detection]
    @sc [decision:detection.saturation_level]
    """
    cat, labels, level, noise, _ = _detect_image(
        image, weight, header, kernel, nsigma=nsigma, minarea=minarea,
        mesh=mesh, mesh_filter=mesh_filter, filtered=filtered,
        filtered_nsigma=filtered_nsigma, flags=flags, stamp=stamp,
        zero_point=zero_point,
    )
    return cat, labels, level, noise


def detect_exposure(
    image, weight, header, kernel, *, nsigma, minarea, mesh, mesh_filter,
    flags=None, stamp=0, zero_point=30.0, faint_nsigma=3.0,
):
    """Objects of a single-exposure CCD, plus centroids of faint detections
    used to mask undetected galaxies from the shape-fit sky map."""
    return _detect_image(
        image, weight, header, kernel, nsigma=nsigma, minarea=minarea,
        mesh=mesh, mesh_filter=mesh_filter, flags=flags, stamp=stamp,
        zero_point=zero_point, faint_nsigma=faint_nsigma,
    )


@njit(cache=True)
def _label_centroids(labels, n):
    """Unweighted pixel centroids ``(x, y)`` of positive label footprints."""
    sx = np.zeros(n, np.float64)
    sy = np.zeros(n, np.float64)
    cnt = np.zeros(n, np.int64)
    ny, nx = labels.shape
    for y in range(ny):
        for x in range(nx):
            k = labels[y, x]
            if k > 0:
                sx[k - 1] += x
                sy[k - 1] += y
                cnt[k - 1] += 1
    out_x = np.empty(n, np.float64)
    out_y = np.empty(n, np.float64)
    m = 0
    for i in range(n):
        if cnt[i] > 0:
            out_x[m] = sx[i] / cnt[i]
            out_y[m] = sy[i] / cnt[i]
            m += 1
    return out_x[:m], out_y[:m]


@njit(cache=True)
def _mask_disks(mask, xs, ys, radius):
    """Set circular disks of ``radius`` pixels around ``(xs, ys)`` to False."""
    ny, nx = mask.shape
    r2 = radius * radius
    ir = int(np.ceil(radius))
    for k in range(xs.size):
        x0 = xs[k]
        y0 = ys[k]
        r0 = max(int(y0) - ir, 0)
        r1 = min(int(y0) + ir + 2, ny)
        c0 = max(int(x0) - ir, 0)
        c1 = min(int(x0) + ir + 2, nx)
        for y in range(r0, r1):
            dy2 = (y - y0) ** 2
            for x in range(c0, c1):
                if (x - x0) ** 2 + dy2 <= r2:
                    mask[y, x] = False


@njit(cache=True)
def _clipped_mean_1d(vals, nsig, iters):
    """Iterative sigma-clipped mean initialized from median and MAD."""
    n = vals.size
    if n < 20:
        return np.nan
    med = np.median(vals)
    dev = np.empty(n, np.float64)
    for i in range(n):
        dev[i] = abs(vals[i] - med)
    sig = 1.4826 * np.median(dev)
    if sig <= 0.0:
        return med
    lo_b = med - nsig * sig
    hi_b = med + nsig * sig
    for _ in range(iters):
        s = 0.0
        s2 = 0.0
        cnt = 0
        for i in range(n):
            v = vals[i]
            if lo_b <= v <= hi_b:
                s += v
                s2 += v * v
                cnt += 1
        if cnt < 20:
            return med
        mean = s / cnt
        var = s2 / cnt - mean * mean
        sig = np.sqrt(var) if var > 0.0 else 0.0
        if sig <= 0.0:
            return mean
        lo_b = mean - nsig * sig
        hi_b = mean + nsig * sig
    s = 0.0
    cnt = 0
    for i in range(n):
        v = vals[i]
        if lo_b <= v <= hi_b:
            s += v
            cnt += 1
    return s / cnt if cnt >= 20 else med


@njit(cache=True, parallel=True)
def _clipped_mean_meshes(image, mask, size, nsig, iters):
    """Clipped mean per ``size x size`` cell on ``mask`` pixels."""
    ny, nx = image.shape
    my, mx = (ny - 1) // size + 1, (nx - 1) // size + 1
    level = np.full((my, mx), np.nan)
    for k in prange(my * mx):
        j, i = k // mx, k % mx
        a = image[j * size:(j + 1) * size, i * size:(i + 1) * size]
        m = mask[j * size:(j + 1) * size, i * size:(i + 1) * size]
        buf = np.empty(a.size, np.float64)
        n = 0
        for r in range(a.shape[0]):
            for c in range(a.shape[1]):
                if m[r, c]:
                    buf[n] = a[r, c]
                    n += 1
        if n >= max(50, (size * size) // 8):
            level[j, i] = _clipped_mean_1d(buf[:n], nsig, iters)
    return level


def _load_ccd_gaia(gaia_star_cat, header, shape):
    """Bright Gaia stars (``G <= STAR_SKY_GMAX``) projected onto a CCD,
    including off-chip stars whose radial halos reach onto the CCD."""
    h, w = shape
    wcs = WCS(header)
    cx = np.array([0.0, w - 1.0, 0.0, w - 1.0, 0.5 * w])
    cy = np.array([0.0, 0.0, h - 1.0, h - 1.0, 0.5 * h])
    ra_c, dec_c = wcs.all_pix2world(cx, cy, 0)
    sra, sdec, sg = load_gaia_stars(gaia_star_cat, ra_c, dec_c)
    keep = np.isfinite(sg) & (sg <= tile.STAR_SKY_GMAX)
    sra, sdec, sg = sra[keep], sdec[keep], sg[keep]
    if len(sg) == 0:
        empty = np.empty(0, dtype=np.float64)
        return empty, empty, empty
    # Pre-filter to an angular box around the CCD so PV WCS polynomials never fold over.
    ra0, dec0 = float(ra_c[4]), float(dec_c[4])
    cosd = max(np.cos(np.deg2rad(dec0)), 0.05)
    dra = ((sra - ra0 + 180.0) % 360.0 - 180.0) * cosd
    ddec = sdec - dec0
    half_diag = np.hypot(
        ((ra_c[:4] - ra0 + 180.0) % 360.0 - 180.0) * cosd, dec_c[:4] - dec0
    ).max()
    near = np.hypot(dra, ddec) <= (half_diag + 0.08)
    sra, sdec, sg = sra[near], sdec[near], sg[near]
    if len(sg) == 0:
        empty = np.empty(0, dtype=np.float64)
        return empty, empty, empty
    sx, sy = wcs.all_world2pix(sra, sdec, 0)
    ok = np.isfinite(sx) & np.isfinite(sy)
    return sx[ok], sy[ok], sg[ok]


def exposure_sky_components(
    image,
    weight,
    flags,
    header,
    columns,
    *,
    mesh=200,
    mesh_filter=3,
    clip_sigma=3.5,
    faint_xy=None,
    faint_radius=6.0,
    gaia_star_cat=None,
    star_stride=3,
):
    """Compute the exposure sky map and its exact compact components.

    Returns ``(sky, compact)`` where ``sky`` is the full float32 map and
    ``compact`` is ``(shape, mesh, prepared_mesh, star_grid, star_stride)``
    from which :class:`CompactSky` reconstructs any cutout bit-identically.
    """
    image = image.astype(np.float32, copy=False)
    good = (weight > 0) & (flags == 0) & np.isfinite(image)
    # Exclude pixels adjacent to flagged pixels (cosmic rays bleed 1 pixel).
    clean_flag = binary_erosion(
        flags == 0, structure=np.ones((3, 3), dtype=bool), border_value=1
    )
    sky_good = (weight > 0) & clean_flag & np.isfinite(image)

    x = np.asarray(columns["X_IMAGE"], dtype=np.float64) - 1.0
    y = np.asarray(columns["Y_IMAGE"], dtype=np.float64) - 1.0
    mag = np.asarray(columns["MAG_AUTO"], dtype=np.float64)
    fr = np.asarray(columns["FLUX_RADIUS"], dtype=np.float64)
    clear = tile.clear_of_objects(image.shape, x, y, mag, fr)
    if faint_xy is not None:
        fx, fy = faint_xy
        if len(fx):
            _mask_disks(clear, fx, fy, faint_radius)

    pix_scale = tile.pixel_scale_arcsec(header)
    sx = sy = sg = None
    clear_field = clear
    if gaia_star_cat:
        sx, sy, sg = _load_ccd_gaia(gaia_star_cat, header, image.shape)
        if len(sg):
            clear_field = clear.copy()
            r_px = np.maximum(gaia_star_body_radius(sg), 5.0) / pix_scale
            h, w = image.shape
            for x0, y0, r in zip(sx, sy, r_px):
                if x0 < -r or x0 > w + r or y0 < -r or y0 > h + r:
                    continue
                r0, r1 = max(int(y0 - r), 0), min(int(y0 + r) + 2, h)
                c0, c1 = max(int(x0 - r), 0), min(int(x0 + r) + 2, w)
                yy, xx = np.ogrid[r0:r1, c0:c1]
                clear_field[r0:r1, c0:c1] &= (xx - x0) ** 2 + (yy - y0) ** 2 > r * r

    m = _clipped_mean_meshes(image, sky_good & clear_field, mesh, clip_sigma, 3)
    prepared = detection._prepare_mesh(m, mesh_filter)
    field_sky = detection._eval_smooth_mesh(prepared, mesh, image.shape)

    star_grid = None
    sky = field_sky
    if sg is not None and len(sg):
        clear_gal = tile.clear_of_galaxies(image.shape, x, y, mag, fr, sx, sy)
        star_model = tile.star_radial_sky_model(
            (image - field_sky).astype(np.float32),
            good,
            clear_gal,
            sx,
            sy,
            sg,
            stride=star_stride,
            pix_scale=pix_scale,
        )
        sky = (field_sky + star_model).astype(np.float32)
        if np.any(star_model):
            if star_stride % 2 != 1:
                raise ValueError(
                    f"Compact sky requires an odd star_stride, got {star_stride}"
                )
            h, w = image.shape
            hc, wc = h // star_stride, w // star_stride
            half = star_stride // 2
            # Cell-center pixels (k * stride + stride // 2) have bilinear weight
            # exactly 1 on cell k, recovering the coarse grid bit-for-bit.
            star_grid = np.ascontiguousarray(
                star_model[
                    half : hc * star_stride : star_stride,
                    half : wc * star_stride : star_stride,
                ],
                dtype=np.float32,
            )
    return sky, (image.shape, int(mesh), prepared, star_grid, int(star_stride))


def exposure_sky(
    image,
    weight,
    flags,
    header,
    columns,
    *,
    mesh=200,
    mesh_filter=3,
    clip_sigma=3.5,
    faint_xy=None,
    faint_radius=6.0,
    gaia_star_cat=None,
    star_stride=3,
):
    """Shape-fit sky map of a single-exposure CCD.

    Combines a smooth object-masked clipped-mean field sky (free of Poisson
    skewness bias and faint-galaxy bias) with per-star azimuthal-median radial
    halo and moat models around bright Gaia stars (``G <= 18``). Every object
    mask is strictly circular so no galaxy orientation is preferred.
    """
    sky, _ = exposure_sky_components(
        image,
        weight,
        flags,
        header,
        columns,
        mesh=mesh,
        mesh_filter=mesh_filter,
        clip_sigma=clip_sigma,
        faint_xy=faint_xy,
        faint_radius=faint_radius,
        gaia_star_cat=gaia_star_cat,
        star_stride=star_stride,
    )
    return sky


class CompactSky:
    """Lazy, bit-exact evaluator for a compact exposure sky FITS file.

    Holds the row-interpolated natural cubic spline along columns (~1.5 MB on a
    MegaCam CCD) and optional stride-3 star-halo grid (~4.4 MB when bright stars
    are present), evaluating cutouts on demand via ``sky[y0:y1, x0:x1]``.
    """

    def __init__(self, shape, mesh_size, prepared_mesh, star_grid=None, star_stride=3):
        ny, nx = int(shape[0]), int(shape[1])
        self.shape = (ny, nx)
        self._row_mesh = None
        self._x_spline = None
        if prepared_mesh is not None:
            mesh = np.asarray(prepared_mesh, dtype=np.float64)
            nodes_y = (np.arange(mesh.shape[0]) + 0.5) * mesh_size - 0.5
            if len(nodes_y) > 1:
                out0 = CubicSpline(
                    nodes_y, mesh, axis=0, bc_type="natural"
                )(np.arange(ny))
            else:
                out0 = np.repeat(mesh, ny, axis=0)
            nodes_x = (np.arange(mesh.shape[1]) + 0.5) * mesh_size - 0.5
            if len(nodes_x) > 1:
                self._x_spline = CubicSpline(
                    nodes_x, out0, axis=1, bc_type="natural"
                )
            else:
                self._row_mesh = out0

        self._star_grid = None
        if star_grid is not None:
            grid32 = np.ascontiguousarray(star_grid, dtype=np.float32)
            gh, gw = grid32.shape
            gy = np.clip(
                (np.arange(ny, dtype=np.float32) + 0.5) / star_stride - 0.5,
                0.0,
                gh - 1,
            )
            gx = np.clip(
                (np.arange(nx, dtype=np.float32) + 0.5) / star_stride - 0.5,
                0.0,
                gw - 1,
            )
            self._star_grid = grid32
            self._sy0 = np.floor(gy).astype(np.int32)
            self._sx0 = np.floor(gx).astype(np.int32)
            self._sy1 = np.minimum(self._sy0 + 1, gh - 1)
            self._sx1 = np.minimum(self._sx0 + 1, gw - 1)
            self._sfy = gy - self._sy0
            self._sfx = gx - self._sx0

    def _eval_field(self, r0, r1, c0, c1):
        if r1 <= r0 or c1 <= c0:
            return np.empty((max(r1 - r0, 0), max(c1 - c0, 0)), dtype=np.float32)
        if self._x_spline is not None:
            sub = PPoly(
                self._x_spline.c[:, :, r0:r1],
                self._x_spline.x,
                extrapolate=self._x_spline.extrapolate,
                axis=0,
            )
            return sub(np.arange(c0, c1)).T.astype(np.float32)
        if self._row_mesh is not None:
            return np.repeat(self._row_mesh[r0:r1], c1 - c0, axis=1).astype(
                np.float32
            )
        return np.zeros((r1 - r0, c1 - c0), dtype=np.float32)

    def _eval_star(self, r0, r1, c0, c1):
        if r1 <= r0 or c1 <= c0:
            return np.empty((max(r1 - r0, 0), max(c1 - c0, 0)), dtype=np.float32)
        sy0, sy1 = self._sy0[r0:r1], self._sy1[r0:r1]
        sx0, sx1 = self._sx0[c0:c1], self._sx1[c0:c1]
        sfy = self._sfy[r0:r1, None]
        sfx = self._sfx[None, c0:c1]
        x_min, x_max = int(sx0.min()), int(sx1.max()) + 1
        sub = self._star_grid[:, x_min:x_max]
        rows = sub[sy0] * (1.0 - sfy) + sub[sy1] * sfy
        return (
            rows[:, sx0 - x_min] * (1.0 - sfx) + rows[:, sx1 - x_min] * sfx
        ).astype(np.float32)

    def __getitem__(self, key):
        if (
            isinstance(key, tuple)
            and len(key) == 2
            and isinstance(key[0], slice)
            and isinstance(key[1], slice)
            and key[0].step in (None, 1)
            and key[1].step in (None, 1)
        ):
            r0, r1, _ = key[0].indices(self.shape[0])
            c0, c1, _ = key[1].indices(self.shape[1])
            field = self._eval_field(r0, r1, c0, c1)
            if self._star_grid is None:
                return field
            return (field + self._eval_star(r0, r1, c0, c1)).astype(np.float32)
        return self[:, :][key]

    def __array__(self, dtype=None):
        arr = self[:, :]
        return arr if dtype is None else arr.astype(dtype)


def write_compact_sky(
    path, header, shape, mesh_size, prepared_mesh, star_grid, star_stride=3
):
    """Write an exposure sky map in compact FITS form (mesh + compressed star grid)."""
    ny, nx = int(shape[0]), int(shape[1])
    hdr = header.copy()
    hdr["SKYCOMP"] = (True, "compact exposure sky representation")
    hdr["SKYH"] = (ny, "sky map height [pixels]")
    hdr["SKYW"] = (nx, "sky map width [pixels]")
    hdr["SKYMESH"] = (int(mesh_size), "field sky mesh size [pixels]")
    hdr["SKYSTRD"] = (int(star_stride), "radial star halo stride [pixels]")
    hdus = [fits.PrimaryHDU(header=hdr)]
    if prepared_mesh is not None:
        hdus.append(
            fits.ImageHDU(
                np.ascontiguousarray(prepared_mesh, dtype=np.float64),
                name="SKY_MESH",
            )
        )
    if star_grid is not None:
        grid32 = np.ascontiguousarray(star_grid, dtype="<f4")
        blob = np.frombuffer(
            zlib.compress(grid32.tobytes(), level=1), dtype=np.uint8
        )
        star_hdu = fits.ImageHDU(blob, name="SKY_STAR")
        star_hdu.header["STARH"] = int(grid32.shape[0])
        star_hdu.header["STARW"] = int(grid32.shape[1])
        hdus.append(star_hdu)
    fits.HDUList(hdus).writeto(path, overwrite=True)


def read_compact_sky(hdus):
    """Construct a :class:`CompactSky` from an open FITS ``HDUList``."""
    hdr = hdus[0].header
    shape = (int(hdr["SKYH"]), int(hdr["SKYW"]))
    mesh_size = int(hdr["SKYMESH"])
    star_stride = int(hdr.get("SKYSTRD", 3))
    prepared_mesh = (
        np.array(hdus["SKY_MESH"].data, dtype=np.float64, copy=True)
        if "SKY_MESH" in hdus
        else None
    )
    star_grid = None
    if "SKY_STAR" in hdus:
        star_hdu = hdus["SKY_STAR"]
        sh, sw = int(star_hdu.header["STARH"]), int(star_hdu.header["STARW"])
        raw = zlib.decompress(np.asarray(star_hdu.data, dtype=np.uint8).tobytes())
        star_grid = (
            np.frombuffer(raw, dtype="<f4")
            .reshape(sh, sw)
            .astype(np.float32, copy=True)
        )
    return CompactSky(
        shape, mesh_size, prepared_mesh, star_grid=star_grid, star_stride=star_stride
    )


def ldac(columns, header):
    """HDUs of a FITS_LDAC catalogue: the image's header, then the objects.
    Positions stay in double precision."""
    cards = header.tostring(sep="", endcard=True, padding=False)
    table = []
    for name, value in columns.items():
        value = np.asarray(value)
        if value.dtype.kind == "f":
            kind = "D" if name[0] in "XY" and name[1:2] != "2" else "E"
        else:
            kind = {"b1": "L", "i8": "K"}.get(value.dtype.str[1:], "J")
        size = int(np.prod(value.shape[1:]))
        dim = None if value.ndim == 1 else str(value.shape[:0:-1]).replace(" ", "")
        table.append(fits.Column(name, f"{size}{kind}", dim=dim, array=value))
    return fits.HDUList([
        fits.PrimaryHDU(),
        fits.BinTableHDU.from_columns(
            [fits.Column(
                "Field Header Card", f"{len(cards)}A",
                dim=f"(80,{len(cards) // 80})",
                array=np.array([cards[i:i + 80] for i in range(0, len(cards), 80)],
                               "S80")[None],
            )],
            name="LDAC_IMHEAD",
        ),
        fits.BinTableHDU.from_columns(table, name="LDAC_OBJECTS"),
    ])
