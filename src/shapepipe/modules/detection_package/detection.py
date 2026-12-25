"""DETECTION SCRIPT.

Detects and measures the objects of an image (:mod:`shapepipe.utilities.detection`)
and writes them as a FITS_LDAC catalogue, under SExtractor's column names.

"""

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from numba import njit

from shapepipe.modules.detection_package import choice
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


def detect_image(
    image, weight, header, kernel, *, nsigma, minarea, mesh, mesh_filter,
    filtered=None, filtered_nsigma=None, flags=None, stamp=0, zero_point=30.0,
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
    return cat, labels, level, noise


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
