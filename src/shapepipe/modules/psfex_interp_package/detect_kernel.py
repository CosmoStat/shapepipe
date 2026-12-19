"""DETECTION KERNEL FROM THE COADD PSF.

Build a SExtractor detection filter (a ``.conv`` file) for one tile from the
PSFEx models of the exposures that make it, so that tile detection filters
with a kernel carrying the PSF's anisotropy instead of the round
``gauss_3.0_7x7``.

Why: given that a noise fluctuation passes the detection threshold through a
filter F, its expected excess at the detection has F's shape. Near the limit
a detected object carries that excess on top of its PSF-convolved light;
with a round F against an elliptical PSF it deconvolves anti-aligned with the
PSF, and metacalibration cannot see it because detection is not re-run on
the sheared images. A kernel with the PSF's anisotropy removes this
noise-selection bias.

The coadd PSF at a tile position is the unweighted mean of the exposures'
PSFEx models there, each evaluated through :func:`evaluate_psfex` at the
position's 1-indexed CCD pixel (sharing the shape path's acceptance gates
and ``STAR_FIELD`` correction) and resampled onto the tile's pixel grid
through the local Jacobian of the two WCSs (CCD pixels to sky to tile pixels),
which carries the CCD's flip and rotation relative to the tile. The kernel is
the mean of the coadd PSF over a grid of positions covering the tile (one
kernel per tile: SExtractor takes one filter per image).

Kinds:

* ``coadd_psf``: the tile-mean coadd PSF itself, cut to ``size`` pixels.
* ``gauss3_psf_e``: a 3-pixel-FWHM Gaussian on a 7x7 grid (the size of the
  round default) sheared to the tile-mean coadd PSF's adaptive-moment shape.
* ``coadd_psf_map``: no single kernel. :func:`detection_image` writes the
  tile cross-correlated with the local coadd PSF, interpolated bilinearly
  between the grid points, and SExtractor detects on it (dual-image mode,
  FILTER N) while measuring on the tile: the filter follows the PSF's
  variation across the tile down to the grid spacing.

Array convention: ``kernel[iy, ix]`` with ``iy`` increasing with tile ``y``.
:func:`write_conv` writes the rows in that order; SExtractor reads the first
row of a ``.conv`` file as the lowest ``y``.
"""

import json
import os

import galsim
import numpy as np
from astropy.io import fits
from scipy import ndimage

from shapepipe.modules.psfex_interp_package.psfex_interp import evaluate_psfex

KINDS = ("coadd_psf", "gauss3_psf_e", "coadd_psf_map")

# Shape-path PSFEx acceptance gates (match config_tile_PiViVi_psfex.ini).
DEFAULT_STAR_THRESH = 22
DEFAULT_CHI2_THRESH = 2.0


def collect_ccds(headers_path, exp_ids, psf_dirs, pattern):
    """Collect exposure CCD metadata and PSFEx paths for one tile."""
    from sqlitedict import SqliteDict

    store = SqliteDict(headers_path)
    out = []
    try:
        for exp_id, psf_dir in zip(exp_ids, psf_dirs):
            # data lists the indexed name (2362093p); headers and .psf files
            # carry the base ID, as get_exp_output_dirs strips it.
            exp = exp_id[:-1] if exp_id[-1].isalpha() else exp_id
            hdrs = store[exp] if exp in store else store[exp_id]
            for ccd, h in enumerate(hdrs):
                if not isinstance(h, dict):
                    continue
                path = os.path.join(psf_dir, f"{pattern}-{exp}-{ccd}.psf")
                if not os.path.exists(path):
                    continue
                hd = fits.Header.fromstring(h["header"])
                with fits.open(path) as hdul:
                    is_reg = "PSFREG_L" in hdul[1].header
                out.append(
                    dict(
                        exp=exp,
                        ccd=ccd,
                        wcs=h["WCS"],
                        psf_path=path,
                        shape=(int(hd["NAXIS2"]), int(hd["NAXIS1"])),
                        is_regularized=is_reg,
                    )
                )
    finally:
        store.close()
    return out


def jacobian(wcs, x, y, origin=0, h=1.0):
    """d(ra cos dec, dec)/d(x, y) of an astropy WCS at a pixel, in deg/px."""
    pts = np.array([[x, y], [x + h, y], [x, y + h]], dtype=float)
    ra, dec = wcs.all_pix2world(pts[:, 0], pts[:, 1], origin)
    cosd = np.cos(np.deg2rad(dec[0]))
    dra = (ra[1:] - ra[0] + 180.0) % 360.0 - 180.0
    return np.array([[dra[0] * cosd, dra[1] * cosd],
                     [dec[1] - dec[0], dec[2] - dec[0]]]) / h


def to_tile_grid(stamp, j_ccd, j_tile, size):
    """Resample a centred CCD-pixel stamp onto a centred tile-pixel grid.

    A tile-pixel offset d_t maps to the CCD-pixel offset
    inv(j_ccd) @ j_tile @ d_t; the stamp is sampled there (cubic spline)
    and renormalised to unit sum.
    """
    a = np.linalg.solve(j_ccd, j_tile)          # tile offsets -> CCD offsets
    c_out = (size - 1) / 2.0
    c_in = (np.array(stamp.shape) - 1) / 2.0
    iy, ix = np.mgrid[0:size, 0:size].astype(float)
    dt = np.stack([ix - c_out, iy - c_out])     # (x, y) tile offsets
    dc = np.tensordot(a, dt, axes=(1, 0))       # (x, y) CCD offsets
    coords = np.stack([dc[1] + c_in[0], dc[0] + c_in[1]])
    out = ndimage.map_coordinates(stamp, coords, order=3, mode="constant")
    return out / out.sum()


def moments(img):
    """HSM adaptive moments of a stamp: g1, g2, sigma (px); NaN on failure."""
    try:
        m = galsim.hsm.FindAdaptiveMom(
            galsim.Image(np.ascontiguousarray(img), scale=1.0),
            strict=True,
        )
        return m.observed_shape.g1, m.observed_shape.g2, m.moments_sigma
    except (galsim.errors.GalSimHSMError, RuntimeError):
        return np.nan, np.nan, np.nan


def coadd_psf_grid(
    tile_wcs,
    tile_shape,
    ccds,
    n_grid=16,
    size=25,
    default_colour=1.1,
    star_thresh=DEFAULT_STAR_THRESH,
    chi2_thresh=DEFAULT_CHI2_THRESH,
    reserve_verdict=True,
):
    """The coadd PSF on an n_grid x n_grid lattice of tile positions.

    Parameters
    ----------
    tile_wcs : astropy.wcs.WCS
        The tile's WCS
    tile_shape : tuple
        (ny, nx) of the tile image
    ccds : list of dict
        One per exposure CCD: ``exp``, ``ccd``, ``wcs`` (astropy WCS of the
        CCD), ``shape`` (ny, nx), ``psf_path`` (path to ``.psf`` file), and
        optional ``is_regularized`` (bool)
    n_grid : int
        Lattice points per side (cell centres)
    size : int
        Side of the tile-pixel stamps, odd
    default_colour : float, optional
        Colour at which chromatic PSFEx models are evaluated (default 1.1)
    star_thresh : int, optional
        Minimum ACCEPTED stars for a PSFEx model (default 22)
    chi2_thresh : float, optional
        Maximum CHI2 for a PSFEx model (default 2.0)
    reserve_verdict : bool, optional
        Reject models with ``RSV_OK = False`` (default True)

    Returns
    -------
    dict
        ``x``, ``y`` (tile pixels, 0-indexed), ``psf`` (n, size, size) mean
        over covering exposures (NaN where none), ``n_exp`` per point,
        ``n_ccd_models`` and ``n_ccd_regularized``
    """
    ny, nx = tile_shape
    gx = (np.arange(n_grid) + 0.5) * nx / n_grid
    gy = (np.arange(n_grid) + 0.5) * ny / n_grid
    X, Y = [a.ravel() for a in np.meshgrid(gx, gy)]
    ra, dec = tile_wcs.all_pix2world(X, Y, 0)
    acc = np.zeros((len(X), size, size))
    nexp = {}
    n_ccd_models = 0
    n_ccd_regularized = 0
    for c in ccds:
        cx, cy = c["wcs"].all_world2pix(ra, dec, 0)
        cny, cnx = c["shape"]
        inside = (cx > 0) & (cx < cnx - 1) & (cy > 0) & (cy < cny - 1)
        if not inside.any():
            continue
        idx = np.where(inside)[0]
        # evaluate_psfex takes 1-indexed CCD positions (as SExtractor XWIN_IMAGE)
        stamps = evaluate_psfex(
            c["psf_path"],
            np.column_stack([cx[idx] + 1.0, cy[idx] + 1.0]),
            star_thresh=star_thresh,
            chi2_thresh=chi2_thresh,
            default_colour=default_colour,
            reserve_verdict=reserve_verdict,
        )
        if not isinstance(stamps, np.ndarray):
            continue
        n_ccd_models += 1
        if c.get("is_regularized", False):
            n_ccd_regularized += 1
        for k, i in enumerate(idx):
            jc = jacobian(c["wcs"], cx[i], cy[i])
            jt = jacobian(tile_wcs, X[i], Y[i])
            acc[i] += to_tile_grid(stamps[k], jc, jt, size)
            nexp.setdefault(i, set()).add(c["exp"])
    n = np.array([len(nexp.get(i, ())) for i in range(len(X))])
    # each exposure covers a point at most once (CCDs do not overlap), so the
    # count of covering CCDs is the count of exposures
    with np.errstate(invalid="ignore"):
        psf = acc / np.where(n > 0, n, np.nan)[:, None, None]
    return dict(
        x=X,
        y=Y,
        psf=psf,
        n_exp=n,
        n_ccd_models=n_ccd_models,
        n_ccd_regularized=n_ccd_regularized,
    )


def make_kernel(grid, kind="coadd_psf", size=15):
    """The tile's detection kernel and a summary of the PSF's variation."""
    ok = grid["n_exp"] > 0
    if not ok.any():
        raise ValueError("detection kernel: no exposure covers the tile")
    psf = grid["psf"][ok]
    mean = psf.mean(0)
    mean /= mean.sum()
    mom = np.array([moments(p) for p in psf])
    g1m, g2m, sm = moments(mean)
    if kind in ("coadd_psf", "coadd_psf_map"):
        c = mean.shape[0] // 2
        h = size // 2
        ker = mean[c - h:c + h + 1, c - h:c + h + 1].copy()
    elif kind == "gauss3_psf_e":
        ker = (
            galsim.Gaussian(fwhm=3.0)
            .shear(g1=g1m, g2=g2m)
            .drawImage(nx=7, ny=7, scale=1.0, method="sb")
            .array.astype(float)
        )
    else:
        raise ValueError(f"detection kernel: unknown kind {kind!r}; one of {KINDS}")
    ker /= ker.sum()
    kg1, kg2, ks = moments(ker)
    good = np.isfinite(mom[:, 0])
    summ = dict(
        kind=kind,
        size=int(ker.shape[0]),
        n_points=int(ok.sum()),
        n_exp_median=float(np.median(grid["n_exp"][ok])),
        mean_psf=dict(g1=g1m, g2=g2m, sigma=sm),
        kernel=dict(g1=kg1, g2=kg2, sigma=ks, l2=float(np.sqrt((ker ** 2).sum()))),
        points=dict(
            x=grid["x"][ok].tolist(),
            y=grid["y"][ok].tolist(),
            n_exp=grid["n_exp"][ok].tolist(),
            g1=mom[:, 0].tolist(),
            g2=mom[:, 1].tolist(),
            sigma=mom[:, 2].tolist(),
        ),
        spread=dict(
            g1_std=float(np.std(mom[good, 0])),
            g2_std=float(np.std(mom[good, 1])),
            sigma_std=float(np.std(mom[good, 2])),
            g1_mean=float(np.mean(mom[good, 0])),
            g2_mean=float(np.mean(mom[good, 1])),
        ),
    )
    return ker, summ


def write_conv(path, ker, comment=""):
    """Write a SExtractor ``CONV NORM`` file, rows in increasing y."""
    ker = np.asarray(ker, dtype=np.float64)
    ker = ker / ker.sum()
    with open(path, "w") as f:
        f.write("CONV NORM\n")
        for line in comment.splitlines():
            f.write(f"# {line}\n")
        for row in ker:
            f.write(" ".join(f"{v:.6e}" for v in row) + "\n")


def write_summary(path, summ):
    """Write a JSON summary, creating parent directories if needed."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as f:
        json.dump(summ, f, indent=1, sort_keys=True)


def _hat(centres, n):
    """Bilinear weights on 0..n-1 of nodes at ``centres`` (ascending), flat beyond the end nodes; they sum to 1."""
    x = np.arange(n, dtype=float)
    w = np.zeros((len(centres), n))
    for i, c in enumerate(centres):
        if i > 0:
            lo = centres[i - 1]
            m = (x >= lo) & (x <= c)
            w[i, m] = (x[m] - lo) / (c - lo)
        else:
            w[i, x <= c] = 1.0
        if i < len(centres) - 1:
            hi = centres[i + 1]
            m = (x > c) & (x < hi)
            w[i, m] = (hi - x[m]) / (hi - c)
        else:
            w[i, x > c] = 1.0
    return w


def detection_image(img, weight, grid, size=15):
    """The tile cross-correlated with the local coadd PSF.

    The coadd PSF at each grid point (``coadd_psf_grid``; points no exposure
    covers take the tile mean) is cut to ``size`` and normalised; the output
    at a pixel is the bilinear blend, over the four nearest grid points, of
    the image cross-correlated with their PSFs, which is the image
    cross-correlated with the bilinearly interpolated PSF. Zero-weight pixels
    enter as 0 (SExtractor masks them through the weight map in any case).

    Parameters
    ----------
    img, weight : numpy.ndarray
        Tile image and weight, (ny, nx)
    grid : dict
        Output of :func:`coadd_psf_grid` on a regular lattice
    size : int
        Kernel side, odd

    Returns
    -------
    numpy.ndarray
        float32 detection image, (ny, nx)
    """
    from scipy.signal import fftconvolve

    ny, nx = img.shape
    xs, ys = np.unique(grid["x"]), np.unique(grid["y"])
    psf = grid["psf"].copy()
    ok = grid["n_exp"] > 0
    mean = np.nanmean(psf[ok], axis=0)
    psf[~ok] = mean
    c, h = psf.shape[1] // 2, size // 2
    ker = psf[:, c - h:c + h + 1, c - h:c + h + 1]
    ker = ker / ker.sum(axis=(1, 2))[:, None, None]
    wx, wy = _hat(xs, nx), _hat(ys, ny)
    src = np.where(weight > 0, img, 0.0).astype(np.float64)
    out = np.zeros((ny, nx))
    for k in range(len(grid["x"])):
        i = np.searchsorted(xs, grid["x"][k])
        j = np.searchsorted(ys, grid["y"][k])
        cols = np.nonzero(wx[i])[0]
        rows = np.nonzero(wy[j])[0]
        x0, x1 = cols[0], cols[-1] + 1
        y0, y1 = rows[0], rows[-1] + 1
        bx0, by0 = max(x0 - h, 0), max(y0 - h, 0)
        bx1, by1 = min(x1 + h, nx), min(y1 + h, ny)
        blk = fftconvolve(src[by0:by1, bx0:bx1], ker[k][::-1, ::-1], mode="same")
        blk = blk[y0 - by0:y1 - by0, x0 - bx0:x1 - bx0]
        out[y0:y1, x0:x1] += blk * wy[j, y0:y1][:, None] * wx[i, x0:x1][None, :]
    return out.astype(np.float32)
