"""FILTERS MADE FROM THE COADD'S PSF.

A tile is detected through two filters, both made from the PSF models of its
exposures:

* its *PSF-filtered image* (:func:`psf_filtered`), the tile cross-correlated
  with its local PSF, decides which objects exist
  (:mod:`~shapepipe.modules.detection_package.choice`). Where a noise
  fluctuation passes the threshold through a filter F, its expected excess has
  F's shape. Near the limit a detected object carries that excess on top of its
  PSF-convolved light: with a round F and an elliptical PSF it deconvolves
  anti-aligned with the PSF. A filter with the PSF's anisotropy leaves no such
  bias.
* a Gaussian *stretched across the PSF* (:func:`counter_kernel`) draws the
  outlines and splits the blends. Through a round filter, close pairs lying
  along the PSF's major axis merge more often than pairs across it.

The coadd PSF at a tile position is the unweighted mean of the exposures' PSFs
there, each evaluated at the position's CCD pixel by :func:`evaluate_psfex`,
with the acceptance gates of the shape fit, and resampled onto the tile's pixels
through the local Jacobian of the two WCSs, which carries the CCD's flip and
rotation relative to the tile.

Array convention: ``kernel[iy, ix]`` with ``iy`` increasing with tile ``y``.
"""

import os
from concurrent.futures import ThreadPoolExecutor

import galsim
import numpy as np
from astropy.io import fits
from scipy import ndimage
from scipy.fft import irfft2, next_fast_len, rfft2
from scipy.signal import fftconvolve

from shapepipe.modules.detection_package.epochs import ccd_candidate_mask
from shapepipe.modules.psfex_interp_package.psfex_interp import evaluate_psfex
from shapepipe.utilities import threads

# Sigma [pixels] of the round detection filter, gauss_3.0_7x7.conv.
SIGMA_REF = 3.0 / (2.0 * np.sqrt(2.0 * np.log(2.0)))


def collect_ccds(headers_path, exp_ids, psf_dirs, pattern):
    """Collect exposure CCD metadata and PSFEx paths for one tile."""
    from shapepipe.pipeline.sqlite_store import ImmutableSqliteDict

    store = ImmutableSqliteDict(headers_path)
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
                out.append(
                    dict(
                        exp=exp,
                        ccd=ccd,
                        wcs=h["WCS"],
                        psf_path=path,
                        shape=(int(hd["NAXIS2"]), int(hd["NAXIS1"])),
                    )
                )
    finally:
        store.close()
    return out


def jacobians_batch(wcs, x, y, origin=0, h=1.0):
    """Vectorised ``d(ra cos dec, dec)/d(x, y)`` for arrays ``x, y``."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(x)
    px = np.concatenate([x, x + h, x])
    py = np.concatenate([y, y, y + h])
    ra, dec = wcs.all_pix2world(px, py, origin)
    ra0, rax, ray = ra[:n], ra[n:2 * n], ra[2 * n:]
    dec0, decx, decy = dec[:n], dec[n:2 * n], dec[2 * n:]
    cosd = np.cos(np.deg2rad(dec0))
    drax = ((rax - ra0 + 180.0) % 360.0 - 180.0) * cosd / h
    dray = ((ray - ra0 + 180.0) % 360.0 - 180.0) * cosd / h
    out = np.empty((n, 2, 2), dtype=float)
    out[:, 0, 0] = drax
    out[:, 0, 1] = dray
    out[:, 1, 0] = (decx - dec0) / h
    out[:, 1, 1] = (decy - dec0) / h
    return out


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
    star_thresh=22,
    chi2_thresh=2.0,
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
        CCD), ``shape`` (ny, nx) and ``psf_path`` (path to ``.psf`` file)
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
        over covering exposures (NaN where none), ``n_exp`` per point and
        ``n_ccd_models``
    """
    ny, nx = tile_shape
    gx = (np.arange(n_grid) + 0.5) * nx / n_grid
    gy = (np.arange(n_grid) + 0.5) * ny / n_grid
    X, Y = [a.ravel() for a in np.meshgrid(gx, gy)]
    ra, dec = tile_wcs.all_pix2world(X, Y, 0)
    jt_all = jacobians_batch(tile_wcs, X, Y)
    acc = np.zeros((len(X), size, size))
    nexp = {}
    n_ccd_models = 0
    for c in ccds:
        cny, cnx = c["shape"]
        # Far from the CCD its WCS has no inverse.
        near = np.flatnonzero(ccd_candidate_mask(c["wcs"], ra, dec, [0, cnx, 0, cny]))
        if len(near) == 0:
            continue
        cx, cy = c["wcs"].all_world2pix(ra[near], dec[near], 0, quiet=True)
        inside = (cx > 0) & (cx < cnx - 1) & (cy > 0) & (cy < cny - 1)
        if not inside.any():
            continue
        idx, cx, cy = near[inside], cx[inside], cy[inside]
        # evaluate_psfex takes 1-indexed CCD positions (as SExtractor XWIN_IMAGE)
        stamps = evaluate_psfex(
            c["psf_path"],
            np.column_stack([cx + 1.0, cy + 1.0]),
            star_thresh=star_thresh,
            chi2_thresh=chi2_thresh,
            default_colour=default_colour,
            reserve_verdict=reserve_verdict,
        )
        if not isinstance(stamps, np.ndarray):
            continue
        n_ccd_models += 1
        jc_all = jacobians_batch(c["wcs"], cx, cy)
        for k, i in enumerate(idx):
            acc[i] += to_tile_grid(stamps[k], jc_all[k], jt_all[i], size)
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
    )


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


def _cell_spans(centres, n):
    """Partition ``0..n-1`` into disjoint intervals sharing active hat nodes.

    Each entry is ``(start, stop, node_indices)`` where ``node_indices`` has
    length 1 on the boundary spans and length 2 on every interior span.
    """
    m = len(centres)
    if m == 1:
        return [(0, n, (0,))]
    # Match _hat's exact inequalities: x <= c[0] -> {0}; c[i] < x <= c[i+1] -> {i, i+1};
    # x > c[-1] -> {m-1}.
    cuts = [int(np.floor(c)) + 1 for c in centres]
    spans = []
    prev = 0
    for idx, cut in enumerate(cuts):
        stop = max(prev, min(cut, n))
        if stop > prev:
            nodes = (0,) if idx == 0 else (idx - 1, idx)
            spans.append((prev, stop, nodes))
            prev = stop
    if prev < n:
        spans.append((prev, n, (m - 1,)))
    return spans


def _extract_padded_cell(src, r0, r1, c0, c1, h, fy, fx):
    """Copy ``src[r0-h:r1+h, c0-h:c1+h]`` into a zero-padded ``(fy, fx)`` float32 buffer."""
    ny, nx = src.shape
    buf = np.zeros((fy, fx), dtype=np.float32)
    sy0, sy1 = max(r0 - h, 0), min(r1 + h, ny)
    sx0, sx1 = max(c0 - h, 0), min(c1 + h, nx)
    dy0 = sy0 - (r0 - h)
    dx0 = sx0 - (c0 - h)
    buf[dy0:dy0 + (sy1 - sy0), dx0:dx0 + (sx1 - sx0)] = src[sy0:sy1, sx0:sx1]
    return buf


def psf_filtered(img, weight, grid, size=15):
    """The tile cross-correlated with the local coadd PSF.

    The coadd PSF at each grid point (``coadd_psf_grid``; points no exposure
    covers take the tile mean) is cut to ``size`` and normalised; the output
    at a pixel is the bilinear blend, over the four nearest grid points, of
    the image cross-correlated with their PSFs, which is the image
    cross-correlated with the bilinearly interpolated PSF. Zero-weight pixels
    enter as 0. Each cell between grid points takes one forward FFT.

    Parameters
    ----------
    img, weight : numpy.ndarray
        Tile image and weight, ``(ny, nx)``
    grid : dict
        Output of :func:`coadd_psf_grid` on a regular lattice
    size : int
        Kernel side, odd

    Returns
    -------
    numpy.ndarray
        float32 image, ``(ny, nx)``
    """
    ny, nx = img.shape
    xs, ys = np.unique(grid["x"]), np.unique(grid["y"])
    psf = np.asarray(grid["psf"], dtype=np.float32).copy()
    ok = grid["n_exp"] > 0
    psf[~ok] = np.nanmean(psf[ok], axis=0)
    c, h = psf.shape[1] // 2, size // 2
    ker = psf[:, c - h:c + h + 1, c - h:c + h + 1]
    ker = ker / ker.sum(axis=(1, 2), keepdims=True)
    ker_flip = np.empty((len(ys), len(xs), size, size), dtype=np.float32)
    ker_flip[np.searchsorted(ys, grid["y"]), np.searchsorted(xs, grid["x"])] = (
        ker[:, ::-1, ::-1]
    )
    wx = _hat(xs, nx).astype(np.float32)
    wy = _hat(ys, ny).astype(np.float32)
    src = np.where((weight > 0) & np.isfinite(img), img, 0).astype(np.float32)

    # The kernels' transforms, one per shape of cell.
    ker_fft = {}
    cells = []
    for r0, r1, j_nodes in _cell_spans(ys, ny):
        fy = next_fast_len((r1 - r0) + 2 * h + size - 1, real=True)
        for c0, c1, i_nodes in _cell_spans(xs, nx):
            fx = next_fast_len((c1 - c0) + 2 * h + size - 1, real=True)
            if (fy, fx) not in ker_fft:
                ker_fft[fy, fx] = rfft2(ker_flip, s=(fy, fx), axes=(-2, -1))
            cells.append((r0, r1, j_nodes, c0, c1, i_nodes, fy, fx))

    out = np.empty((ny, nx), dtype=np.float32)

    def fill(cell):
        r0, r1, j_nodes, c0, c1, i_nodes, fy, fx = cell
        rh, cw = r1 - r0, c1 - c0
        f_src = rfft2(_extract_padded_cell(src, r0, r1, c0, c1, h, fy, fx))
        acc = np.zeros((rh, cw), dtype=np.float32)
        for j in j_nodes:
            for i in i_nodes:
                conv = irfft2(f_src * ker_fft[fy, fx][j, i], s=(fy, fx))
                acc += (
                    conv[2 * h:2 * h + rh, 2 * h:2 * h + cw]
                    * wy[j, r0:r1][:, None]
                    * wx[i, c0:c1][None, :]
                )
        out[r0:r1, c0:c1] = acc

    with ThreadPoolExecutor(threads.claimed()) as pool:
        list(pool.map(fill, cells))
    return out


def _gaussian(size, d1, d2):
    """Gaussian of covariance ``[[a - d1, -d2], [-d2, a + d1]]``, whose
    determinant is ``SIGMA_REF**4``."""
    s4 = SIGMA_REF**4
    a = np.sqrt(s4 + d1 * d1 + d2 * d2)
    yy, xx = np.mgrid[:size, :size] - 0.5 * (size - 1)
    q = ((a + d1) * xx * xx + 2.0 * d2 * xx * yy + (a - d1) * yy * yy) / s4
    ker = np.exp(-0.5 * q)
    return ker / ker.sum()


def counter_kernel(psf, strength=0.6, size=15, max_iter=12, tol=1e-4):
    """Gaussian filter stretched across ``psf``.

    The stretch that makes ``psf * filter`` round is found by iteration, and the
    filter takes ``strength`` of it. At 0.6 close pairs merge equally in all
    directions; at 1 the filtered PSF is round. Its determinant is that of the
    round filter of sigma :data:`SIGMA_REF`, so the noise it leaves is within
    1.5% of that filter's.
    """
    g1, g2, sigma = moments(psf)
    scale = 2 * sigma**2 / (1 - min(g1**2 + g2**2, 0.25))
    d1, d2 = scale * g1, scale * g2
    # Longest stretch that stays well inside the stamp.
    cap = 3 * SIGMA_REF**2
    for _ in range(max_iter):
        shrink = min(1, cap / max(np.hypot(d1, d2), 1e-30))
        d1, d2 = shrink * d1, shrink * d2
        g1, g2, sigma = moments(
            fftconvolve(psf, _gaussian(size, d1, d2), mode="full")
        )
        if np.hypot(g1, g2) < tol:
            break
        # Damped a little for the PSF's wings.
        d1 += 1.6 * sigma**2 * g1
        d2 += 1.6 * sigma**2 * g2
    return _gaussian(size, strength * d1, strength * d2)


def tile_filters(image, weight, wcs, ccds, **gates):
    """The filter of a tile's outlines, and its PSF-filtered image.

    @sc [decision:detection.detection_kernel]

    Parameters
    ----------
    image, weight : numpy.ndarray
        The tile
    wcs : astropy.wcs.WCS
        Its WCS
    ccds : list of dict
        The exposures' CCDs (:func:`collect_ccds`)
    gates
        ``star_thresh``, ``chi2_thresh`` and ``default_colour`` of
        :func:`coadd_psf_grid`

    Returns
    -------
    kernel, filtered : numpy.ndarray
    mean : numpy.ndarray
        The tile's mean PSF
    """
    grid = coadd_psf_grid(wcs, image.shape, ccds, **gates)
    covered = grid["n_exp"] > 0
    if not covered.any():
        raise ValueError("no accepted PSF model covers the tile")
    mean = grid["psf"][covered].mean(axis=0)
    mean /= mean.sum()
    return counter_kernel(mean), psf_filtered(image, weight, grid), mean
