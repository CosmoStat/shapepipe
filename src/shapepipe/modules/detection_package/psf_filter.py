"""FILTER MADE FROM THE COADD'S PSF.

The coadd cross-correlated with its local PSF (:func:`psf_filtered`) decides
which objects of a tile exist (:mod:`~shapepipe.modules.detection_package.choice`),
while a round Gaussian (``KERNEL_FILE``) draws their outlines and splits
blends.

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
from astropy.wcs.wcs import InvalidCoordinateError
from scipy import ndimage
from scipy.fft import irfft2, next_fast_len, rfft2
from scipy.optimize import nnls

from shapepipe.modules.detection_package.epochs import ccd_candidate_mask
from shapepipe.modules.ngmix_package.exposures import WING_SIZE, with_wing
from shapepipe.modules.psfex_interp_package.psfex_interp import evaluate_psfex
from shapepipe.utilities import threads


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
                        fscale=float(hd.get("FSCALE", 1.0)),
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


def _to_tile_grid_flux(stamp, j_ccd, j_tile, size):
    """Resample a centred CCD-pixel stamp onto a centred tile-pixel grid,
    preserving flux per unit sky area through ``|det(inv(j_ccd) @ j_tile)|``."""
    a = np.linalg.solve(j_ccd, j_tile)          # tile offsets -> CCD offsets
    c_out = (size - 1) / 2.0
    c_in = (np.array(stamp.shape) - 1) / 2.0
    iy, ix = np.mgrid[0:size, 0:size].astype(float)
    dt = np.stack([ix - c_out, iy - c_out])     # (x, y) tile offsets
    dc = np.tensordot(a, dt, axes=(1, 0))       # (x, y) CCD offsets
    coords = np.stack([dc[1] + c_in[0], dc[0] + c_in[1]])
    out = ndimage.map_coordinates(stamp, coords, order=3, mode="constant")
    return out * abs(np.linalg.det(a))


def to_tile_grid(stamp, j_ccd, j_tile, size):
    """Resample a centred CCD-pixel stamp onto a centred tile-pixel grid.

    A tile-pixel offset d_t maps to the CCD-pixel offset
    inv(j_ccd) @ j_tile @ d_t; the stamp is sampled there (cubic spline)
    and renormalised to unit sum.
    """
    out = _to_tile_grid_flux(stamp, j_ccd, j_tile, size)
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


def tile_filtered(image, weight, wcs, ccds, **gates):
    """A tile's PSF-filtered image and mean PSF.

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
        ``star_thresh`` and ``chi2_thresh`` of :func:`coadd_psf_grid`

    Returns
    -------
    filtered : numpy.ndarray
        The tile cross-correlated with its local coadd PSF
    mean : numpy.ndarray
        The tile's mean PSF
    """
    grid = coadd_psf_grid(wcs, image.shape, ccds, **gates)
    covered = grid["n_exp"] > 0
    if not covered.any():
        raise ValueError("no accepted PSF model covers the tile")
    mean = grid["psf"][covered].mean(axis=0)
    mean /= mean.sum()
    return psf_filtered(image, weight, grid), mean


def _ccd_bounds(c, ccd_size):
    """Return ``(xlo, xhi, ylo, yhi)`` bounds in 0-based CCD pixels."""
    if ccd_size is not None:
        return (
            float(ccd_size[0]),
            float(ccd_size[1]),
            float(ccd_size[2]),
            float(ccd_size[3]),
        )
    cny, cnx = c["shape"]
    return 0.0, float(cnx - 1), 0.0, float(cny - 1)


def solve_coadd_exposure_weights(
    tile_wcs,
    tile_weight,
    ccds,
    ccd_size=None,
    n_grid=128,
):
    """Recover each exposure's additive SWarp coadd weight from ``tile_weight``.

    Samples positive coadd weights on an ``n_grid x n_grid`` lattice, groups
    points by their unique covering-exposure subset, and solves weighted
    non-negative least squares ``sum_{e in m} w_e = median(W_coadd | m)`` with
    a weak ridge toward ``1 / FSCALE`` to split collinear footprints. Falls
    back to ``1 / FSCALE`` when ``tile_weight`` is ``None`` or empty.

    Returns
    -------
    tuple of (dict, dict)
        ``(weights_by_exp, info)`` mapping each exposure id to a positive
        weight and summarizing rank and relative median residual.
    """
    exps = list(dict.fromkeys(c["exp"] for c in ccds))
    exp_idx = {e: i for i, e in enumerate(exps)}
    n_exp = len(exps)
    if n_exp == 0:
        return {}, dict(n_regions=0, rank=0, n_exp=0, rel_resid=float("nan"))

    fscales_by_exp = [[] for _ in range(n_exp)]
    for c in ccds:
        fs = float(c.get("fscale", 1.0))
        if np.isfinite(fs) and fs > 0.0:
            fscales_by_exp[exp_idx[c["exp"]]].append(fs)
    fscales = np.array(
        [float(np.median(v)) if v else 1.0 for v in fscales_by_exp],
        dtype=np.float64,
    )
    fallback = 1.0 / np.maximum(fscales, 1e-6)
    if tile_weight is None:
        return (
            {e: float(w) for e, w in zip(exps, fallback)},
            dict(n_regions=0, rank=0, n_exp=n_exp, rel_resid=float("nan")),
        )

    ny, nx = tile_weight.shape
    mx = min(100.0, 0.05 * nx)
    my = min(100.0, 0.05 * ny)
    gx = np.linspace(mx, max(mx, nx - 1.0 - mx), min(n_grid, max(16, nx // 2)))
    gy = np.linspace(my, max(my, ny - 1.0 - my), min(n_grid, max(16, ny // 2)))
    X, Y = [a.ravel() for a in np.meshgrid(gx, gy)]
    ix, iy = np.rint(X).astype(int), np.rint(Y).astype(int)
    w_pix = np.asarray(tile_weight[iy, ix], dtype=np.float64)
    pos = np.isfinite(w_pix) & (w_pix > 0.0)
    if not np.any(pos):
        return (
            {e: float(w) for e, w in zip(exps, fallback)},
            dict(n_regions=0, rank=0, n_exp=n_exp, rel_resid=float("nan")),
        )
    X, Y, w_pix = X[pos], Y[pos], w_pix[pos]
    ra, dec = tile_wcs.all_pix2world(X, Y, 0)
    trig = (np.radians(ra), np.sin(np.radians(dec)), np.cos(np.radians(dec)))

    cov = np.zeros((len(X), n_exp), dtype=np.bool_)
    near_edge = np.zeros(len(X), dtype=np.bool_)
    for c in ccds:
        ei = exp_idx[c["exp"]]
        xlo, xhi, ylo, yhi = _ccd_bounds(c, ccd_size)
        pad = min(5.0, 0.02 * min(xhi - xlo, yhi - ylo))
        near = np.flatnonzero(
            ccd_candidate_mask(c["wcs"], ra, dec, [xlo, xhi, ylo, yhi], _trig=trig)
        )
        if len(near) == 0:
            continue
        try:
            px, py = c["wcs"].all_world2pix(ra[near], dec[near], 0, quiet=True)
        except InvalidCoordinateError:
            continue
        inside_in = (
            (px >= xlo + pad)
            & (px <= xhi - pad)
            & (py >= ylo + pad)
            & (py <= yhi - pad)
        )
        inside_out = (
            (px >= xlo - pad)
            & (px <= xhi + pad)
            & (py >= ylo - pad)
            & (py <= yhi + pad)
        )
        if inside_in.any():
            cov[near[inside_in], ei] = True
        edge = inside_out & (~inside_in)
        if edge.any():
            near_edge[near[edge]] = True

    keep_pts = ~near_edge
    if np.any(keep_pts):
        cov = cov[keep_pts]
        w_pix = w_pix[keep_pts]

    packed = np.packbits(cov, axis=1)
    _, first, inv, cnts = np.unique(
        packed, axis=0, return_index=True, return_inverse=True, return_counts=True
    )
    order = np.argsort(inv, kind="mergesort")
    starts = np.cumsum(np.concatenate(([0], cnts)))
    nonzero_mask = np.any(cov[first], axis=1)
    min_cnt = 10 if np.any(nonzero_mask & (cnts >= 10)) else 1

    rows_a, rows_y, rows_wt = [], [], []
    for g, (f_idx, cnt) in enumerate(zip(first, cnts)):
        if not nonzero_mask[g] or cnt < min_cnt:
            continue
        med_w = float(np.median(w_pix[order[starts[g] : starts[g + 1]]]))
        if not np.isfinite(med_w) or med_w <= 0.0:
            continue
        rows_a.append(cov[f_idx].astype(np.float64))
        rows_y.append(med_w)
        rows_wt.append(np.sqrt(float(cnt)))

    if not rows_a:
        return (
            {e: float(w) for e, w in zip(exps, fallback)},
            dict(n_regions=0, rank=0, n_exp=n_exp, rel_resid=float("nan")),
        )

    a_mat = np.asarray(rows_a, dtype=np.float64)
    y_vec = np.asarray(rows_y, dtype=np.float64)
    sw = np.asarray(rows_wt, dtype=np.float64)
    avg_w1 = float(np.median(y_vec / np.maximum(a_mat.sum(axis=1), 1.0)))
    prior = fallback * (avg_w1 / np.mean(fallback))
    lam = 1e-3 * float(np.median(sw))
    rw = sw
    for _ in range(4):
        a_aug = np.vstack([a_mat * rw[:, None], lam * np.eye(n_exp)])
        y_aug = np.concatenate([y_vec * rw, lam * prior])
        w_sol, _ = nnls(a_aug, y_aug)
        rel = np.abs(a_mat @ w_sol - y_vec) / np.maximum(y_vec, 1e-30)
        rw = sw / np.sqrt(1.0 + (rel / 0.02) ** 2)
    w_sol = np.where(w_sol > 1e-6 * avg_w1, w_sol, prior)
    pred = a_mat @ w_sol
    rel_resid = float(np.median(np.abs(pred - y_vec) / np.maximum(y_vec, 1e-30)))
    return (
        {e: float(w) for e, w in zip(exps, w_sol)},
        dict(
            n_regions=len(rows_a),
            rank=int(np.linalg.matrix_rank(a_mat)),
            n_exp=n_exp,
            rel_resid=rel_resid,
        ),
    )


def coadd_r_psfs(
    tile_wcs,
    tile_shape,
    tile_weight,
    ccds,
    x_pix,
    y_pix,
    *,
    ccd_size=None,
    size=41,
    n_cell=10,
    max_groups=480,
    wing=True,
):
    """Build the r-band coadd PSF at every object's place from exposure models.

    Objects are grouped by ``(covering_exposures, spatial_cell)`` so no group
    straddles an exposure seeing jump or CCD gap. Each group is evaluated at
    its medoid object (guaranteed to lie on every covering exposure's CCD),
    each covering CCD's fitted model is extended with
    :func:`~shapepipe.modules.ngmix_package.exposures.with_wing` so photometry
    and shapes share one PSF, resampled onto the tile grid preserving flux per
    unit sky area, and summed with the additive coadd weights from
    :func:`solve_coadd_exposure_weights`.

    Parameters
    ----------
    tile_wcs : astropy.wcs.WCS
        The tile's WCS.
    tile_shape : tuple of (int, int)
        ``(ny, nx)`` of the tile image.
    tile_weight : numpy.ndarray or None
        Coadd weight map for recovering SWarp exposure weights.
    ccds : list of dict
        Exposure CCD metadata from :func:`collect_ccds`.
    x_pix, y_pix : numpy.ndarray
        0-indexed tile pixel positions of all catalogue objects.
    ccd_size : sequence of 4 numbers, optional
        Active CCD bounds ``[xlo, xhi, ylo, yhi]`` matching ``epochs``.
    size : int, optional
        Odd PSF stamp side [pixels], default ``41``.
    n_cell : int, optional
        Spatial cells per side within each exposure subset, default ``10``
        (coarsened to ``5`` if a deep overlap exceeds ``max_groups``).
    max_groups : int, optional
        Target ceiling on PSF groups so pooled Tractor PSFs stay in one XLA
        bucket, default ``480``.
    wing : bool, optional
        Extend each exposure PSF with ``with_wing`` and record per-group
        ``wing_scale = 1 / f_in`` normalizing the ``size x size`` core to the
        full ``WING_SIZE x WING_SIZE`` winged PSF, default ``True``.

    Returns
    -------
    dict or None
        ``psf`` ``(C, size, size)`` float32 unit-sum stamps inside
        ``r < size // 2 + 0.5``, ``index`` ``(N,)`` int32 group per object,
        ``wing_scale`` ``(C,)`` float32 full-wing normalization per group,
        ``weights``, ``solve_info``, ``n_used_ccds``, ``n_groups``, ``n_cell``.
        Returns ``None`` if ``ccds`` or ``x_pix`` is empty or no model covers
        any object.
    """
    x_arr = np.asarray(x_pix, dtype=np.float64)
    y_arr = np.asarray(y_pix, dtype=np.float64)
    n_obj = len(x_arr)
    if n_obj == 0 or not ccds:
        return None

    exps = list(dict.fromkeys(c["exp"] for c in ccds))
    exp_idx = {e: i for i, e in enumerate(exps)}
    n_exp = len(exps)
    weights_by_exp, solve_info = solve_coadd_exposure_weights(
        tile_wcs, tile_weight, ccds, ccd_size=ccd_size
    )

    finite = np.isfinite(x_arr) & np.isfinite(y_arr)
    ra = np.full(n_obj, np.nan, dtype=np.float64)
    dec = np.full(n_obj, np.nan, dtype=np.float64)
    if np.any(finite):
        ra[finite], dec[finite] = tile_wcs.all_pix2world(
            x_arr[finite], y_arr[finite], 0
        )
    fin_idx = np.flatnonzero(finite)
    ra_f, dec_f = ra[fin_idx], dec[fin_idx]
    trig = (
        np.radians(ra_f),
        np.sin(np.radians(dec_f)),
        np.cos(np.radians(dec_f)),
    )

    cov = np.zeros((n_obj, n_exp), dtype=np.bool_)
    ccd_of = np.full((n_obj, n_exp), -1, dtype=np.int32)
    for ci, c in enumerate(ccds):
        if len(fin_idx) == 0:
            break
        ei = exp_idx[c["exp"]]
        xlo, xhi, ylo, yhi = _ccd_bounds(c, ccd_size)
        near_f = np.flatnonzero(
            ccd_candidate_mask(
                c["wcs"], ra_f, dec_f, [xlo, xhi, ylo, yhi], _trig=trig
            )
        )
        if len(near_f) == 0:
            continue
        try:
            px, py = c["wcs"].all_world2pix(
                ra_f[near_f], dec_f[near_f], 0, quiet=True
            )
        except InvalidCoordinateError:
            continue
        on = (px > xlo) & (px < xhi) & (py > ylo) & (py < yhi)
        if on.any():
            hit = fin_idx[near_f[on]]
            cov[hit, ei] = True
            ccd_of[hit, ei] = ci

    ny, nx = tile_shape
    packed_cov = np.packbits(cov, axis=1)

    def _group(nc):
        cx = np.where(
            finite,
            np.clip((np.nan_to_num(x_arr) / nx * nc).astype(np.int32), 0, nc - 1),
            0,
        )
        cy = np.where(
            finite,
            np.clip((np.nan_to_num(y_arr) / ny * nc).astype(np.int32), 0, nc - 1),
            0,
        )
        cell = (cy * nc + cx).astype(np.uint16)
        key = np.hstack([packed_cov, cell.view(np.uint8).reshape(n_obj, 2)])
        _, inv_g, cnt_g = np.unique(
            key, axis=0, return_inverse=True, return_counts=True
        )
        return inv_g, cnt_g

    n_cell_used = int(n_cell)
    inv, cnts = _group(n_cell_used)
    if len(cnts) > max_groups and n_cell_used > 5:
        n_cell_used = 5
        inv, cnts = _group(n_cell_used)
    n_eval = len(cnts)

    # Medoid object per group: guaranteed to lie on every covering CCD of its
    # exposure subset (never lands inside a CCD gap on non-convex regions).
    order = np.argsort(inv, kind="mergesort")
    starts = np.cumsum(np.concatenate(([0], cnts)))
    medoids = np.empty(n_eval, dtype=np.int64)
    for g in range(n_eval):
        members = order[starts[g] : starts[g + 1]]
        fm = members[finite[members]]
        if len(fm) == 0:
            medoids[g] = members[0]
        elif len(fm) == 1:
            medoids[g] = fm[0]
        else:
            mx = float(np.median(x_arr[fm]))
            my = float(np.median(y_arr[fm]))
            medoids[g] = fm[np.argmin((x_arr[fm] - mx) ** 2 + (y_arr[fm] - my) ** 2)]

    eval_x = x_arr[medoids]
    eval_y = y_arr[medoids]
    eval_ra = ra[medoids]
    eval_dec = dec[medoids]
    eval_ccd = ccd_of[medoids]
    eval_fin = finite[medoids]

    jt_all = np.zeros((n_eval, 2, 2), dtype=np.float64)
    if np.any(eval_fin):
        jt_all[eval_fin] = jacobians_batch(
            tile_wcs, eval_x[eval_fin], eval_y[eval_fin]
        )

    psf_acc = np.zeros((n_eval, size, size), dtype=np.float64)
    wgt_sum = np.zeros(n_eval, dtype=np.float64)
    n_used_ccds = 0
    for ci, c in enumerate(ccds):
        ei = exp_idx[c["exp"]]
        g_idx = np.flatnonzero((eval_ccd[:, ei] == ci) & eval_fin)
        if len(g_idx) == 0:
            continue
        try:
            cx, cy = c["wcs"].all_world2pix(
                eval_ra[g_idx], eval_dec[g_idx], 0, quiet=True
            )
        except InvalidCoordinateError:
            continue
        # Every CCD whose photons are in the coadd enters the coadd PSF.
        stamps = evaluate_psfex(
            c["psf_path"],
            np.column_stack([cx + 1.0, cy + 1.0]),
            star_thresh=1,
            chi2_thresh=np.inf,
            reserve_verdict=False,
        )
        if not isinstance(stamps, np.ndarray):
            continue
        n_used_ccds += 1
        if wing:
            stamps = with_wing(stamps, None, WING_SIZE)
            # Crop with margin around size x size before spline resampling;
            # unit-sum normalization over WING_SIZE x WING_SIZE is preserved.
            crop = min(stamps.shape[-1], size + 20)
            if crop % 2 == 0:
                crop = min(stamps.shape[-1], crop + 1)
            pad = (stamps.shape[-1] - crop) // 2
            if pad > 0:
                stamps = stamps[:, pad:-pad, pad:-pad]
        else:
            stamps = stamps / np.maximum(
                stamps.sum(axis=(1, 2), keepdims=True), 1e-30
            )
        jc_all = jacobians_batch(c["wcs"], cx, cy)
        wt = float(weights_by_exp[c["exp"]])
        for k, g in enumerate(g_idx):
            p_tile = _to_tile_grid_flux(stamps[k], jc_all[k], jt_all[g], size)
            psf_acc[g] += wt * p_tile
            wgt_sum[g] += wt

    ok = wgt_sum > 0.0
    if not np.any(ok):
        return None
    psf_acc[ok] /= wgt_sum[ok, None, None]
    if (~ok).any():
        psf_acc[~ok] = psf_acc[ok].mean(axis=0)

    half = size // 2
    yy, xx = np.mgrid[-half : half + 1, -half : half + 1]
    rr = np.hypot(xx, yy)
    psf_acc[:, rr >= half + 0.5] = 0.0

    f_in = psf_acc.sum(axis=(1, 2))
    good_f = np.isfinite(f_in) & (f_in > 0.0)
    if not np.any(good_f):
        return None
    if (~good_f).any():
        mean_p = psf_acc[good_f].mean(axis=0)
        psf_acc[~good_f] = mean_p
        f_in[~good_f] = float(mean_p.sum())

    psf_norm = (psf_acc / f_in[:, None, None]).astype(np.float32)
    wing_scale = (
        (1.0 / f_in).astype(np.float32)
        if wing
        else np.ones(n_eval, dtype=np.float32)
    )
    return dict(
        psf=psf_norm,
        index=inv.astype(np.int32),
        wing_scale=wing_scale,
        weights=weights_by_exp,
        solve_info=solve_info,
        n_used_ccds=n_used_ccds,
        n_groups=n_eval,
        n_cell=n_cell_used,
    )
