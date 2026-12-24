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
from concurrent.futures import ThreadPoolExecutor

import galsim
import numpy as np
from astropy.io import fits
from scipy import ndimage
from scipy.fft import irfft2, next_fast_len, rfft2

from shapepipe.modules.psfex_interp_package.psfex_interp import evaluate_psfex

KINDS = ("coadd_psf", "gauss3_psf_e", "coadd_psf_map")
DETECT_BACKENDS = ("auto", "gpu", "cpu")
_JAX_DETECT_CELL_FN: dict[tuple, object] = {}

# Shape-path PSFEx acceptance gates (match config_tile_PiViVi_psfex.ini).
DEFAULT_STAR_THRESH = 22
DEFAULT_CHI2_THRESH = 2.0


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
    jt_all = jacobians_batch(tile_wcs, X, Y)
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
        jc_all = jacobians_batch(c["wcs"], cx[idx], cy[idx])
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


def _has_jax_gpu():
    if os.environ.get("JAX_PLATFORMS", "").strip().lower() == "cpu":
        return False
    try:
        os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
        import jax

        return any(d.platform == "gpu" for d in jax.devices())
    except Exception:
        return False


def _resolve_detect_backend(backend):
    """Resolve ``backend`` in ``{'auto', 'gpu', 'cpu'}``.

    ``auto`` selects ``cpu`` because per-cell float32 FFT cross-correlation is
    host/PCIe bandwidth-bound and runs faster on 4 CPU cores with zero GPU
    cost; explicit ``gpu`` runs on JAX GPU and raises if none is visible.
    """
    mode = str(backend or "auto").strip().lower()
    if mode not in DETECT_BACKENDS:
        raise ValueError(
            f"Unknown detect_kernel backend {backend!r}; expected {DETECT_BACKENDS}"
        )
    if mode == "auto":
        return "cpu"
    if mode == "gpu" and not _has_jax_gpu():
        raise RuntimeError(
            "detect_kernel backend='gpu' requested, but no JAX GPU device is visible"
        )
    return mode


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


def _detection_image_jax(
    src, ker_grid, wx, wy, row_spans, col_spans, h, platform="gpu"
):
    """Exact per-cell float32 FFT cross-correlation on a JAX device."""
    import jax
    import jax.numpy as jnp
    from shapepipe.utilities import threads

    if platform == "cpu" or jax.config.jax_platforms == "cpu":
        threads.start_jax_on_cpu()
    dev = jax.devices(platform)[0]
    ny, nx = src.shape
    max_rh = max(r1 - r0 for r0, r1, _ in row_spans)
    max_cw = max(c1 - c0 for c0, c1, _ in col_spans)
    size = 2 * h + 1
    fy = next_fast_len(max_rh + 2 * h + size - 1, real=True)
    fx = next_fast_len(max_cw + 2 * h + size - 1, real=True)

    # Transfer compact (Gy, Gx, size, size) kernels (~230 KB) and zero-pad FFT on GPU.
    ker_small = jax.device_put(
        jnp.asarray(ker_grid[:, :, ::-1, ::-1], dtype=jnp.float32), dev
    )
    ker_f = jnp.fft.rfft2(ker_small, s=(fy, fx))

    ckey = (str(dev), fy, fx, max_rh, max_cw, h)
    if ckey not in _JAX_DETECT_CELL_FN:

        def _batch_cells(src_b, ker_f_all, j0, j1, i0, i1, wy0, wy1, wx0, wx1):
            # src_b: (B, fy, fx), weights: (B, max_rh), (B, max_cw)
            f_src = jnp.fft.rfft2(src_b)
            # 4 corner kernels per cell (duplicated on border cells with zero weight)
            k00 = ker_f_all[j0, i0]
            k01 = ker_f_all[j0, i1]
            k10 = ker_f_all[j1, i0]
            k11 = ker_f_all[j1, i1]
            s = (fy, fx)
            sl_y = slice(2 * h, 2 * h + max_rh)
            sl_x = slice(2 * h, 2 * h + max_cw)
            c00 = jnp.fft.irfft2(f_src * k00, s=s)[:, sl_y, sl_x]
            c01 = jnp.fft.irfft2(f_src * k01, s=s)[:, sl_y, sl_x]
            c10 = jnp.fft.irfft2(f_src * k10, s=s)[:, sl_y, sl_x]
            c11 = jnp.fft.irfft2(f_src * k11, s=s)[:, sl_y, sl_x]
            return (
                c00 * (wy0[:, :, None] * wx0[:, None, :])
                + c01 * (wy0[:, :, None] * wx1[:, None, :])
                + c10 * (wy1[:, :, None] * wx0[:, None, :])
                + c11 * (wy1[:, :, None] * wx1[:, None, :])
            )

        _JAX_DETECT_CELL_FN[ckey] = jax.jit(_batch_cells)

    fn = _JAX_DETECT_CELL_FN[ckey]
    out = np.empty((ny, nx), dtype=np.float32)

    # Stream one row of cells (~17 cells) per GPU call to keep VRAM < 150 MB.
    for r0, r1, j_nodes in row_spans:
        rh = r1 - r0
        nc = len(col_spans)
        src_b = np.zeros((nc, fy, fx), dtype=np.float32)
        j0_a = np.full(nc, j_nodes[0], dtype=np.int32)
        j1_a = np.full(nc, j_nodes[-1], dtype=np.int32)
        i0_a = np.empty(nc, dtype=np.int32)
        i1_a = np.empty(nc, dtype=np.int32)
        wy0_a = np.zeros((nc, max_rh), dtype=np.float32)
        wy1_a = np.zeros((nc, max_rh), dtype=np.float32)
        wx0_a = np.zeros((nc, max_cw), dtype=np.float32)
        wx1_a = np.zeros((nc, max_cw), dtype=np.float32)

        wy0_row = wy[j_nodes[0], r0:r1].astype(np.float32)
        wy1_row = (
            wy[j_nodes[1], r0:r1].astype(np.float32)
            if len(j_nodes) == 2
            else np.zeros(rh, dtype=np.float32)
        )
        wy0_a[:, :rh] = wy0_row
        wy1_a[:, :rh] = wy1_row

        for ci, (c0, c1, i_nodes) in enumerate(col_spans):
            cw = c1 - c0
            src_b[ci] = _extract_padded_cell(src, r0, r1, c0, c1, h, fy, fx)
            i0_a[ci] = i_nodes[0]
            i1_a[ci] = i_nodes[-1]
            wx0_a[ci, :cw] = wx[i_nodes[0], c0:c1].astype(np.float32)
            if len(i_nodes) == 2:
                wx1_a[ci, :cw] = wx[i_nodes[1], c0:c1].astype(np.float32)

        res = np.asarray(
            fn(
                jax.device_put(src_b, dev),
                ker_f,
                jax.device_put(j0_a, dev),
                jax.device_put(j1_a, dev),
                jax.device_put(i0_a, dev),
                jax.device_put(i1_a, dev),
                jax.device_put(wy0_a, dev),
                jax.device_put(wy1_a, dev),
                jax.device_put(wx0_a, dev),
                jax.device_put(wx1_a, dev),
            )
        )
        for ci, (c0, c1, _) in enumerate(col_spans):
            out[r0:r1, c0:c1] = res[ci, :rh, :c1 - c0]
    return out


def detection_image(
    img,
    weight,
    grid,
    size=15,
    *,
    backend="auto",
    n_workers=1,
    inplace=False,
):
    """The tile cross-correlated with the local coadd PSF.

    The coadd PSF at each grid point (``coadd_psf_grid``; points no exposure
    covers take the tile mean) is cut to ``size`` and normalised; the output
    at a pixel is the bilinear blend, over the four nearest grid points, of
    the image cross-correlated with their PSFs, which is the image
    cross-correlated with the bilinearly interpolated PSF. Zero-weight pixels
    enter as 0 (SExtractor masks them through the weight map in any case).

    Evaluated on disjoint inter-node cells in float32 (1 forward FFT per cell
    instead of 4 overlapping node FFTs), supporting adaptive ``backend`` in
    ``{'auto', 'gpu', 'cpu'}``.

    Parameters
    ----------
    img, weight : numpy.ndarray
        Tile image and weight, ``(ny, nx)``. When ``weight`` is ``None``,
        ``img`` is assumed already masked (zeroed where weight <= 0).
    grid : dict
        Output of :func:`coadd_psf_grid` on a regular lattice
    size : int
        Kernel side, odd
    backend : {'auto', 'gpu', 'cpu'}, optional
        Compute backend (default ``'auto'``).
    n_workers : int, optional
        Worker threads on CPU (default ``1``).
    inplace : bool, optional
        If ``True`` and ``img`` is float32, mask zero-weight pixels in place
        to save a full-tile buffer copy.

    Returns
    -------
    numpy.ndarray
        float32 detection image, ``(ny, nx)``
    """
    ny, nx = img.shape
    xs, ys = np.unique(grid["x"]), np.unique(grid["y"])
    gx_n, gy_n = len(xs), len(ys)

    psf = np.asarray(grid["psf"], dtype=np.float32).copy()
    ok = grid["n_exp"] > 0
    mean = np.nanmean(psf[ok], axis=0)
    psf[~ok] = mean
    c, h = psf.shape[1] // 2, size // 2
    ker = psf[:, c - h:c + h + 1, c - h:c + h + 1]
    ker = ker / ker.sum(axis=(1, 2), keepdims=True)

    ker_grid = np.empty((gy_n, gx_n, size, size), dtype=np.float32)
    ix_k = np.searchsorted(xs, grid["x"])
    iy_k = np.searchsorted(ys, grid["y"])
    ker_grid[iy_k, ix_k] = ker

    wx = _hat(xs, nx).astype(np.float32)
    wy = _hat(ys, ny).astype(np.float32)
    row_spans = _cell_spans(ys, ny)
    col_spans = _cell_spans(xs, nx)

    if weight is None:
        src = np.asarray(img, dtype=np.float32)
    elif inplace and isinstance(img, np.ndarray) and img.dtype == np.float32:
        img[weight <= 0] = 0.0
        src = img
    else:
        src = np.where(weight > 0, img, 0.0).astype(np.float32)

    resolved = _resolve_detect_backend(backend)
    if resolved == "gpu":
        return _detection_image_jax(
            src, ker_grid, wx, wy, row_spans, col_spans, h
        )

    # Exact per-cell float32 pocketfft engine on CPU.
    # Cache kernel spectra per unique (fy, fx) shape (typically 1-4 shapes).
    ker_flip = ker_grid[:, :, ::-1, ::-1]
    ker_fft_cache: dict[tuple[int, int], np.ndarray] = {}

    def _get_ker_fft(fy, fx):
        key = (fy, fx)
        val = ker_fft_cache.get(key)
        if val is None:
            val = rfft2(ker_flip, s=(fy, fx), axes=(-2, -1))
            ker_fft_cache[key] = val
        return val

    # Pre-populate cache on main thread before parallel dispatch.
    cell_tasks = []
    for r0, r1, j_nodes in row_spans:
        fy = next_fast_len((r1 - r0) + 2 * h + size - 1, real=True)
        for c0, c1, i_nodes in col_spans:
            fx = next_fast_len((c1 - c0) + 2 * h + size - 1, real=True)
            _get_ker_fft(fy, fx)
            cell_tasks.append((r0, r1, j_nodes, c0, c1, i_nodes, fy, fx))

    out = np.empty((ny, nx), dtype=np.float32)

    def _run_cell(task):
        r0, r1, j_nodes, c0, c1, i_nodes, fy, fx = task
        rh, cw = r1 - r0, c1 - c0
        buf = _extract_padded_cell(src, r0, r1, c0, c1, h, fy, fx)
        f_src = rfft2(buf, workers=1)
        kf = ker_fft_cache[(fy, fx)]
        acc = np.zeros((rh, cw), dtype=np.float32)
        for j in j_nodes:
            wy_j = wy[j, r0:r1][:, None]
            for i in i_nodes:
                conv = irfft2(f_src * kf[j, i], s=(fy, fx), workers=1)
                acc += (
                    conv[2 * h:2 * h + rh, 2 * h:2 * h + cw]
                    * wy_j
                    * wx[i, c0:c1][None, :]
                )
        out[r0:r1, c0:c1] = acc

    if n_workers > 1 and len(cell_tasks) > 1:
        with ThreadPoolExecutor(max_workers=int(n_workers)) as pool:
            list(pool.map(_run_cell, cell_tasks))
    else:
        for task in cell_tasks:
            _run_cell(task)

    return out
