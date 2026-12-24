"""SCENE CONSTRUCTION AND STREAMING STAMP EXTRACTION.

Groups detection targets into fixed ``(S, K)`` buckets (stamp size ``S`` in
``{32, 48, 64, 96}`` and joint source capacity ``K`` in ``{1, 2, 4, 8, 16}``)
so JAX compiles once per bucket across all 10,000 tiles.

Unlike naive full-tile padding (which duplicates 6-band 10,000 x 10,000 images
four times in RAM), :func:`extract_chunk_stamps` slices each chunk directly
from the unpadded ``(B, H, W)`` arrays with bounds-safe zero-filling.

"""

from __future__ import annotations

from dataclasses import dataclass
import os
import threading

import numpy as np
from scipy.spatial import cKDTree

from .constants import K_BUCKETS, NPAR

_EXTRACT_KERNEL = None
_EXTRACT_LOCK = threading.Lock()


def _get_extract_kernel():
    """Compile (once, thread-safely) the nogil Numba stamp extractor."""
    global _EXTRACT_KERNEL
    if _EXTRACT_KERNEL is not None:
        return _EXTRACT_KERNEL
    with _EXTRACT_LOCK:
        if _EXTRACT_KERNEL is not None:
            return _EXTRACT_KERNEL
        from numba import njit

        use_cache = bool(
            os.environ.get("NUMBA_CACHE_DIR")
            or os.access(os.path.dirname(os.path.abspath(__file__)), os.W_OK)
        )

        @njit(nogil=True, cache=use_cache)
        def _extract_stamps_numba(img, ivar, corner, stamp_s):
            n_bands, height, width = img.shape
            n_scenes = corner.shape[0]
            data = np.zeros(
                (n_scenes, n_bands, stamp_s, stamp_s), dtype=np.float32
            )
            iv_out = np.zeros(
                (n_scenes, n_bands, stamp_s, stamp_s), dtype=np.float32
            )
            for i in range(n_scenes):
                xl = corner[i, 0]
                yl = corner[i, 1]
                sx0 = xl if xl > 0 else 0
                sx1 = xl + stamp_s if xl + stamp_s < width else width
                sy0 = yl if yl > 0 else 0
                sy1 = yl + stamp_s if yl + stamp_s < height else height
                if sx0 >= sx1 or sy0 >= sy1:
                    continue
                dx0 = sx0 - xl
                dy0 = sy0 - yl
                nx = sx1 - sx0
                ny = sy1 - sy0
                for b in range(n_bands):
                    for yy in range(ny):
                        sy = sy0 + yy
                        dy = dy0 + yy
                        for xx in range(nx):
                            data[i, b, dy, dx0 + xx] = img[b, sy, sx0 + xx]
                            iv_out[i, b, dy, dx0 + xx] = ivar[b, sy, sx0 + xx]
            return data, iv_out

        # Pre-compile under lock so concurrent callers do not race Numba.
        _dummy = np.zeros((1, 2, 2), dtype=np.float32)
        _extract_stamps_numba(_dummy, _dummy, np.zeros((1, 2), dtype=np.int64), 2)
        _EXTRACT_KERNEL = _extract_stamps_numba
        return _EXTRACT_KERNEL


@dataclass(frozen=True)
class SceneBucket:
    """Metadata for one ``(S, K)`` scene bucket without materialised stamps.

    Attributes
    ----------
    S : int
        Stamp side in pixels.
    K : int
        Joint source capacity (target at index 0, up to ``K - 1`` neighbours).
    idx : numpy.ndarray
        Target catalogue row indices, shape ``(N,)`` int64.
    nbr : numpy.ndarray
        Source catalogue row indices per scene, shape ``(N, K)`` int64
        (``-1`` marks inactive padding slots).
    active : numpy.ndarray
        Boolean mask ``nbr >= 0``, shape ``(N, K)``.
    free : numpy.ndarray
        Boolean mask of sources whose shape parameters vary during LM
        (``True`` for every active source, anchored by ``PRIOR_SIG``),
        shape ``(N, K)``.
    x0, y0 : numpy.ndarray
        Source positions in stamp pixel coordinates, shape ``(N, K)`` float32.
    corner : numpy.ndarray
        Lower-left tile pixel coordinates ``(x_lo, y_lo)`` of each stamp,
        shape ``(N, 2)`` int64.
    dropped : numpy.ndarray
        True where more than ``kmax - 1`` neighbours fell in the stamp and
        fainter ones were dropped (``TRACTOR_FLAGS`` bit 2), shape ``(N,)``.

    """

    S: int
    K: int
    idx: np.ndarray
    nbr: np.ndarray
    active: np.ndarray
    free: np.ndarray
    x0: np.ndarray
    y0: np.ndarray
    corner: np.ndarray
    dropped: np.ndarray


def stamp_size(rmag: np.ndarray, re_pix: np.ndarray) -> np.ndarray:
    """Assign stamp side ``S`` in ``{32, 48, 64, 96}`` from magnitude and size.

    Parameters
    ----------
    rmag : numpy.ndarray
        Detection-band (r) magnitude.
    re_pix : numpy.ndarray
        PSF-convolved half-light radius in pixels (e.g. ``FLUX_RADIUS``).

    Returns
    -------
    numpy.ndarray
        Integer stamp size per source.

    """
    rm = np.asarray(rmag, dtype=np.float64)
    re = np.asarray(re_pix, dtype=np.float64)
    size = np.full(len(rm), 32, dtype=np.int32)
    size[(rm < 22.5) | (re > 4.0)] = 48
    size[(rm < 20.5) | (re > 7.0)] = 64
    size[(rm < 19.0) | (re > 11.0)] = 96
    return size


def plan_scenes(
    x: np.ndarray,
    y: np.ndarray,
    rmag: np.ndarray,
    stamp_sizes: np.ndarray,
    targets: np.ndarray | None = None,
    blend_id: np.ndarray | None = None,
    re_pix: np.ndarray | None = None,
    margin: float = 2.0,
    bright_mag: float = 19.0,
    bright_re_min: float = 6.0,
    bright_margin: float = 20.0,
    kmax: int = K_BUCKETS[-1],
) -> list[SceneBucket]:
    """Group targets into ``(S, K)`` buckets without copying tile images.

    When ``blend_id`` is provided, neighbours inside the stamp that share a
    positive ``BLEND_ID`` with the target are prioritised ahead of non-blended
    neighbours before truncating to ``kmax - 1`` (brightest first within each
    group). Targets within ``48 + bright_margin`` pixels (~12.6 arcsec) of an
    extended bright galaxy (``rmag < bright_mag`` and
    ``re_pix > bright_re_min``, such as a cluster BCG, excluding compact
    stars) are promoted to ``S = 96`` and include that neighbour in the joint
    fit without FFT wrap-around.

    Parameters
    ----------
    x, y : numpy.ndarray
        0-indexed tile pixel positions of all catalogue sources.
    rmag : numpy.ndarray
        Detection-band magnitudes used to order neighbours.
    stamp_sizes : numpy.ndarray
        Per-source stamp side ``S``.
    targets : numpy.ndarray, optional
        Indices of targets to fit (defaults to all sources).
    blend_id : numpy.ndarray, optional
        Connected-component blend group IDs from ``det_cat`` (``<= 0`` means
        isolated / unset).
    re_pix : numpy.ndarray, optional
        Half-light radii in pixels (e.g. ``FLUX_RADIUS``) used to separate
        extended bright galaxies from compact stars when applying
        ``bright_margin``.
    margin : float, optional
        Extra search margin outside ``S / 2`` in pixels, default ``2.0``.
    bright_mag : float, optional
        Magnitude threshold for extended bright neighbours (e.g. BCGs) that
        receive an extended search buffer, default ``19.0``.
    bright_re_min : float, optional
        Minimum ``re_pix`` in pixels for a source to qualify as an extended
        bright galaxy (excludes point-like stars), default ``6.0``.
    bright_margin : float, optional
        Extra margin outside ``S / 2`` in pixels for bright extended
        neighbours (default ``20.0``, staying inside the non-wrapping FFT
        guard). Set ``<= margin`` to disable bright-neighbour promotion.
    kmax : int, optional
        Maximum sources per scene including target, default ``16``.

    Returns
    -------
    list of SceneBucket
        Buckets ordered by ``(S, K)``.

    """
    x_arr = np.asarray(x, dtype=np.float64)
    y_arr = np.asarray(y, dtype=np.float64)
    rm_arr = np.asarray(rmag, dtype=np.float64)
    s_arr = np.asarray(stamp_sizes, dtype=np.int32).copy()
    bid_arr = (
        None if blend_id is None else np.asarray(blend_id, dtype=np.int64)
    )
    tgt = (
        np.arange(len(x_arr), dtype=np.int64)
        if targets is None
        else np.asarray(targets, dtype=np.int64)
    )
    if len(tgt) == 0:
        return []

    is_bright = np.isfinite(rm_arr) & (rm_arr < bright_mag)
    if re_pix is not None:
        re_arr = np.asarray(re_pix, dtype=np.float64)
        is_bright &= np.isfinite(re_arr) & (re_arr >= bright_re_min)
    else:
        is_bright &= s_arr >= 64
    bright_idx = np.flatnonzero(is_bright)
    use_bright = (bright_margin > margin) and (len(bright_idx) > 0)
    bright_tree = (
        cKDTree(np.c_[x_arr[bright_idx], y_arr[bright_idx]])
        if use_bright
        else None
    )
    if use_bright and bright_tree is not None:
        # Promote targets near a bright extended galaxy to S = 96 so the outer
        # buffer stays within the non-wrapping FFT guard (fft_n - S = 48 px).
        prom_r = 48.0 + bright_margin
        near_b = bright_tree.query_ball_point(
            np.c_[x_arr[tgt], y_arr[tgt]],
            r=prom_r,
            p=np.inf,
        )
        for t_idx, hits in zip(tgt, near_b):
            if any(bright_idx[h] != t_idx for h in hits):
                if s_arr[t_idx] < 96:
                    s_arr[t_idx] = 96

    tree = cKDTree(np.c_[x_arr, y_arr])
    buckets: list[SceneBucket] = []

    for s_val in np.unique(s_arr[tgt]):
        s_int = int(s_val)
        tt = tgt[s_arr[tgt] == s_int]
        pts_tt = np.c_[x_arr[tt], y_arr[tt]]
        near = tree.query_ball_point(
            pts_tt,
            r=s_int / 2.0 + margin,
            p=np.inf,
        )
        if use_bright and bright_tree is not None:
            near_bright = bright_tree.query_ball_point(
                pts_tt,
                r=s_int / 2.0 + bright_margin,
                p=np.inf,
            )
        else:
            near_bright = [() for _ in range(len(tt))]

        nbr = np.full((len(tt), kmax), -1, dtype=np.int64)
        dropped = np.zeros(len(tt), dtype=bool)
        max_nb = kmax - 1

        for row_i, (t_idx, cand, b_hits) in enumerate(
            zip(tt, near, near_bright)
        ):
            cand_set = {j for j in cand if j != t_idx}
            for h in b_hits:
                bj = int(bright_idx[h])
                if bj != t_idx:
                    cand_set.add(bj)
            nb = np.array(sorted(cand_set), dtype=np.int64)
            if len(nb) > 0:
                if bid_arr is not None and bid_arr[t_idx] > 0:
                    same_blend = bid_arr[nb] == bid_arr[t_idx]
                    order = np.lexsort((rm_arr[nb], ~same_blend))
                else:
                    order = np.argsort(rm_arr[nb])
                nb = nb[order]
                if len(nb) > max_nb:
                    dropped[row_i] = True
                    nb = nb[:max_nb]
            nbr[row_i, 0] = t_idx
            nbr[row_i, 1 : 1 + len(nb)] = nb

        nk = (nbr >= 0).sum(axis=1)
        kb = np.array(
            [min(k for k in K_BUCKETS if k >= int(n_src)) for n_src in nk],
            dtype=np.int32,
        )
        x_lo = np.round(x_arr[tt]).astype(np.int64) - s_int // 2
        y_lo = np.round(y_arr[tt]).astype(np.int64) - s_int // 2

        for k_val in np.unique(kb):
            k_int = int(k_val)
            sel = kb == k_int
            xl = x_lo[sel]
            yl = y_lo[sel]
            nb = nbr[sel, :k_int]
            ok = nb >= 0
            safe_nb = np.maximum(nb, 0)
            x0 = np.where(ok, x_arr[safe_nb] - xl[:, None], 0.0).astype(
                np.float32
            )
            y0 = np.where(ok, y_arr[safe_nb] - yl[:, None], 0.0).astype(
                np.float32
            )
            free = ok.copy()
            buckets.append(
                SceneBucket(
                    S=s_int,
                    K=k_int,
                    idx=tt[sel],
                    nbr=nb,
                    active=ok,
                    free=free,
                    x0=x0,
                    y0=y0,
                    corner=np.c_[xl, yl],
                    dropped=dropped[sel],
                )
            )
    return buckets


def extract_chunk_stamps(
    img: np.ndarray,
    ivar: np.ndarray,
    corner: np.ndarray,
    stamp_s: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Extract a batch of ``(N, B, S, S)`` stamps directly from unpadded tiles.

    Out-of-bounds pixels receive zero data and zero inverse variance without
    ever allocating a padded copy of the full 10,000 x 10,000 tile stack.

    Parameters
    ----------
    img, ivar : numpy.ndarray
        Unpadded tile stacks of shape ``(B, H, W)`` float32.
    corner : numpy.ndarray
        Integer ``(x_lo, y_lo)`` lower-left coordinates, shape ``(N, 2)``.
    stamp_s : int
        Stamp side in pixels.

    Returns
    -------
    tuple of numpy.ndarray
        ``(data, ivar_stamps)``, each of shape ``(N, B, stamp_s, stamp_s)``
        float32.

    """
    kernel = _get_extract_kernel()
    return kernel(
        np.ascontiguousarray(img, dtype=np.float32),
        np.ascontiguousarray(ivar, dtype=np.float32),
        np.ascontiguousarray(corner, dtype=np.int64),
        int(stamp_s),
    )


def start_params(
    nbr: np.ndarray,
    re_pix: np.ndarray,
    n0: float = 1.2,
) -> np.ndarray:
    """Build initial shape vectors ``(N, K, 6)`` from intrinsic size guesses.

    Parameters
    ----------
    nbr : numpy.ndarray
        Source indices ``(N, K)`` (``-1`` for inactive padding slots).
    re_pix : numpy.ndarray
        Per-catalogue-source intrinsic half-light radius guess [pix].
    n0 : float, optional
        Initial Sersic index, default ``1.2``.

    Returns
    -------
    numpy.ndarray
        Initial ``(dx, dy, log r_e, n, g1, g2)`` tensor of shape ``(N, K, 6)``.

    """
    safe_nb = np.maximum(nbr, 0)
    theta = np.zeros(nbr.shape + (NPAR,), dtype=np.float32)
    theta[..., 2] = np.log(np.clip(re_pix[safe_nb], 0.3, 40.0))
    theta[..., 3] = np.float32(n0)
    return theta
