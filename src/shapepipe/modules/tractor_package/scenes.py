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

import numpy as np
from scipy.spatial import cKDTree

from .constants import K_BUCKETS, NPAR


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
        (``True`` for active sources except faint knots shredded inside a
        brighter galaxy's disk), shape ``(N, K)``.
    x0, y0 : numpy.ndarray
        Source positions in stamp pixel coordinates, shape ``(N, K)`` float32.
    corner : numpy.ndarray
        Lower-left tile pixel coordinates ``(x_lo, y_lo)`` of each stamp,
        shape ``(N, 2)`` int64.
    dropped : numpy.ndarray
        True where more than ``kmax - 1`` neighbours fell in the stamp and
        fainter ones were dropped (``TRACTOR_FLAGS`` bit 2), shape ``(N,)``.
    bin : int
        Integer pixel binning factor (``1`` for native resolution, ``2`` for
        ``2 x 2`` binned stamps of extended bright galaxies).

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
    bin: int = 1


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


def bin_factor(
    rmag: np.ndarray,
    re_pix: np.ndarray,
    fr_star: float = 2.0,
) -> np.ndarray:
    """Assign pixel binning factor (``2`` for bright extended galaxies, else ``1``).

    Binning ``2 x 2`` into existing ``S = 64`` or ``S = 96`` stamps covers 128
    or 192 native pixels (23.8 or 35.7 arcsec) without adding a new compiled
    stamp size, while compact bright stars and faint galaxies stay at native
    resolution.
    """
    rm = np.asarray(rmag, dtype=np.float64)
    re = np.asarray(re_pix, dtype=np.float64)
    extended_bright = (
        ((rm < 19.0) & (re > 1.3 * fr_star)) | ((rm < 20.5) & (re > 7.0))
    )
    return np.where(extended_bright, 2, 1).astype(np.int32)


def light_reach(rmag: np.ndarray, re_pix: np.ndarray) -> np.ndarray:
    """How far from its centre a source's light matters to its neighbours [pixels].

    Three half-light radii, and 5 pixels more for each magnitude brighter than 23.
    """
    return 3.0 * re_pix + 5.0 * np.clip(23.0 - rmag, 0.0, None)


def plan_scenes(
    x: np.ndarray,
    y: np.ndarray,
    rmag: np.ndarray,
    stamp_sizes: np.ndarray,
    targets: np.ndarray | None = None,
    blend_id: np.ndarray | None = None,
    re_pix: np.ndarray | None = None,
    bin_factors: np.ndarray | None = None,
    margin: float = 2.0,
    bright_mag: float = 19.0,
    bright_re_min: float = 6.0,
    bright_margin: float = 20.0,
    kmax: int = K_BUCKETS[-1],
    crowded_n100: int = 60,
    crowded_stamp: int = 32,
    crowded_kmax: int = 4,
) -> list[SceneBucket]:
    """Group targets into ``(S, K)`` buckets without copying tile images.

    When ``blend_id`` is provided, neighbours inside the stamp that share a
    positive ``BLEND_ID`` with the target are prioritised ahead of non-blended
    neighbours before truncating to ``kmax - 1`` (brightest first within each
    group). Targets within ``48 + bright_margin`` pixels (~12.6 arcsec) of an
    extended bright galaxy (``rmag < bright_mag`` and
    ``re_pix > bright_re_min``, such as a cluster BCG, excluding compact
    stars) are promoted to ``S = 96`` and include that neighbour in the joint
    fit without FFT wrap-around. Targets with at least ``crowded_n100``
    catalogue detections within 100 pixels (globular clusters, resolved nearby
    galaxies, and bright-star shred halos) are capped to ``S <= crowded_stamp``
    at native binning with at most ``crowded_kmax`` joint sources and fixed
    neighbour shapes, leaving uncrowded targets unchanged.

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
        Least distance outside the stamp, in pixels, at which a source still
        joins the fit, default ``2.0``; with ``re_pix`` a source joins as far
        out as its light reaches (:func:`light_reach`), up to ``S - 20``.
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
    crowded_n100 : int, optional
        Minimum source count within 100 pixels (including the target) to cap
        a scene to ``crowded_stamp`` and ``crowded_kmax`` with fixed neighbour
        shapes, default ``60``. Set ``<= 0`` to disable.
    crowded_stamp : int, optional
        Maximum stamp side ``S`` for crowded targets, default ``32``.
    crowded_kmax : int, optional
        Maximum joint sources ``K`` for crowded targets, default ``4``.

    Returns
    -------
    list of SceneBucket
        Buckets ordered by ``(S, K)``.

    """
    x_arr = np.asarray(x, dtype=np.float64)
    y_arr = np.asarray(y, dtype=np.float64)
    rm_arr = np.asarray(rmag, dtype=np.float64)
    s_arr = np.asarray(stamp_sizes, dtype=np.int32).copy()
    b_arr = (
        np.ones(len(x_arr), dtype=np.int32)
        if bin_factors is None
        else np.asarray(bin_factors, dtype=np.int32).copy()
    )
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
    tree = cKDTree(np.c_[x_arr, y_arr])
    crowded_src = np.zeros(len(x_arr), dtype=bool)
    if crowded_n100 > 0:
        n100 = np.asarray(
            tree.query_ball_point(
                np.c_[x_arr[tgt], y_arr[tgt]], r=100.0, return_length=True
            )
        )
        crowded_tgt = tgt[n100 >= crowded_n100]
        if len(crowded_tgt) > 0:
            crowded_src[crowded_tgt] = True
            s_arr[crowded_tgt] = np.minimum(s_arr[crowded_tgt], crowded_stamp)
            b_arr[crowded_tgt] = 1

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
            if not crowded_src[t_idx] and any(
                bright_idx[h] != t_idx for h in hits
            ):
                if s_arr[t_idx] < 96:
                    s_arr[t_idx] = 96

    buckets: list[SceneBucket] = []

    pairs = sorted({(int(s_arr[i]), int(b_arr[i])) for i in tgt})
    for s_int, bin_int in pairs:
        s_nat = s_int * bin_int
        tt = tgt[(s_arr[tgt] == s_int) & (b_arr[tgt] == bin_int)]
        pts_tt = np.c_[x_arr[tt], y_arr[tt]]
        # A source beyond s_nat - 20 pixels from the stamp would come back on its
        # other side: the FFT has 2 * s_nat native pixels and the PSF reaches 20.
        near = tree.query_ball_point(
            pts_tt,
            r=s_nat / 2.0 + s_nat - 20.0,
            p=np.inf,
        )
        if re_pix is not None:
            reach = np.clip(light_reach(rm_arr, re_arr), margin, s_nat - 20.0)
            near = [
                [j for j in cand if max(abs(x_arr[j] - px), abs(y_arr[j] - py))
                 < s_nat / 2.0 + reach[j]]
                for cand, (px, py) in zip(near, pts_tt)
            ]
        if use_bright and bright_tree is not None:
            near_bright = bright_tree.query_ball_point(
                pts_tt,
                r=s_nat / 2.0 + bright_margin,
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
            is_crowd = bool(crowded_src[t_idx])
            cand_set = {j for j in cand if j != t_idx}
            if not is_crowd:
                for h in b_hits:
                    bj = int(bright_idx[h])
                    if bj != t_idx:
                        cand_set.add(bj)
            nb = np.array(sorted(cand_set), dtype=np.int64)
            if len(nb) > 0 and bin_int > 1:
                # On wide binned cutouts of bright galaxies, distant background
                # specks > 4 mag fainter (< 2.5% of the target's light) do not
                # affect the bright model and would bloat K to 16.
                keep_nb = rm_arr[nb] <= rm_arr[t_idx] + 4.0
                if bid_arr is not None and bid_arr[t_idx] > 0:
                    keep_nb |= bid_arr[nb] == bid_arr[t_idx]
                nb = nb[keep_nb]
            if len(nb) > 0:
                if bid_arr is not None and bid_arr[t_idx] > 0:
                    same_blend = bid_arr[nb] == bid_arr[t_idx]
                    order = np.lexsort((rm_arr[nb], ~same_blend))
                else:
                    order = np.argsort(rm_arr[nb])
                nb = nb[order]
                row_max_nb = (
                    min(max_nb, max(crowded_kmax - 1, 0))
                    if is_crowd
                    else max_nb
                )
                if len(nb) > row_max_nb:
                    dropped[row_i] = True
                    nb = nb[:row_max_nb]
            nbr[row_i, 0] = t_idx
            nbr[row_i, 1 : 1 + len(nb)] = nb

        nk = (nbr >= 0).sum(axis=1)
        kb = np.array(
            [min(k for k in K_BUCKETS if k >= int(n_src)) for n_src in nk],
            dtype=np.int32,
        )
        x_lo = np.round(x_arr[tt]).astype(np.int64) - s_nat // 2
        y_lo = np.round(y_arr[tt]).astype(np.int64) - s_nat // 2
        shift_pix = 0.5 * (bin_int - 1)

        for k_val in np.unique(kb):
            k_int = int(k_val)
            sel = kb == k_int
            xl = x_lo[sel]
            yl = y_lo[sel]
            nb = nbr[sel, :k_int]
            ok = nb >= 0
            safe_nb = np.maximum(nb, 0)
            x0 = np.where(
                ok, (x_arr[safe_nb] - xl[:, None] - shift_pix) / bin_int, 0.0
            ).astype(np.float32)
            y0 = np.where(
                ok, (y_arr[safe_nb] - yl[:, None] - shift_pix) / bin_int, 0.0
            ).astype(np.float32)
            free = ok.copy()
            if re_pix is not None and k_int > 1:
                # Faint knots shredded inside a brighter galaxy's disk keep
                # their detection shape so they do not grow to steal the disk.
                dist_nat = np.hypot(
                    x_arr[safe_nb] - x_arr[nb[:, :1]],
                    y_arr[safe_nb] - y_arr[nb[:, :1]],
                )
                shred = (
                    ok
                    & (np.arange(k_int)[None, :] > 0)
                    & (dist_nat < 2.5 * re_arr[nb[:, :1]])
                    & (rm_arr[safe_nb] > rm_arr[nb[:, :1]] + 1.5)
                )
                free &= ~shred
            if k_int > 1:
                crowd_sel = crowded_src[tt[sel]]
                if np.any(crowd_sel):
                    free[crowd_sel, 1:] = False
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
                    bin=bin_int,
                )
            )
    return buckets


def extract_chunk_stamps(
    img: np.ndarray,
    ivar: np.ndarray,
    corner: np.ndarray,
    stamp_s: int,
    bin_factor: int = 1,
) -> tuple[np.ndarray, np.ndarray]:
    """Extract a batch of ``(N, B, S, S)`` stamps directly from unpadded tiles.

    Out-of-bounds pixels receive zero data and zero inverse variance without
    ever allocating a padded copy of the full 10,000 x 10,000 tile stack. When
    ``bin_factor > 1``, extracts ``(bin_factor * S)`` native pixels from
    ``corner`` and sums ``bin_factor x bin_factor`` blocks (masking any block
    that contains a masked native pixel).

    Parameters
    ----------
    img, ivar : numpy.ndarray
        Unpadded tile stacks of shape ``(B, H, W)`` float32.
    corner : numpy.ndarray
        Integer ``(x_lo, y_lo)`` lower-left coordinates, shape ``(N, 2)``.
    stamp_s : int
        Stamp side in binned pixels.
    bin_factor : int, optional
        Integer pixel binning factor (default ``1``).

    Returns
    -------
    tuple of numpy.ndarray
        ``(data, ivar_stamps)``, each of shape ``(N, B, stamp_s, stamp_s)``
        float32.

    """
    m = int(bin_factor)
    if m > 1:
        d_nat, iv_nat = extract_chunk_stamps(img, ivar, corner, stamp_s * m, 1)
        n_s, n_b = d_nat.shape[:2]
        d4 = d_nat.reshape(n_s, n_b, stamp_s, m, stamp_s, m)
        iv4 = iv_nat.reshape(n_s, n_b, stamp_s, m, stamp_s, m)
        good = (iv4 > 0.0).all(axis=(3, 5))
        d_bin = np.where(good, d4.sum(axis=(3, 5)), 0.0).astype(np.float32)
        var_sum = np.where(
            good, np.sum(1.0 / np.maximum(iv4, 1e-30), axis=(3, 5)), 1e30
        )
        iv_bin = np.where(
            good, 1.0 / np.maximum(var_sum, 1e-30), 0.0
        ).astype(np.float32)
        return d_bin, iv_bin
    n_bands, height, width = img.shape
    n_scenes = len(corner)
    data = np.zeros((n_scenes, n_bands, stamp_s, stamp_s), dtype=np.float32)
    iv_out = np.zeros((n_scenes, n_bands, stamp_s, stamp_s), dtype=np.float32)

    x_lo = corner[:, 0]
    y_lo = corner[:, 1]
    interior = (
        (x_lo >= 0)
        & (x_lo + stamp_s <= width)
        & (y_lo >= 0)
        & (y_lo + stamp_s <= height)
    )

    if interior.all():
        # Fast vectorized gather when every stamp lies inside tile bounds.
        offs = np.arange(stamp_s, dtype=np.int64)
        iy = (y_lo[:, None] + offs[None, :])[:, None, :, None]
        ix = (x_lo[:, None] + offs[None, :])[:, None, None, :]
        bb = np.arange(n_bands, dtype=np.int64)[None, :, None, None]
        return img[bb, iy, ix].astype(np.float32, copy=False), ivar[
            bb, iy, ix
        ].astype(np.float32, copy=False)

    if interior.any():
        in_idx = np.flatnonzero(interior)
        offs = np.arange(stamp_s, dtype=np.int64)
        iy = (y_lo[in_idx, None] + offs[None, :])[:, None, :, None]
        ix = (x_lo[in_idx, None] + offs[None, :])[:, None, None, :]
        bb = np.arange(n_bands, dtype=np.int64)[None, :, None, None]
        data[in_idx] = img[bb, iy, ix]
        iv_out[in_idx] = ivar[bb, iy, ix]

    for i in np.flatnonzero(~interior):
        xl, yl = int(x_lo[i]), int(y_lo[i])
        sx0, sx1 = max(xl, 0), min(xl + stamp_s, width)
        sy0, sy1 = max(yl, 0), min(yl + stamp_s, height)
        if sx0 < sx1 and sy0 < sy1:
            dx0, dy0 = sx0 - xl, sy0 - yl
            dx1, dy1 = dx0 + (sx1 - sx0), dy0 + (sy1 - sy0)
            data[i, :, dy0:dy1, dx0:dx1] = img[:, sy0:sy1, sx0:sx1]
            iv_out[i, :, dy0:dy1, dx0:dx1] = ivar[:, sy0:sy1, sx0:sx1]
    return data, iv_out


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
