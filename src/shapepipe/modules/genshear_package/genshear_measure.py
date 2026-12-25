"""Un-dilated ``genshear`` multi-epoch shape measurement inside ShapePipe.

Consumes ShapePipe's multi-epoch SQLite vignet stores (``image``,
``exp_background``, ``galaxy_psf``, ``weight``, ``flag``, ``log_exp_headers``)
and tile detection catalogue to run ``genshear`` directly on the raw
background-subtracted pixels:

- **Zero PSF dilation and zero fixnoise**: replaces metacalibration renoising
  with an exact closed-form Stein trace ``R = grad e . L X - Tr(L Sigma H_e)``.
- **Decoupled centroids**: ``CENTROID_SOURCE = wcs | hsm | external`` with exact
  sub-pixel phase registration ``(cen_offset - psf_offset)`` matching
  ``ngmix.make_ngmix_observation``.
- **DES-style Voronoi noise-replaced uberseg**: ``uberseg_noisefill`` replaces
  neighbour-partition pixels with seeded Gaussian sky noise ``N(0, sigma)``
  without triggering epoch-drop flags.
- **Smooth Stein-differentiable inverse-variance S/N weighting**: exact
  closed-form ``(w_iv, Rw_iv)`` alongside native smooth-window selection
  ``(w, Rw)`` and exported Stein pieces ``(R_lnsnr, P_lnsnr, Q_lnsnr)``.
- **GalSim <= 2.6.x even-stamp centroid bug mitigation**: automatically rounds
  even ``drawImage(..., center=pos)`` stamps to odd.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
import logging
import os
from pathlib import Path
import pickle
import re
import sqlite3
import time
from typing import Any

from astropy.io import fits
import galsim
import numpy as np
from scipy.ndimage import binary_dilation, distance_transform_edt
from scipy.spatial import cKDTree

from shapepipe.modules.ngmix_package.ngmix import chunk_rows
from shapepipe.utilities import threads


def uberseg_mask(seg, object_number, dilate_neighbour=0):
    """Neighbour-side pixels of a stamp: the UberSeg Voronoi partition.

    Each stamp pixel is assigned to the object whose segmentation footprint it
    lies nearest to; pixels nearer a neighbour than ``object_number`` are
    masked.

    @sc [decision:shape_measurement.blend_handling]
    """
    seg = np.asarray(seg)
    nonzero = seg != 0
    nbr = nonzero & (seg != object_number)
    if not np.any(nbr):
        return np.zeros(seg.shape, dtype=bool)

    self_mask = seg == object_number
    if not np.any(self_mask):
        return np.ones(seg.shape, dtype=bool)

    d_self = distance_transform_edt(~self_mask)
    d_nbr = distance_transform_edt(~nbr)
    masked = d_nbr < d_self
    ties = np.abs(d_nbr - d_self) <= 1e-12
    if np.any(ties):
        obj_pix = np.argwhere(nonzero)
        labels = seg[nonzero]
        tie_pts = np.argwhere(ties)
        _, nearest = cKDTree(obj_pix).query(tie_pts)
        masked[ties] = labels[nearest] != object_number

    if dilate_neighbour > 0:
        masked |= binary_dilation(nbr, iterations=dilate_neighbour)

    return masked

DEFAULT_SIZE_CUTS: tuple[float, ...] = (0.4, 0.707)
DEFAULT_SNR_LO: float = 10.0
DEFAULT_SNR_HI: float = 500.0
DEFAULT_SIZE_HI: float = 9.0
DEFAULT_IV_SNR_KNEE: float = 18.0
DEFAULT_CHUNK_SIZE: int = 4096
EPOCH_MASKED_FRACTION_CUT: float = 0.50

CENTROID_SOURCES: tuple[str, ...] = ("wcs", "hsm", "external")
BLEND_HANDLINGS: tuple[str, ...] = (
    "uberseg_noisefill",
    "uberseg",
    "noisefill",
    "none",
    "hard_mask",
)


def ensure_galsim_odd_stamp_compat() -> bool:
    """Mitigate GalSim <= 2.6.x ``drawImage(nx=even, center=pos)`` centroid shift."""
    try:
        from genshear.compat import (
            ensure_galsim_odd_stamp_compat as _gs_compat,
        )

        return bool(_gs_compat())
    except ImportError:
        pass

    ver_parts = str(getattr(galsim, "__version__", "0.0")).split(".")
    try:
        major, minor = int(ver_parts[0]), int(ver_parts[1])
    except (ValueError, IndexError):
        return False
    if (major, minor) >= (2, 7):
        return False
    orig_draw = galsim.GSObject.drawImage
    if getattr(orig_draw, "_genshear_odd_center_patched", False):
        return True

    def _patched_draw(self: Any, *args: Any, **kwargs: Any) -> Any:
        if (
            kwargs.get("center") is not None
            and kwargs.get("nx") is not None
            and kwargs.get("ny") is not None
        ):
            nx = int(kwargs["nx"])
            ny = int(kwargs["ny"])
            if nx % 2 == 0:
                kwargs["nx"] = nx + 1
            if ny % 2 == 0:
                kwargs["ny"] = ny + 1
        return orig_draw(self, *args, **kwargs)

    _patched_draw._genshear_odd_center_patched = True  # type: ignore[attr-defined]
    galsim.GSObject.drawImage = _patched_draw  # type: ignore[method-assign]
    return True


class _SqlitePickleStore:
    """Minimal read-only fallback for ``sqlitedict.SqliteDict`` using stdlib sqlite3."""

    def __init__(self, path: str | os.PathLike[str]) -> None:
        self._conn = sqlite3.connect(f"file:{os.fspath(path)}?mode=ro", uri=True)
        self._table = self._find_table()

    def _find_table(self) -> str:
        rows = self._conn.execute(
            "SELECT name FROM sqlite_master WHERE type='table'"
        ).fetchall()
        if not rows:
            raise ValueError("Empty sqlite vignet store")
        return str(rows[0][0])

    def keys(self) -> list[str]:
        rows = self._conn.execute(f'SELECT key FROM "{self._table}"').fetchall()
        return [str(r[0]) for r in rows]

    def __contains__(self, key: str) -> bool:
        row = self._conn.execute(
            f'SELECT 1 FROM "{self._table}" WHERE key = ? LIMIT 1', (str(key),)
        ).fetchone()
        return row is not None

    def __getitem__(self, key: str) -> Any:
        row = self._conn.execute(
            f'SELECT value FROM "{self._table}" WHERE key = ?', (str(key),)
        ).fetchone()
        if row is None:
            raise KeyError(key)
        return pickle.loads(row[0])

    def close(self) -> None:
        self._conn.close()

    def __enter__(self) -> "_SqlitePickleStore":
        return self

    def __exit__(self, *exc: Any) -> None:
        self.close()


def open_vignet_store(path: str | os.PathLike[str]) -> _SqlitePickleStore:
    """Open a ShapePipe SQLite vignet store read-only with zero background threads."""
    return _SqlitePickleStore(path)


@dataclass(frozen=True)
class GenshearShapePipeConfig:
    """Configuration for a ShapePipe ``genshear`` measurement pass."""

    estimator: str = "moments"
    gamma_scale: float = 1.25
    symmetrise: bool = True
    zero_point: float = 30.0
    bkg_sub: bool = True
    size_cuts: tuple[float, ...] = DEFAULT_SIZE_CUTS
    snr_lo: float = DEFAULT_SNR_LO
    snr_hi: float = DEFAULT_SNR_HI
    size_hi: float = DEFAULT_SIZE_HI
    iv_snr_knee: float = DEFAULT_IV_SNR_KNEE
    centroid_source: str = "wcs"
    blend_handling: str = "uberseg_noisefill"
    dilate_neighbour: int = 0
    mask_off_tile: bool = False
    mask_radius: float | None = None
    chunk_size: int = DEFAULT_CHUNK_SIZE
    id_obj_min: int = 1
    id_obj_max: int = -1
    seed_offset: int = 0
    margin: int = 12
    pad: int = 12

    def __post_init__(self) -> None:
        if self.centroid_source not in CENTROID_SOURCES:
            raise ValueError(
                f"Unknown centroid_source {self.centroid_source!r}; expected one of {CENTROID_SOURCES}"
            )
        if self.blend_handling not in BLEND_HANDLINGS:
            raise ValueError(
                f"Unknown blend_handling {self.blend_handling!r}; expected one of {BLEND_HANDLINGS}"
            )
        if self.iv_snr_knee <= 0.0:
            raise ValueError(f"iv_snr_knee must be > 0, got {self.iv_snr_knee}")
        if not self.size_cuts:
            raise ValueError("size_cuts must contain at least one size threshold")


def smooth_iv_lnsnr_derivatives(
    ln_snr: np.ndarray,
    snr_knee: float = DEFAULT_IV_SNR_KNEE,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return ``(b, db/ds, d2b/ds2)`` for ``b(s) = sigmoid(2 (s - ln snr_knee))``."""
    if snr_knee <= 0.0:
        raise ValueError(f"snr_knee must be > 0, got {snr_knee}")
    s = np.asarray(ln_snr, dtype=np.float64)
    u = np.clip(2.0 * (s - np.log(float(snr_knee))), -80.0, 80.0)
    b = 0.5 * (1.0 + np.tanh(0.5 * u))
    db = 2.0 * b * (1.0 - b)
    d2b = 4.0 * b * (1.0 - b) * (1.0 - 2.0 * b)
    return b, db, d2b


def apply_smooth_iv_from_stein_pieces(
    w: np.ndarray,
    e: np.ndarray,
    Rw: np.ndarray,
    lnsnr: np.ndarray,
    R_lnsnr: np.ndarray,
    P_lnsnr: np.ndarray,
    Q_lnsnr: np.ndarray,
    flags: np.ndarray,
    snr_knee: float = DEFAULT_IV_SNR_KNEE,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact Stein composition of ``b(ln S/N) * w * e`` and its response ``Rw_iv``."""
    w_a = np.asarray(w, dtype=np.float64)
    e_a = np.asarray(e, dtype=np.float64)
    Rw_a = np.asarray(Rw, dtype=np.float64)
    s_raw = np.asarray(lnsnr, dtype=np.float64)
    Rs_raw = np.asarray(R_lnsnr, dtype=np.float64)
    P_raw = np.asarray(P_lnsnr, dtype=np.float64)
    Q_raw = np.asarray(Q_lnsnr, dtype=np.float64)
    flg = np.asarray(flags, dtype=np.int32)

    good = (
        (flg == 0)
        & np.isfinite(s_raw)
        & np.isfinite(Rs_raw).all(axis=-1)
        & np.isfinite(P_raw).all(axis=(-2, -1))
        & np.isfinite(Q_raw).all(axis=-1)
    )
    s = np.where(good, s_raw, 0.0)
    Rs = np.where(good[:, None], Rs_raw, 0.0)
    P = np.where(good[:, None, None], P_raw, 0.0)
    Q = np.where(good[:, None], Q_raw, 0.0)

    b, db, d2b = smooth_iv_lnsnr_derivatives(s, snr_knee=snr_knee)
    h = w_a[:, None] * e_a
    Rw_iv = (
        b[:, None, None] * Rw_a
        + db[:, None, None] * h[:, :, None] * Rs[:, None, :]
        - db[:, None, None] * P
        - d2b[:, None, None] * h[:, :, None] * Q[:, None, :]
    )
    w_iv = w_a * b
    return np.where(good, w_iv, 0.0), np.where(good[:, None, None], Rw_iv, 0.0)


def _mad_sigma(arr: np.ndarray) -> float:
    if arr.size == 0:
        return 0.0
    med = float(np.median(arr))
    return float(1.482602218505602 * np.median(np.abs(arr - med)))


def _unwrap_ccd_entry(entry: Any) -> tuple[Any, Any]:
    """Split a ``log_exp_headers`` CCD entry into ``(fits.Header, astropy_wcs)``."""
    if isinstance(entry, Mapping) and "header" in entry:
        hdr = entry["header"]
        if isinstance(hdr, (str, bytes)):
            text = hdr.decode("utf-8", "replace") if isinstance(hdr, bytes) else hdr
            hdr = fits.Header.fromstring(text)
        return hdr, entry.get("WCS")
    if isinstance(entry, (str, bytes)):
        text = entry.decode("utf-8", "replace") if isinstance(entry, bytes) else entry
        return fits.Header.fromstring(text, sep="\n"), None
    return entry, None


def _header_flux_scale(header_entry: Any, zero_point: float) -> float:
    """Multiplicative flux scale bringing an exposure header to ``zero_point``."""
    header, _ = _unwrap_ccd_entry(header_entry)
    if header is None:
        return 1.0
    for key in ("FSCALE", "FLXSCALE"):
        if key in header and np.isfinite(header[key]) and float(header[key]) > 0:
            return float(header[key])
    for key in ("PHOT_C", "ZP", "MAGZP"):
        if key in header and np.isfinite(header[key]):
            return float(10.0 ** (-0.4 * (float(header[key]) - zero_point)))
    return 1.0


def _build_galsim_wcs(header_entry: Any) -> galsim.BaseWCS | None:
    """Construct a ``galsim.GSFitsWCS`` from a ``log_exp_headers`` CCD entry."""
    header, _ = _unwrap_ccd_entry(header_entry)
    if header is None:
        return None
    if isinstance(header, Mapping) and "CD1_1" not in header and "PC1_1" not in header:
        return None
    return galsim.GSFitsWCS(header=header)


def _header_jacobian_and_wcs(
    header_entry: Any,
    ra_deg: float,
    dec_deg: float,
    gw_cached: galsim.BaseWCS | None = None,
) -> tuple[np.ndarray, galsim.BaseWCS | None]:
    """Return ``(2x2 GalSim sky Jacobian [arcsec/px], GSFitsWCS | None)``."""
    gw = gw_cached if gw_cached is not None else _build_galsim_wcs(header_entry)
    if gw is None:
        return np.array([[-0.187, 0.0], [0.0, 0.187]], dtype=np.float64), None
    sky_pos = galsim.CelestialCoord(
        ra_deg * galsim.degrees, dec_deg * galsim.degrees
    )
    img_pos = gw.toImage(sky_pos)
    return np.asarray(gw.jacobian(img_pos).getMatrix(), dtype=np.float64), gw


def _project_sky_to_zero_based_rowcol(
    header_entry: Any,
    gw: galsim.BaseWCS | None,
    ra_deg: float,
    dec_deg: float,
) -> tuple[float, float] | None:
    """Project ``(ra_deg, dec_deg)`` to 0-based ``(row, col)`` exposure coordinates."""
    _, astro_wcs = _unwrap_ccd_entry(header_entry)
    if astro_wcs is not None:
        xy = astro_wcs.all_world2pix([[ra_deg, dec_deg]], 0)[0]
        if np.all(np.isfinite(xy)):
            return float(xy[1]), float(xy[0])
    if gw is not None:
        sky_pos = galsim.CelestialCoord(
            ra_deg * galsim.degrees, dec_deg * galsim.degrees
        )
        img_pos = gw.toImage(sky_pos)
        if np.isfinite(img_pos.x) and np.isfinite(img_pos.y):
            return float(img_pos.y - 1.0), float(img_pos.x - 1.0)
    return None


def _extract_psf_array_and_offset(
    psf_entry: Any,
) -> tuple[np.ndarray | None, tuple[float, float]]:
    """Extract unit-sum odd PSF stamp and optional ``OFFSET`` ``(row, col)``."""
    psf_off = (0.0, 0.0)
    if isinstance(psf_entry, Mapping):
        arr = psf_entry.get("VIGNET")
        raw_off = psf_entry.get("OFFSET")
        if raw_off is not None and len(raw_off) == 2:
            r0, c0 = float(raw_off[0]), float(raw_off[1])
            if np.isfinite(r0) and np.isfinite(c0):
                psf_off = (r0, c0)
    else:
        arr = psf_entry
    if arr is None:
        return None, psf_off
    psf = np.asarray(arr, dtype=np.float64)
    if psf.ndim != 2 or not np.all(np.isfinite(psf)) or float(psf.sum()) <= 0.0:
        return None, psf_off
    # Mitigate even-sized PSF stamps by symmetric zero-padding by 1 px so centre is well-defined:
    if psf.shape[0] % 2 == 0 or psf.shape[1] % 2 == 0:
        py = 1 if psf.shape[0] % 2 == 0 else 0
        px = 1 if psf.shape[1] % 2 == 0 else 0
        psf = np.pad(psf, ((0, py), (0, px)), mode="constant")
        psf_off = (psf_off[0] - 0.5 * py, psf_off[1] - 0.5 * px)
    return psf / float(psf.sum()), psf_off


def _estimate_epoch_noise(
    gal_sub: np.ndarray,
    weight: np.ndarray,
    badmask: np.ndarray,
    bkg_rms: np.ndarray | None = None,
) -> float:
    """Estimate scalar per-epoch sky noise sigma on unmasked non-neighbour pixels."""
    good = ~badmask
    if bkg_rms is not None:
        vals = bkg_rms[good & np.isfinite(bkg_rms) & (bkg_rms > 0)]
        if vals.size >= 16:
            return float(np.median(vals))
    w_good = weight[good & np.isfinite(weight) & (weight > 0)]
    if w_good.size >= 16 and not np.all(w_good == w_good.flat[0]):
        return float(1.0 / np.sqrt(np.median(w_good)))
    return _mad_sigma(gal_sub[good])


def _epoch_sort_key(expccd_name: str) -> tuple[tuple[int, int | str], ...]:
    """Deterministic sort key for ``<exp>-<ccd>`` epoch names."""
    parts = str(expccd_name).split("-")
    return tuple((0, int(p)) if p.isdigit() else (1, p) for p in parts)


def tile_seed_offset(file_number_string: str) -> int:
    """Per-tile seed offset ``(tx * 1000 + ty) * 10_000_000`` from ``-TTT-TTT``."""
    m = re.fullmatch(r"-?(\d+)[-.](\d+)", str(file_number_string).strip())
    if not m:
        return 0
    return (int(m.group(1)) * 1000 + int(m.group(2))) * 10_000_000


def _pad_or_crop_stamp(arr: np.ndarray, target_size: int, fill: Any = 0.0) -> np.ndarray:
    """Centre-pad or centre-crop an odd 2D square array to ``(target_size, target_size)``."""
    ny, nx = arr.shape
    if ny == target_size and nx == target_size:
        return arr
    out = np.full((target_size, target_size), fill, dtype=arr.dtype)
    cy, cx = ny // 2, nx // 2
    tc = target_size // 2
    hy = min(cy, tc)
    hx = min(cx, tc)
    y0_src = cy - hy
    y1_src = cy + min(ny - cy, target_size - tc)
    x0_src = cx - hx
    x1_src = cx + min(nx - cx, target_size - tc)
    y0_dst = tc - hy
    x0_dst = tc - hx
    out[y0_dst : y0_dst + (y1_src - y0_src), x0_dst : x0_dst + (x1_src - x0_src)] = arr[
        y0_src:y1_src, x0_src:x1_src
    ]
    return out


def size_cut_tag(sc: float) -> str:
    return f"S{int(round(sc * 1000)):03d}"


def genshear_column_defaults(
    n_rows: int,
    size_cuts: tuple[float, ...] = DEFAULT_SIZE_CUTS,
) -> dict[str, np.ndarray]:
    """Build exact allow-listed ``GS_*`` column dictionary pre-filled with sentinels."""
    cols: dict[str, np.ndarray] = {
        "GS_FLAGS": np.full(n_rows, -1, dtype=np.int32),
        "GS_N_EPOCH_IN": np.zeros(n_rows, dtype=np.int32),
        "GS_N_EPOCH": np.zeros(n_rows, dtype=np.int32),
        "GS_CEN_SRC": np.full(n_rows, -1, dtype=np.int32),
        "GS_E1": np.zeros(n_rows, dtype=np.float64),
        "GS_E2": np.zeros(n_rows, dtype=np.float64),
        "GS_R11": np.zeros(n_rows, dtype=np.float64),
        "GS_R12": np.zeros(n_rows, dtype=np.float64),
        "GS_R21": np.zeros(n_rows, dtype=np.float64),
        "GS_R22": np.zeros(n_rows, dtype=np.float64),
        "GS_LNSNR": np.full(n_rows, np.nan, dtype=np.float64),
        "GS_LNRHO": np.full(n_rows, np.nan, dtype=np.float64),
        "GS_T_PSF": np.full(n_rows, np.nan, dtype=np.float64),
        "GS_R_LNSNR_1": np.zeros(n_rows, dtype=np.float64),
        "GS_R_LNSNR_2": np.zeros(n_rows, dtype=np.float64),
        "GS_P_LNSNR_11": np.zeros(n_rows, dtype=np.float64),
        "GS_P_LNSNR_12": np.zeros(n_rows, dtype=np.float64),
        "GS_P_LNSNR_21": np.zeros(n_rows, dtype=np.float64),
        "GS_P_LNSNR_22": np.zeros(n_rows, dtype=np.float64),
        "GS_Q_LNSNR_1": np.zeros(n_rows, dtype=np.float64),
        "GS_Q_LNSNR_2": np.zeros(n_rows, dtype=np.float64),
    }
    for sc in size_cuts:
        tag = size_cut_tag(sc)
        for prefix in ("GS_W", "GS_WE1", "GS_WE2", "GS_RW11", "GS_RW12", "GS_RW21", "GS_RW22"):
            cols[f"{prefix}_{tag}"] = np.zeros(n_rows, dtype=np.float64)
        for prefix in (
            "GS_W_IV",
            "GS_WE1_IV",
            "GS_WE2_IV",
            "GS_RW11_IV",
            "GS_RW12_IV",
            "GS_RW21_IV",
            "GS_RW22_IV",
        ):
            cols[f"{prefix}_{tag}"] = np.zeros(n_rows, dtype=np.float64)
    return cols


def measure_stamp_batches(
    obj_stamps: list[list[np.ndarray]],
    obj_masks: list[list[np.ndarray]],
    obj_psfs: list[list[np.ndarray]],
    obj_jacs: list[list[np.ndarray]],
    obj_sigs: list[list[float]],
    obj_ids: np.ndarray,
    config: GenshearShapePipeConfig,
    *,
    obj_rel_centres: list[list[tuple[float, float]]] | None = None,
    obj_cen_src: np.ndarray | None = None,
    logger: logging.Logger | None = None,
) -> dict[str, Any]:
    """Run un-dilated ``genshear`` across all objects in memory-bounded chunks."""
    ensure_galsim_odd_stamp_compat()
    if not threads.jax_gpu_visible():
        threads.start_jax_on_cpu()
    from genshear.api import MIN_FOOTPRINT, Config, measure
    from genshear.interface import StampBatch
    from genshear.multiepoch import usable_epochs
    from genshear.selection import Selection

    t0 = time.perf_counter()
    n_obj = len(obj_stamps)
    n_cuts = len(config.size_cuts)

    e_out = np.zeros((n_obj, 2), dtype=np.float64)
    R_out = np.zeros((n_obj, 2, 2), dtype=np.float64)
    flags_out = np.full(n_obj, -1, dtype=np.int32)
    n_ep_in = np.array([len(v) for v in obj_stamps], dtype=np.int32)
    n_ep_used = np.zeros(n_obj, dtype=np.int32)
    cen_src_out = (
        np.zeros(n_obj, dtype=np.int32)
        if obj_cen_src is None
        else np.asarray(obj_cen_src, dtype=np.int32)
    )
    lnsnr_out = np.full(n_obj, np.nan, dtype=np.float64)
    lnrho_out = np.full(n_obj, np.nan, dtype=np.float64)
    Tpsf_out = np.full(n_obj, np.nan, dtype=np.float64)
    R_lnsnr_out = np.zeros((n_obj, 2), dtype=np.float64)
    P_lnsnr_out = np.zeros((n_obj, 2, 2), dtype=np.float64)
    Q_lnsnr_out = np.zeros((n_obj, 2), dtype=np.float64)

    w_out = np.zeros((n_cuts, n_obj), dtype=np.float64)
    we_out = np.zeros((n_cuts, n_obj, 2), dtype=np.float64)
    Rw_out = np.zeros((n_cuts, n_obj, 2, 2), dtype=np.float64)
    w_iv_out = np.zeros((n_cuts, n_obj), dtype=np.float64)
    we_iv_out = np.zeros((n_cuts, n_obj, 2), dtype=np.float64)
    Rw_iv_out = np.zeros((n_cuts, n_obj, 2, 2), dtype=np.float64)

    stamp_sizes = [st.shape[0] for lst in obj_stamps for st in lst]
    psf_sizes = [p.shape[0] for lst in obj_psfs for p in lst]
    stamp_size = int(max(stamp_sizes)) if stamp_sizes else 75
    if stamp_size % 2 == 0:
        stamp_size += 1
    psf_size = int(max(psf_sizes)) if psf_sizes else 51
    if psf_size % 2 == 0:
        psf_size += 1
    half = 0.5 * float(stamp_size - 1)

    # Adapt margin/pad gracefully when compact unit-test stamps (< 45 px) are supplied:
    eff_margin = config.margin
    eff_pad = config.pad
    if stamp_size - 2 * eff_margin < MIN_FOOTPRINT:
        eff_margin = 0
        eff_pad = 0

    cfgs = [
        Config(
            estimator=config.estimator,
            gamma_scale=config.gamma_scale,
            symmetrise=config.symmetrise,
            mask_radius=config.mask_radius,
            margin=eff_margin,
            pad=eff_pad,
            selection=Selection(
                snr=(config.snr_lo, config.snr_hi),
                size=(slo, config.size_hi),
            ),
        )
        for slo in config.size_cuts
    ]
    mask_rad = cfgs[0].mask_radius

    n_measured = 0
    for s0 in range(0, n_obj, config.chunk_size):
        s1 = min(s0 + config.chunk_size, n_obj)
        n_c = s1 - s0
        starts = np.zeros(n_c + 1, dtype=np.int64)
        for i in range(n_c):
            starts[i + 1] = starts[i] + len(obj_stamps[s0 + i])
        ne = int(starts[-1])
        if ne == 0:
            flags_out[s0:s1] = 1
            continue

        imgs = np.empty((ne, stamp_size, stamp_size), dtype=np.float32)
        mks = np.empty((ne, stamp_size, stamp_size), dtype=bool)
        psfs = np.empty((ne, psf_size, psf_size), dtype=np.float32)
        jacs = np.empty((ne, 2, 2), dtype=np.float64)
        sigs = np.empty(ne, dtype=np.float64)
        centres = np.full((ne, 2), half, dtype=np.float64)

        for i in range(n_c):
            a, b = int(starts[i]), int(starts[i + 1])
            if b > a:
                oi = s0 + i
                for slot in range(b - a):
                    imgs[a + slot] = _pad_or_crop_stamp(obj_stamps[oi][slot], stamp_size, 0.0)
                    mks[a + slot] = _pad_or_crop_stamp(obj_masks[oi][slot], stamp_size, True)
                    psfs[a + slot] = _pad_or_crop_stamp(obj_psfs[oi][slot], psf_size, 0.0)
                    jacs[a + slot] = obj_jacs[oi][slot]
                    sigs[a + slot] = obj_sigs[oi][slot]
                    if obj_rel_centres is not None and slot < len(obj_rel_centres[oi]):
                        dr, dc = obj_rel_centres[oi][slot]
                        centres[a + slot, 0] = half + float(dr)
                        centres[a + slot, 1] = half + float(dc)

        usable = usable_epochs(mks, centres, mask_rad)
        for i in range(n_c):
            a, b = int(starts[i]), int(starts[i + 1])
            n_ep_used[s0 + i] = int(usable[a:b].sum()) if b > a else 0

        seeds = np.uint64(config.seed_offset) + obj_ids[s0:s1].astype(np.uint64)
        batch = StampBatch(
            images=imgs,
            masks=mks,
            psfs=psfs,
            jacobians=jacs,
            centres=centres,
            sigma=sigs,
            obj_start=starts,
            seed=seeds,
            object_id=obj_ids[s0:s1],
        )

        for ci, cfg in enumerate(cfgs):
            est = measure(batch, cfg)
            w_arr = np.asarray(est.w, dtype=np.float64)
            e_arr = np.asarray(est.e, dtype=np.float64)
            Rw_arr = np.asarray(est.Rw, dtype=np.float64)
            flg_arr = np.asarray(est.flags, dtype=np.int32)
            extra = est.extra or {}

            lnsnr_c = np.asarray(extra["lnsnr"], dtype=np.float64)
            Rs_c = np.asarray(extra["R_lnsnr"], dtype=np.float64)
            P_c = np.asarray(extra["P_lnsnr"], dtype=np.float64)
            Q_c = np.asarray(extra["Q_lnsnr"], dtype=np.float64)

            w_iv_c, Rw_iv_c = apply_smooth_iv_from_stein_pieces(
                w_arr,
                e_arr,
                Rw_arr,
                lnsnr_c,
                Rs_c,
                P_c,
                Q_c,
                flg_arr,
                snr_knee=config.iv_snr_knee,
            )

            if ci == 0:
                e_out[s0:s1] = e_arr
                R_out[s0:s1] = np.asarray(est.R, dtype=np.float64)
                flags_out[s0:s1] = flg_arr
                lnsnr_out[s0:s1] = lnsnr_c
                R_lnsnr_out[s0:s1] = np.where((flg_arr == 0)[:, None], Rs_c, 0.0)
                P_lnsnr_out[s0:s1] = np.where((flg_arr == 0)[:, None, None], P_c, 0.0)
                Q_lnsnr_out[s0:s1] = np.where((flg_arr == 0)[:, None], Q_c, 0.0)
                for rho_key in ("ln_rho", "ln_size_ratio", "lnrho"):
                    if rho_key in extra:
                        lnrho_out[s0:s1] = np.asarray(extra[rho_key], dtype=np.float64)
                        break
                if "n_epoch_used" in extra:
                    n_ep_used[s0:s1] = np.asarray(extra["n_epoch_used"], dtype=np.int32)
                if "T_psf" in extra:
                    Tpsf_out[s0:s1] = np.asarray(extra["T_psf"], dtype=np.float64)

            w_out[ci, s0:s1] = w_arr
            we_out[ci, s0:s1] = w_arr[:, None] * e_arr
            Rw_out[ci, s0:s1] = Rw_arr

            w_iv_out[ci, s0:s1] = w_iv_c
            we_iv_out[ci, s0:s1] = w_iv_c[:, None] * e_arr
            Rw_iv_out[ci, s0:s1] = Rw_iv_c

        n_measured += int((flags_out[s0:s1] == 0).sum())

    elapsed = time.perf_counter() - t0
    if logger is not None:
        logger.info(
            "genshear measured %d/%d objects across %d size cuts in %.2fs (%.3f ms/obj)",
            n_measured,
            n_obj,
            n_cuts,
            elapsed,
            1e3 * elapsed / max(n_measured, 1),
        )

    return {
        "NUMBER": np.asarray(obj_ids, dtype=np.int64),
        "e": e_out,
        "R": R_out,
        "flags": flags_out,
        "n_ep_in": n_ep_in,
        "n_ep_used": n_ep_used,
        "cen_src": cen_src_out,
        "lnsnr": lnsnr_out,
        "lnrho": lnrho_out,
        "T_psf": Tpsf_out,
        "R_lnsnr": R_lnsnr_out,
        "P_lnsnr": P_lnsnr_out,
        "Q_lnsnr": Q_lnsnr_out,
        "size_cuts": np.asarray(config.size_cuts, dtype=np.float64),
        "iv_snr_knee": float(config.iv_snr_knee),
        "w": w_out,
        "we": we_out,
        "Rw": Rw_out,
        "w_iv": w_iv_out,
        "we_iv": we_iv_out,
        "Rw_iv": Rw_iv_out,
        "elapsed_sec": float(elapsed),
        "n_measured": int(n_measured),
    }


def empty_genshear_result(
    size_cuts: tuple[float, ...] = DEFAULT_SIZE_CUTS,
    iv_snr_knee: float = DEFAULT_IV_SNR_KNEE,
) -> dict[str, Any]:
    """Build a 0-row result dictionary carrying every ``genshear`` column."""
    nc = len(size_cuts)
    return {
        "NUMBER": np.zeros(0, dtype=np.int64),
        "e": np.zeros((0, 2), dtype=np.float64),
        "R": np.zeros((0, 2, 2), dtype=np.float64),
        "flags": np.zeros(0, dtype=np.int32),
        "n_ep_in": np.zeros(0, dtype=np.int32),
        "n_ep_used": np.zeros(0, dtype=np.int32),
        "cen_src": np.zeros(0, dtype=np.int32),
        "lnsnr": np.zeros(0, dtype=np.float64),
        "lnrho": np.zeros(0, dtype=np.float64),
        "T_psf": np.zeros(0, dtype=np.float64),
        "R_lnsnr": np.zeros((0, 2), dtype=np.float64),
        "P_lnsnr": np.zeros((0, 2, 2), dtype=np.float64),
        "Q_lnsnr": np.zeros((0, 2), dtype=np.float64),
        "size_cuts": np.asarray(size_cuts, dtype=np.float64),
        "iv_snr_knee": float(iv_snr_knee),
        "w": np.zeros((nc, 0), dtype=np.float64),
        "we": np.zeros((nc, 0, 2), dtype=np.float64),
        "Rw": np.zeros((nc, 0, 2, 2), dtype=np.float64),
        "w_iv": np.zeros((nc, 0), dtype=np.float64),
        "we_iv": np.zeros((nc, 0, 2), dtype=np.float64),
        "Rw_iv": np.zeros((nc, 0, 2, 2), dtype=np.float64),
        "elapsed_sec": 0.0,
        "n_measured": 0,
    }


def write_genshear_fits(output_path: str | os.PathLike[str], result: Mapping[str, Any]) -> Path:
    """Write ``genshear`` results in ShapePipe FITS binary-table format."""
    out_path = Path(output_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    n_rows = len(result["NUMBER"])
    e = np.asarray(result["e"], dtype=np.float64)
    R = np.asarray(result["R"], dtype=np.float64)
    size_cuts = np.asarray(result["size_cuts"], dtype=np.float64)
    w = np.asarray(result["w"], dtype=np.float64)
    we = np.asarray(result["we"], dtype=np.float64)
    Rw = np.asarray(result["Rw"], dtype=np.float64)
    w_iv = np.asarray(result.get("w_iv", np.zeros_like(w)), dtype=np.float64)
    we_iv = np.asarray(result.get("we_iv", np.zeros_like(we)), dtype=np.float64)
    Rw_iv = np.asarray(result.get("Rw_iv", np.zeros_like(Rw)), dtype=np.float64)
    cen_src = np.asarray(
        result.get("cen_src", np.zeros(n_rows, dtype=np.int32)), dtype=np.int32
    )
    Rs = np.asarray(
        result.get("R_lnsnr", np.zeros((n_rows, 2), dtype=np.float64)),
        dtype=np.float64,
    )
    Ps = np.asarray(
        result.get("P_lnsnr", np.zeros((n_rows, 2, 2), dtype=np.float64)),
        dtype=np.float64,
    )
    Qs = np.asarray(
        result.get("Q_lnsnr", np.zeros((n_rows, 2), dtype=np.float64)),
        dtype=np.float64,
    )

    cols = [
        fits.Column(name="NUMBER", format="K", array=np.asarray(result["NUMBER"], dtype=np.int64)),
        fits.Column(name="GS_FLAGS", format="J", array=np.asarray(result["flags"], dtype=np.int32)),
        fits.Column(name="GS_N_EPOCH_IN", format="J", array=np.asarray(result["n_ep_in"], dtype=np.int32)),
        fits.Column(name="GS_N_EPOCH", format="J", array=np.asarray(result["n_ep_used"], dtype=np.int32)),
        fits.Column(name="GS_CEN_SRC", format="J", array=cen_src),
        fits.Column(name="GS_E1", format="D", array=e[:, 0]),
        fits.Column(name="GS_E2", format="D", array=e[:, 1]),
        fits.Column(name="GS_R11", format="D", array=R[:, 0, 0]),
        fits.Column(name="GS_R12", format="D", array=R[:, 0, 1]),
        fits.Column(name="GS_R21", format="D", array=R[:, 1, 0]),
        fits.Column(name="GS_R22", format="D", array=R[:, 1, 1]),
        fits.Column(name="GS_LNSNR", format="D", array=np.asarray(result["lnsnr"], dtype=np.float64)),
        fits.Column(name="GS_LNRHO", format="D", array=np.asarray(result["lnrho"], dtype=np.float64)),
        fits.Column(name="GS_T_PSF", format="D", array=np.asarray(result["T_psf"], dtype=np.float64)),
        fits.Column(name="GS_R_LNSNR_1", format="D", array=Rs[:, 0]),
        fits.Column(name="GS_R_LNSNR_2", format="D", array=Rs[:, 1]),
        fits.Column(name="GS_P_LNSNR_11", format="D", array=Ps[:, 0, 0]),
        fits.Column(name="GS_P_LNSNR_12", format="D", array=Ps[:, 0, 1]),
        fits.Column(name="GS_P_LNSNR_21", format="D", array=Ps[:, 1, 0]),
        fits.Column(name="GS_P_LNSNR_22", format="D", array=Ps[:, 1, 1]),
        fits.Column(name="GS_Q_LNSNR_1", format="D", array=Qs[:, 0]),
        fits.Column(name="GS_Q_LNSNR_2", format="D", array=Qs[:, 1]),
    ]
    for ci, sc in enumerate(size_cuts):
        tag = size_cut_tag(float(sc))
        cols.extend(
            [
                fits.Column(name=f"GS_W_{tag}", format="D", array=w[ci]),
                fits.Column(name=f"GS_WE1_{tag}", format="D", array=we[ci, :, 0]),
                fits.Column(name=f"GS_WE2_{tag}", format="D", array=we[ci, :, 1]),
                fits.Column(name=f"GS_RW11_{tag}", format="D", array=Rw[ci, :, 0, 0]),
                fits.Column(name=f"GS_RW12_{tag}", format="D", array=Rw[ci, :, 0, 1]),
                fits.Column(name=f"GS_RW21_{tag}", format="D", array=Rw[ci, :, 1, 0]),
                fits.Column(name=f"GS_RW22_{tag}", format="D", array=Rw[ci, :, 1, 1]),
                fits.Column(name=f"GS_W_IV_{tag}", format="D", array=w_iv[ci]),
                fits.Column(name=f"GS_WE1_IV_{tag}", format="D", array=we_iv[ci, :, 0]),
                fits.Column(name=f"GS_WE2_IV_{tag}", format="D", array=we_iv[ci, :, 1]),
                fits.Column(name=f"GS_RW11_IV_{tag}", format="D", array=Rw_iv[ci, :, 0, 0]),
                fits.Column(name=f"GS_RW12_IV_{tag}", format="D", array=Rw_iv[ci, :, 0, 1]),
                fits.Column(name=f"GS_RW21_IV_{tag}", format="D", array=Rw_iv[ci, :, 1, 0]),
                fits.Column(name=f"GS_RW22_IV_{tag}", format="D", array=Rw_iv[ci, :, 1, 1]),
            ]
        )

    hdu = fits.BinTableHDU.from_columns(cols, name="GENSHEAR")
    hdu.header["ELAPSED"] = (float(result.get("elapsed_sec", 0.0)), "Wall seconds in genshear")
    hdu.header["NMEAS"] = (int(result.get("n_measured", 0)), "Measured objects")
    hdu.header["IVKNEE"] = (float(result.get("iv_snr_knee", DEFAULT_IV_SNR_KNEE)), "Smooth IV S/N knee")
    hdu.header["FIXNOISE"] = (False, "No fixnoise added")
    hdu.header["PSFDILAT"] = (False, "No metacal PSF dilation")
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(out_path, overwrite=True)
    return out_path


def _load_external_centroids(
    ext_path: Path,
    obj_ids: np.ndarray,
    ra: np.ndarray,
    dec: np.ndarray,
    max_sep_arcsec: float = 1.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Load decoupled external centroids ``(ra_ext, dec_ext, has_ext)``."""
    n = len(obj_ids)
    ra_ext = np.copy(ra)
    dec_ext = np.copy(dec)
    has_ext = np.zeros(n, dtype=bool)
    if not ext_path.exists() or n == 0:
        return ra_ext, dec_ext, has_ext

    suffix = ext_path.suffix.lower()
    tab_num = None
    tab_ra = None
    tab_dec = None
    if suffix in (".fits", ".fit"):
        with fits.open(ext_path) as hdul:
            data = hdul[1].data
            names = set(data.names)
            if "NUMBER" in names:
                tab_num = np.asarray(data["NUMBER"], dtype=np.int64)
            r_col = "RA_EXT" if "RA_EXT" in names else ("RA" if "RA" in names else "XWIN_WORLD")
            d_col = "DEC_EXT" if "DEC_EXT" in names else ("DEC" if "DEC" in names else "YWIN_WORLD")
            tab_ra = np.asarray(data[r_col], dtype=np.float64)
            tab_dec = np.asarray(data[d_col], dtype=np.float64)
    elif suffix == ".npz":
        z = np.load(ext_path)
        names = set(z.files)
        if "NUMBER" in names:
            tab_num = np.asarray(z["NUMBER"], dtype=np.int64)
        r_col = "RA_EXT" if "RA_EXT" in names else "RA"
        d_col = "DEC_EXT" if "DEC_EXT" in names else "DEC"
        tab_ra = np.asarray(z[r_col], dtype=np.float64)
        tab_dec = np.asarray(z[d_col], dtype=np.float64)
    elif suffix == ".parquet":
        import pyarrow.parquet as pq

        tbl = pq.read_table(ext_path)
        names = set(tbl.column_names)
        if "NUMBER" in names:
            tab_num = tbl["NUMBER"].to_numpy().astype(np.int64)
        r_col = "RA_EXT" if "RA_EXT" in names else "RA"
        d_col = "DEC_EXT" if "DEC_EXT" in names else "DEC"
        tab_ra = tbl[r_col].to_numpy().astype(np.float64)
        tab_dec = tbl[d_col].to_numpy().astype(np.float64)
    else:
        raise ValueError(f"Unsupported external centroid table format: {ext_path}")

    if tab_num is not None:
        id_to_idx = {int(num): idx for idx, num in enumerate(tab_num)}
        for i, oid in enumerate(obj_ids):
            j = id_to_idx.get(int(oid))
            if j is not None and np.isfinite(tab_ra[j]) and np.isfinite(tab_dec[j]):
                ra_ext[i] = float(tab_ra[j])
                dec_ext[i] = float(tab_dec[j])
                has_ext[i] = True
    elif tab_ra is not None and tab_dec is not None and len(tab_ra) > 0:
        valid = np.isfinite(tab_ra) & np.isfinite(tab_dec)
        if np.any(valid):
            tr, td = tab_ra[valid], tab_dec[valid]
            cosd = float(np.cos(np.deg2rad(np.median(dec))))
            tree = cKDTree(np.column_stack([tr * cosd, td]))
            dist, idx = tree.query(
                np.column_stack([ra * cosd, dec]),
                distance_upper_bound=max_sep_arcsec / 3600.0,
            )
            ok = np.isfinite(dist) & (idx < len(tr))
            ra_ext[ok] = tr[idx[ok]]
            dec_ext[ok] = td[idx[ok]]
            has_ext[ok] = True

    return ra_ext, dec_ext, has_ext


class GenshearShapePipe:
    """ShapePipe-native runner class reading ShapePipe SQLite vignets into ``genshear``."""

    def __init__(
        self,
        tile_cat_path: str | os.PathLike[str],
        image_vignet_path: str | os.PathLike[str],
        psf_vignet_path: str | os.PathLike[str],
        weight_vignet_path: str | os.PathLike[str],
        flag_vignet_path: str | os.PathLike[str],
        wcs_headers_path: str | os.PathLike[str],
        output_dir: str | os.PathLike[str],
        file_number_string: str,
        config: GenshearShapePipeConfig,
        *,
        bkg_vignet_path: str | os.PathLike[str] | None = None,
        bkg_rms_vignet_path: str | os.PathLike[str] | None = None,
        external_centroid_path: str | os.PathLike[str] | None = None,
        output_file_pattern: str = "genshear",
        w_log: logging.Logger | None = None,
    ) -> None:
        ensure_galsim_odd_stamp_compat()
        self.tile_cat_path = Path(tile_cat_path)
        self.image_vignet_path = Path(image_vignet_path)
        self.psf_vignet_path = Path(psf_vignet_path)
        self.weight_vignet_path = Path(weight_vignet_path)
        self.flag_vignet_path = Path(flag_vignet_path)
        self.wcs_headers_path = Path(wcs_headers_path)
        self.bkg_vignet_path = Path(bkg_vignet_path) if bkg_vignet_path else None
        self.bkg_rms_vignet_path = (
            Path(bkg_rms_vignet_path) if bkg_rms_vignet_path else None
        )
        self.external_centroid_path = (
            Path(external_centroid_path) if external_centroid_path else None
        )
        self.output_dir = Path(output_dir)
        self.file_number_string = str(file_number_string)
        self.output_file_pattern = str(output_file_pattern)
        self.config = config
        self.w_log = w_log or logging.getLogger(__name__)

    def _read_tile_catalog(
        self,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray | None, np.ndarray | None]:
        with fits.open(self.tile_cat_path) as hdul:
            hdu_idx = 2 if len(hdul) > 2 else 1
            data = hdul[hdu_idx].data
            n_total = len(data) if data is not None else 0
            if n_total == 0:
                empty_i = np.zeros(0, dtype=np.int64)
                empty_f = np.zeros(0, dtype=np.float64)
                return empty_i, empty_f, empty_f, None, None
            rows = chunk_rows(n_total, self.config.id_obj_min, self.config.id_obj_max)
            sub = data[rows.start : rows.stop]
            obj_ids = np.asarray(sub["NUMBER"], dtype=np.int64)
            ra_col = "XWIN_WORLD" if "XWIN_WORLD" in sub.names else "ALPHA_J2000"
            dec_col = "YWIN_WORLD" if "YWIN_WORLD" in sub.names else "DELTA_J2000"
            ra = np.asarray(sub[ra_col], dtype=np.float64)
            dec = np.asarray(sub[dec_col], dtype=np.float64)
            ra_ext_col = (
                np.asarray(sub["RA_EXT"], dtype=np.float64)
                if "RA_EXT" in sub.names
                else None
            )
            dec_ext_col = (
                np.asarray(sub["DEC_EXT"], dtype=np.float64)
                if "DEC_EXT" in sub.names
                else None
            )
        return obj_ids, ra, dec, ra_ext_col, dec_ext_col

    def process(self) -> tuple[dict[str, Any], Path]:
        """Read ShapePipe multi-epoch vignets, measure un-dilated ``genshear``, write FITS."""
        obj_ids, ra, dec, sex_ra_ext, sex_dec_ext = self._read_tile_catalog()
        n_obj = len(obj_ids)
        out_path = (
            self.output_dir / f"{self.output_file_pattern}{self.file_number_string}.fits"
        )
        if n_obj == 0:
            self.w_log.info(
                "epoch cuts: considered=0 masked_fraction=0 "
                "footprint_defect=0 failed=0 objects_emptied=0"
            )
            empty_res = empty_genshear_result(
                size_cuts=self.config.size_cuts,
                iv_snr_knee=self.config.iv_snr_knee,
            )
            write_genshear_fits(out_path, empty_res)
            empty_res["ra"] = ra
            empty_res["dec"] = dec
            return empty_res, out_path

        ra_ext = np.copy(ra)
        dec_ext = np.copy(dec)
        has_ext = np.zeros(n_obj, dtype=bool)
        if self.config.centroid_source == "external":
            if self.external_centroid_path is not None:
                ra_ext, dec_ext, has_ext = _load_external_centroids(
                    self.external_centroid_path, obj_ids, ra, dec
                )
            elif sex_ra_ext is not None and sex_dec_ext is not None:
                ok_ext = np.isfinite(sex_ra_ext) & np.isfinite(sex_dec_ext)
                ra_ext[ok_ext] = sex_ra_ext[ok_ext]
                dec_ext[ok_ext] = sex_dec_ext[ok_ext]
                has_ext = ok_ext

        cen_src_code = np.zeros(n_obj, dtype=np.int32)
        if self.config.centroid_source == "hsm":
            cen_src_code[:] = 2
        elif self.config.centroid_source == "external":
            cen_src_code = np.where(has_ext, 1, 0).astype(np.int32)

        obj_stamps: list[list[np.ndarray]] = [[] for _ in range(n_obj)]
        obj_masks: list[list[np.ndarray]] = [[] for _ in range(n_obj)]
        obj_psfs: list[list[np.ndarray]] = [[] for _ in range(n_obj)]
        obj_jacs: list[list[np.ndarray]] = [[] for _ in range(n_obj)]
        obj_sigs: list[list[float]] = [[] for _ in range(n_obj)]
        obj_rel_centres: list[list[tuple[float, float]]] = [[] for _ in range(n_obj)]

        header_cache: dict[str, Any] = {}
        wcs_cache: dict[str, galsim.BaseWCS | None] = {}
        ep_considered = 0
        ep_masked_fraction = 0
        ep_failed = 0
        obj_had_considered = np.zeros(n_obj, dtype=bool)

        with (
            open_vignet_store(self.image_vignet_path) as img_db,
            open_vignet_store(self.psf_vignet_path) as psf_db,
            open_vignet_store(self.weight_vignet_path) as wgt_db,
            open_vignet_store(self.flag_vignet_path) as flg_db,
            open_vignet_store(self.wcs_headers_path) as wcs_db,
        ):
            bkg_db = open_vignet_store(self.bkg_vignet_path) if self.bkg_vignet_path else None
            rms_db = (
                open_vignet_store(self.bkg_rms_vignet_path)
                if self.bkg_rms_vignet_path
                else None
            )
            try:
                for i, oid in enumerate(obj_ids):
                    key = str(int(oid))
                    if key not in img_db or key not in psf_db:
                        continue
                    img_obj = img_db[key]
                    psf_obj = psf_db[key]
                    if (
                        img_obj == "empty"
                        or psf_obj == "empty"
                        or not isinstance(img_obj, Mapping)
                        or not isinstance(psf_obj, Mapping)
                    ):
                        continue
                    wgt_obj = wgt_db[key] if key in wgt_db and isinstance(wgt_db[key], Mapping) else {}
                    flg_obj = flg_db[key] if key in flg_db and isinstance(flg_db[key], Mapping) else {}
                    bkg_obj = (
                        bkg_db[key]
                        if bkg_db is not None and key in bkg_db and isinstance(bkg_db[key], Mapping)
                        else {}
                    )
                    rms_obj = (
                        rms_db[key]
                        if rms_db is not None and key in rms_db and isinstance(rms_db[key], Mapping)
                        else {}
                    )

                    common_epochs = sorted(
                        set(img_obj.keys()) & set(psf_obj.keys()),
                        key=_epoch_sort_key,
                    )
                    for ep_idx, expccd_name in enumerate(common_epochs):
                        ep_considered += 1
                        obj_had_considered[i] = True
                        epoch = img_obj[expccd_name]
                        psf_entry = psf_obj[expccd_name]
                        psf_arr, psf_off = _extract_psf_array_and_offset(psf_entry)
                        if psf_arr is None:
                            ep_failed += 1
                            continue

                        gal = np.asarray(
                            epoch["VIGNET"] if isinstance(epoch, Mapping) else epoch,
                            dtype=np.float32,
                        )
                        if gal.ndim != 2 or np.all(gal == 0):
                            ep_failed += 1
                            continue
                        if self.config.bkg_sub and expccd_name in bkg_obj:
                            bkg = np.asarray(bkg_obj[expccd_name]["VIGNET"], dtype=np.float32)
                            gal = gal - bkg

                        wgt = (
                            np.asarray(wgt_obj[expccd_name]["VIGNET"], dtype=np.float32)
                            if expccd_name in wgt_obj
                            else np.ones_like(gal)
                        )
                        flg = (
                            np.asarray(flg_obj[expccd_name]["VIGNET"])
                            if expccd_name in flg_obj
                            else np.zeros(gal.shape, dtype=np.int16)
                        )
                        off_tile = (
                            np.asarray(
                                epoch.get("OFF_TILE", np.zeros(gal.shape, dtype=bool)),
                                dtype=bool,
                            )
                            if isinstance(epoch, Mapping)
                            else np.zeros(gal.shape, dtype=bool)
                        )
                        neighbour = (
                            np.asarray(
                                epoch.get("NEIGHBOUR", np.zeros(gal.shape, dtype=bool)),
                                dtype=bool,
                            )
                            if isinstance(epoch, Mapping)
                            else np.zeros(gal.shape, dtype=bool)
                        )
                        seg_ep = (
                            epoch.get("SEG_VIGNET")
                            if isinstance(epoch, Mapping)
                            else None
                        )

                        badmask = (
                            (~np.isfinite(gal))
                            | (~np.isfinite(wgt))
                            | (wgt <= 0)
                            | (flg != 0)
                        )
                        if self.config.mask_off_tile:
                            badmask |= off_tile
                        if float(badmask.mean()) > EPOCH_MASKED_FRACTION_CUT:
                            ep_masked_fraction += 1
                            continue

                        nb_noisefill = np.zeros(gal.shape, dtype=bool)
                        if self.config.blend_handling == "hard_mask":
                            badmask |= neighbour
                        elif self.config.blend_handling in ("uberseg_noisefill", "uberseg"):
                            if seg_ep is not None:
                                nb_noisefill = uberseg_mask(
                                    np.asarray(seg_ep, dtype=np.int32),
                                    int(oid),
                                    self.config.dilate_neighbour,
                                )
                            else:
                                nb_noisefill = neighbour
                        elif self.config.blend_handling == "noisefill":
                            nb_noisefill = neighbour

                        rms = (
                            np.asarray(rms_obj[expccd_name]["VIGNET"], dtype=np.float32)
                            if expccd_name in rms_obj
                            else None
                        )
                        sig = _estimate_epoch_noise(gal, wgt, badmask | nb_noisefill, rms)
                        if not np.isfinite(sig) or sig <= 0.0:
                            ep_failed += 1
                            continue

                        if np.any(nb_noisefill):
                            nb_rng = np.random.default_rng(
                                [int(self.config.seed_offset) + int(oid), ep_idx, 0x5E61]
                            )
                            noise_draw = nb_rng.normal(0.0, sig, size=gal.shape).astype(
                                np.float32
                            )
                            gal = np.where(nb_noisefill & (~badmask), noise_draw, gal)

                        if expccd_name not in header_cache:
                            hdr = wcs_db[expccd_name] if expccd_name in wcs_db else None
                            if hdr is None:
                                parts = re.split("-", expccd_name, maxsplit=1)
                                if len(parts) == 2 and parts[0] in wcs_db:
                                    exp_hdrs = wcs_db[parts[0]]
                                    if isinstance(exp_hdrs, Mapping):
                                        hdr = exp_hdrs.get(
                                            parts[1],
                                            exp_hdrs.get(
                                                int(parts[1])
                                                if parts[1].isdigit()
                                                else parts[1]
                                            ),
                                        )
                                    elif (
                                        isinstance(exp_hdrs, (np.ndarray, list, tuple))
                                        and parts[1].isdigit()
                                    ):
                                        ccd_i = int(parts[1])
                                        hdr = (
                                            exp_hdrs[ccd_i]
                                            if 0 <= ccd_i < len(exp_hdrs)
                                            else None
                                        )
                                if hdr is None:
                                    raise KeyError(
                                        f"No header/WCS for epoch {expccd_name} in {self.wcs_headers_path}"
                                    )
                            header_cache[expccd_name] = hdr
                            wcs_cache[expccd_name] = _build_galsim_wcs(hdr)

                        hdr = header_cache[expccd_name]
                        gw = wcs_cache[expccd_name]
                        use_ra = float(ra_ext[i]) if has_ext[i] else float(ra[i])
                        use_dec = float(dec_ext[i]) if has_ext[i] else float(dec[i])
                        fscale = _header_flux_scale(hdr, self.config.zero_point)
                        jac, _ = _header_jacobian_and_wcs(
                            hdr, use_ra, use_dec, gw_cached=gw
                        )

                        # Determine sub-pixel centroid offset [cen_row, cen_col] relative to stamp centre:
                        cen_row, cen_col = 0.0, 0.0
                        if self.config.centroid_source == "hsm":
                            gal_clean = np.where(badmask, 0.0, gal).astype(np.float64)
                            try:
                                hsm_res = galsim.hsm.FindAdaptiveMom(
                                    galsim.Image(gal_clean, scale=1.0), strict=False
                                )
                                if hsm_res.error_message == "":
                                    dc = (
                                        hsm_res.moments_centroid
                                        - galsim.Image(gal_clean, scale=1.0).center
                                    )
                                    cen_row, cen_col = float(dc.y), float(dc.x)
                            except Exception:
                                cen_row, cen_col = 0.0, 0.0
                        elif (
                            self.config.centroid_source == "external"
                            and has_ext[i]
                            and isinstance(epoch, Mapping)
                            and "INT_POS" in epoch
                        ):
                            proj = _project_sky_to_zero_based_rowcol(
                                hdr, gw, float(ra_ext[i]), float(dec_ext[i])
                            )
                            if proj is not None:
                                int_pos = epoch["INT_POS"]
                                cen_row = float(proj[0]) - float(int_pos[0])
                                cen_col = float(proj[1]) - float(int_pos[1])
                            elif "OFFSET" in epoch and epoch["OFFSET"] is not None:
                                cen_row = float(epoch["OFFSET"][0])
                                cen_col = float(epoch["OFFSET"][1])
                        elif isinstance(epoch, Mapping) and epoch.get("OFFSET") is not None:
                            cen_row = float(epoch["OFFSET"][0])
                            cen_col = float(epoch["OFFSET"][1])

                        rel_row = cen_row - psf_off[0]
                        rel_col = cen_col - psf_off[1]

                        st = np.where(badmask, 0.0, gal * fscale).astype(np.float32)
                        obj_stamps[i].append(st)
                        obj_masks[i].append(badmask)
                        obj_psfs[i].append(psf_arr.astype(np.float32))
                        obj_jacs[i].append(jac)
                        obj_sigs[i].append(float(sig * fscale))
                        obj_rel_centres[i].append((rel_row, rel_col))
            finally:
                if bkg_db is not None:
                    bkg_db.close()
                if rms_db is not None:
                    rms_db.close()

        result = measure_stamp_batches(
            obj_stamps,
            obj_masks,
            obj_psfs,
            obj_jacs,
            obj_sigs,
            obj_ids,
            self.config,
            obj_rel_centres=obj_rel_centres,
            obj_cen_src=cen_src_code,
            logger=self.w_log,
        )
        ep_footprint_defect = int(np.sum(result["n_ep_in"] - result["n_ep_used"]))
        ep_objects_emptied = int(np.sum(obj_had_considered & (result["n_ep_used"] == 0)))
        self.w_log.info(
            f"epoch cuts: considered={ep_considered} "
            f"masked_fraction={ep_masked_fraction} "
            f"footprint_defect={ep_footprint_defect} "
            f"failed={ep_failed} "
            f"objects_emptied={ep_objects_emptied}"
        )
        write_genshear_fits(out_path, result)
        result["ra"] = ra
        result["dec"] = dec
        return result, out_path
