"""EXPOSURE DATA LOADER FOR JAX PIXEL PSF.

Loads all valid CCDs of a MegaCam exposure into a single unified sky-aligned
focal-plane pixel frame (top-half CCDs rotated 180 deg and sub-pixel offsets
negated), so every spin-0/1/2/3/4 pixel mode, PCA wing residual, and optical
aberration is continuous across the full 40-CCD focal plane.
"""

from dataclasses import dataclass, field
import io
import os
import re
import tarfile
import warnings
from pathlib import Path
from typing import Dict, Optional, Sequence

import numpy as np
from astropy.io import fits
from astropy.wcs import FITSFixedWarning, WCS
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore", category=FITSFixedWarning)

from shapepipe.modules.psfex_interp_package.psfex_interp import (
    sextractor_vignet_offsets,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R

ARCMIN = 0.187 / 60.0  # arcmin per MegaCam pixel
DEFAULT_MAX_STARS_PER_CCD = 200


class EmptyExposureError(RuntimeError):
    """Raised when an exposure's star catalogues hold no rows."""


@dataclass
class ExposureData:
    """All stars and optional PSFEx/rc.2 models for one MegaCam exposure."""

    eid: int
    vignets: np.ndarray        # (N, H, W) float32, sky-aligned FP frame, masked=0
    masks: np.ndarray          # (N, H, W) bool, sky-aligned FP frame, True=valid
    sky_std: np.ndarray        # (N,) float64, per-CCD robust sky noise [ADU]
    gain: np.ndarray           # (N,) float64, header GAIN [e-/ADU]
    offsets_fp: np.ndarray     # (N, 2) float64, sub-pixel (dx, dy) in FP frame
    offsets_ccd: np.ndarray    # (N, 2) float64, sub-pixel (dx, dy) in CCD frame
    pos_ccd: np.ndarray        # (N, 2) float64, (XWIN_IMAGE, YWIN_IMAGE)
    u_fp: np.ndarray           # (N,) float64, FP-aligned CCD u in [-1, 1]
    v_fp: np.ndarray           # (N,) float64, FP-aligned CCD v in [-1, 1]
    fx: np.ndarray             # (N,) float64, focal-plane x [pix]
    fy: np.ndarray             # (N,) float64, focal-plane y [pix]
    xa: np.ndarray             # (N,) float64, focal-plane x [arcmin]
    ya: np.ndarray             # (N,) float64, focal-plane y [arcmin]
    ccd: np.ndarray            # (N,) int32, MegaCam CCD id [0..39]
    reserve: np.ndarray        # (N,) bool, True=held-out reserve, False=train
    acc: np.ndarray            # (N,) bool, PSFEx FLAGS_PSF==0 (True for reserve)
    snr: np.ndarray            # (N,) float64, SNR_WIN
    mag: np.ndarray            # (N,) float64, MAG_AUTO
    flux_auto: np.ndarray      # (N,) float64, FLUX_AUTO
    ra: np.ndarray             # (N,) float64, XWIN_WORLD
    dec: np.ndarray            # (N,) float64, YWIN_WORLD
    wcs_jac: np.ndarray        # (N, 2, 2) float64, local sky Jacobian in CCD frame
    ccd_info: Dict[int, dict] = field(default_factory=dict)
    obs_geom: Dict[str, float] = field(default_factory=dict)
    r_i: Optional[np.ndarray] = None
    g_r: Optional[np.ndarray] = None
    g_i: Optional[np.ndarray] = None
    b_ln: Optional[np.ndarray] = None
    v_dcr_45: Optional[np.ndarray] = None
    chrom_valid: Optional[np.ndarray] = None
    external_reserve_ccds: frozenset[int] = field(default_factory=frozenset)

    @property
    def n_stars(self) -> int:
        return int(len(self.ccd))

    @property
    def stamp_size(self) -> int:
        return int(self.vignets.shape[-1])


def _ccd_id(name: str) -> int:
    m = re.search(r"-(\d+)\.[^.]+$", name)
    if m is None:
        raise ValueError(f"Cannot parse CCD id from {name!r}")
    return int(m.group(1))


def _exp_id(name: str) -> int:
    m = re.search(r"(\d{7})", name)
    return int(m.group(1)) if m is not None else 0


def _local_jacobians(imhead_cards, pos_ccd: np.ndarray) -> np.ndarray:
    """Vectorized local 2x2 WCS Jacobian ``[[dudx, dudy], [dvdx, dvdy]]`` [arcsec/pix].

    Matches ``galsim.AstropyWCS(wcs=WCS(hdr)).local(pos).jacobian().getMatrix()``
    (where ``u = -dRA * cos(Dec)``, ``v = +dDec`` in arcsec) to < 1e-7 in a
    single vectorized ``all_pix2world`` call (~500x faster than per-star GalSim
    loops).
    """
    n = len(pos_ccd)
    if n == 0:
        return np.zeros((0, 2, 2), dtype=np.float64)
    hdr = (
        imhead_cards
        if isinstance(imhead_cards, fits.Header)
        else fits.Header.fromstring("\n".join(imhead_cards), sep="\n")
    )
    w = WCS(hdr)
    eps = 0.01  # 0.01 px central difference -> ~1e-10 truncation error
    x = pos_ccd[:, 0]
    y = pos_ccd[:, 1]
    # Stack 5 evaluation points per star into one vectorized wcslib call
    xs = np.concatenate([x, x + eps, x - eps, x, x])
    ys = np.concatenate([y, y, y, y + eps, y - eps])
    ra, dec = w.all_pix2world(xs, ys, 1)

    ra0, dec0 = ra[:n], dec[:n]
    ra_xp, dec_xp = ra[n : 2 * n], dec[n : 2 * n]
    ra_xm, dec_xm = ra[2 * n : 3 * n], dec[2 * n : 3 * n]
    ra_yp, dec_yp = ra[3 * n : 4 * n], dec[3 * n : 4 * n]
    ra_ym, dec_ym = ra[4 * n : 5 * n], dec[4 * n : 5 * n]

    def _dra(a, b):
        d = a - b
        return (d + 180.0) % 360.0 - 180.0

    cos_dec = np.cos(np.deg2rad(dec0))
    scale = 3600.0 / (2.0 * eps)
    # GalSim tangent-plane convention: u increases West (-RA * cos(Dec)), v increases North (+Dec)
    jacs = np.empty((n, 2, 2), dtype=np.float64)
    jacs[:, 0, 0] = -_dra(ra_xp, ra_xm) * cos_dec * scale
    jacs[:, 0, 1] = -_dra(ra_yp, ra_ym) * cos_dec * scale
    jacs[:, 1, 0] = (dec_xp - dec_xm) * scale
    jacs[:, 1, 1] = (dec_yp - dec_ym) * scale
    return jacs


def _robust_sky_std(vignets: np.ndarray, valid: np.ndarray, r_min: float = 20.0) -> float:
    """Clipped MAD sky noise std from the outer annulus ``r > r_min`` of a CCD's stars."""
    ny, nx = vignets.shape[1:]
    yy, xx = np.mgrid[:ny, :nx]
    outer = np.hypot(xx - nx // 2, yy - ny // 2) > r_min
    vals = vignets[:, outer][valid[:, outer]]
    if len(vals) < 50:
        vals = vignets[valid]
    med = float(np.median(vals))
    mad = 1.4826 * float(np.median(np.abs(vals - med)))
    inliers = vals[np.abs(vals - med) < 3.0 * max(mad, 1e-6)]
    if len(inliers) >= 50:
        med = float(np.median(inliers))
        mad = 1.4826 * float(np.median(np.abs(inliers - med)))
    return max(mad, 1e-3)


def _parse_datasec(hdr) -> tuple[int, int, int, int]:
    """Return 0-indexed active pixel bounds ``(x_lo, x_hi, y_lo, y_hi)`` from DATASEC."""
    raw = str(hdr.get("DATASEC", "[33:2080,1:4612]"))
    m = re.search(r"\[\s*(\d+)\s*:\s*(\d+)\s*,\s*(\d+)\s*:\s*(\d+)\s*\]", raw)
    if m is None:
        return 32, 2080, 0, 4612
    x1, x2, y1, y2 = (int(m.group(i)) for i in range(1, 5))
    return x1 - 1, x2, y1 - 1, y2


def _vignet_valid_mask(
    vig: np.ndarray,
    bary: np.ndarray,
    datasec: tuple[int, int, int, int],
) -> np.ndarray:
    """True for unmasked star vignet pixels lying strictly inside active CCD DATASEC."""
    valid = vig > -1e29
    _, H, W = vig.shape
    x_lo, x_hi, y_lo, y_hi = datasec
    xc = np.floor(bary[:, 0] - 1.0 + 0.49999).astype(np.int64)
    yc = np.floor(bary[:, 1] - 1.0 + 0.49999).astype(np.int64)
    col_x = xc[:, None] + (np.arange(W, dtype=np.int64) - W // 2)[None, :]
    row_y = yc[:, None] + (np.arange(H, dtype=np.int64) - H // 2)[None, :]
    in_x = (col_x >= x_lo) & (col_x < x_hi)
    in_y = (row_y >= y_lo) & (row_y < y_hi)
    return valid & in_y[:, :, None] & in_x[:, None, :]


def read_star_fits(source: str | Path | bytes, *, compute_wcs_jac: bool = True) -> Optional[dict]:
    """Read one CCD's star FITS_LDAC catalogue from a path or raw bytes."""
    from shapepipe.modules.jax_psf_package.chromatic import exposure_geometry_from_header

    opener = io.BytesIO(source) if isinstance(source, (bytes, bytearray)) else source
    with fits.open(opener) as hdul:
        imhead_cards = hdul["LDAC_IMHEAD"].data[0][0]
        hdr = fits.Header.fromstring("\n".join(imhead_cards), sep="\n")
        gain = float(hdr.get("GAIN", 1.585))
        datasec = _parse_datasec(hdr)
        d = hdul["LDAC_OBJECTS"].data
        if len(d) == 0:
            return None
        n = len(d)
        names = set(d.names)
        vig = np.array(d["VIGNET"], dtype=np.float32)
        pos = np.column_stack([d["XWIN_IMAGE"], d["YWIN_IMAGE"]]).astype(np.float64)
        bary = np.column_stack([d["X_IMAGE"], d["Y_IMAGE"]]).astype(np.float64)
        off = sextractor_vignet_offsets(pos, bary)
        snr = np.asarray(d["SNR_WIN"], dtype=np.float64)
        mag = np.asarray(d["MAG_AUTO"], dtype=np.float64) if "MAG_AUTO" in names else np.full(n, 20.0)
        flux = np.asarray(d["FLUX_AUTO"], dtype=np.float64) if "FLUX_AUTO" in names else np.full(n, 1e4)
        ra = np.asarray(d["XWIN_WORLD"], dtype=np.float64) if "XWIN_WORLD" in names else np.zeros(n)
        dec = np.asarray(d["YWIN_WORLD"], dtype=np.float64) if "YWIN_WORLD" in names else np.zeros(n)
        g_i = np.asarray(d["GI_COLOR"], dtype=np.float64) if "GI_COLOR" in names else None
        r_i = np.asarray(d["RI_COLOR"], dtype=np.float64) if "RI_COLOR" in names else None
        g_r = np.asarray(d["GR_COLOR"], dtype=np.float64) if "GR_COLOR" in names else None
        gaia_binary = (
            np.asarray(d["GAIA_BINARY"], dtype=np.int16)
            if "GAIA_BINARY" in names
            else np.zeros(n, dtype=np.int16)
        )
        jacs = _local_jacobians(imhead_cards, pos) if compute_wcs_jac else np.zeros((n, 2, 2), dtype=np.float64)
        obs_geom = exposure_geometry_from_header(hdr)
    return dict(
        vig=vig, pos=pos, bary=bary, off=off, snr=snr, mag=mag, flux=flux,
        ra=ra, dec=dec, jacs=jacs, gain=gain, datasec=datasec, obs_geom=obs_geom,
        g_i=g_i, r_i=r_i, g_r=g_r, gaia_binary=gaia_binary,
    )


def _read_psf_bytes(raw_bytes: bytes, ccd: int):
    with fits.open(io.BytesIO(raw_bytes)) as hdul:
        hdr = hdul[1].header
        deg = int(hdr.get("POLDEG1") or 0)
        n_acc = int(hdr.get("ACCEPTED", 0))
        chi2 = float(hdr.get("CHI2", 999.0))
        if deg != 2 or n_acc < 20 or chi2 > 10.0:
            return None
        B_loc = np.array(hdul[1].data[0][0], dtype=np.float64)
        z = (
            float(hdr["POLZERO1"]),
            float(hdr["POLSCAL1"]),
            float(hdr["POLZERO2"]),
            float(hdr["POLSCAL2"]),
        )
        samp = float(hdr["PSF_SAMP"])
        M = R.psfex_to_ortho_matrix(*z)
        L_loc = np.tensordot(M, B_loc, axes=(1, 0))
        L_glob = R.local_to_global(L_loc, ccd)
        info = dict(
            B_loc=B_loc,
            L_loc=L_loc,
            L_glob=L_glob,
            M=M,
            z=z,
            sampling=samp,
            n_acc=n_acc,
            chi2=chi2,
            star_field=np.array(hdul["STAR_FIELD"].data, dtype=np.float64)
            if "STAR_FIELD" in hdul
            else None,
            star_field_stamps=np.array(hdul["STAR_FIELD_STAMPS"].data, dtype=np.float64)
            if "STAR_FIELD_STAMPS" in hdul
            else None,
        )
    return info


def _read_psfex_cat_bytes(raw_bytes: bytes) -> np.ndarray:
    with fits.open(io.BytesIO(raw_bytes)) as hdul:
        o = hdul["LDAC_OBJECTS"].data
        acc = o["VECTOR_CONTEXT"][o["FLAGS_PSF"] == 0]
        return np.asarray(acc, dtype=np.float64)[:, :2]


def _append_ccd_rows(
    rows: list,
    c: int,
    tr: dict,
    te: Optional[dict],
    acc_xy: Optional[np.ndarray],
) -> None:
    """Transform one CCD's train (and optional reserve) catalogues into sky-aligned FP rows."""
    tr_valid = _vignet_valid_mask(tr["vig"], tr["bary"], tr["datasec"])
    ccd_sky = _robust_sky_std(tr["vig"], tr_valid)

    top = R.is_top_ccd(c)
    sign = -1.0 if top else 1.0
    cx, cy = R.ccd_center_fp(c)

    for is_res, block in ((False, tr), (True, te)):
        if block is None:
            continue
        k = len(block["snr"])
        valid = _vignet_valid_mask(block["vig"], block["bary"], block["datasec"])
        vig = np.where(valid, block["vig"], 0.0).astype(np.float32)
        off_ccd = block["off"]
        if top:
            vig = vig[:, ::-1, ::-1].copy()
            valid = valid[:, ::-1, ::-1].copy()
            off_fp = -off_ccd
        else:
            off_fp = off_ccd.copy()

        u_loc, v_loc = R.ccd_coordinates(block["pos"])
        u_fp = sign * u_loc
        v_fp = sign * v_loc
        fx = cx + u_fp * R.LX
        fy = cy + v_fp * R.LY

        if not is_res and acc_xy is not None and len(acc_xy) > 0:
            dists = cKDTree(acc_xy).query(block["pos"])[0]
            acc = dists < 0.5
        else:
            acc = np.ones(k, dtype=bool)
        if block.get("gaia_binary") is not None:
            acc = acc & (block["gaia_binary"] == 0)

        rows.append(
            dict(
                vignets=vig,
                masks=valid,
                sky_std=np.full(k, ccd_sky, dtype=np.float64),
                gain=np.full(k, block["gain"], dtype=np.float64),
                offsets_fp=off_fp,
                offsets_ccd=off_ccd,
                pos_ccd=block["pos"],
                u_fp=u_fp,
                v_fp=v_fp,
                fx=fx,
                fy=fy,
                xa=fx * ARCMIN,
                ya=fy * ARCMIN,
                ccd=np.full(k, c, dtype=np.int32),
                reserve=np.full(k, is_res, dtype=bool),
                acc=acc,
                snr=block["snr"],
                mag=block["mag"],
                flux_auto=block["flux"],
                ra=block["ra"],
                dec=block["dec"],
                wcs_jac=block["jacs"],
                g_i=block["g_i"] if block.get("g_i") is not None else np.full(k, np.nan, dtype=np.float64),
                r_i=block["r_i"] if block.get("r_i") is not None else np.full(k, np.nan, dtype=np.float64),
                g_r=block["g_r"] if block.get("g_r") is not None else np.full(k, np.nan, dtype=np.float64),
            )
        )


def _subsample_star_dict(d: Optional[dict], max_n: int, seed: int) -> Optional[dict]:
    """Deterministically draw at most ``max_n`` stars uniformly across magnitudes."""
    if d is None:
        return None
    n = len(d["pos"])
    if max_n <= 0:
        return None
    if n <= max_n:
        return d
    idx = np.sort(
        np.random.RandomState(seed % (2**32)).choice(n, size=max_n, replace=False)
    )
    return {
        k: (v[idx] if isinstance(v, np.ndarray) and len(v) == n else v)
        for k, v in d.items()
    }


def _assemble_exposure(
    eid: int,
    train_sources: Dict[int, str | Path | bytes],
    reserve_sources: Optional[Dict[int, str | Path | bytes]] = None,
    psf_bytes_by_ccd: Optional[Dict[int, bytes]] = None,
    cat_bytes_by_ccd: Optional[Dict[int, bytes]] = None,
    require_psf: bool = True,
    train_only: bool = False,
    compute_wcs_jac: bool = True,
    max_stars_per_ccd: Optional[int] = None,
) -> ExposureData:
    ccds = sorted(train_sources.keys())
    if require_psf and psf_bytes_by_ccd is not None:
        ccds = sorted(set(ccds) & set(psf_bytes_by_ccd))

    ccd_info: Dict[int, dict] = {}
    obs_geom: Dict[str, float] = {}
    external_reserve_ccds = set()
    rows = []
    for c in ccds:
        info = None
        if psf_bytes_by_ccd is not None and c in psf_bytes_by_ccd:
            info = _read_psf_bytes(psf_bytes_by_ccd[c], c)
            if require_psf and info is None:
                continue
        tr = read_star_fits(train_sources[c], compute_wcs_jac=compute_wcs_jac)
        if tr is None:
            continue
        te = (
            None
            if (train_only or not reserve_sources or c not in reserve_sources)
            else read_star_fits(reserve_sources[c], compute_wcs_jac=compute_wcs_jac)
        )
        if te is not None and len(te["pos"]) > 0:
            external_reserve_ccds.add(c)
        if max_stars_per_ccd is not None and max_stars_per_ccd > 0:
            tr = _subsample_star_dict(tr, max_stars_per_ccd, eid * 100 + c)
            rem = max(0, max_stars_per_ccd - len(tr["pos"]))
            te = _subsample_star_dict(te, rem, eid * 100 + c + 1000)
        if not obs_geom and tr.get("obs_geom"):
            obs_geom = tr["obs_geom"]
        if info is not None:
            ccd_info[c] = info

        acc_xy = (
            _read_psfex_cat_bytes(cat_bytes_by_ccd[c])
            if (cat_bytes_by_ccd is not None and c in cat_bytes_by_ccd)
            else None
        )
        _append_ccd_rows(rows, c, tr, te, acc_xy)

    if not rows:
        raise EmptyExposureError(f"No valid CCDs/stars loaded for exposure {eid}")

    merged = {k: np.concatenate([r[k] for r in rows], axis=0) for k in rows[0]}
    return _finalize_exposure_colours(
        ExposureData(
            eid=eid,
            ccd_info=ccd_info,
            obs_geom=obs_geom,
            external_reserve_ccds=frozenset(external_reserve_ccds),
            **merged,
        )
    )


def load_exposure_from_tar(
    tar_path: str | Path,
    require_psf: bool = True,
    *,
    train_only: bool = False,
    compute_wcs_jac: bool = True,
) -> ExposureData:
    """Load an exposure directly from a captured exposure tar archive."""
    tar_path = Path(tar_path)
    eid = _exp_id(tar_path.name)
    tr_b, te_b, psf_b, cat_b = {}, {}, {}, {}
    with tarfile.open(tar_path) as tf:
        for member in tf.getmembers():
            if not member.isfile():
                continue
            bn = Path(member.name).name
            if bn.startswith(("star_split_ratio_90-", "star_split_ratio_100-")) and bn.endswith(".fits"):
                tr_b[_ccd_id(bn)] = tf.extractfile(member).read()
            elif (not train_only) and bn.startswith("star_split_ratio_10-") and bn.endswith(".fits"):
                te_b[_ccd_id(bn)] = tf.extractfile(member).read()
            elif bn.endswith(".psf"):
                psf_b[_ccd_id(bn)] = tf.extractfile(member).read()
            elif bn.startswith("psfex_cat-") and bn.endswith(".cat"):
                cat_b[_ccd_id(bn)] = tf.extractfile(member).read()
    return _assemble_exposure(
        eid, tr_b, te_b if not train_only else None, psf_b, cat_b,
        require_psf=require_psf, train_only=train_only, compute_wcs_jac=compute_wcs_jac,
    )


def load_exposure_from_files(
    train_paths: Sequence[str | Path],
    reserve_paths: Optional[Sequence[str | Path]] = None,
    psf_paths: Optional[Sequence[str | Path]] = None,
    cat_paths: Optional[Sequence[str | Path]] = None,
    require_psf: bool = False,
    *,
    train_only: bool = False,
    compute_wcs_jac: bool = False,
    max_stars_per_ccd: Optional[int] = DEFAULT_MAX_STARS_PER_CCD,
) -> ExposureData:
    """Load an exposure from ShapePipe's per-CCD file paths."""
    eid = _exp_id(Path(train_paths[0]).name) if train_paths else 0
    tr_map = {_ccd_id(Path(p).name): Path(p) for p in train_paths}
    te_map = (
        None
        if (train_only or not reserve_paths)
        else {_ccd_id(Path(p).name): Path(p) for p in reserve_paths}
    )
    psf_b = (
        {_ccd_id(Path(p).name): Path(p).read_bytes() for p in psf_paths}
        if psf_paths
        else None
    )
    cat_b = (
        {_ccd_id(Path(p).name): Path(p).read_bytes() for p in cat_paths}
        if cat_paths
        else None
    )
    return _assemble_exposure(
        eid, tr_map, te_map, psf_b, cat_b,
        require_psf=require_psf, train_only=train_only, compute_wcs_jac=compute_wcs_jac,
        max_stars_per_ccd=max_stars_per_ccd,
    )


def load_exposure(source: str | Path) -> ExposureData:
    """Load an exposure's stars from a tar or a directory of ``star_split_ratio_*`` catalogues."""
    source = Path(source)
    if not source.is_dir():
        return load_exposure_from_tar(source, require_psf=False, compute_wcs_jac=False)
    fitted = [p for r in (90, 100) for p in sorted(source.glob(f"star_split_ratio_{r}-*.fits"))]
    reserve = sorted(source.glob("star_split_ratio_10-*.fits"))
    return load_exposure_from_files(fitted, reserve)


def load_exposure_from_ccds(
    ccds: Dict[int, dict],
    *,
    train_only: bool = False,
    max_stars_per_ccd: Optional[int] = DEFAULT_MAX_STARS_PER_CCD,
) -> ExposureData:
    """Assemble sky-aligned ExposureData from ``psfex_reg``'s per-CCD dict.

    When ``train_only=True``, reserve star catalogues are never opened or read,
    guaranteeing strict zero star overlap between disjoint star-split halves.
    """
    ccd_info = {}
    obs_geom = {}
    external_reserve_ccds = set()
    rows = []
    for c in sorted(ccds):
        item = ccds[c]
        if item.get("modes") is not None:
            L_loc = np.asarray(item["modes"], dtype=np.float64)
            ccd_info[c] = dict(
                L_loc=L_loc,
                L_glob=R.local_to_global(L_loc, c),
                sampling=float(item["sampling"]),
            )
        tr = read_star_fits(item["train"], compute_wcs_jac=False)
        if tr is None:
            continue
        te = (
            None
            if train_only
            else (
                read_star_fits(item["reserve"], compute_wcs_jac=False)
                if item.get("reserve") and os.path.exists(item["reserve"])
                else None
            )
        )
        if te is not None and len(te["pos"]) > 0:
            external_reserve_ccds.add(c)
        if max_stars_per_ccd is not None and max_stars_per_ccd > 0:
            tr = _subsample_star_dict(tr, max_stars_per_ccd, c)
            rem = max(0, max_stars_per_ccd - len(tr["pos"]))
            te = _subsample_star_dict(te, rem, c + 1000)
        if not obs_geom and tr.get("obs_geom"):
            obs_geom = tr["obs_geom"]
        acc_xy = (
            np.asarray(item["accepted"], dtype=np.float64)
            if item.get("accepted") is not None
            else None
        )
        _append_ccd_rows(rows, c, tr, te, acc_xy)

    if not rows:
        raise RuntimeError("No valid stars found across exposure CCDs")
    merged = {k: np.concatenate([r[k] for r in rows], axis=0) for k in rows[0]}
    return _finalize_exposure_colours(
        ExposureData(
            eid=0,
            ccd_info=ccd_info,
            obs_geom=obs_geom,
            external_reserve_ccds=frozenset(external_reserve_ccds),
            **merged,
        )
    )


def _finalize_exposure_colours(exp: ExposureData) -> ExposureData:
    """Populate ``(b_ln, v_dcr_45, chrom_valid)`` if any catalogue colour columns were present."""
    from shapepipe.modules.jax_psf_package.chromatic import (
        V_DCR_REF_ARCSEC2,
        spectral_moments_for_stars,
    )

    has_any = any(
        arr is not None and np.any(np.isfinite(arr))
        for arr in (exp.r_i, exp.g_r, exp.g_i)
    )
    if has_any:
        moms = spectral_moments_for_stars(r_i=exp.r_i, g_r=exp.g_r, g_i=exp.g_i)
        valid = np.asarray(moms["valid"], dtype=bool)
        if np.any(valid):
            exp.b_ln = np.where(valid, moms["b_ln"], 0.0)
            exp.v_dcr_45 = np.where(valid, moms["v_dcr_45"], V_DCR_REF_ARCSEC2)
            exp.chrom_valid = valid
            return exp
    exp.r_i = exp.g_r = exp.g_i = None
    exp.b_ln = exp.v_dcr_45 = exp.chrom_valid = None
    return exp


def attach_star_colours(
    exp: ExposureData,
    colour_rows,
    *,
    max_pix_sep: float = 1.0,
) -> ExposureData:
    """Attach per-star colours ``(r_i, g_r, g_i)`` and MegaCam r-band spectral moments
    ``(b_ln, v_dcr_45)`` to ``exp`` from a per-exposure DataFrame or dict matching
    ``star_colours_716`` (columns: ``ccd, reserve, x_img, y_img, r_i, g_r, g_i``).
    """
    from shapepipe.modules.jax_psf_package.chromatic import (
        V_DCR_REF_ARCSEC2,
        spectral_moments_for_stars,
    )

    N = exp.n_stars
    r_i = np.full(N, np.nan, dtype=np.float64)
    g_r = np.full(N, np.nan, dtype=np.float64)
    g_i = np.full(N, np.nan, dtype=np.float64)

    if colour_rows is not None and len(colour_rows["ccd"]) > 0:
        if "eid" in colour_rows and int(exp.eid) != 0:
            sel_e_id = np.asarray(colour_rows["eid"], dtype=np.int64) == int(exp.eid)
        else:
            sel_e_id = slice(None)
        c_ccd = np.asarray(colour_rows["ccd"], dtype=np.int32)[sel_e_id]
        c_res = np.asarray(colour_rows["reserve"], dtype=bool)[sel_e_id]
        c_xy = np.column_stack([
            np.asarray(colour_rows["x_img"], dtype=np.float64)[sel_e_id],
            np.asarray(colour_rows["y_img"], dtype=np.float64)[sel_e_id],
        ])
        c_ri = np.asarray(colour_rows["r_i"], dtype=np.float64)[sel_e_id]
        c_gr = np.asarray(colour_rows["g_r"], dtype=np.float64)[sel_e_id]
        c_gi = np.asarray(colour_rows["g_i"], dtype=np.float64)[sel_e_id]

        for c_id in np.unique(exp.ccd):
            for is_res in (False, True):
                sel_e = np.flatnonzero((exp.ccd == c_id) & (exp.reserve == is_res))
                sel_c = np.flatnonzero((c_ccd == c_id) & (c_res == is_res))
                if len(sel_e) == 0 or len(sel_c) == 0:
                    continue
                d, idx = cKDTree(c_xy[sel_c]).query(exp.pos_ccd[sel_e])
                ok = d <= max_pix_sep
                if np.any(ok):
                    matched = sel_c[idx[ok]]
                    r_i[sel_e[ok]] = c_ri[matched]
                    g_r[sel_e[ok]] = c_gr[matched]
                    g_i[sel_e[ok]] = c_gi[matched]

    valid = np.isfinite(r_i) | np.isfinite(g_r) | np.isfinite(g_i)
    moms = spectral_moments_for_stars(r_i=r_i, g_r=g_r, g_i=g_i)
    exp.r_i = r_i
    exp.g_r = g_r
    exp.g_i = g_i
    exp.b_ln = np.where(valid, moms["b_ln"], 0.0)
    exp.v_dcr_45 = np.where(valid, moms["v_dcr_45"], V_DCR_REF_ARCSEC2)
    exp.chrom_valid = valid
    return exp
