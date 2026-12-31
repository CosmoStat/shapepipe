"""EXPOSURE DATA LOADER FOR JAX PIXEL PSF.

Loads all valid CCDs of a MegaCam exposure into a single unified sky-aligned
focal-plane pixel frame (top-half CCDs rotated 180 deg and sub-pixel offsets
negated), so every spin-0/1/2/3/4 pixel mode, PCA wing residual, and optical
aberration is continuous across the full 40-CCD focal plane.
"""

from dataclasses import dataclass, field
import io
import re
import tarfile
from pathlib import Path
from typing import Dict, Optional, Sequence

import numpy as np
from astropy.io import fits

from shapepipe.modules.psfex_interp_package.psfex_interp import (
    sextractor_vignet_offsets,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as R
from shapepipe.modules.psfex_reg_package.camera import HSC, MEGACAM, CameraGeometry

ARCMIN = 0.187 / 60.0  # arcmin per MegaCam pixel
DEFAULT_MAX_STARS_PER_CCD = 200
CERTAIN, UNSURE = 0, 2  # GAIA_BINARY of a certain single star, and of one that Gaia cannot show to be single


class EmptyExposureError(RuntimeError):
    """Raised when an exposure's star catalogues hold no rows."""


@dataclass
class ExposureData:
    """All stars of one MegaCam exposure."""

    eid: int
    vignets: np.ndarray        # (N, H, W) float32, sky-aligned FP frame, masked=0
    masks: np.ndarray          # (N, H, W) bool, sky-aligned FP frame, True=valid
    sky_std: np.ndarray        # (N,) float64, per-CCD robust sky noise [ADU]
    gain: np.ndarray           # (N,) float64, header GAIN [e-/ADU]
    offsets_fp: np.ndarray     # (N, 2) float64, sub-pixel (dx, dy) in FP frame
    pos_ccd: np.ndarray        # (N, 2) float64, (XWIN_IMAGE, YWIN_IMAGE)
    u_fp: np.ndarray           # (N,) float64, FP-aligned CCD u in [-1, 1]
    v_fp: np.ndarray           # (N,) float64, FP-aligned CCD v in [-1, 1]
    fx: np.ndarray             # (N,) float64, focal-plane x [pix]
    fy: np.ndarray             # (N,) float64, focal-plane y [pix]
    xa: np.ndarray             # (N,) float64, focal-plane x [arcmin]
    ya: np.ndarray             # (N,) float64, focal-plane y [arcmin]
    ccd: np.ndarray            # (N,) int32, MegaCam CCD id [0..39]
    reserve: np.ndarray        # (N,) bool, True=held-out reserve, False=train
    acc: np.ndarray            # (N,) bool, True=may be fitted
    snr: np.ndarray            # (N,) float64, SNR_WIN
    mag: np.ndarray            # (N,) float64, MAG_AUTO
    ra: np.ndarray             # (N,) float64, XWIN_WORLD
    dec: np.ndarray            # (N,) float64, YWIN_WORLD
    obs_geom: Dict[str, float] = field(default_factory=dict)
    b_ln: Optional[np.ndarray] = None
    v_dcr_45: Optional[np.ndarray] = None
    chrom_valid: Optional[np.ndarray] = None
    external_reserve_ccds: frozenset[int] = field(default_factory=frozenset)
    single: Optional[np.ndarray] = None  # (N,) bool, certainly a single star; the others count for shape alone
    sky: Optional[np.ndarray] = None  # (N,) float64, leftover sky taken off each stamp [ADU]; None before it is

    def __post_init__(self):
        if self.single is None:
            self.single = np.ones(len(self.ccd), dtype=bool)

    @property
    def n_stars(self) -> int:
        return int(len(self.ccd))

    @property
    def stamp_size(self) -> int:
        return int(self.vignets.shape[-1])

    def slice(self, mask: np.ndarray) -> "ExposureData":
        """Return a new ExposureData containing only the stars selected by ``mask``."""
        m = np.asarray(mask)
        return ExposureData(
            eid=self.eid,
            vignets=self.vignets[m],
            masks=self.masks[m],
            sky_std=self.sky_std[m],
            gain=self.gain[m],
            offsets_fp=self.offsets_fp[m],
            pos_ccd=self.pos_ccd[m],
            u_fp=self.u_fp[m],
            v_fp=self.v_fp[m],
            fx=self.fx[m],
            fy=self.fy[m],
            xa=self.xa[m],
            ya=self.ya[m],
            ccd=self.ccd[m],
            reserve=self.reserve[m],
            acc=self.acc[m],
            snr=self.snr[m],
            mag=self.mag[m],
            ra=self.ra[m],
            dec=self.dec[m],
            obs_geom=dict(self.obs_geom),
            b_ln=None if self.b_ln is None else self.b_ln[m],
            v_dcr_45=None if self.v_dcr_45 is None else self.v_dcr_45[m],
            chrom_valid=None if self.chrom_valid is None else self.chrom_valid[m],
            external_reserve_ccds=self.external_reserve_ccds,
            single=None if self.single is None else self.single[m],
            sky=None if self.sky is None else self.sky[m],
        )


def _ccd_id(name: str) -> int:
    m = re.search(r"-(\d+)\.[^.]+$", name)
    if m is None:
        raise ValueError(f"Cannot parse CCD id from {name!r}")
    return int(m.group(1))


def _exp_id(name: str) -> int:
    m = re.search(r"(\d{7})", name)
    return int(m.group(1)) if m is not None else 0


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


def read_star_fits(source: str | Path | bytes, flag: int = CERTAIN) -> Optional[dict]:
    """Read one CCD's star FITS_LDAC catalogue from a path or raw bytes: the stars whose ``GAIA_BINARY`` is ``flag``."""
    from shapepipe.modules.jax_psf_package.chromatic import exposure_geometry_from_header

    opener = io.BytesIO(source) if isinstance(source, (bytes, bytearray)) else source
    with fits.open(opener) as hdul:
        imhead_cards = hdul["LDAC_IMHEAD"].data[0][0]
        hdr = fits.Header.fromstring("\n".join(imhead_cards), sep="\n")
        gain = float(hdr.get("GAIN", 1.585))
        datasec = _parse_datasec(hdr)
        d = hdul["LDAC_OBJECTS"].data
        names = set(d.names)
        if "GAIA_BINARY" in names:
            d = d[d["GAIA_BINARY"] == flag]
        elif flag != CERTAIN:  # no star was looked up in Gaia: all count as certain
            return None
        if len(d) == 0:
            return None
        n = len(d)
        vig = np.array(d["VIGNET"], dtype=np.float32)
        pos = np.column_stack([d["XWIN_IMAGE"], d["YWIN_IMAGE"]]).astype(np.float64)
        bary = np.column_stack([d["X_IMAGE"], d["Y_IMAGE"]]).astype(np.float64)
        off = sextractor_vignet_offsets(pos, bary)
        snr = np.asarray(d["SNR_WIN"], dtype=np.float64)
        mag = np.asarray(d["MAG_AUTO"], dtype=np.float64) if "MAG_AUTO" in names else np.full(n, 20.0)
        ra = np.asarray(d["XWIN_WORLD"], dtype=np.float64) if "XWIN_WORLD" in names else np.zeros(n)
        dec = np.asarray(d["YWIN_WORLD"], dtype=np.float64) if "YWIN_WORLD" in names else np.zeros(n)
        obs_geom = exposure_geometry_from_header(hdr)
    return dict(
        vig=vig, pos=pos, bary=bary, off=off, snr=snr, mag=mag,
        ra=ra, dec=dec, gain=gain, datasec=datasec, obs_geom=obs_geom,
    )


def _append_ccd_rows(
    rows: list,
    c: int,
    tr: dict,
    te: Optional[dict],
    unsure: Optional[dict],
) -> None:
    """Transform one CCD's train (and optional reserve and not certainly single) stars into sky-aligned FP rows."""
    tr_valid = _vignet_valid_mask(tr["vig"], tr["bary"], tr["datasec"])
    ccd_sky = _robust_sky_std(tr["vig"], tr_valid)

    top = R.is_top_ccd(c)
    sign = -1.0 if top else 1.0
    cx, cy = R.ccd_center_fp(c)

    for is_res, single, block in ((False, True, tr), (True, True, te), (False, False, unsure)):
        if block is None:
            continue
        k = len(block["snr"])
        valid = tr_valid if block is tr else _vignet_valid_mask(block["vig"], block["bary"], block["datasec"])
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

        rows.append(
            dict(
                vignets=vig,
                masks=valid,
                sky_std=np.full(k, ccd_sky, dtype=np.float64),
                gain=np.full(k, block["gain"], dtype=np.float64),
                offsets_fp=off_fp,
                pos_ccd=block["pos"],
                u_fp=u_fp,
                v_fp=v_fp,
                fx=fx,
                fy=fy,
                xa=fx * ARCMIN,
                ya=fy * ARCMIN,
                ccd=np.full(k, c, dtype=np.int32),
                reserve=np.full(k, is_res, dtype=bool),
                acc=np.ones(k, dtype=bool),
                single=np.full(k, single, dtype=bool),
                snr=block["snr"],
                mag=block["mag"],
                ra=block["ra"],
                dec=block["dec"],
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
    reserve_sources: Dict[int, str | Path | bytes],
    max_stars_per_ccd: Optional[int] = None,
) -> ExposureData:
    """The exposure's certain single stars, fitted and held out, and the stars Gaia is not sure of,
    which lie in the held-out stars' files and fill a CCD up to ``max_stars_per_ccd``."""
    obs_geom: Dict[str, float] = {}
    external_reserve_ccds = set()
    rows = []
    for c in sorted(train_sources):
        tr = read_star_fits(train_sources[c])
        if tr is None:
            continue
        te, unsure = (
            (read_star_fits(reserve_sources[c], flag) for flag in (CERTAIN, UNSURE))
            if c in reserve_sources else (None, None)
        )
        if max_stars_per_ccd is not None:
            tr = _subsample_star_dict(tr, max_stars_per_ccd, eid * 100 + c)
            max_reserve = max(40, max_stars_per_ccd // 4)
            te = _subsample_star_dict(te, max_reserve, eid * 100 + c + 1000)
            # Keep 2x headroom of candidate added stars so the second pass can reject
            # outliers against the golden PSF and still fill up to max_stars_per_ccd.
            unsure = _subsample_star_dict(
                unsure, 2 * max(0, max_stars_per_ccd - len(tr["pos"])), eid * 100 + c + 2000
            )
        if te is not None and len(te["pos"]) > 0:
            external_reserve_ccds.add(c)
        if not obs_geom:
            obs_geom = tr["obs_geom"]
        _append_ccd_rows(rows, c, tr, te, unsure)

    if not rows:
        raise EmptyExposureError(f"No valid CCDs/stars loaded for exposure {eid}")

    merged = {k: np.concatenate([r[k] for r in rows], axis=0) for k in rows[0]}
    return ExposureData(
        eid=eid,
        obs_geom=obs_geom,
        external_reserve_ccds=frozenset(external_reserve_ccds),
        **merged,
    )


def load_exposure_from_tar(tar_path: str | Path) -> ExposureData:
    """Load an exposure directly from a captured exposure tar archive."""
    tar_path = Path(tar_path)
    split = {"90": {}, "10": {}}
    with tarfile.open(tar_path) as tf:
        for member in tf.getmembers():
            name = re.match(r"star_split_ratio_(90|10)-.*\.fits$", Path(member.name).name)
            if name:
                split[name.group(1)][_ccd_id(name.group(0))] = tf.extractfile(member).read()
    return _assemble_exposure(_exp_id(tar_path.name), split["90"], split["10"])


def load_exposure_from_files(
    train_paths: Sequence[str | Path],
    reserve_paths: Sequence[str | Path],
) -> ExposureData:
    """Load an exposure from ShapePipe's per-CCD file paths."""
    exposures = {_exp_id(Path(p).name) for p in train_paths} or {0}
    if len(exposures) > 1:
        raise ValueError(f"One exposure at a time, got the stars of {sorted(exposures)}")
    return _assemble_exposure(
        exposures.pop(),
        {_ccd_id(Path(p).name): Path(p) for p in train_paths},
        {_ccd_id(Path(p).name): Path(p) for p in reserve_paths},
        max_stars_per_ccd=DEFAULT_MAX_STARS_PER_CCD,
    )


def load_exposure(source: str | Path) -> ExposureData:
    """Load an exposure's stars from a tar or a directory of ``star_split_ratio_*`` catalogues."""
    source = Path(source)
    if not source.is_dir():
        return load_exposure_from_tar(source)
    fitted, reserve = (sorted(source.glob(f"star_split_ratio_{r}-*.fits")) for r in (90, 10))
    return load_exposure_from_files(fitted, reserve)


def build_camera_exposure(
    eid: int,
    *,
    ccd: np.ndarray,
    vignets_local: np.ndarray,
    masks_local: np.ndarray,
    pos_ccd: np.ndarray,
    offsets_local: np.ndarray,
    sky_std: np.ndarray,
    gain: np.ndarray,
    snr: np.ndarray,
    mag: np.ndarray,
    ra: Optional[np.ndarray] = None,
    dec: Optional[np.ndarray] = None,
    reserve: Optional[np.ndarray] = None,
    single: Optional[np.ndarray] = None,
    b_ln: Optional[np.ndarray] = None,
    v_dcr_45: Optional[np.ndarray] = None,
    chrom_valid: Optional[np.ndarray] = None,
    obs_geom: Optional[Dict[str, float]] = None,
    camera: CameraGeometry = HSC,
) -> ExposureData:
    """Assemble an :class:`ExposureData` in unified focal-plane coordinates for ``camera``.

    Rotates local-CCD star cutouts, masks, sub-pixel offsets, and ``(u, v)``
    coordinates into the camera's sky-aligned focal-plane frame (handling all
    four 90-degree quarter-turn orientations, including HSC CCDs 100-103).
    """
    ccd_arr = np.asarray(ccd, dtype=np.int32)
    n = len(ccd_arr)
    if n == 0:
        raise EmptyExposureError(f"No stars provided for exposure {eid}")
    vig_loc = np.asarray(vignets_local, dtype=np.float32)
    msk_loc = np.asarray(masks_local, dtype=bool)
    pos = np.asarray(pos_ccd, dtype=np.float64)
    off_loc = np.asarray(offsets_local, dtype=np.float64)

    vig_fp = np.empty_like(vig_loc)
    msk_fp = np.empty_like(msk_loc)
    off_fp = np.empty_like(off_loc)
    u_fp = np.empty(n, dtype=np.float64)
    v_fp = np.empty(n, dtype=np.float64)
    fx = np.empty(n, dtype=np.float64)
    fy = np.empty(n, dtype=np.float64)

    u_loc_all, v_loc_all = camera.ccd_coordinates(pos)
    for c in np.unique(ccd_arr):
        m = ccd_arr == c
        vig_fp[m] = np.where(
            camera.rotate_stamp_to_fp(msk_loc[m], int(c)),
            camera.rotate_stamp_to_fp(vig_loc[m], int(c)),
            0.0,
        )
        msk_fp[m] = camera.rotate_stamp_to_fp(msk_loc[m], int(c))
        off_fp[m] = camera.local_offset_to_fp(int(c), off_loc[m])
        uc, vc = camera.local_uv_to_fp_uv(int(c), u_loc_all[m], v_loc_all[m])
        cx, cy = camera.ccd_center_fp(int(c))
        lx_fp, ly_fp = camera.ccd_half_size_fp(int(c))
        u_fp[m], v_fp[m] = uc, vc
        fx[m], fy[m] = cx + uc * lx_fp, cy + vc * ly_fp

    return ExposureData(
        eid=int(eid),
        vignets=vig_fp,
        masks=msk_fp,
        sky_std=np.asarray(sky_std, dtype=np.float64),
        gain=np.asarray(gain, dtype=np.float64),
        offsets_fp=off_fp,
        pos_ccd=pos,
        u_fp=u_fp,
        v_fp=v_fp,
        fx=fx,
        fy=fy,
        xa=fx * camera.arcmin_per_pix,
        ya=fy * camera.arcmin_per_pix,
        ccd=ccd_arr,
        reserve=np.zeros(n, dtype=bool) if reserve is None else np.asarray(reserve, dtype=bool),
        acc=np.ones(n, dtype=bool),
        snr=np.asarray(snr, dtype=np.float64),
        mag=np.asarray(mag, dtype=np.float64),
        ra=np.zeros(n, dtype=np.float64) if ra is None else np.asarray(ra, dtype=np.float64),
        dec=np.zeros(n, dtype=np.float64) if dec is None else np.asarray(dec, dtype=np.float64),
        obs_geom={} if obs_geom is None else dict(obs_geom),
        b_ln=b_ln,
        v_dcr_45=v_dcr_45,
        chrom_valid=chrom_valid,
        single=np.ones(n, dtype=bool) if single is None else np.asarray(single, dtype=bool),
    )
