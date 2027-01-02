"""Pure-header detector and sky-polygon mask for misplaced Subaru HSC chips.

Some single-exposure Subaru HSC chips were stacked up to 3" beside the other
exposures of a coadd, and a handful of whole coadds have failed per-tile
astrometric solutions. Each coadd's embedded archive tables record the AST
``SkyWcs`` with which every chip's pixels were warped, and the Hyper
Suprime-Cam focal plane is fixed across visits. Comparing each chip's nine
grid points against a leave-one-chip-out visit polynomial and its 15'
neighbours' residual plane flags chips offset by more than 0.2" within 48' of
the field centre (with an innermost-points fallback for outer-ring chips such
as CCD 100), evaluated on grid points inside each coadd tile. Whole coadds
whose flagged fraction reaches 50% (with at least 10 compared chips) are
excluded from a second-pass fit and emitted as one full-tile mask row; all
other flagged chip polygons are convex hulls clipped to their coadd tile.
"""

import csv
import functools
import os
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

from shapepipe.utilities.hsc import AstSkyWcs

MISPLACED_MASK_PLANE = "MISPLACED_CHIP"
DEFAULT_THRESHOLD_MAS = 200.0
DEFAULT_R_MAX_ARCMIN = 48.0
DEFAULT_INNER_MARGIN_ARCMIN = 2.5
DEFAULT_FAILED_COADD_FRAC = 0.5
DEFAULT_FAILED_COADD_MIN_CHIPS = 10
DEFAULT_AREA_RATIO_BOUNDS = (0.5, 1.5)

CFIS_TILE_PIX = 10000.0
CFIS_CRPIX = 5000.0
CFIS_PIX_DEG = 5.16023465024776e-05

DEFAULT_MISPLACED_CHIPS_CSV = (
    Path(__file__).resolve().parent / "data" / "misplaced_subaru_chips.csv"
)

PIXEL_GRID_X, PIXEL_GRID_Y = (
    a.ravel().astype(np.float64)
    for a in np.meshgrid([0.0, 1023.5, 2047.0], [0.0, 2087.5, 4175.0])
)
# Perimeter order around the 3x3 pixel grid: (0,0), (2047,0), (2047,4175), (0,4175).
CORNER_INDICES = (0, 2, 8, 6)

CSV_COLUMNS = (
    "band",
    "visit",
    "ccd",
    "offset_mas",
    "mean_east_mas",
    "mean_north_mas",
    "vertices",
    "coadds",
)

_SCALE_MAS = 2.7e6  # 45 arcmin in mas
_POW = [(i, s - i) for s in range(6) for i in range(s + 1)]
_CFIS_TILE_RE = re.compile(r"(?:^|[^\d])(\d{1,3})[._](\d{3})(?:[^\d]|$)")


def parse_cfis_tile(name):
    """Extract canonical ``'<ix>_<iy>'`` CFIS tile key from a tile or filename."""
    m = _CFIS_TILE_RE.search(os.path.basename(str(name)))
    if m is None:
        return None
    ix, iy = int(m.group(1)), int(m.group(2))
    if not (0 <= ix <= 720 and 0 <= iy <= 360):
        return None
    return f"{ix}_{iy}"


def _cfis_tile_center(tile_key):
    ix_s, iy_s = tile_key.split("_")
    dec = float(iy_s) / 2.0 - 90.0
    cos_dec = np.cos(np.radians(dec))
    ra = (float(ix_s) / (2.0 * cos_dec)) % 360.0 if abs(cos_dec) > 1e-9 else 0.0
    return ra, dec


def _gnomonic_deg(ra_deg, dec_deg, ra0_deg, dec0_deg):
    """Gnomonic tangent-plane coordinates ``(xi, eta)`` [deg] around ``(ra0, dec0)``."""
    ra = np.radians(ra_deg)
    dec = np.radians(dec_deg)
    ra0 = np.radians(ra0_deg)
    dec0 = np.radians(dec0_deg)
    dra = ra - ra0
    sin_d, cos_d = np.sin(dec), np.cos(dec)
    sin_d0, cos_d0 = np.sin(dec0), np.cos(dec0)
    cos_c = sin_d0 * sin_d + cos_d0 * cos_d * np.cos(dra)
    xi = np.degrees(cos_d * np.sin(dra) / cos_c)
    eta = np.degrees((cos_d0 * sin_d - sin_d0 * cos_d * np.cos(dra)) / cos_c)
    return xi, eta


def _tan_to_pix(ra_deg, dec_deg, ra0_deg, dec0_deg):
    xi, eta = _gnomonic_deg(ra_deg, dec_deg, ra0_deg, dec0_deg)
    return CFIS_CRPIX - xi / CFIS_PIX_DEG, CFIS_CRPIX + eta / CFIS_PIX_DEG


def _pix_to_tan(x, y, ra0_deg, dec0_deg):
    xi = np.radians(-(np.asarray(x, dtype=np.float64) - CFIS_CRPIX) * CFIS_PIX_DEG)
    eta = np.radians((np.asarray(y, dtype=np.float64) - CFIS_CRPIX) * CFIS_PIX_DEG)
    ra0 = np.radians(ra0_deg)
    dec0 = np.radians(dec0_deg)
    sin_d0, cos_d0 = np.sin(dec0), np.cos(dec0)
    rho = np.hypot(xi, eta)
    c = np.arctan(rho)
    sin_c, cos_c = np.sin(c), np.cos(c)
    safe_rho = np.where(rho > 0.0, rho, 1.0)
    sin_dec = np.where(
        rho > 0.0, cos_c * sin_d0 + (eta * sin_c * cos_d0) / safe_rho, sin_d0
    )
    dec = np.arcsin(np.clip(sin_dec, -1.0, 1.0))
    ra = np.where(
        rho > 0.0,
        ra0 + np.arctan2(xi * sin_c, safe_rho * cos_d0 * cos_c - eta * sin_d0 * sin_c),
        ra0,
    )
    return np.degrees(ra) % 360.0, np.degrees(dec)


def _convex_hull_2d(pts):
    """Counter-clockwise 2D convex hull of finite ``(N, 2)`` points."""
    pts = np.asarray(pts, dtype=np.float64)
    pts = pts[np.isfinite(pts).all(axis=1)]
    if len(pts) < 3:
        return pts
    uniq = sorted({(float(p[0]), float(p[1])) for p in pts})
    if len(uniq) < 3:
        return np.asarray(uniq, dtype=np.float64)

    def _cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower = []
    for p in uniq:
        while len(lower) >= 2 and _cross(lower[-2], lower[-1], p) <= 0.0:
            lower.pop()
        lower.append(p)
    upper = []
    for p in reversed(uniq):
        while len(upper) >= 2 and _cross(upper[-2], upper[-1], p) <= 0.0:
            upper.pop()
        upper.append(p)
    return np.asarray(lower[:-1] + upper[:-1], dtype=np.float64)


def _clip_poly_to_rect(poly, x0=0.0, y0=0.0, x1=CFIS_TILE_PIX, y1=CFIS_TILE_PIX):
    """Clip a 2D polygon to ``[x0, x1] x [y0, y1]`` via Sutherland-Hodgman."""
    pts = [tuple(p) for p in poly]
    if len(pts) < 3:
        return np.empty((0, 2), dtype=np.float64)

    def _clip_edge(inp, inside_fn, intersect_fn):
        if not inp:
            return []
        out = []
        s = inp[-1]
        s_in = inside_fn(s)
        for e in inp:
            e_in = inside_fn(e)
            if e_in:
                if not s_in:
                    out.append(intersect_fn(s, e))
                out.append(e)
            elif s_in:
                out.append(intersect_fn(s, e))
            s, s_in = e, e_in
        return out

    def _ix(s, e, val):
        t = (val - s[0]) / (e[0] - s[0])
        return (val, s[1] + t * (e[1] - s[1]))

    def _iy(s, e, val):
        t = (val - s[1]) / (e[1] - s[1])
        return (s[0] + t * (e[0] - s[0]), val)

    pts = _clip_edge(pts, lambda p: p[0] >= x0, lambda s, e: _ix(s, e, x0))
    pts = _clip_edge(pts, lambda p: p[0] <= x1, lambda s, e: _ix(s, e, x1))
    pts = _clip_edge(pts, lambda p: p[1] >= y0, lambda s, e: _iy(s, e, y0))
    pts = _clip_edge(pts, lambda p: p[1] <= y1, lambda s, e: _iy(s, e, y1))
    if len(pts) < 3:
        return np.empty((0, 2), dtype=np.float64)
    # Drop duplicate consecutive vertices produced at exact box corners.
    cleaned = [pts[0]]
    for p in pts[1:]:
        if abs(p[0] - cleaned[-1][0]) > 1e-6 or abs(p[1] - cleaned[-1][1]) > 1e-6:
            cleaned.append(p)
    if len(cleaned) > 1 and (
        abs(cleaned[0][0] - cleaned[-1][0]) <= 1e-6
        and abs(cleaned[0][1] - cleaned[-1][1]) <= 1e-6
    ):
        cleaned.pop()
    return np.asarray(cleaned, dtype=np.float64) if len(cleaned) >= 3 else np.empty((0, 2), dtype=np.float64)


def format_vertices(ra, dec):
    """Serialize polygon vertices as space-separated ``ra dec`` pairs."""
    return " ".join(f"{float(a):.6f} {float(d):.6f}" for a, d in zip(ra, dec))


def parse_vertices(text):
    """Parse space-separated ``ra dec`` pairs into ``(ra, dec)`` float arrays."""
    vals = np.fromstring(text, sep=" ", dtype=np.float64)
    if vals.size < 6 or vals.size % 2 != 0:
        raise ValueError(f"Invalid polygon vertex list: {text!r}")
    pts = vals.reshape(-1, 2)
    return pts[:, 0].copy(), pts[:, 1].copy()


def _up_block(n):
    return -(-n // 2880) * 2880


def _npow(order):
    return (order + 1) * (order + 2) // 2


def _poly_basis(xy, order):
    return np.stack(
        [
            (xy[..., 0] / _SCALE_MAS) ** i * (xy[..., 1] / _SCALE_MAS) ** j
            for i, j in _POW[: _npow(order)]
        ],
        axis=-1,
    )


class _FastCoaddReader:
    """Minimal positional FITS reader that reads only archive headers and tables."""

    def __init__(self, path):
        self.fd = os.open(os.fspath(path), os.O_RDONLY)
        self.size = os.fstat(self.fd).st_size

    def __enter__(self):
        return self

    def __exit__(self, *_):
        os.close(self.fd)

    def read(self, at, n):
        """Read up to ``n`` bytes starting at offset ``at``."""
        want = min(n, max(0, self.size - at))
        out = b""
        while len(out) < want:
            chunk = os.pread(self.fd, want - len(out), at + len(out))
            if not chunk:
                break
            out += chunk
        return out

    def header(self, buf, off, at):
        """Parse FITS header at ``buf[off:]`` and return ``(hdr, buf, data_off, next_off)``."""
        while (
            end := next(
                (
                    i
                    for i in range(off, len(buf) - 79, 80)
                    if buf[i : i + 8] == b"END     "
                ),
                -1,
            )
        ) < 0:
            more = self.read(at + len(buf), 57600)
            if not more:
                raise EOFError("Truncated FITS header")
            buf += more
        hdr = fits.Header.fromstring(buf[off : end + 80].decode("ascii", "replace"))
        naxis = int(hdr["NAXIS"])
        size = (
            int(
                np.prod(
                    [hdr[f"NAXIS{i + 1}"] for i in range(naxis)],
                    dtype=np.int64,
                )
            )
            if naxis
            else 0
        )
        data_off = off + _up_block(end + 80 - off)
        data_bytes = (
            abs(int(hdr["BITPIX"]))
            // 8
            * (size + int(hdr.get("PCOUNT", 0)))
            * int(hdr.get("GCOUNT", 1))
        )
        return hdr, buf, data_off, data_off + _up_block(data_bytes)


def extract_coadd_chips(path):
    """Extract ``(visit, ccd, weight, ra[9], dec[9])`` for every chip in a coadd.

    Reads only the archive index, ``SkyWcs`` table, and tail ``CoaddInputs``
    table from ``path`` without touching image pixel planes.
    """
    with _FastCoaddReader(path) as reader:
        at = 0
        last = 0
        for k in range(99):
            hdr, _, _, nxt = reader.header(reader.read(at, 28800), 0, at)
            if k == 0:
                last = int(hdr["AR_HDU"]) - 2
            at += nxt
            if k == last:
                break
        buf = reader.read(at, 4_000_000)
        off, tabs = 0, {}

        def table(num):
            nonlocal buf, off
            while len(tabs) <= num:
                _, buf, _, nxt = reader.header(buf, off, at)
                if len(buf) < nxt:
                    buf += reader.read(at + len(buf), nxt - len(buf))
                tabs[len(tabs)] = fits.BinTableHDU.fromstring(
                    buf[off:nxt]
                ).data
                off = nxt
            return tabs[num]

        where = {
            int(r["id"]): (int(r["cat.archive"]), int(r["row0"]))
            for r in table(0)
            if r["cat.persistable"] == 0
        }
        tail_n = min(reader.size, 2880 * 150)
        end = reader.read(reader.size - tail_n, tail_n)
        xt_pos = [
            i
            for i in range(0, len(end), 2880)
            if end[i : i + 8] == b"XTENSION"
        ]
        t_inp = None
        for o in reversed(xt_pos):
            try:
                cand = fits.BinTableHDU.fromstring(end[o:]).data
                if {"id", "weight", "wcs"}.issubset(
                    set(cand.dtype.names or ())
                ):
                    t_inp = cand
                    break
            except Exception:
                continue
        if t_inp is None:
            raise RuntimeError("CoaddInputs chip table not found in FITS tail")

        chips = []
        for row in t_inp:
            wt = float(row["weight"])
            wcs_id = int(row["wcs"])
            if not (np.isfinite(wt) and wt > 0.0 and wcs_id in where):
                continue
            num, r_idx = where[wcs_id]
            raw = bytes(table(num).field(0)[r_idx]).decode("ascii", "replace")
            wcs = AstSkyWcs.from_ast_string(raw)
            ra, dec = wcs.pixel_to_sky(PIXEL_GRID_X, PIXEL_GRID_Y)
            cid = int(row["id"])
            chips.append((cid // 200, cid % 200, wt, ra, dec))
        return chips


def _gnomonic_mas(ra_deg, dec_deg):
    """Project sky positions of one visit onto its median tangent plane [mas]."""
    ra_rad = np.deg2rad(ra_deg)
    a0 = float(
        np.rad2deg(
            np.arctan2(np.mean(np.sin(ra_rad)), np.mean(np.cos(ra_rad)))
        )
        % 360.0
    )
    d0 = float(np.deg2rad(np.median(dec_deg)))
    dra = np.deg2rad(((ra_deg - a0 + 180.0) % 360.0) - 180.0)
    b = np.deg2rad(dec_deg)
    q = np.sin(d0) * np.sin(b) + np.cos(d0) * np.cos(b) * np.cos(dra)
    xi = np.cos(b) * np.sin(dra) / q
    eta = (np.cos(d0) * np.sin(b) - np.sin(d0) * np.cos(b) * np.cos(dra)) / q
    return np.stack([xi, eta], axis=-1) * 206264806.0


def _fit_visit(xi, ccds, camera, *, alone=False, top=5):
    """Fit the focal-plane camera model onto one visit's tangent-plane points."""
    g = camera[ccds]
    fin = np.isfinite(g).all(axis=(1, 2))
    n = int(fin.sum())
    order = min(top, 5 if n >= 60 else 3 if n >= 20 else 2 if n >= 12 else 0)
    if not order:
        return None
    X = _poly_basis(np.nan_to_num(g), order)
    ok = fin.copy()
    for _ in range(15):
        co = np.linalg.lstsq(
            X[ok].reshape(-1, X.shape[2]), xi[ok].reshape(-1, 2), rcond=None
        )[0]
        e = xi - X @ co
        z = np.hypot(e[..., 0], e[..., 1]).max(axis=1)
        new = fin & (z < max(4.0 * float(np.median(z[ok])), 30.0))
        if np.array_equal(new, ok) or int(new.sum()) < 10:
            break
        ok = new
    T = co[[1 + _POW[1:3].index((1, 0)), 1 + _POW[1:3].index((0, 1))]].T / _SCALE_MAS
    mid = float(np.median(np.hypot(e[ok, :, 0], e[ok, :, 1])))
    e[~fin] = np.nan
    if not alone:
        return e, T, mid, co

    C = np.linalg.pinv(
        X[ok].reshape(-1, X.shape[2]).T @ X[ok].reshape(-1, X.shape[2])
    )
    out = e.copy()
    eye9 = np.eye(9)
    for i in np.flatnonzero(ok):
        out[i] = np.linalg.solve(eye9 - X[i] @ C @ X[i].T, e[i])
    mid_xy = np.nanmean(xi, axis=1)
    final = out.copy()
    for i in np.flatnonzero(fin):
        D = np.hypot(
            xi[:, :, 0] - mid_xy[i, 0], xi[:, :, 1] - mid_xy[i, 1]
        ) / 6e4
        w = np.where(ok[:, None] & (D < 15.0), np.exp(-(D**2) / 72.0), 0.0)
        w[i] = 0.0
        w[ccds == ccds[i]] = 0.0
        s = w > 0.0
        if int(s.sum()) < 18:
            continue

        def _plane(q):
            return np.c_[np.ones(len(q)), (q - mid_xy[i]) / 6e5]

        W = w[s][:, None]
        A = _plane(xi[s])
        N = A.T @ (W * A) + np.diag([0.0, 0.3, 0.3]) * float(W.sum()) * 0.1
        final[i] = out[i] - _plane(xi[i]) @ np.linalg.solve(
            N, A.T @ (W * e[s])
        )
    return final, T, mid, co


def _fit_camera_and_residuals(visit, ccd, ra, dec, active_mask):
    """Fit focal-plane camera model and leave-one-chip-out residuals on ``active_mask``."""
    n = len(visit)
    key = visit * 1000 + ccd
    cosd = np.cos(np.deg2rad(dec[:, 4]))
    sol_key = np.stack(
        [
            key,
            np.rint(ra[:, 4] * cosd * 3.6e6 / 4.0).astype(np.int64),
            np.rint(dec[:, 4] * 3.6e6 / 4.0).astype(np.int64),
            np.rint((dec[:, 8] - dec[:, 0]) * 3.6e6 / 8.0).astype(np.int64),
        ],
        axis=1,
    )
    u_sol, first, inv = np.unique(
        sol_key, axis=0, return_index=True, return_inverse=True
    )
    inv = inv.ravel()

    # Keep only solutions with at least one active instance in the fit.
    active_sol = np.zeros(len(u_sol), dtype=bool)
    active_sol[inv[active_mask]] = True
    fit_first = first[active_sol]

    visits_map = {}
    vis_first = visit[fit_first]
    order = np.argsort(vis_first, kind="mergesort")
    v_sorted = vis_first[order]
    f_sorted = fit_first[order]
    splits = np.flatnonzero(np.diff(v_sorted)) + 1
    for grp in np.split(f_sorted, splits):
        if len(grp):
            v = int(visit[grp[0]])
            visits_map[v] = (grp, _gnomonic_mas(ra[grp], dec[grp]))

    ref = max(visits_map, key=lambda v: len(np.unique(ccd[visits_map[v][0]])))
    camera = np.full((112, 9, 2), np.nan, dtype=np.float64)
    ref_r, ref_xi = visits_map[ref]
    ref_mean = ref_xi.reshape(-1, 2).mean(axis=0)
    for c_id, pts in zip(ccd[ref_r], ref_xi - ref_mean):
        camera[c_id] = pts

    missing_ccds = {
        int(c) for c in np.unique(ccd[active_mask]) if not np.isfinite(camera[c]).all()
    }
    if missing_ccds:
        init_add = {c: [] for c in missing_ccds}
        for v, (r, xi) in visits_map.items():
            cc = ccd[r]
            if not any(int(c) in missing_ccds for c in cc):
                continue
            fit_res = _fit_visit(xi, cc, camera, alone=False, top=1)
            if fit_res is None:
                continue
            _, T, _, co = fit_res
            t_inv = np.linalg.inv(T).T
            shift = co[0]
            for c_id, pts in zip(cc, xi):
                ci = int(c_id)
                if ci in missing_ccds:
                    init_add[ci].append((pts - shift) @ t_inv)
        for ci, samples in init_add.items():
            if samples:
                camera[ci] = np.median(samples, axis=0)

    for it in range(9):
        add = [[] for _ in range(112)]
        top = 3 if it < 4 else 5
        for v, (r, xi) in visits_map.items():
            fit_res = _fit_visit(xi, ccd[r], camera, alone=False, top=top)
            if fit_res is None:
                continue
            e, T, _, _ = fit_res
            back = e @ np.linalg.inv(T).T
            for c_id, x in zip(ccd[r], back):
                if np.isfinite(x).all():
                    add[int(c_id)].append(x)
        for c_id in range(112):
            if len(add[c_id]) >= 3:
                camera[c_id] += np.median(add[c_id], axis=0)

    res_u = np.full((len(u_sol), 9, 2), np.nan, dtype=np.float64)
    for v, (r, xi) in visits_map.items():
        fit_res = _fit_visit(xi, ccd[r], camera, alone=True, top=5)
        if fit_res is not None:
            res_u[inv[r]] = fit_res[0]
    res = np.full((n, 9, 2), np.nan, dtype=np.float64)
    res[active_mask] = res_u[inv[active_mask]]
    return res, camera, inv


def _worst_residuals(res, ccd, camera, r_max_arcmin, inner_margin_arcmin, inside_tile=None):
    cam_r = np.hypot(camera[..., 0], camera[..., 1]) / 6e4
    r_pts = cam_r[ccd]
    res_mag = np.hypot(res[..., 0], res[..., 1])
    ok_pt = r_pts < float(r_max_arcmin)
    no_pt = ~ok_pt.any(axis=1) & np.isfinite(r_pts).any(axis=1)
    if np.any(no_pt):
        r_min = np.nanmin(r_pts[no_pt], axis=1, keepdims=True)
        ok_pt[no_pt] = r_pts[no_pt] <= (r_min + float(inner_margin_arcmin))
    valid_fp = ok_pt & np.isfinite(res_mag)
    if inside_tile is not None:
        valid_in = valid_fp & inside_tile
        use_in = valid_in.any(axis=1)
        valid_pt = np.where(use_in[:, None], valid_in, valid_fp)
    else:
        valid_pt = valid_fp
    has_valid = valid_pt.any(axis=1)
    worst_in = np.full(len(ccd), np.nan, dtype=np.float64)
    if np.any(has_valid):
        worst_in[has_valid] = np.nanmax(
            np.where(valid_pt[has_valid], res_mag[has_valid], np.nan), axis=1
        )
    return worst_in


def detect_misplaced_chips(
    tiles,
    tile_idx,
    visit,
    ccd,
    weight,
    ra,
    dec,
    *,
    band,
    threshold_mas=DEFAULT_THRESHOLD_MAS,
    r_max_arcmin=DEFAULT_R_MAX_ARCMIN,
    inner_margin_arcmin=DEFAULT_INNER_MARGIN_ARCMIN,
    failed_coadd_frac=DEFAULT_FAILED_COADD_FRAC,
    failed_coadd_min_chips=DEFAULT_FAILED_COADD_MIN_CHIPS,
    area_ratio_bounds=DEFAULT_AREA_RATIO_BOUNDS,
):
    """Flag Subaru chips whose coadd astrometric solution departs from the camera.

    For CFIS-tiled coadds, residuals are evaluated on grid points inside each
    coadd tile (falling back to the focal-plane radius cut when none fall
    inside), coadds with at least ``failed_coadd_min_chips`` compared chips and
    ``>= failed_coadd_frac`` flagged are excluded from a second-pass fit and
    emitted as one full-tile row (``visit=0, ccd=-1``), and every remaining
    flagged chip polygon is clipped to its coadd tile.
    """
    tiles = np.asarray(tiles, dtype=str)
    tile_idx = np.asarray(tile_idx, dtype=np.int64)
    visit = np.asarray(visit, dtype=np.int64)
    ccd = np.asarray(ccd, dtype=np.int64)
    weight = np.asarray(weight, dtype=np.float64)
    ra = np.asarray(ra, dtype=np.float64)
    dec = np.asarray(dec, dtype=np.float64)

    n = len(ccd)
    n_tiles = len(tiles)

    # Identify tiles on the standard CFIS 10000x10000 grid.
    parsed_keys = [parse_cfis_tile(t) for t in tiles]
    ra0_t = np.full(n_tiles, np.nan, dtype=np.float64)
    dec0_t = np.full(n_tiles, np.nan, dtype=np.float64)
    for ti, key in enumerate(parsed_keys):
        if key is not None:
            ra0_t[ti], dec0_t[ti] = _cfis_tile_center(key)

    has_tile_geom = np.isfinite(ra0_t)
    pix_x = np.full((n, 9), np.nan, dtype=np.float64)
    pix_y = np.full((n, 9), np.nan, dtype=np.float64)
    inside_tile = np.zeros((n, 9), dtype=bool)
    is_cfis_tile = np.zeros(n_tiles, dtype=bool)
    if np.any(has_tile_geom):
        m_geom = has_tile_geom[tile_idx]
        if np.any(m_geom):
            px, py = _tan_to_pix(
                ra[m_geom],
                dec[m_geom],
                ra0_t[tile_idx[m_geom], None],
                dec0_t[tile_idx[m_geom], None],
            )
            pix_x[m_geom] = px
            pix_y[m_geom] = py
            in_b = (px >= 0.0) & (px < CFIS_TILE_PIX) & (py >= 0.0) & (py < CFIS_TILE_PIX)
            inside_tile[m_geom] = in_b
            # Verify tile coordinates actually match the CFIS tiling (spares synthetic tests).
            any_in = inside_tile.any(axis=1)
            n_per_t = np.bincount(tile_idx, minlength=n_tiles)
            in_per_t = np.bincount(tile_idx, weights=any_in, minlength=n_tiles)
            is_cfis_tile = has_tile_geom & (n_per_t > 0) & (in_per_t >= 0.5 * n_per_t)
            if not np.all(is_cfis_tile[tile_idx]):
                inside_tile[~is_cfis_tile[tile_idx]] = False

    use_footprint = bool(np.any(is_cfis_tile))
    active = np.ones(n, dtype=bool)
    res, camera, inv = _fit_camera_and_residuals(visit, ccd, ra, dec, active)
    worst_in = _worst_residuals(
        res,
        ccd,
        camera,
        r_max_arcmin,
        inner_margin_arcmin,
        inside_tile=inside_tile if use_footprint else None,
    )

    # Detect whole-coadd astrometric failures and refit excluding them.
    failed_tiles = np.zeros(n_tiles, dtype=bool)
    failed_tile_med = {}
    if use_footprint:
        fin_w = np.isfinite(worst_in)
        inst_flag1 = fin_w & (worst_in > threshold_mas)
        n_comp = np.bincount(tile_idx, weights=fin_w, minlength=n_tiles)
        n_flag = np.bincount(tile_idx, weights=inst_flag1, minlength=n_tiles)
        failed_tiles = (
            is_cfis_tile
            & (n_comp >= int(failed_coadd_min_chips))
            & (n_flag >= float(failed_coadd_frac) * np.maximum(n_comp, 1.0))
        )
        for ti in np.flatnonzero(failed_tiles):
            m_ti = (tile_idx == ti) & inst_flag1
            failed_tile_med[int(ti)] = float(np.median(worst_in[m_ti]))
        if np.any(failed_tiles):
            active = ~failed_tiles[tile_idx]
            res2, camera2, inv2 = _fit_camera_and_residuals(visit, ccd, ra, dec, active)
            worst2 = _worst_residuals(
                res2,
                ccd,
                camera2,
                r_max_arcmin,
                inner_margin_arcmin,
                inside_tile=inside_tile,
            )
            res[active] = res2[active]
            worst_in[active] = worst2[active]
            camera = camera2
            inv = inv2

    mean_res = np.nanmean(res, axis=1)

    # Compute per-chip tangent-plane 4-corner area and per-CCD median area for runaway guard.
    med_area = np.full(112, np.nan, dtype=np.float64)
    chip_area = np.full(n, np.nan, dtype=np.float64)
    if use_footprint:
        m_cf = is_cfis_tile[tile_idx] & ~failed_tiles[tile_idx]
        if np.any(m_cf):
            cx = pix_x[m_cf][:, list(CORNER_INDICES)]
            cy = pix_y[m_cf][:, list(CORNER_INDICES)]
            a_cf = 0.5 * np.abs(
                np.sum(cx * np.roll(cy, -1, axis=1) - np.roll(cx, -1, axis=1) * cy, axis=1)
            )
            chip_area[m_cf] = a_cf
            clean_a = m_cf & np.isfinite(chip_area) & (chip_area > 0.0)
            for c_id in range(112):
                vals = chip_area[clean_a & (ccd == c_id)]
                if len(vals) >= 3:
                    med_area[c_id] = float(np.median(vals))

    flagged = []
    # 1. Whole-coadd failure rows (exact tile square).
    for ti in np.flatnonzero(failed_tiles):
        key = parsed_keys[int(ti)]
        tile_x = np.array([0.0, CFIS_TILE_PIX, CFIS_TILE_PIX, 0.0])
        tile_y = np.array([0.0, 0.0, CFIS_TILE_PIX, CFIS_TILE_PIX])
        t_ra, t_dec = _pix_to_tan(tile_x, tile_y, ra0_t[ti], dec0_t[ti])
        flagged.append(
            {
                "band": str(band),
                "visit": 0,
                "ccd": -1,
                "offset_mas": round(failed_tile_med[int(ti)], 1),
                "mean_east_mas": 0.0,
                "mean_north_mas": 0.0,
                "vertices": format_vertices(t_ra, t_dec),
                "coadds": key,
            }
        )

    # 2. Individual flagged chips outside failed coadds.
    inst_flag = (
        ~failed_tiles[tile_idx] & np.isfinite(worst_in) & (worst_in > threshold_mas)
    )
    mas_to_px = 1.0 / (CFIS_PIX_DEG * 3.6e6)
    lo_ar, hi_ar = area_ratio_bounds

    # Group non-CFIS tiles by unique solution (synthetic tests); emit per-(sol, tile) on CFIS tiles.
    cfis_flag_idx = np.flatnonzero(inst_flag & is_cfis_tile[tile_idx])
    seen_sol_tile = set()
    for j in cfis_flag_idx:
        ti = int(tile_idx[j])
        st_key = (int(inv[j]), ti)
        if st_key in seen_sol_tile:
            continue
        seen_sol_tile.add(st_key)
        pts = np.column_stack((pix_x[j], pix_y[j]))
        # Guard against collapsed or exploded single-chip PolyMaps by unioning
        # observed and camera-model-predicted footprints before clipping to the tile.
        ma = med_area[int(ccd[j])]
        if np.isfinite(ma) and ma > 0.0 and np.isfinite(chip_area[j]):
            ar = chip_area[j] / ma
            if ar < lo_ar or ar > hi_ar:
                pred_x = pix_x[j] + res[j, :, 0] * mas_to_px
                pred_y = pix_y[j] - res[j, :, 1] * mas_to_px
                pts = np.vstack((pts, np.column_stack((pred_x, pred_y))))
        hull = _convex_hull_2d(pts)
        clipped = _clip_poly_to_rect(hull)
        if len(clipped) < 3:
            continue
        p_ra, p_dec = _pix_to_tan(clipped[:, 0], clipped[:, 1], ra0_t[ti], dec0_t[ti])
        flagged.append(
            {
                "band": str(band),
                "visit": int(visit[j]),
                "ccd": int(ccd[j]),
                "offset_mas": round(float(worst_in[j]), 1),
                "mean_east_mas": round(float(mean_res[j, 0]), 1),
                "mean_north_mas": round(float(mean_res[j, 1]), 1),
                "vertices": format_vertices(p_ra, p_dec),
                "coadds": parsed_keys[ti],
            }
        )

    other_flag_idx = np.flatnonzero(inst_flag & ~is_cfis_tile[tile_idx])
    if len(other_flag_idx):
        for s_id in np.unique(inv[other_flag_idx]):
            idx_all = other_flag_idx[inv[other_flag_idx] == s_id]
            j = idx_all[0]
            coadd_list = sorted({str(tiles[tile_idx[k]]) for k in idx_all})
            corners_ra = ra[j, list(CORNER_INDICES)]
            corners_dec = dec[j, list(CORNER_INDICES)]
            flagged.append(
                {
                    "band": str(band),
                    "visit": int(visit[j]),
                    "ccd": int(ccd[j]),
                    "offset_mas": round(float(worst_in[j]), 1),
                    "mean_east_mas": round(float(mean_res[j, 0]), 1),
                    "mean_north_mas": round(float(mean_res[j, 1]), 1),
                    "vertices": format_vertices(corners_ra, corners_dec),
                    "coadds": "|".join(coadd_list),
                }
            )

    flagged.sort(key=lambda r: (-r["offset_mas"], r["visit"], r["ccd"], r["coadds"]))
    return {
        "flagged": flagged,
        "failed_tiles": [parsed_keys[int(ti)] for ti in np.flatnonzero(failed_tiles)],
        "res": res.astype(np.float32),
        "worst_in": worst_in.astype(np.float32),
        "mean": mean_res.astype(np.float32),
        "sol": inv,
        "camera": camera,
    }


def write_misplaced_chips(path, rows, *, header_comment=None):
    """Write flagged misplaced-chip rows to a CSV file."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="") as stream:
        if header_comment:
            for line in header_comment.splitlines():
                stream.write(f"# {line}\n")
        writer = csv.DictWriter(stream, fieldnames=CSV_COLUMNS, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row[k] for k in CSV_COLUMNS})
    os.replace(tmp, path)


@dataclass(frozen=True)
class MisplacedChip:
    """One flagged Subaru HSC chip or failed-coadd polygon on the sky."""

    band: str
    visit: int
    ccd: int
    offset_mas: float
    ra: np.ndarray  # (N,) degrees
    dec: np.ndarray  # (N,) degrees
    coadds: tuple


@functools.lru_cache(maxsize=16)
def read_misplaced_chips(path=DEFAULT_MISPLACED_CHIPS_CSV, *, band=None):
    """Read flagged misplaced Subaru chips from CSV, optionally filtered by ``band``."""
    path = Path(path)
    if not path.is_file():
        return ()
    chips = []
    with path.open("r", newline="") as stream:
        lines = [ln for ln in stream if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        return ()
    for row in csv.DictReader(lines):
        row_band = row.get("band", "").strip()
        if band is not None and row_band and row_band != band:
            continue
        if "vertices" in row and row["vertices"].strip():
            ra, dec = parse_vertices(row["vertices"])
        else:
            ra = np.array([float(row[f"ra{k}"]) for k in range(4)], dtype=np.float64)
            dec = np.array([float(row[f"dec{k}"]) for k in range(4)], dtype=np.float64)
        coadds_raw = row.get("coadds", "").strip()
        coadds = tuple(
            parse_cfis_tile(c) or c for c in coadds_raw.split("|") if c
        )
        chips.append(
            MisplacedChip(
                band=row_band,
                visit=int(row["visit"]) if row.get("visit") else 0,
                ccd=int(row["ccd"]) if row.get("ccd") else -1,
                offset_mas=float(row.get("offset_mas", 0.0)),
                ra=ra,
                dec=dec,
                coadds=coadds,
            )
        )
    return tuple(chips)


def _unit_xyz(ra_deg, dec_deg):
    ra = np.radians(np.asarray(ra_deg, dtype=np.float64))
    dec = np.radians(np.asarray(dec_deg, dtype=np.float64))
    cos_dec = np.cos(dec)
    return np.column_stack([cos_dec * np.cos(ra), cos_dec * np.sin(ra), np.sin(dec)])


@functools.lru_cache(maxsize=8)
def _polygon_index(path):
    """Build unit-sphere KD-tree and gnomonic tangent-plane polygons for ``path``."""
    chips = read_misplaced_chips(path)
    if not chips:
        return None
    n = len(chips)
    center = np.empty((n, 3), dtype=np.float64)
    chord = np.empty(n, dtype=np.float64)
    ra0 = np.empty(n, dtype=np.float64)
    dec0 = np.empty(n, dtype=np.float64)
    vx_list = []
    vy_list = []
    for k, c in enumerate(chips):
        c_xyz = _unit_xyz(c.ra, c.dec)
        ctr = c_xyz.mean(axis=0)
        ctr /= np.linalg.norm(ctr)
        center[k] = ctr
        chord[k] = float(np.linalg.norm(c_xyz - ctr[None, :], axis=1).max()) + 1e-9
        a0 = float(np.degrees(np.arctan2(ctr[1], ctr[0])) % 360.0)
        d0 = float(np.degrees(np.arcsin(np.clip(ctr[2], -1.0, 1.0))))
        ra0[k] = a0
        dec0[k] = d0
        vx, vy = _gnomonic_deg(c.ra, c.dec, a0, d0)
        vx_list.append(vx)
        vy_list.append(vy)
    return (
        center,
        chord,
        float(np.max(chord)),
        cKDTree(center),
        ra0,
        dec0,
        tuple(vx_list),
        tuple(vy_list),
    )


def _points_in_poly_2d(px, py, vx, vy):
    inside = np.zeros(len(px), dtype=bool)
    nv = len(vx)
    j = nv - 1
    for i in range(nv):
        yi, yj = vy[i], vy[j]
        cross = (yi > py) != (yj > py)
        if np.any(cross):
            x_int = vx[i] + (py[cross] - yi) * (vx[j] - vx[i]) / (yj - yi)
            inside[cross] ^= px[cross] < x_int
        j = i
    return inside


def points_in_sky_polygons(ra, dec, path):
    """True for each ``(ra, dec)`` position (deg) inside any polygon listed at ``path``."""
    ra = np.asarray(ra, dtype=np.float64)
    dec = np.asarray(dec, dtype=np.float64)
    hit = np.zeros(len(ra), dtype=bool)
    if not len(ra):
        return hit
    index = _polygon_index(Path(path).resolve())
    if index is None:
        return hit
    center, chord, max_chord, tree, ra0, dec0, vx_list, vy_list = index
    xyz = _unit_xyz(ra, dec)
    dist, _ = tree.query(xyz, distance_upper_bound=max_chord)
    near = np.flatnonzero(np.isfinite(dist))
    if not len(near):
        return hit
    matched = cKDTree(xyz[near]).query_ball_point(center, r=chord)
    ra_near = ra[near]
    dec_near = dec[near]
    for p_idx, hits in enumerate(matched):
        if not hits:
            continue
        cand = np.asarray(hits, dtype=np.intp)
        px, py = _gnomonic_deg(
            ra_near[cand], dec_near[cand], ra0[p_idx], dec0[p_idx]
        )
        inside = _points_in_poly_2d(px, py, vx_list[p_idx], vy_list[p_idx])
        if np.any(inside):
            hit[near[cand[inside]]] = True
    return hit
