"""Pure-header detector and sky-polygon mask for misplaced Subaru HSC chips.

Some single-exposure Subaru HSC chips were stacked up to 3" beside the other
exposures of a coadd. Each coadd's embedded archive tables record the AST
``SkyWcs`` with which every chip's pixels were warped, and the Hyper
Suprime-Cam focal plane is fixed across visits. Comparing each chip's nine
grid points against a leave-one-chip-out visit polynomial and its 15'
neighbours' residual plane flags chips offset by more than 0.2" within 48' of
the field centre (with an innermost-points fallback for outer-ring chips such
as CCD 100).
"""

import csv
import functools
import os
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
    "ra0",
    "dec0",
    "ra1",
    "dec1",
    "ra2",
    "dec2",
    "ra3",
    "dec3",
    "coadds",
)

_SCALE_MAS = 2.7e6  # 45 arcmin in mas
_POW = [(i, s - i) for s in range(6) for i in range(s + 1)]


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
):
    """Flag Subaru chips whose coadd astrometric solution departs from the camera.

    Parameters
    ----------
    tiles : array-like of str
        Tile names indexed by ``tile_idx``.
    tile_idx, visit, ccd : array-like of int
        Per-chip coadd index, visit ID, and detector ID (0..111).
    weight : array-like of float
        Per-chip coadd weight.
    ra, dec : numpy.ndarray
        ``(N, 9)`` sky coordinates (degrees) of the 3x3 pixel grid of each chip.
    band : str
        Filter band label (``"g"`` or ``"z"``).
    threshold_mas : float, optional
        Flagging threshold on worst residual inside ``r_max_arcmin`` [mas].
    r_max_arcmin : float, optional
        Focal-plane radius cut [arcmin] (default 48.0).
    inner_margin_arcmin : float, optional
        Fallback margin above a chip's innermost grid point when all points lie
        at ``R >= r_max_arcmin`` (default 2.5, capturing outer-ring CCD 100).

    Returns
    -------
    dict
        ``flagged`` (list of row dicts matching :data:`CSV_COLUMNS`), plus
        arrays ``res`` ``(N, 9, 2)``, ``worst_in`` ``(N,)``, ``mean`` ``(N, 2)``,
        ``sol`` ``(N,)``, and ``camera`` ``(112, 9, 2)``.
    """
    tiles = np.asarray(tiles, dtype=str)
    tile_idx = np.asarray(tile_idx, dtype=np.int64)
    visit = np.asarray(visit, dtype=np.int64)
    ccd = np.asarray(ccd, dtype=np.int64)
    weight = np.asarray(weight, dtype=np.float64)
    ra = np.asarray(ra, dtype=np.float64)
    dec = np.asarray(dec, dtype=np.float64)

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

    visits_map = {}
    vis_first = visit[first]
    order = np.argsort(vis_first, kind="mergesort")
    v_sorted = vis_first[order]
    f_sorted = first[order]
    splits = np.flatnonzero(np.diff(v_sorted)) + 1
    for grp in np.split(f_sorted, splits):
        if len(grp):
            v = int(visit[grp[0]])
            visits_map[v] = (grp, _gnomonic_mas(ra[grp], dec[grp]))

    # Multi-visit focal-plane initialization so no CCD (e.g. 9, 85) stays NaN.
    ref = max(visits_map, key=lambda v: len(np.unique(ccd[visits_map[v][0]])))
    camera = np.full((112, 9, 2), np.nan, dtype=np.float64)
    ref_r, ref_xi = visits_map[ref]
    ref_mean = ref_xi.reshape(-1, 2).mean(axis=0)
    for c_id, pts in zip(ccd[ref_r], ref_xi - ref_mean):
        camera[c_id] = pts

    # Fill any CCD absent from the reference visit via affine back-projection.
    missing_ccds = {
        int(c) for c in np.unique(ccd) if not np.isfinite(camera[c]).all()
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

    # 9 iterative rounds: order 3 (rounds 0..3), then order 5 (rounds 4..8).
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

    # Leave-one-chip-out residuals with 15' neighbor plane subtraction.
    res_u = np.full((len(u_sol), 9, 2), np.nan, dtype=np.float64)
    for v, (r, xi) in visits_map.items():
        fit_res = _fit_visit(xi, ccd[r], camera, alone=True, top=5)
        if fit_res is not None:
            res_u[inv[r]] = fit_res[0]
    res = res_u[inv]

    # Evaluate worst residual inside R < r_max_arcmin, with innermost-points fallback.
    cam_r = np.hypot(camera[..., 0], camera[..., 1]) / 6e4  # (112, 9) arcmin
    r_pts = cam_r[ccd]
    res_mag = np.hypot(res[..., 0], res[..., 1])
    ok_pt = r_pts < float(r_max_arcmin)
    no_pt = ~ok_pt.any(axis=1) & np.isfinite(r_pts).any(axis=1)
    if np.any(no_pt):
        r_min = np.nanmin(r_pts[no_pt], axis=1, keepdims=True)
        ok_pt[no_pt] = r_pts[no_pt] <= (r_min + float(inner_margin_arcmin))
    valid_pt = ok_pt & np.isfinite(res_mag)
    has_valid = valid_pt.any(axis=1)
    worst_in = np.full(len(ccd), np.nan, dtype=np.float64)
    if np.any(has_valid):
        worst_in[has_valid] = np.nanmax(
            np.where(valid_pt[has_valid], res_mag[has_valid], np.nan), axis=1
        )
    mean_res = np.mean(res, axis=1)

    # Emit one row per unique flagged chip solution (sorted by offset descending).
    flagged_sols = np.unique(inv[np.isfinite(worst_in) & (worst_in > threshold_mas)])
    flagged = []
    for s_id in flagged_sols:
        idx_all = np.flatnonzero(inv == s_id)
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
                "ra0": round(float(corners_ra[0]), 6),
                "dec0": round(float(corners_dec[0]), 6),
                "ra1": round(float(corners_ra[1]), 6),
                "dec1": round(float(corners_dec[1]), 6),
                "ra2": round(float(corners_ra[2]), 6),
                "dec2": round(float(corners_dec[2]), 6),
                "ra3": round(float(corners_ra[3]), 6),
                "dec3": round(float(corners_dec[3]), 6),
                "coadds": "|".join(coadd_list),
            }
        )
    flagged.sort(key=lambda r: (-r["offset_mas"], r["visit"], r["ccd"]))
    return {
        "flagged": flagged,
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
    """One flagged Subaru HSC chip polygon on the sky."""

    band: str
    visit: int
    ccd: int
    offset_mas: float
    ra: np.ndarray  # (4,) degrees
    dec: np.ndarray  # (4,) degrees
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
        ra = np.array([float(row[f"ra{k}"]) for k in range(4)], dtype=np.float64)
        dec = np.array([float(row[f"dec{k}"]) for k in range(4)], dtype=np.float64)
        coadds_raw = row.get("coadds", "").strip()
        coadds = tuple(coadds_raw.split("|")) if coadds_raw else ()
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
    """Build unit-sphere KD-tree and local tangent-plane quads for ``path``."""
    chips = read_misplaced_chips(path)
    if not chips:
        return None
    ras = np.vstack([c.ra for c in chips])
    decs = np.vstack([c.dec for c in chips])
    corners_xyz = np.stack(
        [_unit_xyz(ras[:, k], decs[:, k]) for k in range(4)], axis=1
    )
    center = corners_xyz.mean(axis=1)
    center /= np.linalg.norm(center, axis=1, keepdims=True)
    chord = (
        np.linalg.norm(corners_xyz - center[:, None, :], axis=2).max(axis=1)
        + 1e-9
    )
    ra0 = np.degrees(np.arctan2(center[:, 1], center[:, 0])) % 360.0
    dec0 = np.degrees(np.arcsin(np.clip(center[:, 2], -1.0, 1.0)))
    cos_dec0 = np.cos(np.radians(dec0))
    dra = (ras - ra0[:, None] + 180.0) % 360.0 - 180.0
    vx = dra * cos_dec0[:, None]
    vy = decs - dec0[:, None]
    return (
        center,
        chord,
        float(np.max(chord)),
        cKDTree(center),
        ra0,
        dec0,
        cos_dec0,
        vx,
        vy,
    )


def points_in_sky_polygons(ra, dec, path):
    """True for each ``(ra, dec)`` position (deg) inside any quad listed at ``path``."""
    ra = np.asarray(ra, dtype=np.float64)
    dec = np.asarray(dec, dtype=np.float64)
    hit = np.zeros(len(ra), dtype=bool)
    if not len(ra):
        return hit
    index = _polygon_index(Path(path).resolve())
    if index is None:
        return hit
    center, chord, max_chord, tree, ra0, dec0, cos_dec0, vx, vy = index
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
        px = (
            ((ra_near[cand] - ra0[p_idx] + 180.0) % 360.0 - 180.0)
            * cos_dec0[p_idx]
        )
        py = dec_near[cand] - dec0[p_idx]
        inside = np.zeros(len(px), dtype=bool)
        j = 3
        for i in range(4):
            yi, yj = vy[p_idx, i], vy[p_idx, j]
            cross = (yi > py) != (yj > py)
            if np.any(cross):
                x_int = vx[p_idx, i] + (py[cross] - yi) * (
                    vx[p_idx, j] - vx[p_idx, i]
                ) / (yj - yi)
                inside[cross] ^= px[cross] < x_int
            j = i
        if np.any(inside):
            hit[near[cand[inside]]] = True
    return hit
