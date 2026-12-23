#!/usr/bin/env python3
"""Fetch the Gaia DR3 stars and binaries around tiles or an exposure.

Runs directly on any cluster login node with pure Python stdlib (no modules,
containers, or third-party packages required) by querying the ESA Gaia DR3 TAP
service and writing a standard ``numpy.load()``-compatible ``.npz`` file:

- ``ra``, ``dec`` (degrees, ``float64``): the binaries, which
  ``gaia_binary(XWIN_WORLD, YWIN_WORLD)`` reads via ``$SP_GAIA_BINARY_CAT``;
- with ``--include-stars``, ``star_ra``, ``star_dec``, ``phot_g_mean_mag``,
  ``bp_rp`` and ``is_binary``: every star, for the catalogue's star masks and the
  PSF stars' colours.

The rows are in the order of Gaia's ``source_id`` and the file carries no date,
so the same query gives the same bytes.

Gaia binary definition
----------------------
All ``gaiadr3.gaia_source`` entries with ``phot_g_mean_mag <= gmax`` (default
``21.5``) inside the padded bounding box(es) of the requested fields are fetched,
and their J2016.0 coordinates are propagated to ``epoch`` (default ``2020.0``)
using ``pmra`` and ``pmdec`` where finite. A source is classified as a binary
and written to the veto catalogue if **any** of the following holds:

1. ``ruwe > 1.4`` (elevated astrometric goodness-of-fit; unresolved binaries).
2. ``ipd_frac_multi_peak > 2`` (multi-peak image parameter determination).
3. ``non_single_star > 0`` (Gaia DR3 NSS astrometric/spectroscopic/eclipsing).
4. Another Gaia DR3 source (within the fetched ``phot_g_mean_mag <= gmax``
   sample) lies within ``pair_arcsec`` (default ``2.0`` arcsec) on the sky
   (DES Y6 / UNIONS close-pair veto).

During exposure star selection, ``gaia_binary(XWIN_WORLD, YWIN_WORLD)`` flags
every detection within ``1.0`` arcsec of any entry in this catalogue.

Usage
-----
    python3 workflow/scripts/build_gaia_binaries.py \\
        --tile-list path/to/tiles.txt \\
        --output path/to/gaia_binaries.npz
    python3 workflow/scripts/build_gaia_binaries.py --include-stars \\
        --exposure path/to/2113873p.fits.fz --output path/to/gaia_stars.npz
"""

import argparse
import array
import csv
import io
import math
import struct
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

DEFAULT_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
GAIA_DR3_EPOCH = 2016.0
DEFAULT_EPOCH = 2020.0
DEFAULT_GMAX = 21.5
DEFAULT_PAIR_ARCSEC = 2.0
DEFAULT_PAD_DEG = 1.0  # covers full ~1 deg MegaCam exposures overlapping edge tiles
TILE_PAD_DEG = 0.2  # one tile and the halos of the stars around it (up to 0.08 deg)
# One exposure: its CCDs reach 0.61 deg from the pointing, the box 0.25 + 0.40.
EXPOSURE_PAD_DEG = 0.4

RUWE_THRESHOLD = 1.4
IPD_MULTI_PEAK_THRESHOLD = 2.0


def read_tiles(path):
    """Read tile IDs (``XXX.YYY``), ignoring blank and ``#``-comment lines."""
    return list(
        dict.fromkeys(
            line.strip()
            for line in Path(path).read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#")
        )
    )


def tile_center_radec(tile):
    """Return CFIS/UNIONS tile centre ``(ra_deg, dec_deg)`` for ``XXX.YYY``."""
    x_str, y_str = tile.split(".")
    x, y = int(x_str), int(y_str)
    dec = y * 0.5 - 90.0
    cos_dec = max(math.cos(math.radians(dec)), 1e-6)
    ra = (x * 0.5 / cos_dec) % 360.0
    return ra, dec


def pointing(fits_path):
    """``(ra_deg, dec_deg)`` an exposure points at, from its primary header."""
    cards = {}
    with open(fits_path, "rb") as f:
        while "END" not in cards:
            block = f.read(2880)
            if len(block) != 2880:
                raise ValueError(f"truncated FITS header: {fits_path}")
            for i in range(0, 2880, 80):
                card = block[i:i + 80].decode("ascii", errors="ignore")
                cards[card[:8].strip()] = card[10:].split("/")[0]
    return float(cards["RA_DEG"]), float(cards["DEC_DEG"])


def cluster_boxes(centers, pad_deg=DEFAULT_PAD_DEG, merge_gap_deg=5.0, max_box_deg=15.0):
    """Group 0.5-deg fields, given by their centres, into padded ``(ra_min, ra_max, dec_min, dec_max)`` query boxes.

    Separates disconnected patches so multi-patch lists do not query empty
    sky between them, splits boxes that cross RA 0/360 into two clean intervals
    in ``[0, 360]``, and subdivides boxes wider than ``max_box_deg`` so each
    synchronous TAP query stays fast.
    """
    if not centers:
        return []
    n = len(centers)
    xyz = [
        (
            math.cos(math.radians(d)) * math.cos(math.radians(r)),
            math.cos(math.radians(d)) * math.sin(math.radians(r)),
            math.sin(math.radians(d)),
        )
        for r, d in centers
    ]
    cos_thr = math.cos(math.radians(merge_gap_deg))
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i in range(n):
        xi, yi, zi = xyz[i]
        for j in range(i + 1, n):
            xj, yj, zj = xyz[j]
            if xi * xj + yi * yj + zi * zj >= cos_thr:
                ri, rj = find(i), find(j)
                if ri != rj:
                    parent[rj] = ri

    groups = {}
    for i, pt in enumerate(centers):
        groups.setdefault(find(i), []).append(pt)

    boxes = []
    for pts in groups.values():
        ras = sorted(p[0] for p in pts)
        decs = [p[1] for p in pts]
        dec_lo = max(-90.0, min(decs) - 0.25 - pad_deg)
        dec_hi = min(90.0, max(decs) + 0.25 + pad_deg)
        cos_hi = max(math.cos(math.radians(max(abs(dec_lo), abs(dec_hi)))), 1e-3)
        ra_pad = (0.25 + pad_deg) / cos_hi

        # Minimal circular RA arc covering this cluster
        m = len(ras)
        best_gap = -1.0
        imax = 0
        for k in range(m):
            gap = (ras[k + 1] - ras[k]) if k + 1 < m else (ras[0] + 360.0 - ras[-1])
            if gap > best_gap:
                best_gap = gap
                imax = k
        arc_start = ras[(imax + 1) % m] - ra_pad
        arc_span = (360.0 - best_gap) + 2.0 * ra_pad

        if arc_span >= 360.0:
            ra_intervals = [(0.0, 360.0)]
        else:
            a0 = arc_start % 360.0
            a1 = a0 + arc_span
            if a1 <= 360.0:
                ra_intervals = [(a0, a1)]
            else:
                ra_intervals = [(a0, 360.0), (0.0, a1 - 360.0)]

        for r0, r1 in ra_intervals:
            n_ra = max(1, int(math.ceil((r1 - r0) / max_box_deg)))
            n_dec = max(1, int(math.ceil((dec_hi - dec_lo) / max_box_deg)))
            dr = (r1 - r0) / n_ra
            dd = (dec_hi - dec_lo) / n_dec
            for ir in range(n_ra):
                for idc in range(n_dec):
                    boxes.append(
                        (
                            r0 + ir * dr,
                            r0 + (ir + 1) * dr,
                            dec_lo + idc * dd,
                            dec_lo + (idc + 1) * dd,
                        )
                    )
    return boxes


def propagate_positions(ra, dec, pmra, pmdec, epoch=DEFAULT_EPOCH):
    """Propagate Gaia DR3 J2016.0 positions to ``epoch`` using finite proper motions."""
    dt = float(epoch - GAIA_DR3_EPOCH)
    ra_out = []
    dec_out = []
    for r, d, pr, pd in zip(ra, dec, pmra, pmdec):
        r_new = float(r)
        d_new = float(d)
        if dt != 0.0:
            cos_d = max(math.cos(math.radians(d_new)), 1e-6)
            if math.isfinite(pr):
                r_new = (r_new + (pr * dt) / (3.6e6 * cos_d)) % 360.0
            if math.isfinite(pd):
                d_new = max(-90.0, min(90.0, d_new + (pd * dt) / 3.6e6))
        ra_out.append(r_new)
        dec_out.append(d_new)
    return ra_out, dec_out


def _close_pair_mask(ra, dec, pair_arcsec):
    """Return list[bool] flagging sources with another Gaia source within ``pair_arcsec``."""
    n = len(ra)
    if n < 2 or pair_arcsec <= 0.0:
        return [False] * n

    chord2 = (2.0 * math.sin(0.5 * math.radians(pair_arcsec / 3600.0))) ** 2
    d_deg = pair_arcsec / 3600.0
    order = sorted(range(n), key=lambda i: dec[i])

    dec_s = [dec[i] for i in order]
    xyz_s = []
    for i in order:
        rr = math.radians(ra[i])
        dd = math.radians(dec[i])
        cd = math.cos(dd)
        xyz_s.append((cd * math.cos(rr), cd * math.sin(rr), math.sin(dd)))

    close_s = [False] * n
    j = 0
    for i in range(n):
        di = dec_s[i]
        while j < n and dec_s[j] - di <= d_deg:
            j += 1
        xi, yi, zi = xyz_s[i]
        for k in range(i + 1, j):
            xk, yk, zk = xyz_s[k]
            dx = xk - xi
            dy = yk - yi
            dz = zk - zi
            if dx * dx + dy * dy + dz * dz <= chord2:
                close_s[i] = True
                close_s[k] = True

    out = [False] * n
    for pos, idx in enumerate(order):
        out[idx] = close_s[pos]
    return out


def classify_gaia_binaries(
    ra,
    dec,
    pmra,
    pmdec,
    ruwe,
    ipd_frac_multi_peak,
    non_single_star,
    *,
    epoch=DEFAULT_EPOCH,
    pair_arcsec=DEFAULT_PAIR_ARCSEC,
):
    """Propagate positions to ``epoch`` and apply the 4-clause Gaia binary definition.

    Returns ``(ra_bin, dec_bin, mask)`` where ``ra_bin`` and ``dec_bin`` are
    lists of propagated coordinates of the flagged binary sources.
    """
    ra_p, dec_p = propagate_positions(ra, dec, pmra, pmdec, epoch=epoch)
    close = _close_pair_mask(ra_p, dec_p, pair_arcsec)

    mask = []
    ra_bin = []
    dec_bin = []
    for r, d, rw, ip, ns, cp in zip(
        ra_p, dec_p, ruwe, ipd_frac_multi_peak, non_single_star, close
    ):
        is_bin = (
            (math.isfinite(rw) and rw > RUWE_THRESHOLD)
            or (math.isfinite(ip) and ip > IPD_MULTI_PEAK_THRESHOLD)
            or (math.isfinite(ns) and ns > 0.0)
            or cp
        )
        mask.append(is_bin)
        if is_bin:
            ra_bin.append(r)
            dec_bin.append(d)
    return ra_bin, dec_bin, mask


def _npy_bytes_1d(values, dtype_descr, fmt_char):
    """Encode a 1D list or scalar as standard NumPy ``.npy`` v1.0 bytes."""
    if isinstance(values, (int, float)):
        shape_str = "()"
        payload = struct.pack("<" + fmt_char, values)
    else:
        shape_str = f"({len(values)},)"
        arr = array.array(fmt_char, values)
        if sys.byteorder != "little":
            arr.byteswap()
        payload = arr.tobytes()
    header_dict = (
        f"{{'descr': '{dtype_descr}', 'fortran_order': False, 'shape': {shape_str}, }}"
    ).encode("ascii")
    # Pad header + newline so magic(6) + ver(2) + hlen(2) + header is 64-byte aligned
    pad = (64 - (10 + len(header_dict) + 1) % 64) % 64
    header = header_dict + b" " * pad + b"\n"
    return b"\x93NUMPY\x01\x00" + struct.pack("<H", len(header)) + header + payload


def write_npz(
    path,
    ra_bin,
    dec_bin,
    *,
    epoch,
    gmax,
    pair_arcsec,
    n_tiles,
    n_gaia_total,
    stars=None,
):
    """Write an ``.npz`` readable by ``numpy.load()`` without requiring numpy.

    Uncompressed and with the zip format's zero date on every member, so that
    equal contents are equal bytes on any machine.
    """
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(out, "w") as zf:
        def write(name, data):
            zf.writestr(zipfile.ZipInfo(name), data)

        write("ra.npy", _npy_bytes_1d(ra_bin, "<f8", "d"))
        write("dec.npy", _npy_bytes_1d(dec_bin, "<f8", "d"))
        write("epoch.npy", _npy_bytes_1d(float(epoch), "<f8", "d"))
        write("gmax.npy", _npy_bytes_1d(float(gmax), "<f8", "d"))
        write("pair_arcsec.npy", _npy_bytes_1d(float(pair_arcsec), "<f8", "d"))
        write("n_tiles.npy", _npy_bytes_1d(int(n_tiles), "<i8", "q"))
        write("n_gaia_total.npy", _npy_bytes_1d(int(n_gaia_total), "<i8", "q"))
        write("n_binaries.npy", _npy_bytes_1d(int(len(ra_bin)), "<i8", "q"))
        if stars is not None:
            write("star_ra.npy", _npy_bytes_1d(stars["ra"], "<f8", "d"))
            write("star_dec.npy", _npy_bytes_1d(stars["dec"], "<f8", "d"))
            write(
                "phot_g_mean_mag.npy", _npy_bytes_1d(stars["gmag"], "<f8", "d")
            )
            write("bp_rp.npy", _npy_bytes_1d(stars["bp_rp"], "<f8", "d"))
            write(
                "is_binary.npy",
                _npy_bytes_1d([1 if m else 0 for m in stars["is_binary"]], "<i1", "b"),
            )


def _parse_float(val):
    return float(val) if val else math.nan


def query_gaia_box(
    box,
    gmax=DEFAULT_GMAX,
    tap_url=DEFAULT_TAP_URL,
    timeout=180,
    retries=3,
    include_stars=False,
):
    """Fetch Gaia DR3 sources inside one ``(ra0, ra1, dec0, dec1)`` box via TAP."""
    r0, r1, d0, d1 = box
    extra_cols = ", phot_g_mean_mag, bp_rp" if include_stars else ""
    adql = (
        "SELECT source_id, ra, dec, pmra, pmdec, ruwe, "
        f"ipd_frac_multi_peak, non_single_star{extra_cols} "
        "FROM gaiadr3.gaia_source "
        f"WHERE ra BETWEEN {r0:.6f} AND {r1:.6f} "
        f"AND dec BETWEEN {d0:.6f} AND {d1:.6f} "
        f"AND phot_g_mean_mag <= {gmax:.3f}"
    )
    payload = urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}
    ).encode("utf-8")

    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(tap_url, data=payload, method="POST")
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                text = resp.read().decode("utf-8")
            reader = csv.DictReader(io.StringIO(text))
            rows = []
            for row in reader:
                rec = (
                    int(row["source_id"]),
                    _parse_float(row["ra"]),
                    _parse_float(row["dec"]),
                    _parse_float(row["pmra"]),
                    _parse_float(row["pmdec"]),
                    _parse_float(row["ruwe"]),
                    _parse_float(row["ipd_frac_multi_peak"]),
                    _parse_float(row["non_single_star"]),
                )
                if include_stars:
                    rec = rec + (
                        _parse_float(row["phot_g_mean_mag"]),
                        _parse_float(row["bp_rp"]),
                    )
                rows.append(rec)
            return rows
        except (urllib.error.URLError, TimeoutError, ValueError) as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(2.0 * attempt)
    raise RuntimeError(f"Gaia DR3 TAP query failed for box {box}: {last_err}") from last_err


SYNC_ROW_LIMIT = 50000  # the ESA TAP sync endpoint truncates a result at this many rows


def query_gaia_box_complete(box, **kw):
    """All Gaia DR3 sources in ``box``: a box whose query hits the sync row
    limit is split into four and each quarter fetched the same way."""
    rows = query_gaia_box(box, **kw)
    if len(rows) < SYNC_ROW_LIMIT:
        return rows
    r0, r1, d0, d1 = box
    if r1 - r0 < 0.01 and d1 - d0 < 0.01:
        raise RuntimeError(f"Gaia DR3 TAP query for box {box} still returns {len(rows)} rows "
                           f"(the {SYNC_ROW_LIMIT}-row cap) at 0.01 deg: the catalogue would be truncated")
    rm, dm = (r0 + r1) / 2, (d0 + d1) / 2
    out = []
    for q in ((r0, rm, d0, dm), (rm, r1, d0, dm), (r0, rm, dm, d1), (rm, r1, dm, d1)):
        out += query_gaia_box_complete(q, **kw)
    return out


def build_catalogue(
    centers,
    output_path,
    *,
    pad_deg=DEFAULT_PAD_DEG,
    epoch=DEFAULT_EPOCH,
    gmax=DEFAULT_GMAX,
    pair_arcsec=DEFAULT_PAIR_ARCSEC,
    tap_url=DEFAULT_TAP_URL,
    include_stars=False,
):
    """Query Gaia DR3 around the fields' centres, classify binaries, and write
    ``output_path``."""
    boxes = cluster_boxes(centers, pad_deg=pad_deg)
    by_id = {}
    for idx, box in enumerate(boxes, 1):
        rows = query_gaia_box_complete(
            box, gmax=gmax, tap_url=tap_url, include_stars=include_stars
        )
        for rec in rows:
            by_id[rec[0]] = rec
        print(
            f"[{idx}/{len(boxes)}] box={tuple(round(v, 2) for v in box)}: "
            f"+{len(rows)} rows (unique={len(by_id)})",
            flush=True,
        )

    stars = None
    if by_id:
        arr = [by_id[i] for i in sorted(by_id)]
        ra_bin, dec_bin, bin_mask = classify_gaia_binaries(
            [r[1] for r in arr],
            [r[2] for r in arr],
            [r[3] for r in arr],
            [r[4] for r in arr],
            [r[5] for r in arr],
            [r[6] for r in arr],
            [r[7] for r in arr],
            epoch=epoch,
            pair_arcsec=pair_arcsec,
        )
        if include_stars:
            ra_p, dec_p = propagate_positions(
                [r[1] for r in arr],
                [r[2] for r in arr],
                [r[3] for r in arr],
                [r[4] for r in arr],
                epoch=epoch,
            )
            stars = {
                "ra": ra_p,
                "dec": dec_p,
                "gmag": [r[8] for r in arr],
                "bp_rp": [r[9] for r in arr],
                "is_binary": bin_mask,
            }
    else:
        ra_bin, dec_bin = [], []
        if include_stars:
            stars = {"ra": [], "dec": [], "gmag": [], "bp_rp": [], "is_binary": []}

    write_npz(
        output_path,
        ra_bin,
        dec_bin,
        epoch=epoch,
        gmax=gmax,
        pair_arcsec=pair_arcsec,
        n_tiles=len(centers),
        n_gaia_total=len(by_id),
        stars=stars,
    )
    print(
        f"Wrote {output_path}: {len(ra_bin)} Gaia binaries out of {len(by_id)} sources "
        f"across {len(centers)} fields ({len(boxes)} boxes).",
        flush=True,
    )
    return len(ra_bin), len(by_id)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Fetch the Gaia DR3 stars and binaries around tiles or an exposure."
    )
    where = parser.add_mutually_exclusive_group(required=True)
    where.add_argument("--tile-list", type=Path, help="Tile list file (XXX.YYY)")
    where.add_argument("--exposure", type=Path, help="An exposure's FITS image")
    parser.add_argument("--output", required=True, type=Path, help="Output .npz path")
    parser.add_argument("--pad-deg", type=float,
                        help=f"Sky padding around the 0.5-deg fields (deg; default {DEFAULT_PAD_DEG} "
                        f"for tiles, {EXPOSURE_PAD_DEG} for an exposure)")
    parser.add_argument("--epoch", type=float, default=DEFAULT_EPOCH, help="Target epoch for proper motion (Julian year)")
    parser.add_argument("--gmax", type=float, default=DEFAULT_GMAX, help="Maximum Gaia G magnitude")
    parser.add_argument("--pair-arcsec", type=float, default=DEFAULT_PAIR_ARCSEC, help="Close-pair radius (arcsec)")
    parser.add_argument("--tap-url", default=DEFAULT_TAP_URL, help="Gaia DR3 TAP sync endpoint")
    parser.add_argument(
        "--include-stars",
        action="store_true",
        help="Also store propagated positions, phot_g_mean_mag, bp_rp, and is_binary "
        "for all fetched stars (used by Stage 2 native MASK_NATIVE and Stage 1 star colours)",
    )
    args = parser.parse_args(argv)

    if args.exposure:
        centers, pad_deg = [pointing(args.exposure)], EXPOSURE_PAD_DEG
    else:
        centers = [tile_center_radec(t) for t in read_tiles(args.tile_list)]
        pad_deg = DEFAULT_PAD_DEG
    if not centers:
        print(f"No tiles found in {args.tile_list}", file=sys.stderr)
        return 1
    build_catalogue(
        centers,
        args.output,
        pad_deg=pad_deg if args.pad_deg is None else args.pad_deg,
        epoch=args.epoch,
        gmax=args.gmax,
        pair_arcsec=args.pair_arcsec,
        tap_url=args.tap_url,
        include_stars=args.include_stars,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
