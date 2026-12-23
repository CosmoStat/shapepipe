#!/usr/bin/env python3
"""Build one compact, offline, HEALPix-indexed Gaia DR4 veto catalogue for the
whole UNIONS footprint from ESA's Gaia DR4 bulk Parquet CDN.

Two stages so login nodes do network I/O only and Slurm compute nodes do the
cross-boundary neighbour search and HDF5 assembly without internet access:

  1. ``fetch`` (run on a login node with internet):
     Reads the UNIONS tile list(s), finds every Gaia DR4 HEALPix region that
     overlaps the padded UNIONS footprint (plus a one-pixel halo for exact
     cross-boundary ``sep2_arcsec``), and streams ONLY the needed columns from
     ``GaiaSource`` plus ``source_id`` (and ``source_id_secondary``) from the
     five NSS/pair tables (``NssMultiplicity``, ``NssTwoBodyOrbit``,
     ``NssAccelerationAstro``, ``NssResolvedPair``, ``OpticalPair``) and
     ``GalaxyCandidates`` into ``--stage-dir``.

  2. ``assemble`` (run on a compute node, offline):
     Computes exact cross-boundary nearest-neighbour separation ``sep2_arcsec``
     at epoch 2017.5 via per-pixel + neighbour-ring 3D ``cKDTree``, joins the
     NSS/pair/galaxy-candidate bitmask ``nss_flags``, evaluates Calibrated Gaia
     DR4 Cut A (``veto_cut_a``), trims to the padded UNIONS footprint, sorts by
     nested HEALPix order 6 (``nside=64``), and writes one compact HDF5 file
     readable by ShapePipe compute nodes in <5 ms per CCD with ``h5py`` alone.

Calibrated Gaia DR4 Cut A (``unions/psf/gaia-binary-veto-psfex-refit-test``):
    ``ruwe > 1.4``
    OR ``ipd_frac_multi_peak > 2``
    OR ``(nss_flags & 0x1F) != 0``  (any of the 5 NSS / OpticalPair tables)
    OR ``sep2_arcsec < 1.5``
    OR ``blended > 0``

``nss_flags`` uint8 bitmask:
    bit 0 (1):  NssMultiplicity
    bit 1 (2):  NssTwoBodyOrbit
    bit 2 (4):  NssAccelerationAstro
    bit 3 (8):  NssResolvedPair   (both primary and secondary)
    bit 4 (16): OpticalPair       (both primary and secondary)
    bit 5 (32): GalaxyCandidates
"""

from __future__ import annotations

import argparse
import concurrent.futures
import glob
import io
import json
import math
import os
import re
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np

CDN_BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4"
GAIA_DR4_EPOCH = 2017.5
HPX_ORDER = 6
HPX_NSIDE = 1 << HPX_ORDER  # 64 -> 49,152 pixels (~0.84 deg^2 each)

GAIA_COLS = [
    "source_id",
    "ra",
    "dec",
    "pmra",
    "pmdec",
    "phot_g_mean_mag",
    "bp_rp",
    "ruwe",
    "ipd_frac_multi_peak",
    "ipd_gof_harmonic_amplitude",
    "blended",
]

AUX_TABLES = [
    ("Non-single_stars/NssMultiplicity", "nss_mult", 0, ["source_id"]),
    ("Non-single_stars/NssTwoBodyOrbit", "nss_tbo", 1, ["source_id"]),
    ("Non-single_stars/NssAccelerationAstro", "nss_acc", 2, ["source_id"]),
    (
        "Non-single_stars/NssResolvedPair",
        "nss_rp",
        3,
        ["source_id", "source_id_secondary"],
    ),
    (
        "Non-single_stars/OpticalPair",
        "opt_pair",
        4,
        ["source_id", "source_id_secondary"],
    ),
    ("Extra-galactic/GalaxyCandidates", "galcand", 5, ["source_id"]),
]

# Cut A thresholds (Calibrated Gaia DR4 Cut A)
CUT_A_RUWE = 1.4
CUT_A_FMP = 2
CUT_A_SEP2_ARCSEC = 1.5
CUT_A_NSS_MASK = 0x1F  # bits 0..4: the 5 NSS + OpticalPair tables


def read_tile_centers(tile_files: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """Read unique UNIONS CFIS ``XXX.YYY`` tiles and return ``(ra, dec)`` deg."""
    tiles: set[tuple[int, int]] = set()
    for pat in tile_files:
        paths = glob.glob(pat) or [pat]
        for fn in paths:
            with open(fn) as f:
                for ln in f:
                    s = ln.strip()
                    if not s or s.startswith("#"):
                        continue
                    s = s.replace("CFIS.", "").replace(".r.fits", "")
                    parts = s.split(".")
                    if len(parts) >= 2 and parts[0].isdigit() and parts[1].isdigit():
                        tiles.add((int(parts[0]), int(parts[1])))
    if not tiles:
        raise ValueError(f"No tiles parsed from {tile_files!r}")
    ras, decs = [], []
    for x, y in sorted(tiles):
        dec = y * 0.5 - 90.0
        ra = (x * 0.5 / max(math.cos(math.radians(dec)), 1e-6)) % 360.0
        ras.append(ra)
        decs.append(dec)
    return np.asarray(ras, dtype=np.float64), np.asarray(decs, dtype=np.float64)


def footprint_pixels(
    ras: np.ndarray, decs: np.ndarray, pad_deg: float = 1.5
) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(footprint_pix6, halo_pix6)`` nested HEALPix order-6 arrays."""
    import healpy as hp

    pad_rad = math.radians(pad_deg)
    vecs = hp.ang2vec(ras, decs, lonlat=True)
    fp_set: set[int] = set()
    for v in vecs:
        fp_set.update(
            int(p) for p in hp.query_disc(HPX_NSIDE, v, pad_rad, inclusive=True, nest=True)
        )
    halo_set = set(fp_set)
    for p in fp_set:
        for nb in hp.get_all_neighbours(HPX_NSIDE, p, nest=True):
            if nb >= 0:
                halo_set.add(int(nb))
    return (
        np.array(sorted(fp_set), dtype=np.int64),
        np.array(sorted(halo_set), dtype=np.int64),
    )


def region_to_order_pix(reg: str) -> tuple[int, int]:
    """Decode ESA DR4 ``region=<hex_base><base4_sub>`` into ``(order, nest_pix)``."""
    base = int(reg[0], 16)
    sub = reg[1:]
    order = len(sub)
    pix = base * (4**order) + int(sub, 4)
    return order, pix


def list_table_files(table_subpath: str) -> dict[str, list[str]]:
    """Fetch ``_data_file_sizes.txt`` for a DR4 CDN table and group by region."""
    url = f"{CDN_BASE}/{table_subpath}/_data_file_sizes.txt"
    text = urllib.request.urlopen(url, timeout=30).read().decode("utf-8")
    by_reg: dict[str, list[str]] = {}
    for ln in text.splitlines():
        if "\t" not in ln:
            continue
        rel = ln.split("\t")[0].strip().lstrip("./")
        m = re.search(r"region=([^/]+)", rel)
        if m:
            by_reg.setdefault(m.group(1), []).append(rel)
    return by_reg


def select_overlapping_regions(
    regions: list[str], halo_pix6: set[int]
) -> list[str]:
    """Return all DR4 region keys overlapping any order-6 pixel in ``halo_pix6``."""
    hit = []
    for reg in sorted(regions):
        order, pix = region_to_order_pix(reg)
        if order <= HPX_ORDER:
            shift = 2 * (HPX_ORDER - order)
            lo, hi = pix << shift, (pix + 1) << shift
            if any(lo <= p < hi for p in halo_pix6):
                hit.append(reg)
        else:
            shift = 2 * (order - HPX_ORDER)
            if (pix >> shift) in halo_pix6:
                hit.append(reg)
    return hit


def _download_parquet_cols(
    url: str, cols: list[str], dest: Path, retries: int = 4
) -> tuple[str, int]:
    """HTTP range-read only ``cols`` from a remote Parquet file and save locally."""
    import fsspec
    import pyarrow.parquet as pq

    if dest.exists() and dest.stat().st_size > 0:
        return (dest.name, -1)
    tmp = dest.with_suffix(".parquet.tmp")
    last_err = None
    for attempt in range(retries):
        try:
            fs = fsspec.filesystem("https")
            with fs.open(url, "rb") as f:
                tbl = pq.read_table(f, columns=cols)
            pq.write_table(tbl, tmp, compression="zstd", compression_level=3)
            os.replace(tmp, dest)
            return (dest.name, tbl.num_rows)
        except Exception as err:
            last_err = err
            if tmp.exists():
                tmp.unlink(missing_ok=True)
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed fetching {url}: {last_err}")


def cmd_fetch(args: argparse.Namespace) -> None:
    stage = Path(args.stage_dir)
    gs_dir = stage / "gaia_source"
    aux_dir = stage / "aux"
    gs_dir.mkdir(parents=True, exist_ok=True)
    aux_dir.mkdir(parents=True, exist_ok=True)

    ras, decs = read_tile_centers(args.tile_files)
    fp_pix6, halo_pix6 = footprint_pixels(ras, decs, pad_deg=args.pad_deg)
    halo_set = set(halo_pix6.tolist())
    print(
        f"Footprint: {len(ras)} tiles -> {len(fp_pix6)} order-{HPX_ORDER} pixels "
        f"(halo {len(halo_pix6)})",
        flush=True,
    )

    gs_by_reg = list_table_files("GaiaSource")
    hit_regs = select_overlapping_regions(list(gs_by_reg), halo_set)
    gs_tasks = []
    for reg in hit_regs:
        for rel in gs_by_reg[reg]:
            fname = os.path.basename(rel)
            gs_tasks.append((f"{CDN_BASE}/GaiaSource/{rel}", GAIA_COLS, gs_dir / fname))
    print(
        f"GaiaSource: {len(hit_regs)} regions, {len(gs_tasks)} parquet files",
        flush=True,
    )

    # Save manifest for offline assemble stage
    manifest = {
        "pad_deg": args.pad_deg,
        "hpx_order": HPX_ORDER,
        "hpx_nside": HPX_NSIDE,
        "n_tiles": int(len(ras)),
        "hit_regions": hit_regs,
        "footprint_pix6": fp_pix6.tolist(),
        "halo_pix6": halo_pix6.tolist(),
    }
    (stage / "manifest.json").write_text(json.dumps(manifest, indent=2))

    # Fetch GaiaSource column subsets
    t0 = time.time()
    done = 0
    total_rows = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = [
            ex.submit(_download_parquet_cols, url, cols, dst)
            for url, cols, dst in gs_tasks
        ]
        for fut in concurrent.futures.as_completed(futs):
            name, nrows = fut.result()
            done += 1
            if nrows > 0:
                total_rows += nrows
            if done % 15 == 0 or done == len(gs_tasks):
                print(
                    f"  GaiaSource {done}/{len(gs_tasks)} ({total_rows:,} new rows, "
                    f"{time.time()-t0:.1f}s)",
                    flush=True,
                )

    # Fetch auxiliary NSS / OpticalPair / GalaxyCandidates source_id columns
    for subpath, short, _bit, cols in AUX_TABLES:
        t1 = time.time()
        by_reg = list_table_files(subpath)
        sub_dir = aux_dir / short
        sub_dir.mkdir(exist_ok=True)
        tasks = []
        for reg in hit_regs:
            for rel in by_reg.get(reg, []):
                tasks.append(
                    (f"{CDN_BASE}/{subpath}/{rel}", cols, sub_dir / os.path.basename(rel))
                )
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
            futs = [
                ex.submit(_download_parquet_cols, url, c, dst)
                for url, c, dst in tasks
            ]
            rows_aux = 0
            for fut in concurrent.futures.as_completed(futs):
                _, nr = fut.result()
                if nr > 0:
                    rows_aux += nr
        print(
            f"  {short:10s}: {len(tasks)} files ({rows_aux:,} new rows, {time.time()-t1:.1f}s)",
            flush=True,
        )

    # Also save an offline-readable npz of the aux source_id arrays if assemble
    # runs in an environment without pyarrow (e.g. ShapePipe's container).
    import pyarrow.parquet as pq

    print("Converting staged Parquet chunks to compact NumPy/HDF5 staging for offline assemble...", flush=True)
    # Wait: if assemble runs with uv's pyarrow venv on compute node (already cached!),
    # or converts right here? Writing lightweight per-region .npz or reading parquet in assemble:
    # Let's check: assemble can run with the same uv venv (offline with --offline) OR
    # we can keep parquet if pyarrow is in the venv! We'll save aux ID sets as .npy too.
    for _subpath, short, _bit, cols in AUX_TABLES:
        sub_dir = aux_dir / short
        arrs = []
        for p in sorted(sub_dir.glob("*.parquet")):
            t = pq.read_table(p, columns=cols)
            for c in cols:
                arr = t[c].to_numpy(zero_copy_only=False)
                arr = arr[np.isfinite(arr)] if np.issubdtype(arr.dtype, np.floating) else arr
                arrs.append(arr.astype(np.int64))
        uniq = np.unique(np.concatenate(arrs)) if arrs else np.empty(0, dtype=np.int64)
        np.save(aux_dir / f"{short}_ids.npy", uniq)
        print(f"  saved {short}_ids.npy: {len(uniq):,} unique source_ids", flush=True)
    print(f"Fetch complete in {time.time()-t0:.1f}s", flush=True)


def _radec_to_xyz(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    ra = np.deg2rad(ra_deg)
    dec = np.deg2rad(dec_deg)
    cd = np.cos(dec)
    return np.column_stack([cd * np.cos(ra), cd * np.sin(ra), np.sin(dec)])


def cmd_assemble(args: argparse.Namespace) -> None:
    import h5py
    import healpy as hp
    import pyarrow.parquet as pq
    from scipy.spatial import cKDTree

    t0 = time.time()
    stage = Path(args.stage_dir)
    manifest = json.loads((stage / "manifest.json").read_text())
    fp_pix6 = np.asarray(manifest["footprint_pix6"], dtype=np.int64)
    halo_pix6 = np.asarray(manifest["halo_pix6"], dtype=np.int64)
    fp_set = np.zeros(12 * HPX_NSIDE * HPX_NSIDE, dtype=bool)
    fp_set[fp_pix6] = True
    halo_set = np.zeros(12 * HPX_NSIDE * HPX_NSIDE, dtype=bool)
    halo_set[halo_pix6] = True

    # Load all staged GaiaSource files, keeping only halo_pix6 rows
    gs_files = sorted((stage / "gaia_source").glob("*.parquet"))
    print(f"Loading {len(gs_files)} staged GaiaSource files...", flush=True)
    chunks = {c: [] for c in GAIA_COLS}
    pix6_chunks = []
    n_raw = 0
    for p in gs_files:
        t = pq.read_table(p, columns=GAIA_COLS)
        n_raw += t.num_rows
        sid = t["source_id"].to_numpy(zero_copy_only=False).astype(np.int64)
        # Nested HEALPix order 6 directly from Gaia source_id (exact: order 12 is sid >> 35)
        p6 = (sid >> (35 + 2 * (12 - HPX_ORDER))).astype(np.int64)
        keep = halo_set[p6]
        if not np.any(keep):
            continue
        pix6_chunks.append(p6[keep])
        for c in GAIA_COLS:
            arr = t[c].to_numpy(zero_copy_only=False)
            chunks[c].append(arr[keep])

    pix6 = np.concatenate(pix6_chunks)
    del pix6_chunks
    data = {}
    dtypes = {
        "source_id": np.int64,
        "ra": np.float64,
        "dec": np.float64,
        "pmra": np.float32,
        "pmdec": np.float32,
        "phot_g_mean_mag": np.float32,
        "bp_rp": np.float32,
        "ruwe": np.float32,
        "ipd_frac_multi_peak": np.int16,
        "ipd_gof_harmonic_amplitude": np.float32,
        "blended": np.int8,
    }
    for c in GAIA_COLS:
        raw = np.concatenate(chunks[c])
        chunks[c].clear()
        if np.issubdtype(dtypes[c], np.integer):
            # Handle nullable integer arrays (float/object with NaN/None)
            if np.issubdtype(raw.dtype, np.floating):
                raw = np.where(np.isfinite(raw), raw, 0)
            elif raw.dtype == object:
                raw = np.array([0 if v is None else int(v) for v in raw], dtype=dtypes[c])
        data[c] = raw.astype(dtypes[c], copy=False)
    del chunks
    n_halo = len(pix6)
    print(
        f"Loaded {n_halo:,} halo rows (from {n_raw:,} raw) in {time.time()-t0:.1f}s",
        flush=True,
    )

    # Sort by pix6 so each pixel is a contiguous slice!
    order = np.argsort(pix6, kind="mergesort")
    pix6 = pix6[order]
    for c in GAIA_COLS:
        data[c] = data[c][order]
    del order

    n_pix_total = 12 * HPX_NSIDE * HPX_NSIDE
    halo_offsets = np.searchsorted(pix6, np.arange(n_pix_total + 1, dtype=np.int64))

    # Exact cross-boundary sep2_arcsec for every pixel in fp_pix6!
    print("Computing exact cross-boundary sep2_arcsec per HEALPix order-6 pixel...", flush=True)
    t_sep = time.time()
    sep2 = np.full(n_halo, np.nan, dtype=np.float32)
    ra_all = data["ra"]
    dec_all = data["dec"]

    for idx_i, p in enumerate(fp_pix6):
        lo, hi = int(halo_offsets[p]), int(halo_offsets[p + 1])
        if hi == lo:
            continue
        # Gather this pixel + its 8 order-6 neighbours (guaranteed >= 0.45 deg buffer!)
        nbs = [int(p)] + [
            int(nb) for nb in hp.get_all_neighbours(HPX_NSIDE, int(p), nest=True) if nb >= 0
        ]
        slices = []
        for q in nbs:
            q0, q1 = int(halo_offsets[q]), int(halo_offsets[q + 1])
            if q1 > q0:
                slices.append((q0, q1))
        ra_loc = np.concatenate([ra_all[a:b] for a, b in slices])
        dec_loc = np.concatenate([dec_all[a:b] for a, b in slices])
        xyz_loc = _radec_to_xyz(ra_loc, dec_loc)
        xyz_q = xyz_loc[: (hi - lo)]
        if len(xyz_loc) < 2:
            sep2[lo:hi] = np.inf
            continue
        tree = cKDTree(xyz_loc)
        dists, _ = tree.query(xyz_q, k=2, workers=1)
        # dists[:, 0] is self (0.0); dists[:, 1] is nearest OTHER Gaia DR4 source
        sep_arcsec = np.rad2deg(2.0 * np.arcsin(np.clip(dists[:, 1] / 2.0, 0.0, 1.0))) * 3600.0
        sep2[lo:hi] = sep_arcsec.astype(np.float32)
        if (idx_i + 1) % 2000 == 0 or (idx_i + 1) == len(fp_pix6):
            print(
                f"  sep2 {idx_i+1}/{len(fp_pix6)} pixels ({time.time()-t_sep:.1f}s)",
                flush=True,
            )

    # Trim from halo to exact padded UNIONS footprint (fp_pix6)
    in_fp = fp_set[pix6]
    pix6 = pix6[in_fp]
    sep2 = sep2[in_fp]
    for c in GAIA_COLS:
        data[c] = data[c][in_fp]
    n_fp = len(pix6)
    print(f"Trimmed to padded UNIONS footprint: {n_fp:,} sources", flush=True)

    # Join auxiliary NSS / OpticalPair / GalaxyCandidates bitmask
    aux_dir = stage / "aux"
    nss_flags = np.zeros(n_fp, dtype=np.uint8)
    sid = data["source_id"]
    for _subpath, short, bit, _cols in AUX_TABLES:
        ids = np.load(aux_dir / f"{short}_ids.npy")
        if len(ids) == 0:
            continue
        # ids is sorted unique; searchsorted is O(N log M) and low-memory
        pos = np.searchsorted(ids, sid)
        hit = (pos < len(ids)) & (ids[np.minimum(pos, len(ids) - 1)] == sid)
        nss_flags |= np.where(hit, np.uint8(1 << bit), np.uint8(0))
        print(f"  {short:10s}: {int(hit.sum()):,} matched in UNIONS footprint", flush=True)

    # Evaluate Calibrated Gaia DR4 Cut A
    ruwe = data["ruwe"]
    fmp = data["ipd_frac_multi_peak"]
    blended = data["blended"]
    veto_cut_a = (
        (np.isfinite(ruwe) & (ruwe > CUT_A_RUWE))
        | (fmp > CUT_A_FMP)
        | ((nss_flags & CUT_A_NSS_MASK) != 0)
        | (np.isfinite(sep2) & (sep2 < CUT_A_SEP2_ARCSEC))
        | (blended > 0)
    )
    print(
        f"Calibrated Gaia DR4 Cut A: {int(veto_cut_a.sum()):,} / {n_fp:,} "
        f"({100.0 * veto_cut_a.mean():.3f}%) sources flagged",
        flush=True,
    )

    # Build final order-6 offsets array (49,153 entries)
    offsets = np.searchsorted(pix6, np.arange(n_pix_total + 1, dtype=np.int64))
    assert offsets[-1] == n_fp

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_out = out_path.with_suffix(".h5.tmp")
    chunk_len = 65536
    print(f"Writing compact HDF5 to {out_path}...", flush=True)
    with h5py.File(tmp_out, "w") as h:
        h.attrs["gaia_release"] = "DR4"
        h.attrs["ref_epoch"] = GAIA_DR4_EPOCH
        h.attrs["healpix_order"] = HPX_ORDER
        h.attrs["healpix_nside"] = HPX_NSIDE
        h.attrs["healpix_scheme"] = "NESTED"
        h.attrs["pad_deg"] = float(manifest["pad_deg"])
        h.attrs["n_tiles"] = int(manifest["n_tiles"])
        h.attrs["n_sources"] = int(n_fp)
        h.attrs["n_veto_cut_a"] = int(veto_cut_a.sum())
        h.attrs["cut_a_definition"] = (
            "ruwe > 1.4 | ipd_frac_multi_peak > 2 | (nss_flags & 0x1F) != 0 | "
            "sep2_arcsec < 1.5 | blended > 0"
        )
        h.attrs["nss_flag_bits"] = json.dumps(
            {
                "0": "NssMultiplicity",
                "1": "NssTwoBodyOrbit",
                "2": "NssAccelerationAstro",
                "3": "NssResolvedPair",
                "4": "OpticalPair",
                "5": "GalaxyCandidates",
            }
        )
        h.create_dataset("hpx6_offsets", data=offsets)
        h.create_dataset("footprint_pix6", data=fp_pix6)

        all_arrays = {
            **data,
            "sep2_arcsec": sep2,
            "nss_flags": nss_flags,
            "veto_cut_a": veto_cut_a.astype(np.uint8),
        }
        for name, arr in all_arrays.items():
            h.create_dataset(
                name,
                data=arr,
                chunks=(min(chunk_len, max(1, len(arr))),),
                compression="gzip",
                compression_opts=4,
            )

    os.replace(tmp_out, out_path)
    sz_mb = out_path.stat().st_size / 1e6
    print(f"Wrote {out_path} ({sz_mb:.1f} MB) in {time.time()-t0:.1f}s total", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_f = sub.add_parser("fetch", help="Download needed DR4 columns from ESA CDN (login node)")
    p_f.add_argument("--tile-files", nargs="+", required=True, help="UNIONS tile list files/globs")
    p_f.add_argument("--stage-dir", required=True, help="Staging directory for downloaded chunks")
    p_f.add_argument("--pad-deg", type=float, default=1.5, help="Footprint pad in degrees")
    p_f.add_argument("--workers", type=int, default=6, help="Parallel HTTP workers")

    p_a = sub.add_parser("assemble", help="Compute sep2, join NSS, write compact HDF5 (compute node)")
    p_a.add_argument("--stage-dir", required=True, help="Staging directory from fetch")
    p_a.add_argument("--output", required=True, help="Output HDF5 path")

    args = ap.parse_args()
    if args.cmd == "fetch":
        cmd_fetch(args)
    else:
        cmd_assemble(args)


if __name__ == "__main__":
    main()
