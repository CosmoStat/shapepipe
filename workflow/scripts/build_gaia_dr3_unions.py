#!/usr/bin/env python3
"""Build gaia_dr3_unions.h5: the stars of Gaia DR3 over the whole survey, for the
catalogue's star masks and the colours of the PSF stars.

    build_gaia_dr3_unions.py fetch STAGE_DIR --like gaia_dr4_unions.h5      # internet, one thread
    build_gaia_dr3_unions.py assemble STAGE_DIR OUTPUT --like gaia_dr4_unions.h5

It holds every source of G <= 21.5, with a colour or without one, in the HEALPix pixels of
the DR4 table (build_gaia_dr4_unions.py), and is laid out like it: rows in the order of the
nested pixels of order 6, of which `hpx6_offsets` gives the first row of each. Columns: `ra`
and `dec` moved to epoch 2020.0, `phot_g_mean_mag`, `bp_rp`. The colours of DR4 are not those
of DR3, to which the PSF's colours are calibrated: 0.2 mag redder at G = 20.

The source is the copy of gaia_source that LSDB serves in HATS partitions, of which only the
columns needed are read.
"""

import argparse
import os
import urllib.request
from pathlib import Path

import h5py
import hpgeom
import numpy as np
import pyarrow.compute as pc
import pyarrow.parquet as pq

HATS = "https://data.lsdb.io/hats/gaia_dr3/gaia"
COLUMNS = ["ra", "dec", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp"]
GMAX = 21.5
ORDER, NSIDE, N_PIXELS = 6, 64, 12 * 64**2
EPOCH, DR3_EPOCH = 2020.0, 2016.0


def partitions(footprint):
    """(order, pixel) of the HATS partitions that overlap order-6 pixels."""
    with urllib.request.urlopen(f"{HATS}/partition_info.csv", timeout=60) as answer:
        rows = [tuple(map(int, line.split(",")[:2]))
                for line in answer.read().decode().split()[1:]]

    def overlaps(order, pixel):
        shift = 2 * (order - ORDER)
        if shift >= 0:
            return bool(footprint[pixel >> shift])
        return footprint[pixel << -shift:(pixel + 1) << -shift].any()
    return [p for p in rows if overlaps(*p)]


def fetch(stage, footprint):
    import fsspec

    web = fsspec.filesystem("https")
    wanted = partitions(footprint)
    for i, (order, pixel) in enumerate(wanted, 1):
        dest = stage / f"{order}_{pixel}.parquet"
        if dest.exists():
            continue
        url = (f"{HATS}/dataset/Norder={order}/Dir={pixel // 10000 * 10000}/"
               f"Npix={pixel}.parquet")
        with web.open(url) as f:
            table = pq.read_table(f, columns=COLUMNS, use_threads=False, pre_buffer=False)
        table = table.filter(pc.less_equal(table["phot_g_mean_mag"], GMAX))
        part = dest.with_name(f".part.{dest.name}")
        pq.write_table(table, part)
        part.rename(dest)
        print(f"[{i}/{len(wanted)}] {dest.name}: {len(table)} stars", flush=True)
    (stage / "COMPLETE").write_text("\n".join(f"{o}_{p}" for o, p in wanted))


def assemble(stage, output, footprint):
    parts = []
    for name in (stage / "COMPLETE").read_text().split():
        table = pq.read_table(stage / f"{name}.parquet")
        ra, dec, pmra, pmdec, g, colour = (
            table[c].to_numpy().astype(float) for c in COLUMNS)
        years = (EPOCH - DR3_EPOCH) / 3.6e6
        ra = (ra + np.nan_to_num(pmra) * years / np.cos(np.radians(dec))) % 360
        dec = dec + np.nan_to_num(pmdec) * years
        pixel = hpgeom.angle_to_pixel(NSIDE, ra, dec, nest=True)
        keep = footprint[pixel]
        parts.append([a[keep] for a in (pixel, ra, dec, g, colour)])
    pixel, ra, dec, g, colour = map(np.concatenate, zip(*parts))
    order = np.argsort(pixel, kind="stable")
    part = output.with_name(f".part.{output.name}")
    with h5py.File(part, "w") as h:
        h.attrs.update(gaia_release="DR3", source=HATS, gmax=GMAX, ref_epoch=EPOCH,
                       healpix_order=ORDER, healpix_nside=NSIDE, healpix_scheme="NESTED",
                       n_sources=len(order))
        h["hpx6_offsets"] = np.searchsorted(pixel[order], np.arange(N_PIXELS + 1))
        h["footprint_pix6"] = np.flatnonzero(footprint)
        for name, column, kind in (("ra", ra, "f8"), ("dec", dec, "f8"),
                                   ("phot_g_mean_mag", g, "f4"), ("bp_rp", colour, "f4")):
            h.create_dataset(name, data=column[order].astype(kind), chunks=(min(65536, len(order)),),
                             compression="gzip", shuffle=True)
    os.replace(part, output)
    print(f"{output}: {len(order)} stars, {np.isnan(colour).sum()} without a colour")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("verb", choices=["fetch", "assemble"])
    p.add_argument("stage_dir", type=Path)
    p.add_argument("output", type=Path, nargs="?")
    p.add_argument("--like", required=True, help="the DR4 table, for the pixels it covers")
    a = p.parse_args()
    footprint = np.zeros(N_PIXELS, bool)
    with h5py.File(a.like) as h:
        footprint[h["footprint_pix6"][:]] = True
    if a.verb == "fetch":
        a.stage_dir.mkdir(parents=True, exist_ok=True)
        fetch(a.stage_dir, footprint)
    else:
        assemble(a.stage_dir, a.output, footprint)


if __name__ == "__main__":
    main()
