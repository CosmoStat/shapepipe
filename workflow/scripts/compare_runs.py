"""Compare two runs of the same tiles: same answer, bit for bit or statistically?

Runs inside the container (h5py, numpy, astropy):

    sp container exec python workflow/scripts/compare_runs.py summarize <dir> -o a.json
    sp container exec python workflow/scripts/compare_runs.py compare a.json b.json [-o c.json]

`summarize` reads every final catalogue, single-epoch refit table and
psf_headers.json under <dir> (a campaign's products_dir, its shard_NNN
directories, or one shard; see workflow/scripts/allocation.py for the layout)
and writes per tile: row counts and a sha256 of every final-catalogue column
(rows ordered by NUMBER) and single-epoch column (rows ordered by id, exp,
ccd, i_epoch); summary statistics of the shape columns; and the PSF header
values per exposure-CCD. Summaries are small enough to keep beside a run and
to carry between machines.

`compare` gives a verdict: `bitwise-identical` (every hash and PSF header
equal), `shapes identical` (every NGMIX_ and single-epoch column equal, other
columns differ), `statistically identical` (some shape column differs, but
every shape statistic's mean agrees within 3 sigma per tile), or
`DIFFERENT`, with the differing columns per tile.
"""
import argparse
import glob
import hashlib
import json
from pathlib import Path

import numpy as np

SHAPE_COLS = ["NGMIX_G1_NOSHEAR", "NGMIX_G2_NOSHEAR", "NGMIX_T_NOSHEAR", "NGMIX_SNR_NOSHEAR",
              "NGMIX_T_PSF_ORIG_NOSHEAR", "NGMIX_G1_PSF_ORIG_NOSHEAR", "NGMIX_G2_PSF_ORIG_NOSHEAR",
              "R11", "R22"]
EP_COLS = ["g1_noshear", "g2_noshear", "T_noshear", "s2n_noshear"]


def col_hash(a):
    a = np.ascontiguousarray(a)
    return hashlib.sha256(a.dtype.str.encode() + a.tobytes()).hexdigest()[:16]


def stats(x):
    x = np.asarray(x, dtype=np.float64)
    x = x[np.isfinite(x)]
    if not len(x):
        return {"n": 0}
    return {"n": int(len(x)), "mean": float(x.mean()), "std": float(x.std()),
            "q01": float(np.quantile(x, 0.01)), "q50": float(np.median(x)), "q99": float(np.quantile(x, 0.99))}


def summarize_final(path):
    import h5py
    with h5py.File(path) as h:
        cols = {k: h[k][()] for k in h.keys() if isinstance(h[k], h5py.Dataset)}
    order = np.argsort(cols["NUMBER"], kind="stable")
    cols = {k: v[order] for k, v in cols.items()}
    ok = cols["NGMIX_MCAL_FLAGS"] == 0
    derived = {"R11": (cols["NGMIX_G1_1P"] - cols["NGMIX_G1_1M"]) / 0.02,
               "R22": (cols["NGMIX_G2_2P"] - cols["NGMIX_G2_2M"]) / 0.02}
    return {"rows": int(len(order)), "mcal_ok": int(ok.sum()),
            "hash": {k: col_hash(v) for k, v in sorted(cols.items())},
            "stats": {c: stats((derived[c] if c in derived else cols[c])[ok]) for c in SHAPE_COLS}}


def summarize_epochs(paths):
    from astropy.io import fits
    tabs = []
    for p in paths:
        with fits.open(p) as h:
            tabs.append(np.asarray(h[1].data))
    if not tabs:
        return None
    t = np.concatenate(tabs)
    t = t[np.lexsort((t["i_epoch"], t["ccd"], t["exp"], t["id"]))]
    ok = t["flags_noshear"] == 0
    return {"rows": int(len(t)), "hash": {k: col_hash(t[k]) for k in t.dtype.names},
            "stats": {c: stats(t[c][ok]) for c in EP_COLS}}


def summarize(d):
    tiles = {}
    for f in sorted(glob.glob(f"{d}/**/products/tiles/*/*/final_cat-*.hdf5", recursive=True)):
        tile = Path(f).parent.name
        tiles.setdefault(tile, {})["final_cat"] = summarize_final(f)
    for tile in tiles:
        ep = sorted(glob.glob(f"{d}/**/single_epoch/ngmix_1ep-{tile.replace('.', '-')}_*.fits",
                              recursive=True))
        tiles[tile]["single_epoch"] = summarize_epochs(ep)
    psf = {}
    for f in sorted(glob.glob(f"{d}/**/psf_headers.json", recursive=True)):
        psf.update(json.loads(Path(f).read_text()))
    return {"tiles": tiles, "psf_headers": dict(sorted(psf.items()))}


def compare(ref, new):
    """Bitwise verdict, the list of differing columns, and z-scores of the shape statistics."""
    out = {"tiles_missing": sorted(set(ref["tiles"]) - set(new["tiles"])),
           "tiles_extra": sorted(set(new["tiles"]) - set(ref["tiles"])), "differing": {}, "z": {}}
    for tile in sorted(set(ref["tiles"]) & set(new["tiles"])):
        for kind in ("final_cat", "single_epoch"):
            r, n = ref["tiles"][tile].get(kind), new["tiles"][tile].get(kind)
            if not r or not n:
                out["differing"][f"{tile}/{kind}"] = ["missing"]
                continue
            diff = [k for k in r["hash"] if r["hash"][k] != n["hash"].get(k)]
            if r["rows"] != n["rows"]:
                diff.insert(0, f"rows {r['rows']} vs {n['rows']}")
            if diff:
                out["differing"][f"{tile}/{kind}"] = diff
            for c, rs in r["stats"].items():
                ns = n["stats"][c]
                if rs["n"] and ns["n"]:
                    se = np.hypot(rs["std"] / np.sqrt(rs["n"]), ns["std"] / np.sqrt(ns["n"]))
                    out["z"][f"{tile}/{kind}/{c}"] = (ns["mean"] - rs["mean"]) / se if se > 0 else 0.0
    rp, np_ = ref["psf_headers"], new["psf_headers"]
    out["psf_ccds"] = {"ref": len(rp), "new": len(np_),
                       "differing": sorted(k for k in rp if rp[k] != np_.get(k))}
    complete = not (out["tiles_missing"] or out["tiles_extra"])
    bitwise = complete and not (out["differing"] or out["psf_ccds"]["differing"])
    shapes = complete and not any(
        c == "missing" or c.startswith(("rows", "NGMIX_")) or kind.endswith("single_epoch")
        for kind, cols in out["differing"].items() for c in cols)
    zmax = max((abs(v) for v in out["z"].values()), default=0.0)
    out["max_abs_z"] = zmax
    out["verdict"] = ("bitwise-identical" if bitwise else
                      "shapes identical" if shapes else
                      "statistically identical" if zmax < 3 and complete else "DIFFERENT")
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = p.add_subparsers(dest="action", required=True)
    s = sub.add_parser("summarize")
    s.add_argument("dir")
    s.add_argument("-o", "--out", required=True)
    c = sub.add_parser("compare")
    c.add_argument("reference")
    c.add_argument("new")
    c.add_argument("-o", "--out", default="")
    a = p.parse_args()
    if a.action == "summarize":
        doc = {"source": str(Path(a.dir).resolve()), **summarize(a.dir)}
        Path(a.out).write_text(json.dumps(doc, indent=1) + "\n")
        print(f"[summarize] {len(doc['tiles'])} tiles, {len(doc['psf_headers'])} CCD PSFs "
              f"-> {a.out}")
        return
    res = compare(json.loads(Path(a.reference).read_text()), json.loads(Path(a.new).read_text()))
    if a.out:
        Path(a.out).write_text(json.dumps(res, indent=1) + "\n")
    print(f"[compare] {a.new} vs {a.reference}: {res['verdict']} (max |z| "
          f"{res['max_abs_z']:.2f}; {len(res['differing'])} tile tables differ; "
          f"{len(res['psf_ccds']['differing'])} of {res['psf_ccds']['ref']} CCD PSFs differ)")
    for k, v in res["differing"].items():
        print(f"  {k}: {', '.join(v[:8])}{' ...' if len(v) > 8 else ''}")


if __name__ == "__main__":
    main()
