"""Cross-cluster parity: does a cluster's run of patches/parity give Fir's answer?

Runs inside the stack's container (h5py, numpy, astropy), through kit/v210:
  kit/v210 <cluster> parity summarize [--patch parity] [--run-dir DIR]
      summarise collected/<stack>/<patch>/ (or a run dir) into summary-<cluster>.json there
  kit/v210 fir parity reference
      commit Fir's summary as results/<stack>/parity/reference.json
  kit/v210 <cluster> parity compare [--against FILE]
      compare this cluster's summary with the reference (or another summary)

The summary holds, per tile: row counts and a sha256 of every column of the
final catalogue (rows ordered by NUMBER) and of the single-epoch tables (rows
ordered by id, exp, ccd, i_epoch); summary statistics of the shape columns;
and the PSF header values per exposure-CCD. Equal hashes everywhere mean
bitwise-identical. Otherwise the comparison names each differing column and
tests whether the shape statistics agree within their sampling errors.
"""
import argparse
import glob
import hashlib
import json
import os
import re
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
    for f in sorted(glob.glob(f"{d}/shard_*/products/tiles/*/*/final_cat-*.hdf5")):
        tile = Path(f).parent.name
        tiles.setdefault(tile, {})["final_cat"] = summarize_final(f)
    for tile in tiles:
        ep = sorted(glob.glob(f"{d}/shard_*/single_epoch/ngmix_1ep-{tile.replace('.', '-')}_*.fits"))
        tiles[tile]["single_epoch"] = summarize_epochs(ep)
    psf = {}
    for f in sorted(glob.glob(f"{d}/shard_*/psf_headers.json")):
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
    bitwise = not (out["differing"] or out["tiles_missing"] or out["tiles_extra"] or out["psf_ccds"]["differing"])
    zmax = max((abs(v) for v in out["z"].values()), default=0.0)
    out["max_abs_z"] = zmax
    out["verdict"] = ("bitwise-identical" if bitwise else
                      "statistically identical" if zmax < 3 and not out["tiles_missing"] else "DIFFERENT")
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("action", choices=["summarize", "reference", "compare"])
    p.add_argument("--stack", required=True)
    p.add_argument("--root", required=True)
    p.add_argument("--repo", required=True)
    p.add_argument("--cluster", required=True)
    p.add_argument("--patch", default="parity")
    p.add_argument("--run-dir", default="", help="summarise this run dir instead of collected/")
    p.add_argument("--against", default="", help="summary to compare with instead of the reference")
    a = p.parse_args()
    cdir = Path(a.run_dir or f"{a.root}/collected/{a.stack}/{a.patch}")
    mine = cdir / f"summary-{a.cluster}.json"
    ref = Path(a.repo) / "results" / a.stack / a.patch / "reference.json"
    if a.action == "summarize":
        doc = {"stack": a.stack, "patch": a.patch, "cluster": a.cluster, "source": str(cdir), **summarize(cdir)}
        mine.write_text(json.dumps(doc, indent=1) + "\n")
        print(f"[parity] {len(doc['tiles'])} tiles, {len(doc['psf_headers'])} CCD PSFs summarised -> {mine}")
    elif a.action == "reference":
        ref.parent.mkdir(parents=True, exist_ok=True)
        ref.write_text(mine.read_text())
        print(f"[parity] reference <- {mine}; commit {ref}")
    else:
        other = Path(a.against) if a.against else ref
        res = compare(json.loads(other.read_text()), json.loads(mine.read_text()))
        out = Path(a.repo) / "results" / a.stack / a.patch / f"compare-{a.cluster}.json"
        out.write_text(json.dumps(res, indent=1) + "\n")
        print(f"[parity] {a.cluster} vs {other.name}: {res['verdict']} (max |z| {res['max_abs_z']:.2f}; "
              f"{len(res['differing'])} tile tables differ; {len(res['psf_ccds']['differing'])} CCD PSFs differ) -> {out}")
        for k, v in list(res["differing"].items())[:10]:
            print(f"  {k}: {', '.join(v[:8])}{' ...' if len(v) > 8 else ''}")


if __name__ == "__main__":
    main()
