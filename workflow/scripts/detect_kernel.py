#!/usr/bin/env python3
"""Write a tile's detection filter from its exposures' PSFEx models.

Run by tile_detect's prologue when the run config sets ``detect_kernel``
(Snakefile DETECT_KERNEL; tile.smk detect_kernel_pre). It reads

  --image        the tile image (its WCS and size)
  --headers      the tile's merged exposure headers (log_exp_headers*.sqlite,
                 tile_merge_headers): the WCS of every exposure CCD
  --exp-numbers  the tile's exposure list (find_exposures_runner)
  --exp-dir      the exposure forest ($SP_EXP), whose psfex_runner/output dirs
                 hold <pattern>-<exp>-<ccd>.psf (regularized in place when
                 psfex_reg_runner ran with non-zero penalty)

and writes the kernel as a SExtractor CONV NORM file (--conv) and a JSON
summary (--summary): the kernel's and the tile-mean PSF's shape, and the
coadd PSF's shape on the grid, which says how much the PSF varies across the
tile. With --kind coadd_psf_map it also writes the detection image (--det-out):
the tile (--image, with --weight) cross-correlated with the local coadd PSF
between grid points. See shapepipe.modules.psfex_interp_package.detect_kernel.
"""

import argparse
import os
import sys

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from sqlitedict import SqliteDict

from shapepipe.modules.psfex_interp_package import detect_kernel as dk
from shapepipe.pipeline.exp_utils import get_exp_output_dirs


def ccd_list(headers, exp_ids, psf_dirs, pattern):
    """One dict per exposure CCD with a usable PSFEx model."""
    store = SqliteDict(headers)
    out = []
    for exp_id, d in zip(exp_ids, psf_dirs):
        # data lists the indexed name (2362093p); headers and .psf files
        # carry the base ID, as get_exp_output_dirs strips it
        exp = exp_id[:-1] if exp_id[-1].isalpha() else exp_id
        hdrs = store[exp] if exp in store else store[exp_id]
        for ccd, h in enumerate(hdrs):
            path = f"{d}/{pattern}-{exp}-{ccd}.psf"
            if not isinstance(h, dict) or not os.path.exists(path):
                continue
            model = dk.read_psfex(path)
            if model is None:
                continue
            hd = fits.Header.fromstring(h["header"])
            out.append(
                dict(
                    exp=exp,
                    ccd=ccd,
                    wcs=h["WCS"],
                    model=model,
                    shape=(hd["NAXIS2"], hd["NAXIS1"]),
                )
            )
    store.close()
    return out


def main(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--image", required=True)
    p.add_argument("--headers", required=True)
    p.add_argument("--exp-numbers", required=True)
    p.add_argument("--exp-dir", required=True)
    p.add_argument("--pattern", default="star_split_ratio_80")
    p.add_argument("--kind", default="coadd_psf", choices=dk.KINDS)
    p.add_argument("--size", type=int, default=15)
    p.add_argument("--grid", type=int, default=16)
    p.add_argument("--default-colour", type=float, default=1.1)
    p.add_argument("--weight", help="tile weight (coadd_psf_map)")
    p.add_argument("--det-out", help="detection image to write (coadd_psf_map)")
    p.add_argument("--conv", required=True)
    p.add_argument("--summary", required=True)
    a = p.parse_args(argv)

    with open(a.exp_numbers) as f:
        exp_ids = [ln.strip() for ln in f if ln.strip()]
    psf_dirs = get_exp_output_dirs(a.exp_dir, a.exp_numbers, "psfex_runner")
    ccds = ccd_list(a.headers, exp_ids, psf_dirs, a.pattern)
    n_reg = sum("PSFREG_L" in c["model"][1] for c in ccds)
    hdr = fits.getheader(a.image, 0)
    if "NAXIS1" not in hdr or hdr.get("NAXIS", 0) == 0:
        hdr = fits.getheader(a.image, 1)
    grid = dk.coadd_psf_grid(
        WCS(hdr),
        (hdr["NAXIS2"], hdr["NAXIS1"]),
        ccds,
        n_grid=a.grid,
        size=max(25, a.size + 10),
        default_colour=a.default_colour,
    )
    ker, summ = dk.make_kernel(grid, a.kind, a.size)
    summ.update(
        image=a.image,
        n_ccd_models=len(ccds),
        n_ccd_regularized=n_reg,
        exposures=exp_ids,
    )
    m = summ["mean_psf"]
    dk.write_conv(
        a.conv,
        ker,
        f"{a.kind} detection kernel for {os.path.basename(a.image)}\n"
        f"tile-mean coadd PSF g1 {m['g1']:+.4f} g2 {m['g2']:+.4f} "
        f"sigma {m['sigma']:.3f} px over {summ['n_points']} grid points",
    )
    if a.kind == "coadd_psf_map":
        if not (a.weight and a.det_out):
            p.error("coadd_psf_map needs --weight and --det-out")
        img = fits.getdata(a.image).astype(np.float64)
        det = dk.detection_image(img, fits.getdata(a.weight), grid, a.size)
        fits.PrimaryHDU(det, header=hdr).writeto(a.det_out, overwrite=True)
        summ.update(detection_image=a.det_out)
    dk.write_summary(a.summary, summ)
    s = summ["spread"]
    reg_note = f" ({n_reg} regularized)" if n_reg else ""
    print(
        f"[detect_kernel] {a.kind}: kernel g1 {summ['kernel']['g1']:+.4f} "
        f"g2 {summ['kernel']['g2']:+.4f}; PSF across tile g1 {s['g1_mean']:+.4f}"
        f"+-{s['g1_std']:.4f} g2 {s['g2_mean']:+.4f}+-{s['g2_std']:.4f}; "
        f"{len(ccds)} CCD models{reg_note}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
