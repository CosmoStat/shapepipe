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
import logging
import os
import resource
import sys
import time

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from shapepipe.modules.psfex_interp_package import detect_kernel as dk
from shapepipe.pipeline.exp_utils import get_exp_output_dirs
from shapepipe.utilities import threads

logger = logging.getLogger(__name__)


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format="%(message)s")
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
    p.add_argument("--star-thresh", type=float, default=dk.DEFAULT_STAR_THRESH,
                   help="fewest stars a CCD's PSF model may rest on")
    p.add_argument("--weight", help="tile weight (coadd_psf_map)")
    p.add_argument("--det-out", help="detection image to write (coadd_psf_map)")
    p.add_argument("--backend", default="auto", choices=dk.DETECT_BACKENDS)
    p.add_argument("--workers", type=int, default=0)
    p.add_argument("--counter-conv", help="also write counter-stretched .conv from the same PSF grid")
    p.add_argument("--counter-summary", help="JSON summary for fused counter_psf_filter")
    p.add_argument("--counter-strength", type=float, default=0.6)
    p.add_argument("--conv", required=True)
    p.add_argument("--summary", required=True)
    a = p.parse_args(argv)

    t0 = time.perf_counter()
    with open(a.exp_numbers) as f:
        exp_ids = [ln.strip() for ln in f if ln.strip()]
    psf_dirs = get_exp_output_dirs(a.exp_dir, a.exp_numbers, "psfex_runner")
    ccds = dk.collect_ccds(a.headers, exp_ids, psf_dirs, a.pattern)
    hdr = fits.getheader(a.image, 0)
    if "NAXIS1" not in hdr or hdr.get("NAXIS", 0) == 0:
        hdr = fits.getheader(a.image, 1)
    t_grid = time.perf_counter()
    grid = dk.coadd_psf_grid(
        WCS(hdr),
        (int(hdr["NAXIS2"]), int(hdr["NAXIS1"])),
        ccds,
        n_grid=a.grid,
        size=max(25, a.size + 10),
        default_colour=a.default_colour,
        star_thresh=a.star_thresh,
    )
    psf_grid_s = time.perf_counter() - t_grid
    ker, summ = dk.make_kernel(grid, a.kind, a.size)
    n_used = int(grid["n_ccd_models"])
    n_reg = int(grid["n_ccd_regularized"])
    summ.update(
        image=a.image,
        n_ccd_models=n_used,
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
    if a.counter_conv:
        from shapepipe.modules.psfex_interp_package import counter_filter as cf

        t_cf = time.perf_counter()
        valid = grid["n_exp"] > 0
        mean_psf = None
        cf_summ = {
            "n_points": int(valid.sum()),
            "n_ccd_models": n_used,
            "n_ccd_regularized": n_reg,
        }
        if np.any(valid):
            mean_psf = grid["psf"][valid].mean(axis=0)
            tot = mean_psf.sum()
            if tot > 0:
                mean_psf /= tot
            cf_summ["mean_psf"] = summ["mean_psf"]
            cf_summ["spread"] = {
                "g1_mean": summ["spread"]["g1_mean"],
                "g1_std": summ["spread"]["g1_std"],
                "g2_mean": summ["spread"]["g2_mean"],
                "g2_std": summ["spread"]["g2_std"],
            }
        cker, kinfo = cf.counter_kernel(
            mean_psf, size=a.size, strength=a.counter_strength
        )
        ccomment = f"counter_psf_filter for {os.path.basename(a.image)}"
        if not kinfo["fallback"]:
            ccomment += (
                f"\ntile-mean coadd PSF g1 {m['g1']:+.4f} g2 {m['g2']:+.4f} "
                f"sigma {m['sigma']:.3f} px over {cf_summ['n_points']} grid points"
            )
        dk.write_conv(a.counter_conv, cker, ccomment)
        if a.counter_summary:
            cf_summ.update(
                image=a.image,
                exposures=exp_ids,
                kernel=kinfo,
                timing={"fused_with_detect_kernel": True, "kernel_s": float(time.perf_counter() - t_cf)},
            )
            dk.write_summary(a.counter_summary, cf_summ)

    det_img_s = 0.0
    if a.kind == "coadd_psf_map":
        if not (a.weight and a.det_out):
            p.error("coadd_psf_map needs --weight and --det-out")
        t_det = time.perf_counter()
        # Keep float32 end-to-end and mask zero-weight pixels in place to bound peak RSS.
        img = np.asarray(fits.getdata(a.image), dtype=np.float32)
        wt = np.asarray(fits.getdata(a.weight), dtype=np.float32)
        img[wt <= 0] = 0.0
        del wt
        n_workers = a.workers if a.workers > 0 else min(4, threads.claimed())
        det = dk.detection_image(
            img,
            None,
            grid,
            size=a.size,
            backend=a.backend,
            n_workers=n_workers,
            inplace=True,
        )
        del img
        fits.PrimaryHDU(det, header=hdr).writeto(a.det_out, overwrite=True)
        det_img_s = time.perf_counter() - t_det
        summ["det_out"] = a.det_out
        summ["backend"] = dk._resolve_detect_backend(a.backend)
    ru = resource.getrusage(resource.RUSAGE_SELF)
    summ["timing"] = {
        "psf_grid_s": float(psf_grid_s),
        "detection_image_s": float(det_img_s),
        "total_s": float(time.perf_counter() - t0),
        "cpu_s": float(ru.ru_utime + ru.ru_stime),
        "peak_rss_mb": float(ru.ru_maxrss / 1024.0),
    }
    dk.write_summary(a.summary, summ)
    s = summ["spread"]
    reg_note = f" ({n_reg} regularized)" if n_reg else ""
    logger.info(
        "[detect_kernel] %s: kernel g1 %+.4f g2 %+.4f; PSF across tile "
        "g1 %+.4f+-%0.4f g2 %+.4f+-%0.4f; %d CCD models%s",
        a.kind,
        summ["kernel"]["g1"],
        summ["kernel"]["g2"],
        s["g1_mean"],
        s["g1_std"],
        s["g2_mean"],
        s["g2_std"],
        n_used,
        reg_note,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
