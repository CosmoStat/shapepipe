#!/usr/bin/env python3
"""Write a tile's counter-stretched SExtractor filter (.conv) from exposure PSFEx models.

Run by tile_detect when ``counter_psf_filter: true`` is set in the workflow
config. Evaluates the overlapping exposure PSFEx models on a 16x16 grid across
the tile, builds the tile-mean coadd PSF, and solves for a 15x15 Gaussian
filter stretched across the PSF so that ``PSF * filter`` is round while keeping
constant Gaussian determinant (within ~1.5% of ``gauss_3.0_7x7.conv``'s L2
noise norm).
"""

import argparse
import logging
import os
import resource
import sys
import time

from astropy.io import fits
from astropy.wcs import WCS

from shapepipe.modules.psfex_interp_package import counter_filter as cf
from shapepipe.modules.psfex_interp_package import detect_kernel as dk
from shapepipe.pipeline.exp_utils import get_exp_output_dirs

logger = logging.getLogger(__name__)


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--image", required=True)
    p.add_argument("--headers", required=True)
    p.add_argument("--exp-numbers", required=True)
    p.add_argument("--exp-dir", required=True)
    p.add_argument("--pattern", default="star_split_ratio_80")
    p.add_argument("--size", type=int, default=15)
    p.add_argument("--grid", type=int, default=16)
    p.add_argument("--default-colour", type=float, default=1.1)
    p.add_argument("--star-thresh", type=float, default=dk.DEFAULT_STAR_THRESH,
                   help="fewest stars a CCD's PSF model may rest on")
    p.add_argument("--strength", type=float, default=0.6)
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
    tile_wcs = WCS(hdr)
    tile_shape = (int(hdr["NAXIS2"]), int(hdr["NAXIS1"]))

    t_grid = time.perf_counter()
    mean_psf, summary = cf.tile_mean_psf(
        tile_wcs,
        tile_shape,
        ccds,
        n_grid=a.grid,
        size=max(25, a.size + 10),
        default_colour=a.default_colour,
        star_thresh=a.star_thresh,
    )
    psf_grid_s = time.perf_counter() - t_grid
    t_ker = time.perf_counter()
    ker, kinfo = cf.counter_kernel(mean_psf, size=a.size, strength=a.strength)
    kernel_s = time.perf_counter() - t_ker
    ru = resource.getrusage(resource.RUSAGE_SELF)
    summary.update(
        image=a.image,
        exposures=exp_ids,
        kernel=kinfo,
        timing={
            "psf_grid_s": float(psf_grid_s),
            "kernel_s": float(kernel_s),
            "total_s": float(time.perf_counter() - t0),
            "cpu_s": float(ru.ru_utime + ru.ru_stime),
            "peak_rss_mb": float(ru.ru_maxrss / 1024.0),
        },
    )
    comment = f"counter_psf_filter for {os.path.basename(a.image)}"
    if not kinfo["fallback"]:
        m = summary["mean_psf"]
        comment += (
            f"\ntile-mean coadd PSF g1 {m['g1']:+.4f} g2 {m['g2']:+.4f} "
            f"sigma {m['sigma']:.3f} px over {summary['n_points']} grid points"
        )
    dk.write_conv(a.conv, ker, comment)
    dk.write_summary(a.summary, summary)

    if kinfo["fallback"]:
        logger.warning(
            "[counter_psf_filter] WARNING: 0 valid PSFEx models for %s; "
            "falling back to round 3-px Gaussian",
            a.image,
        )
    else:
        s = summary["spread"]
        reg = (
            f" ({summary['n_ccd_regularized']} regularized)"
            if summary["n_ccd_regularized"]
            else ""
        )
        logger.info(
            "[counter_psf_filter] kernel g1 %+.4f g2 %+.4f (res |g| %.1e); "
            "PSF g1 %+.4f+-%0.4f g2 %+.4f+-%0.4f; %d CCDs%s",
            kinfo["g1"],
            kinfo["g2"],
            kinfo["residual_g"],
            s["g1_mean"],
            s["g1_std"],
            s["g2_mean"],
            s["g2_std"],
            summary["n_ccd_models"],
            reg,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
