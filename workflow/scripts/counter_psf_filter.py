#!/usr/bin/env python3
"""Write a tile's counter-stretched SExtractor filter (.conv) from exposure PSFEx models.

Run by tile_detect when ``counter_psf_filter: true`` is set in the workflow
config. Evaluates the overlapping exposure PSFEx models on a 16x16 grid across
the tile, builds the tile-mean coadd PSF, and solves for a 15x15 Gaussian
filter stretched across the PSF so that ``PSF * filter`` is round while keeping
the same area and L2 noise norm as ``gauss_3.0_7x7.conv``.
"""

import argparse
import os
import sys

from astropy.io import fits
from astropy.wcs import WCS
from sqlitedict import SqliteDict

from shapepipe.modules.psfex_interp_package import counter_filter as cf
from shapepipe.pipeline.exp_utils import get_exp_output_dirs


def _collect_ccds(headers_path, exp_ids, psf_dirs, pattern):
    store = SqliteDict(headers_path)
    ccds = []
    try:
        for exp_id, psf_dir in zip(exp_ids, psf_dirs):
            exp = exp_id[:-1] if exp_id[-1].isalpha() else exp_id
            hdrs = store[exp] if exp in store else store[exp_id]
            for ccd, entry in enumerate(hdrs):
                if not isinstance(entry, dict):
                    continue
                psf_path = os.path.join(psf_dir, f"{pattern}-{exp}-{ccd}.psf")
                if not os.path.exists(psf_path):
                    continue
                hd = fits.Header.fromstring(entry["header"])
                with fits.open(psf_path) as hdul:
                    is_reg = "PSFREG_L" in hdul[1].header
                ccds.append(
                    {
                        "exp": exp,
                        "ccd": ccd,
                        "wcs": entry["WCS"],
                        "shape": (int(hd["NAXIS2"]), int(hd["NAXIS1"])),
                        "psf_path": psf_path,
                        "is_regularized": is_reg,
                    }
                )
    finally:
        store.close()
    return ccds


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--image", required=True)
    p.add_argument("--headers", required=True)
    p.add_argument("--exp-numbers", required=True)
    p.add_argument("--exp-dir", required=True)
    p.add_argument("--pattern", default="star_split_ratio_80")
    p.add_argument("--size", type=int, default=15)
    p.add_argument("--grid", type=int, default=16)
    p.add_argument("--default-colour", type=float, default=1.1)
    p.add_argument("--conv", required=True)
    p.add_argument("--summary", required=True)
    a = p.parse_args(argv)

    with open(a.exp_numbers) as f:
        exp_ids = [ln.strip() for ln in f if ln.strip()]
    psf_dirs = get_exp_output_dirs(a.exp_dir, a.exp_numbers, "psfex_runner")
    ccds = _collect_ccds(a.headers, exp_ids, psf_dirs, a.pattern)

    hdr = fits.getheader(a.image, 0)
    if "NAXIS1" not in hdr or hdr.get("NAXIS", 0) == 0:
        hdr = fits.getheader(a.image, 1)
    tile_wcs = WCS(hdr)
    tile_shape = (int(hdr["NAXIS2"]), int(hdr["NAXIS1"]))

    mean_psf, summary = cf.tile_mean_psf(
        tile_wcs,
        tile_shape,
        ccds,
        n_grid=a.grid,
        size=max(25, a.size + 10),
        default_colour=a.default_colour,
    )
    ker, kinfo = cf.counter_kernel(mean_psf, size=a.size)
    summary.update(
        image=a.image,
        exposures=exp_ids,
        kernel=kinfo,
    )
    comment = f"counter_psf_filter for {os.path.basename(a.image)}"
    if not kinfo["fallback"]:
        m = summary["mean_psf"]
        comment += (
            f"\ntile-mean coadd PSF g1 {m['g1']:+.4f} g2 {m['g2']:+.4f} "
            f"sigma {m['sigma']:.3f} px over {summary['n_points']} grid points"
        )
    cf.write_sex_conv(a.conv, ker, comment)
    cf.write_summary(a.summary, summary)

    if kinfo["fallback"]:
        print(
            f"[counter_psf_filter] WARNING: 0 valid PSFEx models for {a.image}; "
            "falling back to round 3-px Gaussian",
            file=sys.stderr,
        )
    else:
        s = summary["spread"]
        reg = f" ({summary['n_ccd_regularized']} regularized)" if summary["n_ccd_regularized"] else ""
        print(
            f"[counter_psf_filter] kernel g1 {kinfo['g1']:+.4f} g2 {kinfo['g2']:+.4f} "
            f"(res |g| {kinfo['residual_g']:.1e}); PSF g1 {s['g1_mean']:+.4f}+-{s['g1_std']:.4f} "
            f"g2 {s['g2_mean']:+.4f}+-{s['g2_std']:.4f}; {summary['n_ccd_models']} CCDs{reg}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
