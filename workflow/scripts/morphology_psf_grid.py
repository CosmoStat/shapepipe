#!/usr/bin/env python3
"""Write the coadd PSF lattice tile_morphology fits with.

Run by tile_morphology's prologue under ``morphology_psf: exposure_models``.
It evaluates the exposures' PSFEx models (regularized in place when
psfex_reg_runner ran) on a lattice of tile positions, transports them to the
tile's pixel grid and averages over exposures, as detect_kernel does for the
detection filter, and saves the lattice as ``.npz``. The stamps are larger than
the detection kernel's because a de Vaucouleurs fit reads the PSF wings.
"""

import argparse

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from shapepipe.modules.psfex_interp_package import detect_kernel as dk
from shapepipe.pipeline.exp_utils import get_exp_output_dirs


def main():
    """Write the lattice named on the command line."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--image", required=True)
    p.add_argument("--headers", required=True)
    p.add_argument("--exp-numbers", required=True)
    p.add_argument("--exp-dir", required=True)
    p.add_argument("--pattern", default="star_split_ratio_80")
    p.add_argument("--n-grid", type=int, default=16)
    p.add_argument("--size", type=int, default=41)
    p.add_argument("--output", required=True)
    a = p.parse_args()

    with open(a.exp_numbers) as f:
        exp_ids = [line.strip() for line in f if line.strip()]
    psf_dirs = get_exp_output_dirs(a.exp_dir, a.exp_numbers, "psfex_runner")
    ccds = dk.collect_ccds(a.headers, exp_ids, psf_dirs, a.pattern)
    header = fits.getheader(a.image, 0)
    if header.get("NAXIS", 0) == 0:
        header = fits.getheader(a.image, 1)
    grid = dk.coadd_psf_grid(
        WCS(header), (header["NAXIS2"], header["NAXIS1"]), ccds,
        n_grid=a.n_grid, size=a.size,
    )
    np.savez(a.output, **grid)
    print(f"morphology_psf_grid: {(grid['n_exp'] > 0).sum()} of "
          f"{len(grid['n_exp'])} points, {grid['n_ccd_models']} CCD models, "
          f"{grid['n_ccd_regularized']} regularized")


if __name__ == "__main__":
    main()
