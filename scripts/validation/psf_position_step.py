#!/usr/bin/env python3
"""How much the galaxies' PSF changes when its position is off by some pixels.

The PSF is fitted at SExtractor's positions, which count pixels from 1. This
evaluates one exposure's models at a grid of positions on every CCD and again
``--step`` pixels away on both axes (-1: positions counted from 0), and prints
the change in the PSF's ellipticity and size. It needs the models alone, which
a run keeps in its products (``persist_exp: psf_model``)::

    python scripts/validation/psf_position_step.py <dir of .psf files> <exposure>

Shapes are GalSim's adaptive moments on the pixel grid; a PSF with a colour term
is taken at its reference colour. Ten seconds on one core.
"""

import argparse
import re
from pathlib import Path

import numpy as np
from galsim import Image, hsm

from shapepipe.modules.psfex_interp_package.psfex_interp import (
    evaluate_galaxy_psf,
)

# Active pixels of a MegaCam CCD, in SExtractor's coordinates.
X_RANGE, Y_RANGE = (33, 2080), (1, 4612)


def shapes(stamps):
    """``(g1, g2, T)`` of each stamp, ``T`` in square pixels."""
    params = hsm.HSMParams(convergence_threshold=1e-10, max_mom2_iter=2000)
    moments = [hsm.FindAdaptiveMom(Image(s), hsmparams=params) for s in stamps]
    return np.array([(m.observed_shape.g1, m.observed_shape.g2,
                      2 * m.moments_sigma**2) for m in moments])


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("psf_dir", type=Path)
    parser.add_argument("exposure", help="e.g. 2086769")
    parser.add_argument("--step", type=float, default=-1.0,
                        help="pixels, on both axes (default -1)")
    parser.add_argument("--grid", type=int, nargs=2, default=(9, 19),
                        help="positions along x and y (default 9 19)")
    args = parser.parse_args()

    x, y = np.meshgrid(np.linspace(*X_RANGE, args.grid[0]),
                       np.linspace(*Y_RANGE, args.grid[1]))
    pos = np.column_stack([x.ravel(), y.ravel()])
    models = {int(re.search(r"-(\d+)\.psf$", p.name)[1]): p
              for p in args.psf_dir.glob(f"*-{args.exposure}-*.psf")}
    if not models:
        raise SystemExit(f"no *-{args.exposure}-<ccd>.psf in {args.psf_dir}")

    print("CCD  |dg| typical  largest   |dT/T| typical  largest   (typical: median)")
    dg, dsize = [], []
    for ccd, path in sorted(models.items()):
        stamps = [evaluate_galaxy_psf(str(path), args.exposure, ccd, p,
                                      star_thresh=0, chi2_thresh=np.inf)
                  for p in (pos, pos + args.step)]
        at, off = map(shapes, stamps)
        dg.append(np.hypot(*(off - at)[:, :2].T))
        dsize.append(off[:, 2] / at[:, 2] - 1)
        size = np.abs(dsize[-1])
        print(f"{ccd:3d}  {np.median(dg[-1]):11.1e}  {dg[-1].max():8.1e}"
              f"  {np.median(size):13.1e}  {size.max():8.1e}")
    dg, dsize = np.array(dg), np.array(dsize)
    print(f"\n{len(models)} CCDs of exposure {args.exposure}, {len(pos)} positions "
          f"each, step {args.step:+g} pixels on both axes")
    for name, d in (("|dg|", dg), ("|dT/T|", np.abs(dsize))):
        print(f"{name:7s} median {np.median(d):.1e}  rms {np.sqrt((d**2).mean()):.1e}"
              f"  95% {np.percentile(d, 95):.1e}  largest {d.max():.1e}")
    print(f"mean dT/T {dsize.mean():+.1e}")


if __name__ == "__main__":
    main()
