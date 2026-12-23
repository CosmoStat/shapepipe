"""Copy a boolean HealSparse mask without its small patches.

A patch is a set of masked map pixels that touch by a side or a corner. Patches of
at most --max-pixels pixels are unmasked; everything else is copied unchanged.
Each coverage pixel is labeled as one image, so a small patch that reaches the
border of its coverage pixel stays.

    python drop_small_mask_patches.py IN.hsp OUT.hsp --max-pixels 16
"""
import argparse

import healsparse
import numpy as np
from scipy.ndimage import label


def nested_grid(n):
    """Nested index of each pixel (y, x) in a face of n x n pixels."""
    x = np.arange(n)
    spread = sum(((x >> b) & 1) << (2 * b) for b in range(int(np.log2(n))))
    return spread[None, :] + 2 * spread[:, None]


def small_patches(image, max_pixels):
    """Pixels of `image` in patches of at most `max_pixels` clear of the border."""
    labels, n = label(image, np.ones((3, 3)))
    drop = np.bincount(labels.ravel(), minlength=n + 1) <= max_pixels
    drop[0] = False
    for edge in (labels[0], labels[-1], labels[:, 0], labels[:, -1]):
        drop[edge] = False
    return drop[labels]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("map_in")
    p.add_argument("map_out")
    p.add_argument("--max-pixels", type=int, default=16)
    a = p.parse_args()

    mask = healsparse.HealSparseMap.read(a.map_in)
    n = mask.nside_sparse // mask.nside_coverage
    grid = nested_grid(n)
    before = after = 0
    for cov in np.flatnonzero(mask.coverage_mask):
        pixels = cov * n * n + grid
        image = mask.get_values_pix(pixels.ravel()).reshape(n, n)
        drop = small_patches(image, a.max_pixels)
        mask.update_values_pix(pixels[drop], False)
        before += image.sum()
        after += image.sum() - drop.sum()
    mask.write(a.map_out)
    print(f"masked pixels: {before} before, {after} after")


if __name__ == "__main__":
    main()
