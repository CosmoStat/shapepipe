#!/usr/bin/env python3
"""Write compressed copies of survey images: compress_images.py DIR IMAGE...

Each goes to DIR under its own name, unless DIR has it. Floating-point pixels are
stored in steps of 1/16 of the noise of their row, which adds about 2% of the noise
to a coadd and makes it 3 to 5 times smaller; pixels that are exactly zero, which
mean no data, stay so. Masks, which come compressed, and tables are copied, each at
its place. An image alone in its file moves to the first extension, since FITS holds
no compressed image before it. A file the archive delivers compressed (.fz) is copied.
"""

import contextlib
import os
import shutil
import signal
import sys
import uuid
from pathlib import Path

from astropy.io import fits
from astropy.io.fits.hdu.compressed import DITHER_SEED_CHECKSUM, SUBTRACTIVE_DITHER_2

NOISE_STEPS = 16


def compressed(hdu):
    """The HDUs that take the place of one: itself, unless it holds real pixels."""
    if not (hdu.is_image and hdu.header["NAXIS"] == 2 and hdu.header["BITPIX"] < 0):
        return [hdu]
    # The dither depends on the pixels alone: the same image gives the same copy.
    image = fits.CompImageHDU(
        hdu.data, hdu.header, compression_type="RICE_1", quantize_level=NOISE_STEPS,
        quantize_method=SUBTRACTIVE_DITHER_2, dither_seed=DITHER_SEED_CHECKSUM)
    return [fits.PrimaryHDU(), image] if isinstance(hdu, fits.PrimaryHDU) else [image]


def compress(source, folder):
    dest = folder / source.name
    if dest.exists():
        return
    part = folder / f".part.{source.name}.{uuid.uuid4().hex}"
    try:
        if source.suffix == ".fz":
            shutil.copyfile(source, part)
        else:
            with fits.open(source, memmap=False) as hdus:
                fits.HDUList([h for hdu in hdus for h in compressed(hdu)]).writeto(part)
        # Another job may have put it there meanwhile, and a third be reading that.
        with contextlib.suppress(FileExistsError):
            os.link(part, dest)
    finally:
        part.unlink(missing_ok=True)


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(143))  # and delete the part
    for name in sys.argv[2:]:
        compress(Path(name), Path(sys.argv[1]))
