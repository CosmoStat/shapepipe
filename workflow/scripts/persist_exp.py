#!/usr/bin/env python3
"""Keep an exposure's PSF: one tar of its validation catalogues and PSF models,
and a manifest.

The validation catalogues are required, since the run's star catalogue is made of
them: without them this stops, unless the PSF stage itself says that it accepted
none of the CCDs. Such an exposure's manifest gives the reasons in ``no_usable_psf``.

One tar per exposure, and not its ~80 files, because shared disks limit file counts.
It is not compressed, so members can be read in place; their names carry the exposure
and the CCD. The manifest lists the members with their size and sha256, and what the
image's header says of the night (``exposure_header``).
"""

import argparse
import hashlib
import json
import math
import os
import sys
import tarfile
from pathlib import Path

# The shared PSF run name from config_exp_jax_psf.ini.
RUN_NAME = "run_sp_exp_SxSePsf"

# Scratch-store locations for exposure FITS headers (MEF primary HDU and split CCDs).
RAW_EXPOSURE_DIR = "output/run_sp_exp_Gie/get_images_runner/output"
SPLIT_DIR = "output/run_sp_exp_Sp/split_exp_runner/output"

# (output column name, FITS header keyword)
HEADER_FLOAT_KEYS = (
    ("RA_DEG", "RA_DEG"),
    ("DEC_DEG", "DEC_DEG"),
    ("MJD_OBS", "MJD-OBS"),
    ("EXPTIME", "EXPTIME"),
    ("AIRMASS", "AIRMASS"),
    ("SPOZPMED", "SPOZPMED"),
    ("TEMPERAT", "TEMPERAT"),
    ("RELHUMID", "RELHUMID"),
    ("WDSEEMED", "WDSEEMED"),
)

HEADER_STR_KEYS = (
    ("QRUNID", "QRUNID"),
    ("CRUNID", "CRUNID"),
    ("RUNID", "RUNID"),
)

VALIDATION_PATTERN = "validation_psf-*.fits"
PSF_PATTERN = "*.psf"
PRODUCTS = (
    ("psf_validation", VALIDATION_PATTERN),
    ("psf_model", PSF_PATTERN),
)


def collect(exp_dir: Path) -> dict:
    """``{path: product}`` of the files to keep, each under its product name."""
    files = {}
    root = exp_dir / "output" / RUN_NAME
    for product, pattern in PRODUCTS:
        for path in sorted(root.glob(f"*/output/**/{pattern}")):
            files.setdefault(path, product)
    return files


def no_usable_psf(exp_dir: Path):
    """Why no CCD of this exposure has a PSF, or None if some CCD does.

    Read from the PSF stage's verdict (completeness.py): a stage that ran to its
    end and found no validation catalogue rejected every CCD. A missing or
    failed verdict says nothing about the PSF and raises or returns None.
    """
    verdict = json.loads((exp_dir / "manifests" / "exp_psf.json").read_text())
    interp = verdict["runners"].get("psfex_interp_runner")
    if verdict["status"] == "failed" or interp is None or interp["found"]:
        return None
    return next((f["reasons"] for f in verdict["failures"]
                 if f["runner"] == "psfex_interp_runner"), [])


def _parse_float(value, *, non_negative: bool = False):
    """Return a finite Python float, or None when missing or sentinel."""
    if value is None or isinstance(value, bool):
        return None
    try:
        out = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(out):
        return None
    if non_negative and out < 0:
        return None
    return out


def _parse_str(value):
    """Return a stripped non-empty string, or None."""
    if value is None:
        return None
    text = str(value).strip()
    return text or None


def _read_header_metadata(exp_dir: Path | None, exp: str) -> dict:
    """Extract per-exposure operational telemetry from FITS headers before cleanup.

    Reads the staged MEF primary HDU (and CCD extensions for median ``PHOTZP``)
    when present, falling back to split CCD headers for any missing keys.
    Primary-only keywords (such as ``MJD-OBS`` or ``QRUNID``) come from the
    raw MEF. Returns all fields initialized to ``None`` when no headers exist.
    """
    meta = {col: None for col, _ in HEADER_FLOAT_KEYS}
    meta.update({col: None for col, _ in HEADER_STR_KEYS})
    meta["PHOTZP"] = None
    if exp_dir is None:
        return meta

    mef = exp_dir / RAW_EXPOSURE_DIR / f"image-{exp}.fitsfz"
    split_dir = exp_dir / SPLIT_DIR
    if not mef.is_file() and not split_dir.is_dir():
        return meta

    from astropy.io import fits
    import numpy as np

    primary_headers = []
    photzp_vals = []

    if mef.is_file():
        with fits.open(mef, memmap=False, do_not_scale_image_data=True) as hdul:
            if len(hdul) > 0:
                primary_headers.append(hdul[0].header)
            if len(hdul) > 1:
                primary_headers.append(hdul[1].header)
            for hdu in hdul[1:]:
                zp = _parse_float(hdu.header.get("PHOTZP"))
                if zp is not None:
                    photzp_vals.append(zp)

    need_split_photzp = not photzp_vals
    if split_dir.is_dir() and (not primary_headers or need_split_photzp):
        for img in sorted(split_dir.glob(f"image-{exp}-*.fits")):
            hdr = fits.getheader(img, 0)
            if not primary_headers:
                primary_headers.append(hdr)
            if need_split_photzp:
                zp = _parse_float(hdr.get("PHOTZP"))
                if zp is not None:
                    photzp_vals.append(zp)
            else:
                break

    for hdr in primary_headers:
        for col, key in HEADER_FLOAT_KEYS:
            if meta[col] is None and key in hdr:
                meta[col] = _parse_float(
                    hdr.get(key), non_negative=(col == "WDSEEMED")
                )
        for col, key in HEADER_STR_KEYS:
            if meta[col] is None and key in hdr:
                meta[col] = _parse_str(hdr.get(key))

    if photzp_vals:
        meta["PHOTZP"] = float(np.median(photzp_vals))
    elif primary_headers:
        meta["PHOTZP"] = _parse_float(primary_headers[0].get("PHOTZP"))

    return meta


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exp-dir", required=True, type=Path, help="the exposure's work")
    p.add_argument("--exp", required=True)
    p.add_argument("--dest", required=True, type=Path,
                   help="the directory of <exp>.tar")
    p.add_argument("--manifest", required=True, type=Path)
    args = p.parse_args()

    found = collect(args.exp_dir)
    rejected = None
    if "psf_validation" not in found.values():
        rejected = no_usable_psf(args.exp_dir)
        if rejected is None:
            sys.exit(f"persist_exp: {args.exp}: no {VALIDATION_PATTERN} under "
                     f"{args.exp_dir}/output/{RUN_NAME}, and the PSF stage does not "
                     "say that it rejected every CCD")

    args.dest.mkdir(parents=True, exist_ok=True)
    tar_path = args.dest / f"{args.exp}.tar"
    part = args.dest / f"{args.exp}.tar.part"  # a name that *.tar leaves out
    files = []
    with tarfile.open(part, "w") as tf:
        for path in sorted(found, key=lambda path: path.name):
            tf.add(path, arcname=path.name)
            data = path.read_bytes()
            files.append({"name": path.name, "product": found[path],
                          "bytes": len(data),
                          "sha256": hashlib.sha256(data).hexdigest()})
    os.replace(part, tar_path)
    body = {
        "stage": "exp_persist", "level": "exp", "unit": args.exp,
        "status": "complete", "tar": str(tar_path),
        "products": [product for product, _ in PRODUCTS],
        "files": files,
        "exposure_header": _read_header_metadata(args.exp_dir, args.exp),
    }
    if rejected is not None:
        body["no_usable_psf"] = rejected
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    args.manifest.write_text(
        json.dumps(body, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(f"[persist_exp] {args.exp}: {len(files)} files -> {tar_path}"
          + (f" (no usable PSF on any CCD: {rejected})" if rejected else ""))


if __name__ == "__main__":
    main()
