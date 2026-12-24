#!/usr/bin/env python3
"""Keep an exposure's PSF: one tar of the files named in `persist_exp`, and a manifest.

A product name stands for a pattern of file names (PRODUCTS below), looked for in the
output of the PSF stage. The validation catalogues are always packed, since the run's
star catalogue is made of them: without them this stops, unless the PSF stage itself
says that it accepted none of the CCDs. Such an exposure's manifest gives the reasons in
``no_usable_psf``.

One tar per exposure, and not its 200 files, because the shared disks limit the number
of files. It is not compressed, so members can be read in place; their names carry the
exposure and the CCD. The manifest lists the members with their size and sha256, and what
the image's header says of the night (``exposure_header``).
"""

import argparse
import hashlib
import json
import math
import sys
import tarfile
from pathlib import Path

# The shared PSF run name from config_exp_psfex.ini and config_exp_mccd.ini.
# This script persists only PSF-stage products; test_workflow_run_names.py
# checks agreement with the configs.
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

# --- what can be kept ----------------------------------------------------
# name: (pattern, bytes per exposure of 40 CCDs, why)
ALWAYS = "psf_validation"

PRODUCTS = {
    "star_selection": (
        "star_selection-*.fits", 24_500_000,
        "setools' PRE-SPLIT selection. The only file that answers which stars "
        "the selection cuts rejected and why; the split samples have already "
        "lost the rejects."),
    "star_train": (
        "rand_split/star_split_ratio_[89]0-*.fits", 19_900_000,
        "setools' training sample (80% or 90%). PSFEx fits it less the stars the "
        "star_colour verdict rejects (star_colour_runner rewrites it under the "
        "same name, so the pattern names setools' copy). Rows duplicate "
        "star_selection."),
    "star_test": (
        "rand_split/star_split_ratio_[12]0-*.fits", 7_100_000,
        "the validation reserve sample (20% or 10%) — the positions psf_validation's rows "
        "correspond to. Rows duplicate star_selection."),
    "star_stats": (
        "star_stat-*.txt", None,
        "setools' per-CCD STAT block: star counts, FWHM mode and cuts. The "
        "selection's summary without its catalogue."),
    "psf_model": (
        "*.psf", 2_800_000,
        "the PSFEx model itself. Keeping it means the PSF can be "
        "re-interpolated at ANY position later without rebuilding the exposure "
        "chain — the single most capability-adding entry here."),
    "psf_validation": (
        "validation_psf-*.fits", 2_000_000,
        "the psfex_interp validation catalogue, one per CCD: the input to the "
        "rho/tau statistics, and to the star_cat_merge rule that stacks them "
        "into the campaign's full_starcat."),
}


def resolve(entry: str) -> str:
    """The pattern an entry of `persist_exp` stands for: a product's, or the entry
    itself where it is a pattern."""
    if set(entry) & set("*?[]."):
        return entry
    if entry not in PRODUCTS:
        raise KeyError(f"unknown persist_exp product {entry!r}; the products are "
                       f"{', '.join(PRODUCTS)} (or write a pattern such as '*.psf')")
    return PRODUCTS[entry][0]


def collect(exp_dir: Path, entries: list) -> dict:
    """``{path: entry}`` of the files to keep, each under the first entry it matches."""
    files = {}
    for entry in entries:
        for path in sorted((exp_dir / "output" / RUN_NAME).glob(
                f"*/output/**/{resolve(entry)}")):
            files.setdefault(path, entry)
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
    p.add_argument("--pattern", action="append", default=[],
                   help=f"what to keep besides {ALWAYS}, once for each")
    args = p.parse_args()

    entries = list(dict.fromkeys([ALWAYS, *args.pattern]))
    found = collect(args.exp_dir, entries)
    rejected = None
    if ALWAYS not in found.values():
        rejected = no_usable_psf(args.exp_dir)
        if rejected is None:
            sys.exit(f"persist_exp: {args.exp}: no {resolve(ALWAYS)} under "
                     f"{args.exp_dir}/output/{RUN_NAME}, and the PSF stage does not "
                     "say that it rejected every CCD")

    args.dest.mkdir(parents=True, exist_ok=True)
    tar_path = args.dest / f"{args.exp}.tar"
    files = []
    with tarfile.open(tar_path, "w") as tf:
        for path in sorted(found, key=lambda path: path.name):
            tf.add(path, arcname=path.name)
            data = path.read_bytes()
            files.append({"name": path.name, "product": found[path],
                          "bytes": len(data),
                          "sha256": hashlib.sha256(data).hexdigest()})
    body = {
        "stage": "exp_persist", "level": "exp", "unit": args.exp,
        "status": "complete", "tar": str(tar_path), "products": entries,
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
