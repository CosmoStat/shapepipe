#!/usr/bin/env python3
"""The run's star catalogue: the PSF at the validation stars of every CCD.

``<products_dir>/full_starcat_<run>.hdf5``:
one dataset per exposure at ``exposures/<exp>``, holding that exposure's every
CCD's ``validation_psf-<exp>-<ccd>.fits`` rows stacked, with a ``CCD_NB`` column
recording which CCD each row came from. It is the input to the rho/tau
statistics. sp_validation reads it once CosmoStat/sp_validation#340 lands;
until then it opens the flat ``full_starcat-0000000.fits``.

Each row of ``exposures/<exp>`` is a validation star with the HSM moments of
the star (``HSM_*_STAR``), of the PSF model without that star (``HSM_*_PSF``:
without the held-out reserve when a reserve is used, or with the saved
leave-one-out shift added before rendering when every star is fitted — do not
correlate one-star-out residuals as if stars were independent, which gives
``rho_1`` the wrong sign), of the PSF model galaxies receive at the same
reference magnitude (``HSM_*_PSF_GAL``) and of that model in the zero-flux
limit galaxies receive it in (``HSM_*_PSF_GAL_ZEROFLUX``).

``psfex_stars/<exp>`` holds every star used in the exposure's PSF fit: pixel
position ``(X, Y)``, sky position ``(RA, DEC)``, ``SNR_WIN``, ``MAG_AUTO``, the
second-stage fit values ``(Y_G1, Y_G2, Y_T)``, noise variances
``(N_G1, N_G2, N_T)``, leave-one-out model shifts
``(DG1_LOO, DG2_LOO, DT_LOO)``, ``CCD_NB``, and ``SNR_PSF``, which only PSFEx
measures: NaN. The attributes ``sf_*`` hold the kernel of the fit.

Required columns retain their stored dtypes; optional columns use ``OPTIONAL``'s
fixed dtypes. ``CCD_NB`` is an int32 parsed from the member name
(``validation_psf-<exp>-<ccd>.fits``).

Members are read directly from the persistent tar, without unpacking ~20k
archives x ~40 members into ~800k files. See ``persist_exp.py`` for archive
layout and retention policy. The counting pass reads FITS headers only.

@sc [label:schema] star-merge-optional-column-fill
Check optional columns per member. MAG/SNR: a campaign can mix ordinary
and pix2wcs-converted catalogues. Zero-fill only members lacking the column,
so converted files remain readable without discarding ordinary files' values.
A member without a galaxy-PSF column holds stars whose galaxy PSF was not
recorded: its moments are NaN and its flag 1, as for a model psfex_interp
cannot evaluate.

@sc [label:coupling] star-merge-campaign-membership
The exposures are those of the run's index whose archive holds validation members.
"""

import argparse
import json
import sys
import tarfile
from fnmatch import fnmatch
from pathlib import Path

import numpy as np
from astropy.io import fits

# Same directory; the rule invokes this file by path, so it is sys.path[0].
import build_index
import merged_hdf5
import persist_exp

MEMBER_PATTERN = persist_exp.resolve(persist_exp.ALWAYS)

# Group holding the per-exposure datasets.
GROUP = "exposures"

# The stars each CCD's PSF was fitted to, in the STAR_FIT table of its model.
PSF_PATTERN = persist_exp.resolve("psf_model")
FIT_GROUP = "psfex_stars"
FIT_DTYPE = np.dtype([
    ("X", np.float64), ("Y", np.float64),
    ("RA", np.float64), ("DEC", np.float64),
    ("SNR_PSF", np.float32), ("SNR_WIN", np.float32),
    ("MAG_AUTO", np.float32),
    ("Y_G1", np.float64), ("Y_G2", np.float64), ("Y_T", np.float64),
    ("N_G1", np.float64), ("N_G2", np.float64), ("N_T", np.float64),
    ("DG1_LOO", np.float64), ("DG2_LOO", np.float64), ("DT_LOO", np.float64),
    ("CCD_NB", np.int32),
])

# psfex_interp writes a SExtractor-style file: empty primary, header-carrying
# image extension, then the validation_psf table.
HDU = 2

# Required columns in consumer order; optional columns follow below.
COLUMNS = ("X", "Y", "RA", "DEC",
           "HSM_G1_PSF", "HSM_G2_PSF", "HSM_T_PSF",
           "HSM_M4_1_PSF", "HSM_M4_2_PSF", "HSM_RHO4_PSF",
           "HSM_G1_STAR", "HSM_G2_STAR", "HSM_T_STAR",
           "HSM_M4_1_STAR", "HSM_M4_2_STAR", "HSM_RHO4_STAR",
           "HSM_FLAG_PSF", "HSM_FLAG_STAR")
# The moments of the PSF model galaxies receive, and what a star gets from a
# member that does not record them.
GALAXY_PSF_MISSING = {
    f"HSM_{moment}_{model}": 1 if moment == "FLAG" else np.nan
    for model in ("PSF_GAL", "PSF_GAL_ZEROFLUX")
    for moment in ("G1", "G2", "T", "M4_1", "M4_2", "RHO4", "FLAG")}
# @sc [label:schema] star-merge-optional-dtypes
# Pin optional dtypes even when every member lacks these columns; otherwise
# exposure datasets can have incompatible structured dtypes at concatenation.
OPTIONAL = {**{c: np.int64 if "FLAG" in c else np.float64
               for c in GALAXY_PSF_MISSING},
            "MAG": np.float32, "SNR": np.float32, "GAIA_BINARY": np.int16}
CCD_COLUMN = "CCD_NB"
ALL_COLUMNS = COLUMNS + tuple(OPTIONAL) + (CCD_COLUMN, "EXP_ID", "SOURCE_ORDINAL")


def ccd_number(member_name: str) -> int:
    """The CCD this member's rows belong to: ``validation_psf-<exp>-<ccd>.fits``.

    Always digits, which is why the column is an int; a member name that does
    not carry one is a tar we do not understand, and saying so beats writing a
    sentinel into the catalogue.
    """
    ccd = member_name.rsplit(".", 1)[0].rsplit("-", 1)[-1]
    if not ccd.isdigit():
        sys.exit(f"merge_star_cat: cannot read a CCD number out of member "
                 f"name {member_name!r}")
    return int(ccd)


def archives(products_dir: Path, index_db: Path, pattern: str) -> list:
    """``(exposure, tar)`` of the run's exposures with a member named ``pattern``."""
    out = []
    for exp in build_index.campaign_exposures(index_db):
        manifest = json.loads((products_dir / "exp" / exp[:2] / exp / "manifests"
                               / "exp_persist.json").read_text())
        if any(fnmatch(f["name"], pattern) for f in manifest["files"]):
            out.append((exp, Path(manifest["tar"])))
    return out


def read_exposure(exp: str, tar_path: Path) -> np.ndarray:
    """One exposure's every CCD, stacked, as a structured array.

    Count rows from FITS headers, allocate once, then fill member slices in
    sorted name order. Only one exposure is held in memory. Changing the
    retained archive's contents changes its source stamp, which can refresh this
    exposure even when its validation members are unchanged.

    Reconstruct row keys from archive names and row order for older members;
    reject duplicate CCD members rather than silently producing duplicate keys.

    @sc [label:schema] star-merge-unscaled-required-columns
    Required validation_psf columns must be unscaled: the allocation takes its
    dtypes from ``ColDefs.dtype``, which ignores TSCAL/TZERO, so a scaled column
    would be narrowed. Scaled columns would need dtypes from ``.data``.
    """
    try:
        tf = tarfile.open(tar_path)
    except tarfile.TarError as exc:
        sys.exit(f"merge_star_cat: cannot read {tar_path}: {exc}. That tar is "
                 f"this exposure's only copy of its PSF products — do not "
                 f"delete it; re-pack the exposure if its scratch store is "
                 f"still there, and treat the exposure as lost if it is not.")
    with tf:
        names = sorted(n for n in tf.getnames()
                       if fnmatch(n, MEMBER_PATTERN))
        if not names:
            sys.exit(f"merge_star_cat: {tar_path} holds no {MEMBER_PATTERN}")

        ccds = [ccd_number(name) for name in names]
        for name in names:
            member_exp = Path(name).name.removesuffix(".fits").removeprefix(
                "validation_psf-").rsplit("-", 1)[0]
            if member_exp != exp:
                raise ValueError(f"merge_star_cat: {name}: expected exposure {exp!r}")
        if len(ccds) != len(set(ccds)):
            raise ValueError(f"merge_star_cat: {tar_path}: duplicate CCD members")
        try:
            exp_bytes = exp.encode("ascii")
        except UnicodeEncodeError as exc:
            raise ValueError(f"invalid exposure ID {exp!r}") from exc
        if not exp_bytes or len(exp_bytes) > 64:
            raise ValueError(f"invalid exposure ID {exp!r}")

        # --- pass 1: row counts and dtypes, from headers alone --------------
        counts, dtypes, n_total = [], None, 0
        for name in names:
            with fits.open(tf.extractfile(name), memmap=False,
                           ignore_missing_simple=True) as hdul:
                hdu = hdul[HDU]
                counts.append(hdu.header["NAXIS2"])
                # Unscaled columns only; see star-merge-unscaled-required-columns.
                if dtypes is None:
                    dtypes = hdu.columns.dtype
            n_total += counts[-1]

        fields = [(c, dtypes[c]) for c in COLUMNS]
        # See OPTIONAL for the cross-exposure dtype contract.
        fields += list(OPTIONAL.items())
        fields += [(CCD_COLUMN, np.int32), ("EXP_ID", "S64"),
                   ("SOURCE_ORDINAL", np.int64)]
        data = np.empty(n_total, dtype=np.dtype(fields))

        # --- pass 2: fill ---------------------------------------------------
        at = 0
        for name, n_rows in zip(names, counts):
            with fits.open(tf.extractfile(name), memmap=False,
                           ignore_missing_simple=True) as hdul:
                rows = hdul[HDU].data
                have = set(rows.dtype.names or ())
                sl = slice(at, at + n_rows)
                for col in COLUMNS:
                    data[col][sl] = rows[col]
                for col in OPTIONAL:
                    # See the module's per-member optional-column contract.
                    data[col][sl] = (rows[col] if col in have
                                     else GALAXY_PSF_MISSING.get(col, 0))
                data[CCD_COLUMN][sl] = ccd_number(name)
                data["EXP_ID"][sl] = exp_bytes
                data["SOURCE_ORDINAL"][sl] = np.arange(n_rows, dtype=np.int64)
            at += n_rows

    if at != n_total:
        raise ValueError(f"merge_star_cat: {tar_path}: pass 1 counted "
                         f"{n_total} rows, pass 2 filled {at}")
    return data


def _star_fit_attrs_from_header(hdr) -> dict:
    """Extract ``sf_*`` HDF5 attributes from a ``STAR_FIT`` FITS header."""
    shared = bool(hdr.get("SF_OPT", False))
    attrs = {
        "sf_kernel": str(hdr["SF_KERN"]).strip(),
        "sf_p_shape": np.array(
            [float(hdr[f"SF_PS{i}"]) for i in range(7)], dtype=np.float64
        ),
        "sf_p_size": np.array(
            [float(hdr[f"SF_PT{i}"]) for i in range(7)], dtype=np.float64
        ),
        "sf_shared_optics": shared,
        "sf_has_reserve": bool(hdr.get("SF_RSV", True)),
        "sf_n_stars": int(hdr.get("SF_NSTAR", 0)),
        "sf_eps": float(hdr.get("SF_EPS", 1.0)),
    }
    if "SF_TREF" in hdr:
        attrs["sf_t_ref"] = float(hdr["SF_TREF"])
    if shared:
        attrs["sf_k_dyn"] = int(hdr.get("SF_KDYN", 16))
        attrs["sf_poly_deg"] = int(hdr.get("SF_PDEG", 4))
        attrs["sf_optics_file"] = str(
            hdr.get("SF_OFILE", "megacam_optics_prior.npz")
        ).strip()
    return attrs


def read_fit_stars(exp: str, tar_path: Path) -> tuple[np.ndarray, dict]:
    """The stars fitted on every CCD of one exposure, and the kernel of the fit."""
    rows, kernel = [np.empty(0, FIT_DTYPE)], {}
    with tarfile.open(tar_path) as tf:
        for name in sorted(n for n in tf.getnames() if fnmatch(n, PSF_PATTERN)):
            with fits.open(tf.extractfile(name), memmap=False) as hdul:
                if "STAR_FIT" not in hdul:
                    continue
                hdu = hdul["STAR_FIT"]
                kernel = kernel or _star_fit_attrs_from_header(hdu.header)
                stars = np.empty(len(hdu.data), FIT_DTYPE)
                for col in FIT_DTYPE.names:
                    if col not in ("SNR_PSF", "CCD_NB"):
                        stars[col] = hdu.data[
                            {"SNR_WIN": "SNR", "MAG_AUTO": "MAG"}.get(col, col)]
                stars["SNR_PSF"] = np.nan
                stars["CCD_NB"] = hdu.header["SF_CCD"]
                rows.append(stars)
    return np.concatenate(rows), kernel


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--products-dir", required=True, type=Path,
                   help="where the exposures' archives are")
    p.add_argument("--index-db", required=True, type=Path,
                   help="the run's index (build_index.py)")
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--snapshot-json", required=True, type=Path,
                   help="the commit of the code (allocation.py)")
    args = p.parse_args()

    stars = archives(args.products_dir, args.index_db, MEMBER_PATTERN)
    # An exposure whose CCDs were all rejected keeps its models and has no star.
    fitted = [(exp, tar) for exp, tar
              in archives(args.products_dir, args.index_db, PSF_PATTERN)
              if exp in dict(stars)]
    merged_hdf5.write(args.output, [
        (GROUP, "n_exposures", stars, lambda e, tar: (read_exposure(e, tar), {})),
        (FIT_GROUP, "n_psfex_exposures", fitted, read_fit_stars),
    ], args.snapshot_json)
    print(f"[merge_star_cat] {len(stars)} exposures -> {args.output}")


if __name__ == "__main__":
    main()
