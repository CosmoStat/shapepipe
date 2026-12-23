#!/usr/bin/env python3
"""Collect the campaign's per-CCD PSF validation catalogues into one HDF5 file.

Run as the shell of the campaign-level ``star_cat_merge`` rule, never by hand.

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
position ``(X, Y)``, sky position ``(RA, DEC)``, ``SNR_PSF`` (when a PSFEx
catalogue is present, NaN otherwise), ``SNR_WIN``, ``MAG_AUTO``, the
second-stage fit values ``(Y_G1, Y_G2, Y_T)``, noise variances
``(N_G1, N_G2, N_T)``, leave-one-out model shifts
``(DG1_LOO, DG2_LOO, DT_LOO)``, and ``CCD_NB``. When ``.psf`` members carry a
``STAR_FIT`` table, ``psfex_stars/<exp>`` reads it directly without requiring a
PSFEx catalogue and attaches the exposure's kernel parameters as dataset
attributes (``sf_*``); otherwise it falls back to ``psfex_cat`` (leaving the
``STAR_FIT`` columns NaN).

Per-exposure datasets bound memory to one exposure and allow incremental
updates rather than restacking ~40 GB of members at DR6 scale to add ~2 MB.
See ``hdf5_reconcile.py`` for reconciliation semantics, shared with
``merge_final_cat.py``.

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

``build_index.campaign_exposures`` derives exposures from ``--tile-list`` and
``--index-db`` rather than passing ~20k paths in a shell argument (limited to
128 KiB by ``MAX_ARG_STRLEN``). See the Snakefile's ``star_cat_merge`` rule
for dependencies and the membership fingerprint.

@sc [label:coupling] star-merge-campaign-membership
Consider only exposures used by the tile-list/index intersection, then select
those with persistent manifests and matching validation members. Do not glob
the shared products root: unrelated exposures would evade the rule's fingerprint.

Manifests select archives; ``read_exposure`` selects matching member names from
each archive. Member digests are not verified here.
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
import hdf5_reconcile
import persist_exp

# Use persist_exp's mandatory validation product and its pattern; see
# persist_exp.py for the packing requirement.
MEMBER_PRODUCT = persist_exp.ALWAYS
MEMBER_PATTERN = persist_exp.resolve(MEMBER_PRODUCT)

# Group holding the per-exposure datasets.
GROUP = "exposures"

# Fitted stars: read from STAR_FIT in *.psf when present (no PSFEx catalogue
# required for standalone pixel-PSF runs), falling back to psfex_cat-*.cat.
FIT_PATTERN = persist_exp.resolve("psfex_cat")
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


def is_member(entry: dict) -> bool:
    """Is this manifest entry one of the members this merge reads?

    Accept the product label or matching filename. Filename matching supports
    manifests with no product field and keep lists expressed as raw globs.
    This check diagnoses labels; ``tars`` uses filenames for merge membership.
    """
    return (entry.get("product") == MEMBER_PRODUCT
            or fnmatch(entry["name"], MEMBER_PATTERN))


def manifests(products_dir: Path, tile_list: Path, index_db: Path) -> list:
    """``(exposure, manifest path)`` for the campaign's packed exposures.

    Not a glob over the products root: see the module docstring on why the set
    is the campaign's and not the filesystem's.
    """
    out = []
    for exp in build_index.campaign_exposures(tile_list, index_db):
        path = (products_dir / "exp" / exp[:2] / exp / "manifests"
                / "exp_persist.json")
        if path.exists():
            out.append((exp, path))
    return out


def tars(manifest_paths: list) -> tuple:
    """``[(exposure, tar path)]`` for the merge, and the exposures with nothing.

    Check each selected tar's existence before reading rows. The tar is the
    reconciliation source; see ``hdf5_reconcile.py`` for source stamps.
    """
    chosen, empty = [], []
    for exp, man_path in manifest_paths:
        man = json.loads(man_path.read_text())
        # Select by filename, as read_exposure does; a product label alone
        # does not guarantee a selectable member in the tar.
        if not any(fnmatch(f["name"], MEMBER_PATTERN) for f in man["files"]):
            if any(is_member(f) for f in man["files"]):
                # Report a product label inconsistent with the member name.
                print(f"[merge_star_cat] {exp}: manifest labels a "
                      f"{MEMBER_PRODUCT} member whose name does not match "
                      f"{MEMBER_PATTERN}; not merging it")
            empty.append(exp)
            continue
        tar_path = Path(man["tar"])
        if not tar_path.exists():
            sys.exit(f"merge_star_cat: {man_path} names a tar that is not "
                     f"there: {tar_path}")
        chosen.append((exp, tar_path))
    return chosen, empty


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
    """The stars fitted on every CCD of one exposure, plus kernel attributes.

    Prefers the ``STAR_FIT`` tables embedded in ``*.psf`` members (which carry
    sky positions, second-stage values/variances, LOO shifts, and kernel
    parameters and need no PSFEx catalogue). When ``psfex_cat`` is also present,
    ``SNR_PSF`` is matched from it. Falls back to ``psfex_cat`` alone for
    archives without ``STAR_FIT``.
    """
    with tarfile.open(tar_path) as tf:
        all_names = sorted(tf.getnames())
        psf_names = [n for n in all_names if fnmatch(n, PSF_PATTERN)]
        cat_names = [n for n in all_names if fnmatch(n, FIT_PATTERN)]

        sf_rows = []
        kernel_attrs: dict = {}
        for name in psf_names:
            with fits.open(tf.extractfile(name), memmap=False) as hdul:
                if "STAR_FIT" not in hdul:
                    continue
                hdu = hdul["STAR_FIT"]
                if not kernel_attrs:
                    kernel_attrs = _star_fit_attrs_from_header(hdu.header)
                ccd = (
                    int(hdu.header["SF_CCD"])
                    if "SF_CCD" in hdu.header
                    else ccd_number(name)
                )
                d = hdu.data
                stars = np.empty(len(d), FIT_DTYPE)
                stars["X"] = d["X"]
                stars["Y"] = d["Y"]
                stars["RA"] = d["RA"]
                stars["DEC"] = d["DEC"]
                stars["SNR_PSF"] = np.nan
                stars["SNR_WIN"] = d["SNR"]
                stars["MAG_AUTO"] = d["MAG"]
                for col in (
                    "Y_G1", "Y_G2", "Y_T",
                    "N_G1", "N_G2", "N_T",
                    "DG1_LOO", "DG2_LOO", "DT_LOO",
                ):
                    stars[col] = d[col]
                stars["CCD_NB"] = ccd
                sf_rows.append(stars)

        if sf_rows or kernel_attrs:
            out = (
                np.concatenate(sf_rows)
                if sf_rows
                else np.empty(0, FIT_DTYPE)
            )
            if cat_names and len(out):
                from scipy.spatial import cKDTree

                for name in cat_names:
                    ccd = ccd_number(name)
                    sel = np.flatnonzero(out["CCD_NB"] == ccd)
                    if not len(sel):
                        continue
                    with fits.open(tf.extractfile(name), memmap=False) as hdul:
                        cat = hdul["LDAC_OBJECTS"].data
                        cat = cat[cat["FLAGS_PSF"] == 0]
                        if not len(cat):
                            continue
                        cat_xy = np.column_stack(
                            [cat["X_IMAGE"], cat["Y_IMAGE"]]
                        ).astype(np.float64)
                        sf_xy = np.column_stack(
                            [out["X"][sel], out["Y"][sel]]
                        ).astype(np.float64)
                        dist, idx = cKDTree(cat_xy).query(sf_xy)
                        hit = dist < 1.0
                        out["SNR_PSF"][sel[hit]] = cat["SNR_PSF"][idx[hit]]
            return out, kernel_attrs

        # Fallback for archives without STAR_FIT: read psfex_cat directly.
        rows = [np.empty(0, FIT_DTYPE)]
        for name in cat_names:
            with fits.open(tf.extractfile(name), memmap=False) as hdul:
                cat = hdul["LDAC_OBJECTS"].data
                cat = cat[cat["FLAGS_PSF"] == 0]
                stars = np.empty(len(cat), FIT_DTYPE)
                stars["X"], stars["Y"] = cat["X_IMAGE"], cat["Y_IMAGE"]
                stars["RA"] = np.nan
                stars["DEC"] = np.nan
                stars["SNR_PSF"] = cat["SNR_PSF"]
                # NaN where psfex_runner did not add the stars' photometry.
                for col in ("SNR_WIN", "MAG_AUTO"):
                    stars[col] = cat[col] if col in cat.names else np.nan
                for col in (
                    "Y_G1", "Y_G2", "Y_T",
                    "N_G1", "N_G2", "N_T",
                    "DG1_LOO", "DG2_LOO", "DT_LOO",
                ):
                    stars[col] = np.nan
                stars["CCD_NB"] = ccd_number(name)
                rows.append(stars)
        return np.concatenate(rows), {}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--products-dir", required=True, type=Path,
                   help="the persistent root; exp_persist manifests and tars "
                        "are found beneath it")
    p.add_argument("--tile-list", required=True, type=Path,
                   help="the campaign's tile list (config tile_list)")
    p.add_argument("--index-db", required=True, type=Path,
                   help="the campaign's run index (config outputs.index_db)")
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--campaign", required=True,
                   help="named in the log; the group name is fixed")
    p.add_argument("--snapshot-json", type=Path, default=None,
                   help="sp run's code snapshot (bin/sp's "
                        "$STATE_DIR/code/snapshot.json); absent outside sp run")
    args = p.parse_args()

    manifest_paths = manifests(args.products_dir, args.tile_list, args.index_db)
    chosen, empty = tars(manifest_paths)
    if not chosen:
        # Not a no-op: an empty star catalogue would pass every downstream
        # existence check and produce meaningless rho statistics.
        sys.exit(f"merge_star_cat: no {MEMBER_PRODUCT} member in any of "
                 f"{len(manifest_paths)} exp_persist manifest(s) for this "
                 f"campaign. persist_exp packs {MEMBER_PRODUCT} for every "
                 f"exposure, so this means the manifests are not what we think "
                 f"they are.")
    if empty:
        print(f"[merge_star_cat] {len(empty)} exposure(s) persisted no "
              f"{MEMBER_PRODUCT}: {', '.join(sorted(empty)[:5])}"
              f"{' ...' if len(empty) > 5 else ''}")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fitted = {
        exp
        for exp, man in manifest_paths
        if any(
            fnmatch(f["name"], FIT_PATTERN) or fnmatch(f["name"], PSF_PATTERN)
            for f in json.loads(man.read_text())["files"]
        )
    }
    with_fit = [(exp, tar) for exp, tar in chosen if exp in fitted]
    # One digest covers both groups, so both plans precede either write.
    digest = hdf5_reconcile.schema_digest(
        ALL_COLUMNS + (FIT_GROUP,) + FIT_DTYPE.names)
    todo = hdf5_reconcile.plan(args.output, GROUP, chosen, digest)
    todo_fit = hdf5_reconcile.plan(args.output, FIT_GROUP, with_fit, digest)
    if todo.empty() and todo_fit.empty():
        print(f"[merge_star_cat] unchanged: {args.output} "
              f"({len(chosen)} exposure(s))")
        return
    provenance = hdf5_reconcile.code_provenance(args.snapshot_json)
    for group, plan, units, read, count in (
            (GROUP, todo, chosen, read_exposure, "n_exposures"),
            (FIT_GROUP, todo_fit, with_fit, read_fit_stars,
             "n_psfex_exposures")):
        if not plan.empty():
            hdf5_reconcile.apply(args.output, group, plan, units, read,
                                 digest, count, provenance)
        print(f"[merge_star_cat] {group}: {plan.describe()} -> {args.output} "
              f"({len(units)} exposure(s), campaign {args.campaign})")


if __name__ == "__main__":
    main()
