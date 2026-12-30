#!/usr/bin/env python3
"""The count-based completeness table — the single failure policy.

Each runner must meet its nominal ``expect`` count unless marked ``warn``;
counts above nominal also pass. The per-CCD PSF chain after mask_query
(setools' star split, the PSF fit, PSF interpolation) warns: a CCD
with too few PSF stars for setools' split gets no PSF model, and the
tile's PSF interpolation drops that epoch per object, so the exposure's other
CCDs still count. ``split_exp`` is structurally all-or-nothing because it
raises on an HDU-count mismatch.

A runner below ``expect`` fails its unit unless it has ``warn=True``.
A warning-only shortfall gives the unit status ``warn``; any mandatory
shortfall makes it ``failed``. Scraped error signatures explain shortfalls,
but do not determine whether they pass.

This file is also the ``check`` CLI, called after ShapePipe in each checked
rule's shell line. The rules capture ShapePipe's return code rather than ``&&``-ing
onto it, so the check runs — and the verdict is recorded — even when
``shapepipe_run`` failed::

    rc=0
    shapepipe_run -c $SP_CONFIG/config_exp_Sp.ini -b {threads} || rc=$?
    completeness.py check exp_split {output} --log {log} --job-rc "$rc" || rc=1
    exit $rc

It counts the unit's products under ``$SP_RUN`` and exits nonzero iff a mandatory
runner is below ``expect`` or ``--job-rc`` is nonzero. The verdict combines
the counts and shapepipe_run's own exit status, because a runner can raise after
the counted ones have written their files.

The verdict is written to two files with different jobs:

  * The log (``--log``, the rule's Snakemake ``log:``) records every verdict:
    counts, per-runner detail, scraped reasons and nonzero ``job_rc``.
    It survives failed-job output cleanup for ``run_report.py`` to read.
  * The manifest (the rule's declared ``output:``) receives that verdict only
    on success, including warning-only success. Snakemake removes declared
    outputs of failed jobs; this script does not unlink them.

Per-runner fields:
    expect   nominal file count for a fully complete unit; below it fails
    warn     if True a shortfall warns instead of failing the unit (e.g.
             exposure-side ``psfex_interp_runner``; its tile-side count is
             mandatory)
    subpath  count entries in ``<runner>/output/<subpath>/`` instead of
             ``<runner>/output/`` (e.g. setools split catalogues)

Counts include directory entries as well as files and live symlinks.
Dangling symlinks are excluded.
"""

import argparse
import json
import os
import re
import sys
from pathlib import Path

from epoch_cuts import gather_manifests, read_chunk_logs

# stage -> {runner_subdir: {expect, [warn], [subpath]}}
# exp_psf and tile_vignets are selected by $SP_PSF at check time.
# @sc [decision:per_unit_completeness]
COMPLETENESS = {
    # --- tile prepare (phase A) ---
    # Each get_images stage produces one file per INPUT_FILE_PATTERN entry:
    # image+weight for tiles, image+weight+flag for exposures.
    "tile_get_images":     {"get_images_runner":      dict(expect=2)},
    "tile_uncompress":     {"uncompress_fits_runner": dict(expect=1)},
    "tile_find_exposures": {"find_exposures_runner":  dict(expect=1)},

    # --- exposure chain ---
    "exp_get_images": {"get_images_runner": dict(expect=3)},
    "exp_split":      {"split_exp_runner":  dict(expect=121)},
    "exp_weightmask": {"weightmask_runner": dict(expect=80)},
    # detection writes sexcat (with MASK_EXT when MASK_PATHS is set) plus each
    # configured sky map per CCD (120 with BACKGROUND + BACKGROUND_RMS, or 80
    # when SP_EXP_MAPS selects BACKGROUND only).
    "exp_psf": {
        "fitted": {
            "detection_runner":  dict(expect=120),
            # A CCD whose star split leaves either sample empty writes neither
            # file and has no model downstream; the exposure keeps its other CCDs.
            "setools_runner":      dict(expect=80, warn=True, subpath="rand_split"),
            # psfex_reg_runner writes one model per CCD where PSFEx would.
            "psfex_runner":           dict(expect=40, warn=True),
            "psfex_reg_runner":     dict(expect=1),
            "psfex_interp_runner":  dict(expect=40, warn=True),
        },
        # Image simulations with the true PSF (psf_model: fake): no PSF fit on
        # the exposures, only the detection, whose background/background_rms
        # maps ngmix reads (config_exp_fake.ini in
        # config/cfis_image_sims). Same 40 CCDs x (sexcat, background, rms).
        "fake": {
            "detection_runner":  dict(expect=120),
        },
    },

    # --- tile post ---
    "tile_merge_headers": {"merge_headers_runner": dict(expect=1)},
    # sexcat, plus tractor_phot when SP_BANDS is set, plus frostz_sed
    # when SP_PHOTOZ_WEIGHTS is set.
    "tile_photometry":    {"tile_photometry_runner": dict(expect=1)},
    "tile_vignets": {
        "fitted": {
            "psfex_interp_runner": dict(expect=1),
        },
        # Image simulations: fake_interp_runner writes the same galaxy_psf
        # sqlite psfex_interp_runner writes, from the simulation's PSF dictionary.
        "fake": {
            "fake_interp_runner": dict(expect=1),
        },
    },
    # One check runs inside run_sp_tile_ngmix_Ng${SP_NGMIX_CHUNK}u per chunk,
    # so expect=1 is the correct per-chunk count.
    "tile_ngmix":     {"ngmix_runner":          dict(expect=1)},
    "tile_make_cat":  {"make_cat_runner":       dict(expect=1)},
}


def count_products(run_dir, runner, spec):
    """Count entries in ``run_dir/<runner>/output[/<subpath>]/``, excluding dead links.

    scandir, not iterdir: the dirent already says whether an entry is a symlink,
    so only the symlinks need the follow-stat that drops dead links. A plain
    ``p.exists()`` per entry stats every one of them, and at DR6 scale this runs
    once per runner per job over directories of tens to hundreds of files on a
    network filesystem.
    """
    out = run_dir / runner / "output"
    if "subpath" in spec:
        out = out / spec["subpath"]
    if not out.is_dir():
        return 0
    n = 0
    try:
        with os.scandir(out) as entries:
            for e in entries:
                # Only symlinks need a follow-stat to exclude missing targets.
                if not e.is_symlink() or os.path.exists(e.path):
                    n += 1
    except OSError:
        return 0
    return n


def check_counts(stage, run_dir):
    """Return (ok, details); mandatory shortfalls below expect make ok false.

    ``details`` is a list of (runner, n_found, expect, warn) tuples.
    """
    table = COMPLETENESS[stage]
    if stage in ("exp_psf", "tile_vignets"):
        psf_model = os.environ.get("SP_PSF", "fitted")
        try:
            table = table[psf_model]
        except KeyError as exc:
            raise ValueError(
                f"Invalid SP_PSF={psf_model!r}; expected one of {sorted(table)}."
            ) from exc
    details, ok = [], True
    for runner, spec in table.items():
        n = count_products(run_dir, runner, spec)
        warn = spec.get("warn", False)
        expect = spec["expect"]
        if stage == "exp_split" and runner == "split_exp_runner":
            outputs = os.environ.get("SP_SPLIT_OUTPUTS", "").strip()
            if outputs:
                n_out = sum(1 for tok in outputs.split(",") if tok.strip())
                expect = 40 * n_out + 1
        elif stage == "exp_psf" and runner == "detection_runner":
            ci_env = os.environ.get("SP_EXP_MAPS", "").strip()
            if ci_env:
                n_ci = sum(
                    1
                    for tok in ci_env.split(",")
                    if tok.strip() and tok.strip().upper() != "NONE"
                )
                expect = 40 * (1 + n_ci)
        elif stage == "tile_photometry":
            expect = 1
            if os.environ.get("SP_BANDS"):
                expect += 1
                if os.environ.get("SP_PHOTOZ_WEIGHTS"):
                    expect += 1
        details.append((runner, n, expect, warn))
        if not warn and n < expect:
            ok = False
    return ok, details


# --- where a stage writes -------------------------------------------------
#
# stage -> (level, run_sp_<prefix> dir under $SP_RUN/output/). These are the
# committed configs' RUN_NAMEs (RUN_DATETIME=False makes them fixed), so
# the check never resolves a run-log. The ngmix entry interpolates the same env
# var its config does, so chunk K's check looks at chunk K's dir.
#
# Entries correspond to workflow rules. Mask queries run inside exp_psf and
# tile_make_cat, so there is no separate mask stage.
STAGE_DIR = {
    "tile_get_images":     ("tile", "run_sp_tile_Git"),
    "tile_uncompress":     ("tile", "run_sp_tile_Uz"),
    "tile_find_exposures": ("tile", "run_sp_tile_Fe"),
    "exp_get_images":      ("exp",  "run_sp_exp_Gie"),
    "exp_split":           ("exp",  "run_sp_exp_Sp"),
    "exp_weightmask":      ("exp",  "run_sp_exp_Wm"),
    "exp_psf":             ("exp",  "run_sp_exp_SxSePsf"),
    "tile_merge_headers":  ("tile", "run_sp_tile_Mh_exp"),
    "tile_photometry":     ("tile", "run_sp_tile_Ph"),
    "tile_vignets":        ("tile", "run_sp_tile_PiViVi"),
    "tile_ngmix":          ("tile", "run_sp_tile_ngmix_Ng${SP_NGMIX_CHUNK}u"),
    "tile_make_cat":       ("tile", "run_sp_tile_Mc"),
}


# --- failure reasons ------------------------------------------------------

# Lines worth showing a human who asks "why is this runner short?". Deliberately
# crude: the point is a pointer into the logs, not a taxonomy (there is no error
# whitelist in this design — the count policy is the policy).
_ERROR_RE = re.compile(
    r"traceback|exception|\berror\b|\bfailed\b|no such file|not found|"
    r"killed|out of memory|oom|segmentation fault|bad chi2|not enough stars",
    re.IGNORECASE)
_TS_RE = re.compile(r"^\d{2}/\d{2}/\d{4} \d{2}:\d{2}:\d{2}\s*")
_NOISE_RE = re.compile(r"A total of 0 errors were recorded")

MAX_LOG_FILES = 40      # logs are per-CCD; a handful is enough to characterise
MAX_TAIL_LINES = 120    # per file
MAX_REASONS = 3         # per runner


def _normalise(line: str) -> str:
    """Collapse a log line to its shape, so 40 per-CCD copies dedupe to one."""
    line = _TS_RE.sub("", line.strip())
    line = re.sub(r"/\S+", "<path>", line)      # paths differ per CCD
    line = re.sub(r"\d+", "N", line)
    return line[:200]


def scrape_reasons(stage_dir, runner):
    """Best-effort, bounded: distinct error-looking lines from a runner's logs.

    Two sources, in order of usefulness: the runner's per-process worker logs
    (``<runner>/logs/process-*.log`` — where the module's own exception lands),
    and the stage's ``logs/log_sp.log`` (where ShapePipe records its error
    tally). Sorted, truncated, deduped by shape — a manifest must stay
    byte-stable for a given tree.
    """
    seen, reasons = {}, []
    candidates = []
    for d in (stage_dir / runner / "logs", stage_dir / "logs"):
        if d.is_dir():
            candidates += sorted(p for p in d.iterdir() if p.is_file())
    for path in candidates[:MAX_LOG_FILES]:
        try:
            lines = path.read_text(errors="replace").splitlines()[-MAX_TAIL_LINES:]
        except OSError:
            continue
        for raw in lines:
            if not _ERROR_RE.search(raw) or _NOISE_RE.search(raw):
                continue
            shape = _normalise(raw)
            if shape in seen:
                seen[shape] += 1
                continue
            seen[shape] = 1
            reasons.append([path.name, _TS_RE.sub("", raw.strip())[:300], shape])
    out = []
    for name, text, shape in reasons[:MAX_REASONS]:
        n = seen[shape]
        out.append(f"{name}: {text}" + (f"  [x{n}]" if n > 1 else ""))
    return out


# --- manifest -------------------------------------------------------------

def build_manifest(stage, run_dir, unit):
    """Count, classify and (on shortfall) scrape. Returns (manifest, ok)."""
    level, subdir = STAGE_DIR[stage]
    stage_dir = run_dir / "output" / os.path.expandvars(subdir)
    manifest = {
        "stage": stage,
        "level": level,
        "unit": unit,
        "run_dir": str(run_dir),
        "stage_dir": str(stage_dir),
        "runners": {},
        "failures": [],
    }

    ok, details = check_counts(stage, stage_dir)
    short = False
    for runner, n, expect, warn in details:
        below = n < expect
        if below:
            short = True
        status = "complete" if not below else "warn" if warn else "failed"
        manifest["runners"][runner] = {
            "found": n, "expect": expect, "warn": warn, "status": status,
        }
        if below:
            manifest["failures"].append({
                "runner": runner, "found": n, "expect": expect,
                "warn": warn, "status": status,
                "reasons": scrape_reasons(stage_dir, runner),
            })
    # An exposure whose positions stay as delivered: it has too few stars, or a new
    # fit to Gaia would not improve them. A simulation's star list has no proper
    # motions, and its positions are exact.
    if ok and stage == "exp_psf":
        for path in stage_dir.glob("psfex_reg_runner/output/psfex_reg_summary.json"):
            reason = json.loads(path.read_text()).get("wcs_refine", {}).get("reason")
            if reason not in (None, "already_refined", "no_gaia_h5"):
                short = True
                manifest["failures"].append({
                    "runner": "wcs_refine", "found": 0, "expect": 1,
                    "warn": True, "status": "warn",
                    "reasons": [f"positions not fitted to Gaia: {reason}"],
                })
    # A tile without a PSF star keeps its shapes and has no photometry.
    if ok and stage == "tile_photometry" and os.environ.get("SP_BANDS"):
        from shapepipe.modules.tractor_package.calibration import (
            read_tractor_parquet,
        )
        (table,) = stage_dir.glob(
            "tile_photometry_runner/output/tractor_phot-*.parquet"
        )
        if not read_tractor_parquet(table)[1]["n_psf_stars_sel"]:
            short = True
            manifest["failures"].append({
                "runner": "psf_stars", "found": 0, "expect": 1,
                "warn": True, "status": "warn",
                "reasons": ["no star for Tractor's PSF: no object of the tile "
                            "has photometry"],
            })
    if ok and stage == "tile_make_cat":
        without = run_dir / "exp_forest" / "exposures_without_psf.json"
        if without.exists():
            manifest["exposures_without_psf"] = json.loads(without.read_text())

        import h5py
        (cat,) = stage_dir.glob("make_cat_runner/output/final_cat*.hdf5")
        with h5py.File(cat, "r") as f:
            flags = f["NGMIX_MCAL_FLAGS"][()]
            # Objects, and not one with a shape: the fit failed as a whole.
            if len(flags) and (flags != 0).all():
                ok = False
                manifest["failures"].append({
                    "runner": "ngmix_runner", "found": 0, "expect": 1,
                    "warn": False, "status": "failed",
                    "reasons": [f"none of {len(flags)} rows has a shape "
                                "(NGMIX_MCAL_FLAGS == 0)"],
                })
            # Rows whose PSF used the r-magnitude fallback colour, for want of
            # a colour of their own.
            if os.environ.get("SP_CHROMATIC_PSF") == "True":
                own = f["PSF_COLOUR_OWN"][()]
                n_without = int((own == 0).sum())
                manifest["psf_colour"] = {
                    "rows": len(own),
                    "without_own_colour": n_without,
                    "fraction_without_own_colour": round(n_without / max(len(own), 1), 4),
                }

    # Capture ngmix's diagnostics while its temp() directory still exists.
    # Make-cat consumes only structured records, never the retained log copies.
    if ok and stage in ("tile_ngmix", "tile_make_cat"):
        try:
            manifest["epoch_cuts"] = (
                read_chunk_logs(stage_dir, "ngmix_runner") if stage == "tile_ngmix" else
                gather_manifests(run_dir, int(os.environ["NGMIX_N_CHUNKS"]))
            )
        except (OSError, ValueError, KeyError) as exc:
            ok = False
            manifest["failures"].append({
                "runner": "epoch_cuts", "found": 0, "expect": 1,
                "warn": False, "status": "failed", "reasons": [str(exc)],
            })
    snap_path = os.environ.get("SP_SNAPSHOT_JSON")
    if snap_path and os.path.isfile(snap_path):
        code = json.loads(Path(snap_path).read_text())
        for key, attr in (("head", "code_head"), ("branch", "code_branch"),
                          ("dirty", "code_dirty"), ("taken_at", "code_snapshot_at")):
            manifest[attr] = "unknown" if code.get(key) is None else code[key]
        if code.get("dirty"):
            manifest["code_dirty_files"] = list(code.get("dirty_files") or ())
    manifest["status"] = "failed" if not ok else ("warn" if short else "complete")
    return manifest, ok


def main(argv=None) -> int:
    """Run the CLI and persist the per-unit verdict.

    @sc [label:policy] exact-counts-fail-the-unit
    ``--job-rc`` can fail a stage even when product counts pass; the log records
    every verdict, while the manifest is emitted only for success.
    """
    p = argparse.ArgumentParser(description="ShapePipe per-unit completeness check")
    sub = p.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check", help="count products, write the manifest")
    c.add_argument("stage")
    c.add_argument("manifest", type=Path)
    c.add_argument("--log", type=Path, required=True,
                   help="the rule's log: path — the verdict is written here every "
                        "run, success or failure")
    c.add_argument("--job-rc", type=int, default=0,
                   help="shapepipe_run's exit status, composed into the verdict")
    args = p.parse_args(argv)

    run_dir = Path(os.environ["SP_RUN"])
    unit = run_dir.name
    manifest, ok = build_manifest(args.stage, run_dir, unit)

    # Compose job status with counts (see this function's verdict contract).
    # Include job_rc only on failure; successful verdicts need no extra field.
    if args.job_rc != 0:
        ok = False
        manifest["status"] = "failed"
        manifest["job_rc"] = args.job_rc
        manifest["failures"].append({
            "runner": "shapepipe_run", "found": 0, "expect": 1,
            "warn": False, "status": "failed",
            "reasons": [f"shapepipe_run exited {args.job_rc} "
                        f"(counts met expect)"],
        })

    text = json.dumps(manifest, indent=2, sort_keys=True) + "\n"

    for path in [args.log, args.manifest] if ok else [args.log]:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)

    for runner, r in manifest["runners"].items():
        tag = {"complete": "OK", "warn": "warn", "failed": "<-- BELOW expect"}
        print(f"[completeness]   {runner}: {r['found']}/{r['expect']} "
              f"{tag[r['status']]}", file=sys.stderr)
    print(f"[completeness] {args.stage} {unit}: {manifest['status']} "
          f"-> {args.log}" + (f" + {args.manifest}" if ok else ""), file=sys.stderr)
    for f in manifest["failures"]:
        for reason in f["reasons"]:
            print(f"[completeness]   {f['runner']}: {reason}", file=sys.stderr)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
