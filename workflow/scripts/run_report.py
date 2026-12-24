"""The report at the end of a run: which stage of which tile or exposure failed, and why.

It reads the index for the units of the run, and the verdicts completeness.py wrote for
each, in its `logs/` (every attempt's last) and `manifests/` (successes). A unit without
a verdict for a stage did not run it. allocation.py calls `report`; the tables go to
sp.log, and all of it to run_report.json beside the index.
"""

import json
import sqlite3
import sys
from collections import defaultdict
from pathlib import Path

# Stage order per level — the report's column order, and the definition of
# "expected" (a declared unit with no manifest for one of these is not run).
TILE_STAGES = ["tile_get_images", "tile_uncompress", "tile_find_exposures",
               "tile_merge_headers", "tile_detect", "tile_vignets",
               "tile_ngmix", "tile_merge_cats", "tile_make_cat"]
EXP_STAGES = ["exp_get_images", "exp_split", "exp_psf"]

# exp_persist is excluded: its manifest lives on products_dir, while this
# report reads only run_dir. Listing it would mark every exposure "not run".

STATUSES = ("complete", "warn", "failed", "not_run")


def _rank(m: dict) -> int:
    """Severity as a position in STATUSES; unknown statuses sort worst."""
    return STATUSES.index(m["status"]) if m.get("status") in STATUSES else len(STATUSES)


def keep_worst(records: dict, stage: str, m: dict) -> None:
    """Collapse a stage's records to the one with the worst status.

    @sc [label:operations] report-worst-stage-status
    Use the same severity reduction for on-disk and tombstone records so a
    warning or failure in any ngmix chunk survives reclamation. Chunks share
    ``stage: "tile_ngmix"`` even though their filenames differ.

    Product counts come from the retained record only, not the sum of chunks;
    ngmix attrition therefore describes one chunk, not a whole tile. Equal
    severity keeps the first record encountered.
    """
    prev = records.get(stage)
    if prev is None or _rank(m) > _rank(prev):
        records[stage] = m


def load_manifests(run_dir: Path, sub: str) -> dict:
    """``{unit: {stage: verdict}}`` for one store (``tiles`` or ``exp``).

    Reads both of a unit's record dirs: ``manifests/`` (the rules' declared
    outputs, success-only) and ``logs/`` (the rules' ``log:``, written every run
    and never deleted by snakemake, so this is where a failure survives).

    The unit key is the record dir's *parent directory name* — shard-depth
    agnostic, and the form that joins to the index; the record's own ``unit``
    field is not used for this lookup. The stage comes from the body, never the
    filename: ngmix chunks share a stage under per-chunk filenames, and a log
    names the same stage as the manifest beside it.

    Several files therefore map to one (unit, stage), and the worst status wins.
    That is what collapses the ngmix chunks to one entry, and it is why a
    successful stage's two byte-identical records cost nothing while a failure
    always speaks. A body with no ``stage`` field is skipped: it is not one of
    ours, which is what keeps a stray JSON deeper in the tree inert.
    """
    out: dict = defaultdict(dict)
    paths = sorted((run_dir / sub).glob("*/*/manifests/*.json")) \
        + sorted((run_dir / sub).glob("*/*/logs/*.json"))
    for path in paths:
        try:
            m = json.loads(path.read_text())
        except (OSError, json.JSONDecodeError) as exc:
            print(f"[run_report] unreadable record {path}: {exc}", file=sys.stderr)
            continue
        if not isinstance(m, dict) or "stage" not in m:
            continue
        unit = path.parent.parent.name
        keep_worst(out[unit], m["stage"], m)
    return out


def shortfalls(m: dict) -> dict:
    """``{runner: (found, expect)}`` for every runner under expect."""
    return {r: (d["found"], d["expect"])
            for r, d in m.get("runners", {}).items() if d["found"] < d["expect"]}


def reasons(m: dict) -> list:
    """Flattened failure reasons, runner-tagged, for the report's why column."""
    out = []
    for f in m.get("failures", []):
        head = f"{f['runner']} {f['found']}/{f.get('expect', '?')}"
        out += [f"{head}: {r}" for r in f["reasons"]] or [head]
    return out


def tally_level(units, stages, manifests) -> dict:
    """Per-stage counts + named unit lists, for one level.

    See ``keep_worst`` for the single-record product-count limitation.
    """
    per_stage = {}
    for stage in stages:
        # All five status keys hold unit-ID lists; printed counts use len().
        t = {"complete": [], "warn": [], "failed": [], "not_run": []}
        agg = defaultdict(lambda: {"found": 0, "expect": 0, "by_unit": {}})
        for u in units:
            m = manifests.get(u, {}).get(stage)
            if m is None:
                t["not_run"].append(u)
                continue
            status = m.get("status", "failed")
            status = status if status in ("complete", "warn") else "failed"
            t[status].append(u)
            if status == "failed":
                # Failed units are named above, never folded into the attrition
                # aggregate: a whole-unit failure is not per-CCD attrition, and
                # mixing them hides real deletion bugs behind a big denominator.
                continue
            for runner, d in m.get("runners", {}).items():
                a = agg[runner]
                a["found"] += d["found"]
                a["expect"] += d["expect"]
                if d["found"] < d["expect"]:
                    a["by_unit"][u] = d["expect"] - d["found"]
        for a in agg.values():
            if not a["by_unit"]:
                del a["by_unit"]
        t["products"] = dict(agg)
        per_stage[stage] = t
    return per_stage


def unit_rows(units, stages, manifests) -> list:
    """One row per non-clean unit: its first bad stage, shortfalls, why."""
    rows = []
    for u in units:
        got = manifests.get(u, {})
        bad = [s for s in stages
               if got.get(s) is None or got[s].get("status") != "complete"]
        if not bad:
            continue
        stage = bad[0]
        m = got.get(stage)
        rows.append({
            "unit": u,
            "stage": stage,
            "status": "not_run" if m is None else m.get("status", "failed"),
            "shortfalls": shortfalls(m) if m else {},
            "reasons": reasons(m) if m else [],
            "n_bad_stages": len(bad),
        })
    return rows


def print_table(title, rows, limit=25):
    print(f"\n{title}  ({len(rows)} affected)")
    if not rows:
        print("  — none")
        return
    print(f"  {'unit':<14} {'stage':<20} {'status':<8} why")
    for r in rows[:limit]:
        short = ", ".join(f"{k} {v[0]}/{v[1]}" for k, v in r["shortfalls"].items())
        why = (r["reasons"][0] if r["reasons"] else short) or "-"
        print(f"  {r['unit']:<14} {r['stage']:<20} {r['status']:<8} {why[:90]}")
    if len(rows) > limit:
        print(f"  … and {len(rows) - limit} more (see the JSON report)")


def print_stage_table(title, per_stage, n_units):
    print(f"\n{title}  ({n_units} units declared)")
    print(f"  {'stage':<20} {'ok':>6} {'warn':>6} {'fail':>6} {'not run':>8}  attrition")
    for stage, t in per_stage.items():
        att = [f"{r} {a['found']}/{a['expect']}"
               for r, a in t["products"].items() if a["found"] < a["expect"]]
        print(f"  {stage:<20} {len(t['complete']):>6} {len(t['warn']):>6} "
              f"{len(t['failed']):>6} {len(t['not_run']):>8}  "
              f"{', '.join(att)[:60]}")


def report(cfg, run_dir, index, limit=25):
    """Write run_report.json beside the index, and print its tables."""
    tile_stages, exp_stages = list(TILE_STAGES), list(EXP_STAGES)
    if cfg["tractor_photometry"]:
        tile_stages.insert(tile_stages.index("tile_detect") + 1, "tile_tractor")
    if cfg["exposure_masking"] == "weightmask":
        exp_stages.insert(exp_stages.index("exp_psf"), "exp_weightmask")
    tile_exp = defaultdict(list)
    con = sqlite3.connect(index)
    tiles = [r[0] for r in con.execute("SELECT tile_id FROM tiles ORDER BY 1")]
    exps = [r[0] for r in con.execute("SELECT exp_id FROM exposures ORDER BY 1")]
    for tile_id, exp_id in con.execute("SELECT tile_id, exp_id FROM tile_exposures"):
        tile_exp[tile_id].append(exp_id)
    con.close()

    tile_m = load_manifests(run_dir, "tiles")
    exp_m = load_manifests(run_dir, "exp")
    report = {
        "n_tiles": len(tiles), "n_exposures": len(exps),
        "tile_stages": tally_level(tiles, tile_stages, tile_m),
        "exp_stages": tally_level(exps, exp_stages, exp_m),
        "tiles": unit_rows(tiles, tile_stages, tile_m),
        "exposures": unit_rows(exps, exp_stages, exp_m),
    }

    # An exposure blocks its consuming tiles if any stage is missing or failed,
    # not merely warned: per-CCD attrition is expected at production scale.
    # Check every stage so an early warning cannot hide a later failure.
    def _blocks(unit):
        for stage in exp_stages:
            m = exp_m.get(unit, {}).get(stage)
            if m is None or m.get("status", "failed") == "failed":
                return True
        return False

    bad_exp = {e for e in exps if _blocks(e)}
    blocked = {t: sorted(set(tile_exp.get(t, [])) & bad_exp) for t in tiles}
    report["tiles_blocked_by_exposures"] = {t: e for t, e in blocked.items() if e}

    done = len(report["tile_stages"]["tile_make_cat"]["complete"])
    report["final_cats"] = {"present": done, "of": len(tiles)}

    out = index.parent / "run_report.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")

    print(f"[run_report] {done}/{len(tiles)} final cats")
    print_stage_table("EXPOSURES", report["exp_stages"], len(exps))
    print_stage_table("TILES", report["tile_stages"], len(tiles))
    print_table("exposures not complete", report["exposures"], limit)
    print_table("tiles not complete", report["tiles"], limit)
    nb = report["tiles_blocked_by_exposures"]
    if nb:
        print(f"\ntiles waiting on incomplete exposures  ({len(nb)})")
        for t, e in list(nb.items())[:limit]:
            print(f"  {t:<14} {', '.join(e[:6])}"
                  + (f" (+{len(e) - 6})" if len(e) > 6 else ""))
    print(f"\n[run_report] -> {out}")

