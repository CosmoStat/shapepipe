#!/usr/bin/env python3
"""The exposures of each tile of a run, and the index that keeps them
(``run_index.sqlite``, published with the run's products).

    tiles(tile_id, ra_dir, n_exp)
    exposures(exp_id, name)                    -- one row per exposure of the run
    tile_exposures(tile_id, exp_id)            -- which tile reads which exposure

Which exposures a tile is made of is written in its image: the rule
tile_find_exposures lists them in ``exp_numbers-<IDra>-<IDdec>.txt``. ``sp run``
plans the exposures from those lists and builds the index from them
(allocation.py); the merges at the end of the run, the report and the
publication scripts read it.
"""

import sqlite3
from pathlib import Path


def read_exposure_list(exp_numbers_file: Path) -> list[tuple[str, str]]:
    """``(exp_id, name)`` pairs from one tile's exposure list.

    Each line is an exposure *name* like ``2243881p``.

    @sc [label:coupling] index-exposure-name-and-base
    Deduplicate and address exposure rules by base ID (the name without its
    letter), but preserve the full name for per-unit ``exp_numbers`` lists:
    ``get_images`` matches ``<name>.fits.fz``, not the bare ID.
    """
    names = [line.strip() for line in exp_numbers_file.read_text().splitlines()]
    return [(n[:-1] if n[-1].isalpha() else n, n) for n in names if n]


def exp_list_path(run_dir: Path, tile_id: str) -> Path:
    """Where tile_find_exposures writes this tile's exposure list."""
    idra, iddec = tile_id.split(".")
    return (Path(run_dir) / "tiles" / tile_id[:2] / tile_id / "output" /
            "run_sp_tile_Fe" / "find_exposures_runner" / "output" /
            f"exp_numbers-{idra}-{iddec}.txt")


def build(tile_ids: list[str], run_dir: Path, db_path: Path) -> None:
    """Write the index of ``tile_ids``, whose exposure lists are all on disk."""
    pairs = {t: read_exposure_list(exp_list_path(run_dir, t)) for t in tile_ids}
    db_path.parent.mkdir(parents=True, exist_ok=True)
    db_path.unlink(missing_ok=True)
    con = sqlite3.connect(db_path)
    con.executescript(
        """
        CREATE TABLE tiles(tile_id TEXT PRIMARY KEY, ra_dir TEXT, n_exp INTEGER);
        CREATE TABLE exposures(exp_id TEXT PRIMARY KEY, name TEXT NOT NULL);
        CREATE TABLE tile_exposures(tile_id TEXT, exp_id TEXT,
                                    PRIMARY KEY (tile_id, exp_id));
        """)
    con.executemany("INSERT INTO tiles VALUES (?,?,?)",
                    [(t, t.split(".")[0], len(p)) for t, p in pairs.items()])
    con.executemany("INSERT INTO exposures VALUES (?,?)",
                    sorted({pair for p in pairs.values() for pair in p}))
    con.executemany("INSERT INTO tile_exposures VALUES (?,?)",
                    [(t, exp) for t, p in pairs.items() for exp, _ in p])
    con.commit()
    con.close()


def campaign_tiles(db_path: Path) -> list[str]:
    """The run's tiles, sorted."""
    con = sqlite3.connect(db_path)
    rows = con.execute("SELECT tile_id FROM tiles ORDER BY tile_id").fetchall()
    con.close()
    return [t for t, in rows]


def campaign_exposures(db_path: Path) -> list[str]:
    """Every exposure the run's tiles read, sorted."""
    con = sqlite3.connect(db_path)
    rows = con.execute("SELECT exp_id FROM exposures ORDER BY exp_id").fetchall()
    con.close()
    return [e for e, in rows]
