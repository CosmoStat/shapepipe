"""Resolve fixed pixel source lists against durable success manifests.

An operator can explicitly abandon a source in run_dir/abandoned.txt. Missing
manifests otherwise block publication, including failed or killed jobs.

``products_dir`` may be a flat products directory (``tiles/`` and ``exp/``
directly under it), a sharded run directory (``shard_*/COMPLETE.json``), or a
JSON product index built once from a sharded run by :func:`build_product_index`.
"""

import csv
import json
from pathlib import Path


class ProductStore:
    """Resolve tile and exposure product paths in flat or sharded runs."""

    def __init__(self, root=None, *, tiles=None, exposures=None):
        self.root = Path(root) if root is not None else None
        self.tiles = tiles
        self.exposures = exposures

    @classmethod
    def open(cls, products_dir):
        """Open a flat products dir, a sharded run dir, or a product_index.json."""
        if isinstance(products_dir, cls):
            return products_dir
        path = Path(products_dir)
        if path.is_file():
            data = json.loads(path.read_text())
            return cls(tiles=data["tiles"], exposures=data["exposures"])
        if not (path / "tiles").is_dir() and not (path / "exp").is_dir():
            shards = sorted(p.parent for p in path.glob("shard_*/COMPLETE.json"))
            if shards:
                data = build_product_index(path)
                return cls(tiles=data["tiles"], exposures=data["exposures"])
        return cls(root=path)

    def tile_dir(self, unit):
        """Return the directory holding ``final_cat-<unit>.hdf5`` and manifest."""
        base = Path(self.tiles[unit]) if self.tiles is not None else self.root
        return base / "tiles" / unit[:2] / unit

    def exp_dir(self, unit):
        """Return the directory holding ``psf/``, ``maps/`` and ``manifests/``."""
        base = Path(self.exposures[unit]) if self.exposures is not None else self.root
        return base / "exp" / unit[:2] / unit

    def has_tile(self, unit):
        return self.tiles is None or unit in self.tiles

    def has_exp(self, unit):
        return self.exposures is None or unit in self.exposures


def read_abandoned(run_dir):
    """Return the set of explicitly abandoned source IDs from ``run_dir/abandoned.txt``."""
    abandoned_path = Path(run_dir) / "abandoned.txt"
    if not abandoned_path.exists():
        return set()
    return {
        line.split("#", 1)[0].strip()
        for line in abandoned_path.read_text().splitlines()
        if line.split("#", 1)[0].strip()
    }


def build_product_index(run_dir):
    """Scan a flat products directory or completed shards under ``run_dir`` once
    and map each tile and exposure to its ``products`` directory.

    Duplicate completed tiles across shards raise ``ValueError``. Exposures
    shared by neighboring shards map to the first completed shard that holds
    both ``exp_persist.json`` and ``exp_maps.json``.
    """
    run_path = Path(run_dir)
    shards = sorted(p.parent for p in run_path.glob("shard_*/COMPLETE.json"))
    if shards:
        product_roots = [shard / "products" for shard in shards]
    elif (run_path / "tiles").is_dir() or (run_path / "exp").is_dir():
        product_roots = [run_path]
    elif (run_path / "products" / "tiles").is_dir() or (run_path / "products" / "exp").is_dir():
        product_roots = [run_path / "products"]
    else:
        raise FileNotFoundError(
            f"No completed shards (shard_*/COMPLETE.json) or flat products/ under {run_dir}"
        )
    tiles = {}
    exposures_complete = {}
    exposures_fallback = {}
    for prod in product_roots:
        prod_str = str(prod)
        tiles_root = prod / "tiles"
        if tiles_root.is_dir():
            for manifest in sorted(tiles_root.glob("*/*/tile_make_cat.json")):
                unit = manifest.parent.name
                if unit in tiles:
                    raise ValueError(
                        f"Duplicate completed tile {unit}: {tiles[unit]} and {prod_str}"
                    )
                tiles[unit] = prod_str
        exp_root = prod / "exp"
        if exp_root.is_dir():
            for manifest in sorted(exp_root.glob("*/*/manifests/exp_persist.json")):
                unit = manifest.parent.parent.name
                if (manifest.parent / "exp_maps.json").is_file():
                    exposures_complete.setdefault(unit, prod_str)
                else:
                    exposures_fallback.setdefault(unit, prod_str)
    exposures = {**exposures_fallback, **exposures_complete}
    return {"run_dir": str(run_path), "tiles": tiles, "exposures": exposures}


def check_exposure_pixels(source_list, exposure, pixels):
    """Reject an exposure's rows or map coverage outside its planned pixels."""
    with Path(source_list).open(newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None or not {"pixel", "exp_id"} <= set(reader.fieldnames):
            raise ValueError(f"Invalid exposure list: {source_list}")
        allowed = {int(row['pixel']) for row in reader if row['exp_id'] == exposure}
    missing = set(map(int, pixels)) - allowed
    if missing:
        raise ValueError(f"Exposure {exposure} has data in unlisted pixel {min(missing)}")


# @sc [decision:survey_publication.pixel_completeness]
def finished_sources(pixel, kind, source_list, products_dir, run_dir):
    """Return succeeded units, refusing publication while any unit is pending.

    Tiles use the durable tile_make_cat verdict; star catalogues use
    exp_persist and maps use exp_maps. Abandonment takes precedence even
    when a success manifest exists.
    """
    columns = {"tiles": "tile_id", "stars": "exp_id", "maps": "exp_id"}
    if kind not in columns:
        raise ValueError(f"Unknown source kind: {kind}")
    with Path(source_list).open(newline="") as stream:
        reader = csv.DictReader(stream)
        column = columns[kind]
        if reader.fieldnames is None or not {"pixel", column} <= set(reader.fieldnames):
            raise ValueError(f"Invalid source list: {source_list}")
        units = [row[column] for row in reader if int(row["pixel"]) == pixel]
    if len(units) != len(set(units)):
        raise ValueError(f"Duplicate source in pixel {pixel}")
    abandoned_path = Path(run_dir) / "abandoned.txt"
    abandoned = set()
    if abandoned_path.exists():
        abandoned = {line.split("#", 1)[0].strip()
                     for line in abandoned_path.read_text().splitlines()}
    store = ProductStore.open(products_dir)
    succeeded, blocked = [], []
    for unit in units:
        if unit in abandoned:
            continue
        if kind == "tiles":
            manifest = store.tile_dir(unit) / "tile_make_cat.json" if store.has_tile(unit) else None
        else:
            stage = "exp_persist" if kind == "stars" else "exp_maps"
            manifest = (
                store.exp_dir(unit) / "manifests" / f"{stage}.json"
                if store.has_exp(unit)
                else None
            )
        if manifest is not None and manifest.is_file():
            succeeded.append(unit)
        else:
            blocked.append(unit)
    if blocked:
        raise RuntimeError(f"Pixel {pixel} blocked by {kind}: {', '.join(blocked)}")
    return succeeded
