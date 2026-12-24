#!/usr/bin/env python3
"""Stage a campaign's DR6 inputs from the CADC vault for `retrieve: symlink`.

`sp stage -c <run config>` runs this on a login node: it fetches every tile
in the run's `tile_list` (image and weight into `inputs.tiles`, and under
`tile_detection: unions_catalogue` the UNIONS catalogue and segmentation map
into `inputs.catalogues`), reads each tile
header's HISTORY cards for the exposures it was stacked from, and fetches
those (image, weight, flag) into `inputs.exposures`, one shard's worth at a
time in `sp submit`'s order, so the first shards can run while the rest
stage. A run that masks Gaia stars itself (run_config.fetches_gaia) also gets
each tile's stars from ESA's Gaia archive, into `inputs.gaia` where it is set,
for compute nodes that cannot reach the archive; `sp submit` fetches those still
missing. `--masks` also fetches
the DR6 HealSparse masks `config_tile_Mc.ini` reads into `inputs.masks`.

Transfers are parallel HTTPS streams (`--streams` files at once, default 8;
each file of 64 MB or more over `--ranges` byte ranges, default 4) authenticated
with the CADC proxy certificate (`~/.ssl/cadcproxy.pem`, `--cert`). Each file
lands under a temporary name and is renamed into place, so an interrupted run
resumes from whatever exists. Shared by many campaigns: inputs are keyed by
tile and exposure id, never by campaign.

The exposure list of a tile is the same one `tile_find_exposures` derives in
the workflow, read here without astropy: `sp submit` imports this module on
the host to decide which shards are staged.
"""

import argparse
import concurrent.futures
import os
import re
import subprocess
import sys
import threading
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_gaia_binaries  # noqa: E402

VAULT = "https://ws-cadc.canfar.net/vault/files/cfis"
# (suffix, vault directory, input root) per file of a tile and of an exposure.
TILE_IMAGE_FILES = [(".fits", "tiles_DR6", "tiles"),
                    (".weight.fits.fz", "tiles_DR6", "tiles")]
TILE_CATALOGUE_FILES = [(".cat", "tiles_DR6", "catalogues"),
                        (".seg.fits.fz", "tiles_DR6", "catalogues")]
TILE_FILES = TILE_IMAGE_FILES + TILE_CATALOGUE_FILES
EXP_FILES = [(".fits.fz", "pitcairn"), (".weight.fits.fz", "weights"),
             (".flag.fits.fz", "flags")]
MASKS_DIR = "weak_lensing/ShapePipe/masks"
MASK_NAMES = [f"mask_ugriz_nside131072_n{2 ** k}.hsp" for k in (*range(9), 11)]
MASK_NAMES.append("mask_ugriz_nside131072_patches-over-16px_n1024.hsp")


def tile_ids(tile_list):
    """Tile ids of a tile list: one per line, `#` comments ignored."""
    lines = (line.split("#", 1)[0].strip() for line in Path(tile_list).read_text().splitlines())
    return [line for line in lines if line]


def tile_files(include_catalogues=True):
    return TILE_FILES if include_catalogues else TILE_IMAGE_FILES


def tile_paths(tile, inputs, include_catalogues=True):
    return [Path(inputs[root]) / f"CFIS.{tile}.r{suf}"
            for suf, _, root in tile_files(include_catalogues)]


def exp_paths(exp, inputs):
    return [Path(inputs["exposures"]) / f"{exp}p{suf}" for suf, _ in EXP_FILES]


def gaia_path(tile, inputs):
    """The tile's staged Gaia stars, which rule tile_gaia_stars copies."""
    return Path(inputs["gaia"]) / f"gaia-{tile}.npz"


def fetch_gaia(tile, dest):
    """Fetch one tile's Gaia stars to dest atomically; an existing dest is kept."""
    if dest.is_file():
        return 0
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(f".part.{dest.name}.{os.getpid()}")
    build_gaia_binaries.build_catalogue(
        [tile], part, pad_deg=build_gaia_binaries.TILE_PAD_DEG, include_stars=True)
    os.replace(part, dest)
    return dest.stat().st_size


def fetch_gaia_stars(tiles, inputs, streams=8):
    """Fetch the Gaia stars of the tiles that have no file in inputs.gaia."""
    missing = [p for p in ((t, gaia_path(t, inputs)) for t in tiles) if not p[1].is_file()]
    if missing:
        print(f"[gaia] fetching the stars of {len(missing)} tile(s) into {inputs['gaia']}",
              flush=True)
    with concurrent.futures.ThreadPoolExecutor(streams) as ex:
        list(ex.map(lambda p: fetch_gaia(*p), missing))


def exposure_ids(tile_fits):
    """Exposure ids (7 digits) from the HISTORY cards of a CFIS tile header."""
    ids = set()
    with open(tile_fits, "rb") as f:
        while True:
            block = f.read(2880)
            if len(block) != 2880:
                raise ValueError(f"truncated FITS header: {tile_fits}")
            for i in range(0, 2880, 80):
                card = block[i:i + 80].decode("ascii", errors="ignore")
                if card.startswith("HISTORY"):
                    ids.update(re.findall(r"\b(\d{7})p\b", card[8:]))
                elif card.startswith("END "):
                    return sorted(ids)


def staged(tiles, inputs, include_catalogues=True):
    """True when every survey file of the tiles and of their exposures is on disk."""
    exps = set()
    for t in tiles:
        paths = tile_paths(t, inputs, include_catalogues=include_catalogues)
        if not all(p.is_file() for p in paths):
            return False
        exps.update(exposure_ids(paths[0]))
    return all(p.is_file() for e in exps for p in exp_paths(e, inputs))


def _curl(url, out, cert, byte_range=None):
    cmd = ["curl", "-fsSL", "--connect-timeout", "30", "--speed-limit", "15000",
           "--speed-time", "90", "-E", str(cert), "-o", str(out)]
    if byte_range:
        cmd += ["-r", f"{byte_range[0]}-{byte_range[1]}"]
    return subprocess.run(cmd + [url], stdout=subprocess.DEVNULL,
                          stderr=subprocess.PIPE, text=True)


def _size(url, cert):
    """Content length of a vault file (following its redirect), or None."""
    res = subprocess.run(["curl", "-fsSIL", "--connect-timeout", "30", "-E", str(cert), url],
                         capture_output=True, text=True)
    sizes = re.findall(r"(?im)^content-length:\s*(\d+)", res.stdout)
    return int(sizes[-1]) if res.returncode == 0 and sizes else None


def _fetch_ranged(url, part, cert, size, ranges):
    """Fetch one file as `ranges` concurrent byte ranges, concatenated into part.

    CADC's per-connection rate varies by more than ten times between
    connections, so several connections per file finish far sooner than one.
    """
    chunk = -(-size // ranges)
    spans = [(i * chunk, min(size, (i + 1) * chunk) - 1) for i in range(ranges)
             if i * chunk < size]
    pieces = [part.with_name(f"{part.name}.r{i}") for i in range(len(spans))]

    def one(i):
        res = _curl(url, pieces[i], cert, spans[i])
        want = spans[i][1] - spans[i][0] + 1
        ok = res.returncode == 0 and pieces[i].is_file() and pieces[i].stat().st_size == want
        return ok, res.stderr
    with concurrent.futures.ThreadPoolExecutor(len(spans)) as ex:
        results = list(ex.map(one, range(len(spans))))
    try:
        if all(ok for ok, _ in results):
            with open(part, "wb") as out:
                for p in pieces:
                    with open(p, "rb") as f:
                        while buf := f.read(1 << 24):
                            out.write(buf)
            return part.stat().st_size == size, ""
        return False, next(err for ok, err in results if not ok)
    finally:
        for p in pieces:
            p.unlink(missing_ok=True)


def fetch(url, dest, cert, attempts=5, ranges=1, min_ranged=64 << 20):
    """Fetch one vault file to dest atomically; a non-empty dest is kept.

    Files of at least `min_ranged` bytes come over `ranges` concurrent byte
    ranges when `ranges` > 1. Returns the bytes fetched (0 when dest was
    already there).
    """
    if dest.is_file() and dest.stat().st_size > 0:
        return 0
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(f".part.{dest.name}.{os.getpid()}.{threading.get_ident()}")
    for attempt in range(1, attempts + 1):
        size = _size(url, cert) if ranges > 1 else None
        if size and size >= min_ranged:
            ok, err = _fetch_ranged(url, part, cert, size, ranges)
        else:
            res = _curl(url, part, cert)
            ok, err = res.returncode == 0 and part.is_file() and part.stat().st_size > 0, res.stderr
        if ok:
            os.replace(part, dest)
            return dest.stat().st_size
        part.unlink(missing_ok=True)
        err = (err or "").strip().splitlines()[-1:] or ["?"]
        print(f"[retry {attempt}] {dest.name}: {err[0]}", flush=True)
        time.sleep(3 * attempt)
    raise RuntimeError(f"failed to fetch {url}")


def stage(tiles, inputs, cert, streams, masks=False, group=6, ranges=1,
          include_catalogues=True, gaia=False):
    """Fetch the tiles in shard order, each group's exposures before the next group.

    Tiles are taken in `sp submit`'s shard order (Dec index, then RA index)
    in groups of `group`; a group's exposures are queued as its tile images
    land, and the next group's tiles only once the group's own tile files are
    in, so shard 0 is staged first and can compute while the rest stage.
    """
    subprocess.run(["openssl", "x509", "-in", str(cert), "-noout",
                    "-checkend", "21600"], check=True)
    # Partial downloads of a dead stager; a part touched within the hour may
    # belong to another stager writing to the same inputs.
    roots = ["tiles", "exposures", *(["catalogues"] if include_catalogues else []),
             *(["gaia"] if gaia else [])]
    for root in roots:
        for p in Path(inputs[root]).glob(".part.*"):
            try:
                if time.time() - p.stat().st_mtime > 3600:
                    p.unlink()
            except FileNotFoundError:  # landed or removed meanwhile
                pass
    order = sorted(tiles, key=lambda t: (int(t.split(".")[1]), int(t.split(".")[0])))
    groups = [order[i:i + group] for i in range(0, len(order), group)]
    t0, nbytes, exps, submitted = time.time(), 0, set(), set()
    tfiles = tile_files(include_catalogues)
    with concurrent.futures.ThreadPoolExecutor(streams) as ex:
        futs = {}

        def enqueue(url, dest):
            if dest not in submitted:
                submitted.add(dest)
                futs[ex.submit(fetch, url, dest, cert, ranges=ranges)] = dest

        def enqueue_group(k):
            for t in groups[k]:
                for (suf, vault_dir, _), dest in zip(
                    tfiles, tile_paths(t, inputs, include_catalogues=include_catalogues)
                ):
                    enqueue(f"{VAULT}/{vault_dir}/CFIS.{t}.r{suf}", dest)
                if gaia:
                    dest = gaia_path(t, inputs)
                    submitted.add(dest)
                    futs[ex.submit(fetch_gaia, t, dest)] = dest

        if masks:
            for name in MASK_NAMES:
                enqueue(f"{VAULT}/{MASKS_DIR}/{name}", Path(inputs["masks"]) / name)
        image_of = {
            tile_paths(t, inputs, include_catalogues=include_catalogues)[0]: t
            for t in tiles
        }
        tile_files_by_group = [
            {p for t in g for p in tile_paths(t, inputs, include_catalogues=include_catalogues)}
            for g in groups
        ]
        k = 0
        if groups:
            enqueue_group(0)
        while futs:
            done, _ = concurrent.futures.wait(
                list(futs), return_when=concurrent.futures.FIRST_COMPLETED)
            for f in done:
                dest = futs.pop(f)
                nbytes += f.result()
                if dest in image_of:
                    for e in exposure_ids(dest):
                        exps.add(e)
                        for (suf, vault_dir), edest in zip(EXP_FILES, exp_paths(e, inputs)):
                            enqueue(f"{VAULT}/{vault_dir}/{e}p{suf}", edest)
            while k + 1 < len(groups) and not tile_files_by_group[k] & set(futs.values()):
                k += 1
                enqueue_group(k)
            print(f"[stage] group {k + 1}/{len(groups)}: {len(submitted) - len(futs)}/"
                  f"{len(submitted)} files, {nbytes / 1e9:.1f} GB new, "
                  f"{time.time() - t0:.0f}s", flush=True)
    print(f"[stage] complete: {len(tiles)} tiles, {len(exps)} exposures, "
          f"{nbytes / 1e9:.1f} GB fetched in {time.time() - t0:.0f}s")


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("config_yaml", help="workflow/config.yaml")
    p.add_argument("run_config", help="the run config (-c)")
    p.add_argument("--streams", type=int, default=8,
                   help="files fetched at once")
    p.add_argument("--ranges", type=int, default=4,
                   help="concurrent byte ranges per file of 64 MB or more")
    p.add_argument("--cert", default=str(Path.home() / ".ssl" / "cadcproxy.pem"))
    p.add_argument("--masks", action="store_true",
                   help="also fetch the DR6 masks into inputs.masks")
    a = p.parse_args()
    import run_config
    cfg = run_config.load(a.config_yaml, a.run_config)
    if cfg.get("retrieve") != "symlink":
        sys.exit("sp stage: stages for `retrieve: symlink`; this run retrieves "
                 f"with {cfg.get('retrieve')!r}")
    inputs = dict(cfg["inputs"])
    include_catalogues = cfg["tile_detection"] == "unions_catalogue"
    if include_catalogues and str(inputs.get("catalogues", "")).startswith("vos:"):
        sys.exit("sp stage: inputs.catalogues is a vos: URL; set it to a "
                 "directory to stage the catalogues into")
    machine = cfg.get("machine") or os.environ.get("SP_PROFILE", "nibi")
    group = int(run_config.merge(
        (cfg.get("machines", {}).get(machine) or {}).get("shards") or {},
        cfg.get("shards") or {}).get("tiles") or 6)
    stage(tile_ids(cfg["tile_list"]), inputs, a.cert, a.streams, a.masks, group,
          a.ranges, include_catalogues=include_catalogues,
          gaia=bool(inputs.get("gaia")) and run_config.fetches_gaia(cfg))


if __name__ == "__main__":
    main()
