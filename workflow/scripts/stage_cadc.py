#!/usr/bin/env python3
"""Stage a campaign's DR6 inputs from the CADC vault for `retrieve: symlink`.

`sp stage -c <run config>` runs this on a login node: it fetches every tile
in the run's `tile_list` (image and weight in r and in each of `tractor.bands`
into `inputs.tiles`, and under `tile_detection: unions_catalogue` the UNIONS
catalogue and segmentation map into `inputs.catalogues`), reads each tile
header's HISTORY cards for the exposures it was stacked from, and fetches
those (image, weight, flag) into `inputs.exposures`, one shard's worth at a
time in `sp submit`'s order, so the first shards can run while the rest
stage. A run that masks Gaia stars itself (run_config.fetches_gaia) also gets
the stars around each tile, and one that chooses or colours its PSF stars with
Gaia (run_config.fetches_exposure_gaia) those around each exposure, from ESA's
Gaia archive into `inputs.gaia` where it is set, for compute nodes that cannot
reach the archive; `sp submit` fetches those still missing. The files all tiles
read (`shared_files`) come first, each checked against the md5 held here: the
UNIONS sky masks, into `inputs.masks`, and for photometry the dust map, from
Zenodo into `inputs.aux`.

Transfers are parallel HTTPS streams (`--streams` files at once, default 8;
each file of 64 MB or more over `--ranges` byte ranges, default 4) authenticated
with the CADC proxy certificate (`~/.ssl/cadcproxy.pem`, `--cert`). Each file
lands under a temporary name, is compared with the archive's md5 and is renamed
into place, so an interrupted run resumes from whatever exists. Shared by many
campaigns: inputs are keyed by tile and exposure id, never by campaign.

The exposure list of a tile is the same one `tile_find_exposures` derives in
the workflow, read here without astropy: `sp submit` imports this module on
the host to decide which shards are staged.
"""

import argparse
import base64
import concurrent.futures
import hashlib
import os
import re
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path
from typing import NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_gaia_binaries  # noqa: E402
import run_config  # noqa: E402

VAULT = "https://ws-cadc.canfar.net/vault/files/cfis"
LISTINGS = "https://cadc-west-01.canfar.net/vault/nodes/cfis"  # of its directories
# The files of tile XXX.YYY in each band, the image first: vault path, with the
# tile's two numbers as x and y. The HSC images (g, z) hold their own variance;
# the others come with a weight. In the archive z2 is called z.
_PANSTARRS = "panstarrs/DR4gold/resamp/PSS.DR4gold.{x:03d}.{y:03d}"
BAND_FILES = {
    "u": ("tiles_DR6/CFIS.{x:03d}.{y:03d}.u.fits",
          "tiles_DR6/CFIS.{x:03d}.{y:03d}.u.weight.fits.fz"),
    "g": ("whigs/stack_images_CFIS_scheme/calexp-CFIS_{x}_{y}.fits",),
    "r": ("tiles_DR6/CFIS.{x:03d}.{y:03d}.r.fits",
          "tiles_DR6/CFIS.{x:03d}.{y:03d}.r.weight.fits.fz"),
    "i": (_PANSTARRS + ".i.fits", _PANSTARRS + ".i.weight.fits"),
    "z": ("wishes_1/coadd_gold/WISHES.{x}.{y:03d}.z.fits",),
    "z2": (_PANSTARRS + ".z.fits", _PANSTARRS + ".z.weight.fits"),
}
CATALOGUE_FILES = ("tiles_DR6/CFIS.{x:03d}.{y:03d}.r.cat",
                   "tiles_DR6/CFIS.{x:03d}.{y:03d}.r.seg.fits.fz")
EXP_FILES = [(".fits.fz", "pitcairn"), (".weight.fits.fz", "weights"),
             (".flag.fits.fz", "flags")]
# The UNIONS sky masks of 29 Sep 2026, one HealSparse map per bit: size and md5.
# config_tile_Mc.ini reads all eleven. The MaxiMask map (1024) is the one without
# its small patches (scripts/python/drop_small_mask_patches.py).
MASKS_DIR = "weak_lensing/ShapePipe/masks"
MASKS = {f"mask_ugriz_nside131072_{name}.hsp": pin for name, pin in {
    "n1": (175841280, "50e10edff669ed8816e3531f34c62c0d"),
    "n2": (131065920, "0a0d027280b9a41ac520af3380cc7ae5"),
    "n4": (1079521920, "38561e312f45f0b64161cf3efcfbeb4a"),
    "n8": (55033920, "e83a648a25887ff6c0a800192f36f463"),
    "n16": (148337280, "f0afb879b426f49196756eceed7d2b17"),
    "n32": (717229440, "35cb878a79bdc9f6dccf642efcaf4e81"),
    "n64": (178367040, "ba2744ced7c5510d3893d5b2186c96b8"),
    "n128": (16467840, "fb56700b14263cbcc75f805245ab2dd9"),
    "n256": (1563269760, "3b35d2a532a1779b46fcd86841094bb1"),
    "patches-over-16px_n1024": (345741120, "3e4773527272f011e8526ebd0d035cec"),
    "n2048": (36665280, "aae7ffd2cc63782fcf1c1f10a6c24d4a"),
}.items()}
# E(B-V) of Schlegel, Finkbeiner & Davis (1998) as a HEALPix map (NSIDE 2048),
# from Chiang (2023), Zenodo record 8207175: address, size and md5.
DUST_MAP = ("https://zenodo.org/api/records/8207175/files/sfd_ebv.fits/content",
            201335040, "37b0464c01a692a86f1714564f011432")
# The photo-z weights of 12 Dec 2026, which no archive holds.
FROSTZ_BUNDLE_MD5 = "9c89932706058bdb1442011ff5af57f7"


class SharedFile(NamedTuple):
    """A file all tiles read, of known size and md5, in the vault or on a public
    server."""

    dest: Path
    url: str
    size: int
    md5: str

    @property
    def in_vault(self):
        return self.url.startswith(VAULT)


def _in_aux(cfg, name):
    return Path(cfg["inputs"].get("aux") or "") / name


def shared_files(cfg):
    """The files `sp stage` fetches once for all tiles of a run."""
    if cfg.get("input_type", "data") != "data":
        return []
    masks = Path(cfg["inputs"]["masks"])
    files = [SharedFile(masks / name, f"{VAULT}/{MASKS_DIR}/{name}", size, md5)
             for name, (size, md5) in MASKS.items()]
    dust = _in_aux(cfg, run_config.DUST_MAP)
    if _dust_map(cfg) == dust:
        files.append(SharedFile(dust, *DUST_MAP))
    return files


def _dust_map(cfg):
    """The dust map the run's photometry reads, or None."""
    path = cfg["tractor_photometry"] and cfg["tractor"].get("dust_map")
    return Path(path) if path else None


def missing_by_hand(cfg):
    """One line for each file that is not on disk and that `sp stage` does not
    fetch: what it is and where to get it."""
    lines = []
    dust = _dust_map(cfg)
    if dust and dust not in (f.dest for f in shared_files(cfg)) and not dust.is_file():
        lines.append(f"tractor.dust_map: {dust} does not exist. Leave the key out to use "
                     "the map `sp stage` fetches.")
    bundle = cfg["frostz_photoz"] and cfg["frostz"].get("bundle")
    if bundle and not Path(bundle).is_file():
        lines.append(
            f"{bundle} is missing: the photo-z weights (frostz.bundle), trained by "
            "Calum Murray on UNIONS photometry and spectroscopic redshifts. No "
            f"archive holds them, so ask him or Cail Daley for {run_config.FROSTZ_BUNDLE} "
            f"(md5 {FROSTZ_BUNDLE_MD5}) and put it there, or name another file in "
            "frostz.bundle. `frostz_photoz: false` runs without photo-z.")
    selection, binaries = cfg.get("psf_star_selection"), cfg.get("gaia_binary_cat")
    if (selection in run_config.GAIA_DR4_SELECTIONS
            and binaries not in (None, "", "none") and not Path(binaries).is_file()):
        lines.append(
            f"{binaries} is missing: the Gaia DR4 stars of the whole survey, whose "
            f"binaries psf_star_selection: {selection} rejects. Build it once with "
            "workflow/scripts/build_gaia_dr4_unions.py, or name another file in "
            "gaia_binary_cat.")
    return lines


def missing_inputs(cfg):
    """One line for each file all tiles read that is not on disk."""
    return [f"{f.dest} is missing; `sp stage` fetches it."
            for f in shared_files(cfg) if not f.dest.is_file()] + missing_by_hand(cfg)


def refuse_other_bundle(cfg):
    """Stop if the file at the weights' default place is not the pinned one."""
    path = _in_aux(cfg, run_config.FROSTZ_BUNDLE)
    if (cfg["frostz_photoz"] and Path(cfg["frostz"].get("bundle") or "") == path
            and _md5(path) != FROSTZ_BUNDLE_MD5):
        sys.exit(f"sp stage: {path} is not the version of the photo-z weights this code "
                 f"was tested with (md5 {FROSTZ_BUNDLE_MD5}). To use it, name it in "
                 "frostz.bundle under another path.")


def tile_ids(tile_list):
    """Tile ids of a tile list: one per line, `#` comments ignored."""
    lines = (line.split("#", 1)[0].strip() for line in Path(tile_list).read_text().splitlines())
    return [line for line in lines if line]


def tile_files(tile, inputs, bands=("r",), include_catalogues=True):
    """{path on disk: URL} of a tile's files, the r image first."""
    x, y = map(int, tile.split("."))
    wanted = [(path, "tiles") for band in dict.fromkeys(("r", *bands))
              for path in BAND_FILES[band]]
    if include_catalogues:
        wanted += [(path, "catalogues") for path in CATALOGUE_FILES]
    paths = [(path.format(x=x, y=y), root) for path, root in wanted]
    return {Path(inputs[root]) / Path(path).name: f"{VAULT}/{path}"
            for path, root in paths}


def exp_paths(exp, inputs):
    return [Path(inputs["exposures"]) / f"{exp}p{suf}" for suf, _ in EXP_FILES]


def gaia_path(field, inputs):
    """The staged Gaia stars around a tile (XXX.YYY) or an exposure (7 digits),
    which rules tile_gaia_stars and exp_gaia_stars copy."""
    return Path(inputs["gaia"]) / f"gaia-{field}.npz"


def fetch_gaia(field, inputs):
    """Fetch the stars around a tile, or an exposure that is on disk, to
    inputs.gaia atomically; an existing file is kept."""
    dest = gaia_path(field, inputs)
    if dest.is_file():
        return 0
    if "." in field:
        center = build_gaia_binaries.tile_center_radec(field)
        pad_deg = build_gaia_binaries.TILE_PAD_DEG
    else:
        center = build_gaia_binaries.pointing(exp_paths(field, inputs)[0])
        pad_deg = build_gaia_binaries.EXPOSURE_PAD_DEG
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(f".part.{dest.name}.{os.getpid()}")
    build_gaia_binaries.build_catalogue([center], part, pad_deg=pad_deg, include_stars=True)
    os.replace(part, dest)
    return dest.stat().st_size


def fetch_gaia_stars(fields, inputs, streams=8):
    """Fetch the Gaia stars of the tiles and exposures that have no file in
    inputs.gaia."""
    missing = [f for f in fields if not gaia_path(f, inputs).is_file()]
    if missing:
        print(f"[gaia] fetching the stars around {len(missing)} tile(s) and exposure(s) "
              f"into {inputs['gaia']}", flush=True)
    with concurrent.futures.ThreadPoolExecutor(streams) as ex:
        list(ex.map(lambda f: fetch_gaia(f, inputs), missing))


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


def tile_exposures(tiles, inputs):
    """The exposures of tiles whose r images are on disk."""
    images = [next(iter(tile_files(t, inputs, include_catalogues=False))) for t in tiles]
    return sorted({e for image in images for e in exposure_ids(image)})


def staged(tiles, inputs, bands=("r",), include_catalogues=True):
    """True when every survey file of the tiles and of their exposures is on disk."""
    exps = set()
    for t in tiles:
        paths = list(tile_files(t, inputs, bands, include_catalogues))
        if not all(p.is_file() for p in paths):
            return False
        exps.update(exposure_ids(paths[0]))
    return all(p.is_file() for e in exps for p in exp_paths(e, inputs))


def _with_cert(cert):
    return ["-E", str(cert)] if cert else []


def _curl(url, out, cert, byte_range):
    """Append a byte range of a URL to the file `out`; curl's error message."""
    cmd = ["curl", "-fsSL", "--connect-timeout", "30", "--speed-limit", "15000",
           "--speed-time", "90", *_with_cert(cert), "-r", "{}-{}".format(*byte_range), url]
    with open(out, "ab") as f:
        return subprocess.run(cmd, stdout=f, stderr=subprocess.PIPE, text=True).stderr


def _head(url, cert):
    """(HTTP status, length, md5) of a file; status 0 without an answer, and the
    md5 as the vault sends it, else None."""
    res = subprocess.run(["curl", "-sSIL", "--connect-timeout", "30", "--max-time", "120",
                          *_with_cert(cert), "-w", "\n%{http_code}", url], capture_output=True, text=True)
    sizes = re.findall(r"(?im)^content-length:\s*(\d+)", res.stdout)
    md5 = re.search(r"(?im)^digest:\s*md5=(\S+)", res.stdout)
    return (int(res.stdout.rsplit("\n", 1)[-1] or 0), int(sizes[-1]) if sizes else 0,
            base64.b64decode(md5.group(1)).hex() if md5 else None)


def _md5(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "md5").hexdigest()


def archive_names(folder, cert, attempts=5):
    """The names of the files in a directory of the vault."""
    for attempt in range(1, attempts + 1):
        res = subprocess.run(
            ["curl", "-fsSL", "--connect-timeout", "30", "--speed-limit", "1000",
             "--speed-time", "120", *_with_cert(cert), f"{LISTINGS}/{folder}?detail=min"],
            capture_output=True, text=True)
        names = set(re.findall(r'<vos:node uri="[^"]*/([^"/]+)"', res.stdout))
        if res.returncode == 0 and names:
            return names
        print(f"[retry {attempt}] listing of {folder}: {res.stderr.strip()}", flush=True)
        time.sleep(3 * attempt)
    sys.exit(f"sp stage: the archive did not list {folder}; run it again.")


def absent_from_archive(files, cert):
    """Those of {path: URL} that are neither on disk nor in the archive.

    One listing per directory, a few seconds each, however many tiles there are.
    """
    names = {}
    for dest, url in files.items():
        if not dest.is_file():
            folder, name = url.removeprefix(f"{VAULT}/").rsplit("/", 1)
            names.setdefault(folder, {})[name] = dest
    return [names[folder][name] for folder in names
            for name in sorted(names[folder].keys() - archive_names(folder, cert))]


def _fetch_range(url, out, cert, start, end, stalls=5):
    """Fetch bytes start to end of a URL into the new file `out`; an error
    message, or "" when all are there.

    The archive cuts long transfers: each request goes on where the last one
    stopped, until `stalls` in a row bring nothing.
    """
    out.write_bytes(b"")
    want, got, stalled, err = end - start + 1, 0, 0, ""
    while got < want and stalled < stalls:
        time.sleep(3 * stalled)
        err = _curl(url, out, cert, (start + got, end))
        stalled = 0 if out.stat().st_size > got else stalled + 1
        got = out.stat().st_size
    return "" if got == want else f"{got} of {want} bytes came: {err.strip()}"


def _fetch_ranges(url, part, cert, size, ranges):
    """Fetch one file into part as `ranges` concurrent byte ranges; an error
    message, or "".

    CADC's per-connection rate varies by more than ten times between
    connections, so several connections per file finish far sooner than one.
    """
    chunk = -(-size // ranges)
    starts = range(0, size, chunk)
    pieces = [part, *(part.with_name(f"{part.name}.r{i}") for i in range(1, len(starts)))]
    try:
        with concurrent.futures.ThreadPoolExecutor(len(pieces)) as ex:
            errors = list(ex.map(
                lambda piece, start: _fetch_range(url, piece, cert, start,
                                                  min(size, start + chunk) - 1),
                pieces, starts))
        if any(errors):
            return next(filter(None, errors))
        with open(part, "ab") as out:
            for p in pieces[1:]:
                with open(p, "rb") as f:
                    shutil.copyfileobj(f, out, 1 << 24)
        return ""
    finally:
        for p in pieces[1:]:
            p.unlink(missing_ok=True)


def fetch(url, dest, cert, attempts=5, ranges=1, min_ranged=64 << 20, md5=None):
    """Fetch one file to dest atomically; a non-empty dest is kept.

    The file must have the given md5, by default the one the vault states. Files
    of at least `min_ranged` bytes come over `ranges` concurrent byte ranges.
    Returns the bytes fetched (0 when dest was already there).
    """
    if dest.is_file() and dest.stat().st_size > 0:
        return 0
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(f".part.{dest.name}.{os.getpid()}.{threading.get_ident()}")
    for attempt in range(1, attempts + 1):
        status, size, stated = _head(url, cert)
        want = md5 or stated
        if not (want and size):
            err = f"the archive gave no checksum and size (HTTP status {status})"
        else:
            err = _fetch_ranges(url, part, cert, size, ranges if size >= min_ranged else 1)
            if not err and _md5(part) == want:
                os.replace(part, dest)
                return size
            err = err or f"its md5 is not {want}"
        part.unlink(missing_ok=True)
        print(f"[retry {attempt}] {dest.name}: {err}", flush=True)
        time.sleep(3 * attempt)
    raise RuntimeError(f"failed to fetch {url}: {err}")


def check_certificate(cert):
    """Stop unless the proxy certificate is valid for six more hours."""
    if subprocess.run(["openssl", "x509", "-in", str(cert), "-noout", "-checkend", "21600"],
                      capture_output=True).returncode:
        sys.exit(f"sp stage: {cert} is missing or expires within six hours. Make a new "
                 "CADC certificate with `cadc-get-cert -u <CADC user>`.")


def stage(tiles, inputs, cert, streams, shared=(), group=6, ranges=1,
          include_catalogues=True, gaia=False, exposure_gaia=False, bands=("r",)):
    """Fetch the tiles in shard order, each group's exposures before the next group.

    Tiles are taken in `sp submit`'s shard order (Dec index, then RA index)
    in groups of `group`; a group's exposures are queued as its tile images
    land, and the next group's tiles only once the group's own tile files are
    in, so shard 0 is staged first and can compute while the rest stage. It
    stops before fetching anything if the archive lacks a file of a tile, or a
    `shared` file on disk is not the one this version of the code reads. A file
    that does not come stops no other; those are named at the end.
    """
    check_certificate(cert)
    # The size first: it spares reading a file that differs in it.
    other = [f.dest for f in shared if f.dest.is_file()
             and (f.dest.stat().st_size != f.size or _md5(f.dest) != f.md5)]
    if other:
        sys.exit("sp stage: these files are not the version this run reads:\n  "
                 + "\n  ".join(map(str, other))
                 + "\nMove them away, or name another directory, and run it again.")
    # Partial downloads of a dead stager; a part touched within the hour may
    # belong to another stager writing to the same inputs.
    roots = ["tiles", "exposures", *(["catalogues"] if include_catalogues else []),
             *(["gaia"] if gaia or exposure_gaia else [])]
    for root in {*(Path(inputs[r]) for r in roots), *(f.dest.parent for f in shared)}:
        for p in root.glob(".part.*"):
            try:
                if time.time() - p.stat().st_mtime > 3600:
                    p.unlink()
            except FileNotFoundError:  # landed or removed meanwhile
                pass
    order = sorted(tiles, key=lambda t: (int(t.split(".")[1]), int(t.split(".")[0])))
    files = {t: tile_files(t, inputs, bands, include_catalogues) for t in order}
    absent = absent_from_archive(
        {dest: url for t in order for dest, url in files[t].items()}, cert)
    if absent:
        sys.exit("sp stage: the archive does not have\n  "
                 + "\n  ".join(p.name for p in absent)
                 + "\nNot every tile was observed in every band. Drop these tiles from"
                 " the tile list, or list fewer bands (tractor.bands).")
    groups = [order[i:i + group] for i in range(0, len(order), group)]
    t0, nbytes, exps, submitted = time.time(), 0, set(), set()
    failed = []
    with concurrent.futures.ThreadPoolExecutor(streams) as ex:
        futs = {}

        def enqueue(url, dest, cert=cert, **kw):
            if dest not in submitted:
                submitted.add(dest)
                futs[ex.submit(fetch, url, dest, cert, ranges=ranges, **kw)] = dest

        def enqueue_gaia(field):
            dest = gaia_path(field, inputs)
            submitted.add(dest)
            futs[ex.submit(fetch_gaia, field, inputs)] = dest

        def enqueue_group(k):
            for t in groups[k]:
                for dest, url in files[t].items():
                    enqueue(url, dest)
                if gaia:
                    enqueue_gaia(t)

        for f in shared:
            enqueue(f.url, f.dest, cert if f.in_vault else None, md5=f.md5)
        tile_images = {next(iter(files[t])) for t in tiles}
        exp_images = {}
        tile_files_by_group = [{p for t in g for p in files[t]} for g in groups]
        k = 0
        if groups:
            enqueue_group(0)
        while futs:
            done, _ = concurrent.futures.wait(
                list(futs), return_when=concurrent.futures.FIRST_COMPLETED)
            for f in done:
                dest = futs.pop(f)
                if f.exception():
                    failed.append(dest.name)
                    print(f"[failed] {dest.name}: {f.exception()}", flush=True)
                    continue
                nbytes += f.result()
                if exposure_gaia and dest in exp_images:
                    enqueue_gaia(exp_images[dest])
                if dest in tile_images:
                    for e in exposure_ids(dest):
                        exps.add(e)
                        exp_images[exp_paths(e, inputs)[0]] = e
                        for (suf, vault_dir), edest in zip(EXP_FILES, exp_paths(e, inputs)):
                            enqueue(f"{VAULT}/{vault_dir}/{e}p{suf}", edest)
            while k + 1 < len(groups) and not tile_files_by_group[k] & set(futs.values()):
                k += 1
                enqueue_group(k)
            print(f"[stage] group {k + 1}/{len(groups)}: {len(submitted) - len(futs)}/"
                  f"{len(submitted)} files, {nbytes / 1e9:.1f} GB new, "
                  f"{time.time() - t0:.0f}s", flush=True)
    print(f"[stage] {'incomplete' if failed else 'complete'}: {len(tiles)} tiles, "
          f"{len(exps)} exposures, {nbytes / 1e9:.1f} GB fetched in {time.time() - t0:.0f}s")
    if failed:
        sys.exit(f"sp stage: these files did not come: {', '.join(sorted(failed))}. "
                 "Run it again: it fetches only what is missing.")


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("config_yaml", help="workflow/config.yaml")
    p.add_argument("run_config", help="the run config (-c)")
    p.add_argument("--streams", type=int, default=8,
                   help="files fetched at once")
    p.add_argument("--ranges", type=int, default=4,
                   help="concurrent byte ranges per file of 64 MB or more")
    p.add_argument("--cert", default=str(Path.home() / ".ssl" / "cadcproxy.pem"))
    a = p.parse_args()
    cfg = run_config.load(a.config_yaml, a.run_config)
    if cfg.get("retrieve") != "symlink":
        sys.exit("sp stage: stages for `retrieve: symlink`; this run retrieves "
                 f"with {cfg.get('retrieve')!r}")
    inputs = dict(cfg["inputs"])
    include_catalogues = cfg["tile_detection"] == "unions_catalogue"
    if include_catalogues and str(inputs.get("catalogues", "")).startswith("vos:"):
        sys.exit("sp stage: inputs.catalogues is a vos: URL; set it to a "
                 "directory to stage the catalogues into")
    # Before hours of downloads.
    if lines := missing_by_hand(cfg):
        sys.exit("sp stage: " + "\n  ".join(lines))
    refuse_other_bundle(cfg)
    machine = cfg.get("machine") or os.environ.get("SP_PROFILE", "nibi")
    group = int(run_config.merge(
        (cfg.get("machines", {}).get(machine) or {}).get("shards") or {},
        cfg.get("shards") or {}).get("tiles") or 6)
    stage(tile_ids(cfg["tile_list"]), inputs, a.cert, a.streams, shared_files(cfg), group,
          a.ranges, include_catalogues=include_catalogues,
          bands=run_config.fetched_bands(cfg),
          gaia=bool(inputs.get("gaia")) and run_config.fetches_gaia(cfg),
          exposure_gaia=(bool(inputs.get("gaia"))
                         and run_config.fetches_exposure_gaia(cfg)))


if __name__ == "__main__":
    main()
