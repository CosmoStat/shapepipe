#!/usr/bin/env python3
"""Fetch a campaign's DR6 inputs from the CADC vault.

`sp stage` and `sp stream` (shards.py) call `stage` on a node with internet. It fetches
every tile it is given, image and weight in r and in each band measured, into
`inputs.tiles`, and the exposures the tile was stacked from, image, weight and flag, into
`inputs.exposures`. The HISTORY cards of the r coadd's header name the exposures; the
archive sends that header without the image.

The files all tiles read (`shared_files`) come first, each checked against the md5 held
here: the UNIONS sky masks into `inputs.masks`, and into `inputs.aux` Gaia's stars over the
whole survey from the vault, the dust map from Zenodo and the photo-z weights from a GitHub
release.

One thread holds all connections (200 unless told otherwise), each of which
fetches one 32 MB piece of a file at a time. The archive's speed differs more than
ten times from one connection to the next, and a login node limits the threads of
a user. The archive is asked with the CADC proxy certificate
(`~/.ssl/cadcproxy.pem`). A file is written under a temporary name, compared with
the archive's md5 and renamed into place, so an interrupted run fetches again only
the files it was fetching. Its fetcher holds a lock on it, so that others who want
the same file wait for it. Inputs are keyed by tile and exposure id, never by
campaign, and shared by many.

The exposure list of a tile is the same one `tile_find_exposures` derives in
the workflow, read here without astropy: shards.py imports this module on
the host to decide which shards are staged.
"""

import asyncio
import base64
import concurrent.futures
import contextlib
import csv
import fcntl
import functools
import hashlib
import io
import os
import re
import ssl
import subprocess
import sys
import time
import uuid
from pathlib import Path
from typing import NamedTuple
from urllib.parse import quote, urljoin, urlsplit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_config  # noqa: E402
import tile_universe  # noqa: E402

VAULT = "https://ws-cadc.canfar.net/vault/files/cfis"
LISTINGS = "https://cadc-west-01.canfar.net/vault/nodes/cfis"  # of its directories
CADC_RAVEN = "https://cadc-west-01.canfar.net/raven/files/cadc:CFHT"
CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
MIN_FLAT_BYTES = 350_000_000  # valid Rice-compressed 40-CCD CFHT r3 master flats are 420-520 MB
_FLAT_RUN_RE = re.compile(r"(?:^|\.)(\d{2})([AB])M(\d{2})\.", re.IGNORECASE)
_CADC_FLAT_OBS_RE = re.compile(r"^(\d{2}[AB]m\d{2})\.flat\.r3\.40\.(\d+)$")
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
CERT = Path.home() / ".ssl" / "cadcproxy.pem"
CONNECTIONS = 200
PIECE = 32 << 20  # bytes asked of one connection
BLOCK = 1 << 18   # bytes written at once: whole pages, since a shared disk first
                  # reads, and waits for, a page that is written in part
STALL_S = 60      # a connection that takes longer for a block is replaced
SILENCE_S = 600   # the archive is taken to be down after so long without a byte
REFUSED = 2       # exit status when the archive does not have a file as it should be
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
# Gaia's stars over the whole survey, DR3's with their colours (build_gaia_dr3_unions.py)
# and DR4's with their binaries marked (build_gaia_dr4_unions.py): address, size and md5.
GAIA_DR3 = (f"{VAULT}/weak_lensing/ShapePipe/aux/{run_config.GAIA_DR3}",
            646498882, "282642630bfe4a2dc6984d32fa0c84ec")
GAIA_DR4 = (f"{VAULT}/weak_lensing/ShapePipe/aux/{run_config.GAIA_DR4}",
            1670051631, "76701ac3c1167ab8b10f14501bdb8e12")
# E(B-V) of Schlegel, Finkbeiner & Davis (1998) as a HEALPix map (NSIDE 2048),
# from Chiang (2023), Zenodo record 8207175: address, size and md5.
DUST_MAP = ("https://zenodo.org/api/records/8207175/files/sfd_ebv.fits/content",
            201335040, "37b0464c01a692a86f1714564f011432")
# Photo-z weights trained on ShapePipe's own five-band photometry and public
# spectroscopic redshifts (`shapepipe.modules.frostz_package.train`), with every
# template's colour in Subaru g and z, which those bands' PSFs follow: version,
# address, size and md5.
FROSTZ_BUNDLE_VERSION = "frostz-weights-v4"
PHOTOZ_WEIGHTS = (
    "https://github.com/CosmoStat/shapepipe/releases/download/"
    f"{FROSTZ_BUNDLE_VERSION}/{run_config.PHOTOZ_WEIGHTS}",
    3499786,
    "635541816311b5fa947ceb47dccdae29",
)


class SharedFile(NamedTuple):
    """A file all tiles read, of known size and md5, in the vault or on a public
    server."""

    dest: Path
    url: str
    size: int
    md5: str


def shared_files(cfg):
    """The files `sp stage` fetches once for all tiles of a run."""
    if cfg["input_type"] != "data":
        return []
    masks, aux = (Path(cfg["inputs"][k]) for k in ("masks", "aux"))
    files = [SharedFile(masks / name, f"{VAULT}/{MASKS_DIR}/{name}", size, md5)
             for name, (size, md5) in MASKS.items()]
    for path, name, pin in (
            (cfg.get("gaia_star_cat"), run_config.GAIA_DR3, GAIA_DR3),
            (cfg.get("gaia_colour_cat"), run_config.GAIA_DR3, GAIA_DR3),
            (cfg.get("gaia_binary_cat"), run_config.GAIA_DR4, GAIA_DR4),
            (_dust_map(cfg), run_config.DUST_MAP, DUST_MAP),
            (run_config.photoz_weights(cfg), run_config.PHOTOZ_WEIGHTS, PHOTOZ_WEIGHTS)):
        if path == str(aux / name):
            files.append(SharedFile(aux / name, *pin))
    return list(dict.fromkeys(files))


def _dust_map(cfg):
    """The dust map the run's photometry or chromatic PSF reads, or None."""
    needs_dust = bool(
        cfg["photometry"].get("bands")
        or (
            cfg.get("psf_model") == "fitted"
            and run_config.fitted_psf_prior(cfg)[0] in run_config.COLOUR_PSF_PRIORS
        )
    )
    return cfg["photometry"].get("dust_map") if needs_dust else None


def missing_by_hand(cfg):
    """One line for each file the run config names that is not on disk."""
    named = {"gaia_star_cat": cfg.get("gaia_star_cat"),
             "gaia_binary_cat": cfg.get("gaia_binary_cat"),
             "gaia_colour_cat": cfg.get("gaia_colour_cat"),
             "photometry.dust_map": _dust_map(cfg),
             "photometry.photoz_weights": run_config.photoz_weights(cfg)}
    fetched = {str(f.dest) for f in shared_files(cfg)}
    return [f"{key}: {path} does not exist." + (
                " Leave the key out to use the one `sp stage` fetches."
                if cfg["input_type"] == "data" else "")
            for key, path in named.items()
            if path and path != "none" and path not in fetched and not Path(path).is_file()]


def missing_inputs(cfg):
    """One line for each file all tiles read that is not on disk."""
    return [f"{f.dest} is missing; `sp stage` fetches it."
            for f in shared_files(cfg) if not f.dest.is_file()] + missing_by_hand(cfg)


def _band_files(tile, band, tiles_dir):
    """{path on disk: URL} of a single band of `tile`."""
    x, y = map(int, tile.split("."))
    return {Path(tiles_dir) / Path(p := path.format(x=x, y=y)).name: f"{VAULT}/{p}"
            for path in BAND_FILES[band]}


def tile_files(tile, inputs, bands=()):
    """{path on disk: URL} of a tile's delivered coadd files (excluding r,
    which ShapePipe stacks from its own exposures)."""
    if isinstance(bands, str):
        bands = run_config.parse_bands(bands)
    x, y = map(int, tile.split("."))
    paths = [path.format(x=x, y=y) for band in dict.fromkeys(bands)
             if band != "r"
             for path in BAND_FILES[band]]
    return {Path(inputs["tiles"]) / Path(path).name: f"{VAULT}/{path}" for path in paths}


def r_exposures_path(tile, inputs):
    """Path to the cached exposure list for ``tile`` in ``inputs['tiles']``."""
    x, y = map(int, tile.split("."))
    return Path(inputs["tiles"]) / f"CFIS.{x:03d}.{y:03d}.r.exposures.txt"


def _read_r_exposures(path):
    """Read sorted 7-digit exposure ids from ``CFIS.<x>.<y>.r.exposures.txt``."""
    ids = []
    for line in Path(path).read_text().splitlines():
        token = line.strip()
        if not token:
            continue
        ids.append(token[:-1] if token[-1].isalpha() else token)
    return sorted(set(ids))


def exp_paths(exp, inputs):
    return [Path(inputs["exposures"]) / f"{exp}p{suf}" for suf, _ in EXP_FILES]


def held_dirs(inputs):
    """The directories whose images are linked instead of fetched."""
    return [*(inputs.get("held") or ()), *filter(None, [inputs.get("compressed")])]


def header_exposures(f, name):
    """Exposure ids (7 digits) from the HISTORY cards of the CFIS tile header that
    the open file `f` starts with, after an empty one if the image is compressed."""
    ids, empty = set(), False
    while True:
        block = f.read(2880)
        if len(block) != 2880:
            raise ValueError(f"truncated FITS header: {name}")
        for i in range(0, 2880, 80):
            card = block[i:i + 80].decode("ascii", errors="ignore")
            if card.startswith("HISTORY"):
                ids.update(re.findall(r"\b(\d{7})p\b", card[8:]))
            elif card.startswith("NAXIS   ="):
                empty = int(card[10:30]) == 0
            elif card.startswith("END "):
                if not empty:
                    return sorted(ids)
                break


def exposure_ids(tile_fits):
    """The exposures a CFIS tile on disk was stacked from."""
    with open(tile_fits, "rb") as f:
        return header_exposures(f, tile_fits)


def r_image(tile, inputs):
    """{path on disk: URL} of a tile's r image alone (header source for exposures)."""
    x, y = map(int, tile.split("."))
    path = BAND_FILES["r"][0].format(x=x, y=y)
    return {Path(inputs["tiles"]) / Path(path).name: f"{VAULT}/{path}"}


def tile_exposures(tiles, inputs):
    """The exposures of tiles whose exposure list or r image is on disk."""
    out = set()
    for t in tiles:
        exp_list = r_exposures_path(t, inputs)
        if exp_list.is_file():
            out.update(_read_r_exposures(exp_list))
        else:
            for image in r_image(t, inputs):
                out.update(exposure_ids(image))
    return sorted(out)


def exposure_flat(exp_fits):
    """Return the ``FLAT`` string card from an exposure MEF's first image HDU, or None."""
    with open(exp_fits, "rb") as f:
        seen_empty_primary = False
        empty = False
        while True:
            block = f.read(2880)
            if len(block) != 2880:
                return None
            for i in range(0, 2880, 80):
                card = block[i:i + 80].decode("ascii", errors="ignore")
                if card.startswith("FLAT    ="):
                    raw = card[10:].strip()
                    if raw.startswith("'"):
                        end = raw.find("'", 1)
                        if end != -1:
                            return raw[1:end].strip() or None
                elif not seen_empty_primary and card.startswith("NAXIS   ="):
                    with contextlib.suppress(ValueError):
                        empty = int(card[10:30].split("/", 1)[0]) == 0
                elif card[:8] == "END     ":
                    if empty and not seen_empty_primary:
                        seen_empty_primary = True
                        empty = False
                        break
                    return None


def parse_flat_run(flat_name):
    """Extract CADC MegaCam run id (e.g. ``'18Bm01'``) from a ``FLAT`` header or filename."""
    m = _FLAT_RUN_RE.search(str(flat_name))
    if m is None:
        return None
    return f"{m.group(1)}{m.group(2).upper()}m{m.group(3)}"


def _run_ordinal(run_id):
    """Monotonic run-month ordinal (~6 lunar runs per semester) for chronological fallback."""
    yy = int(run_id[:2])
    sem = 0 if run_id[2].upper() == "A" else 1
    mm = int(run_id[4:6])
    return yy * 12 + sem * 6 + mm


def local_flat_exists(flats_dir, flat_name):
    """Whether ``flats_dir`` already holds a valid master flat matching ``flat_name``."""
    flats_root = Path(flats_dir)
    if not flats_root.is_dir():
        return False
    flat_str = str(flat_name).strip()
    if (flats_root / flat_str).is_file() or (flats_root / f"{flat_str}.fz").is_file():
        return True
    run_id = parse_flat_run(flat_str)
    if run_id is None:
        return False
    return any(
        p.is_file() and not p.name.startswith(".")
        and (p.name.endswith(".fits.fz") or p.name.endswith(".fits"))
        for p in flats_root.glob(f"{run_id}.flat.r*.fits*")
    )


@functools.lru_cache
def cadc_r3_flats(attempts=5):
    """Query CADC TAP for valid compressed CFHT r3 master flats: {run_id: (name, url, md5)}."""
    query = (
        "SELECT o.observationID,a.uri,a.contentLength,a.contentChecksum "
        "FROM caom2.Observation AS o "
        "JOIN caom2.Plane AS p ON o.obsID=p.obsID "
        "JOIN caom2.Artifact AS a ON p.planeID=a.planeID "
        "WHERE o.collection='CFHT' "
        "AND o.observationID LIKE '%.flat.r3.40.%' "
        "AND a.uri LIKE '%.fits.fz'"
    )
    url = f"{CADC_TAP}?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY={quote(query)}"
    for attempt in range(1, attempts + 1):
        res = subprocess.run(
            ["curl", "-fsSL", "--connect-timeout", "30", "--speed-limit", "1000",
             "--speed-time", "120", url],
            capture_output=True, text=True)
        if res.returncode == 0 and res.stdout.strip():
            best = {}
            for row in csv.DictReader(io.StringIO(res.stdout)):
                m = _CADC_FLAT_OBS_RE.match((row.get("observationID") or "").strip())
                if m is None:
                    continue
                try:
                    length = int(row.get("contentLength") or 0)
                except ValueError:
                    continue
                if length < MIN_FLAT_BYTES:
                    continue
                uri = (row.get("uri") or "").strip()
                if not uri.endswith(".fits.fz"):
                    continue
                fname = uri.rsplit("/", 1)[-1]
                run_id, ver = m.group(1), int(m.group(2))
                cksum = (row.get("contentChecksum") or "").strip()
                md5 = cksum.removeprefix("md5:") if cksum.startswith("md5:") else None
                if run_id not in best or ver > best[run_id][0]:
                    best[run_id] = (ver, fname, f"{CADC_RAVEN}/{fname}", md5)
            if best:
                return {k: v[1:] for k, v in best.items()}
        print(f"[retry {attempt}] CADC TAP flat catalog: {res.stderr.strip()}", flush=True)
        time.sleep(3 * attempt)
    sys.exit("sp stage: CADC TAP did not list CFHT r3 master flats; run it again.")


def stage_flats(exposures, inputs, cert=CERT, connections=CONNECTIONS):
    """Fetch any CFHT master flats referenced by ``exposures`` into ``inputs['flats']``.

    Shared across campaigns; skips any flat already on disk without contacting CADC.
    When an exposure's exact run flat is absent or truncated in CADC (such as 19Am05),
    fetches the chronologically nearest valid run flat and links ``<FLAT>.fz`` to it.
    """
    flats_dir = inputs.get("flats")
    if not flats_dir or not exposures:
        return {}
    flats_root = Path(flats_dir)
    needed_set = set()
    refused = {}
    for e in sorted(exposures):
        exp_p = Path(inputs["exposures"]) / f"{e}p.fits.fz"
        if not exp_p.is_file():
            continue
        flat_name = exposure_flat(exp_p)
        if not flat_name:
            refused[exp_p] = "missing FLAT keyword in exposure header"
            continue
        if not local_flat_exists(flats_root, flat_name):
            needed_set.add(flat_name)
    needed = sorted(needed_set)
    if not needed:
        return refused

    catalog = cadc_r3_flats()
    to_fetch, md5s, aliases = {}, {}, []
    for flat_name in needed:
        run_id = parse_flat_run(flat_name)
        if run_id is None or not catalog:
            refused[flats_root / flat_name] = "no matching CFHT r3 master flat in CADC"
            continue
        if run_id in catalog:
            fname, url, md5 = catalog[run_id]
        else:
            target_ord = _run_ordinal(run_id)
            nearest = min(
                catalog,
                key=lambda r: (abs(_run_ordinal(r) - target_ord), -_run_ordinal(r)),
            )
            fname, url, md5 = catalog[nearest]
            alias_name = flat_name if flat_name.endswith(".fz") else f"{flat_name}.fz"
            aliases.append((flats_root / alias_name, fname))
            print(
                f"[flat fallback] {run_id} has no valid .fits.fz in CADC; "
                f"using nearest run flat {fname} as {alias_name}",
                flush=True,
            )
        dest = flats_root / fname
        to_fetch[dest] = url
        if md5:
            md5s[dest] = md5

    refused.update(fetch(to_fetch, cert, connections, md5s))
    for alias, target_name in aliases:
        target = flats_root / target_name
        if target.is_file() and not alias.is_file():
            flats_root.mkdir(parents=True, exist_ok=True)
            tmp_link = flats_root / f".{alias.name}.tmp.{os.getpid()}.{uuid.uuid4().hex[:8]}"
            try:
                tmp_link.symlink_to(target_name)
                os.replace(tmp_link, alias)
            except OSError:
                with contextlib.suppress(OSError):
                    tmp_link.unlink()
    return refused


def _md5(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "md5").hexdigest()


@functools.lru_cache
def archive_names(folder, cert, attempts=5):
    """The names of the files in a directory of the vault."""
    for attempt in range(1, attempts + 1):
        res = subprocess.run(
            ["curl", "-fsSL", "--connect-timeout", "30", "--speed-limit", "1000",
             "--speed-time", "120", "-E", str(cert), f"{LISTINGS}/{folder}?detail=min"],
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


class Refused(Exception):
    """The archive answered, and does not have the file as it should be."""


_TRANSIENT_HTTP = frozenset({401, 403, 429, 502, 503, 504})


class HTTPError(OSError):
    """The archive answered with an error that may pass."""

    def __init__(self, status):
        self.status = status
        super().__init__(f"HTTP status {status}")


async def _open(url, context, start, end):
    """Ask for bytes start to end - 1 of a URL, through its redirects.

    Returns the connection, which sends them next, and the address that answered,
    the size of the whole file and the md5 the archive states for it, or None.
    """
    md5 = None
    for _ in range(6):
        u = urlsplit(url)
        secure = u.scheme == "https"
        reader, writer = await asyncio.wait_for(asyncio.open_connection(
            u.hostname, u.port or (443 if secure else 80),
            ssl=context if secure else None, limit=1 << 20), STALL_S)
        try:
            path = (u.path or "/") + (f"?{u.query}" if u.query else "")
            writer.write(f"GET {path} HTTP/1.1\r\nHost: {u.netloc}\r\n"
                         f"Range: bytes={start}-{end - 1}\r\nUser-Agent: shapepipe\r\n"
                         "Accept-Encoding: identity\r\nConnection: close\r\n\r\n".encode())
            status, *lines = (await asyncio.wait_for(
                reader.readuntil(b"\r\n\r\n"), STALL_S)).decode("latin-1").split("\r\n")
            status = int(status.split()[1])
            fields = {k.lower(): v.strip() for k, _, v in (l.partition(":") for l in lines)}
            if fields.get("digest", "").startswith("md5="):
                md5 = base64.b64decode(fields["digest"][4:]).hex()
            if status == 206:
                return reader, writer, url, int(fields["content-range"].split("/")[1]), md5
            if status == 404:
                raise Refused("the archive does not have it")
            if status not in (301, 302, 303, 307, 308):
                raise HTTPError(status)
            url = urljoin(url, fields["location"])
        except BaseException:
            writer.close()
            raise
        writer.close()
    raise OSError("too many redirects")


def _has_end_card(block):
    """Whether a 2880-byte FITS header block holds the END keyword card."""
    return any(block[i : i + 8] == b"END     " for i in range(0, len(block), 80))


def _fits_header_info(header_bytes):
    """Return ``(data_span, extname)`` for one complete FITS header (multiple of 2880 B)."""
    kv = {}
    for i in range(0, len(header_bytes), 80):
        card = header_bytes[i : i + 80].decode("ascii", errors="ignore")
        if card[:8] == "END     ":
            break
        if card[8:10] == "= ":
            key = card[:8].strip()
            raw = card[10:].strip()
            if raw.startswith("'"):
                end = raw.find("'", 1)
                val = raw[1:end].strip() if end != -1 else raw[1:].strip()
            else:
                val = raw.split("/", 1)[0].strip()
            kv[key] = val
    try:
        bitpix = abs(int(kv["BITPIX"])) // 8
        naxis = int(kv["NAXIS"])
        prod = 0
        if naxis > 0:
            prod = 1
            for ax in range(1, naxis + 1):
                prod *= int(kv[f"NAXIS{ax}"])
        pcount = int(kv.get("PCOUNT", "0"))
        gcount = int(kv.get("GCOUNT", "1"))
    except (KeyError, ValueError) as exc:
        raise Refused(f"invalid FITS header: {exc}") from exc
    if bitpix <= 0 or naxis < 0 or prod < 0 or pcount < 0 or gcount < 0:
        raise Refused("invalid FITS header dimensions")
    dbytes = bitpix * gcount * (pcount + prod)
    return ((dbytes + 2879) // 2880) * 2880, kv.get("EXTNAME")


def _empty_image_hdu_header(extname=None):
    """One valid 2880-byte FITS header block for an empty IMAGE extension."""
    cards = [
        "XTENSION= 'IMAGE   '           / IMAGE extension",
        "BITPIX  =                    8 / array data type",
        "NAXIS   =                    0 / number of array dimensions",
        "PCOUNT  =                    0 / number of parameters",
        "GCOUNT  =                    1 / number of groups",
    ]
    if extname:
        cards.append(f"EXTNAME = '{extname[:68]:<8s}'")
    cards.append("END")
    return "".join(c.ljust(80) for c in cards).ljust(2880).encode("ascii")


class _Download:
    """One file on its way: a locked file under a temporary name, and the next
    byte wanted of each piece.

    When ``skip_hdu`` is set (0-based FITS extension index, e.g. 3 for a Subaru
    chip's variance plane), the file is read sequentially from byte 0 until that
    extension's header ends, replaced on disk by a 2880-byte empty IMAGE extension
    (preserving subsequent HDU numbers such as ``AR_HDU``), and the remaining HDUs
    are fetched directly from the archive without downloading the skipped payload.
    """

    def __init__(self, dest, url, md5, skip_hdu=None):
        self.dest, self.url, self.md5, self.skip_hdu = dest, url, md5, skip_hdu
        self.part = dest.with_name(f".part.{dest.name}")
        self.fd, self.differed, self.answer = None, False, None
        self.restart()

    def restart(self):
        self.link, self.size, self.at, self.left = self.url, None, [0], 1
        self.prefix_done = self.skip_hdu is None
        self.hdu_idx = 0
        self.next_hdu_at = 0
        self.hdr_buf = bytearray()
        self.skip_start = None
        self.skip_end = None
        self.tail_shift = 0
        self.out_size = None
        self.tail_ends = []

    def claim(self):
        """Whether the file is this process's to fetch: not on disk, and locked by
        no other. A lock ends with its process, so a dead one's part is reused."""
        self.dest.parent.mkdir(parents=True, exist_ok=True)
        fd = os.open(self.part, os.O_RDWR | os.O_CREAT, 0o664)
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            # Unless another has finished, and renamed what was opened here.
            if os.stat(self.part).st_ino == os.fstat(fd).st_ino:
                if not self.dest.is_file():
                    self.fd = fd
                    return True
                self.part.unlink()
        except (BlockingIOError, FileNotFoundError):
            pass
        os.close(fd)
        return False

    def end(self, piece):
        if self.skip_hdu is not None:
            if piece == 0:
                start = self.at[0]
                if self.skip_start is not None:
                    end = min(start + PIECE, max(self.skip_start, start) + 32768)
                else:
                    end = start + PIECE
                return end if self.size is None else min(end, self.size)
            return self.tail_ends[piece - 1]
        end = (piece + 1) * PIECE
        return end if self.size is None else min(end, self.size)

    def feed_prefix(self, block):
        """Consume bytes of the prefix stream, writing everything before ``skip_hdu``
        and parsing FITS headers until ``skip_hdu``'s extent is known."""
        pos = self.at[0]
        cursor = 0
        while cursor < len(block) and not self.prefix_done:
            if pos < self.next_hdu_at:
                take = min(len(block) - cursor, self.next_hdu_at - pos)
                os.pwrite(self.fd, block[cursor : cursor + take], pos)
                pos += take
                cursor += take
                self.at[0] = pos
                continue
            need = 2880 - (len(self.hdr_buf) % 2880)
            take = min(len(block) - cursor, need)
            piece = block[cursor : cursor + take]
            if self.hdu_idx < self.skip_hdu:
                os.pwrite(self.fd, piece, pos)
            if (len(self.hdr_buf) + take) % 2880 == 0:
                candidate = bytes(self.hdr_buf) + piece
                if _has_end_card(candidate[-2880:]):
                    dspan, extname = _fits_header_info(candidate)
                    hdu_end = pos + take + dspan
                    if hdu_end > self.size:
                        raise Refused("truncated FITS extension")
                    if self.hdu_idx == self.skip_hdu:
                        empty = _empty_image_hdu_header(extname)
                        out_size = self.skip_start + len(empty) + (self.size - hdu_end)
                        os.pwrite(self.fd, empty, self.skip_start)
                        os.ftruncate(self.fd, out_size)
                        self.skip_end = hdu_end
                        self.tail_shift = hdu_end - (self.skip_start + len(empty))
                        self.out_size = out_size
                        self.hdr_buf.clear()
                        pos += take
                        self.at[0] = pos
                        self.prefix_done = True
                        return True
                    self.hdr_buf.clear()
                    self.hdu_idx += 1
                    self.next_hdu_at = hdu_end
                    if self.hdu_idx == self.skip_hdu:
                        self.skip_start = hdu_end
                    pos += take
                    cursor += take
                    self.at[0] = pos
                    continue
            self.hdr_buf.extend(piece)
            pos += take
            cursor += take
            self.at[0] = pos
        return self.prefix_done

    def queue_tail(self):
        """Prepare tail pieces after ``skip_hdu`` and return their piece indices."""
        if self.skip_end >= self.size:
            self.left = 0
            self.tail_ends = []
            return []
        starts = list(range(self.skip_end, self.size, PIECE))
        self.tail_ends = [min(s + PIECE, self.size) for s in starts]
        self.at = [self.at[0], *starts]
        self.left = len(starts)
        return list(range(1, len(starts) + 1))

    def md5sum(self):
        # Through the locked descriptor: closing another one would end the lock.
        h, pos = hashlib.md5(), 0
        while block := os.pread(self.fd, 1 << 24, pos):
            h.update(block)
            pos += len(block)
        return h.hexdigest()

    def finish(self):
        """Whether the file is intact. Then it is written out and gets its name."""
        if self.skip_hdu is None:
            if self.md5sum() != self.md5:
                return False
        else:
            if os.fstat(self.fd).st_size != self.out_size:
                return False
            if self.skip_end < self.size:
                if os.pread(self.fd, 9, self.skip_start + 2880) != b"XTENSION=":
                    return False
        os.fsync(self.fd)
        os.replace(self.part, self.dest)
        self.close()
        return True

    def drop(self):
        self.part.unlink(missing_ok=True)
        self.close()

    def close(self):
        os.close(self.fd)
        self.fd = None


async def _fetch_round(files, cert, connections, md5s, refused, skip_hdu=None):
    """Fetch those of {path: URL} that no other process is fetching. Returns how
    many files came, and adds {path: reason} of those the archive refuses."""
    loop = asyncio.get_running_loop()
    # Host names, and files that are whole, off the thread that reads the connections:
    # a busy shared disk takes minutes to write one out.
    loop.set_default_executor(concurrent.futures.ThreadPoolExecutor(2))
    finishing = concurrent.futures.ThreadPoolExecutor(4)
    public = ssl.create_default_context()
    vault = ssl.create_default_context()
    if any(u.startswith("https://") and u.startswith((VAULT, CADC_RAVEN)) for u in files.values()):
        vault.load_cert_chain(cert)
    downloads = [_Download(dest, url, md5s.get(dest), skip_hdu=skip_hdu)
                 for dest, url in files.items()]
    # Pieces wanted, those of the first files first.
    queue = asyncio.PriorityQueue()
    for n in range(len(downloads)):
        queue.put_nowait((n, 0))
    t0 = heard = time.time()
    came = nbytes = 0

    async def fetch_piece(n, k):
        nonlocal heard, came, nbytes
        d = downloads[n]
        if d.dest in refused or (d.fd is None and (d.dest.is_file() or not d.claim())):
            return
        if d.skip_hdu is not None and k == 0:
            if not d.prefix_done:
                req_start, req_end = d.at[0], d.end(0)
                reader, writer, link, size, _ = await _open(
                    d.link, vault if d.url.startswith((VAULT, CADC_RAVEN)) else public,
                    req_start, req_end)
                d.link, d.answer = link, None
                try:
                    if d.size is None:
                        d.size = size
                    req_end = min(req_end, d.size)
                    while d.at[0] < req_end and not d.prefix_done:
                        block = await asyncio.wait_for(reader.readexactly(
                            min(BLOCK, req_end - d.at[0])), STALL_S)
                        d.feed_prefix(block)
                        nbytes += len(block)
                        heard = time.time()
                finally:
                    writer.close()
                if not d.prefix_done:
                    if d.at[0] >= d.size:
                        raise Refused(f"FITS file has fewer than {d.skip_hdu + 1} HDUs")
                    queue.put_nowait((n, 0))
                    return
                for i in d.queue_tail():
                    queue.put_nowait((n, i))
            if d.left:
                return
        else:
            if d.size is None or d.at[k] < d.end(k):
                reader, writer, link, size, md5 = await _open(
                    d.link, vault if d.url.startswith((VAULT, CADC_RAVEN)) else public,
                    d.at[k], d.end(k))
                d.link, d.answer = link, None
                try:
                    if d.size is None:
                        md5 = d.md5 or md5
                        if not md5:
                            raise Refused("the archive states no checksum")
                        os.ftruncate(d.fd, size)
                        d.size, d.md5 = size, md5
                        d.left = max(1, -(-size // PIECE))
                        d.at = [i * PIECE for i in range(d.left)]
                        for i in range(1, d.left):
                            queue.put_nowait((n, i))
                    while d.at[k] < d.end(k):
                        block = await asyncio.wait_for(reader.readexactly(
                            min(BLOCK, d.end(k) - d.at[k])), STALL_S)
                        os.pwrite(d.fd, block, d.at[k] - d.tail_shift)
                        d.at[k] += len(block)
                        nbytes += len(block)
                        heard = time.time()
                finally:
                    writer.close()
                d.left -= 1
            if d.left:
                return
        if await loop.run_in_executor(finishing, d.finish):
            came += 1
            heard = time.time()
        elif d.differed:
            raise Refused(f"its md5 is not {d.md5}" if d.skip_hdu is None
                          else "truncated or misaligned FITS after skipped HDU")
        else:
            d.differed = True
            d.restart()
            queue.put_nowait((n, 0))

    async def work():
        while True:
            n, k = await queue.get()
            d = downloads[n]
            try:
                await fetch_piece(n, k)
            except Refused as e:
                refused[d.dest] = str(e)
                print(f"[refused] {d.dest.name}: {e}", flush=True)
            except (OSError, EOFError, asyncio.TimeoutError) as e:
                # The next connection goes on where this one stopped, through the
                # redirects again: the address they gave may have expired.
                if d.dest not in refused:
                    print(f"[retry] {d.dest.name}: {str(e) or type(e).__name__}", flush=True)
                    d.link = d.url
                    d.answer = (str(e) if isinstance(e, HTTPError)
                                and e.status not in _TRANSIENT_HTTP else None)
                    await asyncio.sleep(3)
                    queue.put_nowait((n, k))
            finally:
                queue.task_done()

    workers = [asyncio.create_task(work()) for _ in range(connections)]
    finished = asyncio.create_task(queue.join())
    try:
        while not finished.done():
            done, _ = await asyncio.wait([finished, *workers], timeout=30,
                                         return_when=asyncio.FIRST_COMPLETED)
            for task in done:
                task.result()
            dt = time.time() - t0
            if nbytes:
                print(f"[fetch] {came} of {len(files)} files, {nbytes / 1e9:.1f} GB in "
                      f"{dt:.0f} s, {nbytes / dt / 1e6:.0f} MB/s", flush=True)
            if time.time() - heard > SILENCE_S:
                # Files it goes on answering for with an error stop no other shard,
                # except archive-wide outages where nothing has come in this round.
                pending = [d for d in downloads if d.dest not in refused]
                failing = {d.dest: d.answer for d in pending if d.answer}
                if failing and (came > 0 or len(failing) < min(len(pending), connections)):
                    refused.update(failing)
                    break
                sys.exit(f"sp: nothing came from the archive for {SILENCE_S} s. Run it "
                         "again: it fetches only what is missing.")
    finally:
        for task in (finished, *workers):
            task.cancel()
        await asyncio.gather(finished, *workers, return_exceptions=True)
        finishing.shutdown()
        for d in downloads:
            if d.fd is not None:
                d.drop()
    return came


def fetch(files, cert, connections=CONNECTIONS, md5s=None, skip_hdu=None):
    """Fetch {path: URL}, the first files first; files on disk are kept.

    Each must have its md5 in `md5s`, or the one the vault states (unless `skip_hdu`
    omits a FITS extension, replacing it with an empty IMAGE extension). A file that
    another process is fetching is waited for. Returns {path: reason} of the files
    the archive does not have as they should be; they stop no other.
    """
    refused = {}
    while missing := {p: u for p, u in files.items()
                      if p not in refused and not p.is_file()}:
        if not asyncio.run(_fetch_round(missing, cert, connections, md5s or {}, refused,
                                        skip_hdu=skip_hdu)):
            time.sleep(5)
    return refused


def exposures_of(tiles, inputs, cert):
    """{tile: its exposures}, from the header of its r image, on disk or in the
    archive, whose first bytes hold it."""
    images = {t: next(iter(r_image(t, inputs).items())) for t in tiles}

    async def ask(url, context, slots):
        for attempt in range(20):
            try:
                async with slots:
                    reader, writer, *_ = await _open(url, context, 0, 20 * 2880)
                    try:
                        head = await asyncio.wait_for(
                            reader.readexactly(20 * 2880), STALL_S)
                        return header_exposures(io.BytesIO(head), url)
                    finally:
                        writer.close()
            except (OSError, EOFError, asyncio.TimeoutError) as e:
                error = e
                await asyncio.sleep(3 * attempt)
        raise error

    async def ask_all(urls):
        context = ssl.create_default_context()
        if urlsplit(VAULT).scheme == "https":
            context.load_cert_chain(cert)
        slots = asyncio.Semaphore(50)
        return await asyncio.gather(*(ask(u, context, slots) for u in urls))

    away = [t for t, (path, _) in images.items()
            if not r_exposures_path(t, inputs).is_file() and not path.is_file()]
    found = dict(zip(away, asyncio.run(ask_all([images[t][1] for t in away]))))
    out = {}
    for t in tiles:
        if t in found:
            out[t] = found[t]
        elif (exp_list := r_exposures_path(t, inputs)).is_file():
            out[t] = _read_r_exposures(exp_list)
        else:
            out[t] = exposure_ids(images[t][0])
    return out


def check_certificate(cert):
    """Stop unless the proxy certificate is valid for six more hours."""
    if subprocess.run(["openssl", "x509", "-in", str(cert), "-noout", "-checkend", "21600"],
                      capture_output=True).returncode:
        sys.exit(f"sp stage: {cert} is missing or expires within six hours. Make "
                 "one with `uvx --from cadcutils cadc-get-cert -u <CADC user>`.")


def check_shared(shared):
    """Stop if a file all tiles read is on disk in another version."""
    # The size first: it spares reading a file that differs in it.
    other = [f.dest for f in shared if f.dest.is_file()
             and (f.dest.stat().st_size != f.size or _md5(f.dest) != f.md5)]
    if other:
        sys.exit("sp stage: these files are not the version this run reads:\n  "
                 + "\n  ".join(map(str, other))
                 + "\nMove them away, or name another directory, and run it again.")


def bands_of(tiles, cfg, cert=CERT):
    """{tile: its bands} from the archive's listings and held directories.

    Each tile gets every band named by `cfg["photometry"]["bands"]` (or its
    explicit entry in `cfg["tile_list"]`, when present) whose files all exist
    on disk or in the archive, in canonical `BANDS` order. When `photometry.bands`
    is unset, each tile with `r` maps to `""`. Tiles lacking `r` are omitted.
    """
    tiles = list(tiles)
    if not tiles:
        return {}
    tile_list = cfg.get("tile_list")
    explicit = (tile_universe.read_tile_bands(tile_list)
                if tile_list and Path(tile_list).is_file() else {})
    if cfg.get("input_type", "data") != "data":
        default = ",".join(run_config.photometry_bands(cfg))
        return {
            t: (",".join(run_config.parse_bands(explicit[t]))
                if explicit.get(t) else default)
            for t in tiles
        }
    inputs = cfg["inputs"]
    tiles_dir = inputs["tiles"]
    held = [tiles_dir, *held_dirs(inputs)]
    cfg_candidates = run_config.candidate_bands(cfg)
    band_dirs = (cfg.get("photometry") or {}).get("band_dirs") or [tiles_dir]
    fetch_other = (band_dirs == [tiles_dir])

    wanted = {}
    for t in tiles:
        if not cfg_candidates:
            wanted[t] = []
        elif explicit.get(t):
            eb = set(run_config.parse_bands(explicit[t])) & set(cfg_candidates)
            wanted[t] = [b for b in run_config.BANDS if b in eb]
        else:
            wanted[t] = list(cfg_candidates)

    def on_disk(name, dirs):
        return any((Path(d) / name).is_file() for d in dirs)

    away = {}
    per_tile_band = {}
    local_ok = {}
    for t in tiles:
        for b in dict.fromkeys(("r", *wanted[t])):
            if b == "r" and on_disk(r_exposures_path(t, inputs).name, held):
                local_ok[(t, "r")] = True
                continue
            files = _band_files(t, b, tiles_dir)
            if b != "r" and not fetch_other:
                local_ok[(t, b)] = all(on_disk(p.name, band_dirs) for p in files)
                continue
            per_tile_band[(t, b)] = set(files)
            for dest, url in files.items():
                if not on_disk(dest.name, held):
                    away[dest] = url

    absent = set()
    if away:
        check_certificate(cert)
        absent = set(absent_from_archive(away, cert))

    def has_band(t, b):
        if (t, b) in local_ok:
            return local_ok[(t, b)]
        return not (absent & per_tile_band[(t, b)])

    out = {}
    for t in tiles:
        if not has_band(t, "r"):
            continue
        out[t] = ",".join(b for b in wanted[t] if has_band(t, b))
    return out


def stage(bands, inputs, cert=CERT, connections=CONNECTIONS, shared=(),
          held=(), exposure_list=None):
    """Fetch the images of tiles, {tile: its bands}, in their order.

    A file that one of the directories `held` has is linked instead. The exposures
    are written to `exposure_list` before anything is fetched. A file that does not
    come stops no other; those are named at the end.
    """
    check_certificate(cert)

    def link(dests):
        for dest in dests:
            source = next((p for d in held if (p := Path(d) / dest.name).is_file()), None)
            if source and not dest.is_file():
                dest.parent.mkdir(parents=True, exist_ok=True)
                with contextlib.suppress(FileExistsError):
                    dest.symlink_to(source)

    tiles = list(bands)
    link(r_exposures_path(t, inputs) for t in tiles)
    try:
        exposures = exposures_of(tiles, inputs, cert)
    except Refused as e:
        print(f"sp stage: could not read exposures from the archive: {e}", file=sys.stderr)
        sys.exit(REFUSED)
    for t in tiles:
        dest = r_exposures_path(t, inputs)
        if not dest.is_file():
            dest.parent.mkdir(parents=True, exist_ok=True)
            part = dest.with_name(f".part.{dest.name}.{uuid.uuid4().hex}")
            part.write_text("".join(f"{e}p\n" for e in sorted(exposures[t])))
            part.replace(dest)
    if exposure_list:
        part = exposure_list.with_name(f".part.{exposure_list.name}")
        part.write_text("".join(
            f"{e}\n" for e in sorted({e for es in exposures.values() for e in es})))
        part.replace(exposure_list)
    files = {f.dest: f.url for f in shared}
    for t in tiles:
        files.update(tile_files(t, inputs, bands[t]))
        for e in sorted(exposures[t]):
            files.update((path, f"{VAULT}/{folder}/{path.name}") for path, (_, folder)
                         in zip(exp_paths(e, inputs), EXP_FILES))
    link(files)
    refused = fetch(files, cert, connections, {f.dest: f.md5 for f in shared})
    staged_exps = sorted({e for es in exposures.values() for e in es})
    refused.update(stage_flats(staged_exps, inputs, cert, connections))
    if refused:
        print("sp stage: these files did not come: "
              + ", ".join(sorted(p.name for p in refused))
              + ". Run it again: it fetches only what is missing.", file=sys.stderr)
        sys.exit(REFUSED)
    if tiles:
        print(f"[stage] complete: {len(tiles)} tiles, "
              f"{len({e for es in exposures.values() for e in es})} exposures")
