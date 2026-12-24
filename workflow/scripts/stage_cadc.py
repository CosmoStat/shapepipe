#!/usr/bin/env python3
"""Fetch a campaign's DR6 inputs from the CADC vault for `retrieve: symlink`.

`sp stage` and `sp stream` (shards.py) call `stage` on a node with internet. It
fetches every tile it is given (image and weight in r and in each of the bands
measured into `inputs.tiles`, and under `tile_detection: unions_catalogue` the
UNIONS catalogue and segmentation map into `inputs.catalogues`) and the exposures
the tile was stacked from (image, weight, flag) into `inputs.exposures`. The
HISTORY cards of the r coadd's header name them, which come from the archive
without the image. Files come shard by shard, so that the first shards can run
while the rest stage. A run that masks Gaia stars itself (run_config.fetches_gaia)
also gets the stars around each tile, and one that chooses or colours its PSF
stars with Gaia (run_config.fetches_exposure_gaia) those around each exposure,
from ESA's Gaia archive into `inputs.gaia` where it is set, for compute nodes that
cannot reach the archive; `sp submit` fetches those still missing. The files all
tiles read (`shared_files`) come first, each checked against the md5 held here:
the UNIONS sky masks, into `inputs.masks`, and into `inputs.aux` the dust map from
Zenodo (for photometry) and the photo-z weights from GitHub Releases (for photo-z).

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
the workflow, read here without astropy: `sp submit` imports this module on
the host to decide which shards are staged.
"""

import asyncio
import base64
import concurrent.futures
import contextlib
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
from pathlib import Path
from typing import NamedTuple
from urllib.parse import urljoin, urlsplit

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
# E(B-V) of Schlegel, Finkbeiner & Davis (1998) as a HEALPix map (NSIDE 2048),
# from Chiang (2023), Zenodo record 8207175: address, size and md5.
DUST_MAP = ("https://zenodo.org/api/records/8207175/files/sfd_ebv.fits/content",
            201335040, "37b0464c01a692a86f1714564f011432")
# Photo-z weights trained on ShapePipe's own five-band photometry and public
# spectroscopic redshifts (`shapepipe.modules.frostz_package.train`): version,
# address, size and md5.
FROSTZ_BUNDLE_VERSION = "frostz-weights-v1"
FROSTZ_BUNDLE = (
    "https://github.com/CosmoStat/shapepipe/releases/download/"
    f"{FROSTZ_BUNDLE_VERSION}/{run_config.FROSTZ_BUNDLE}",
    2796811,
    "b28e298096e485acbce8f2a482b6e13b",
)


class SharedFile(NamedTuple):
    """A file all tiles read, of known size and md5, in the vault or on a public
    server."""

    dest: Path
    url: str
    size: int
    md5: str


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
    bundle = _in_aux(cfg, run_config.FROSTZ_BUNDLE)
    if _frostz_bundle(cfg) == bundle:
        files.append(SharedFile(bundle, *FROSTZ_BUNDLE))
    return files


def _dust_map(cfg):
    """The dust map the run's photometry reads, or None."""
    path = cfg["tractor_photometry"] and cfg["tractor"].get("dust_map")
    return Path(path) if path else None


def _frostz_bundle(cfg):
    """The photo-z weights the run reads, or None."""
    path = cfg["frostz_photoz"] and cfg["frostz"].get("bundle")
    return Path(path) if path else None


def missing_by_hand(cfg):
    """One line for each file that is not on disk and that `sp stage` does not
    fetch: what it is and where to get it."""
    lines = []
    dust = _dust_map(cfg)
    if dust and dust not in (f.dest for f in shared_files(cfg)) and not dust.is_file():
        lines.append(f"tractor.dust_map: {dust} does not exist. Leave the key out to use "
                     "the map `sp stage` fetches.")
    bundle = _frostz_bundle(cfg)
    if bundle and bundle not in (f.dest for f in shared_files(cfg)) and not bundle.is_file():
        lines.append(
            f"frostz.bundle: {bundle} does not exist. Leave the key out to use "
            "the weights `sp stage` fetches, or train new ones with "
            "`python -m shapepipe.modules.frostz_package.train`.")
    selection, binaries = cfg.get("psf_star_selection"), cfg.get("gaia_binary_cat")
    if (selection in run_config.GAIA_DR4_SELECTIONS and binaries
            and not Path(binaries).is_file()):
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
    """{path on disk: URL} of a tile's r image alone."""
    return dict([next(iter(tile_files(tile, inputs, include_catalogues=False).items()))])


def tile_exposures(tiles, inputs):
    """The exposures of tiles whose r images are on disk."""
    return sorted({e for t in tiles for image in r_image(t, inputs)
                   for e in exposure_ids(image)})


def staged(tiles, inputs, bands=("r",), include_catalogues=True):
    """True when every survey file of the tiles and of their exposures is on disk."""
    exps = set()
    for t in tiles:
        paths = list(tile_files(t, inputs, bands, include_catalogues))
        if not all(p.is_file() for p in paths):
            return False
        exps.update(exposure_ids(paths[0]))
    return all(p.is_file() for e in exps for p in exp_paths(e, inputs))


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


class HTTPError(OSError):
    """The archive answered with an error that may pass."""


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
                raise HTTPError(f"HTTP status {status}")
            url = urljoin(url, fields["location"])
        except BaseException:
            writer.close()
            raise
        writer.close()
    raise OSError("too many redirects")


class _Download:
    """One file on its way: a locked file under a temporary name, and the next
    byte wanted of each piece."""

    def __init__(self, dest, url, md5):
        self.dest, self.url, self.md5 = dest, url, md5
        self.part = dest.with_name(f".part.{dest.name}")
        self.fd, self.differed, self.answer = None, False, None
        self.restart()

    def restart(self):
        self.link, self.size, self.at, self.left = self.url, None, [0], 1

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
        end = (piece + 1) * PIECE
        return end if self.size is None else min(end, self.size)

    def md5sum(self):
        # Through the locked descriptor: closing another one would end the lock.
        h, pos = hashlib.md5(), 0
        while block := os.pread(self.fd, 1 << 24, pos):
            h.update(block)
            pos += len(block)
        return h.hexdigest()

    def finish(self):
        """Whether the file has its md5. Then it is written out and gets its name."""
        if self.md5sum() != self.md5:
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


async def _fetch_round(files, cert, connections, md5s, refused):
    """Fetch those of {path: URL} that no other process is fetching. Returns how
    many files came, and adds {path: reason} of those the archive refuses."""
    loop = asyncio.get_running_loop()
    # Host names, and files that are whole, off the thread that reads the connections:
    # a busy shared disk takes minutes to write one out.
    loop.set_default_executor(concurrent.futures.ThreadPoolExecutor(2))
    finishing = concurrent.futures.ThreadPoolExecutor(4)
    public = ssl.create_default_context()
    vault = ssl.create_default_context()
    if urlsplit(VAULT).scheme == "https":
        vault.load_cert_chain(cert)
    downloads = [_Download(dest, url, md5s.get(dest)) for dest, url in files.items()]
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
        reader, writer, link, size, md5 = await _open(
            d.link, vault if d.url.startswith(VAULT) else public, d.at[k], d.end(k))
        d.link, d.answer = link, None
        try:
            if d.size is None:
                d.size, d.md5 = size, d.md5 or md5
                if not d.md5:
                    raise Refused("the archive states no checksum")
                os.ftruncate(d.fd, size)
                d.left = max(1, -(-size // PIECE))
                d.at = [i * PIECE for i in range(d.left)]
                for i in range(1, d.left):
                    queue.put_nowait((n, i))
            while d.at[k] < d.end(k):
                block = await asyncio.wait_for(reader.readexactly(
                    min(BLOCK, d.end(k) - d.at[k])), STALL_S)
                os.pwrite(d.fd, block, d.at[k])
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
            raise Refused(f"its md5 is not {d.md5}")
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
                    d.answer = str(e) if isinstance(e, HTTPError) else None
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
                # Files it goes on answering for with an error stop no other shard.
                if failing := {d.dest: d.answer for d in downloads
                               if d.answer and d.dest not in refused}:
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


def fetch(files, cert, connections=CONNECTIONS, md5s=None):
    """Fetch {path: URL}, the first files first; files on disk are kept.

    Each must have its md5 in `md5s`, or the one the vault states. A file that
    another process is fetching is waited for. Returns {path: reason} of the files
    the archive does not have as they should be; they stop no other.
    """
    refused = {}
    while missing := {p: u for p, u in files.items()
                      if p not in refused and not p.is_file()}:
        if not asyncio.run(_fetch_round(missing, cert, connections, md5s or {}, refused)):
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

    away = [t for t, (path, _) in images.items() if not path.is_file()]
    found = dict(zip(away, asyncio.run(ask_all([images[t][1] for t in away]))))
    return {t: found[t] if t in found else exposure_ids(images[t][0]) for t in tiles}


def check_certificate(cert):
    """Stop unless the proxy certificate is valid for six more hours."""
    if subprocess.run(["openssl", "x509", "-in", str(cert), "-noout", "-checkend", "21600"],
                      capture_output=True).returncode:
        sys.exit(f"sp stage: {cert} is missing or expires within six hours. Make a new "
                 "CADC certificate with `cadc-get-cert -u <CADC user>`.")


def check_shared(shared):
    """Stop if a file all tiles read is on disk in another version."""
    # The size first: it spares reading a file that differs in it.
    other = [f.dest for f in shared if f.dest.is_file()
             and (f.dest.stat().st_size != f.size or _md5(f.dest) != f.md5)]
    if other:
        sys.exit("sp stage: these files are not the version this run reads:\n  "
                 + "\n  ".join(map(str, other))
                 + "\nMove them away, or name another directory, and run it again.")


def check_archive(blocks, inputs, cert, include_catalogues=True):
    """Stop, before anything is fetched, if the archive lacks a file of a tile."""
    absent = absent_from_archive(
        {dest: url for tiles, bands in blocks for t in tiles
         for dest, url in tile_files(t, inputs, bands, include_catalogues).items()}, cert)
    if absent:
        sys.exit("sp stage: the archive does not have\n  "
                 + "\n  ".join(p.name for p in absent)
                 + "\nNot every tile was observed in every band. Drop these tiles from"
                 " the tile list, or list fewer bands (tractor.bands).")


def stage(blocks, inputs, cert=CERT, connections=CONNECTIONS, shared=(),
          include_catalogues=True, gaia=False, exposure_gaia=False, held=(),
          exposure_list=None):
    """Fetch the images of blocks of tiles, [(tiles, bands), ...], in their order.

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

    tiles = [t for block, _ in blocks for t in block]
    link(p for t in tiles for p in r_image(t, inputs))
    exposures = exposures_of(tiles, inputs, cert)
    if exposure_list:
        part = exposure_list.with_name(f".part.{exposure_list.name}")
        part.write_text("".join(
            f"{e}\n" for e in sorted({e for es in exposures.values() for e in es})))
        part.replace(exposure_list)
    files = {f.dest: f.url for f in shared}
    for block, bands in blocks:
        for t in block:
            files.update(tile_files(t, inputs, bands, include_catalogues))
        for e in sorted({e for t in block for e in exposures[t]}):
            files.update((path, f"{VAULT}/{folder}/{path.name}") for path, (_, folder)
                         in zip(exp_paths(e, inputs), EXP_FILES))
    link(files)
    refused = fetch(files, cert, connections, {f.dest: f.md5 for f in shared})
    if refused:
        print("sp stage: these files did not come: "
              + ", ".join(sorted(p.name for p in refused))
              + ". Run it again: it fetches only what is missing.", file=sys.stderr)
        sys.exit(REFUSED)
    if gaia:
        fetch_gaia_stars(tiles, inputs)
    if exposure_gaia:
        fetch_gaia_stars(sorted({e for es in exposures.values() for e in es}), inputs)
    if tiles:
        print(f"[stage] complete: {len(tiles)} tiles, "
              f"{len({e for es in exposures.values() for e in es})} exposures")
