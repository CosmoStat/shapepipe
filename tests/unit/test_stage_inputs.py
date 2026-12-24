"""`sp stage` (workflow/scripts/stage_cadc.py) against a local HTTP server that
answers as the archive does: a checksum header, byte ranges, 404s and listings."""

import base64
import hashlib
import http.server
import importlib.util
import re
import sys
import threading
from pathlib import Path

import pytest
import yaml

from shapepipe.modules.tractor_package.constants import BANDS
from shapepipe.modules.tractor_package.tile import find_band_files

SCRIPTS = Path(__file__).resolve().parents[2] / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS))


def _load(name):
    spec = importlib.util.spec_from_file_location(f"_{name}", SCRIPTS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


stage_cadc = _load("stage_cadc")
run_config = _load("run_config")


@pytest.fixture
def archive(monkeypatch):
    """The served files, {path: content}; `sent` holds other content to send in
    place of a file's, `asked` the paths of the downloads, and `cut` the bytes
    after which it drops a connection; `listed` holds the directories listed."""
    files, sent, asked, listed = {}, {}, [], []

    class Handler(http.server.BaseHTTPRequestHandler):
        def _reply(self, body):
            data = files.get(self.path)
            if data is None:
                self.send_error(404)
                return
            out, status = sent.get(self.path, data), 200
            if self.headers.get("Range"):
                a, b = self.headers["Range"].removeprefix("bytes=").split("-")
                out, status = out[int(a):int(b) + 1], 206
            self.send_response(status)
            md5 = base64.b64encode(hashlib.md5(data).digest()).decode()
            self.send_header("digest", f"md5={md5}")
            self.send_header("Content-Length", str(len(out)))
            self.end_headers()
            if body:
                asked.append(self.path)
                self.wfile.write(out[:server.cut])

        def do_HEAD(self):
            self._reply(False)

        def do_GET(self):
            if self.path.startswith("/nodes/"):
                self._list(self.path.removeprefix("/nodes").removesuffix("?detail=min"))
            else:
                self._reply(True)

        def _list(self, folder):
            """The directory itself, then its files, as the vault writes them."""
            listed.append(folder)
            root = "vos://cadc.nrc.ca~vault/cfis"
            names = [p for p in files if p.rsplit("/", 1)[0] == folder]
            self.send_response(200)
            self.end_headers()
            self.wfile.write("\n".join(
                [f'<vos:node xmlns:vos="v" uri="{root}{folder}">',
                 *(f'<vos:node uri="{root}{p}" xsi:type="vos:DataNode">' for p in names)]
            ).encode())

        def log_message(self, *args):
            pass

    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    monkeypatch.setattr(stage_cadc, "VAULT", f"http://127.0.0.1:{server.server_port}")
    monkeypatch.setattr(stage_cadc, "check_certificate", lambda cert: None)
    monkeypatch.setattr(stage_cadc.time, "sleep", lambda s: None)
    monkeypatch.setattr(stage_cadc, "LISTINGS", f"{stage_cadc.VAULT}/nodes")
    server.files, server.sent, server.asked, server.cut = files, sent, asked, None
    server.listed = listed
    yield server
    server.shutdown()
    server.server_close()


def _tile_header(*exposures):
    """The start of a tile image whose HISTORY names its exposures."""
    cards = [f"HISTORY   {e}p.fits" for e in exposures] + ["END"]
    return "".join(c.ljust(80) for c in cards).ljust(2880).encode()


def _serve_tile(archive, tile, bands, exposure="2113873"):
    inputs = {"tiles": "t", "exposures": "e"}
    for url in stage_cadc.tile_files(tile, inputs, bands, False).values():
        path = url.removeprefix(stage_cadc.VAULT)
        archive.files[path] = (_tile_header(exposure) if path.endswith(".r.fits")
                               else path.encode())
    for suffix, folder in stage_cadc.EXP_FILES:
        archive.files[f"/{folder}/{exposure}p{suffix}"] = suffix.encode()


@pytest.mark.parametrize("tile", ["254.289", "52.336"])
def test_every_band_is_staged_under_the_name_photometry_reads(
        tmp_path, archive, tile):
    """Image and weight of all six bands; the archive pads the numbers of a tile
    in some bands only."""
    tile = "{:03d}.{:03d}".format(*map(int, tile.split(".")))
    _serve_tile(archive, tile, BANDS)
    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures")}
    stage_cadc.stage([tile], inputs, "cert", 4, include_catalogues=False, bands=BANDS)
    for band in BANDS:
        image, weight, kind = find_band_files(tile, band, [inputs["tiles"]])
        assert (weight is None) is (kind == "hsc") is (band in ("g", "z"))
        assert image.read_bytes()
    assert (tmp_path / "exposures/2113873p.flag.fits.fz").is_file()
    assert stage_cadc.staged([tile], inputs, BANDS, include_catalogues=False)

    (image, _, _) = find_band_files(tile, "z", [inputs["tiles"]])
    image.unlink()
    assert not stage_cadc.staged([tile], inputs, BANDS, include_catalogues=False)
    assert stage_cadc.staged([tile], inputs, ("r",), include_catalogues=False)
    archive.asked.clear()
    stage_cadc.stage([tile], inputs, "cert", 4, include_catalogues=False, bands=BANDS)
    assert [Path(p).name for p in archive.asked] == [image.name]


def test_the_archives_names_of_known_tiles():
    """As the archive lists them, 23 Dec 2026."""
    names = {b: [u.removeprefix(stage_cadc.VAULT + "/") for u in
                 stage_cadc.tile_files("052.336", {"tiles": "t"}, (b,), False).values()]
             for b in BANDS}
    r = ["tiles_DR6/CFIS.052.336.r.fits", "tiles_DR6/CFIS.052.336.r.weight.fits.fz"]
    assert names.pop("r") == r
    assert names == {
        "u": r + ["tiles_DR6/CFIS.052.336.u.fits",
                  "tiles_DR6/CFIS.052.336.u.weight.fits.fz"],
        "g": r + ["whigs/stack_images_CFIS_scheme/calexp-CFIS_52_336.fits"],
        "i": r + ["panstarrs/DR4gold/resamp/PSS.DR4gold.052.336.i.fits",
                  "panstarrs/DR4gold/resamp/PSS.DR4gold.052.336.i.weight.fits"],
        "z": r + ["wishes_1/coadd_gold/WISHES.52.336.z.fits"],
        "z2": r + ["panstarrs/DR4gold/resamp/PSS.DR4gold.052.336.z.fits",
                   "panstarrs/DR4gold/resamp/PSS.DR4gold.052.336.z.weight.fits"]}
    assert run_config.BANDS == tuple(BANDS)


def test_a_band_the_archive_lacks_stops_the_stage_before_any_download(
        tmp_path, archive):
    bands = ("u", "r", "z")
    for tile in ("254.289", "255.289"):
        _serve_tile(archive, tile, bands)
    del archive.files["/wishes_1/coadd_gold/WISHES.255.289.z.fits"]
    archive.files["/wishes_1/coadd_gold/WISHES.255.288.z.fits"] = b"another tile"
    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures")}
    with pytest.raises(SystemExit, match=r"WISHES\.255\.289\.z\.fits\n.*fewer bands"):
        stage_cadc.stage(["254.289", "255.289"], inputs, "cert", 4,
                         include_catalogues=False, bands=bands)
    assert not archive.asked
    # One listing per directory, not one request per file.
    assert archive.listed == ["/tiles_DR6", "/wishes_1/coadd_gold"]


def test_a_missing_certificate_is_named(tmp_path):
    """Before anything else, with the command that makes one."""
    with pytest.raises(SystemExit, match="none.pem is missing.*cadc-get-cert"):
        stage_cadc.stage(["254.289"], {}, tmp_path / "none.pem", 1)


def test_a_file_that_does_not_come_stops_no_other(tmp_path, archive):
    """The stage ends by naming it, and the next one fetches it alone."""
    for tile in ("254.289", "255.289"):
        _serve_tile(archive, tile, ("r",))
    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures")}

    def stage():
        stage_cadc.stage(["254.289", "255.289"], inputs, "cert", 2, group=1,
                         include_catalogues=False)

    weight = "/tiles_DR6/CFIS.254.289.r.weight.fits.fz"
    archive.sent[weight] = b"?"
    with pytest.raises(SystemExit, match="did not come: CFIS.254.289.r.weight.fits.fz"):
        stage()
    assert stage_cadc.staged(["255.289"], inputs, include_catalogues=False)
    archive.sent.clear()
    archive.asked.clear()
    stage()
    assert archive.asked == [weight]


def test_an_empty_listing_is_no_answer(tmp_path, archive):
    """Not a proof that the archive has none of the files."""
    with pytest.raises(SystemExit, match="did not list tiles_DR6"):
        stage_cadc.absent_from_archive(
            {tmp_path / "f": f"{stage_cadc.VAULT}/tiles_DR6/f"}, "cert")


@pytest.mark.parametrize("ranges", [1, 4])
def test_a_file_that_differs_from_the_archives_checksum_is_not_kept(
        tmp_path, archive, ranges):
    data = bytes(range(256)) * 40
    archive.files["/f"], archive.sent["/f"] = data, data[:-1] + b"?"
    url, dest = f"{stage_cadc.VAULT}/f", tmp_path / "in" / "f"
    with pytest.raises(RuntimeError, match="failed to fetch"):
        stage_cadc.fetch(url, dest, "cert", attempts=2, ranges=ranges, min_ranged=1000)
    assert not list(dest.parent.iterdir())
    archive.sent.clear()
    stage_cadc.fetch(url, dest, "cert", ranges=ranges, min_ranged=1000)
    assert dest.read_bytes() == data


@pytest.mark.parametrize("ranges", [1, 4])
def test_a_cut_connection_goes_on_where_it_stopped(tmp_path, archive, ranges):
    data = bytes(range(256)) * 40
    archive.files["/f"], archive.cut = data, 1000
    dest = tmp_path / "in" / "f"
    stage_cadc.fetch(f"{stage_cadc.VAULT}/f", dest, "cert", attempts=1, ranges=ranges,
                     min_ranged=5000)
    assert dest.read_bytes() == data
    assert len(archive.asked) <= 12
    assert list(dest.parent.iterdir()) == [dest]

    dest.unlink()
    archive.cut = 0
    with pytest.raises(RuntimeError, match="0 of .* bytes came"):
        stage_cadc.fetch(f"{stage_cadc.VAULT}/f", dest, "cert", attempts=1, ranges=ranges,
                         min_ranged=5000)
    assert not list(dest.parent.iterdir())


def _data_config(tmp_path, **config):
    """A data run whose inputs are under tmp_path."""
    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures", "masks", "aux")}
    return run_config.apply_defaults(
        {"run": "r", "machine": "m", "tile_detection": "sextractor",
         "inputs": inputs, **config})


@pytest.fixture
def small_masks(archive, monkeypatch):
    """Two small masks in the archive, pinned as the real ones are."""
    pins = {}
    for bit in (4, 8):
        name, data = f"mask_n{bit}.hsp", b"mask" * bit
        archive.files[f"/{stage_cadc.MASKS_DIR}/{name}"] = data
        pins[name] = (len(data), hashlib.md5(data).hexdigest())
    monkeypatch.setattr(stage_cadc, "MASKS", pins)
    return pins


def test_a_data_run_gets_the_pinned_sky_masks(tmp_path, archive, small_masks):
    cfg = _data_config(tmp_path)
    missing = stage_cadc.missing_inputs(cfg)
    assert len(missing) == 2 and all("`sp stage` fetches it" in m for m in missing)
    for _ in range(2):
        stage_cadc.stage([], cfg["inputs"], "cert", 2, stage_cadc.shared_files(cfg),
                         include_catalogues=False)
    assert not stage_cadc.missing_inputs(cfg)
    assert len(archive.asked) == 2
    assert not stage_cadc.shared_files({**cfg, "input_type": "image_sims"})


@pytest.mark.parametrize("august", [b"August", b"Aug!" * 4])
def test_another_version_of_the_masks_is_neither_kept_nor_overwritten(
        tmp_path, archive, small_masks, august):
    """On disk it stops the stage, though it has the size of the pinned one; in
    the archive it is not accepted."""
    cfg = _data_config(tmp_path)
    old = tmp_path / "masks" / "mask_n4.hsp"
    old.parent.mkdir()
    old.write_bytes(august)
    with pytest.raises(SystemExit, match="not the version this run reads.*\n.*mask_n4"):
        stage_cadc.stage([], cfg["inputs"], "cert", 2, stage_cadc.shared_files(cfg),
                         include_catalogues=False)
    assert old.read_bytes() == august
    old.unlink()
    archive.files[f"/{stage_cadc.MASKS_DIR}/mask_n4.hsp"] = b"next year's mask"
    with pytest.raises(SystemExit, match="did not come: mask_n4.hsp"):
        stage_cadc.stage([], cfg["inputs"], "cert", 2, stage_cadc.shared_files(cfg),
                         include_catalogues=False)
    assert not old.exists()


def test_photometry_gets_the_pinned_dust_map_without_the_certificate(
        tmp_path, archive, small_masks, monkeypatch):
    """From its public server, which states no md5 of its own; a map named in
    the run config is not fetched, and is missed when it is not there."""
    data = b"E(B-V)"
    archive.files["/public/sfd"] = data
    url = f"{stage_cadc.VAULT}/public/sfd"
    monkeypatch.setattr(stage_cadc, "DUST_MAP",
                        (url, len(data), hashlib.md5(data).hexdigest()))
    monkeypatch.setattr(stage_cadc, "VAULT", "https://vault")
    monkeypatch.setattr(stage_cadc, "_head", lambda url, cert: (200, 6, None))
    certs = []
    curl = stage_cadc._curl
    monkeypatch.setattr(stage_cadc, "_curl", lambda url, out, cert, *a: (
        certs.append(cert), curl(url, out, cert, *a))[1])
    cfg = _data_config(tmp_path, tractor={"bands": "u,r"})
    dust = [f for f in stage_cadc.shared_files(cfg) if f.dest.name == "sfd_ebv.fits"]
    assert f"{dust[0].dest} is missing; `sp stage` fetches it." in (
        stage_cadc.missing_inputs(cfg))
    stage_cadc.stage([], cfg["inputs"], "cert", 2, dust, include_catalogues=False)
    assert Path(cfg["tractor"]["dust_map"]).read_bytes() == data
    assert certs == [None]

    for config in ({}, {"tractor": {"bands": "r", "dust_map": ""}},
                   {"tractor": {"bands": "r", "dust_map": "/my/map.fits"}}):
        cfg = _data_config(tmp_path, **config)
        assert len(stage_cadc.shared_files(cfg)) == len(small_masks)
    assert "/my/map.fits does not exist" in stage_cadc.missing_inputs(cfg)[-1]


def test_photoz_gets_the_pinned_weights_without_the_certificate(
        tmp_path, archive, small_masks, monkeypatch):
    """From its public release, which states no md5 of its own; another version
    at the default path stops the stage, and a custom path is not fetched."""
    data = b"frostz-v1-own"
    archive.files["/public/frostz"] = data
    url = f"{stage_cadc.VAULT}/public/frostz"
    monkeypatch.setattr(stage_cadc, "FROSTZ_BUNDLE",
                        (url, len(data), hashlib.md5(data).hexdigest()))
    monkeypatch.setattr(stage_cadc, "VAULT", "https://vault")
    monkeypatch.setattr(stage_cadc, "_head", lambda url, cert: (200, len(data), None))
    certs = []
    curl = stage_cadc._curl
    monkeypatch.setattr(stage_cadc, "_curl", lambda url, out, cert, *a: (
        certs.append(cert), curl(url, out, cert, *a))[1])

    cfg = _data_config(tmp_path, tractor={"bands": "u,r", "dust_map": ""},
                       frostz_photoz=True)
    weights = [f for f in stage_cadc.shared_files(cfg)
               if f.dest.name == run_config.FROSTZ_BUNDLE]
    assert len(weights) == 1
    assert f"{weights[0].dest} is missing; `sp stage` fetches it." in (
        stage_cadc.missing_inputs(cfg))
    stage_cadc.stage([], cfg["inputs"], "cert", 2, weights, include_catalogues=False)
    assert Path(cfg["frostz"]["bundle"]).read_bytes() == data
    assert certs == [None]

    # A different file at the default path stops the stage without overwriting it.
    Path(cfg["frostz"]["bundle"]).write_bytes(b"stale-weights")
    with pytest.raises(SystemExit, match="not the version this run reads"):
        stage_cadc.stage([], cfg["inputs"], "cert", 2, weights,
                         include_catalogues=False)
    assert Path(cfg["frostz"]["bundle"]).read_bytes() == b"stale-weights"

    # Custom bundle path: not fetched, and reported missing if absent.
    custom = _data_config(tmp_path, tractor={"bands": "u,r", "dust_map": ""},
                          frostz={"bundle": "/my/custom_bundle.npz"})
    assert len(stage_cadc.shared_files(custom)) == len(small_masks)
    assert "frostz.bundle: /my/custom_bundle.npz does not exist" in (
        stage_cadc.missing_inputs(custom)[-1])


def test_the_masks_staged_are_those_the_catalogue_reads():
    ini = (SCRIPTS.parent / "config/cfis/config_tile_Mc.ini").read_text()
    assert set(stage_cadc.MASKS) == set(re.findall(r"mask_ugriz_[\w-]+\.hsp", ini))
