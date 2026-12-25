"""`sp stage` (workflow/scripts/stage_cadc.py) against a local HTTP server that
answers as the archive does: a checksum header, byte ranges, 404s and listings."""

import asyncio
import base64
import hashlib
import http.server
import importlib.util
import os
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
    after which it drops a connection; `errors` holds statuses to answer with, and
    past byte `gone_after` a file is not found; `listed` holds the directories listed."""
    files, sent, asked, listed = {}, {}, [], []

    class Handler(http.server.BaseHTTPRequestHandler):
        def _reply(self, body):
            data = files.get(self.path)
            if data is None or self.path in server.errors:
                self.send_error(server.errors.get(self.path, 404))
                return
            start = int(self.headers.get("Range", "bytes=0-").split("=")[1].split("-")[0])
            if server.gone_after and start > server.gone_after:
                self.send_error(404)
                return
            out, status = sent.get(self.path, data), 200
            if self.headers.get("Range"):
                a, b = self.headers["Range"].removeprefix("bytes=").split("-")
                out, status = out[int(a):int(b) + 1], 206
            self.send_response(status)
            md5 = base64.b64encode(hashlib.md5(data).digest()).decode()
            self.send_header("digest", f"md5={md5}")
            if status == 206:
                self.send_header("Content-Range", f"bytes {a}-{int(a) + len(out) - 1}/{len(data)}")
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
    monkeypatch.setattr(stage_cadc, "PIECE", 5000)
    monkeypatch.setattr(stage_cadc, "BLOCK", 1000)
    monkeypatch.setattr(stage_cadc.asyncio, "sleep", _soon)
    stage_cadc.archive_names.cache_clear()
    server.files, server.sent, server.asked, server.cut = files, sent, asked, None
    server.listed, server.errors, server.gone_after = listed, {}, None
    yield server
    server.shutdown()
    server.server_close()


async def _soon(seconds, _sleep=asyncio.sleep):
    await _sleep(0)


def _tile_header(*exposures):
    """The start of a tile image whose HISTORY names its exposures."""
    cards = [f"HISTORY   {e}p.fits" for e in exposures] + ["END"]
    return "".join(c.ljust(80) for c in cards).ljust(20 * 2880).encode()


def _serve_tile(archive, tile, bands, exposure="2113873"):
    inputs = {"tiles": "t", "exposures": "e"}
    for url in stage_cadc.tile_files(tile, inputs, bands).values():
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
    stage_cadc.stage([([tile], BANDS)], inputs)
    for band in BANDS:
        image, weight, kind = find_band_files(tile, band, [inputs["tiles"]])
        assert (weight is None) is (kind == "hsc") is (band in ("g", "z"))
        assert image.read_bytes()
    assert (tmp_path / "exposures/2113873p.flag.fits.fz").is_file()
    assert stage_cadc.staged([tile], inputs, BANDS)

    (image, _, _) = find_band_files(tile, "z", [inputs["tiles"]])
    image.unlink()
    assert not stage_cadc.staged([tile], inputs, BANDS)
    assert stage_cadc.staged([tile], inputs, ("r",))
    archive.asked.clear()
    stage_cadc.stage([([tile], BANDS)], inputs)
    assert [Path(p).name for p in archive.asked] == [image.name]


def test_the_archives_names_of_known_tiles():
    """As the archive lists them, 23 Dec 2026."""
    names = {b: [u.removeprefix(stage_cadc.VAULT + "/") for u in
                 stage_cadc.tile_files("052.336", {"tiles": "t"}, (b,)).values()]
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
        stage_cadc.check_archive([(["254.289", "255.289"], bands)], inputs, "cert")
    assert not archive.asked
    # One listing per directory, not one request per file.
    assert archive.listed == ["/tiles_DR6", "/wishes_1/coadd_gold"]


def test_a_missing_certificate_is_named(tmp_path):
    """Before anything else, with the command that makes one."""
    with pytest.raises(SystemExit, match="none.pem is missing.*cadc-get-cert"):
        stage_cadc.stage([(["254.289"], ("r",))], {}, tmp_path / "none.pem")


def test_a_file_that_does_not_come_stops_no_other(tmp_path, archive, capsys):
    """The stage ends by naming it, and the next one fetches it alone."""
    for tile in ("254.289", "255.289"):
        _serve_tile(archive, tile, ("r",))
    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures")}

    def stage():
        stage_cadc.stage([(["254.289"], ("r",)), (["255.289"], ("r",))], inputs)

    weight = "/tiles_DR6/CFIS.254.289.r.weight.fits.fz"
    archive.sent[weight] = b"?" * len(archive.files[weight])
    with pytest.raises(SystemExit, match=str(stage_cadc.REFUSED)):
        stage()
    assert "did not come: CFIS.254.289.r.weight.fits.fz" in capsys.readouterr().err
    assert stage_cadc.staged(["255.289"], inputs)
    archive.sent.clear()
    archive.asked.clear()
    stage()
    assert archive.asked == [weight]


def test_an_empty_listing_is_no_answer(tmp_path, archive):
    """Not a proof that the archive has none of the files."""
    with pytest.raises(SystemExit, match="did not list tiles_DR6"):
        stage_cadc.absent_from_archive(
            {tmp_path / "f": f"{stage_cadc.VAULT}/tiles_DR6/f"}, "cert")


@pytest.mark.parametrize("size", [4000, 20000])
def test_a_file_that_differs_from_the_archives_checksum_is_not_kept(
        tmp_path, archive, size):
    data = bytes(i % 251 for i in range(size))
    archive.files["/f"], archive.sent["/f"] = data, data[:-1] + b"?"
    dest = tmp_path / "in" / "f"
    files = {dest: f"{stage_cadc.VAULT}/f", tmp_path / "g": f"{stage_cadc.VAULT}/g"}
    refused = stage_cadc.fetch(files, "cert")
    assert "md5" in refused[dest] and "does not have it" in refused[tmp_path / "g"]
    assert not list(dest.parent.iterdir())
    archive.sent.clear()
    assert not stage_cadc.fetch({dest: files[dest]}, "cert")
    assert dest.read_bytes() == data


def test_a_cut_connection_goes_on_where_it_stopped(tmp_path, archive):
    data = bytes(i % 251 for i in range(20000))
    archive.files["/f"], archive.cut = data, 1000
    dest = tmp_path / "in" / "f"
    stage_cadc.fetch({dest: f"{stage_cadc.VAULT}/f"}, "cert", connections=3)
    assert dest.read_bytes() == data
    assert len(archive.asked) == 20
    assert list(dest.parent.iterdir()) == [dest]


def test_an_archive_that_sends_nothing_ends_the_stage(tmp_path, archive, monkeypatch):
    archive.files["/f"], archive.cut = b"data", 0
    monkeypatch.setattr(stage_cadc, "SILENCE_S", 0)
    wait = asyncio.wait
    monkeypatch.setattr(stage_cadc.asyncio, "wait",
                        lambda tasks, timeout, **kw: wait(tasks, timeout=0.1, **kw))
    with pytest.raises(SystemExit, match="nothing came from the archive"):
        stage_cadc.fetch({tmp_path / "f": f"{stage_cadc.VAULT}/f"}, "cert")
    assert not list(tmp_path.iterdir())


def test_a_file_the_archive_goes_on_failing_for_is_named(tmp_path, archive, monkeypatch):
    archive.files.update({"/bad": b"data", "/good": b"data"})
    archive.errors["/bad"] = 500
    monkeypatch.setattr(stage_cadc, "SILENCE_S", 1)
    wait = asyncio.wait
    monkeypatch.setattr(stage_cadc.asyncio, "wait",
                        lambda tasks, timeout, **kw: wait(tasks, timeout=0.1, **kw))
    files = {tmp_path / n: f"{stage_cadc.VAULT}/{n}" for n in ("bad", "good")}
    assert stage_cadc.fetch(files, "cert") == {tmp_path / "bad": "HTTP status 500"}
    assert [p.name for p in tmp_path.iterdir()] == ["good"]


def test_a_file_gone_after_its_first_piece_stops_no_other(tmp_path, archive):
    """The other connections still write its pieces when one is refused."""
    archive.files.update({"/gone": b"1" * 50000, "/good": b"data"})
    archive.gone_after = 5000
    files = {tmp_path / n: f"{stage_cadc.VAULT}/{n}" for n in ("gone", "good")}
    assert list(stage_cadc.fetch(files, "cert", connections=4)) == [tmp_path / "gone"]
    assert [p.name for p in tmp_path.iterdir()] == ["good"]


def test_a_file_another_process_fetches_is_waited_for(tmp_path, archive, monkeypatch):
    """Its lock says so. A part left by a dead one is taken over."""
    archive.files["/f"] = b"data"
    dest, files = tmp_path / "f", {tmp_path / "f": f"{stage_cadc.VAULT}/f"}
    other = stage_cadc._Download(dest, "", None)
    assert other.claim()

    def it_dies(seconds):
        assert not archive.asked
        os.close(other.fd)

    monkeypatch.setattr(stage_cadc.time, "sleep", it_dies)
    stage_cadc.fetch(files, "cert")
    assert dest.read_bytes() == b"data" and list(tmp_path.iterdir()) == [dest]


def test_images_held_elsewhere_are_linked(tmp_path, archive):
    """The header of a held coadd is read there, and only the rest is fetched."""
    _serve_tile(archive, "254.289", ("r",))
    held = tmp_path / "held"
    held.mkdir()
    for name in ("CFIS.254.289.r.fits", "2113873p.fits.fz"):
        (held / name).write_bytes(_tile_header("2113873"))
    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures")}
    stage_cadc.stage([(["254.289"], ("r",))], inputs,
                     held=[tmp_path / "none", held], exposure_list=tmp_path / "list")
    assert (tmp_path / "tiles/CFIS.254.289.r.fits").readlink() == held / "CFIS.254.289.r.fits"
    assert (tmp_path / "exposures/2113873p.fits.fz").is_symlink()
    assert sorted(Path(p).name for p in archive.asked) == [
        "2113873p.flag.fits.fz", "2113873p.weight.fits.fz", "CFIS.254.289.r.weight.fits.fz"]
    assert (tmp_path / "list").read_text() == "2113873\n"


def _data_config(tmp_path, **config):
    """A data run in r alone whose inputs are under tmp_path, with stars of its own."""
    stars = tmp_path / "stars.npz"
    stars.touch()
    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures", "masks", "aux")}
    return run_config.load(SCRIPTS.parent / "config.yaml", {
        "run": "r", "machine": "candide", "inputs": inputs,
        "tractor": {"bands": None}, "psfex_reg_prior": "rung2_nonaffine",
        "gaia_binary_cat": "none", "gaia_star_cat": str(stars),
        "gaia_colour_cat": "none", **config})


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


def _fetch_shared(cfg, files=None):
    shared = stage_cadc.shared_files(cfg) if files is None else files
    stage_cadc.check_shared(shared)
    stage_cadc.stage([], cfg["inputs"], "cert", shared=shared)


def test_a_data_run_gets_the_pinned_sky_masks(tmp_path, archive, small_masks):
    cfg = _data_config(tmp_path)
    missing = stage_cadc.missing_inputs(cfg)
    assert len(missing) == 2 and all("`sp stage` fetches it" in m for m in missing)
    for _ in range(2):
        _fetch_shared(cfg)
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
        _fetch_shared(cfg)
    assert old.read_bytes() == august
    old.unlink()
    archive.files[f"/{stage_cadc.MASKS_DIR}/mask_n4.hsp"] = b"next year's mask"
    with pytest.raises(SystemExit, match=str(stage_cadc.REFUSED)):
        _fetch_shared(cfg)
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
    monkeypatch.setattr(stage_cadc, "VAULT", "http://vault")
    contexts = []
    ask = stage_cadc._open
    monkeypatch.setattr(stage_cadc, "_open", lambda url, context, *a: (
        contexts.append(context), ask(url, context, *a))[1])
    loaded = []
    monkeypatch.setattr(stage_cadc.ssl.SSLContext, "load_cert_chain",
                        lambda self, cert: loaded.append(self))
    cfg = _data_config(tmp_path, tractor={"bands": "u,r"}, frostz={"bundle": ""})
    dust = [f for f in stage_cadc.shared_files(cfg) if f.dest.name == "sfd_ebv.fits"]
    assert f"{dust[0].dest} is missing; `sp stage` fetches it." in (
        stage_cadc.missing_inputs(cfg))
    _fetch_shared(cfg, dust)
    assert Path(cfg["tractor"]["dust_map"]).read_bytes() == data
    assert contexts and not set(contexts) & set(loaded)

    for tractor in ({"bands": None}, {"bands": "r", "dust_map": ""},
                    {"bands": "r", "dust_map": "/my/map.fits"}):
        cfg = _data_config(tmp_path, tractor=tractor, frostz={"bundle": ""})
        assert len(stage_cadc.shared_files(cfg)) == len(small_masks)
    assert "/my/map.fits does not exist" in stage_cadc.missing_inputs(cfg)[-1]

    # A chromatic r-alone data run also fetches the dust map to redden galaxy PSFs.
    cfg_chrom = _data_config(tmp_path, psfex_reg_prior="stack5", tractor={"bands": None})
    assert [f.dest.name for f in stage_cadc.shared_files(cfg_chrom)
            if f.dest.name == "sfd_ebv.fits"] == ["sfd_ebv.fits"]
    cfg_no_dust = _data_config(
        tmp_path, psfex_reg_prior="stack5", tractor={"bands": None, "dust_map": ""}
    )
    assert len(stage_cadc.shared_files(cfg_no_dust)) == len(small_masks)


def test_photoz_gets_the_pinned_weights(
        tmp_path, archive, small_masks, monkeypatch):
    """From its public release, which states no md5 of its own; another version
    at the default path stops the stage, and a custom path is not fetched."""
    data = b"frostz-v1-own"
    archive.files["/public/frostz"] = data
    url = f"{stage_cadc.VAULT}/public/frostz"
    monkeypatch.setattr(stage_cadc, "FROSTZ_BUNDLE",
                        (url, len(data), hashlib.md5(data).hexdigest()))
    monkeypatch.setattr(stage_cadc, "VAULT", "http://vault")

    cfg = _data_config(tmp_path, tractor={"bands": "u,r", "dust_map": "/my/map.fits"})
    weights = [f for f in stage_cadc.shared_files(cfg)
               if f.dest.name == run_config.FROSTZ_BUNDLE]
    assert len(weights) == 1
    assert f"{weights[0].dest} is missing; `sp stage` fetches it." in (
        stage_cadc.missing_inputs(cfg))
    _fetch_shared(cfg, weights)
    assert Path(cfg["frostz"]["bundle"]).read_bytes() == data

    # A different file at the default path stops the stage without overwriting it.
    Path(cfg["frostz"]["bundle"]).write_bytes(b"stale-weights")
    with pytest.raises(SystemExit, match="not the version this run reads"):
        stage_cadc.check_shared(weights)
    assert Path(cfg["frostz"]["bundle"]).read_bytes() == b"stale-weights"

    # Custom bundle path: not fetched, and reported missing if absent.
    custom = _data_config(tmp_path, tractor={"bands": "u,r", "dust_map": "/my/map.fits"},
                          frostz={"bundle": "/my/custom_bundle.npz"})
    assert len(stage_cadc.shared_files(custom)) == len(small_masks)
    assert "frostz.bundle: /my/custom_bundle.npz does not exist" in (
        stage_cadc.missing_inputs(custom)[-1])


def test_gaias_stars_are_pinned_in_the_vault():
    """Each table once, though DR3's gives both the masks' stars and the colours."""
    cfg = run_config.load(SCRIPTS.parent / "config.yaml", {"run": "r", "machine": "fir"})
    assert cfg["gaia_star_cat"] == cfg["gaia_colour_cat"]
    for key, pin in (("gaia_star_cat", stage_cadc.GAIA_DR3),
                     ("gaia_binary_cat", stage_cadc.GAIA_DR4)):
        assert [f.url for f in stage_cadc.shared_files(cfg) if str(f.dest) == cfg[key]
                ] == [pin[0]]


def test_the_masks_staged_are_those_the_catalogue_reads():
    ini = (SCRIPTS.parent / "config/cfis/config_tile_Mc.ini").read_text()
    assert set(stage_cadc.MASKS) == set(re.findall(r"mask_ugriz_[\w-]+\.hsp", ini))


@pytest.mark.parametrize("code", [401, 403, 429, 502, 503, 504])
def test_archive_outage_or_expired_proxy_does_not_refuse_files(
        tmp_path, archive, monkeypatch, code):
    """Auth expiry and gateway/rate-limit errors exit transiently rather than
    marking healthy files permanently refused."""
    archive.files.update({"/a": b"data", "/b": b"data"})
    archive.errors.update({"/a": code, "/b": code})
    monkeypatch.setattr(stage_cadc, "SILENCE_S", 0.1)
    wait = asyncio.wait
    monkeypatch.setattr(stage_cadc.asyncio, "wait",
                        lambda tasks, timeout, **kw: wait(tasks, timeout=0.05, **kw))
    files = {tmp_path / n: f"{stage_cadc.VAULT}/{n}" for n in ("a", "b")}
    with pytest.raises(SystemExit, match="nothing came from the archive"):
        stage_cadc.fetch(files, "cert", connections=2)


def test_whole_round_http_500_does_not_refuse_files(tmp_path, archive, monkeypatch):
    """When every file in a round fails with HTTP 500 and nothing arrived, treat
    the archive as down rather than refusing every file in the shard."""
    archive.files.update({"/a": b"data", "/b": b"data"})
    archive.errors.update({"/a": 500, "/b": 500})
    monkeypatch.setattr(stage_cadc, "SILENCE_S", 0.1)
    wait = asyncio.wait
    monkeypatch.setattr(stage_cadc.asyncio, "wait",
                        lambda tasks, timeout, **kw: wait(tasks, timeout=0.05, **kw))
    files = {tmp_path / n: f"{stage_cadc.VAULT}/{n}" for n in ("a", "b")}
    with pytest.raises(SystemExit, match="nothing came from the archive"):
        stage_cadc.fetch(files, "cert", connections=2)


def test_transient_io_errors_in_ftruncate_and_finish_recover(
        tmp_path, archive, monkeypatch):
    """Transient filesystem OSErrors in ftruncate or finish retry cleanly
    instead of triggering HTTP 416 or an incomplete MD5 refusal."""
    data = bytes(i % 251 for i in range(12000))
    archive.files["/a"] = data
    archive.files["/b"] = data
    orig_ftruncate = stage_cadc.os.ftruncate
    ft_calls = [0]

    def flaky_ftruncate(fd, size):
        ft_calls[0] += 1
        if ft_calls[0] <= 2:
            raise OSError(28, "No space left on device")
        return orig_ftruncate(fd, size)

    monkeypatch.setattr(stage_cadc.os, "ftruncate", flaky_ftruncate)
    dest_a = tmp_path / "a"
    assert stage_cadc.fetch({dest_a: f"{stage_cadc.VAULT}/a"}, "cert", connections=2) == {}
    assert dest_a.read_bytes() == data
    monkeypatch.setattr(stage_cadc.os, "ftruncate", orig_ftruncate)

    orig_finish = stage_cadc._Download.finish
    fin_calls = [0]

    def flaky_finish(self):
        fin_calls[0] += 1
        if fin_calls[0] == 1:
            raise OSError(5, "I/O error")
        return orig_finish(self)

    monkeypatch.setattr(stage_cadc._Download, "finish", flaky_finish)
    dest_b = tmp_path / "b"
    assert stage_cadc.fetch({dest_b: f"{stage_cadc.VAULT}/b"}, "cert", connections=2) == {}
    assert dest_b.read_bytes() == data
    assert fin_calls[0] == 2


def test_missing_r_tile_in_exposures_of_exits_refused(tmp_path, archive):
    """An HTTP 404 on an r-band header exits with REFUSED (2), not uncaught."""
    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures")}
    with pytest.raises(SystemExit) as exc:
        stage_cadc.stage([(["254.289"], ("r",))], inputs)
    assert exc.value.code == stage_cadc.REFUSED


def test_bands_of_discovers_partial_and_full_bands_with_one_listing_per_folder(
        tmp_path, archive):
    """Every tile with r gets the exact bands the archive holds whole; tiles lacking
    r are omitted; each vault folder is listed once."""
    _serve_tile(archive, "254.289", ("u", "g", "r", "i", "z", "z2"))
    _serve_tile(archive, "255.289", ("u", "g", "r", "i", "z"))
    _serve_tile(archive, "256.289", ("u", "r"))
    _serve_tile(archive, "257.289", ("r",))
    _serve_tile(archive, "258.289", ("u", "r"))
    del archive.files["/tiles_DR6/CFIS.258.289.u.weight.fits.fz"]  # partial u dropped
    _serve_tile(archive, "259.289", ("u", "r"))
    del archive.files["/tiles_DR6/CFIS.259.289.r.weight.fits.fz"]  # missing r omits tile

    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures")}
    cfg = {"inputs": inputs, "tractor": {"bands": "u,g,r,i,z/z2", "band_dirs": [inputs["tiles"]]}}
    tiles = ["254.289", "255.289", "256.289", "257.289", "258.289", "259.289"]
    assert stage_cadc.bands_of(tiles, cfg, "cert") == {
        "254.289": "u,g,r,i,z,z2",
        "255.289": "u,g,r,i,z",
        "256.289": "u,r",
        "257.289": "r",
        "258.289": "r",
    }
    assert not archive.asked
    assert sorted(archive.listed) == [
        "/panstarrs/DR4gold/resamp",
        "/tiles_DR6",
        "/whigs/stack_images_CFIS_scheme",
        "/wishes_1/coadd_gold",
    ]


def test_bands_of_respects_explicit_tile_list_held_dirs_and_r_only(tmp_path, archive):
    _serve_tile(archive, "254.289", ("u", "g", "r", "i", "z"))
    _serve_tile(archive, "255.289", ("u", "r"))
    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures")}
    tile_list = tmp_path / "tiles.txt"
    tile_list.write_text("254.289 u,r\n255.289\n")
    cfg = {
        "tile_list": str(tile_list),
        "inputs": inputs,
        "tractor": {"bands": "u,g,r,i,z/z2", "band_dirs": [inputs["tiles"]]},
    }
    assert stage_cadc.bands_of(["254.289", "255.289"], cfg, "cert") == {
        "254.289": "u,r",
        "255.289": "u,r",
    }

    # Photometry off (tractor.bands: None) maps every tile with r to "".
    cfg_r = {"tile_list": str(tile_list), "inputs": inputs, "tractor": {"bands": None}}
    assert stage_cadc.bands_of(["254.289", "255.289"], cfg_r, "cert") == {
        "254.289": "",
        "255.289": "",
    }

    # Files already in held/compressed need no archive listing or certificate.
    held = tmp_path / "compressed"
    held.mkdir()
    for p in stage_cadc.tile_files("254.289", {"tiles": str(held)}, ("u", "r")):
        p.write_bytes(b"on-disk")
    archive.listed.clear()
    cfg_held = {
        "tile_list": str(tile_list),
        "inputs": {**inputs, "compressed": str(held)},
        "tractor": {"bands": "u,g,r,i,z/z2", "band_dirs": [inputs["tiles"]]},
    }
    assert stage_cadc.bands_of(["254.289"], cfg_held, tmp_path / "no.pem") == {"254.289": "u,r"}
    assert not archive.listed


def test_stage_staged_and_check_archive_accept_tile_band_dicts(tmp_path, archive):
    _serve_tile(archive, "254.289", ("u", "r"))
    _serve_tile(archive, "255.289", ("r",))
    inputs = {k: str(tmp_path / k) for k in ("tiles", "exposures")}
    plan = {"254.289": "u,r", "255.289": "r"}
    stage_cadc.check_archive(plan, inputs, "cert")
    stage_cadc.stage(plan, inputs)
    assert stage_cadc.staged(plan, inputs)
    assert (tmp_path / "tiles/CFIS.254.289.u.fits").is_file()
    assert not (tmp_path / "tiles/CFIS.255.289.u.fits").exists()
