"""Per-image detection finds and fits galaxies on each metacalibrated image of
the sky, wherever the tile's own catalogue has its objects.

The tests draw a few exposures of a small field with an elliptical PSF, write
them as the exposure runners do, and run the ngmix module on some patches of
the tile's grid: every galaxy must be one row on each image, whatever the cell
borders and the tile rows around it, and both engines must agree. The noise
the thresholds use must be the noise the filtered coadd carries.
"""

import logging
import pickle
import tempfile
from pathlib import Path

import galsim
import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS
from sqlitedict import SqliteDict

from shapepipe.modules.ngmix_package import exposures as ex
from shapepipe.modules.ngmix_package import ngmix as sp
from shapepipe.modules.ngmix_package import numba_metacal as nm
from shapepipe.modules.ngmix_package import per_image_detection as pid

TILE = "-182-277"
NX, NY = 620, 700
SCALE = 0.187
PSF = galsim.Moffat(beta=3.0, fwhm=0.7).shear(g1=0.08, g2=0.03)
# 0.36 arcsec, pixel included
SHARP_PSF = galsim.Moffat(beta=3.0, fwhm=0.27).shear(g1=0.05, g2=0.02)
LOG = logging.getLogger("test")
GRID = ex.PatchGrid(TILE)
MID = (ex.N_SIDE // 2) * (ex.N_SIDE + 1)  # the patch at the tile's centre
CELL = ex.CELL
# x, y [arcsec, West and North of the tile's centre], flux, half-light radius, g1, g2
PAIR = [(-1.0, 3.0, 1500.0, 0.3, 0.1, 0.0), (1.0, 3.0, 1200.0, 0.3, -0.1, 0.05)]
# two cells' common border runs through x = 0, y = CELL / 2
FIELD = PAIR + [
    (9.0, -8.0, 3000.0, 0.4, 0.2, 0.0),
    (-6.0, CELL / 2 - 0.004, 20000.0, 0.3, 0.0, 0.0),
    (4.0, CELL / 2 + 0.004, 20000.0, 0.3, 0.0, 0.0),
    (3.0, CELL - 2.0, 2500.0, 0.3, 0.0, 0.2),
]


def _wcs(e):
    """Exposures dithered, rotated, slightly rescaled, and flipped like MegaCam's."""
    th, s = 0.3 * e, SCALE * (1 + 0.01 * e) / 3600
    w = WCS(naxis=2)
    w.wcs.ctype = "RA---TAN", "DEC--TAN"
    w.wcs.crval = GRID.wcs.wcs.crval
    w.wcs.crpix = NX / 2 + 7.3 * e, NY / 2 - 60 + 5.1 * e
    c, d = np.cos(th), np.sin(th)
    w.wcs.cd = [[s * c, s * d], [s * d, -s * c]]
    return w


def draw(root, galaxies, n_exp=3, seed=0, ray=None, columns=NX):
    """Write ``n_exp`` one-CCD exposures and the WCS log. ``ray``: a galaxy's
    index, across which the first exposure has a cosmic ray. ``columns``: how
    many the first exposure's CCD has."""
    rng = np.random.RandomState(seed)
    root.mkdir()
    with SqliteDict(str(root / "wcs.sqlite")) as log:
        for e in range(n_exp):
            w = _wcs(e)
            image = galsim.ImageD(rng.normal(size=(NY, NX)), xmin=0, ymin=0)
            flag = np.zeros((NY, NX), dtype=np.int16)
            for i, (x, y, flux, hlr, g1, g2) in enumerate(galaxies):
                ra, dec = GRID.sky((x, y))
                px, py = w.all_world2pix(np.column_stack([ra, dec]), 0)[0]
                local = sp.get_galsim_jacobian(w, ra[0], dec[0])
                gal = galsim.Exponential(half_light_radius=hlr, flux=flux)
                galsim.Convolve(gal.shear(g1=g1, g2=g2), PSF).drawImage(
                    image=image, wcs=local, center=galsim.PositionD(px, py),
                    add_to_image=True,
                )
                if ray == i and e == 0:
                    r, c = int(round(py)), int(round(px))
                    flag[r, c - 6:c + 7] = sp.COSMIC_RAY
                    image.array[r - 1:r + 2, c - 7:c + 8] += 300.0
            header = w.to_header()
            header["FSCALE"] = 1.0
            planes = {"image": image.array, "flag": flag,
                      "weight": np.ones((NY, NX)), "background_rms": np.ones((NY, NX))}
            for kind, plane in planes.items():
                plane = plane[:, :columns if e == 0 else NX]
                fits.writeto(root / f"{kind}-20{e}-0.fits",
                             plane.astype(flag.dtype if kind == "flag" else np.float32), header)
            (root / f"model-20{e}-0.psf").touch()
            header = fits.getheader(root / f"image-20{e}-0.fits")
            log[f"20{e}"] = [{"WCS": WCS(header), "header": header.tostring()}]
        log.commit()
    return root


def drawn_psf(path, exp, ccd, pos, offsets=None, **_):
    """The PSF the exposures were drawn with, in place of a ``.psf`` model."""
    w = _wcs(int(exp) - 200)
    local = sp.get_galsim_jacobian(w, *w.wcs.crval)
    shift = np.zeros((len(pos), 2)) if offsets is None else offsets
    return np.stack([
        PSF.drawImage(nx=51, ny=51, wcs=local, offset=tuple(o)).array for o in shift
    ])


Z_PSF = galsim.Moffat(beta=3.0, fwhm=0.55).shear(g1=-0.05, g2=0.0)


class ZBand:
    """A Subaru z coadd of FIELD on exposure 1's grid, at twice the r fluxes,
    that ends at y = CELL / 2 + 5, in place of :class:`.ngmix.HscBand`."""

    offset = type("", (), dict(dra_arcsec=0.0, ddec_arcsec=0.0, n_matched=0))

    def __init__(self, *args):
        pass

    galaxies = FIELD

    def stamps(self, ra, dec, noise, b_ln=None):
        for cut in self.draw(ra, dec, noise, sp.STAMP_SIZE):
            yield cut and cut | dict(
                psf_wrong=np.zeros(cut["gal"].shape, dtype=bool)
            )

    def patches(self, ra, dec, scale, noise):
        for cut in self.draw(ra, dec, noise, ex.PATCH_SIZE):
            yield cut and cut | dict(
                gal=cut["gal"] * scale, weight=cut["weight"] / scale**2
            )

    def draw(self, ra, dec, noise, size):
        wcs = _wcs(1)
        for a, d, (x, y) in zip(ra, dec, GRID.plane(ra, dec)):
            if y > CELL / 2 + 5:
                yield None
                continue
            pix = wcs.all_world2pix([[a, d]], 0)[0]
            offset = (pix - np.round(pix))[::-1]
            local = sp.get_galsim_jacobian(wcs, a, d)
            draw = dict(wcs=local, offset=tuple(offset[::-1]))
            image = galsim.ImageD(size, size)
            for gx, gy, flux, hlr, g1, g2 in self.galaxies:
                if np.hypot(gx - x, gy - y) < size / 4:
                    gal = galsim.Exponential(half_light_radius=hlr, flux=2 * flux)
                    gal = gal.shear(g1=g1, g2=g2).shift(gx - x, gy - y)
                    galsim.Convolve(gal, Z_PSF).drawImage(image, add_to_image=True, **draw)
            yield dict(
                gal=image.array, weight=np.ones((size, size)),
                flag=np.zeros((size, size), dtype=np.int32),
                psf=Z_PSF.drawImage(nx=size, ny=size, **draw).array, wcs=local,
                offset=offset, psf_offset=offset,
                unit_noise=noise(*np.round(pix).astype(int)[::-1]),
            )


@pytest.fixture(autouse=True)
def true_psf(monkeypatch):
    monkeypatch.setattr(ex, "evaluate_galaxy_psf", drawn_psf)


def exposures(root, psfs=None):
    kinds = ("image", "flag", "weight", "background_rms")
    return ex.Exposures(
        sp.ExposureWCSLog(str(root / "wcs.sqlite")), {k: [str(root)] for k in kinds},
        psfs or ex.PsfexModels(
            [str(root)], "model",
            dict(star_thresh=0, chi2_thresh=9), LOG,
        ), LOG,
    )


def run(root, tile_rows, patches=(MID, MID + 1), backend="numba", psfs=None, z=None):
    """Each image's catalogue of the module run on a range of patches."""
    ra, dec = GRID.sky(np.array(tile_rows, dtype=float))
    n = len(tile_rows)
    out = Path(tempfile.mkdtemp(dir=root))
    cat = out / "cat.fits"
    table = fits.BinTableHDU.from_columns([
        fits.Column("NUMBER", "K", array=np.arange(1, n + 1)),
        fits.Column("XWIN_WORLD", "D", array=ra), fits.Column("YWIN_WORLD", "D", array=dec),
        fits.Column("VIGNET", "2601E", dim="(51,51)", array=np.zeros((n, 51, 51))),
        fits.Column("SEG_VIGNET", "2601J", dim="(51,51)", array=np.ones((n, 51, 51))),
        fits.Column("FLUX_AUTO", "D", array=np.ones(n)),
    ])
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns([]), table]).writeto(cat)
    module = sp.Ngmix(
        str(cat), str(out), TILE, 30.0, LOG,
        exposures=exposures(root, psfs),
        id_obj_min=patches[0] + 1, id_obj_max=patches[-1] + 1,
        backend=backend, hsc_paths={"z": z} if z else None,
    )
    module.process()
    with fits.open(module.get_output_path(str(out))) as hdus:
        return {t: np.array(hdus[t.upper()].data) for t in nm.METACAL_TYPES}


def positions(rows):
    rows = rows[rows["detected"] == 1]
    rows = rows[~ex.doubles(rows["ra"], rows["dec"])]
    assert np.all(rows["flags"] == 0)
    return GRID.plane(rows["ra"], rows["dec"])


def near(found, x, y, tol=0.15):
    return int(np.sum(np.hypot(*(found - (x, y)).T) < tol))


@pytest.fixture(scope="module")
def field(tmp_path_factory):
    return draw(tmp_path_factory.mktemp("field") / "exp", FIELD)


def test_the_cells_cover_the_sky():
    """Every point of the tile lies in one cell, or near a border in two or four."""
    side = ex.N_SIDE * CELL / 2
    xy = np.random.default_rng(1).uniform(-side, side, (200, 2))
    n = sum(GRID.owns(k, xy).astype(int) for k in range(ex.N_PATCHES))
    from_border = np.min(np.abs((xy + side + CELL / 2) % CELL - CELL / 2), axis=1)
    inside = np.max(np.abs(xy), axis=1) < side - 1
    assert np.array_equal(n[inside] > 1, from_border[inside] < ex.CELL_MARGIN)
    assert np.all(n >= 1)
    assert 2 * side >= ex.TILE_SIDE


def test_every_galaxy_is_one_row_on_each_image(field):
    """Merged by the tile, on a cell border, or alone: metacalibration moves a
    galaxy at the border by 70 mas between the images, in opposite senses in
    the two patches that see it."""
    for t, rows in run(field, [(0.0, 3.0), (9.0, -8.0)]).items():
        found = positions(rows)
        assert len(found) == len(FIELD), (t, found)
        for x, y, *_ in FIELD:
            assert near(found, x, y) == 1, (t, x, y, found)


def test_r_in_the_aperture_is_the_light_of_the_drawn_galaxy(field):
    """On the unsheared image the sum on the metacalibrated epochs gives each
    isolated exponential galaxy the light that the aperture holds on the sky."""
    rows = run(field, [(0.0, 3.0), (9.0, -8.0)])["noshear"]
    rows = rows[rows["detected"] == 1]
    rows = rows[~ex.doubles(rows["ra"], rows["dec"])]
    found = GRID.plane(rows["ra"], rows["dec"])
    sigma = 0.65
    for x, y, flux, hlr, g1, g2 in FIELD[2:]:
        row = rows[np.argmin(np.hypot(*(found - (x, y)).T))]
        gal = galsim.Exponential(half_light_radius=hlr, flux=flux).shear(g1=g1, g2=g2)
        n, dk = 1024, 0.025
        k_sq = (dk * (np.arange(n) - n // 2)) ** 2
        k_sq = k_sq[:, None] + k_sq[None, :]
        light = sigma**2 / (2 * np.pi) * dk**2 * np.sum(
            gal.drawKImage(nx=n, ny=n, scale=dk).array.real * np.exp(-0.5 * sigma**2 * k_sq)
        )
        assert abs(row["flux_ap"] - light) < 4 * row["flux_ap_err"], (x, y, row["flux_ap"], light)
        assert row["flux_ap_err"] < 0.01 * light


def test_a_tile_without_objects_gives_an_empty_catalogue(field):
    """Its columns are a per-image catalogue's, which make_cat tells by
    ``detected``."""
    for rows in run(field, np.zeros((0, 2)), (MID,)).values():
        assert len(rows) == 0 and "detected" in rows.dtype.names


def test_a_simulation_can_give_one_psf_stamp_per_ccd(field, tmp_path):
    """A centred stamp of the true PSF gives the isolated galaxies the shapes
    that the PSF at their own sub-pixel phase does (a neighbour mask falls on
    other pixels at another phase); without any stamp the catalogue is empty."""
    path = tmp_path / "psf.pickle"
    stamps = {
        f"20{e}-0": {"VIGNET": PSF.drawImage(
            nx=51, ny=51, wcs=sp.get_galsim_jacobian(_wcs(e), *GRID.wcs.wcs.crval),
        ).array} for e in range(3)
    }
    tile = [(0.0, 3.0), (9.0, -8.0)]
    path.write_bytes(pickle.dumps(stamps))
    a, b = run(field, tile), run(field, tile, psfs=ex.GivenPsfs(path))
    for t in nm.METACAL_TYPES:
        assert np.array_equal(a[t]["detected"], b[t]["detected"])
        alone = np.hypot(*(GRID.plane(a[t]["ra"], a[t]["dec"]) - (0.0, 3.0)).T) > 3
        once = ~ex.doubles(a[t]["ra"], a[t]["dec"])
        assert np.sum(alone & once) == len(FIELD) - len(PAIR)
        for key in ("g1", "g2"):
            assert np.allclose(a[t][key][alone], b[t][key][alone], atol=2e-3), (t, key)
    path.write_bytes(pickle.dumps({}))
    assert len(run(field, tile, psfs=ex.GivenPsfs(path))["noshear"]) == 0


def test_an_exposure_with_an_unusable_psf_leaves_the_sky_to_the_others(field, tmp_path):
    """A PSF stamp without moments takes its own exposure out of the search and
    of the fits, and the catalogue counts it as failed."""
    path = tmp_path / "psf.pickle"
    stamps = {
        f"20{e}-0": {"VIGNET": PSF.drawImage(
            nx=51, ny=51, wcs=sp.get_galsim_jacobian(_wcs(e), *GRID.wcs.wcs.crval),
        ).array * (e != 1)} for e in range(3)
    }
    path.write_bytes(pickle.dumps(stamps))
    for t, rows in run(field, [(0.0, 3.0)], psfs=ex.GivenPsfs(path)).items():
        assert len(positions(rows)) == len(FIELD), t
        assert np.all(rows["n_epoch_model"] == 2), t
        assert np.all(rows["n_epoch_failed"] == 1), t


@pytest.mark.parametrize("backend", ["numba", "jax"])
def test_an_exposure_sharper_than_two_pixels_is_searched_and_fitted(
    tmp_path, monkeypatch, small_jax_batches, backend,
):
    """The adaptive moments of a PSF of 0.36 arcsec don't converge on MegaCam's
    pixels; its exposure alone still shows every galaxy, and each is fitted."""
    monkeypatch.setitem(globals(), "PSF", SHARP_PSF)
    galaxies = [g for g in FIELD if g not in PAIR]
    root = draw(tmp_path / "exp", galaxies, n_exp=1)
    for t, rows in run(root, [(0.0, 3.0)], backend=backend).items():
        assert len(positions(rows)) == len(galaxies), t
        assert np.all(rows["n_epoch_failed"] == 0), t


def test_rows_do_not_depend_on_the_tile_catalogue(field):
    """The tile's rows lend their number to the nearest detections and change
    no detection and no fit."""
    a = run(field, [(0.0, 3.0), (9.0, -8.0)])
    b = run(field, [(0.0, 3.0), (9.0, -8.0), (-1.0, 3.0), (5.0, 20.0)])
    for t in nm.METACAL_TYPES:
        for key in ("detected", "ra", "dec", "g1", "g2", "flux"):
            assert np.array_equal(a[t][key], b[t][key], equal_nan=True), (t, key)
        found = GRID.plane(b[t]["ra"], b[t]["dec"])
        pair_left = np.hypot(*(found - (-1.0, 3.0)).T) < 0.15
        assert b[t]["id"][pair_left].tolist() == [3]


def test_the_psf_model_is_given_one_based_pixels(field, monkeypatch):
    """A PSFEx model's polynomial is fitted at SExtractor's positions, on which
    a CCD's first pixel is (1, 1)."""
    seen = []
    monkeypatch.setattr(
        ex, "evaluate_galaxy_psf", lambda path, exp, ccd, pos, **_: seen.append(pos) or "stop"
    )
    exposures(field).stamps(*GRID.sky((3.0, 4.0)), 51)
    for e, pos in enumerate(seen):
        assert np.allclose(pos, _wcs(e).all_world2pix([np.ravel(GRID.sky((3.0, 4.0)))], 1))
    assert len(seen) == 3


@pytest.mark.parametrize("size, side", [(51, 51), (ex.PATCH_SIZE, 101)])
def test_the_psf_goes_on_beyond_its_model(size, side):
    """A star whose light falls as r^-3.9, cut at 20 pixels as a fitted PSF is,
    gets back what it had beyond, wherever it lies in its pixel, and keeps its
    adaptive moments. This Moffat is 7% short of its power law at 15 pixels,
    and the wing starts from there."""
    star = galsim.Moffat(beta=1.95, fwhm=0.7).shear(g1=0.05, g2=-0.03)
    offsets = np.array([[0.4, -0.3], [-0.2, 0.45], [0.0, 0.0]])
    whole = np.stack([
        star.drawImage(nx=side, ny=side, scale=SCALE, offset=tuple(o)).array for o in offsets
    ]).astype(float)
    at = np.arange(side) - side // 2
    r = np.stack([np.hypot(at - x, at[:, None] - y) for x, y in offsets])
    middle = slice((side - 51) // 2, (side + 51) // 2)
    cut = np.where(r < 20, whole, 0)[:, middle, middle]
    out = ex.with_wing(cut, offsets, size)
    assert out.shape == whole.shape
    assert out.sum((1, 2)) == pytest.approx(1)
    beyond = r > 20
    assert (out * beyond).sum((1, 2)) == pytest.approx(
        (whole * beyond).sum((1, 2)) / whole.sum((1, 2)), rel=0.12
    )
    for a, b in zip(out, cut):
        a, b = (galsim.hsm.FindAdaptiveMom(galsim.ImageD(i.copy())) for i in (a, b))
        assert a.moments_sigma == pytest.approx(b.moments_sigma, rel=1e-6)
        assert a.observed_shape.g1 == pytest.approx(b.observed_shape.g1, abs=1e-6)


def test_right_ascension_wraps(tmp_path, monkeypatch):
    """On a tile centred at right ascension 0, galaxies on either side and next
    to the meridian have the shapes drawn, at positions between 0 and 360."""
    monkeypatch.setattr(f"{__name__}.TILE", "-000-277")
    monkeypatch.setattr(f"{__name__}.GRID", ex.PatchGrid("-000-277"))
    galaxies = [(x, 0.0, 20000.0, 0.5, 0.2, 0.0) for x in (-7.0, 0.05, 7.0)]
    root = draw(tmp_path / "meridian", galaxies)
    for t, rows in run(root, [(-7.0, 0.0), (7.0, 0.0)], (MID,)).items():
        found = positions(rows)
        assert np.all((rows["ra"] >= 0) & (rows["ra"] < 360)), t
        assert [near(found, x, y) for x, y, *_ in galaxies] == [1, 1, 1], (t, found)
        assert np.allclose(rows["g1"], 0.2, atol=0.05), (t, rows["g1"])


def test_a_cosmic_ray_on_a_galaxy_leaves_it_to_the_other_epochs(tmp_path, caplog):
    """A cosmic ray across a galaxy in one exposure, whose flags miss its
    edge, neither splits the galaxy nor enters its fit; the dropped epoch is
    counted under footprint_defect and does not pollute the fitted epochs'
    defect distances."""
    galaxy = [(2.0, 1.0, 6000.0, 0.4, 0.2, 0.0)]
    with caplog.at_level("INFO", logger=LOG.name):
        hit = run(draw(tmp_path / "hit", galaxy, ray=0), [(2.0, 1.0)], (MID,))
    line = next(m for m in caplog.messages if m.startswith("epoch cuts:"))
    counts = {k: int(v) for k, v in (w.split("=") for w in line.split()[2:])}
    assert counts["footprint_defect"] == 1
    clean = run(draw(tmp_path / "clean", galaxy), [(2.0, 1.0)], (MID,))
    for t in nm.METACAL_TYPES:
        assert len(positions(hit[t])) == len(positions(clean[t])) == 1, t
        assert hit[t]["g1"] == pytest.approx(clean[t]["g1"], abs=0.03), t
        assert hit[t]["flux"] == pytest.approx(clean[t]["flux"], rel=0.04), t
        assert hit[t]["n_epoch_interp"] == 0 and hit[t]["min_dist_interp"] == -1
        assert hit[t]["n_epoch_model"] == 2 and clean[t]["n_epoch_model"] == 3
        assert clean[t]["n_epoch_interp"] == 0 and clean[t]["min_dist_interp"] == -1


def test_the_workflow_accepts_a_chunk_with_a_failed_epoch(field, monkeypatch, caplog):
    """An epoch that fails to build is dropped and counted among the epochs
    considered, as the workflow's check of the log requires."""
    build, failed = sp.make_ngmix_observation, []

    def fail_once(gal, *args, **kwargs):
        if gal.shape == (sp.STAMP_SIZE,) * 2 and not failed:
            failed.append(True)
            raise RuntimeError("poisoned")
        return build(gal, *args, **kwargs)

    monkeypatch.setattr(sp, "make_ngmix_observation", fail_once)
    with caplog.at_level("INFO", logger=LOG.name):
        run(field, [(0.0, 3.0)], (MID,))
    line = next(m for m in caplog.messages if m.startswith("epoch cuts:"))
    counts = {k: int(v) for k, v in (w.split("=") for w in line.split()[2:])}
    assert counts["failed"] == 1 < counts["considered"]


def test_light_from_beyond_a_ccd_edge_gives_no_row(tmp_path):
    """Patches that a CCD's edge crosses find what the exposures that reach
    there show, and nothing along the edge."""
    x = 0.45 * NX * SCALE
    galaxies = [(x, 0.0, 4000.0, 0.3, 0.0, 0.0)]
    root = draw(tmp_path / "edge", galaxies)
    k = MID + round(x / CELL) * ex.N_SIDE
    for t, rows in run(root, [(x, 0.0)], (k - ex.N_SIDE, k)).items():
        found = positions(rows)
        assert near(found, x, 0.0) == 1 and len(found) <= 2, (t, found)


@pytest.mark.parametrize("ra0, u, expected", [
    (0.0001, 2.0, 359.9995), (359.9999, -2.0, 0.0005), (0.0, 1e-14, 0.0),
])
def test_right_ascension_stays_between_0_and_360(ra0, u, expected):
    ra, _ = ex.offset_sky(ra0, 45.0, u, 0.0)
    assert 0.0 <= ra < 360.0
    assert abs((ra - expected + 180.0) % 360.0 - 180.0) < 1e-3


def test_a_galaxy_whose_centre_no_exposure_shows_gives_no_row(tmp_path):
    """The only exposure ends 8 pixels from a bright galaxy: the part of its
    light that is still shown is brightest at the border of what is shown, and
    is no galaxy of its own."""
    x = _wcs(0).all_world2pix(*GRID.sky((0.0, 0.0)), 0)[0].item()
    for gap, n in ((8, 0), (20, 1)):
        root = draw(tmp_path / str(gap), [(0.0, 0.0, 4000.0, 0.3, 0.0, 0.0)],
                    n_exp=1, columns=round(x) + gap)
        for t, rows in run(root, [(0.0, 0.0)], (MID,)).items():
            found = positions(rows) if len(rows) else np.zeros((0, 2))
            assert (np.hypot(*found.T) < 3).sum() == n, (gap, t, found)


@pytest.mark.parametrize("gap", [6, 14])
@pytest.mark.parametrize("hlr", [0.3, 0.8])
def test_a_ccd_edge_beside_a_galaxy_leaves_its_shape(tmp_path, hlr, gap):
    """The first exposure's CCD ends ``gap`` pixels from a galaxy measured almost
    without noise. Metacalibration carries the missing light into the pixels
    beside the edge: an exposure that ends 6 pixels away takes no part, and one
    that ends 14 away does, so shapes and response are those of a CCD that
    goes on."""
    galaxy = [(0.0, 0.0, 1e6, hlr, 0.2, 0.1)]
    x = _wcs(0).all_world2pix(*GRID.sky((0.0, 0.0)), 0)[0].item()
    ends, goes_on = (
        run(draw(tmp_path / name, galaxy, columns=n), [(0.0, 0.0)], (MID,))
        for name, n in (("ends", round(x) + gap), ("goes_on", NX))
    )

    def shapes(cat):
        g = {t: [cat[t][k][np.nanargmax(cat[t]["flux"])] for k in ("g1", "g2")]
             for t in nm.METACAL_TYPES}
        return np.array(g["noshear"]), np.array([
            (g["1p"][0] - g["1m"][0]) / 0.02, (g["2p"][1] - g["2m"][1]) / 0.02,
        ])

    n_epoch = ends["noshear"]["n_epoch_model"][np.nanargmax(ends["noshear"]["flux"])]
    assert n_epoch == (2 if gap == 6 else 3)
    (g_a, r_a), (g_b, r_b) = shapes(ends), shapes(goes_on)
    assert g_a == pytest.approx(g_b, abs=1e-3)
    assert r_a == pytest.approx(r_b, abs=5e-3)


@pytest.mark.parametrize("ray", [None, 0])
def test_filtered_noise_is_the_noise_of_the_filtered_coadd(tmp_path, ray):
    """The thresholds' noise, from the metacalibration operator, is what a
    filtered coadd of pure noise measures, and the same on all five images,
    also where one epoch is left out."""
    root = draw(tmp_path / "noise", [(0.0, 0.0, 1e-6, 0.3, 0.0, 0.0)], ray=ray)
    ks = [MID + i * ex.N_SIDE + j for i in range(-1, 2) for j in range(-1, 2)]
    values = {(t, s): [] for t in range(5) for s in ("sigma_out", "sigma_ex")}
    for stamp in exposures(root).stamps(*GRID.sky(GRID.xy[ks]), ex.PATCH_SIZE, margin=sp.PATCH_MARGIN):
        obs = sp.build_observations(stamp, None)
        coadders = []

        def look(coadder, ims, owns):
            coadders.append((coadder, ims))
            return []

        with pytest.MonkeyPatch.context() as m:
            m.setattr(nm, "patch_rows", look)
            nm.detect_patch(obs, None)
        (coadder, ims), = coadders
        for (t, s), v in values.items():
            f_out, f_ex, _ = coadder.coadds(ims[t], t)
            f, sig = (f_out, coadder.sig_out) if s == "sigma_out" else (f_ex, coadder.sig_ex)
            v.append((f / sig[t])[30:-30, 30:-30])
    for key, v in values.items():
        assert np.std(v) == pytest.approx(1.0, abs=0.03), key


@pytest.mark.parametrize("kind, radius", [(pid.INTERPOLATED, 4), (pid.MISSING, 12.5)])
def test_an_epoch_is_left_out_at_the_same_sky_on_all_five_images(kind, radius):
    """Metacalibration shears an epoch's defects with the light around them:
    taken back to the unsheared sky, the hole in its weights sits on them on
    every image, also far from the patch's centre. Around missing light it
    reaches ``MISSING_LIGHT_REACH`` from the defect's edge."""
    n, at = ex.PATCH_SIZE, (127 + 70, 127 - 66)
    bmasks = np.zeros((2, n, n), dtype=np.int32)
    bmasks[1, at[0] - 1:at[0] + 2, at[1] - 1:at[1] + 2] = kind
    epochs = [pid.Epoch(np.eye(2) * SCALE, (127, 127))] * 2
    table = np.ones(len(pid.NOISE_SIGMAS))
    coadder = pid.Coadder(epochs, [1, 1], [1, 1], [table] * 2, [0.3] * 2, (n, n), bmasks)
    for wmap, unshear in zip(coadder.wmap, np.linalg.inv(pid.shear_matrices())):
        inside = np.argwhere(wmap[1, 5:-5, 5:-5] == 0) + 5
        assert np.sqrt(len(inside) / np.pi) == pytest.approx(radius, abs=1.5)
        v, u = (inside.mean(axis=0) - 127) * SCALE
        found = unshear @ (u, v) / SCALE + 127
        assert found[::-1] == pytest.approx(at, abs=0.35)


@pytest.mark.parametrize("backend", ["numba", "jax"])
@pytest.mark.usefixtures("small_jax_batches")
def test_a_patch_that_fails_leaves_the_others(field, monkeypatch, caplog, backend):
    pytest.importorskip("jax") if backend == "jax" else None
    build, failed = sp.make_ngmix_observation, []

    def fail(gal, *args, **kwargs):
        if gal.shape == (ex.PATCH_SIZE,) * 2 and len(failed) < 3:
            failed.append(True)
            raise RuntimeError("poisoned")
        return build(gal, *args, **kwargs)

    monkeypatch.setattr(sp, "make_ngmix_observation", fail)
    with caplog.at_level("INFO", logger=LOG.name):
        rows = run(field, [(0.0, 3.0)], backend=backend)["noshear"]
    assert any(f"patch {MID} not searched" in m for m in caplog.messages)
    y = GRID.plane(rows["ra"], rows["dec"])[:, 1]
    assert len(y) and np.all(y > CELL / 2 - 1)


def test_z_joins_every_row_where_it_is(field, monkeypatch):
    """With a z coadd that ends within the field, every galaxy stays one row on
    each image, at its place. Where z is, its flux is twice r's and the fit has
    both; beyond, the fit is r's. That z is another flux than r's doesn't
    make the epochs disagree."""
    monkeypatch.setattr(sp, "HscBand", ZBand)
    rows = run(field, [g[:2] for g in FIELD], z=str(field / "wcs.sqlite"))
    for t, b in rows.items():
        b = b[b["detected"] == 1]
        b = b[~ex.doubles(b["ra"], b["dec"])]
        found = GRID.plane(b["ra"], b["dec"])
        assert len(found) == len(FIELD), (t, found)
        for x, y, *_ in FIELD:
            assert near(found, x, y) == 1, (t, x, y, found)
        joint = b["hsc_z"] == 1
        assert np.array_equal(joint, found[:, 1] < CELL / 2 + 5), t
        assert joint.any() and not joint.all()
        assert np.allclose(b["flux_z"][joint] / b["flux"][joint], 2, rtol=0.1), t
        assert np.all(b["s2n"][joint] > b["s2n_r"][joint])
        assert np.isnan(b["flux_z"][~joint]).all()


def test_a_galaxy_too_faint_in_r_is_found_with_z(tmp_path, monkeypatch):
    """The search averages r and z: a red galaxy below the r threshold is a row
    on all five images once z is searched too, and is fitted in both."""
    faint = [(2.0, -4.0, 8.0, 0.3, 0.1, 0.0)]
    root = draw(tmp_path / "exp", faint)

    class Red(ZBand):
        galaxies = [(*faint[0][:2], 60.0, *faint[0][3:])]

        def patches(self, ra, dec, scale, noise):
            """As deep as r, for a galaxy of typical colour."""
            return super().patches(ra, dec, 1.0, noise)

    monkeypatch.setattr(sp, "HscBand", Red)
    rows = [(9.0, -8.0)]
    alone, both = (run(root, rows, patches=(MID,), z=path) for path in (None, "z"))
    for t in nm.METACAL_TYPES:
        assert near(GRID.plane(alone[t]["ra"], alone[t]["dec"]), 2.0, -4.0, 0.5) == 0, t
        found = GRID.plane(both[t]["ra"], both[t]["dec"])
        assert near(found, 2.0, -4.0, 0.5) == 1, t
        row = both[t][np.argmin(np.hypot(*(found - (2.0, -4.0)).T))]
        assert row["hsc_z"] == 1 and row["s2n"] > row["s2n_r"], t


def test_the_halo_of_a_large_galaxy_is_no_field_of_galaxies(tmp_path, monkeypatch):
    """Far out in a large galaxy its light brings noise peaks over the
    thresholds. Few are rows, on every image, and a faint galaxy among them is."""
    halo, faint = (0.0, 0.0, 8000.0, 4.0, 0.0, 0.0), (-5.0, 6.0, 350.0, 0.2, 0.0, 0.0)
    root = draw(tmp_path / "exp", [halo, faint])
    rows = run(root, [halo[:2]], (MID,))
    monkeypatch.setattr(pid, "NSIG_RISE", -np.inf)
    every = run(root, [halo[:2]], (MID,))
    for t, b in rows.items():
        found = positions(b)
        assert near(found, *halo[:2], 0.5) == near(found, *faint[:2], 0.3) == 1, (t, found)
    peaks, left = (sum(len(positions(b)) - 2 for b in r.values()) for r in (every, rows))
    assert peaks > 25 and left < peaks / 3


def test_small_galaxies_on_the_wing_of_a_bright_one_are_rows(tmp_path):
    """The brightest pixel of such a footprint lies at its rim, on the wing, and
    stands above nothing; its centre does."""
    bright = (0.0, 0.0, 20000.0, 0.8, 0.0, 0.0)
    small = [(3.5, 0.0, 600.0, 0.2, 0.0, 0.0), (-3.5, 0.0, 600.0, 0.2, 0.0, 0.0)]
    root = draw(tmp_path / "exp", [bright, *small])
    for t, b in run(root, [bright[:2]], (MID,)).items():
        assert [near(positions(b), *g[:2], 0.3) for g in small] == [1, 1], t


def test_rise_leaves_out_slopes_neighbours_and_changes_of_the_noise():
    """Also beside an epoch's edge, where the noise steps, even light is no detection."""
    y, x = np.mgrid[0:41, 0:41]
    image = 30.0 + 0.2 * (x - 20) - 0.1 * (y - 20)
    image[20, 20] += 4.0
    image[18:23, 27:32] += 100.0
    noise = np.where(x < 22, 1.0, 2.0)
    noise[:3] = 0.0
    assert pid.rise(image, noise, [20, 20], [20, 23], 5, 9) == pytest.approx([4.0, 0.0], abs=0.15)


def test_every_pixel_keeps_its_noise():
    """Overlapping stamps of any size see the same noise."""
    e = ex.Exposures.__new__(ex.Exposures)
    e._noise = np.random.default_rng(0).standard_normal((2, ex.NOISE_FIELD, ex.NOISE_FIELD))
    big, small = e.noise_at("1-2", 300, 40, 255), e.noise_at("1-2", 310, 37, 51)
    for b, s in zip(big, small):
        assert np.array_equal(b[112:163, 99:150], s)


@pytest.mark.parametrize("band", ["z", "g"])
def test_coadd_noise_is_correlated_as_the_coadds_are(band):
    """Unit variance, COADD_NOISE along rows and columns, COADD_NOISE_DIAG at
    the nearest diagonals, nothing further off axis, and one noise per pixel
    whatever the stamp."""
    e = ex.Exposures.__new__(ex.Exposures)
    e._noise = np.random.default_rng(0).standard_normal((2, ex.NOISE_FIELD, ex.NOISE_FIELD))
    n = e.coadd_noise_at("000.000", band, 2000, 2000, 2001)[0]
    assert abs(n.var() - 1) < 0.003
    for lag, r in enumerate(ex.COADD_NOISE[band], 1):
        d = ex.COADD_NOISE_DIAG[band] if lag == 1 else 0.0
        assert abs((n[lag:] * n[:-lag]).mean() - r) < 0.003
        assert abs((n[:, lag:] * n[:, :-lag]).mean() - r) < 0.003
        assert abs((n[lag:, lag:] * n[:-lag, :-lag]).mean() - d) < 0.003
        assert abs((n[lag:, :-lag] * n[:-lag, lag:]).mean() - d) < 0.003
    big, small = e.coadd_noise_at("000.000", band, 300, 40, 255), e.coadd_noise_at("000.000", band, 310, 37, 51)
    for b, s in zip(big, small):
        assert np.allclose(b[112:163, 99:150], s, atol=1e-3)


def test_a_neighbour_mask_follows_its_row():
    """On an epoch aligned with the patch's grid the mask is the patch's own."""
    labels = np.zeros((101, 101), dtype=int)
    labels[48:53, 48:53], labels[48:53, 60:64] = 1, 2
    mask = pid.neighbour_mask(pid.window(labels, 50, 50, pid.MASK_HALF), 1)
    row = pid.place(pid.Row(unshear=np.eye(2), mask=mask, scale=SCALE,
                            frac=np.zeros(2), epochs={"a"}), 0.0, 0.0)
    stamp = pid.Epoch(np.eye(2) * SCALE, (25, 25))
    masks, origins = pid.row_on_stamp(row, [stamp, stamp], ["a", "b"], (51, 51))
    assert np.array_equal(masks[0], mask[15:66, 15:66]) and masks[1].all()
    assert np.allclose(origins, 25)


def test_neighbour_mask_weights_move_smoothly_and_spare_isolated():
    """Shifting a neighbour mask edge by sub-pixel steps changes the summed
    weight smoothly rather than in whole-pixel jumps, and a stamp with no
    neighbours keeps its exact weights."""
    from shapepipe.modules.ngmix_package.numba_metacal import _masked_weights_nb

    side = 2 * pid.MASK_HALF + 1
    stamp = pid.Epoch(np.eye(2) * SCALE, (25, 25))

    # Straight vertical mask edge moved by sub-pixel steps in the detection grid.
    edge_mask = np.zeros((side, side), dtype=bool)
    edge_mask[:, pid.MASK_HALF + 5:] = True
    steps = np.linspace(0.0, 1.0, 21)
    sums = []
    for shift in steps:
        row = pid.place(pid.Row(unshear=np.eye(2), mask=edge_mask, scale=SCALE,
                                frac=np.array([0.0, shift]), epochs={"a"}), 0.0, 0.0)
        masks, _ = pid.row_on_stamp(row, [stamp], ["a"], (51, 51))
        sums.append(float((1.0 - masks[0]).sum()))
    diffs = np.diff(sums)
    assert np.all(diffs < 0.0)
    assert np.allclose(diffs, -51.0 / 20.0, atol=1e-12)

    # No neighbours: mask is identically zero and weights are bitwise unchanged.
    empty = np.zeros((side, side), dtype=bool)
    row = pid.place(pid.Row(unshear=np.eye(2), mask=empty, scale=SCALE,
                            frac=np.array([0.37, -0.41]), epochs={"a"}), 0.13, -0.29)
    masks, _ = pid.row_on_stamp(row, [stamp], ["a"], (51, 51))
    assert np.array_equal(masks[0], np.zeros((51, 51), dtype=np.float64))
    wts = np.full((1, 51, 51), 3.141592653589793, dtype=np.float64)
    out = _masked_weights_nb(wts, np.array([0], dtype=np.int64), masks)
    assert np.array_equal(out, wts)


def _step_weight_stamp(weight_left, weight_right):
    """Build a 2-epoch 51x51 stamp whose weight steps across the middle."""
    import galsim
    import ngmix

    n = 51
    cen = (n - 1) / 2.0
    jmat = np.eye(2) * SCALE
    wcs = galsim.JacobianWCS(*jmat.ravel())
    gal = galsim.Exponential(half_light_radius=0.4, flux=500.0).shear(g1=0.15, g2=-0.08)
    psf = galsim.Moffat(beta=3.0, fwhm=0.68)
    img = galsim.Convolve(gal, psf).drawImage(nx=n, ny=n, wcs=wcs, dtype=np.float64).array
    psf_im = psf.drawImage(nx=n, ny=n, wcs=wcs, dtype=np.float64).array
    psf_im /= psf_im.sum()
    rng = np.random.default_rng(19)
    obs_list = ngmix.ObsList()
    for _ in range(2):
        w = np.empty((n, n), dtype=np.float64)
        w[:, : n // 2] = weight_left
        w[:, n // 2 :] = weight_right
        jac = ngmix.Jacobian(row=cen, col=cen, dudcol=SCALE, dudrow=0.0, dvdcol=0.0, dvdrow=SCALE)
        psf_obs = ngmix.Observation(image=psf_im.copy(), weight=np.ones((n, n)), jacobian=jac)
        obs_list.append(ngmix.Observation(
            image=img + rng.normal(0.0, 0.2, size=(n, n)),
            weight=w,
            noise=rng.normal(0.0, 0.2, size=(n, n)),
            jacobian=jac,
            psf=psf_obs,
            meta={"psf_sigma": 0.68 / 2.3548200450309493},
        ))
    return obs_list


def test_isolated_weight_step_keeps_exact_fit_and_aperture():
    """An isolated stamp with a 4x weight step gives bitwise the same fit and
    aperture flux as unmasked weights in both numba and JAX."""
    import jax.numpy as jnp
    from shapepipe.modules.ngmix_package import aperture
    from shapepipe.modules.ngmix_package.batches import epoch_bands, obs_arrays, row_arrays
    from shapepipe.modules.ngmix_package.jax_backend import (
        JaxEngine, _aperture_fluxes_single, _fit_cold,
    )
    from shapepipe.modules.ngmix_package.jax_fitter import make_sky_coords
    from shapepipe.modules.ngmix_package.ngmix import get_prior

    obs_list = _step_weight_stamp(4.0, 1.0)
    names = ["0", "1"]
    side = 2 * pid.MASK_HALF + 1
    row = pid.place(pid.Row(
        type=0, unshear=np.eye(2), mask=np.zeros((side, side), dtype=bool),
        scale=0.17862, frac=np.array([0.23, -0.31]), epochs=set(names),
        status=1, nu=20.0, area=30,
    ), 0.0, 0.0)

    # Numba: metacal_fit_per_image vs direct fit + aperture on unmasked weights.
    prior = get_prior(SCALE, np.random.RandomState(5))
    slots, _, _ = nm.metacal_fit_per_image(obs_list, names, prior, [row])
    got_nb = slots[0]["noshear"]

    arrays = obs_arrays(obs_list)
    ims, sigma, nvf = nm._metacal_epochs(
        arrays, noise_table=False, psf_sigmas=[o.meta.get("psf_sigma") for o in obs_list],
    )
    wts = arrays["weight"] / nvf[:, None, None]
    psf_T = 2.0 * sigma * sigma
    epochs = pid.stamp_epochs(arrays["jac"], arrays["offset"], (51, 51))
    bands, use, masks, origins = pid.prepare_row_for_stamp(row, epochs, names, (51, 51))
    vs, us = nm._sky_grids_nb(51, 51, np.ascontiguousarray(origins, dtype=np.float64),
                              np.ascontiguousarray(arrays["jac"], dtype=np.float64), use)
    areas = np.array([o.jacobian.area for o in obs_list])
    ref_nb = nm.fit_bands(ims[0, use], wts[use], vs, us, areas[use], psf_T[use], prior, bands)
    ref_nb.update(aperture.columns(
        ims[0, use], wts[use], arrays["jac"][use], origins - 25.0,
        psf_T[use] / 2.0, epoch_bands(len(use), len(bands)), ref_nb, bands,
    ))
    for k in ("g", "T", "flux", "flux_ap", "flux_ap_err"):
        assert np.array_equal(got_nb[k], ref_nb[k]), k

    # JAX: fit_rows with empty mask vs direct _fit_cold + _aperture_fluxes_single on unmasked weights.
    engine = JaxEngine(batch_size=1)
    r_arr = row_arrays(ims[0, use], wts[use], masks, arrays["jac"][use],
                       origins - 25.0, sigma[use] ** 2, n_hsc=0)
    got_jx = engine.run([r_arr], [SCALE], "fit_rows")[0]

    vs_j, us_j, areas_j = make_sky_coords(51, jnp.asarray(arrays["jac"][use][None]),
                                          jnp.asarray((origins - 25.0)[None]))
    irr_j = jnp.asarray((sigma[use] ** 2)[None])
    bid_j = jnp.zeros((1, len(use)), dtype=jnp.int32)
    ref_res = _fit_cold(
        jnp.asarray(ims[0, use][None]), jnp.asarray(wts[use][None]),
        vs_j, us_j, areas_j, irr_j, bid_j, 1, jnp.asarray([SCALE]),
    )
    ref_ap, ref_ap_err = _aperture_fluxes_single(
        jnp.asarray(ims[0, use]), jnp.asarray(wts[use]),
        vs_j[0], us_j[0], areas_j[0], irr_j[0], bid_j[0],
        ref_res["pars"][0], ref_res["pars_cov"][0], ref_res["flags"][0], 1,
    )
    assert np.array_equal(got_jx["pars"], np.asarray(ref_res["pars"][0]))
    assert np.array_equal(got_jx["flux_ap"][0], np.asarray(ref_ap[0]))
    assert np.array_equal(got_jx["flux_ap_err"][0], np.asarray(ref_ap_err[0]))
    assert np.allclose(got_nb["g"], got_jx["g"], atol=1e-4)
    assert got_nb["flux_ap"] == pytest.approx(float(got_jx["flux_ap"][0]), rel=1e-4)
    assert got_nb["flux_ap_err"] == pytest.approx(float(got_jx["flux_ap_err"][0]), rel=1e-4)


def test_neighbour_aperture_uses_half_mask_threshold_and_backends_agree():
    """With a sub-pixel neighbour mask, aperture photometry takes full weight
    where mask < 0.5 and zero elsewhere, and numba and JAX agree."""
    from shapepipe.modules.ngmix_package import aperture
    from shapepipe.modules.ngmix_package.batches import epoch_bands, obs_arrays, row_arrays
    from shapepipe.modules.ngmix_package.jax_backend import JaxEngine
    from shapepipe.modules.ngmix_package.ngmix import get_prior

    obs_list = _step_weight_stamp(1.0, 1.0)
    names = ["0", "1"]
    side = 2 * pid.MASK_HALF + 1
    nb_mask = np.zeros((side, side), dtype=bool)
    rr, cc = np.indices((side, side))
    nb_mask[rr + cc >= 2 * pid.MASK_HALF + 4] = True
    row = pid.place(pid.Row(
        type=0, unshear=np.eye(2), mask=nb_mask,
        scale=0.17862, frac=np.array([0.0, 0.35]), epochs=set(names),
        status=1, nu=20.0, area=30,
    ), 0.0, 0.0)

    arrays = obs_arrays(obs_list)
    ims, sigma, nvf = nm._metacal_epochs(
        arrays, noise_table=False, psf_sigmas=[o.meta.get("psf_sigma") for o in obs_list],
    )
    wts = arrays["weight"] / nvf[:, None, None]
    epochs = pid.stamp_epochs(arrays["jac"], arrays["offset"], (51, 51))
    _, use, masks, origins = pid.prepare_row_for_stamp(row, epochs, names, (51, 51))
    assert np.any((masks > 0.0) & (masks < 0.5))
    assert np.any((masks > 0.5) & (masks < 1.0))

    prior = get_prior(SCALE, np.random.RandomState(5))
    got_nb = nm.metacal_fit_per_image(obs_list, names, prior, [row])[0][0]["noshear"]
    got_jx = JaxEngine(batch_size=1).run([row_arrays(
        ims[0, use], wts[use], masks, arrays["jac"][use],
        origins - 25.0, sigma[use] ** 2, n_hsc=0,
    )], [SCALE], "fit_rows")[0]

    # Aperture matches hard mask < 0.5 on full weights, not soft weights.
    hard_w = np.where(masks < 0.5, wts[use], 0.0)
    soft_w = wts[use] * (1.0 - masks)
    exp_f, exp_e = aperture.fluxes(
        ims[0, use], hard_w, arrays["jac"][use], origins - 25.0,
        sigma[use] ** 2, epoch_bands(len(use), 0), got_nb["pars"], got_nb["pars_cov"],
    )
    soft_f, soft_e = aperture.fluxes(
        ims[0, use], soft_w, arrays["jac"][use], origins - 25.0,
        sigma[use] ** 2, epoch_bands(len(use), 0), got_nb["pars"], got_nb["pars_cov"],
    )
    assert got_nb["flux_ap"] == pytest.approx(float(exp_f[0]), rel=1e-12)
    assert got_nb["flux_ap_err"] == pytest.approx(float(exp_e[0]), rel=1e-12)
    assert got_nb["flux_ap_err"] != pytest.approx(float(soft_e[0]), rel=1e-2)

    assert np.allclose(got_nb["g"], got_jx["g"], atol=1e-4)
    assert got_nb["flux_ap"] == pytest.approx(float(got_jx["flux_ap"][0]), rel=1e-4)
    assert got_nb["flux_ap_err"] == pytest.approx(float(got_jx["flux_ap_err"][0]), rel=1e-4)


def test_exposure_wcs_log_names_are_sorted(tmp_path):
    """Logs written in different exposure completion orders return the same
    sorted exposure names."""
    from sqlitedict import SqliteDict

    a, b = str(tmp_path / "a.sqlite"), str(tmp_path / "b.sqlite")
    with SqliteDict(a, autocommit=True) as db:
        for k in ("2000003", "2000001", "2000002"):
            db[k] = {}
    with SqliteDict(b, autocommit=True) as db:
        for k in ("2000002", "2000003", "2000001"):
            db[k] = {}
    log_a, log_b = sp.ExposureWCSLog(a), sp.ExposureWCSLog(b)
    try:
        assert log_a.names() == ["2000001", "2000002", "2000003"]
        assert log_a.names() == log_b.names()
    finally:
        log_a.close()
        log_b.close()


def test_distant_per_image_detection_uses_faint_fallback_psf_colour(field, tmp_path):
    """A detection farther than 1 arcsec from its nearest tile object does not
    inherit that neighbour's PSF colour; it receives the faint-end (r = 25)
    fallback colour moments."""
    from tael.colour_term import (
        MW_DUST_DBLN_HSC_G_PER_EBV,
        MW_DUST_DBLN_HSC_Z_PER_EBV,
        MW_DUST_DBLN_PER_EBV,
        MW_DUST_DVDCR_PER_EBV,
        galaxy_fallback_spectral_moments,
    )

    faint = {k: float(v[0]) for k, v in galaxy_fallback_spectral_moments(np.array([25.0])).items()}

    exp = exposures(field)
    seen_sed = []
    orig_stamps = exp.stamps

    def record_stamps(ra, dec, size, sed=None, **kwargs):
        if sed is not None:
            seen_sed.append((np.asarray(ra), np.asarray(dec), sed))
        return orig_stamps(ra, dec, size, sed=sed, **kwargs)

    exp.stamps = record_stamps
    # Only the first galaxy of FIELD is in the tile catalogue; the others sit > 1" away.
    ra_tile, dec_tile = GRID.sky(np.array([FIELD[0][:2]], dtype=float))
    out = tmp_path / "run"
    out.mkdir()
    cat = out / "cat.fits"
    table = fits.BinTableHDU.from_columns([
        fits.Column("NUMBER", "K", array=np.array([1])),
        fits.Column("XWIN_WORLD", "D", array=ra_tile),
        fits.Column("YWIN_WORLD", "D", array=dec_tile),
        fits.Column("VIGNET", "2601E", dim="(51,51)", array=np.zeros((1, 51, 51))),
        fits.Column("SEG_VIGNET", "2601J", dim="(51,51)", array=np.ones((1, 51, 51))),
        fits.Column("FLUX_AUTO", "D", array=np.ones(1)),
    ])
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns([]), table]).writeto(cat)
    module = sp.Ngmix(
        str(cat), str(out), TILE, 30.0, LOG, exp,
        sed={
            "b_ln": np.array([0.045]),
            "v_dcr_45": np.array([0.009]),
            "b_ln_hsc_g": np.array([-0.03]),
            "b_ln_hsc_z": np.array([-0.001]),
            "valid": np.array([True]),
        },
        id_obj_min=MID + 1, id_obj_max=MID + 1, backend="numba",
    )
    module.process()
    assert seen_sed
    ra, dec, sed = seen_sed[0]
    xy = GRID.plane(ra, dec)
    d = np.hypot(*(xy - FIELD[0][:2]).T)
    near_mask = d <= 1.0
    far_mask = d > 1.0
    assert near_mask.any() and far_mask.any()
    np.testing.assert_allclose(sed["b_ln"][near_mask], 0.045)
    np.testing.assert_allclose(sed["b_ln"][far_mask], faint["b_ln"])
    np.testing.assert_allclose(sed["v_dcr_45"][far_mask], faint["v_dcr_45"])
    np.testing.assert_allclose(sed["b_ln_hsc_g"][far_mask], faint["b_ln_hsc_g"])
    np.testing.assert_allclose(sed["b_ln_hsc_z"][far_mask], faint["b_ln_hsc_z"])
    assert np.all(sed["valid"])

    # When sed carries Galactic E(B-V), distant fallback detections are reddened too.
    seen_sed.clear()
    out2 = tmp_path / "run_dust"
    out2.mkdir()
    ebv = 0.08
    module2 = sp.Ngmix(
        str(cat), str(out2), TILE, 30.0, LOG, exp,
        sed={
            "b_ln": np.array([0.045]),
            "v_dcr_45": np.array([0.009]),
            "b_ln_hsc_g": np.array([-0.03]),
            "b_ln_hsc_z": np.array([-0.001]),
            "valid": np.array([True]),
            "ebv": np.array([ebv]),
        },
        id_obj_min=MID + 1, id_obj_max=MID + 1, backend="numba",
    )
    module2.process()
    _, _, sed2 = seen_sed[0]
    np.testing.assert_allclose(sed2["b_ln"][far_mask], faint["b_ln"] + MW_DUST_DBLN_PER_EBV * ebv)
    np.testing.assert_allclose(sed2["v_dcr_45"][far_mask], faint["v_dcr_45"] + MW_DUST_DVDCR_PER_EBV * ebv)
    np.testing.assert_allclose(sed2["b_ln_hsc_g"][far_mask], faint["b_ln_hsc_g"] + MW_DUST_DBLN_HSC_G_PER_EBV * ebv)
    np.testing.assert_allclose(sed2["b_ln_hsc_z"][far_mask], faint["b_ln_hsc_z"] + MW_DUST_DBLN_HSC_Z_PER_EBV * ebv)


def _isolated(galaxy):
    """A noise-free one-epoch stamp of ``galaxy`` at its centre, and its five rows."""
    wcs, n = galsim.JacobianWCS(-SCALE, 0.0, 0.0, SCALE), sp.STAMP_SIZE
    psf = PSF.drawImage(nx=n, ny=n, wcs=wcs).array
    image = galsim.Convolve(galaxy, PSF).drawImage(nx=n, ny=n, wcs=wcs).array
    stamp = sp.Postage_stamp()
    stamp.gals, stamp.psfs, stamp.jacobs = [image], [psf], [wcs]
    stamp.psf_sigmas = [nm.psf_sigma(psf, np.array([[-SCALE, 0.0], [0.0, SCALE]]))[0]]
    stamp.weights, stamp.bkg_rms = [np.ones_like(image)], [np.ones_like(image)]
    stamp.flags = [np.zeros(image.shape, np.int32)]
    stamp.offsets, stamp.psf_offsets = [np.zeros(2)], [np.zeros(2)]
    stamp.unit_noise = [[np.zeros_like(image)] * 2]
    stamp.epoch_names, stamp.ra, stamp.dec, stamp.ccd = ["e"], [0.0], [0.0], 0
    rows = [
        pid.place(pid.Row(
            type=t, sky=np.zeros(2), unshear=unshear, status=0, nu=1e3, area=1,
            scale=SCALE, mask=np.zeros((2 * pid.MASK_HALF + 1,) * 2, bool),
            frac=np.zeros(2), epochs={"e"},
        ), 0.0, 0.0)
        for t, unshear in enumerate(np.linalg.inv(pid.shear_matrices()))
    ]
    return stamp, rows


@pytest.mark.decision("postage_stamp_size")
@pytest.mark.parametrize("hlr, m_range", [(0.5, (0.0, 1e-3)), (1.9, (-0.05, -0.015))])
def test_an_isolated_galaxy_reads_its_shear_unless_the_stamp_cuts_it(hlr, m_range):
    """A galaxy sheared by +-0.02 at two orientations, without noise. A small
    one reads its shear to the shear's second order, +3e-4; one whose light
    runs over the edge of the stamp reads it 3% low."""
    g = {}
    for gamma in (0.02, -0.02):
        for beta in (0.0, 90.0):
            gal = galsim.Exponential(half_light_radius=hlr, flux=1e5)
            gal = gal.shear(g=0.3, beta=beta * galsim.degrees).shear(g1=gamma, g2=0.0)
            stamp, rows = _isolated(gal)
            slot = sp.do_per_image_metacal(stamp, *sp.object_prior(stamp), rows).rows[0]
            assert all(slot[t]["flags"] == 0 for t in slot)
            g[gamma, beta] = (
                slot["noshear"]["g"][0], (slot["1p"]["g"][0] - slot["1m"]["g"][0]) / 0.02,
            )
    shear = np.mean([g[0.02, b][0] - g[-0.02, b][0] for b in (0.0, 90.0)]) / 0.04
    m = shear / np.mean([r for _, r in g.values()]) - 1
    assert m_range[0] < m < m_range[1], m


def test_dropped_overscan_epoch_counts_footprint_defect_and_not_noisefill(
    tmp_path, caplog
):
    """A galaxy whose centre sits on a wide defect in one of three epochs has
    that epoch dropped by keep_epochs: footprint_defect counts it, and
    min_dist_noisefill stays -1 rather than 0 from the dropped epoch."""
    galaxies = [(0.0, 3.0, 4000.0, 0.3, 0.0, 0.0)]
    root = draw(tmp_path / "overscan", galaxies)
    # Mask a wide band covering the galaxy's centre on exposure 0 (like an
    # untrimmed CCD's overscan margin) while leaving edge pixels valid so the
    # 51x51 stamp is still extracted and then dropped by keep_epochs.
    ra, dec = GRID.sky((0.0, 3.0))
    px, py = _wcs(0).all_world2pix(np.column_stack([ra, dec]), 0)[0]
    cy = int(round(py))
    for kind, val in (("flag", 1), ("weight", 0.0)):
        path = root / f"{kind}-200-0.fits"
        with fits.open(path, mode="update") as hdul:
            hdul[0].data[cy - 10:cy + 10, :] = val
    with caplog.at_level("INFO", logger=LOG.name):
        rows = run(root, [(0.0, 3.0)], (MID,))["noshear"]
    assert len(rows) == 1
    assert rows[0]["n_epoch_model"] == 2
    assert rows[0]["min_dist_noisefill"] == -1.0
    line = next(m for m in caplog.messages if m.startswith("epoch cuts:"))
    counts = {k: int(v) for k, v in (w.split("=") for w in line.split()[2:])}
    assert counts["footprint_defect"] == 1
    assert counts["considered"] == 3
    assert counts["objects_emptied"] == 0
    assert counts["patches_not_searched"] == 0
    assert counts["ccds_without_psf"] == 0


def test_shear_free_ivar_columns_are_flux_invariant_and_match_sky(tmp_path):
    """NGMIX_IVAR_R equals the sum of kept exposure sky ivars in uJy^-2 arcsec^2
    and is independent of galaxy flux (bright vs faint galaxy at the same sky
    depth gives identical ivar_r and exp_ivar_k)."""
    from shapepipe.modules.tractor_package.calibration import counts_to_ujy_factor

    galaxies = [
        (-4.0, 2.0, 1500.0, 0.3, 0.0, 0.0),
        (4.0, 2.0, 15000.0, 0.5, 0.2, -0.1),
    ]
    root = draw(tmp_path / "ivar", galaxies, n_exp=3)
    # Give each exposure a distinct background_rms (>= 1.0 to match drawn noise)
    rms_by_exp = {200: 1.0, 201: 2.0, 202: 1.5}
    for exp_id, rms in rms_by_exp.items():
        path = root / f"background_rms-{exp_id}-0.fits"
        with fits.open(path, mode="update") as hdul:
            hdul[0].data[:] = rms

    rows = run(root, [g[:2] for g in galaxies], (MID,))["noshear"]
    rows = rows[rows["detected"] == 1]
    assert len(rows) == 2

    s_r = float(counts_to_ujy_factor("r", 0.0))
    expected_by_exp = {
        200 + e: (1.0 / rms_by_exp[200 + e] ** 2) * (SCALE * (1 + 0.01 * e)) ** 2 / (s_r ** 2)
        for e in range(3)
    }
    expected_total = sum(expected_by_exp.values())

    for row in rows:
        np.testing.assert_allclose(row["ivar_r"], expected_total, rtol=1e-4)
        exp_map = {
            int(row[f"exp_id_{k}"]): float(row[f"exp_ivar_{k}"])
            for k in range(1, 13) if int(row[f"exp_id_{k}"]) >= 0
        }
        assert set(exp_map) == set(expected_by_exp)
        for eid, exp_iv in expected_by_exp.items():
            np.testing.assert_allclose(exp_map[eid], exp_iv, rtol=1e-4)
    # Flux/size/shear invariance: faint and bright galaxies have identical ivar_r
    np.testing.assert_allclose(rows[0]["ivar_r"], rows[1]["ivar_r"], rtol=1e-6)


def test_decide_uses_shared_segment_and_is_orientation_invariant():
    """``decide`` handles scalar noise maps, splits peaks by saddle depth via
    ``utilities.detection.segment``, and is invariant under flips/rotations."""
    rng = np.random.default_rng(17)
    y, x = np.mgrid[:64, :64]
    f_out = rng.normal(0.0, 0.5, (64, 64))
    # Close pair with a genuine saddle (> DEPTH sigma) and an isolated object.
    for cy, cx, amp in ((20.0, 20.0, 25.0), (20.0, 26.0, 18.0), (45.0, 42.0, 30.0)):
        f_out += amp * np.exp(-0.5 * ((y - cy) ** 2 + (x - cx) ** 2) / 1.5 ** 2)
    f_ex = f_out.copy()
    labels, status = pid.decide(f_out, 1.0, f_ex, 1.0)
    assert len(status) == 3
    for turn in (np.transpose, np.flipud, np.rot90):
        t_labels, t_status = pid.decide(turn(f_out), 1.0, turn(f_ex), 1.0)
        assert len(t_status) == len(status)
        pairs = np.unique(
            np.column_stack([turn(labels).ravel(), t_labels.ravel()]), axis=0
        )
        assert len(pairs) == len(np.unique(labels)) == len(np.unique(t_labels))
        assert (pairs[pairs[:, 0] <= 0, 0] == pairs[pairs[:, 0] <= 0, 1]).all()
