"""Per-image detection decides rows on each metacalibrated image, never on the tile.

The tile catalogue only says where stamps are cut. These tests render
multi-epoch scenes with an elliptical PSF and check that each image's rows
are the objects it detects, each found exactly once whatever the tile rows
around it, and that the noise the thresholds use is the noise the filtered
coadd carries.
"""

import logging

import galsim
import numpy as np
import pytest
from ngmix import Jacobian
from ngmix.observation import Observation, ObsList

from shapepipe.modules.ngmix_package import numba_metacal as nm
from shapepipe.modules.ngmix_package.ngmix import (
    COSMIC_RAY,
    get_prior,
    make_ngmix_observation,
)
from shapepipe.modules.ngmix_package import per_image_detection as pid

DIM = 51
SCALE = 0.187
SIGMA_PIX = 1.0
PSF = galsim.Moffat(beta=3.0, fwhm=0.7).shear(g1=0.08, g2=0.03)


def _jacobians(n_epoch):
    """Epoch Jacobians: rotated, slightly rescaled and flipped like MegaCam's."""
    out = []
    for e in range(n_epoch):
        th = 0.4 * e
        s = SCALE * (1.0 + 0.01 * e)
        c, d = np.cos(th), np.sin(th)
        out.append(galsim.JacobianWCS(-s * c, s * d, s * d, s * c))
    return out


def scene(objects, centre=(0.0, 0.0), seed=0, n_epoch=3, streak=None):
    """Observations of ``objects`` on stamps centred on ``centre``.

    ``objects`` are ``(u, v, flux, hlr, g1, g2)`` with ``(u, v)`` [arcsec] on
    the sky; ``centre`` is the tile row's sky position, the Jacobian origin
    at the stamp centre. ``streak``, ``(row, col)``, puts a cosmic ray 13
    pixels long there in the first epoch, whose flags miss the pixels at its
    edge, and builds that epoch's observation as the module does.
    """
    rng = np.random.RandomState(seed)
    cen = (DIM - 1) / 2.0
    obs = ObsList()
    for wcs in _jacobians(n_epoch):
        img = rng.normal(scale=SIGMA_PIX, size=(DIM, DIM))
        for u, v, f, h, g1, g2 in objects:
            gal = galsim.Exponential(half_light_radius=h, flux=f).shear(g1=g1, g2=g2)
            img += galsim.Convolve(gal.shift(u - centre[0], v - centre[1]), PSF).drawImage(
                nx=DIM, ny=DIM, wcs=wcs
            ).array
        pim = PSF.drawImage(nx=DIM, ny=DIM, wcs=wcs).array
        jac = Jacobian(row=cen, col=cen, wcs=wcs)
        psf = Observation(pim, weight=np.full((DIM, DIM), 1e10), jacobian=jac)
        if streak is not None and len(obs) == 0:
            row, col = streak
            flag = np.zeros((DIM, DIM), dtype=int)
            flag[row, col - 6 : col + 7] = COSMIC_RAY
            img[row - 1 : row + 2, col - 7 : col + 8] += 300.0
            obs.append(make_ngmix_observation(
                img, np.ones_like(img), flag, pim, wcs, rng,
                bkg_rms=np.full_like(img, SIGMA_PIX), offset=(0.0, 0.0),
                blend_handling="none", metacal_noise="fusion",
            ))
            continue
        obs.append(Observation(
            img, weight=np.full((DIM, DIM), 1.0 / SIGMA_PIX ** 2), jacobian=jac,
            psf=psf, noise=rng.normal(scale=SIGMA_PIX, size=img.shape),
        ))
    return obs


def rows_of(obs, neighbours=None):
    """Each image's rows as sky positions [arcsec] relative to the stamp centre."""
    rows, _, _ = nm.metacal_fit_per_image(
        obs, PRIOR, "fusion", pid.Candidate(neighbours)
    )
    for r in rows:
        for t in nm.METACAL_TYPES:
            assert not r[t].get("detected") or r[t]["flags"] == 0, (t, r[t])
    return {
        t: [
            (r[t]["det_u"], r[t]["det_v"]) for r in rows if r[t].get("detected")
        ]
        for t in nm.METACAL_TYPES
    }


PRIOR = get_prior(SCALE, np.random.RandomState(1))
PAIR = [(-1.0, 0.0, 1500.0, 0.3, 0.1, 0.0), (1.0, 0.0, 1200.0, 0.3, -0.1, 0.05)]


def _near(found, u, v, tol=0.25):
    return sum(np.hypot(a - u, b - v) < tol for a, b in found)


@pytest.mark.parametrize("streak", [None, (25, 25)])
def test_filtered_noise_is_the_noise_of_the_filtered_coadd(streak):
    """The thresholds' noise, from the metacalibration operator, is what a
    filtered coadd of pure-noise epochs measures, and the same on all five
    images, also where one epoch is left out."""
    vals = {t: {"out": [], "ex": []} for t in range(5)}
    coadder = None
    for k in range(60):
        obs = scene([], seed=100 + k, streak=streak)
        ims, _, _, coadder = nm.per_image_decisions(obs, "fusion")
        for t in range(5):
            vals[t]["out"].append((coadder.coadd(ims[t], coadder.sigma_out) / coadder.sig_out)[10:-10, 10:-10])
            vals[t]["ex"].append((coadder.coadd(ims[t], coadder.sigma_ex) / coadder.sig_ex)[10:-10, 10:-10])
    for t in range(5):
        for key in ("out", "ex"):
            measured = np.std(np.array(vals[t][key]))
            # 60 stamps of 31 x 31 correlated pixels: a few percent.
            assert abs(measured - 1.0) < 0.05, (t, key, measured)
    left_out = coadder.wmap[0] == 0
    assert left_out[25, 25] == (streak is not None)


def test_a_cosmic_ray_is_no_row():
    """A cosmic ray of one epoch whose flags miss its edge gives no row, and
    the galaxy beside it keeps its one row."""
    galaxy = (0.0, 0.0) + PAIR[0][2:]
    for t, pos in rows_of(scene([galaxy], seed=8, streak=(37, 25))).items():
        assert len(pos) == 1 and _near(pos, 0.0, 0.0) == 1, (t, pos)


def test_a_cosmic_ray_on_a_galaxy_leaves_it_to_the_other_epochs():
    """A cosmic ray across a galaxy in one epoch neither splits it nor
    enters its fit: the row and its shape are those of the other epochs."""
    galaxy = (0.0, 0.0, 6000.0, 0.4, 0.2, 0.0)
    hit = scene([galaxy], seed=9, streak=(25, 25))
    clean = ObsList()
    for o in hit[1:]:
        clean.append(o)
    got, want = (
        nm.metacal_fit_per_image(o, PRIOR, "fusion", pid.Candidate())[0]
        for o in (hit, clean)
    )
    assert len(got) == len(want) == 1
    for t in nm.METACAL_TYPES:
        assert np.allclose(got[0][t]["g"], want[0][t]["g"], atol=5e-3), t
        assert got[0][t]["flux"] == pytest.approx(want[0][t]["flux"], rel=1e-2), t


def test_a_pair_the_tile_merged_gives_two_rows():
    """One tile row at the pair's midpoint: each image finds both members."""
    found = rows_of(scene(PAIR, seed=1))
    for t, pos in found.items():
        assert len(pos) == 2, (t, pos)
        assert _near(pos, -1.0, 0.0) == 1 and _near(pos, 1.0, 0.0) == 1, (t, pos)


def test_each_object_is_a_row_of_exactly_one_tile_row():
    """Two tile rows on the pair: each member is a row of the row whose
    Voronoi cell holds it, and of no other."""
    a = rows_of(scene(PAIR, centre=(-1.0, 0.0), seed=2), neighbours=[(2.0, 0.0)])
    b = rows_of(scene(PAIR, centre=(1.0, 0.0), seed=2), neighbours=[(-2.0, 0.0)])
    for t in nm.METACAL_TYPES:
        assert len(a[t]) == 1 and _near(a[t], 0.0, 0.0) == 1, (t, a[t])
        assert len(b[t]) == 1 and _near(b[t], 0.0, 0.0) == 1, (t, b[t])


def test_a_spurious_tile_row_changes_no_row():
    """A tile row on empty sky beside an object owns nothing, and the
    object's rows are those it has without that tile row."""
    obs = scene([(0.0, 0.0) + PAIR[0][2:]], seed=3)
    alone = rows_of(obs)
    with_spurious = rows_of(obs, neighbours=[(4.0, 3.0)])
    assert alone == with_spurious
    spurious = rows_of(
        scene([(0.0, 0.0) + PAIR[0][2:]], centre=(4.0, 3.0), seed=3),
        neighbours=[(-4.0, -3.0)],
    )
    assert all(len(p) == 0 for p in spurious.values()), spurious


def test_light_cut_by_the_stamp_edge_is_no_row():
    """A bright galaxy outside the stamp, in its own tile row's cell, shows a
    wing at the stamp's edge that is nearer this tile row than its own: no
    image makes a row of it."""
    obs = scene([(0.0, 0.0) + PAIR[0][2:], (9.6, 0.0, 4e6, 1.5, 0.0, 0.0)], seed=6)
    for t, pos in rows_of(obs, neighbours=[(9.6, 0.0)]).items():
        assert len(pos) == 1 and _near(pos, 0.0, 0.0) == 1, (t, pos)


@pytest.mark.parametrize("shift", [(0.4, 0.0), (0.0, -0.7), (0.5, 0.5)])
def test_rows_do_not_depend_on_where_the_tile_put_the_object(shift):
    """Moving the tile row (and so the stamp) leaves each image's rows where
    they are on the sky."""
    ref = rows_of(scene(PAIR, seed=4))
    moved = rows_of(scene(PAIR, centre=shift, seed=4))
    for t in nm.METACAL_TYPES:
        assert len(moved[t]) == len(ref[t]) == 2, t
        for u, v in ref[t]:
            assert _near(moved[t], u - shift[0], v - shift[1], tol=0.05) == 1, (t, u, v)


def test_the_tile_segmentation_masks_nothing(tmp_path, monkeypatch):
    """With the switch on, the observations carry no neighbour treatment from
    the tile's segmentation: every mask comes from the image's own decisions."""
    from shapepipe.modules.ngmix_package import ngmix as sp
    from shapepipe.pipeline.sqlite_store import write_sqlitedict

    monkeypatch.chdir(tmp_path)
    # The vignette stores and the WCS log open read-only, so they must exist.
    for store in ("gal", "bkg", "psf", "wt", "flag", "wcs"):
        write_sqlitedict(store, {})
    ng = sp.Ngmix(
        ["cat", "gal", "bkg", "psf", "wt", "flag"], "out", "-000-000", 30.0,
        "wcs", logging.getLogger("test"), blend_handling="uberseg", backend="numba",
        metacal_noise="fusion", per_image_detection=True,
    )
    assert ng._blend_handling == "none"


@pytest.mark.usefixtures("small_jax_batches")
def test_jax_engine_finds_and_fits_the_rows_numba_does():
    """The JAX engine's two programs and the host decisions between them give
    the numba engine's rows, and fits that agree to the fits' tolerance."""
    from shapepipe.modules.ngmix_package.batches import obs_arrays
    from shapepipe.modules.ngmix_package.ngmix import JaxBackend

    scenes = [
        (scene(PAIR, seed=11), pid.Candidate()),
        (scene(PAIR, centre=(-1.0, 0.0), seed=12), pid.Candidate([(2.0, 0.0)])),
        (scene([(0.3, -0.2, 400.0, 0.4, 0.2, -0.1)], seed=13), pid.Candidate()),
        (scene(PAIR, seed=14, streak=(25, 30)), pid.Candidate()),
    ]
    backend = JaxBackend(
        per_image=True, metacal_noise="fusion", metacal_psf="fitgauss"
    )
    cen_sigma = PRIOR.cen_prior.sigma1
    jax_res = backend._fit_per_image(
        [c for _, c in scenes], [obs_arrays(o) for o, _ in scenes],
        [pid.flagged_pixels(o) for o, _ in scenes], [cen_sigma] * len(scenes),
    )
    for (obs, cand), jr in zip(scenes, jax_res):
        rows, _, _ = nm.metacal_fit_per_image(obs, PRIOR, "fusion", cand)
        assert len(jr.rows) == len(rows)
        for rj, rn in zip(jr.rows, rows):
            for t in nm.METACAL_TYPES:
                assert rj[t]["detected"] == rn[t]["detected"], t
                if not rn[t]["detected"]:
                    continue
                for key in ("det_u", "det_v", "det_area", "det_status"):
                    assert rj[t][key] == pytest.approx(rn[t][key], abs=1e-6), (t, key)
                assert rj[t]["flags"] == rn[t]["flags"] == 0, t
                assert np.allclose(rj[t]["g"], rn[t]["g"], atol=2e-3), t
                assert rj[t]["T"] == pytest.approx(rn[t]["T"], rel=2e-3, abs=1e-3), t
        assert jr.reconv["T_psf"] > 0


@pytest.mark.parametrize("axis", [(1.0, 0.0), (0.0, 1.0)])
def test_the_cells_partition_the_sky_on_the_sheared_images(axis):
    """An object 10 mas from the midpoint of two tile rows is a row of the
    nearer one on every image. Metacalibration moves it by up to 20 mas from
    that midpoint, in opposite senses in the two stamps."""
    a = np.array(axis)
    bright = (20000.0, 0.3, 0.0, 0.0)
    for obj, near in ((1.99, "origin"), (2.01, "far")):
        counts = {}
        for name, centre in (("origin", 0.0 * a), ("far", 4.0 * a)):
            other = 4.0 * a - 2.0 * centre
            found = rows_of(
                scene([tuple(obj * a) + bright], centre=tuple(centre), seed=5),
                neighbours=[tuple(other)],
            )
            counts[name] = {t: _near(p, *(obj * a - centre)) for t, p in found.items()}
        for t in nm.METACAL_TYPES:
            assert counts[near][t] == 1, (t, obj, counts)
            assert sum(c[t] for c in counts.values()) == 1, (t, obj, counts)


def test_per_image_entries_wraps_ra_across_zero():
    """Right ascension wraps cleanly into [0, 360) across the RA = 0 meridian."""
    from shapepipe.modules.ngmix_package.ngmix import (
        PER_IMAGE_COLUMNS,
        per_image_entries,
    )

    eye = np.eye(2)
    cases = [
        # West of RA=0 (positive u moves RA below 0)
        (0.0001, 45.0, 2.0, 0.0, 359.999),
        # East of RA=360 (negative u moves RA above 360)
        (359.9999, 45.0, -2.0, 0.0, 0.0005),
        # Tiny negative rounding right at RA=0 must not produce 360.0
        (0.0, 0.0, 1e-14, 0.0, 0.0),
    ]
    for ra_tile, dec_tile, det_u, det_v, expected_near in cases:
        out = {k: [] for k in PER_IMAGE_COLUMNS}
        fit = dict(
            detected=1, flags=1,
            det_u=det_u, det_v=det_v, det_unshear=eye,
            det_status=0, det_area=10, det_n_seg=1, det_central=1, det_nu=12.0,
        )
        per_image_entries(out, fit, dict(slot=0, ra_tile=ra_tile, dec_tile=dec_tile))
        ra = out["ra"][0]
        assert 0.0 <= ra < 360.0, f"unwrapped ra={ra!r} for ra_tile={ra_tile}"
        dra = (ra - expected_near + 180.0) % 360.0 - 180.0
        assert abs(dra) < 0.002, f"unexpected ra={ra!r} vs ~{expected_near}"
