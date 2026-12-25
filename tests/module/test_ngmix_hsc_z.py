"""The HSC z band as a second band of the ngmix fit (HSC_Z_DIR)."""

import galsim
import numpy as np
import pytest

from shapepipe.modules.ngmix_package import ngmix as sp_ngmix

N = 51


def _jac(scale, flip=False):
    return galsim.JacobianWCS(-scale if flip else scale, 0.0, 0.0, scale)


def _stamp_and_z(seed=3):
    """Three r epochs and one z stamp of one exponential galaxy."""
    rng = np.random.RandomState(seed)
    gal = galsim.Exponential(half_light_radius=0.5).shear(g1=0.1, g2=-0.05)
    stamp = sp_ngmix.Postage_stamp()
    stamp.ccd = 1
    stamp.ra, stamp.dec = [150.0] * 3, [2.0] * 3
    for k in range(3):
        wcs = _jac(0.187, flip=(k == 1))
        psf = galsim.Moffat(beta=3.0, fwhm=0.7)
        clean = galsim.Convolve(gal, psf).drawImage(nx=N, ny=N, wcs=wcs).array
        sigma = np.sqrt((clean ** 2).sum()) / 20
        stamp.gals.append(clean + rng.normal(0, sigma, (N, N)))
        stamp.weights.append(np.full((N, N), sigma ** -2))
        stamp.flags.append(np.zeros((N, N), np.int32))
        stamp.psfs.append(psf.drawImage(nx=N, ny=N, wcs=wcs).array)
        stamp.jacobs.append(wcs)
        stamp.offsets.append(np.zeros(2))
        stamp.psf_offsets.append(None)
        stamp.neighbours.append(np.zeros((N, N), bool))
        stamp.epoch_names.append(f"{k}-1")
    zwcs = _jac(0.168)
    zpsf = galsim.Moffat(beta=3.0, fwhm=0.6)
    zclean = galsim.Convolve(gal, zpsf).drawImage(nx=N, ny=N, wcs=zwcs).array
    zsigma = np.sqrt((zclean ** 2).sum()) / 20
    z = dict(
        gal=zclean + rng.normal(0, zsigma, (N, N)),
        weight=np.full((N, N), zsigma ** -2),
        flag=np.zeros((N, N), np.int32),
        psf=zpsf.drawImage(nx=N, ny=N, wcs=zwcs).array,
        wcs=zwcs, offset=np.zeros(2), psf_offset=np.zeros(2),
        seg=np.ones((N, N), np.int32), neighbour=np.zeros((N, N), bool),
        psf_wrong=np.zeros((N, N), bool),
    )
    return stamp, z


FIT = dict(
    metacal_psf="fitgauss", metacal_noise="fusion", backend="numba",
    weight_source="exposure_weight", blend_handling="noisefill",
)


def _fit(stamp):
    rng = np.random.RandomState(11)
    prior = sp_ngmix.get_prior(0.187, rng)
    return sp_ngmix.do_ngmix_metacal(
        stamp, prior, rng, object_number=1, **FIT
    )


def test_joint_fit_has_two_fluxes_and_the_z_psf():
    stamp, z = _stamp_and_z()
    stamp.z = z
    res, psf, _ = _fit(stamp)
    for t in sp_ngmix.METACAL_TYPES:
        assert res[t]["flags"] == 0
        assert np.shape(res[t]["flux"]) == (2,)
        assert res[t]["hsc_z"] == 1
        # Equal S/N in the two bands: the joint one is their sum in quadrature.
        assert res[t]["s2n"] > 1.1 * res[t]["s2n_r"]
    assert stamp.z_psf is not None
    assert stamp.z_psf["orig"]["n_epoch"] == 1
    # The r PSF columns average the r epochs only.
    assert psf["n_epoch"] == 3


def test_without_z_the_fit_is_r_only():
    stamp, _ = _stamp_and_z()
    res, psf, _ = _fit(stamp)
    assert np.ndim(res["noshear"]["flux"]) == 0
    assert res["noshear"]["hsc_z"] == 0
    assert stamp.z_psf is None
    assert psf["n_epoch"] == 3


def test_z_raises_the_signal_to_noise():
    stamp, z = _stamp_and_z()
    s2n_r = _fit(stamp)[0]["noshear"]["s2n"]
    stamp, z = _stamp_and_z()
    stamp.z = z
    s2n_rz = _fit(stamp)[0]["noshear"]["s2n"]
    assert s2n_rz > 1.1 * s2n_r


def test_resample_to_grid_identity_and_flip():
    src = np.zeros((N, N), np.int32)
    src[25, 30] = 7  # five pixels toward +x of the centre
    same = sp_ngmix.resample_to_grid(src, _jac(0.2), (0, 0), _jac(0.2), (0, 0))
    assert np.array_equal(same, src)
    # A grid with x flipped sees the label five pixels toward -x.
    flip = sp_ngmix.resample_to_grid(
        src, _jac(0.2), (0, 0), _jac(0.2, flip=True), (0, 0)
    )
    assert flip[25, 20] == 7 and flip.sum() == 7
    # Smaller destination pixels: the label lands further out.
    fine = sp_ngmix.resample_to_grid(src, _jac(0.2), (0, 0), _jac(0.1), (0, 0))
    assert fine[25, 34:36].all() and fine[25, 30] == 0


def test_catalogue_z_columns_only_with_hsc_z():
    off = sp_ngmix.empty_metacal_output()
    on = sp_ngmix.empty_metacal_output(hsc_z=True)
    assert not set(sp_ngmix.HSC_Z_COLUMNS) & set(off["noshear"])
    assert list(on["noshear"])[: len(off["noshear"])] == list(off["noshear"])
    assert set(sp_ngmix.HSC_Z_COLUMNS) <= set(on["noshear"])


@pytest.mark.parametrize("backend", ["numba", "jax"])
@pytest.mark.usefixtures("small_jax_batches")
def test_failed_joint_fit_is_the_r_only_fit(backend):
    if backend == "jax":
        pytest.importorskip("jax")
    stamp, z = _stamp_and_z()
    z["offset"] = None  # the wcs centroid needs it: the z observation raises
    stamp.z = z
    be = sp_ngmix.make_backend(backend, **{k: v for k, v in FIT.items() if k != "backend"})
    prior, rng = sp_ngmix.object_prior(stamp)
    job = sp_ngmix.ObjectJob(1, -1, stamp, prior, rng)
    res, psf, orig = be.fit([job])[0]
    assert isinstance(stamp.z_failure, ValueError)
    assert stamp.z is None and stamp.z_psf is None

    r_stamp, _ = _stamp_and_z()
    prior, rng = sp_ngmix.object_prior(r_stamp)
    res_r, psf_r, orig_r = be.fit([sp_ngmix.ObjectJob(1, -1, r_stamp, prior, rng)])[0]
    for t in sp_ngmix.METACAL_TYPES:
        if backend == "numba":
            assert np.array_equal(res[t]["pars"], res_r[t]["pars"])
        else:
            # Float32 FusionFilter segment_sum atomics on CUDA shift pars by ~1e-8
            np.testing.assert_allclose(res[t]["pars"], res_r[t]["pars"], rtol=1e-4, atol=1e-6)
    for a, b in ((psf, psf_r), (orig, orig_r)):
        for key in a:
            if backend == "numba":
                np.testing.assert_array_equal(a[key], b[key])
            else:
                np.testing.assert_allclose(a[key], b[key], rtol=1e-12, atol=1e-14)


@pytest.mark.parametrize("backend", ["numba", "jax"])
@pytest.mark.usefixtures("small_jax_batches")
def test_failed_z_psf_falls_back_to_r_only(backend):
    """A zero z PSF stamp fails adaptive moments and refits the object on r."""
    if backend == "jax":
        pytest.importorskip("jax")
    from ngmix.gexceptions import BootPSFFailure

    stamp, z = _stamp_and_z()
    z["psf"] = np.zeros_like(z["psf"])
    stamp.z = z
    be = sp_ngmix.make_backend(backend, **{k: v for k, v in FIT.items() if k != "backend"})
    prior, rng = sp_ngmix.object_prior(stamp)
    res, psf, orig = be.fit([sp_ngmix.ObjectJob(1, -1, stamp, prior, rng)])[0]
    assert isinstance(stamp.z_failure, BootPSFFailure)
    assert stamp.z is None and stamp.z_psf is None

    r_stamp, _ = _stamp_and_z()
    prior, rng = sp_ngmix.object_prior(r_stamp)
    res_r, psf_r, orig_r = be.fit([sp_ngmix.ObjectJob(1, -1, r_stamp, prior, rng)])[0]
    for t in sp_ngmix.METACAL_TYPES:
        if backend == "numba":
            assert np.array_equal(res[t]["pars"], res_r[t]["pars"])
        else:
            # Float32 FusionFilter segment_sum atomics on CUDA shift pars by ~1e-8
            np.testing.assert_allclose(res[t]["pars"], res_r[t]["pars"], rtol=1e-4, atol=1e-6)
    for a, b in ((psf, psf_r), (orig, orig_r)):
        for key in a:
            if backend == "numba":
                np.testing.assert_array_equal(a[key], b[key])
            else:
                np.testing.assert_allclose(a[key], b[key], rtol=1e-12, atol=1e-14)


def test_hsc_z_refuses_stock():
    with pytest.raises(ValueError, match="HSC z band needs"):
        sp_ngmix.Ngmix(
            ["x"] * 6, ".", "-1-1", 30.0, "x", None,
            metacal_noise="fusion", backend="stock", hsc_z_path="z.fits",
        )


class _Log:
    def __init__(self):
        self.lines = []

    def info(self, msg, *_):
        self.lines.append(msg)

    warning = error = info


def test_a_z_coadd_without_galaxies_to_align_it_is_left_out(tmp_path, monkeypatch):
    from shapepipe.utilities.hsc import TooFewMatches

    def too_few(*args):
        raise TooFewMatches("Need at least 10 finite positions.")

    monkeypatch.setattr(sp_ngmix, "HscZBand", too_few)
    inst = object.__new__(sp_ngmix.Ngmix)
    inst._w_log = _Log()
    inst._tile_cat_path = "in-memory-tile"
    inst._hsc_z_path = str(tmp_path / "WISHES.000.000.z.fits")
    (tmp_path / "WISHES.000.000.z.fits").touch()
    assert inst._open_hsc_z(np.zeros(1), np.zeros(1)) is None
    assert "can't be aligned" in inst._w_log.lines[0]


@pytest.mark.parametrize("backend", ["numba", "jax"])
@pytest.mark.usefixtures("small_jax_batches")
def test_process_writes_the_z_columns(tmp_path, monkeypatch, backend):
    """Object 1 is fitted jointly; object 2's joint fit raises, so it is
    refitted on r and carries hsc_z 0 and NaN z columns."""
    if backend == "jax":
        pytest.importorskip("jax")
    from types import SimpleNamespace

    from astropy.io import fits

    stamps, zs = {}, {}
    for obj_id in (1, 2):
        stamps[obj_id], zs[obj_id] = _stamp_and_z(seed=obj_id)
        zs[obj_id]["psf"] = zs[obj_id]["psf"] if obj_id == 1 else None
        stamps[obj_id].segs = [obj_id * zs[obj_id].pop("seg")] * 3
        del zs[obj_id]["neighbour"]
    galaxies = {str(i): {"0-1": {"OFFSET": [0.0, 0.0]}} for i in stamps}

    class FakeZBand:
        offset = SimpleNamespace(dra_arcsec=0.0, ddec_arcsec=0.0, n_matched=0)

        def __init__(self, *args):
            pass

        def stamps(self, ra, dec):
            return iter(zs.values())

    tile = SimpleNamespace(
        obj_id=[1, 2], seg=None, rows=range(2), ra=np.zeros(2), dec=np.zeros(2),
    )
    monkeypatch.setattr(sp_ngmix, "Tile_cat", lambda *args, **kwargs: tile)
    monkeypatch.setattr(sp_ngmix, "HscZBand", FakeZBand)
    monkeypatch.setattr(
        sp_ngmix, "prepare_postage_stamps",
        lambda vignet, obj_id, *args, **kwargs: stamps[obj_id],
    )
    monkeypatch.setattr(sp_ngmix.Ngmix, "log_mean_ellipticity", lambda s: None)
    z_path = tmp_path / "WISHES.000.000.z.fits"
    z_path.touch()

    inst = object.__new__(sp_ngmix.Ngmix)
    inst._tile_cat_path = "in-memory-tile"
    inst._vignet_cat = SimpleNamespace(
        gal_vign_cat=galaxies, psf_vign_cat=galaxies, close=lambda: None,
    )
    inst._centroid_source = "wcs"
    inst._id_obj_min = inst._id_obj_max = -1
    inst._bkg_sub = True
    inst._blend_handling = "noisefill"
    inst._dilate_neighbour = 1
    inst._metacal_psf = "fitgauss"
    inst._metacal_noise = "fusion"
    inst._backend = backend
    inst._weight_source = "exposure_weight"
    inst._defect_weighting = sp_ngmix.DEFECT_WEIGHTING
    inst._defect_fill = sp_ngmix.DEFECT_FILL
    inst._hsc_z_path = str(z_path)
    inst._save_batch = -1
    inst._zero_point = 30.0
    inst._output_dir = str(tmp_path)
    inst._file_number_string = "-000-000"
    inst._w_log = _Log()

    inst.process()

    with fits.open(inst.get_output_path(str(tmp_path))) as hdul:
        for ext in ("NOSHEAR", "1P", "1M", "2P", "2M"):
            data = hdul[ext].data
            assert list(data["id"]) == [1, 2]
            assert list(data["hsc_z"]) == [1, 0]
            assert np.isfinite(data["flux_z"][0]) and data["flux_z"][0] > 0
            assert np.isnan(data["flux_z"][1])
            assert np.isfinite(data["flux"]).all()
        noshear = hdul["NOSHEAR"].data
        assert np.isfinite(noshear["T_psf_orig_z"][0])
        assert np.isnan(noshear["T_psf_reconv_z"][1])
    assert any("ID=2" in line and "refitted on r" in line
               for line in inst._w_log.lines)
    assert any("1 unsheared fits joint with z" in line
               for line in inst._w_log.lines)


# --------------------------------------------------------------------------- #
# With per-image detection
# --------------------------------------------------------------------------- #

R_PSF = galsim.Moffat(beta=3.0, fwhm=0.75).shear(g1=0.05, g2=0.02)
Z_PSF = galsim.Moffat(beta=3.0, fwhm=0.6).shear(g1=-0.04, g2=0.03)


def _scene(objects, seed=5, z_phase=(0.3, -0.4)):
    """Two r epochs and a z stamp of ``(u, v, flux_r, flux_z, hlr, g1, g2)``.

    The z PSF stamp carries the sub-pixel phase of the z stamp, as
    ``HscZBand`` cuts them.
    """
    rng = np.random.RandomState(seed)

    def draw(psf, wcs, band, phase=(0.0, 0.0)):
        image = galsim.Image(N, N, wcs=wcs, init_value=0.0)
        shift = image.true_center + galsim.PositionD(phase[1], phase[0])
        for u, v, *flux, hlr, g1, g2 in objects:
            gal = galsim.Exponential(half_light_radius=hlr, flux=flux[band])
            prof = galsim.Convolve(gal.shear(g1=g1, g2=g2).shift(u, v), psf)
            prof.drawImage(image, center=shift, add_to_image=True)
        return image.array.astype(float) + rng.normal(0, 1, (N, N))

    stamp = sp_ngmix.Postage_stamp()
    stamp.ccd = 1
    for k in range(2):
        wcs = _jac(0.187, flip=(k == 0))
        stamp.ra.append(150.0), stamp.dec.append(2.0)
        stamp.gals.append(draw(R_PSF, wcs, 0))
        stamp.weights.append(np.ones((N, N)))
        stamp.flags.append(np.zeros((N, N), np.int32))
        stamp.psfs.append(R_PSF.drawImage(nx=N, ny=N, wcs=wcs).array)
        stamp.jacobs.append(wcs)
        stamp.offsets.append(np.zeros(2))
        stamp.psf_offsets.append(None)
        stamp.neighbours.append(np.zeros((N, N), bool))
        stamp.epoch_names.append(f"{k}-1")
        stamp.unit_noise.append(rng.normal(size=(2, N, N)))
    wcs, phase = _jac(0.187, flip=True), np.array(z_phase)
    psf = Z_PSF.drawImage(
        nx=N, ny=N, wcs=wcs, offset=(phase[1], phase[0])
    ).array
    z = dict(
        gal=draw(Z_PSF, wcs, 1, phase), weight=np.ones((N, N)),
        flag=np.zeros((N, N), np.int32), psf=psf, wcs=wcs, offset=phase,
        psf_offset=phase, unit_noise=rng.normal(size=(2, N, N)),
        psf_wrong=np.zeros((N, N), bool),
    )
    return stamp, z


def _rows(stamp, backend="numba"):
    """Each image's detected rows, through the backend: the stamp is searched
    as a patch is, and fits every row found on it."""
    be = sp_ngmix.make_backend(
        backend, per_image=True, metacal_noise="fusion",
        weight_source="exposure_weight",
        defect_weighting=sp_ngmix.DEFECT_WEIGHTING, defect_fill=sp_ngmix.DEFECT_FILL,
    )
    rows = be.detect([stamp], [lambda uv: np.ones(len(uv), bool)])[0]
    for row in rows:
        sp_ngmix.place(row, *row["sky"])
    prior, rng = sp_ngmix.object_prior(stamp)
    out = be.fit([sp_ngmix.ObjectJob(1, 0, stamp, prior, rng, rows)])[0]
    assert isinstance(out, sp_ngmix.PerImageResult), out
    return {
        t: [r[t] for r in out.rows if r[t].get("detected")]
        for t in sp_ngmix.METACAL_TYPES
    }


GALAXY = (0.3, -0.2, 4000.0, 6000.0, 0.5, 0.2, -0.1)
RED_PAIR = [
    (-1.0, 0.0, 2500.0, 7000.0, 0.3, 0.15, 0.0),
    (1.1, 0.2, 2000.0, 1500.0, 0.3, -0.1, 0.1),
]


@pytest.mark.parametrize("backend", ["numba", "jax"])
@pytest.mark.usefixtures("small_jax_batches")
def test_z_changes_no_decision_and_joins_every_row(backend):
    if backend == "jax":
        pytest.importorskip("jax")
    stamp, z = _scene(RED_PAIR)
    r_rows = _rows(stamp, backend)
    stamp, z = _scene(RED_PAIR)
    stamp.z = z
    rz_rows = _rows(stamp, backend)
    assert stamp.z_failure is None and stamp.z_psf["orig"]["n_epoch"] == 1
    for t in sp_ngmix.METACAL_TYPES:
        assert len(rz_rows[t]) == len(r_rows[t]) == 2
        for a, b in zip(rz_rows[t], r_rows[t]):
            for key in b:
                if key.startswith("det"):
                    if backend == "numba":
                        np.testing.assert_array_equal(a[key], b[key])
                    else:
                        np.testing.assert_allclose(a[key], b[key], rtol=1e-6, atol=1e-7)
            assert a["hsc_z"] == 1 and b["hsc_z"] == 0
            assert a["s2n"] > a["s2n_r"]
            assert a["s2n_r"] == pytest.approx(b["s2n"], rel=0.05)
            assert a["T_err"] < b["T_err"]


def test_z_fluxes_shapes_and_centres_are_the_galaxies():
    """Two blended galaxies of different colour: each row's z flux is its own
    galaxy's, and its shape and centre are the galaxy's although the PSFs of
    the two bands, and the phases of their stamps, differ."""
    bright = [
        (u, v, 30 * fr, 30 * fz, h, g1, g2)
        for u, v, fr, fz, h, g1, g2 in RED_PAIR
    ]
    stamp, z = _scene(bright)
    r_rows = _rows(stamp)["noshear"]
    stamp, z = _scene(bright)
    stamp.z = z
    rows = _rows(stamp)["noshear"]
    colour = {}
    for row, r_row in zip(rows, r_rows):
        truth = min(bright, key=lambda g: abs(g[0] - row["det_u"]))
        colour[truth[0]] = row["flux"][1] / row["flux"][0]
        assert colour[truth[0]] == pytest.approx(truth[3] / truth[2], rel=0.15)
        np.testing.assert_allclose(row["g"], r_row["g"], atol=0.05)
        # Fitted centre against the r-only one: 10 mas.
        np.testing.assert_allclose(row["pars"][:2], r_row["pars"][:2], atol=0.01)
    assert len(colour) == 2


@pytest.mark.parametrize("backend", ["numba", "jax"])
@pytest.mark.usefixtures("small_jax_batches")
def test_a_z_defect_hides_only_the_rows_under_it(backend):
    if backend == "jax":
        pytest.importorskip("jax")
    stamp, z = _scene(RED_PAIR)
    r_rows = _rows(stamp, backend)
    stamp, z = _scene(RED_PAIR)
    epoch = sp_ngmix.ngmix.Jacobian(row=25.3, col=24.6, wcs=z["wcs"])
    row, col = epoch.get_rowcol(RED_PAIR[0][1], RED_PAIR[0][0])
    row, col = int(round(row)), int(round(col))
    z["flag"][row - 1 : row + 2, col - 1 : col + 2] = 1
    z["weight"][row - 1 : row + 2, col - 1 : col + 2] = 0
    stamp.z = z
    for t, rows in _rows(stamp, backend).items():
        for a, b in zip(rows, r_rows[t]):
            hidden = a["det_u"] < 0
            assert a["hsc_z"] == int(not hidden), (t, a["det_u"])
            if hidden:
                if backend == "numba":
                    np.testing.assert_array_equal(a["pars"], b["pars"])
                else:
                    # Float32 metacal bucket/atomic rounding shifts pars by ~1e-7
                    np.testing.assert_allclose(a["pars"], b["pars"], rtol=1e-4, atol=1e-6)


@pytest.mark.parametrize("backend", ["numba", "jax"])
@pytest.mark.usefixtures("small_jax_batches")
def test_a_rejected_visit_takes_z_from_the_rows_on_it(backend):
    """The CoaddPsf counts a visit the coadd left out, so the row there is the r-only one."""
    if backend == "jax":
        pytest.importorskip("jax")
    stamp, z = _scene(RED_PAIR)
    r_rows = _rows(stamp, backend)
    stamp, z = _scene(RED_PAIR)
    epoch = sp_ngmix.ngmix.Jacobian(row=25.3, col=24.6, wcs=z["wcs"])
    row, col = np.round(epoch.get_rowcol(RED_PAIR[0][1], RED_PAIR[0][0])).astype(int)
    z["psf_wrong"][row, col] = True
    stamp.z = z
    for t, rows in _rows(stamp, backend).items():
        for a, b in zip(rows, r_rows[t]):
            assert a["hsc_z"] == int(a["det_u"] > 0), (t, a["det_u"])
            if a["det_u"] < 0:
                if backend == "numba":
                    np.testing.assert_array_equal(a["pars"], b["pars"])
                else:
                    # Float32 metacal bucket/atomic rounding shifts pars by ~1e-7
                    np.testing.assert_allclose(a["pars"], b["pars"], rtol=1e-4, atol=1e-6)


def test_a_rejected_visit_at_the_centre_leaves_the_whole_object_in_r():
    stamp, z = _stamp_and_z()
    stamp.segs = [z.pop("seg")] * 3
    del z["neighbour"]
    z["psf_wrong"][25, 27] = True  # two pixels from the centre
    assert sp_ngmix.z_with_footprints(z, stamp, 1) is not None
    z["psf_wrong"][25, 26] = True
    assert sp_ngmix.z_with_footprints(z, stamp, 1) is None



def test_hsc_g_and_three_band_rgz_metacal_fit():
    """3-band r+z+g fit returns 3 fluxes, both hsc_z=1 and hsc_g=1, both PSF
    families, and quadrature S/N matching s2n_r, s2n_z, s2n_g."""
    stamp, z = _stamp_and_z(seed=21)
    _, g = _stamp_and_z(seed=22)
    stamp.z = z
    stamp.g = g
    res, psf, _ = _fit(stamp)
    for t in sp_ngmix.METACAL_TYPES:
        assert res[t]["flags"] == 0
        assert np.shape(res[t]["flux"]) == (3,)
        assert res[t]["hsc_z"] == 1
        assert res[t]["hsc_g"] == 1
        assert np.isfinite(res[t]["flux_z"]) and res[t]["flux_z"] > 0
        assert np.isfinite(res[t]["flux_g"]) and res[t]["flux_g"] > 0
        assert np.isfinite(res[t]["s2n_r"]) and np.isfinite(res[t]["s2n_g"])
        s2n_quad = np.hypot(res[t]["s2n_r"], np.hypot(res[t]["s2n_z"], res[t]["s2n_g"]))
        assert np.isclose(res[t]["s2n"], s2n_quad, rtol=1e-5)
    assert stamp.z_psf is not None and stamp.g_psf is not None
    assert stamp.z_psf["orig"]["n_epoch"] == 1
    assert stamp.g_psf["orig"]["n_epoch"] == 1
    assert psf["n_epoch"] == 3


def test_per_image_three_band_independent_rejected_visit():
    """In per-image detection with both z and g, a rejected visit in z drops z
    for rows on it while keeping g (r+g), and clean rows take all three (r+g+z)."""
    stamp, z = _scene(RED_PAIR, seed=31)
    _, g = _scene(RED_PAIR, seed=32)
    epoch = sp_ngmix.ngmix.Jacobian(row=25.3, col=24.6, wcs=z["wcs"])
    row_i, col_i = np.round(epoch.get_rowcol(RED_PAIR[0][1], RED_PAIR[0][0])).astype(int)
    z["psf_wrong"][row_i, col_i] = True
    stamp.z = z
    stamp.g = g
    by_type = _rows(stamp, backend="numba")
    for t, rows in by_type.items():
        assert len(rows) == 2
        by_u = sorted(rows, key=lambda r: r["det_u"])
        # Left galaxy (det_u < 0): z dropped by rejected visit, g kept (r+g)
        assert by_u[0]["hsc_z"] == 0 and by_u[0]["hsc_g"] == 1, (t, by_u[0]["det_u"])
        assert np.isfinite(by_u[0]["s2n_g"]) and by_u[0]["s2n_g"] > 5
        # Right galaxy (det_u > 0): both z and g kept (r+g+z)
        assert by_u[1]["hsc_z"] == 1 and by_u[1]["hsc_g"] == 1, (t, by_u[1]["det_u"])
        assert np.isfinite(by_u[1]["s2n_g"]) and by_u[1]["s2n_g"] > 5
        assert np.isfinite(by_u[1]["s2n_z"]) and by_u[1]["s2n_z"] > 5


def test_hsc_g_fallback_when_z_is_absent_and_both_when_present(tmp_path, monkeypatch):
    """When hsc_g_only_without_z is False, both z and g open simultaneously;
    when True, g opens only when z is absent."""
    from types import SimpleNamespace
    from astropy.io import fits

    stamps, gs = {}, {}
    for obj_id in (1, 2):
        stamps[obj_id], gs[obj_id] = _stamp_and_z(seed=10 + obj_id)
        gs[obj_id]["psf"] = gs[obj_id]["psf"] if obj_id == 1 else None
        stamps[obj_id].segs = [obj_id * gs[obj_id].pop("seg")] * 3
        del gs[obj_id]["neighbour"]
    galaxies = {str(i): {"0-1": {"OFFSET": [0.0, 0.0]}} for i in stamps}
    opened = []

    class FakeBand:
        offset = SimpleNamespace(dra_arcsec=0.0, ddec_arcsec=0.0, n_matched=12)

        def __init__(self, path, *args):
            opened.append(path)

        def stamps(self, ra, dec):
            return iter(gs.values())

    tile = SimpleNamespace(
        obj_id=[1, 2], seg=None, rows=range(2), ra=np.zeros(2), dec=np.zeros(2),
    )
    monkeypatch.setattr(sp_ngmix, "Tile_cat", lambda *args, **kwargs: tile)
    monkeypatch.setattr(sp_ngmix, "HscZBand", FakeBand)
    monkeypatch.setattr(
        sp_ngmix, "prepare_postage_stamps",
        lambda vignet, obj_id, *args, **kwargs: stamps[obj_id],
    )
    monkeypatch.setattr(sp_ngmix.Ngmix, "log_mean_ellipticity", lambda s: None)
    missing_z = tmp_path / "WISHES.000.000.z.fits"
    g_path = tmp_path / "calexp-CFIS_0_0.fits"
    g_path.touch()

    inst = object.__new__(sp_ngmix.Ngmix)
    inst._tile_cat_path = "in-memory-tile"
    inst._vignet_cat = SimpleNamespace(
        gal_vign_cat=galaxies, psf_vign_cat=galaxies, close=lambda: None,
    )
    inst._centroid_source = "wcs"
    inst._id_obj_min = inst._id_obj_max = -1
    inst._bkg_sub = True
    inst._blend_handling = "noisefill"
    inst._dilate_neighbour = 1
    inst._metacal_psf = "fitgauss"
    inst._metacal_noise = "fusion"
    inst._backend = "numba"
    inst._weight_source = "exposure_weight"
    inst._defect_weighting = sp_ngmix.DEFECT_WEIGHTING
    inst._defect_fill = sp_ngmix.DEFECT_FILL
    inst._hsc_z_path = str(missing_z)
    inst._hsc_g_path = str(g_path)
    inst._hsc_g_only_without_z = True
    inst._save_batch = -1
    inst._zero_point = 30.0
    inst._output_dir = str(tmp_path)
    inst._file_number_string = "-000-000"
    inst._w_log = _Log()

    inst.process()
    assert opened == [str(g_path)]

    with fits.open(inst.get_output_path(str(tmp_path))) as hdul:
        for ext in ("NOSHEAR", "1P", "1M", "2P", "2M"):
            data = hdul[ext].data
            assert list(data["hsc_g"]) == [1, 0]
            assert list(data["hsc_z"]) == [0, 0]
            assert np.isfinite(data["flux_g"][0]) and data["flux_g"][0] > 0
            assert np.isfinite(data["s2n_g"][0]) and data["s2n_g"][0] > 0
            assert np.isnan(data["flux_g"][1])
            assert np.isnan(data["flux_z"]).all()
            assert np.isfinite(data["s2n_r"]).all()
        noshear = hdul["NOSHEAR"].data
        assert np.isfinite(noshear["T_psf_orig_g"][0])
        assert np.isnan(noshear["T_psf_orig_z"]).all()

    # Now z exists: with hsc_g_only_without_z=True only z opens; with False both open.
    opened.clear()
    missing_z.touch()
    hz, hg = inst._open_hsc_bands(np.zeros(1), np.zeros(1))
    assert hz is not None and hg is None and opened == [str(missing_z)]
    opened.clear()
    inst._hsc_g_only_without_z = False
    hz, hg = inst._open_hsc_bands(np.zeros(1), np.zeros(1))
    assert hz is not None and hg is not None and opened == [str(missing_z), str(g_path)]


def test_hsc_g_refuses_stock():
    with pytest.raises(ValueError, match="HSC g band needs"):
        sp_ngmix.Ngmix(
            ["x"] * 6, ".", "-1-1", 30.0, "x", None,
            metacal_noise="fusion", backend="stock", hsc_g_path="g.fits",
        )
